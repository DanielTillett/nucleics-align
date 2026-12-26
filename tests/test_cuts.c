/*
 tests/test_cuts.c
 url: https://github.com/DanielTillett/nucleics-align
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Dec 2026

 Unit and differential tests for certified interior waypoint cuts
 (src/lib/alignment_cuts.c) across AUTO (strict canonical traceback),
 WFA, LINEAR (Hirschberg), and score-only global alignment.
 */

#include "test_common.h"
#include "alignment_cuts.h"

// Recompute exact global single-affine alignment score from aligned strings
static score_t rescore_global(const char* ra, const char* rb, size_t len, const scoring_t* sc) {
    long long total = 0;
    bool in_a = false, in_b = false;
    for (size_t i = 0; i < len; i++) {
        if (ra[i] == '-') {
            total += in_a ? sc->gap_extend : (sc->gap_open + sc->gap_extend);
            in_a = true;
            in_b = false;
        } else if (rb[i] == '-') {
            total += in_b ? sc->gap_extend : (sc->gap_open + sc->gap_extend);
            in_b = true;
            in_a = false;
        } else {
            int s = 0;
            bool m = false;
            scoring_lookup(sc, ra[i], rb[i], &s, &m);
            total += s;
            in_a = false;
            in_b = false;
        }
    }
    return (score_t)total;
}

// Codex's verified deterministic tie-breaking fixture:
// A = "CAAA", B = "ACAA", match=1, mismatch=-2, open=0, extend=-1, K=2.
// Non-strict certifies (3,3) (score-optimal); strict MUST NOT certify (3,3)
// because FULL/AUTO canonical tie-breaking selects "-CAAA" / "ACAA-",
// which skips (3,3).
static void test_cuts_tiebreak_strictness(void) {
    scoring_t sc;
    scoring_init(&sc, 1, -2, 0, -1, false, false, false, false, false, false);
    const char *a = "CAAA", *b = "ACAA";
    sub_table_t t;
    ASSERT(sub_table_build(&t, &sc, a, 4, b, 4));

    aln_cut_t* cuts = NULL;
    size_t ncuts = 0;
    bool nonstrict = alignment_find_cuts(&t, &sc, a, 4, b, 4, false, 2, &cuts, &ncuts);
    ASSERT(nonstrict);
    ASSERT(ncuts == 3 && cuts[1].a == 3 && cuts[1].b == 3);
    free(cuts);

    cuts = NULL;
    ncuts = 0;
    bool strict = alignment_find_cuts(&t, &sc, a, 4, b, 4, true, 2, &cuts, &ncuts);
    free(cuts);
    ASSERT(!strict);

    // Verify AUTO canonical output matches cut-free AUTO ("-CAAA" / "ACAA-")
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 4;
    nw_aligner_t* nw = needleman_wunsch_new();
    nw->compact = true;
    alignment_t* r_on = alignment_create(32);
    alignment_t* r_off = alignment_create(32);
    alignment_options_t opt_on, opt_off;
    alignment_options_default(&opt_on);
    alignment_options_default(&opt_off);
    opt_on.cuts = true;
    opt_off.cuts = false;

    nw->options = &opt_on;
    needleman_wunsch_align2(a, b, 4, 4, &sc, nw, r_on);
    nw->options = &opt_off;
    needleman_wunsch_align2(a, b, 4, 4, &sc, nw, r_off);
    ASSERT(alignments_equal(r_on, r_off));
    ASSERT(strcmp(r_on->result_a, "-CAAA") == 0);
    ASSERT(strcmp(r_on->result_b, "ACAA-") == 0);

    alignment_free(r_on);
    alignment_free(r_off);
    needleman_wunsch_free(nw);
    sub_table_free(&t);
    alignment_cuts_min_len = saved_min;
}

// Regression checks for Hirschberg overflow/in-range parity, untouched result
// on unsupported scoring, and WFA tight budget + linear_above preservation
static void test_cuts_api_contracts(void) {
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 64;

    // 1) Large match score (3000 * 1,000,000 > INT_MAX) must return UNSUPPORTED
    //    (matching cut-free Hirschberg), NOT ALN_ERR_OVERFLOW
    char* id = malloc(3001);
    ASSERT(id != NULL);
    test_rand_seq(id, 3000, "ACGT");
    scoring_t sc_big;
    scoring_init(&sc_big, 1000000, -1000000, -1000000, -1000000, false, false, false, false, false, false);
    alignment_options_t opt_on;
    alignment_options_default(&opt_on);
    opt_on.cuts = true;
    alignment_t* res = alignment_create(64);
    strcpy(res->result_a, "KEEP_A");
    strcpy(res->result_b, "KEEP_B");
    res->length = 6;
    res->score = 42;
    aln_error_t err = {0};
    ASSERT(hirschberg_align_checked(id, id, 3000, 3000, &sc_big, &opt_on, res, &err) == ALN_ERR_UNSUPPORTED);
    ASSERT(strcmp(res->result_a, "KEEP_A") == 0 && strcmp(res->result_b, "KEEP_B") == 0);
    ASSERT(res->length == 6 && res->score == 42);
    score_t hsc = 99;
    ASSERT(hirschberg_score_checked(id, id, 3000, 3000, &sc_big, &opt_on, &hsc, &err) == ALN_ERR_UNSUPPORTED);
    ASSERT(hsc == 99);
    free(id);

    // 2) Unsupported huge gap_open must leave caller's prior result untouched
    char a[201], b[201];
    test_rand_seq(a, 200, "ACGT");
    memcpy(b, a, 201);
    b[100] = (b[100] == 'A') ? 'C' : 'A';
    scoring_t sc_gap;
    scoring_init(&sc_gap, 1, -2, -400000000, -1, false, false, false, false, false, false);
    ASSERT(hirschberg_align_checked(a, b, 200, 200, &sc_gap, &opt_on, res, &err) == ALN_ERR_UNSUPPORTED);
    ASSERT(strcmp(res->result_a, "KEEP_A") == 0 && strcmp(res->result_b, "KEEP_B") == 0);
    ASSERT(res->length == 6 && res->score == 42);

    // 3a) WFA with explicit wfa_budget=1 and linear_above=1 must honor whole-pair
    //     budget and use Hirschberg without allocating NW matrix
    char b_ins[401];
    memcpy(b_ins, a, 100);
    test_rand_seq(b_ins + 100, 200, "ACGT");
    memcpy(b_ins + 300, a + 100, 100);
    b_ins[400] = '\0';
    scoring_t sc_dna;
    scoring_init(&sc_dna, 0, -4, -6, -2, false, false, false, false, false, false);
    nw_aligner_t* nw = needleman_wunsch_new();
    nw->compact = true;
    alignment_options_t opt_wfa_lin;
    alignment_options_default(&opt_wfa_lin);
    opt_wfa_lin.cuts = true;
    opt_wfa_lin.wfa_align = true;
    opt_wfa_lin.wfa_budget = 1;
    opt_wfa_lin.linear_above = 1;
    nw->options = &opt_wfa_lin;
    ASSERT(needleman_wunsch_align_checked(a, b_ins, 200, 400, &sc_dna, nw, res, &err) == ALN_OK);
    ASSERT(nw->trace == NULL && nw->match_scores == NULL);

    // 3b) WFA with automatic budget (0) + linear_above=1 on certified cuts with
    //     an unrelated 800bp central block must exercise per-segment Hirschberg
    //     fallback without allocating NW matrix
    const size_t fl = 6000, mid = 800, tot = 2 * fl + mid;
    char *fa = malloc(tot + 1), *fb = malloc(tot + 1);
    ASSERT(fa != NULL && fb != NULL);
    if (!(fa != NULL && fb != NULL)) abort();
    test_rand_seq(fa, tot, "ACGT");
    memcpy(fb, fa, fl);
    test_rand_seq(fb + fl, mid, "ACGT"); // independent random middle block
    memcpy(fb + fl + mid, fa + fl + mid, fl);
    fb[tot] = '\0';
    size_t c0, h0, t0, c1, h1, t1;
    alignment_cuts_counts(&c0, &h0, &t0);
    opt_wfa_lin.wfa_budget = 0;
    nw->options = &opt_wfa_lin;
    ASSERT(needleman_wunsch_align_checked(fa, fb, tot, tot, &sc_dna, nw, res, &err) == ALN_OK);
    alignment_cuts_counts(&c1, &h1, &t1);
    ASSERT(h1 > h0);
    ASSERT(nw->trace == NULL && nw->match_scores == NULL);
    free(fa);
    free(fb);

    needleman_wunsch_free(nw);
    alignment_free(res);
    alignment_cuts_min_len = saved_min;
}

// Helper: mutate sequence with substitutions, short indels, and optional SV
static size_t make_mutated(char* dst, const char* src, size_t len, unsigned int sub_pm, unsigned int ind_pm, int sv_len,
                           const char* alpha) {
    if (dst == NULL) return 0;
    size_t alen = strlen(alpha);
    size_t j = 0, sv_pos = len / 2;
    bool sv_done = false;
    for (size_t i = 0; i < len;) {
        if (sv_len != 0 && !sv_done && i >= sv_pos) {
            sv_done = true;
            if (sv_len > 0) {
                for (int k = 0; k < sv_len; k++) dst[j++] = alpha[test_rand((unsigned)alen)];
            } else {
                size_t skip = (size_t)(-sv_len);
                i = (i + skip < len) ? i + skip : len;
                if (i >= len) break;
            }
        }
        unsigned r = test_rand(1000);
        if (r < ind_pm) {
            size_t g = 1 + test_rand(3);
            if (test_rand(2)) {
                for (size_t k = 0; k < g; k++) dst[j++] = alpha[test_rand((unsigned)alen)];
            } else {
                i = (i + g < len) ? i + g : len;
            }
        } else if (r < ind_pm + sub_pm) {
            char c = src[i];
            char nc = alpha[test_rand((unsigned)alen)];
            if (nc == c && alen > 1) nc = alpha[(size_t)(strchr(alpha, c) - alpha + 1) % alen];
            dst[j++] = nc;
            i++;
        } else {
            dst[j++] = src[i++];
        }
    }
    dst[j] = '\0';
    return j;
}

// Differential check: strict AUTO cuts must match cut-free AUTO bit-for-bit;
// WFA, LINEAR, and score-only with cuts must match exact optimal score & rescore.
static void check_pair_all_modes(const char* a, size_t la, const char* b, size_t lb, const scoring_t* sc,
                                 nw_aligner_t* nw) {
    alignment_options_t opt_off, opt_on, opt_wfa;
    alignment_options_default(&opt_off);
    alignment_options_default(&opt_on);
    alignment_options_default(&opt_wfa);
    opt_off.cuts = false;
    opt_on.cuts = true;
    opt_wfa.cuts = true;
    opt_wfa.wfa_align = true;

    alignment_t* r_ref = alignment_create(la + lb + 16);
    alignment_t* r_auto = alignment_create(la + lb + 16);
    alignment_t* r_wfa = alignment_create(la + lb + 16);
    alignment_t* r_lin = alignment_create(la + lb + 16);

    nw->compact = true;
    nw->options = &opt_off;
    needleman_wunsch_align2(a, b, la, lb, sc, nw, r_ref);

    nw->options = &opt_on;
    needleman_wunsch_align2(a, b, la, lb, sc, nw, r_auto);
    ASSERT(alignments_equal(r_auto, r_ref));

    nw->options = &opt_wfa;
    needleman_wunsch_align2(a, b, la, lb, sc, nw, r_wfa);
    ASSERT(r_wfa->score == r_ref->score);
    ASSERT(test_ungapped_equals(r_wfa->result_a, a));
    ASSERT(test_ungapped_equals(r_wfa->result_b, b));
    ASSERT(rescore_global(r_wfa->result_a, r_wfa->result_b, r_wfa->length, sc) == r_ref->score);

    ASSERT(hirschberg_align_opts(a, b, la, lb, sc, &opt_on, r_lin));
    ASSERT(r_lin->score == r_ref->score);
    ASSERT(test_ungapped_equals(r_lin->result_a, a));
    ASSERT(test_ungapped_equals(r_lin->result_b, b));
    ASSERT(rescore_global(r_lin->result_a, r_lin->result_b, r_lin->length, sc) == r_ref->score);

    score_t hsc = 0;
    ASSERT(hirschberg_score_opts(a, b, la, lb, sc, &opt_on, &hsc));
    ASSERT(hsc == r_ref->score);

    alignment_free(r_ref);
    alignment_free(r_auto);
    alignment_free(r_wfa);
    alignment_free(r_lin);
}

static void test_cuts_differential_dna(void) {
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 64;
    nw_aligner_t* nw = needleman_wunsch_new();

    // Four scoring regimes: Waypoint, default DNA, zero gap-open, negative smax
    const int params[4][4] = {
        {0, -4, -6, -2},
        {1, -2, -4, -1},
        {1, -2, 0, -1},
        {-1, -4, -6, -2},
    };

    size_t calls0, hits0, tot0;
    alignment_cuts_counts(&calls0, &hits0, &tot0);

    char* a = malloc(4096);
    char* b = malloc(8192);
    ASSERT(a != NULL && b != NULL);

    for (int p = 0; p < 4; p++) {
        scoring_t sc;
        scoring_init(&sc, params[p][0], params[p][1], params[p][2], params[p][3], false, false, false, false, false,
                     false);
        for (int trial = 0; trial < 20; trial++) {
            size_t la = 120 + test_rand(900);
            test_rand_seq(a, la, "ACGT");
            unsigned sub_pm = (trial % 5 == 0) ? 0 : (trial % 5 == 1) ? 10 : (trial % 5 == 2) ? 25 : 50;
            unsigned ind_pm = (trial % 5 == 0) ? 0 : (trial % 5 == 1) ? 3 : 10;
            int sv = (trial % 4 == 0) ? 40 : (trial % 4 == 1) ? -40 : 0;
            size_t lb = make_mutated(b, a, la, sub_pm, ind_pm, sv, "ACGT");
            // Test both orientations (la <= lb and la > lb)
            check_pair_all_modes(a, la, b, lb, &sc, nw);
            check_pair_all_modes(b, lb, a, la, &sc, nw);
        }
    }

    size_t calls1, hits1, tot1;
    alignment_cuts_counts(&calls1, &hits1, &tot1);
    ASSERT(calls1 > calls0);
    ASSERT(hits1 > hits0);
    ASSERT(tot1 > tot0);

    free(a);
    free(b);
    needleman_wunsch_free(nw);
    alignment_cuts_min_len = saved_min;
}

// Asymmetric substitution scores & case-insensitive DNA
static void test_cuts_asymmetric_and_case(void) {
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 64;
    nw_aligner_t* nw = needleman_wunsch_new();

    // Case-insensitive mixed upper/lower DNA
    scoring_t sc_ci;
    scoring_init(&sc_ci, 2, -3, -5, -1, false, false, false, false, false, false);
    char a[600], b[1200];
    test_rand_seq(a, 500, "ACGT");
    size_t lb = make_mutated(b, a, 500, 15, 5, 25, "ACGT");
    for (size_t i = 0; i < lb; i += 3) b[i] = (char)tolower((unsigned char)b[i]);
    check_pair_all_modes(a, 500, b, lb, &sc_ci, nw);

    // Asymmetric transition/transversion scoring (all matches = +2, A<->G / C<->T = -1, others = -4)
    scoring_t sc_asym;
    scoring_init(&sc_asym, 2, -4, -5, -1, false, false, false, false, false, true);
    scoring_add_mutation(&sc_asym, 'A', 'G', -1);
    scoring_add_mutation(&sc_asym, 'G', 'A', -2); // explicitly asymmetric!
    scoring_add_mutation(&sc_asym, 'C', 'T', -1);
    scoring_add_mutation(&sc_asym, 'T', 'C', -3);
    test_rand_seq(a, 450, "ACGT");
    lb = make_mutated(b, a, 450, 20, 5, -20, "ACGT");
    check_pair_all_modes(a, 450, b, lb, &sc_asym, nw);
    check_pair_all_modes(b, lb, a, 450, &sc_asym, nw);

    needleman_wunsch_free(nw);
    alignment_cuts_min_len = saved_min;
}

// Repeat-rich and tandem-repeat island sequences
static void test_cuts_repeats(void) {
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 64;
    nw_aligner_t* nw = needleman_wunsch_new();
    scoring_t sc;
    scoring_init(&sc, 0, -4, -6, -2, false, false, false, false, false, false);

    // Flank + pure p=7 tandem island + flank
    size_t la = 900;
    char *a = malloc(la + 1), *b = malloc(la * 2 + 256);
    ASSERT(a != NULL && b != NULL);
    if (a == NULL || b == NULL) {
        free(a);
        free(b);
        needleman_wunsch_free(nw);
        alignment_cuts_min_len = saved_min;
        return;
    }
    const char* unit = "ACGTACG";
    test_rand_seq(a, 300, "ACGT");
    for (size_t i = 0; i < 300; i++) a[300 + i] = unit[i % 7];
    test_rand_seq(a + 600, 300, "ACGT");
    a[la] = '\0';

    // Copy with repeat expansion (+35 bp) and 2% flank divergence
    size_t j = make_mutated(b, a, 300, 20, 5, 0, "ACGT");
    for (size_t i = 0; i < 335; i++) b[j++] = unit[i % 7];
    j += make_mutated(b + j, a + 600, 300, 20, 5, 0, "ACGT");
    b[j] = '\0';
    check_pair_all_modes(a, la, b, j, &sc, nw);

    // Pure homopolymer with scattered mismatches & length shift
    for (size_t i = 0; i < 400; i++) a[i] = 'A';
    a[400] = '\0';
    for (size_t i = 0; i < 420; i++) b[i] = (i % 40 == 17) ? 'C' : 'A';
    b[420] = '\0';
    check_pair_all_modes(a, 400, b, 420, &sc, nw);

    free(a);
    free(b);
    needleman_wunsch_free(nw);
    alignment_cuts_min_len = saved_min;
}

// Unsupported scoring options must cleanly decline cut discovery
static void test_cuts_unsupported_decline(void) {
    const size_t saved_min = alignment_cuts_min_len;
    char a[300], b[300];
    test_rand_seq(a, 250, "ACGT");
    memcpy(b, a, 251);
    b[125] = (b[125] == 'A') ? 'C' : 'A';

    alignment_cuts_min_len = 32;
    aln_cut_t* cuts = NULL;
    size_t ncuts = 0;

    // Free start/end gaps
    for (int f = 0; f < 6; f++) {
        scoring_t sc;
        scoring_init(&sc, 1, -2, -4, -1, f == 0, f == 1, f == 2, f == 3, f == 4, f == 5);
        if (f == 5) { // case_sensitive alone IS supported; test no_mismatches instead
            sc.no_mismatches = true;
        }
        sub_table_t t;
        ASSERT(sub_table_build(&t, &sc, a, 250, b, 250));
        ASSERT(!alignment_find_cuts(&t, &sc, a, 250, b, 250, true, 0, &cuts, &ncuts));
        ASSERT(cuts == NULL && ncuts == 0);
        sub_table_free(&t);
    }

    // Positive gap_open and zero gap_extend must decline
    scoring_t sc_pos;
    scoring_init(&sc_pos, 1, -2, 1, -1, false, false, false, false, false, false);
    sub_table_t t;
    ASSERT(sub_table_build(&t, &sc_pos, a, 250, b, 250));
    ASSERT(!alignment_find_cuts(&t, &sc_pos, a, 250, b, 250, true, 0, &cuts, &ncuts));
    sub_table_free(&t);

    scoring_t sc_zext;
    scoring_init(&sc_zext, 1, -2, -4, 0, false, false, false, false, false, false);
    ASSERT(sub_table_build(&t, &sc_zext, a, 250, b, 250));
    ASSERT(!alignment_find_cuts(&t, &sc_zext, a, 250, b, 250, true, 0, &cuts, &ncuts));
    sub_table_free(&t);
    alignment_cuts_min_len = saved_min;
}

// Forced allocation failures inside cut discovery must fall back cleanly without leaks
static void test_cuts_oom(void) {
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 64;
    scoring_t sc;
    scoring_init(&sc, 0, -4, -6, -2, false, false, false, false, false, false);
    char a[320], b[400];
    test_rand_seq(a, 300, "ACGT");
    size_t lb = make_mutated(b, a, 300, 15, 5, 0, "ACGT");

    sub_table_t t;
    ASSERT(sub_table_build(&t, &sc, a, 300, b, lb));
    for (size_t fail_at = 1; fail_at <= 16; fail_at++) {
        aln_cut_t* cuts = NULL;
        size_t ncuts = 0;
        alignment_alloc_fail(fail_at);
        bool ok = alignment_find_cuts(&t, &sc, a, 300, b, lb, true, 0, &cuts, &ncuts);
        alignment_alloc_fail(0);
        if (ok) {
            ASSERT(ncuts >= 3 && cuts != NULL);
            free(cuts);
        } else {
            ASSERT(cuts == NULL && ncuts == 0);
        }
    }
    sub_table_free(&t);
    alignment_cuts_min_len = saved_min;
}

void test_cuts(void) {
    SUITE_START("Certified interior waypoint cuts");
    RUN(test_cuts_tiebreak_strictness());
    RUN(test_cuts_api_contracts());
    RUN(test_cuts_differential_dna());
    RUN(test_cuts_asymmetric_and_case());
    RUN(test_cuts_repeats());
    RUN(test_cuts_unsupported_decline());
    RUN(test_cuts_oom());
    SUITE_END();
}
