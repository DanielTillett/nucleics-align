/*
 tests/test_independent.c
 url: https://github.com/DanielTillett/nucleics-align
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE

 Independently-derived unit tests closing edge-case, OOM, and branch-coverage
 gaps across core library modules (alignment, cuts, myers, hirschberg, wfa,
 smith_waterman_rect, scoring_parse, debug).
 */

#include "test_common.h"
#include "alignment_cuts.h"
#include "smith_waterman_internal.h"

/* =========================================================================
 * Independent naive Levenshtein edit-distance DP (unit cost: match=0, mm=-1,
 * gap_open=0, gap_extend=-1) to verify Myers bit-vector scoring.
 * ========================================================================= */
static score_t ref_edit_score(const char* a, size_t m, const char* b, size_t n) {
    size_t* prev = malloc((n + 1) * sizeof(*prev));
    size_t* curr = malloc((n + 1) * sizeof(*curr));
    ASSERT(prev && curr);
    for (size_t j = 0; j <= n; j++) prev[j] = j;
    for (size_t i = 1; i <= m; i++) {
        curr[0] = i;
        for (size_t j = 1; j <= n; j++) {
            size_t cost = (a[i - 1] == b[j - 1]) ? 0 : 1;
            size_t d = prev[j] + 1;
            size_t ins = curr[j - 1] + 1;
            size_t sub = prev[j - 1] + cost;
            size_t best = d < ins ? d : ins;
            if (sub < best) best = sub;
            curr[j] = best;
        }
        size_t* tmp = prev;
        prev = curr;
        curr = tmp;
    }
    score_t ans = -(score_t)prev[n];
    free(prev);
    free(curr);
    return ans;
}

/* =========================================================================
 * 1. Error formatting, debug helpers, and constructor OOM paths
 * ========================================================================= */
static void ind_test_error_format_and_debug(void) {
    const aln_status_t statuses[] = {ALN_OK,           ALN_ERR_NOMEM,   ALN_ERR_TOO_LONG,
                                     ALN_ERR_OVERFLOW, ALN_ERR_SCORING, ALN_ERR_UNSUPPORTED};
    for (size_t i = 0; i < sizeof(statuses) / sizeof(statuses[0]); i++) {
        char* text = NULL;
        size_t len = 0;
        FILE* out = open_memstream(&text, &len);
        ASSERT(out != NULL);
        aln_error_t e = {statuses[i], 'X', 'Y'};
        alignment_fprint_error(out, &e);
        fclose(out);
        if (statuses[i] == ALN_OK)
            ASSERT(len == 0);
        else
            ASSERT(len > 0 && strstr(text, "Error:") != NULL);
        free(text);
    }

    /* alignment_fprint_matrices NULL safety */
    alignment_fprint_matrices(NULL, NULL);

    /* alignment_fprint_spacer: case-insensitive vs case-sensitive */
    scoring_t* sc_ci = calloc(1, sizeof(*sc_ci));
    scoring_t* sc_cs = calloc(1, sizeof(*sc_cs));
    ASSERT(sc_ci && sc_cs);
    scoring_init(sc_ci, 1, -1, -2, -1, false, false, false, false, false, false);
    scoring_init(sc_cs, 1, -1, -2, -1, false, false, false, false, false, true);

    char* text = NULL;
    size_t len = 0;
    FILE* out = open_memstream(&text, &len);
    alignment_fprint_spacer(out, "Aa-C", "aAT-", sc_ci);
    fclose(out);
    ASSERT(strcmp(text, "||  ") == 0);
    free(text);

    text = NULL;
    len = 0;
    out = open_memstream(&text, &len);
    alignment_fprint_spacer(out, "Aa-C", "aAT-", sc_cs);
    fclose(out);
    ASSERT(strcmp(text, "**  ") == 0);
    free(text);

    /* Constructor OOM paths (alignment_try_create, nw_try_new, sw_try_new):
     * verify exact failure when injection fires and functional object when not */
    bool saw_fail = false, saw_ok = false;
    for (size_t k = 1; k <= 6; k++) {
        alignment_alloc_fail(k);
        alignment_t* a = alignment_try_create(64);
        bool fired = (alignment_alloc_fail_pending() == 0);
        alignment_alloc_fail(0);
        if (fired) {
            ASSERT(a == NULL);
            saw_fail = true;
        } else {
            ASSERT(a != NULL && a->capacity >= 64);
            alignment_free(a);
            saw_ok = true;
            break;
        }
    }
    ASSERT(saw_fail && saw_ok);

    saw_fail = false;
    saw_ok = false;
    for (size_t k = 1; k <= 6; k++) {
        alignment_alloc_fail(k);
        nw_aligner_t* nw = needleman_wunsch_try_new();
        bool fired = (alignment_alloc_fail_pending() == 0);
        alignment_alloc_fail(0);
        if (fired) {
            ASSERT(nw == NULL);
            saw_fail = true;
        } else {
            ASSERT(nw != NULL);
            alignment_t* tmp = alignment_create(16);
            needleman_wunsch_align("AC", "AC", sc_cs, nw, tmp);
            ASSERT(tmp->score == 2);
            alignment_free(tmp);
            needleman_wunsch_free(nw);
            saw_ok = true;
            break;
        }
    }
    ASSERT(saw_fail && saw_ok);

    saw_fail = false;
    saw_ok = false;
    for (size_t k = 1; k <= 6; k++) {
        alignment_alloc_fail(k);
        sw_aligner_t* sw = smith_waterman_try_new();
        bool fired = (alignment_alloc_fail_pending() == 0);
        alignment_alloc_fail(0);
        if (fired) {
            ASSERT(sw == NULL);
            saw_fail = true;
        } else {
            ASSERT(sw != NULL);
            alignment_t* tmp = alignment_create(16);
            smith_waterman_align("AC", "AC", sc_cs, sw);
            ASSERT(smith_waterman_fetch(sw, tmp) && tmp->score == 2);
            alignment_free(tmp);
            smith_waterman_free(sw);
            saw_ok = true;
            break;
        }
    }
    ASSERT(saw_fail && saw_ok);

    /* scoring_parse_matrix OOM leaves scoring untouched (reuse heap sc_ci/sc_cs) */
    scoring_init(sc_ci, 1, -1, -4, -1, false, false, false, false, false, false);
    memcpy(sc_cs, sc_ci, sizeof(*sc_ci));
    int line = 0;
    alignment_alloc_fail(1);
    ASSERT(scoring_parse_matrix(sc_ci, " A C\nA 1 -1\nC -1 1\n", 19, &line) == SCORING_PARSE_NOMEM);
    alignment_alloc_fail(0);
    // Compare with a byte-for-byte snapshot, including padding.
    // NOLINTNEXTLINE(bugprone-suspicious-memory-comparison)
    ASSERT(memcmp(sc_ci, sc_cs, sizeof(*sc_ci)) == 0);
    free(sc_ci);
    free(sc_cs);
}

/* =========================================================================
 * 2. Myers bit-vector unit-cost scoring vs independent naive edit DP
 * ========================================================================= */
static void ind_test_myers_vs_naive(void) {
    scoring_t* sc = calloc(1, sizeof(*sc));
    ASSERT(sc);
    scoring_init(sc, 0, -1, 0, -1, false, false, false, false, false, true);

    const size_t lens[] = {0, 1, 2, 63, 64, 65, 127, 128, 129};
    for (size_t i = 0; i < sizeof(lens) / sizeof(lens[0]); i++) {
        for (size_t j = 0; j < sizeof(lens) / sizeof(lens[0]); j++) {
            size_t la = lens[i], lb = lens[j];
            char a[140], b[140];
            test_rand_seq(a, la, "ACGT");
            test_rand_seq(b, lb, "ACGT");
            score_t ref = ref_edit_score(a, la, b, lb);

            sub_table_t tbl;
            ASSERT(sub_table_build(&tbl, sc, a, la, b, lb));
            score_t ms = 0, bs = 0;
            if (la == 0) {
                ASSERT(!alignment_myers_score(&tbl, sc, a, la, b, lb, &ms));
            } else {
                ASSERT(alignment_myers_score(&tbl, sc, a, la, b, lb, &ms));
                ASSERT(ms == ref);
                if (lb > 0 && alignment_myers_score_banded(&tbl, sc, a, la, b, lb, &bs)) ASSERT(bs == ref);
            }
            sub_table_free(&tbl);
        }
    }

    /* OOM in alignment_myers_score and alignment_myers_score_banded */
    char big_a[257], big_b[257];
    test_rand_seq(big_a, 256, "ACGT");
    memcpy(big_b, big_a, 257);
    big_b[10] = (big_b[10] == 'A') ? 'C' : 'A';
    sub_table_t tbl;
    ASSERT(sub_table_build(&tbl, sc, big_a, 256, big_b, 256));
    for (size_t k = 1; k <= 5; k++) {
        score_t s = 0;
        alignment_alloc_fail(k);
        bool ok = alignment_myers_score(&tbl, sc, big_a, 256, big_b, 256, &s);
        alignment_alloc_fail(0);
        if (ok) ASSERT(s == -1);
    }
    for (size_t k = 1; k <= 5; k++) {
        score_t s = 0;
        alignment_alloc_fail(k);
        bool ok = alignment_myers_score_banded(&tbl, sc, big_a, 256, big_b, 256, &s);
        alignment_alloc_fail(0);
        if (ok) ASSERT(s == -1);
    }
    sub_table_free(&tbl);
    free(sc);
}

/* =========================================================================
 * 3. Fast-local Smith-Waterman (smith_waterman_rect.c) edge cases & fallback
 * ========================================================================= */
static void ind_test_sw_fast_local_edges(void) {
    sw_aligner_t* sw = smith_waterman_new();
    sw_aligner_t* ref_sw = smith_waterman_new();
    alignment_t* aln = alignment_create(512);
    alignment_t* ref = alignment_create(512);
    alignment_options_t opts;
    alignment_options_default(&opts);
    opts.sw_fast_rect = true;
    opts.sw_rect_min_cells = 0;
    opts.sw_strip_min_cells = 0;

    /* 3a. No qualifying hit (best < min_score) under fast_local */
    scoring_t* sc = calloc(1, sizeof(*sc));
    scoring_t* b62 = calloc(1, sizeof(*b62));
    ASSERT(sc && b62);
    scoring_init(sc, 2, -3, -4, -1, false, false, false, false, false, true);
    smith_waterman_set_options(sw, &opts);
    smith_waterman_set_compact(sw, true);
    smith_waterman_set_min_score(sw, 50);
    aln_error_t e;
    ASSERT(smith_waterman_align_checked("ACGTACGT", "TGCATGCA", 8, 8, sc, sw, &e) == ALN_OK);
    ASSERT(!smith_waterman_fetch_checked(sw, aln, &e) && e.status == ALN_OK);

    /* 3b. Non-uniform scoring (BLOSUM62) forces fast-local Hirschberg fallback
     *     (BiWFA declines non-uniform scoring; Hirschberg reconstructs the sub-rect) */
    scoring_system_BLOSUM62(b62);
    const char* pa =
        "GGGGMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEHHHHHHGGGG";
    const char* pb =
        "TTTTMKTAYIAKQRQISFVKSGFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQQIAAALEHHHHHHTTTT";
    smith_waterman_set_min_score(sw, 10);
    smith_waterman_set_compact(sw, true);
    smith_waterman_set_options(sw, &opts);
    ASSERT(smith_waterman_align_checked(pa, pb, strlen(pa), strlen(pb), b62, sw, &e) == ALN_OK);
    ASSERT(smith_waterman_fetch_checked(sw, aln, &e) && e.status == ALN_OK);

    smith_waterman_set_min_score(ref_sw, 10);
    smith_waterman_set_compact(ref_sw, false);
    ASSERT(smith_waterman_align_checked(pa, pb, strlen(pa), strlen(pb), b62, ref_sw, &e) == ALN_OK);
    ASSERT(smith_waterman_fetch_checked(ref_sw, ref, &e) && e.status == ALN_OK);
    ASSERT(aln->score == ref->score);
    ASSERT(hirschberg_score_alignment(aln->result_a, aln->result_b, b62) == aln->score);

    /* 3c. alignment_sw_scan with target == 0 (track best score) */
    score_t scan_best = 0;
    size_t bx = 0, by = 0;
#ifdef ALN_STRIPED
    ASSERT(alignment_sw_scan(pa, strlen(pa), pb, strlen(pb), b62, 0, &opts, &scan_best, &bx, &by));
    ASSERT(scan_best == ref->score);
#else
    (void)scan_best;
    (void)bx;
    (void)by;
#endif

    /* 3d. Fast-local OOM sweeps: non-injected control + every ALN_OK must match
     *     exact expected score (199 matches * 2 - 3 = 395) and valid spans */
    char da[201], db[201];
    test_rand_seq(da, 200, "ACGT");
    memcpy(db, da, 201);
    db[100] = (db[100] == 'A') ? 'T' : 'A';
    smith_waterman_set_min_score(sw, 10);
    ASSERT(smith_waterman_align_checked(da, db, 200, 200, sc, sw, &e) == ALN_OK);
    ASSERT(smith_waterman_fetch_checked(sw, aln, &e) && e.status == ALN_OK);
    ASSERT(aln->score == 395);
    ASSERT(aln->pos_a + aln->len_a <= 200 && aln->pos_b + aln->len_b <= 200);
    ASSERT(hirschberg_score_alignment(aln->result_a, aln->result_b, sc) == 395);

    for (size_t k = 1; k <= 25; k++) {
        aln->score = -999999;
        alignment_alloc_fail(k);
        aln_status_t st = smith_waterman_align_checked(da, db, 200, 200, sc, sw, &e);
        if (st == ALN_OK) {
            int got = smith_waterman_fetch_checked(sw, aln, &e);
            if (e.status == ALN_OK) {
                ASSERT(got > 0 && aln->score == 395);
                ASSERT(aln->pos_a + aln->len_a <= 200 && aln->pos_b + aln->len_b <= 200);
                ASSERT(hirschberg_score_alignment(aln->result_a, aln->result_b, sc) == 395);
            } else {
                st = e.status;
            }
        }
        alignment_alloc_fail(0);
        ASSERT(st == ALN_OK || st == ALN_ERR_NOMEM);
    }

    free(sc);
    free(b62);

    alignment_free(aln);
    alignment_free(ref);
    smith_waterman_free(sw);
    smith_waterman_free(ref_sw);
}

/* =========================================================================
 * 4. Cuts edge cases: overlapping match classes, large alphabet, OOM
 * ========================================================================= */
static void ind_test_cuts_edges(void) {
    /* 4a. Overlapping non-identical match classes: 'A' matches {'A','R'},
     *     'G' matches {'G','R'} -> alignment_find_cuts must decline cleanly */
    scoring_t* sc = calloc(1, sizeof(*sc));
    ASSERT(sc);
    scoring_init(sc, 2, -3, -4, -1, false, false, false, false, false, true);
    scoring_add_mutation(sc, 'A', 'R', 2);
    scoring_add_mutation(sc, 'R', 'A', 2);
    scoring_add_mutation(sc, 'G', 'R', 2);
    scoring_add_mutation(sc, 'R', 'G', 2);
    const char *a = "AGACGTACGTAGACGTACGT", *b = "ARGRACGTACGTARGRACGT";
    sub_table_t tbl;
    ASSERT(sub_table_build(&tbl, sc, a, strlen(a), b, strlen(b)));
    aln_cut_t* cuts = NULL;
    size_t ncuts = 0;
    ASSERT(!alignment_find_cuts(&tbl, sc, a, strlen(a), b, strlen(b), false, 2, &cuts, &ncuts));
    free(cuts);
    sub_table_free(&tbl);

    /* 4b. Large alphabet (26 letters, uniform match/mismatch) with automatic k selection */
    const size_t saved_min = alignment_cuts_min_len;
    alignment_cuts_min_len = 64;
    scoring_init(sc, 2, -3, -4, -1, false, false, false, false, false, true);
    static const char alpha26[] = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    char s1[257], s2[257];
    test_rand_seq(s1, 256, alpha26);
    memcpy(s2, s1, 257);
    s2[128] = (s2[128] == 'A') ? 'B' : 'A';
    ASSERT(sub_table_build(&tbl, sc, s1, 256, s2, 256));
    cuts = NULL;
    ncuts = 0;
    bool found = alignment_find_cuts(&tbl, sc, s1, 256, s2, 256, false, 0, &cuts, &ncuts);
    if (found) {
        ASSERT(ncuts > 0);
        for (size_t i = 0; i < ncuts; i++) {
            ASSERT(cuts[i].a <= 256 && cuts[i].b <= 256);
            if (i > 0) ASSERT(cuts[i].a >= cuts[i - 1].a && cuts[i].b >= cuts[i - 1].b);
        }
    }
    free(cuts);
    sub_table_free(&tbl);

    /* 4c. Cuts + NW and Cuts + Hirschberg OOM handling: non-injected control +
     *     verify exact score (255 * 2 - 3 = 507) and reconstruction on every ALN_OK */
    char ca[257], cb[257];
    test_rand_seq(ca, 256, "ACGT");
    memcpy(cb, ca, 257);
    cb[128] = (cb[128] == 'A') ? 'C' : 'A';
    scoring_init(sc, 2, -3, -4, -1, false, false, false, false, false, true);
    alignment_options_t opts;
    alignment_options_default(&opts);
    opts.cuts = true;
    opts.max_threads = opts.hb_max_threads = 1;

    nw_aligner_t* nw = needleman_wunsch_new();
    alignment_t* res = alignment_create(16);
    nw->compact = true;
    nw->options = &opts;

    aln_error_t e;
    ASSERT(needleman_wunsch_align_checked(ca, cb, 256, 256, sc, nw, res, &e) == ALN_OK);
    ASSERT(res->score == 507);
    ASSERT(test_ungapped_equals(res->result_a, ca) && test_ungapped_equals(res->result_b, cb));
    ASSERT(hirschberg_score_alignment(res->result_a, res->result_b, sc) == 507);

    for (size_t k = 1; k <= 30; k++) {
        res->score = -999999;
        alignment_alloc_fail(k);
        aln_status_t st = needleman_wunsch_align_checked(ca, cb, 256, 256, sc, nw, res, &e);
        alignment_alloc_fail(0);
        ASSERT(st == ALN_OK || st == ALN_ERR_NOMEM);
        if (st == ALN_OK) {
            ASSERT(res->score == 507);
            ASSERT(test_ungapped_equals(res->result_a, ca) && test_ungapped_equals(res->result_b, cb));
            ASSERT(hirschberg_score_alignment(res->result_a, res->result_b, sc) == 507);
        }
    }

    ASSERT(hirschberg_align_checked(ca, cb, 256, 256, sc, &opts, res, &e) == ALN_OK);
    ASSERT(res->score == 507);
    for (size_t k = 1; k <= 30; k++) {
        res->score = -999999;
        alignment_alloc_fail(k);
        aln_status_t st = hirschberg_align_checked(ca, cb, 256, 256, sc, &opts, res, &e);
        alignment_alloc_fail(0);
        ASSERT(st == ALN_OK || st == ALN_ERR_NOMEM);
        if (st == ALN_OK) {
            ASSERT(res->score == 507);
            ASSERT(test_ungapped_equals(res->result_a, ca) && test_ungapped_equals(res->result_b, cb));
            ASSERT(hirschberg_score_alignment(res->result_a, res->result_b, sc) == 507);
        }
    }
    needleman_wunsch_free(nw);
    alignment_free(res);
    free(sc);
    alignment_cuts_min_len = saved_min;
}

/* =========================================================================
 * 5. Hirschberg m==1 ins-before-del, BiWFA I-state meeting, positive gap_extend
 * ========================================================================= */
static void ind_test_hirschberg_wfa_and_positive_gaps(void) {
    nw_aligner_t* nw = needleman_wunsch_new();
    alignment_t* nw_aln = alignment_create(64);
    alignment_t* hb_aln = alignment_create(64);

    /* 5a. Hirschberg m == 1 base case where deleting a and inserting b is optimal
     *     (mismatch = -100 forces no match/mismatch column) */
    scoring_t* sc = calloc(1, sizeof(*sc));
    ASSERT(sc);
    scoring_init(sc, 1, -100, -2, -1, false, false, false, false, false, true);
    needleman_wunsch_align("A", "CCC", sc, nw, nw_aln);
    ASSERT(hirschberg_align("A", "CCC", sc, hb_aln));
    ASSERT(hb_aln->score == nw_aln->score);
    /* Hand calculation: gap in a (len 3: -2 - 3 = -5) + gap in b (len 1: -2 - 1 = -3) = -8 */
    ASSERT(hb_aln->score == -8);
    ASSERT(hirschberg_score_alignment(hb_aln->result_a, hb_aln->result_b, sc) == -8);

    /* 5b. Positive gap_extend in Needleman-Wunsch (exercises alignment_nw_score_bounds) */
    scoring_init(sc, 2, -1, 0, 1, false, false, false, false, false, true);
    aln_error_t e;
    ASSERT(needleman_wunsch_align_checked("AC", "GT", 2, 2, sc, nw, nw_aln, &e) == ALN_OK);
    /* Hand calculation: inserting all 2 of b (+2) and deleting all 2 of a (+2) = +4
     * vs 2 mismatches (-2) */
    ASSERT(nw_aln->score == 4);

    /* 5c. BiWFA (> 2048 bp) with a large central insertion in b (meeting in WFA_I state)
     *     and a large central deletion in a (meeting in WFA_D state) */
    scoring_init(sc, 2, -4, -4, -1, false, false, false, false, false, true);
    char* base = malloc(2401);
    char* with_ins = malloc(2601);
    ASSERT(base && with_ins);
    test_rand_seq(base, 2400, "ACGT");
    memcpy(with_ins, base, 1200);
    test_rand_seq(with_ins + 1200, 120, "ACGT");
    memcpy(with_ins + 1320, base + 1200, 1200);
    with_ins[2520] = '\0';

    sub_table_t tbl;
    score_t ref_s = 0;
    /* Insertion in b: |a|=2400, |b|=2520 */
    ASSERT(sub_table_build(&tbl, sc, base, 2400, with_ins, 2520));
    ASSERT(hirschberg_score2(base, with_ins, 2400, 2520, sc, &ref_s));
    ASSERT(alignment_wfa_align(&tbl, sc, base, 2400, with_ins, 2520, 5000000, hb_aln) == ALN_OK);
    ASSERT(hb_aln->score == ref_s);
    ASSERT(hirschberg_score_alignment(hb_aln->result_a, hb_aln->result_b, sc) == ref_s);
    ASSERT(test_ungapped_equals(hb_aln->result_a, base) && test_ungapped_equals(hb_aln->result_b, with_ins));
    sub_table_free(&tbl);

    /* Deletion in a: |a|=2520, |b|=2400 */
    ASSERT(sub_table_build(&tbl, sc, with_ins, 2520, base, 2400));
    ASSERT(hirschberg_score2(with_ins, base, 2520, 2400, sc, &ref_s));
    ASSERT(alignment_wfa_align(&tbl, sc, with_ins, 2520, base, 2400, 5000000, hb_aln) == ALN_OK);
    ASSERT(hb_aln->score == ref_s);
    ASSERT(hirschberg_score_alignment(hb_aln->result_a, hb_aln->result_b, sc) == ref_s);
    ASSERT(test_ungapped_equals(hb_aln->result_a, with_ins) && test_ungapped_equals(hb_aln->result_b, base));
    sub_table_free(&tbl);

    free(sc);
    free(base);
    free(with_ins);
    alignment_free(nw_aln);
    alignment_free(hb_aln);
    needleman_wunsch_free(nw);
}

void test_independent(void) {
    SUITE_START("Independent edge cases & references");
    RUN(ind_test_error_format_and_debug());
    RUN(ind_test_myers_vs_naive());
    RUN(ind_test_sw_fast_local_edges());
    RUN(ind_test_cuts_edges());
    RUN(ind_test_hirschberg_wfa_and_positive_gaps());
    SUITE_END();
}
