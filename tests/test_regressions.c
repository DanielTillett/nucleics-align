/*
 tests/test_regressions.c
 url: https://github.com/DanielTillett/nucleics-align
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 Regression tests for bugs fixed in earlier versions
 */

#include "test_common.h"
#include "alignment_cuts.h"
#include "smith_waterman_internal.h"
#include "../benchmarks/bench_fasta.h"

/* Regression tests for overflow bounds, Myers flags, and case-insensitive
   scoring_add_mutation() (the command line parsers' ranges are pinned by
   the fixtures in tests/cli/cases) */
static void test_bug_regressions(void) {
    nw_aligner_t* nw = needleman_wunsch_new();
    alignment_t* aln = alignment_create(256);
    scoring_t scoring;
    aln_error_t err;
    char seq_a[2149], seq_c[2149];
    memset(seq_a, 'A', 2148);
    seq_a[2148] = '\0';
    memset(seq_c, 'C', 2148);
    seq_c[2148] = '\0';

    // Edge scores in [INT_MIN, min) must report ALN_ERR_OVERFLOW
    scoring_init(&scoring, 1, -2, -1000000, -1000000, false, false, false, false, false, true);
    ASSERT(needleman_wunsch_align_checked(seq_a, "A", 2146, 1, &scoring, nw, aln, &err) == ALN_ERR_OVERFLOW);
    ASSERT(needleman_wunsch_align_checked("A", seq_c, 1, 2146, &scoring, nw, aln, &err) == ALN_ERR_OVERFLOW);
    ASSERT(needleman_wunsch_align_checked(seq_a, "C", 2146, 1, &scoring, nw, aln, &err) == ALN_ERR_OVERFLOW);

    // no_mismatches all-indel downward overflow must report ALN_ERR_OVERFLOW
    scoring_init(&scoring, 1, -2, -1000000, -1000000, false, false, false, false, true, true);
    ASSERT(needleman_wunsch_align_checked(seq_a, seq_c, 1100, 1100, &scoring, nw, aln, &err) == ALN_ERR_OVERFLOW);
    ASSERT(needleman_wunsch_align_checked(seq_a, seq_c, 1072, 1072, &scoring, nw, aln, &err) == ALN_ERR_OVERFLOW);

    // Free start gaps on an empty-sequence alignment must not be rejected
    scoring_init(&scoring, 1, -2, -1000000, -1000000, true, false, false, false, false, true);
    ASSERT(needleman_wunsch_align_checked(seq_a, "", 2148, 0, &scoring, nw, aln, &err) == ALN_OK && aln->score == 0);

    // alignment_myers_score() declines unsupported constraint flags
    sub_table_t table;
    score_t s = 0;
    scoring_init(&scoring, 0, -1, 0, -1, false, false, false, false, false, true);
    ASSERT(sub_table_build(&table, &scoring, "AA", 2, "A", 1));
    ASSERT(alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s) && s == -1);
    scoring.no_start_gap_penalty = true;
    ASSERT(!alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s));
    scoring.no_start_gap_penalty = false;
    scoring.no_end_gap_penalty = true;
    ASSERT(!alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s));
    scoring.no_end_gap_penalty = false;
    scoring.no_gaps_in_a = true;
    ASSERT(!alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s));
    scoring.no_gaps_in_a = false;
    scoring.no_gaps_in_b = true;
    ASSERT(!alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s));
    scoring.no_gaps_in_b = false;
    scoring.no_gaps_in_longest = true;
    ASSERT(!alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s));
    scoring.no_gaps_in_longest = false;
    scoring.no_mismatches = true;
    ASSERT(!alignment_myers_score(&table, &scoring, "AA", 2, "A", 1, &s));
    sub_table_free(&table);

    // scoring_add_mutation() normalizes case when !case_sensitive
    scoring_init(&scoring, 1, -2, -4, -1, false, false, false, false, false, false);
    scoring_add_mutation(&scoring, 'A', 'G', 5);
    int sc = 0;
    bool is_match = false;
    scoring_lookup(&scoring, 'a', 'g', &sc, &is_match);
    ASSERT(sc == 5);
    scoring_lookup(&scoring, 'A', 'G', &sc, &is_match);
    ASSERT(sc == 5);
    scoring_lookup(&scoring, 'A', 'g', &sc, &is_match);
    ASSERT(sc == 5);

    needleman_wunsch_free(nw);
    alignment_free(aln);
}

static void test_myers_boundaries(void) {
    scoring_t sc;
    scoring_init(&sc, 0, -1, 0, -1, false, false, false, false, false, true);
    const size_t lens[] = {1, 63, 64, 65, 127, 128, 129, 512, 2048};
    const unsigned int rates[] = {0, 5, 64, 150, 500};
    alignment_options_t opts;
    alignment_options_default(&opts);
    opts.hb_max_threads = 1;
    alignment_t* aln = alignment_create(64);

    for (size_t li = 0; li < sizeof(lens) / sizeof(lens[0]); li++) {
        for (size_t ri = 0; ri < sizeof(rates) / sizeof(rates[0]); ri++) {
            size_t la = lens[li];
            char *a = malloc(la + 1), *b = malloc(la * 2 + 64);
            ASSERT(a && b);
            test_rand_seq(a, la, "ACGT");
            // Rate 0: an exact copy (test_mutate() still makes the odd edit),
            // so edit distance 0 is tried at every word boundary
            if (rates[ri] == 0)
                strcpy(b, a);
            else
                test_mutate(b, a, rates[ri], "ACGT");
            size_t lb = strlen(b);

            sub_table_t tbl;
            ASSERT(sub_table_build(&tbl, &sc, a, la, b, lb));
            score_t ms = 0, bs = 0, hs = 0;
            ASSERT(alignment_myers_score(&tbl, &sc, a, la, b, lb, &ms));
            if (alignment_myers_score_banded(&tbl, &sc, a, la, b, lb, &bs)) ASSERT(bs == ms);
            ASSERT(hirschberg_align_checked(a, b, la, lb, &sc, &opts, aln, NULL) == ALN_OK);
            hs = aln->score;
            ASSERT(ms == hs);
            // Both strings the alignment's length (the scorer stops at the shorter)
            ASSERT(strlen(aln->result_a) == aln->length && strlen(aln->result_b) == aln->length);
            ASSERT(hirschberg_score_alignment(aln->result_a, aln->result_b, &sc) == ms);
            ASSERT(test_ungapped_equals(aln->result_a, a) && test_ungapped_equals(aln->result_b, b));
            sub_table_free(&tbl);
            free(a);
            free(b);
        }
    }

    // Codex row-zero frontier regression: leading gap in b of length K = 128 / 160
    // where block 0's lower bound exceeds K at column 1 while row 0 is still viable.
    {
        const size_t cases[][2] = {{257, 128}, {320, 160}};
        for (size_t ci = 0; ci < 2; ci++) {
            size_t ma = cases[ci][0], pad = cases[ci][1], nb = ma + pad;
            char *a = malloc(ma + 1), *b = malloc(nb + 1);
            ASSERT(a && b);
            memset(a, 'A', ma);
            a[ma] = '\0';
            memset(b, 'C', pad);
            memset(b + pad, 'A', ma);
            b[nb] = '\0';
            sub_table_t tbl;
            ASSERT(sub_table_build(&tbl, &sc, a, ma, b, nb));
            score_t ms = 0, bs = 0;
            ASSERT(alignment_myers_score(&tbl, &sc, a, ma, b, nb, &ms));
            ASSERT(ms == -(score_t)pad);
            ASSERT(alignment_myers_score_banded(&tbl, &sc, a, ma, b, nb, &bs));
            ASSERT(bs == ms);
            sub_table_free(&tbl);
            free(a);
            free(b);
        }
    }
    alignment_free(aln);
}

static void test_strip_col0_and_striped_trace(void) {
    // 1. Codex counterexample: TAA+32*C vs ATA+32*C (+5/-4/-2/-1) with strip_rows=1.
    // The 32-C tail makes width-1 banding eligible (asserting trace_banded == true)
    // while preserving the exact leading-gap tie (-TAA / ATA-) at column 0.
    scoring_t sc;
    scoring_init(&sc, 5, -4, -2, -1, false, false, false, false, false, true);
    alignment_options_t o_scalar, o_band;
    alignment_options_default(&o_scalar);
    o_scalar.striped = false;
    o_scalar.band = false;
    o_scalar.diff = false;
    o_scalar.max_threads = 1;
    alignment_options_default(&o_band);
    o_band.striped = true;
    o_band.band = true;
    o_band.diff = false;
    o_band.band_strip_rows = 1;
    o_band.band_min_width = 1;
    o_band.max_threads = 1;

    char ta[36], tb[36];
    memcpy(ta, "TAA", 3);
    memset(ta + 3, 'C', 32);
    ta[35] = '\0';
    memcpy(tb, "ATA", 3);
    memset(tb + 3, 'C', 32);
    tb[35] = '\0';

    nw_aligner_t *nw1 = needleman_wunsch_new(), *nw2 = needleman_wunsch_new();
    alignment_t *r1 = alignment_create(128), *r2 = alignment_create(128);
    nw1->compact = false;
    nw1->options = &o_scalar;
    nw2->compact = true;
    nw2->options = &o_band;
    ASSERT(needleman_wunsch_align_checked(ta, tb, 35, 35, &sc, nw1, r1, NULL) == ALN_OK);
    ASSERT(needleman_wunsch_align_checked(ta, tb, 35, 35, &sc, nw2, r2, NULL) == ALN_OK);
    ASSERT_STRIPED(nw2->trace_banded); // bands need the striped fill
    ASSERT(r1->score == r2->score);
    ASSERT(strcmp(r1->result_a, r2->result_a) == 0);
    ASSERT(strcmp(r1->result_b, r2->result_b) == 0);

    // 2. Striped vector-order trace (diff8 DNA + diff16 BLOSUM62, 1t & 4t) byte-identical to scalar
    scoring_t sc_dna, sc_b62;
    scoring_init(&sc_dna, 1, -2, -4, -1, false, false, false, false, false, true);
    scoring_system_BLOSUM62(&sc_b62);
    alignment_options_t o_diff1, o_diff4;
    alignment_options_default(&o_diff1);
    o_diff1.striped = true;
    o_diff1.band = false;
    o_diff1.diff = true;
    o_diff1.max_threads = 1;
    alignment_options_default(&o_diff4);
    o_diff4.striped = true;
    o_diff4.band = false;
    o_diff4.diff = true;
    o_diff4.max_threads = 4;
    o_diff4.block_min_cells = 1;
    o_diff4.block_min_cols = 32;

    static const char aa20[] = "ACDEFGHIKLMNPQRSTVWY";
    size_t test_lens[] = {17, 63, 64, 65, 257, 513};
    for (size_t li = 0; li < sizeof(test_lens) / sizeof(test_lens[0]); li++) {
        size_t la = test_lens[li], lb = test_lens[li] + (li % 3) * 7;
        char *a = malloc(la + 1), *b = malloc(lb + 1);
        ASSERT(a && b);
        test_rand_seq(a, la, "ACGT");
        test_rand_seq(b, lb, "ACGT");
        // DNA diff8
        nw1->options = &o_scalar;
        ASSERT(needleman_wunsch_align_checked(a, b, la, lb, &sc_dna, nw1, r1, NULL) == ALN_OK);
        nw2->options = &o_diff1;
        ASSERT(needleman_wunsch_align_checked(a, b, la, lb, &sc_dna, nw2, r2, NULL) == ALN_OK);
        ASSERT_STRIPED(nw2->trace_striped);
        size_t dna_vl = nw2->trace_vl;
        (void)dna_vl; // read only where the striped fill exists
        ASSERT(r1->score == r2->score && strcmp(r1->result_a, r2->result_a) == 0 &&
               strcmp(r1->result_b, r2->result_b) == 0);
        nw2->options = &o_diff4;
        ASSERT(needleman_wunsch_align_checked(a, b, la, lb, &sc_dna, nw2, r2, NULL) == ALN_OK);
        ASSERT_STRIPED(nw2->trace_striped && nw2->trace_vl == dna_vl);
        ASSERT(r1->score == r2->score && strcmp(r1->result_a, r2->result_a) == 0 &&
               strcmp(r1->result_b, r2->result_b) == 0);
        // Protein BLOSUM62 diff16 (ensure 'W' is present so score range forces 16-bit lanes)
        for (size_t i = 0; i < la; i++) a[i] = aa20[test_rand(20)];
        for (size_t i = 0; i < lb; i++) b[i] = aa20[test_rand(20)];
        a[0] = 'W';
        b[0] = 'W';
        nw1->options = &o_scalar;
        ASSERT(needleman_wunsch_align_checked(a, b, la, lb, &sc_b62, nw1, r1, NULL) == ALN_OK);
        nw2->options = &o_diff1;
        ASSERT(needleman_wunsch_align_checked(a, b, la, lb, &sc_b62, nw2, r2, NULL) == ALN_OK);
        ASSERT_STRIPED(nw2->trace_striped && nw2->trace_vl * 2 == dna_vl);
        ASSERT(r1->score == r2->score && strcmp(r1->result_a, r2->result_a) == 0 &&
               strcmp(r1->result_b, r2->result_b) == 0);
        nw2->options = &o_diff4;
        ASSERT(needleman_wunsch_align_checked(a, b, la, lb, &sc_b62, nw2, r2, NULL) == ALN_OK);
        ASSERT_STRIPED(nw2->trace_striped && nw2->trace_vl * 2 == dna_vl);
        ASSERT(r1->score == r2->score && strcmp(r1->result_a, r2->result_a) == 0 &&
               strcmp(r1->result_b, r2->result_b) == 0);
        free(a);
        free(b);
    }
    alignment_free(r1);
    alignment_free(r2);
    needleman_wunsch_free(nw1);
    needleman_wunsch_free(nw2);
}

static void test_perf_audit_regressions(void) {
    // 1. Subsequent SW hits with literal '-' in input must match full matrix SW
    {
        const size_t n = 4096;
        char *a = malloc(n + 1), *b = malloc(n + 1);
        ASSERT(a && b);
        memset(a, 'A', n);
        a[100] = '-';
        a[n] = '\0';
        memset(b, 'A', n);
        b[n] = '\0';
        scoring_t sc;
        scoring_init(&sc, 2, -2, -3, -1, false, false, false, false, false, true);
        alignment_options_t o;
        alignment_options_default(&o);
        o.sw_rect_min_cells = 1;
        sw_aligner_t *sw_full = smith_waterman_new(), *sw_cmp = smith_waterman_new();
        smith_waterman_set_compact(sw_full, false);
        smith_waterman_set_compact(sw_cmp, true);
        smith_waterman_set_options(sw_cmp, &o);
        alignment_t *r1 = alignment_create(n + 64), *r2 = alignment_create(n + 64);
        smith_waterman_align2(a, b, n, n, &sc, sw_full);
        smith_waterman_align2(a, b, n, n, &sc, sw_cmp);
        for (int hit = 0; hit < 2; hit++) {
            int h1 = smith_waterman_fetch(sw_full, r1);
            int h2 = smith_waterman_fetch(sw_cmp, r2);
            ASSERT(h1 == h2 && h1 == 1);
            ASSERT(r1->score == r2->score);
            ASSERT(r1->pos_a == r2->pos_a && r1->pos_b == r2->pos_b);
            ASSERT(strcmp(r1->result_a, r2->result_a) == 0);
            ASSERT(strcmp(r1->result_b, r2->result_b) == 0);
        }
        alignment_free(r1);
        alignment_free(r2);
        smith_waterman_free(sw_full);
        smith_waterman_free(sw_cmp);
        free(a);
        free(b);
    }

    // 2. Huge band_wfa_budget must not overflow/divide-by-zero in Hirschberg or SW
    {
        scoring_t sc;
        scoring_init(&sc, 2, -2, -3, -1, false, false, false, false, false, true);
        alignment_options_t o;
        alignment_options_default(&o);
        o.band_wfa_budget = (size_t)1 << (sizeof(size_t) * 8 - 2);
        score_t score = 0;
        ASSERT(hirschberg_score_opts("ACGTACGT", "ACGTACGT", 8, 8, &sc, &o, &score));
        ASSERT(score == 16);

        o.band_wfa_budget = (size_t)1 << (sizeof(size_t) * 8 - 3);
        o.sw_rect_min_cells = 1;
        sw_aligner_t* sw = smith_waterman_new();
        smith_waterman_set_compact(sw, true);
        smith_waterman_set_options(sw, &o);
        alignment_t* r = alignment_create(64);
        smith_waterman_align("ACGTACGT", "ACGTACGT", &sc, sw);
        ASSERT(smith_waterman_fetch(sw, r) == 1 && r->score == 16);
        alignment_free(r);
        smith_waterman_free(sw);
    }

    // 3. Phase 5 8-bit difference-encoded Hirschberg kernel actually executes
    {
        const size_t n = 512;
        char *a = malloc(n + 1), *b = malloc(n + 1);
        ASSERT(a && b);
        test_rand_seq(a, n, "ACGT");
        memcpy(b, a, n + 1);
        b[10] = (b[10] == 'A') ? 'C' : 'A';
        b[250] = (b[250] == 'G') ? 'T' : 'G';
        scoring_t sc;
        scoring_init(&sc, 1, -2, -4, -1, false, false, false, false, false, true);
        alignment_options_t o;
        alignment_options_default(&o);
        o.hb_max_threads = 1;
        o.band = false;
        size_t before = __atomic_load_n(&hirschberg_diff8_passes, __ATOMIC_RELAXED);
        alignment_t* r = alignment_create(n + 64);
        ASSERT(hirschberg_align_opts(a, b, n, n, &sc, &o, r));
        ASSERT(r->score == (score_t)(n - 2) - 4);
        if (hirschberg_simd_available(&o)) {
            size_t after = __atomic_load_n(&hirschberg_diff8_passes, __ATOMIC_RELAXED);
            ASSERT(after > before);
        }
        alignment_free(r);
        free(a);
        free(b);
    }

    // 4. Banded Myers split row returns neg_val for unreachable columns
    {
        const size_t n = 514, half = 257;
        char a[515];
        memset(a, 'A', n);
        a[n] = '\0';
        scoring_t sc;
        scoring_init(&sc, 0, -1, 0, -1, false, false, false, false, false, true);
        sub_table_t tab = {0};
        ASSERT(sub_table_build(&tab, &sc, a, n, a, n));
        score_t cc[515];
        const score_t neg = -1000000;
        ASSERT(alignment_myers_row_banded(&tab, &sc, a, half, a, n, n, 0, false, neg, cc));
        ASSERT(cc[half] == 0);
        ASSERT(cc[half - 1] == neg);
        ASSERT(cc[half + 1] == neg);
        sub_table_free(&tab);
    }

    // 5. --fastlocal subsequent hits must mask the cells of the actually returned first hit
    //    (this 40-bp fixture produces a non-canonical --fastlocal first hit whose unmasked
    //     cells are overlapped by a later hit if fast_canonical is erroneously left true)
    {
        const char* a = "CATTACACACGCCAGTGAGAACCGGACCTATACCAAACCG";
        const char* b = "CTTTAGACGAGCTACAATCGGACCTATACCAAACCGACGT";
        const size_t na = strlen(a), nb = strlen(b);

        scoring_t sc;
        scoring_init(&sc, 2, -2, -2, -1, false, false, false, false, false, true);
        alignment_options_t o_fast, o_canon;
        alignment_options_default(&o_fast);
        o_fast.sw_rect_min_cells = 1;
        o_fast.sw_fast_rect = true;
        alignment_options_default(&o_canon);
        o_canon.sw_rect_min_cells = 1;
        o_canon.sw_fast_rect = false;

        sw_aligner_t* swf = smith_waterman_new();
        sw_aligner_t* swc = smith_waterman_new();
        smith_waterman_set_compact(swf, true);
        smith_waterman_set_min_score(swf, 1);
        smith_waterman_set_options(swf, &o_fast);
        smith_waterman_set_compact(swc, true);
        smith_waterman_set_min_score(swc, 1);
        smith_waterman_set_options(swc, &o_canon);

        alignment_t* h1 = alignment_create(na + nb + 16);
        alignment_t* hn = alignment_create(na + nb + 16);
        alignment_t* hc = alignment_create(na + nb + 16);
        smith_waterman_align2(a, b, na, nb, &sc, swf);
        smith_waterman_align2(a, b, na, nb, &sc, swc);
        ASSERT(smith_waterman_fetch(swf, h1) == 1 && h1->score > 0);
        ASSERT(smith_waterman_fetch(swc, hc) == 1 && hc->score == h1->score);
        // Confirm the fixture actually triggers a non-canonical --fastlocal path
        ASSERT_STRIPED(strcmp(h1->result_a, hc->result_a) != 0 || strcmp(h1->result_b, hc->result_b) != 0);

        // Record all cells (x, y) visited by the actually returned first hit h1
        const size_t w = na + 1;
        unsigned char* used = calloc((na + 1) * (nb + 1), 1);
        ASSERT(used != NULL);
        size_t x = h1->pos_a, y = h1->pos_b;
        used[y * w + x] = 1;
        for (size_t k = 0; k < h1->length; k++) {
            if (h1->result_a[k] != '-') x++;
            if (h1->result_b[k] != '-') y++;
            used[y * w + x] = 1;
        }

        // Every subsequent hit must share zero cells with h1
        size_t more = 0;
        while (smith_waterman_fetch(swf, hn) == 1) {
            more++;
            x = hn->pos_a;
            y = hn->pos_b;
            ASSERT(!used[y * w + x]);
            for (size_t k = 0; k < hn->length; k++) {
                if (hn->result_a[k] != '-') x++;
                if (hn->result_b[k] != '-') y++;
                ASSERT(!used[y * w + x]);
            }
        }
        ASSERT(more > 0);
        free(used);
        alignment_free(h1);
        alignment_free(hn);
        alignment_free(hc);
        smith_waterman_free(swf);
        smith_waterman_free(swc);
    }

    // 6. OOM during certified cuts or recursive BiWFA must leave result cleared
    //    (length 0, score 0, NUL-terminated empty strings), matching na_global_align contract
    {
        const size_t saved_min = alignment_cuts_min_len;
        alignment_cuts_min_len = 16;

        // 6a. Certified cuts path (via NA_METHOD_AUTO / needleman_wunsch_align_checked)
        const size_t n = 220;
        char a[221], b[221];
        for (size_t i = 0; i < n; i++) a[i] = "ACGT"[(i * 7 + (i / 5)) & 3];
        a[n] = '\0';
        memcpy(b, a, n + 1);
        b[40] = (b[40] == 'A') ? 'C' : 'A';
        b[180] = (b[180] == 'G') ? 'T' : 'G';
        scoring_t sc;
        scoring_init(&sc, 2, -2, -4, -1, false, false, false, false, false, true);
        nw_aligner_t* nw = needleman_wunsch_new();
        nw->compact = true;
        alignment_t* res = alignment_create(64);
        aln_error_t err;
        size_t nomem = 0;
        for (size_t fp = 1; fp <= 40; fp++) {
            alignment_alloc_fail(fp);
            aln_status_t st = needleman_wunsch_align_checked(a, b, n, n, &sc, nw, res, &err);
            alignment_alloc_fail(0);
            if (st == ALN_ERR_NOMEM) {
                nomem++;
                ASSERT(res->length == 0 && res->score == 0);
                ASSERT(res->result_a[0] == '\0' && res->result_b[0] == '\0');
            }
        }
        ASSERT(nomem > 0);

        // 6b. Recursive BiWFA path (len_a + len_b > 2048)
        const size_t wlen = 1100;
        char *wa = malloc(wlen + 1), *wb = malloc(wlen + 1);
        ASSERT(wa != NULL && wb != NULL);
        for (size_t i = 0; i < wlen; i++) wa[i] = "ACGT"[(i * 13 + (i / 7)) & 3];
        wa[wlen] = '\0';
        memcpy(wb, wa, wlen + 1);
        wb[300] = (wb[300] == 'A') ? 'T' : 'A';
        wb[750] = (wb[750] == 'C') ? 'G' : 'C';
        alignment_options_t wo;
        alignment_options_default(&wo);
        wo.cuts = false;
        wo.wfa_align = true;
        wo.wfa_budget = 0;
        wo.linear_fallback = false;
        nw->options = &wo;
        size_t wnomem = 0;
        for (size_t fp = 1; fp <= 40; fp++) {
            alignment_alloc_fail(fp);
            aln_status_t st = needleman_wunsch_align_checked(wa, wb, wlen, wlen, &sc, nw, res, &err);
            alignment_alloc_fail(0);
            if (st == ALN_ERR_NOMEM) {
                wnomem++;
                ASSERT(res->length == 0 && res->score == 0);
                ASSERT(res->result_a[0] == '\0' && res->result_b[0] == '\0');
            }
        }
        ASSERT(wnomem > 0);

        free(wa);
        free(wb);
        alignment_free(res);
        needleman_wunsch_free(nw);
        alignment_cuts_min_len = saved_min;
    }

    // 7. fast_local must decline hits containing literal '-' so cell masking stays exact
    {
        const char* a = "ACGTACGT-TGCAACGTACGTACGT";
        const char* b = "ACGTACGT-TGCAACGTACGTACGT";
        const size_t n = strlen(a);
        scoring_t sc;
        scoring_init(&sc, 2, -2, -3, -1, false, false, false, false, false, true);
        scoring_add_mutation(&sc, '-', '-', 2);
        alignment_options_t o_fast;
        alignment_options_default(&o_fast);
        o_fast.sw_rect_min_cells = 1;
        o_fast.sw_fast_rect = true;
        sw_aligner_t* swf = smith_waterman_new();
        smith_waterman_set_compact(swf, true);
        smith_waterman_set_min_score(swf, 1);
        smith_waterman_set_options(swf, &o_fast);
        alignment_t* h1 = alignment_create(64);
        smith_waterman_align2(a, b, n, n, &sc, swf);
        ASSERT(smith_waterman_fetch(swf, h1) == 1 && h1->score == (score_t)(2 * n));
        ASSERT(swf->fast_hit == false);
        alignment_free(h1);
        smith_waterman_free(swf);
    }
}

static void test_benchmark_headers(void) {
    const size_t lengths[] = {0, 4094, 4095, 4096, 5000, 8190, 8191, 8192, 65536};
    for (size_t i = 0; i < sizeof(lengths) / sizeof(lengths[0]); i++) {
        FILE* f = tmpfile();
        ASSERT(f != NULL);
        if (f == NULL) return;
        fputc('>', f);
        for (size_t j = 0; j < lengths[i]; j++) fputc('x', f);
        fputs(i % 2 ? "\r\n" : "\n", f);
        fputs("12 3\t4\n>next\rignored\n", f);
        for (int j = 0; j < 20000; j++) fputc('5', f);
        fputs("\n>unterminated", f);
        ASSERT(fseek(f, 0, SEEK_SET) == 0);
        size_t len = 0;
        char* data = bench_read_stream(f, &len);
        fclose(f);
        ASSERT(data != NULL && len == 20004 && strncmp(data, "1234", 4) == 0 && strspn(data + 4, "5") == 20000 &&
               data[len] == '\0');
        free(data);
    }

    // A greater-than sign inside a line is data, even at a chunk boundary.
    FILE* f = tmpfile();
    ASSERT(f != NULL);
    if (f == NULL) return;
    for (int j = 0; j < 8192; j++) fputc('x', f);
    fputs(">end", f);
    ASSERT(fseek(f, 0, SEEK_SET) == 0);
    size_t len = 0;
    char* data = bench_read_stream(f, &len);
    fclose(f);
    ASSERT(data != NULL && len == 8196 && strcmp(data + 8192, ">end") == 0);
    free(data);
}

void test_regressions(void) {
    SUITE_START("Regressions");
    RUN(test_benchmark_headers());
    RUN(test_bug_regressions());
    RUN(test_myers_boundaries());
    RUN(test_strip_col0_and_striped_trace());
    RUN(test_perf_audit_regressions());
    SUITE_END();
}
