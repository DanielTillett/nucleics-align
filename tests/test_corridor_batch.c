/*
 tests/test_corridor_batch.c
 Regression and differential tests for certified per-piece corridor pruning
 (alignment_corridor.c), inter-sequence batch SIMD (alignment_batch.c), and
 the short-pair --scoreonly WFA similarity gate.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 */

#include "test_common.h"
#include "alignment_corridor.h"
#include "alignment_batch.h"

static void gen_mutated_seq(char* a, size_t la, char* b, size_t* lb_out, const char* alph, unsigned int p_sub_pm,
                            unsigned int p_ind_pm, int sv_len, int tandem_p) {
    const unsigned int alen = (unsigned int)strlen(alph);
    if (tandem_p > 0) {
        char motif[16];
        for (int i = 0; i < tandem_p; i++) motif[i] = alph[test_rand(alen)];
        const size_t fl = la / 3;
        for (size_t i = 0; i < la; i++) {
            if (i >= fl && i < la - fl)
                a[i] = motif[(i - fl) % (size_t)tandem_p];
            else
                a[i] = alph[test_rand(alen)];
        }
    } else {
        for (size_t i = 0; i < la; i++) a[i] = alph[test_rand(alen)];
    }
    a[la] = '\0';

    size_t j = 0, i = 0;
    size_t sv_pos = sv_len != 0 ? la / 2 : SIZE_MAX;
    while (i < la) {
        if (i == sv_pos) {
            if (sv_len > 0) {
                i += (size_t)sv_len;
                if (i >= la) break;
            } else {
                for (int k = 0; k < -sv_len; k++) b[j++] = alph[test_rand(alen)];
            }
            sv_pos = SIZE_MAX;
        }
        const unsigned int r = test_rand(1000);
        if (r < p_sub_pm) {
            char c;
            do {
                c = alph[test_rand(alen)];
            } while (alen > 1 && c == a[i]);
            b[j++] = c;
            i++;
        } else if (r < p_sub_pm + p_ind_pm / 2) {
            i++;
        } else if (r < p_sub_pm + p_ind_pm) {
            b[j++] = alph[test_rand(alen)];
            b[j++] = a[i++];
        } else {
            b[j++] = a[i++];
        }
    }
    b[j] = '\0';
    *lb_out = j;
}

static void check_corridor_case(const char* alph, int m, int x, int o, int e, size_t len, unsigned int p_sub_pm,
                                unsigned int p_ind_pm, int sv, int tandem, bool require_corridor) {
    char* a = malloc(len + 16);
    char* b = malloc(2 * len + 1024);
    ASSERT(a != NULL && b != NULL);
    size_t lb = 0;
    gen_mutated_seq(a, len, b, &lb, alph, p_sub_pm, p_ind_pm, sv, tandem);

    scoring_t sc;
    scoring_init(&sc, m, x, o, e, false, false, 0, 0, false, false);

    nw_aligner_t* nw_ref = needleman_wunsch_new();
    nw_aligner_t* nw_cor = needleman_wunsch_new();
    nw_ref->compact = true;
    nw_cor->compact = true;
    alignment_t* res_ref = alignment_create(len + lb + 16);
    alignment_t* res_def = alignment_create(len + lb + 16);
    alignment_t* res_lin = alignment_create(len + lb + 16);

    alignment_options_t opt_ref, opt_cor;
    alignment_options_default(&opt_ref);
    opt_ref.band = false;
    opt_ref.cuts = false;
    opt_ref.max_threads = 2;
    nw_ref->options = &opt_ref;
    needleman_wunsch_align2(a, b, len, lb, &sc, nw_ref, res_ref);

    for (int t = 1; t <= 2; t++) {
        alignment_options_default(&opt_cor);
        opt_cor.cuts = false;
        // A random pair can fit the first band and never enter the corridor.
        // Make a conventional band too wide to pay when testing this path.
        if (require_corridor) opt_cor.band_min_width = MAX2(len, lb);
        if (t == 2) opt_cor.band_wfa_budget = 0; // exercise non-WFA entry too
        opt_cor.max_threads = opt_cor.hb_max_threads = t;
        nw_cor->options = &opt_cor;
        const size_t c0 = alignment_corridor_count();
        needleman_wunsch_align2(a, b, len, lb, &sc, nw_cor, res_def);
        const size_t c1 = alignment_corridor_count();
        (void)c0;
        (void)c1;
        if (require_corridor) ASSERT_STRIPED(c1 > c0);
        // Byte-identical canonical Gotoh traceback required for default mode
        ASSERT(alignments_equal(res_def, res_ref));

        // Exact optimal score and valid alignment for --linear
        ASSERT(hirschberg_align_opts(a, b, len, lb, &sc, &opt_cor, res_lin));
        const size_t c2 = alignment_corridor_count();
        (void)c2;
        if (require_corridor) ASSERT_STRIPED(c2 > c1);
        ASSERT(res_lin->score == res_ref->score);
        ASSERT(test_ungapped_equals(res_lin->result_a, a));
        ASSERT(test_ungapped_equals(res_lin->result_b, b));

        // Exact optimal score for --scoreonly
        score_t sc_only = 0;
        ASSERT(hirschberg_score_checked(a, b, len, lb, &sc, &opt_cor, &sc_only, NULL) == ALN_OK);
        const size_t c3 = alignment_corridor_count();
        (void)c3;
        if (require_corridor) ASSERT_STRIPED(c3 > c2);
        ASSERT(sc_only == res_ref->score);
    }

    alignment_free(res_ref);
    alignment_free(res_def);
    alignment_free(res_lin);
    needleman_wunsch_free(nw_ref);
    needleman_wunsch_free(nw_cor);
    free(a);
    free(b);
}

static void test_corridor_canonical_and_linear(void) {
    // k-mer pigeonhole path (+1/-2/-4/-1, 5% sub + 2% indel, lem1_bw ~ 1500)
    check_corridor_case("ACGT", 1, -2, -4, -1, 18000, 50, 20, 0, 0, true);
    // Myers bit-parallel path (0/-4/-6/-2, 10% error, lem1_bw ~ 2300)
    check_corridor_case("ACGT", 0, -4, -6, -2, 18000, 60, 40, 0, 0, true);
    // Structural deletion and insertion
    check_corridor_case("ACGT", 0, -4, -6, -2, 18000, 50, 30, 350, 0, true);
    check_corridor_case("ACGT", 0, -4, -6, -2, 18000, 50, 30, -350, 0, true);
    // Period-7 tandem repeat island (band width may fall below 1024 on some seeds)
    check_corridor_case("ACGT", 0, -4, -6, -2, 18000, 40, 20, 0, 7, false);
    // Zero gap-open, ambiguous N, exact multiple of 512
    check_corridor_case("ACGT", 2, -3, 0, -2, 16896, 60, 30, 0, 0, true);
    check_corridor_case("ACGTN", 1, -2, -4, -1, 18000, 50, 20, 0, 0, true);
}

static void test_corridor_rejections_and_oom(void) {
    const size_t len = 17000;
    char *a = malloc(len + 1), *b = malloc(len + 1);
    ASSERT(a != NULL && b != NULL);
    test_rand_seq(a, len, "ACGT");
    test_rand_seq(b, len, "ACGT"); // unrelated sequences

    scoring_t sc;
    scoring_init(&sc, 0, -4, -6, -2, false, false, 0, 0, false, false);
    sub_table_t tab;
    ASSERT(sub_table_build(&tab, &sc, a, len, b, len));

    // Unrelated sequences and short sequences must be declined cleanly
    ASSERT(corridor_build(&tab, &sc, b, len, a, len, true, -25000, NULL, 1) == NULL);
    ASSERT(corridor_build(&tab, &sc, b, 1000, a, 1000, true, -500, NULL, 1) == NULL);
    sub_table_free(&tab);

    // Verify hirschberg_align_checked() clears stale result on OOM
    size_t lb = 0;
    char* b2 = malloc(2 * len + 1024);
    ASSERT(b2 != NULL);
    gen_mutated_seq(a, len, b2, &lb, "ACGT", 50, 20, 0, 0);
    alignment_t* res = alignment_create(256);
    alignment_options_t opt;
    alignment_options_default(&opt);
    opt.cuts = false;
    opt.max_threads = opt.hb_max_threads = 1;
    ASSERT(hirschberg_align_checked(a, b2, len, lb, &sc, &opt, res, NULL) == ALN_OK);
    ASSERT(res->length > 0 && res->score < 0);

    // Inject an allocation failure; either it falls back and succeeds with the
    // exact score, or it returns ALN_ERR_NOMEM with a cleared (non-stale) result
    const score_t expected_score = res->score;
    for (size_t k = 1; k <= 12; k++) {
        alignment_alloc_fail(k);
        aln_status_t st = hirschberg_align_checked(a, b2, len, lb, &sc, &opt, res, NULL);
        alignment_alloc_fail(0);
        if (st == ALN_OK) {
            ASSERT(res->score == expected_score);
        } else {
            ASSERT(st == ALN_ERR_NOMEM);
            ASSERT(res->length == 0 && res->score == 0);
            ASSERT(res->result_a[0] == '\0' && res->result_b[0] == '\0');
        }
    }

    alignment_free(res);
    free(b2);
    free(a);
    free(b);
}

static void test_batch_dna_and_edge_cases(void) {
    enum { N = 40 };
    char *a[N], *b[N];
    aln_batch_pair_t pairs[N];
    for (size_t i = 0; i < N; i++) {
        size_t la = (i == 0) ? 0 : (i == 1 ? 1 : 20 + (i * 17) % 400);
        size_t lb = (i == 2) ? 0 : (i == 3 ? 1 : 20 + (i * 29) % 400);
        if (i == 4) {
            la = 2200;
            lb = 2200;
        } // > BATCH_MAX_LEN -> unhandled
        a[i] = malloc(la + 1);
        b[i] = malloc(lb + 1);
        ASSERT(a[i] != NULL && b[i] != NULL);
        test_rand_seq(a[i], la, "ACGT");
        test_rand_seq(b[i], lb, "ACGT");
        // Mix in lowercase on some pairs for case-insensitive scoring
        if (i % 5 == 0 && la > 0) a[i][0] = (char)tolower((unsigned char)a[i][0]);
        pairs[i] = (aln_batch_pair_t){a[i], la, b[i], lb};
    }

    const int schemes[][4] = {
        {1, -2, -4, -1},
        {0, -4, -6, -2},
        {2, -3, 0, -2},
    };
    for (size_t si = 0; si < sizeof(schemes) / sizeof(schemes[0]); si++) {
        scoring_t sc;
        scoring_init(&sc, schemes[si][0], schemes[si][1], schemes[si][2], schemes[si][3], false, false, 0, 0, false,
                     false);
        score_t out1[N], out4[N];
        bool h1[N], h4[N];
        alignment_batch_score_global(pairs, N, &sc, out1, h1, 1);
        alignment_batch_score_global(pairs, N, &sc, out4, h4, 4);

        // Empty and >2048 pairs must stay unhandled
        ASSERT(!h1[0] && !h1[2] && !h1[4]);
        size_t handled_cnt = 0;
        for (size_t i = 0; i < N; i++) {
            ASSERT(h1[i] == h4[i]);
            if (h1[i]) {
                handled_cnt++;
                ASSERT(out1[i] == out4[i]);
                score_t ref = 0;
                ASSERT(hirschberg_score_checked(pairs[i].a, pairs[i].b, pairs[i].len_a, pairs[i].len_b, &sc, NULL, &ref,
                                                NULL) == ALN_OK);
                ASSERT(out1[i] == ref);
            }
        }
        (void)handled_cnt;
        ASSERT_STRIPED(handled_cnt >= 24);
    }

    for (size_t i = 0; i < N; i++) {
        free(a[i]);
        free(b[i]);
    }
}

static void test_batch_blosum62_and_overflow_guard(void) {
    const char* PROT = "ARNDCQEGHILKMFPSTWYV";
    enum { N = 32 };
    char *a[N], *b[N];
    aln_batch_pair_t pairs[N];
    for (size_t i = 0; i < N; i++) {
        const size_t la = 40 + (i * 13) % 260;
        const size_t lb = 40 + (i * 19) % 260;
        a[i] = malloc(la + 1);
        b[i] = malloc(lb + 1);
        ASSERT(a[i] != NULL && b[i] != NULL);
        test_rand_seq(a[i], la, PROT);
        test_rand_seq(b[i], lb, PROT);
        pairs[i] = (aln_batch_pair_t){a[i], la, b[i], lb};
    }

    scoring_t sc;
    scoring_system_BLOSUM62(&sc);
    sc.gap_open = -11;
    sc.gap_extend = -1;

    score_t out[N];
    bool handled[N];
    alignment_batch_score_global(pairs, N, &sc, out, handled, 2);

    size_t handled_cnt = 0;
    for (size_t i = 0; i < N; i++) {
        if (handled[i]) {
            handled_cnt++;
            score_t ref = 0;
            ASSERT(hirschberg_score_checked(pairs[i].a, pairs[i].b, pairs[i].len_a, pairs[i].len_b, &sc, NULL, &ref,
                                            NULL) == ALN_OK);
            ASSERT(out[i] == ref);
        }
    }
    (void)handled_cnt;
    ASSERT_STRIPED(handled_cnt == N);

    // Huge-penalty scoring that would overflow int16_t must stay unhandled
    scoring_t big;
    scoring_init(&big, 500, -500, -500, -500, false, false, 0, 0, false, false);
    alignment_batch_score_global(pairs, N, &big, out, handled, 1);
    for (size_t i = 0; i < N; i++) ASSERT(!handled[i]);

    for (size_t i = 0; i < N; i++) {
        free(a[i]);
        free(b[i]);
    }
}

static void test_scoreonly_wfa_gate(void) {
    scoring_t sc;
    scoring_init(&sc, 1, -2, -4, -1, false, false, 0, 0, false, false);
    nw_aligner_t* nw = needleman_wunsch_new();
    alignment_t* res = alignment_create(4096);
    const size_t lens[] = {16, 60, 150, 300, 1000};
    for (size_t li = 0; li < sizeof(lens) / sizeof(lens[0]); li++) {
        const size_t L = lens[li];
        char *a = malloc(L + 1), *b = malloc(2 * L + 64);
        ASSERT(a != NULL && b != NULL);
        if (!(a != NULL && b != NULL)) abort();
        for (int mode = 0; mode < 2; mode++) {
            test_rand_seq(a, L, "ACGT");
            size_t lb = L;
            if (mode == 0)
                test_rand_seq(b, L, "ACGT");
            else {
                test_mutate(b, a, 50, "ACGT");
                lb = strlen(b);
            }
            score_t hb_sc = 0;
            ASSERT(hirschberg_score_checked(a, b, L, lb, &sc, NULL, &hb_sc, NULL) == ALN_OK);
            needleman_wunsch_align2(a, b, L, lb, &sc, nw, res);
            ASSERT(hb_sc == res->score);
        }
        free(a);
        free(b);
    }
    alignment_free(res);
    needleman_wunsch_free(nw);
}

void test_corridor_batch(void) {
    SUITE_START("Certified corridor and batch SIMD");
    RUN(test_corridor_canonical_and_linear());
    RUN(test_corridor_rejections_and_oom());
    RUN(test_batch_dna_and_edge_cases());
    RUN(test_batch_blosum62_and_overflow_guard());
    RUN(test_scoreonly_wfa_gate());
    SUITE_END();
}
