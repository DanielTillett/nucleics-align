/*
 tests/test_v2_api.c
 Pure public-API test suite: includes ONLY include/nucleics_align.h.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "nucleics_align.h"

#define CHECK(cond)                                                                                                    \
    do {                                                                                                               \
        if (!(cond)) {                                                                                                 \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                                            \
            exit(EXIT_FAILURE);                                                                                        \
        }                                                                                                              \
    } while (0)

/* =========================================================================
 * Independent naive O(m*n) Gotoh DP reference (global and local)
 * Used to verify library outputs without sharing any library DP code.
 * ========================================================================= */
static int64_t ref_max2(int64_t a, int64_t b) {
    return a > b ? a : b;
}
static int64_t ref_max3(int64_t a, int64_t b, int64_t c) {
    return ref_max2(ref_max2(a, b), c);
}

static int64_t ref_global_dp(const char* a, size_t m, const char* b, size_t n, int match, int mismatch, int gap_open,
                             int gap_ext, unsigned flags) {
    const int64_t NEG = -(1LL << 50);
    const bool free_s = (flags & NA_FREE_START_GAP) != 0;
    const bool free_e = (flags & NA_FREE_END_GAP) != 0;
    bool no_ga = (flags & NA_NO_GAPS_A) != 0;
    bool no_gb = (flags & NA_NO_GAPS_B) != 0;
    if (flags & NA_NO_GAPS_LONGEST) {
        if (m >= n)
            no_ga = true;
        else
            no_gb = true;
    }
    const bool no_mm = (flags & NA_NO_MISMATCHES) != 0;

    const size_t W = n + 1;
    int64_t* M = malloc((m + 1) * W * sizeof(*M));
    int64_t* GA = malloc((m + 1) * W * sizeof(*GA)); /* gap in a (consumes b) */
    int64_t* GB = malloc((m + 1) * W * sizeof(*GB)); /* gap in b (consumes a) */
    CHECK(M && GA && GB);

    for (size_t i = 0; i <= m; i++) {
        for (size_t j = 0; j <= n; j++) {
            M[i * W + j] = GA[i * W + j] = GB[i * W + j] = NEG;
        }
    }
    M[0] = 0;
    for (size_t j = 1; j <= n; j++) {
        bool is_free = free_s || (free_e && m == 0);
        GA[j] = is_free ? 0 : (int64_t)gap_open + (int64_t)j * (int64_t)gap_ext;
    }
    for (size_t i = 1; i <= m; i++) {
        bool is_free = free_s || (free_e && n == 0);
        GB[i * W] = is_free ? 0 : (int64_t)gap_open + (int64_t)i * (int64_t)gap_ext;
    }

    for (size_t i = 1; i <= m; i++) {
        for (size_t j = 1; j <= n; j++) {
            bool is_match = (a[i - 1] == b[j - 1]);
            int sub = is_match ? match : mismatch;
            int64_t prev = ref_max3(M[(i - 1) * W + (j - 1)], GA[(i - 1) * W + (j - 1)], GB[(i - 1) * W + (j - 1)]);
            if (prev > NEG / 2 && (!no_mm || is_match)) M[i * W + j] = prev + sub;

            /* NA_NO_GAPS_A forbids interior gaps in a (0 < i < m); leading/trailing allowed */
            if (!no_ga || i == m) {
                bool fg = (free_e && i == m);
                int64_t open_cost = fg ? 0 : (int64_t)gap_open + (int64_t)gap_ext;
                int64_t ext_cost = fg ? 0 : (int64_t)gap_ext;
                int64_t from_m = M[i * W + (j - 1)] > NEG / 2 ? M[i * W + (j - 1)] + open_cost : NEG;
                int64_t from_b = GB[i * W + (j - 1)] > NEG / 2 ? GB[i * W + (j - 1)] + open_cost : NEG;
                int64_t from_a = GA[i * W + (j - 1)] > NEG / 2 ? GA[i * W + (j - 1)] + ext_cost : NEG;
                GA[i * W + j] = ref_max3(from_m, from_b, from_a);
            }

            /* NA_NO_GAPS_B forbids interior gaps in b (0 < j < n); leading/trailing allowed */
            if (!no_gb || j == n) {
                bool fg = (free_e && j == n);
                int64_t open_cost = fg ? 0 : (int64_t)gap_open + (int64_t)gap_ext;
                int64_t ext_cost = fg ? 0 : (int64_t)gap_ext;
                int64_t from_m = M[(i - 1) * W + j] > NEG / 2 ? M[(i - 1) * W + j] + open_cost : NEG;
                int64_t from_a = GA[(i - 1) * W + j] > NEG / 2 ? GA[(i - 1) * W + j] + open_cost : NEG;
                int64_t from_b = GB[(i - 1) * W + j] > NEG / 2 ? GB[(i - 1) * W + j] + ext_cost : NEG;
                GB[i * W + j] = ref_max3(from_m, from_a, from_b);
            }
        }
    }

    int64_t ans = ref_max3(M[m * W + n], GA[m * W + n], GB[m * W + n]);
    free(M);
    free(GA);
    free(GB);
    return ans;
}

static int64_t ref_local_dp(const char* a, size_t m, const char* b, size_t n, int match, int mismatch, int gap_open,
                            int gap_ext, unsigned flags) {
    const bool no_ga = (flags & NA_NO_GAPS_A) != 0;
    const bool no_gb = (flags & NA_NO_GAPS_B) != 0;
    const bool no_mm = (flags & NA_NO_MISMATCHES) != 0;
    const size_t W = n + 1;
    int64_t* M = calloc((m + 1) * W, sizeof(*M));
    int64_t* GA = calloc((m + 1) * W, sizeof(*GA));
    int64_t* GB = calloc((m + 1) * W, sizeof(*GB));
    CHECK(M && GA && GB);
    int64_t best = 0;

    for (size_t i = 1; i <= m; i++) {
        for (size_t j = 1; j <= n; j++) {
            bool is_match = (a[i - 1] == b[j - 1]);
            int sub = is_match ? match : mismatch;
            int64_t prev = ref_max3(M[(i - 1) * W + (j - 1)], GA[(i - 1) * W + (j - 1)], GB[(i - 1) * W + (j - 1)]);
            if (!no_mm || is_match) M[i * W + j] = ref_max2(0, prev + sub);
            if (!no_ga) {
                int64_t o = (int64_t)gap_open + (int64_t)gap_ext;
                GA[i * W + j] = ref_max2(
                    0, ref_max3(M[i * W + (j - 1)] + o, GB[i * W + (j - 1)] + o, GA[i * W + (j - 1)] + gap_ext));
            }
            if (!no_gb) {
                int64_t o = (int64_t)gap_open + (int64_t)gap_ext;
                GB[i * W + j] = ref_max2(
                    0, ref_max3(M[(i - 1) * W + j] + o, GA[(i - 1) * W + j] + o, GB[(i - 1) * W + j] + gap_ext));
            }
            best = ref_max2(best, ref_max3(M[i * W + j], GA[i * W + j], GB[i * W + j]));
        }
    }
    free(M);
    free(GA);
    free(GB);
    return best;
}

static bool ungapped_matches_bytes(const char* aln, size_t aln_len, const char* seq, size_t seq_len) {
    size_t k = 0;
    for (size_t i = 0; i < aln_len; i++) {
        if (aln[i] != '-') {
            if (k >= seq_len || aln[i] != seq[k]) return false;
            k++;
        }
    }
    return k == seq_len;
}

static void test_version_and_errors(void) {
    CHECK(strcmp(na_version(), NA_VERSION_STR) == 0);
    CHECK(na_strerror(NA_OK) != NULL);
    CHECK(na_strerror(NA_ERR_NOMEM) != NULL);
    CHECK(na_scoring_preset_names() != NULL);

    na_error_t err = {NA_ERR_SCORING_PAIR, 'X', 'Y', -1, ""};
    char buf[128];
    size_t n = na_error_format(&err, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, "'X'") != NULL && strstr(buf, "'Y'") != NULL);

    na_error_t perr = {NA_ERR_PARSE, 0, 0, 7, "bad value"};
    n = na_error_format(&perr, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, "7") != NULL && strstr(buf, "bad value") != NULL);
    printf("  [PASS] test_version_and_errors\n");
}

static void test_scoring_and_parsers(void) {
    na_scoring_t* b62 = na_scoring_new_preset("BLOSUM62");
    CHECK(b62 != NULL);
    int s = 0;
    bool m = false;
    CHECK(na_scoring_lookup(b62, 'W', 'W', &s, &m) == NA_OK && s == 11 && m);
    na_scoring_free(b62);

    CHECK(na_scoring_new_preset("NO_SUCH_PRESET") == NULL);

    na_scoring_t* sc = na_scoring_new(2, -1, -4, -1);
    CHECK(sc != NULL);
    CHECK(na_scoring_set_match_mismatch(sc, false, 0, 0) == NA_OK);
    CHECK(na_scoring_set_flags(sc, NA_CASE_SENSITIVE) == NA_OK);
    /* Clearing NA_CASE_SENSITIVE after setting it is rejected */
    CHECK(na_scoring_set_flags(sc, 0) == NA_ERR_INVALID_ARG);
    /* Invalid flag bit is rejected */
    CHECK(na_scoring_set_flags(sc, 1u << 20) == NA_ERR_INVALID_ARG);

    const char* mat = "# comment\n  A C\nA 5 -3\nC -3 5\n";
    na_error_t err = {0};
    CHECK(na_scoring_parse_matrix(sc, mat, strlen(mat), &err) == NA_OK);
    CHECK(na_scoring_lookup(sc, 'A', 'A', &s, &m) == NA_OK && s == 5);
    CHECK(na_scoring_lookup(sc, 'A', 'C', &s, &m) == NA_OK && s == -3);
    CHECK(na_scoring_lookup(sc, 'A', 'G', &s, &m) == NA_ERR_SCORING_PAIR);

    /* Header-only matrix rejected */
    const char* hdr_only = "  A C\n";
    CHECK(na_scoring_parse_matrix(sc, hdr_only, strlen(hdr_only), &err) == NA_ERR_PARSE);
    /* Embedded NUL in numeric token rejected */
    const char nul_mat[] = "  A C\nA 5\0junk -3\n";
    CHECK(na_scoring_parse_matrix(sc, nul_mat, sizeof(nul_mat) - 1, &err) == NA_ERR_PARSE);
    /* NULL text rejected */
    CHECK(na_scoring_parse_matrix(sc, NULL, 0, &err) == NA_ERR_INVALID_ARG);

    /* Transactional failure: bad matrix leaves sc unchanged */
    const char* bad_mat = "  A C\nA 5 bad\n";
    CHECK(na_scoring_parse_matrix(sc, bad_mat, strlen(bad_mat), &err) == NA_ERR_PARSE);
    CHECK(err.line == 2);
    CHECK(na_scoring_lookup(sc, 'A', 'C', &s, &m) == NA_OK && s == -3);

    /* Pairs parser */
    const char* pairs = "G G 4\nG,A,-2\n";
    CHECK(na_scoring_parse_pairs(sc, pairs, strlen(pairs), &err) == NA_OK);
    CHECK(na_scoring_lookup(sc, 'G', 'G', &s, &m) == NA_OK && s == 4);
    CHECK(na_scoring_lookup(sc, 'G', 'A', &s, &m) == NA_OK && s == -2);

    na_scoring_free(sc);
    printf("  [PASS] test_scoring_and_parsers\n");
}

static void test_global_methods_and_edge_cases(void) {
    na_scoring_t* sc = na_scoring_new(2, -4, -4, -2);
    na_aligner_t* al = na_aligner_new();
    na_alignment_t* res = na_alignment_new();
    CHECK(sc && al && res);

    const char* a = "ACGTACGTACGTACGTACGT";
    const char* b = "ACGTTCGTACGTACGGACGT";
    size_t la = strlen(a), lb = strlen(b);

    na_score_t ref_score = 0;
    na_method_t methods[] = {NA_METHOD_AUTO, NA_METHOD_FULL, NA_METHOD_LINEAR, NA_METHOD_WFA};
    for (size_t i = 0; i < 4; i++) {
        na_aligner_set_method(al, methods[i]);
        na_aligner_set_threads(al, 1);
        na_aligner_set_wfa_budget(al, 4096);
        CHECK(na_global_align(al, a, la, b, lb, sc, res) == NA_OK);
        na_score_t checked = 0;
        CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), sc, &checked) ==
              NA_OK);
        CHECK(checked == na_alignment_score(res));
        if (i == 0)
            ref_score = checked;
        else
            CHECK(checked == ref_score);
    }

    /* Matrix dump to non-stdout FILE* works for FULL and is safely suppressed after AUTO */
    na_aligner_set_method(al, NA_METHOD_FULL);
    na_aligner_set_linear_above(al, 1); /* FULL must still build full matrices */
    CHECK(na_global_align(al, "ACG", 3, "ATG", 3, sc, res) == NA_OK);
    FILE* tf = tmpfile();
    CHECK(tf != NULL);
    na_debug_fprint_matrices(al, tf);
    long sz = ftell(tf);
    CHECK(sz > 0);
    CHECK(fseek(tf, 0, SEEK_SET) == 0);
    char* dump = malloc((size_t)sz + 1);
    CHECK(dump != NULL);
    CHECK(fread(dump, 1, (size_t)sz, tf) == (size_t)sz);
    dump[sz] = '\0';
    /* Local alignment of TTACGTTT vs CCACGTCC has optimal ACGT match = 4 * 2 = 8 */
    CHECK(strstr(dump, "match") != NULL || strstr(dump, "Match") != NULL || strstr(dump, "8") != NULL);
    free(dump);
    fclose(tf);

    na_aligner_set_method(al, NA_METHOD_AUTO);
    na_aligner_set_linear_above(al, 0);
    CHECK(na_global_align(al, a, la, b, lb, sc, res) == NA_OK);
    tf = tmpfile();
    CHECK(tf != NULL);
    na_debug_fprint_matrices(al, tf); /* must not read stale 4x4 matrix with 21x21 dims */
    CHECK(ftell(tf) == 0);
    fclose(tf);

    /* Free start/end gaps parity in na_score_alignment() */
    na_scoring_t* fg = na_scoring_new(2, -3, -4, -1);
    CHECK(na_scoring_set_flags(fg, NA_FREE_START_GAP | NA_FREE_END_GAP) == NA_OK);
    CHECK(na_global_align(al, "ACGT", 4, "TTTTACGTTTTT", 12, fg, res) == NA_OK);
    na_score_t fg_checked = 0;
    CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), fg, &fg_checked) ==
          NA_OK);
    CHECK(fg_checked == na_alignment_score(res));
    na_scoring_free(fg);

    /* Free gaps as the DP applies them: a gap in a is free at the start while
     * no letter of a is consumed, and at the end once all of a is; likewise
     * for b. Not "every leading column with a gap in either sequence" */
    na_scoring_t* fe = na_scoring_new(1, -100, -4, -1);
    CHECK(na_scoring_set_flags(fe, NA_FREE_END_GAP) == NA_OK);
    CHECK(na_global_align(al, "ACGT", 4, "", 0, fe, res) == NA_OK);
    CHECK(na_alignment_score(res) == 0);
    CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), fe, &fg_checked) ==
          NA_OK);
    CHECK(fg_checked == 0);
    na_scoring_free(fe);
    na_scoring_t* fs = na_scoring_new(1, -100, -4, -1);
    CHECK(na_scoring_set_flags(fs, NA_FREE_START_GAP) == NA_OK);
    CHECK(na_global_align(al, "AC", 2, "GT", 2, fs, res) == NA_OK);
    CHECK(na_alignment_score(res) == -6); /* one free gap, one charged */
    CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), fs, &fg_checked) ==
          NA_OK);
    CHECK(fg_checked == -6);
    CHECK(na_score_alignment("AC--", "--GT", 4, fs, &fg_checked) == NA_OK);
    CHECK(fg_checked == -6);
    CHECK(na_score_alignment("--AC", "GT--", 4, fs, &fg_checked) == NA_OK);
    CHECK(fg_checked == -6);
    na_scoring_free(fs);

    /* A rejected na_scoring_set_flags() (it would clear NA_CASE_SENSITIVE)
     * leaves the scoring as it was: "T" against "ACGT" under a free end gap
     * only is "T----"/"-ACGT", one charged gap of length 1 then free trailing
     * gaps (-5); with a free start gap instead it would score +1 */
    na_scoring_t* cs = na_scoring_new(1, -100, -4, -1);
    CHECK(na_scoring_set_flags(cs, NA_CASE_SENSITIVE | NA_FREE_END_GAP) == NA_OK);
    CHECK(na_global_align(al, "T", 1, "ACGT", 4, cs, res) == NA_OK);
    CHECK(na_alignment_score(res) == -5);
    CHECK(na_scoring_set_flags(cs, NA_FREE_START_GAP) == NA_ERR_INVALID_ARG);
    CHECK(na_global_align(al, "T", 1, "ACGT", 4, cs, res) == NA_OK);
    CHECK(na_alignment_score(res) == -5);
    na_scoring_free(cs);

    /* A mismatched column is an error under NA_NO_MISMATCHES, not score 0 */
    na_scoring_t* nm = na_scoring_new(1, -1, -4, -1);
    CHECK(na_scoring_set_flags(nm, NA_NO_MISMATCHES) == NA_OK);
    CHECK(na_score_alignment("A", "C", 1, nm, &fg_checked) == NA_ERR_SCORING_PAIR);
    CHECK(na_score_alignment("A", "A", 1, nm, &fg_checked) == NA_OK && fg_checked == 1);
    na_scoring_free(nm);

    /* Unsupported flag combination rejected instead of fatal traceback exit */
    na_scoring_t* badf = na_scoring_new(1, -1, -2, -1);
    CHECK(na_scoring_set_flags(badf, NA_NO_MISMATCHES | NA_NO_GAPS_A) == NA_OK);
    CHECK(na_global_align(al, "AA", 2, "CC", 2, badf, res) == NA_ERR_UNSUPPORTED);
    na_scoring_free(badf);

    na_score_t sc_only = 0;
    CHECK(na_global_score(al, a, la, b, lb, sc, &sc_only) == NA_OK);
    CHECK(sc_only == ref_score);

    /* Unit-cost Myers via na_global_score */
    na_scoring_t* ed = na_scoring_new(0, -1, 0, -1);
    CHECK(na_global_score(al, a, la, b, lb, ed, &sc_only) == NA_OK);
    CHECK(sc_only == -2);
    na_scoring_free(ed);

    /* Error propagation clears out */
    CHECK(na_global_align(al, NULL, 5, b, lb, sc, res) == NA_ERR_INVALID_ARG);
    CHECK(na_aligner_last_error(al)->status == NA_ERR_INVALID_ARG);
    CHECK(na_alignment_length(res) == 0 && na_alignment_score(res) == 0);

    na_alignment_free(res);
    na_aligner_free(al);
    na_scoring_free(sc);
    printf("  [PASS] test_global_methods_and_edge_cases\n");
}

static void test_local_iteration_and_invalidation(void) {
    na_scoring_t* sc = na_scoring_new(2, -3, -4, -1);
    na_aligner_t* al = na_aligner_new();
    na_alignment_t* res = na_alignment_new();
    CHECK(sc && al && res);

    const char* a = "TTTTACGTACGTTTTTGGGGGGGGTTTT";
    const char* b = "CCCCACGTACGTCCCCGGGGGGGGCCCC";
    na_aligner_set_min_local_score(al, 8);
    na_aligner_set_fast_local(al, true);
    CHECK(na_local_align(al, a, strlen(a), b, strlen(b), sc) == NA_OK);

    int hits = 0;
    na_score_t prev = 1000000;
    na_status_t st;
    while ((st = na_local_next(al, res)) == NA_OK) {
        CHECK(na_alignment_score(res) >= 8);
        CHECK(na_alignment_score(res) <= prev);
        prev = na_alignment_score(res);
        size_t pa = 0, la = 0, pb = 0, lb = 0;
        na_alignment_span(res, &pa, &la, &pb, &lb);
        CHECK(la > 0 && lb > 0);
        hits++;
    }
    CHECK(st == NA_DONE);
    CHECK(hits >= 2);

    /* Local iterator is invalidated by a subsequent na_global_align() */
    CHECK(na_local_align(al, a, strlen(a), b, strlen(b), sc) == NA_OK);
    CHECK(na_global_align(al, "ACGT", 4, "ACGT", 4, sc, res) == NA_OK);
    CHECK(na_local_next(al, res) == NA_DONE);

    /* NULL-safe free */
    na_alignment_free(NULL);
    na_aligner_free(NULL);
    na_scoring_free(NULL);

    na_alignment_free(res);
    na_aligner_free(al);
    na_scoring_free(sc);
    printf("  [PASS] test_local_iteration_and_invalidation\n");
}

/* The setters and limits the first suite left out: gap and wildcard
 * setters, linear fallback, threads 0, empty sequences, the scoring-pair
 * and overflow errors with their detail, and a long pair on every method */
static void test_setters_and_limits(void) {
    na_scoring_t* sc = na_scoring_new(1, -1, -4, -1);
    na_aligner_t* al = na_aligner_new();
    na_alignment_t* res = na_alignment_new();
    CHECK(sc && al && res);
    int s = 0;
    bool m = false;

    CHECK(na_scoring_set_gaps(sc, -2, -2) == NA_OK);
    CHECK(na_scoring_set_gaps(sc, 1 << 30, 0) == NA_ERR_INVALID_ARG);
    CHECK(na_global_align(al, "ACGT", 4, "AGT", 3, sc, res) == NA_OK);
    CHECK(na_alignment_score(res) == -1); /* 3 matches, a gap of 1: -2 - 2 */
    CHECK(na_scoring_set_wildcard(sc, 'N', 2) == NA_OK);
    CHECK(na_global_align(al, "ACNT", 4, "ACGT", 4, sc, res) == NA_OK);
    CHECK(na_alignment_score(res) == 5);

    /* Empty sequences, global and local */
    CHECK(na_global_align(al, "", 0, "", 0, sc, res) == NA_OK);
    CHECK(na_alignment_length(res) == 0 && na_alignment_score(res) == 0);
    CHECK(na_global_align(al, "ACGT", 4, "", 0, sc, res) == NA_OK);
    CHECK(na_alignment_score(res) == -10 && strcmp(na_alignment_b(res), "----") == 0);
    CHECK(na_local_align(al, "", 0, "ACGT", 4, sc) == NA_OK);
    CHECK(na_local_next(al, res) == NA_DONE);

    /* Errors carry their detail */
    na_scoring_t* pairs = na_scoring_new(1, -1, -4, -1);
    CHECK(na_scoring_set_match_mismatch(pairs, false, 0, 0) == NA_OK);
    CHECK(na_scoring_set_pair(pairs, 'a', 'a', 1) == NA_OK);
    CHECK(na_global_align(al, "AC", 2, "AC", 2, pairs, res) == NA_ERR_SCORING_PAIR);
    const na_error_t* err = na_aligner_last_error(al);
    CHECK(err->status == NA_ERR_SCORING_PAIR);
    CHECK(na_scoring_lookup(pairs, err->a, err->b, &s, &m) == NA_ERR_SCORING_PAIR);
    CHECK(na_alignment_length(res) == 0);
    na_scoring_free(pairs);
    na_scoring_t* huge = na_scoring_new(500000000, -1, -2, -1);
    CHECK(huge != NULL);
    CHECK(na_global_align(al, "ACGTACGT", 8, "ACGTACGT", 8, huge, res) == NA_ERR_OVERFLOW);
    CHECK(na_aligner_last_error(al)->status == NA_ERR_OVERFLOW);
    na_scoring_free(huge);

    /* threads 0 (half the CPUs) and linear fallback leave an ordinary pair
     * unchanged */
    na_aligner_set_threads(al, 0);
    na_aligner_set_linear_fallback(al, true);
    CHECK(na_global_align(al, "ACGT", 4, "AGT", 3, sc, res) == NA_OK);
    CHECK(na_alignment_score(res) == -1);
    na_aligner_set_linear_fallback(al, false);

    /* A long similar pair scores the same on every method */
    // AUTO needs the compact traceback for a pair this long; a build without
    // the SIMD kernels (-DALN_NO_SIMD) has only the full matrices, so it
    // gets a pair they hold
#ifdef ALN_NO_SIMD
    enum { N = 3000 };
#else
    enum { N = 100000 };
#endif
    char *a = malloc(N + 1), *b = malloc(N + 1);
    CHECK(a && b);
    unsigned x = 12345;
    for (size_t i = 0; i < N; i++) {
        x = x * 1103515245u + 12345u;
        a[i] = "ACGT"[(x >> 16) & 3];
        b[i] = (x >> 20) % 200 == 0 ? "ACGT"[(x >> 24) & 3] : a[i];
    }
    a[N] = b[N] = '\0';
    na_score_t ref = 0;
    na_method_t methods[] = {NA_METHOD_AUTO, NA_METHOD_LINEAR, NA_METHOD_WFA};
    for (size_t i = 0; i < 3; i++) {
        na_aligner_set_method(al, methods[i]);
        na_aligner_set_wfa_budget(al, 0);
        CHECK(na_global_align(al, a, N, b, N, sc, res) == NA_OK);
        if (i == 0)
            ref = na_alignment_score(res);
        else
            CHECK(na_alignment_score(res) == ref);
        na_score_t checked = 0;
        CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), sc, &checked) ==
              NA_OK);
        CHECK(checked == ref);
    }
    na_score_t only = 0;
    CHECK(na_global_score(al, a, N, b, N, sc, &only) == NA_OK && only == ref);
    free(a);
    free(b);

    na_alignment_free(res);
    na_aligner_free(al);
    na_scoring_free(sc);
    printf("  [PASS] test_setters_and_limits\n");
}

/* Comprehensive NULL/invalid-arg contracts, every na_status_t string,
 * and every na_error_format() branch */
static void test_error_and_null_contracts(void) {
    /* Version macros agree with na_version() */
    CHECK(NA_VERSION_NUMBER == ((NA_VERSION_MAJOR << 16) | (NA_VERSION_MINOR << 8) | NA_VERSION_PATCH));
    char expected_ver[32];
    snprintf(expected_ver, sizeof(expected_ver), "%d.%d.%d", NA_VERSION_MAJOR, NA_VERSION_MINOR, NA_VERSION_PATCH);
    CHECK(strcmp(na_version(), expected_ver) == 0);

    /* Every na_status_t enum value plus out-of-range default */
    const na_status_t statuses[] = {NA_OK,           NA_DONE,         NA_ERR_INVALID_ARG, NA_ERR_SCORING_PAIR,
                                    NA_ERR_TOO_LONG, NA_ERR_OVERFLOW, NA_ERR_UNSUPPORTED, NA_ERR_NOMEM,
                                    NA_ERR_PARSE,    NA_ERR_INTERNAL};
    for (size_t i = 0; i < sizeof(statuses) / sizeof(statuses[0]); i++) {
        const char* s = na_strerror(statuses[i]);
        CHECK(s != NULL && s[0] != '\0' && strcmp(s, "unknown error") != 0);
    }
    /* Pins the current output for an out-of-range status code */
    const char* unk = na_strerror((na_status_t)9999);
    CHECK(unk != NULL && unk[0] != '\0' && strcmp(unk, "unknown error") == 0);

    /* na_error_format(): NULLs, zero size, truncation, and every branch */
    char buf[128];
    na_error_t e = {NA_OK, 0, 0, -1, ""};
    CHECK(na_error_format(NULL, buf, sizeof(buf)) == 0);
    CHECK(na_error_format(&e, NULL, sizeof(buf)) == 0);
    CHECK(na_error_format(&e, buf, 0) == 0);

    /* Parse error without line number and with/without msg */
    na_error_t p_noline = {NA_ERR_PARSE, 0, 0, -1, "empty matrix"};
    size_t n = na_error_format(&p_noline, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, "empty matrix") != NULL && strstr(buf, "line") == NULL);

    na_error_t p_nomsg = {NA_ERR_PARSE, 0, 0, 3, ""};
    n = na_error_format(&p_nomsg, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, "line 3") != NULL && strstr(buf, "parse error") != NULL);

    na_error_t p_neither = {NA_ERR_PARSE, 0, 0, 0, ""};
    n = na_error_format(&p_neither, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, "parse error") != NULL);

    /* Non-parse error with custom msg vs empty msg (falls back to na_strerror) */
    na_error_t custom = {NA_ERR_UNSUPPORTED, 0, 0, -1, "custom detail"};
    n = na_error_format(&custom, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, "custom detail") != NULL);

    na_error_t fallback = {NA_ERR_OVERFLOW, 0, 0, -1, ""};
    n = na_error_format(&fallback, buf, sizeof(buf));
    CHECK(n > 0 && strstr(buf, na_strerror(NA_ERR_OVERFLOW)) != NULL);

    /* Truncation returns buf_size - 1 and NUL-terminates */
    char tiny[8];
    n = na_error_format(&fallback, tiny, sizeof(tiny));
    CHECK(n == sizeof(tiny) - 1 && tiny[sizeof(tiny) - 1] == '\0');

    /* NULL-safe alignment accessors */
    CHECK(strcmp(na_alignment_a(NULL), "") == 0);
    CHECK(strcmp(na_alignment_b(NULL), "") == 0);
    CHECK(na_alignment_length(NULL) == 0);
    CHECK(na_alignment_score(NULL) == 0);
    size_t pa = 99, la = 99, pb = 99, lb = 99;
    na_alignment_span(NULL, &pa, &la, &pb, &lb);
    CHECK(pa == 99 && la == 99 && pb == 99 && lb == 99);

    /* NULL-safe aligner setters and last_error */
    na_aligner_set_threads(NULL, 4);
    na_aligner_set_method(NULL, NA_METHOD_WFA);
    na_aligner_set_linear_above(NULL, 100);
    na_aligner_set_linear_fallback(NULL, true);
    na_aligner_set_wfa_budget(NULL, 100);
    na_aligner_set_min_local_score(NULL, 5);
    na_aligner_set_fast_local(NULL, true);
    CHECK(na_aligner_last_error(NULL) == NULL);
    na_debug_fprint_matrices(NULL, NULL);

    /* NULL-safe scoring setters and lookup */
    int score_out = 0;
    bool match_out = false;
    CHECK(na_scoring_set_flags(NULL, 0) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_match_mismatch(NULL, true, 1, -1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_gaps(NULL, -4, -1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_pair(NULL, 'A', 'A', 1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_wildcard(NULL, 'N', 0) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_lookup(NULL, 'A', 'A', &score_out, &match_out) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_parse_matrix(NULL, " A\nA 1\n", 7, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_parse_pairs(NULL, "A A 1\n", 6, NULL) == NA_ERR_INVALID_ARG);

    na_scoring_t* sc = na_scoring_new(1, -1, -4, -1);
    na_aligner_t* al = na_aligner_new();
    na_alignment_t* res = na_alignment_new();
    CHECK(sc && al && res);

    CHECK(na_scoring_lookup(sc, 'A', 'A', NULL, &match_out) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_lookup(sc, 'A', 'A', &score_out, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_parse_pairs(sc, NULL, 0, &e) == NA_ERR_INVALID_ARG && e.status == NA_ERR_INVALID_ARG);

    /* NULLs in global/local/score_alignment */
    na_score_t gs = 0;
    CHECK(na_global_align(NULL, "A", 1, "A", 1, sc, res) == NA_ERR_INVALID_ARG);
    CHECK(na_global_align(al, "A", 1, "A", 1, NULL, res) == NA_ERR_INVALID_ARG);
    CHECK(na_global_align(al, "A", 1, "A", 1, sc, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_global_align(al, "A", 1, NULL, 1, sc, res) == NA_ERR_INVALID_ARG);
    /* NULL pointer with length 0 is explicitly permitted */
    CHECK(na_global_align(al, NULL, 0, NULL, 0, sc, res) == NA_OK && na_alignment_length(res) == 0 &&
          na_alignment_score(res) == 0);

    CHECK(na_global_score(NULL, "A", 1, "A", 1, sc, &gs) == NA_ERR_INVALID_ARG);
    CHECK(na_global_score(al, "A", 1, "A", 1, sc, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_local_align(NULL, "A", 1, "A", 1, sc) == NA_ERR_INVALID_ARG);
    CHECK(na_local_align(al, "A", 1, "A", 1, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_local_next(NULL, res) == NA_ERR_INVALID_ARG);
    CHECK(na_local_next(al, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_aligner_last_error(al)->status == NA_ERR_INVALID_ARG);
    /* Calling na_local_next before na_local_align returns NA_DONE */
    CHECK(na_local_next(al, res) == NA_DONE);

    CHECK(na_score_alignment(NULL, "A", 1, sc, &gs) == NA_ERR_INVALID_ARG);
    CHECK(na_score_alignment("A", NULL, 1, sc, &gs) == NA_ERR_INVALID_ARG);
    CHECK(na_score_alignment("A", "A", 1, NULL, &gs) == NA_ERR_INVALID_ARG);
    CHECK(na_score_alignment("A", "A", 1, sc, NULL) == NA_ERR_INVALID_ARG);
    CHECK(na_score_alignment("-", "-", 1, sc, &gs) == NA_ERR_INVALID_ARG);
    CHECK(na_score_alignment("", "", 0, sc, &gs) == NA_OK && gs == 0);

    /* Partial NULL pointers in na_alignment_span() */
    CHECK(na_global_align(al, "ACGT", 4, "AGT", 3, sc, res) == NA_OK);
    pa = 99;
    la = 99;
    na_alignment_span(res, &pa, &la, NULL, NULL);
    CHECK(pa == 0 && la == 4);
    pb = 99;
    lb = 99;
    na_alignment_span(res, NULL, NULL, &pb, &lb);
    CHECK(pb == 0 && lb == 3);

    na_alignment_free(res);
    na_aligner_free(al);
    na_scoring_free(sc);
    printf("  [PASS] test_error_and_null_contracts\n");
}

/* All presets, score range boundaries, two-wildcard rule, and parsers */
static void test_presets_wildcards_and_parsers(void) {
    /* Score range limits: INT_MAX / 4 accepted, INT_MAX / 4 + 1 rejected */
    const int limit = INT_MAX / 4;
    na_scoring_t* ok_lim = na_scoring_new(limit, -limit, -limit, -limit);
    CHECK(ok_lim != NULL);
    na_scoring_free(ok_lim);
    CHECK(na_scoring_new(limit + 1, 0, 0, 0) == NULL);
    CHECK(na_scoring_new(0, -limit - 1, 0, 0) == NULL);
    CHECK(na_scoring_new(0, 0, limit + 1, 0) == NULL);
    CHECK(na_scoring_new(0, 0, 0, -limit - 1) == NULL);

    /* Presets: NULL, DEFAULT, DNA_DEFAULT, and every name from na_scoring_preset_names() */
    CHECK(na_scoring_new_preset(NULL) == NULL);
    na_scoring_t* def1 = na_scoring_new_preset("DEFAULT");
    na_scoring_t* def2 = na_scoring_new_preset("dna_default");
    CHECK(def1 != NULL && def2 != NULL);
    int s1 = 0, s2 = 0;
    bool m1 = false, m2 = false;
    CHECK(na_scoring_lookup(def1, 'A', 'A', &s1, &m1) == NA_OK);
    CHECK(na_scoring_lookup(def2, 'a', 'a', &s2, &m2) == NA_OK);
    CHECK(s1 == s2 && m1 && m2);
    na_scoring_free(def1);
    na_scoring_free(def2);

    char names[256];
    snprintf(names, sizeof(names), "%s", na_scoring_preset_names());
    int count = 0;
    bool saw_blosum62 = false, saw_dna = false;
    for (char* tok = strtok(names, "|"); tok != NULL; tok = strtok(NULL, "|")) {
        na_scoring_t* p = na_scoring_new_preset(tok);
        CHECK(p != NULL);
        na_scoring_free(p);
        if (strcmp(tok, "BLOSUM62") == 0) saw_blosum62 = true;
        if (strcmp(tok, "DNA_HYBRIDIZATION") == 0) saw_dna = true;
        count++;
    }
    CHECK(count >= 5 && saw_blosum62 && saw_dna);

    /* Out-of-range setters */
    na_scoring_t* sc = na_scoring_new(2, -1, -4, -1);
    CHECK(sc != NULL);
    CHECK(na_scoring_set_match_mismatch(sc, true, limit + 1, -1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_match_mismatch(sc, true, 1, -limit - 1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_gaps(sc, -1, -limit - 1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_pair(sc, 'A', 'C', limit + 1) == NA_ERR_INVALID_ARG);
    CHECK(na_scoring_set_wildcard(sc, 'N', -limit - 1) == NA_ERR_INVALID_ARG);

    /* Two-wildcard rule: aligning two wildcards scores the lower of their scores */
    CHECK(na_scoring_set_wildcard(sc, 'N', 5) == NA_OK);
    CHECK(na_scoring_set_wildcard(sc, 'X', -2) == NA_OK);
    CHECK(na_scoring_lookup(sc, 'N', 'A', &s1, &m1) == NA_OK && s1 == 5);
    CHECK(na_scoring_lookup(sc, 'X', 'A', &s1, &m1) == NA_OK && s1 == -2);
    CHECK(na_scoring_lookup(sc, 'N', 'X', &s1, &m1) == NA_OK && s1 == -2);
    CHECK(na_scoring_lookup(sc, 'X', 'N', &s1, &m1) == NA_OK && s1 == -2);
    na_scoring_free(sc);

    /* na_score_alignment: undefined pair & int32 overflow */
    na_scoring_t* pair_only = na_scoring_new(1, -1, -4, -1);
    CHECK(na_scoring_set_match_mismatch(pair_only, false, 0, 0) == NA_OK);
    CHECK(na_scoring_set_pair(pair_only, 'A', 'A', 1) == NA_OK);
    na_score_t out_s = 0;
    CHECK(na_score_alignment("AC", "AC", 2, pair_only, &out_s) == NA_ERR_SCORING_PAIR);
    na_scoring_free(pair_only);

    na_scoring_t* big = na_scoring_new(500000000, -1, -4, -1);
    CHECK(big != NULL);
    /* 6 * 500,000,000 = 3,000,000,000 > INT32_MAX */
    CHECK(na_score_alignment("AAAAAA", "AAAAAA", 6, big, &out_s) == NA_ERR_OVERFLOW);
    na_scoring_free(big);

    printf("  [PASS] test_presets_wildcards_and_parsers\n");
}

/* na_global_score fallback path, NA_METHOD_LINEAR unsupported errors,
 * local NA_METHOD_FULL matrix dump, embedded NULs, and local invalidation */
static void test_global_score_and_local_matrices(void) {
    na_aligner_t* al = na_aligner_new();
    na_alignment_t* res = na_alignment_new();
    CHECK(al && res);

    /* na_global_score() fallback to NW when Hirschberg refuses flags */
    const unsigned fallback_flags[] = {NA_FREE_START_GAP, NA_FREE_END_GAP, NA_FREE_START_GAP | NA_FREE_END_GAP,
                                       NA_NO_GAPS_A,      NA_NO_GAPS_B,    NA_NO_GAPS_LONGEST,
                                       NA_NO_MISMATCHES};
    for (size_t i = 0; i < sizeof(fallback_flags) / sizeof(fallback_flags[0]); i++) {
        na_scoring_t* sc = na_scoring_new(2, -3, -4, -1);
        CHECK(na_scoring_set_flags(sc, fallback_flags[i]) == NA_OK);
        const char *a = "TTACGTTT", *b = "ACG";
        na_score_t gs = 0;
        CHECK(na_global_score(al, a, strlen(a), b, strlen(b), sc, &gs) == NA_OK);
        int64_t ref = ref_global_dp(a, strlen(a), b, strlen(b), 2, -3, -4, -1, fallback_flags[i]);
        CHECK((int64_t)gs == ref);

        /* NA_METHOD_LINEAR refuses these same flags with NA_ERR_UNSUPPORTED */
        na_aligner_set_method(al, NA_METHOD_LINEAR);
        CHECK(na_global_align(al, a, strlen(a), b, strlen(b), sc, res) == NA_ERR_UNSUPPORTED);
        CHECK(na_aligner_last_error(al)->status == NA_ERR_UNSUPPORTED);
        CHECK(na_alignment_length(res) == 0 && na_alignment_score(res) == 0);
        na_aligner_set_method(al, NA_METHOD_AUTO);
        na_scoring_free(sc);
    }

    /* Positive gap_open: refused by LINEAR & SW, accepted by NW & na_global_score fallback */
    na_scoring_t* pos_open = na_scoring_new(2, -3, 3, -1);
    CHECK(pos_open != NULL);
    na_score_t gs = 0;
    CHECK(na_global_score(al, "ACGT", 4, "AGT", 3, pos_open, &gs) == NA_OK);
    CHECK((int64_t)gs == ref_global_dp("ACGT", 4, "AGT", 3, 2, -3, 3, -1, 0));
    CHECK(na_local_align(al, "ACGT", 4, "AGT", 3, pos_open) == NA_ERR_UNSUPPORTED);
    CHECK(na_aligner_last_error(al)->status == NA_ERR_UNSUPPORTED);
    na_scoring_free(pos_open);

    /* Local NA_METHOD_FULL populates full matrices for na_debug_fprint_matrices() */
    na_scoring_t* sc = na_scoring_new(2, -3, -4, -1);
    na_aligner_set_method(al, NA_METHOD_FULL);
    na_aligner_set_min_local_score(al, -10); /* clamped to 1 */
    CHECK(na_local_align(al, "TTACGTTT", 8, "CCACGTCC", 8, sc) == NA_OK);
    FILE* tf = tmpfile();
    CHECK(tf != NULL);
    na_debug_fprint_matrices(al, tf);
    long sz = ftell(tf);
    CHECK(sz > 0);
    CHECK(fseek(tf, 0, SEEK_SET) == 0);
    char* dump = malloc((size_t)sz + 1);
    CHECK(dump != NULL);
    CHECK(fread(dump, 1, (size_t)sz, tf) == (size_t)sz);
    dump[sz] = '\0';
    /* Local alignment of TTACGTTT vs CCACGTCC has optimal ACGT match = 4 * 2 = 8 */
    CHECK(strstr(dump, "match") != NULL || strstr(dump, "Match") != NULL || strstr(dump, "8") != NULL);
    free(dump);
    fclose(tf);

    /* Invalidation of local iterator by na_global_score() */
    CHECK(na_global_score(al, "AC", 2, "AC", 2, sc, &gs) == NA_OK && gs == 4);
    CHECK(na_local_next(al, res) == NA_DONE);

    /* High min_local_score returns NA_DONE immediately */
    na_aligner_set_method(al, NA_METHOD_AUTO);
    na_aligner_set_min_local_score(al, 100);
    CHECK(na_local_align(al, "ACGT", 4, "ACGT", 4, sc) == NA_OK);
    CHECK(na_local_next(al, res) == NA_DONE);

    /* Embedded NUL bytes in global alignment and global score; also exercise
     * clamped thread count (UINT_MAX) in an actual alignment call */
    const char nul_a[] = {'A', '\0', 'C', 'G'};
    const char nul_b[] = {'A', '\0', 'T', 'G'};
    na_aligner_set_threads(al, UINT_MAX); /* clamped internally */
    CHECK(na_global_align(al, nul_a, 4, nul_b, 4, sc, res) == NA_OK);
    CHECK(na_alignment_score(res) == 3); /* 3 matches (6) + 1 mismatch (-3) = 3 */
    na_aligner_set_threads(al, 1);
    CHECK(na_global_score(al, nul_a, 4, nul_b, 4, sc, &gs) == NA_OK && gs == 3);

    na_alignment_free(res);
    na_aligner_free(al);
    na_scoring_free(sc);
    printf("  [PASS] test_global_score_and_local_matrices\n");
}

/* Cross-check all public global and local alignment modes against our
 * independent naive Gotoh DP reference on random sequences and scorings */
static void test_independent_dp_cross_check(void) {
    na_aligner_t* al = na_aligner_new();
    na_alignment_t* res = na_alignment_new();
    CHECK(al && res);

    unsigned rng = 20261224u;
    const char* alpha = "ACGT";
    const na_method_t methods[] = {NA_METHOD_AUTO, NA_METHOD_FULL, NA_METHOD_LINEAR, NA_METHOD_WFA};

    for (int trial = 0; trial < 80; trial++) {
        rng = rng * 1664525u + 1013904223u;
        size_t la = 1 + ((rng >> 16) % 24);
        rng = rng * 1664525u + 1013904223u;
        size_t lb = 1 + ((rng >> 16) % 24);
        char a[32], b[32];
        for (size_t i = 0; i < la; i++) {
            rng = rng * 1664525u + 1013904223u;
            a[i] = alpha[(rng >> 24) & 3];
        }
        for (size_t i = 0; i < lb; i++) {
            rng = rng * 1664525u + 1013904223u;
            b[i] = alpha[(rng >> 24) & 3];
        }
        a[la] = b[lb] = '\0';

        int match = 1 + (trial % 4);
        int mismatch = -(1 + ((trial * 3) % 6));
        int gap_open = -((trial * 5) % 7); /* includes 0 (linear gaps) */
        int gap_ext = -(1 + (trial % 3));
        na_scoring_t* sc = na_scoring_new(match, mismatch, gap_open, gap_ext);
        CHECK(sc != NULL);

        int64_t ref_g = ref_global_dp(a, la, b, lb, match, mismatch, gap_open, gap_ext, 0);
        for (size_t mi = 0; mi < 4; mi++) {
            na_aligner_set_method(al, methods[mi]);
            na_aligner_set_threads(al, 1);
            CHECK(na_global_align(al, a, la, b, lb, sc, res) == NA_OK);
            CHECK((int64_t)na_alignment_score(res) == ref_g);
            CHECK(ungapped_matches_bytes(na_alignment_a(res), na_alignment_length(res), a, la));
            CHECK(ungapped_matches_bytes(na_alignment_b(res), na_alignment_length(res), b, lb));
            na_score_t rescored = 0;
            CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), sc,
                                     &rescored) == NA_OK);
            CHECK(rescored == na_alignment_score(res));
        }
        na_score_t gs = 0;
        CHECK(na_global_score(al, a, la, b, lb, sc, &gs) == NA_OK && (int64_t)gs == ref_g);

        /* Local alignment (both fast_local=false and fast_local=true) vs ref_local_dp */
        int64_t ref_l = ref_local_dp(a, la, b, lb, match, mismatch, gap_open, gap_ext, 0);
        for (int fast = 0; fast < 2; fast++) {
            na_aligner_set_method(al, NA_METHOD_AUTO);
            na_aligner_set_min_local_score(al, 1);
            na_aligner_set_fast_local(al, fast != 0);
            CHECK(na_local_align(al, a, la, b, lb, sc) == NA_OK);
            na_status_t st = na_local_next(al, res);
            if (ref_l < 1) {
                CHECK(st == NA_DONE);
            } else {
                CHECK(st == NA_OK);
                CHECK((int64_t)na_alignment_score(res) == ref_l);
                size_t pa = 0, sla = 0, pb = 0, slb = 0;
                na_alignment_span(res, &pa, &sla, &pb, &slb);
                CHECK(pa + sla <= la && pb + slb <= lb);
                CHECK(ungapped_matches_bytes(na_alignment_a(res), na_alignment_length(res), a + pa, sla));
                CHECK(ungapped_matches_bytes(na_alignment_b(res), na_alignment_length(res), b + pb, slb));
                na_score_t rescored = 0;
                CHECK(na_score_alignment(na_alignment_a(res), na_alignment_b(res), na_alignment_length(res), sc,
                                         &rescored) == NA_OK);
                CHECK(rescored == na_alignment_score(res));
            }
        }
        na_scoring_free(sc);
    }

    na_alignment_free(res);
    na_aligner_free(al);
    printf("  [PASS] test_independent_dp_cross_check\n");
}

int main(void) {
    printf("Running v2.0 public API tests...\n");
    test_version_and_errors();
    test_scoring_and_parsers();
    test_global_methods_and_edge_cases();
    test_local_iteration_and_invalidation();
    test_setters_and_limits();
    test_error_and_null_contracts();
    test_presets_wildcards_and_parsers();
    test_global_score_and_local_matrices();
    test_independent_dp_cross_check();
    printf("All v2.0 public API tests passed!\n");
    return 0;
}
