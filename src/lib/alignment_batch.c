/*
 alignment_batch.c
 Inter-sequence SIMD batch global affine-gap scoring for short pairs.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <stdint.h>
#include <pthread.h>

#include "alignment_batch.h"
#include "alignment_macros.h"
#include "alignment_alloc.h"

#if !defined(ALN_NO_SIMD) && (defined(__GNUC__) || defined(__clang__))
#define BATCH_SIMD 1
#if defined(__AVX2__)
#define BATCH_LANES 16
typedef int16_t batch_v16_t __attribute__((vector_size(32)));
#else
#define BATCH_LANES 8
typedef int16_t batch_v16_t __attribute__((vector_size(16)));
#endif
#else
#define BATCH_SIMD 0
#define BATCH_LANES 1
#endif

#if BATCH_SIMD

enum { BATCH_MAX_LEN = 2048, BATCH_MAX_ALPHA = 32, BATCH_MIN16 = -28000 };

// Cheap similarity screen for uniform pairs > 512 bp: similar DNA pairs
// longer than ~512 bp are faster in O(n*d) WFA than quadratic batch DP.
static bool batch_uniform_likely_similar(const char* a, size_t la, const char* b, size_t lb,
                                         const uint8_t char_code[256]) {
    const size_t mx = MAX2(la, lb);
    const size_t diff = la > lb ? la - lb : lb - la;
    if (diff > mx / 4 + 16) return false;
    enum { K = 4, SAMPLES = 16, WIN = 16 };
    size_t hits = 0;
    for (size_t s = 0; s < SAMPLES; s++) {
        const size_t i = ((la - K) * s) / (SAMPLES - 1);
        const size_t ctr = (size_t)(((double)i * (double)(lb - K)) / (double)(la - K));
        const size_t lo = ctr > WIN ? ctr - WIN : 0;
        const size_t hi = MIN2(lb - K, ctr + WIN);
        const uint8_t c0 = char_code[(unsigned char)a[i]];
        const uint8_t c1 = char_code[(unsigned char)a[i + 1]];
        const uint8_t c2 = char_code[(unsigned char)a[i + 2]];
        const uint8_t c3 = char_code[(unsigned char)a[i + 3]];
        for (size_t j = lo; j <= hi; j++) {
            if (char_code[(unsigned char)b[j]] == c0 && char_code[(unsigned char)b[j + 1]] == c1 &&
                char_code[(unsigned char)b[j + 2]] == c2 && char_code[(unsigned char)b[j + 3]] == c3) {
                hits++;
                break;
            }
        }
    }
    return hits >= 5;
}

static inline batch_v16_t b_splat(int16_t x) {
    batch_v16_t v;
    for (int k = 0; k < BATCH_LANES; k++) v[k] = x;
    return v;
}

static inline batch_v16_t b_max(batch_v16_t a, batch_v16_t b) {
    batch_v16_t r;
    for (int k = 0; k < BATCH_LANES; k++) r[k] = a[k] > b[k] ? a[k] : b[k];
    return r;
}

// Inter-sequence SIMD global affine-gap DP for BATCH_LANES independent pairs
// under uniform match/mismatch scoring (DNA/RNA: pure ALU, zero table loads).
static void batch_run_uniform(const uint8_t* A[BATCH_LANES], const size_t la[BATCH_LANES],
                              const uint8_t* B[BATCH_LANES], const size_t lb[BATCH_LANES], size_t max_la, size_t min_la,
                              size_t max_lb, int16_t match_sc, int16_t mis_sc, int16_t gap_open, int16_t gap_ext,
                              batch_v16_t* H, batch_v16_t* GA, batch_v16_t* Bt, score_t out_scores[BATCH_LANES]) {
    const int16_t open_step = (int16_t)(gap_open + gap_ext);
    const batch_v16_t v_min = b_splat(BATCH_MIN16);
    const batch_v16_t v_mis = b_splat(mis_sc);
    const batch_v16_t v_diff = b_splat((int16_t)(match_sc - mis_sc));
    const batch_v16_t v_open = b_splat(open_step);
    const batch_v16_t v_ext = b_splat(gap_ext);

    // Transpose B once into L1-resident vector array (max_lb * sizeof(batch_v16_t))
    for (size_t j = 0; j < max_lb; j++) {
        batch_v16_t bv;
        for (int k = 0; k < BATCH_LANES; k++) bv[k] = j < lb[k] ? (int16_t)B[k][j] : (int16_t)255;
        Bt[j] = bv;
    }

    // Row 0: H[0] = 0, H[j] = gap_open + j * gap_ext, GA[j] = MIN16
    H[0] = b_splat(0);
    GA[0] = v_min;
    for (size_t j = 1; j <= max_lb; j++) {
        H[j] = b_splat((int16_t)(gap_open + (int)j * gap_ext));
        GA[j] = v_min;
    }

    for (size_t i = 1; i <= max_la; i++) {
        batch_v16_t av;
        for (int k = 0; k < BATCH_LANES; k++) av[k] = i <= la[k] ? (int16_t)A[k][i - 1] : (int16_t)254;

        batch_v16_t diag = H[0];
        const batch_v16_t col0 = b_splat((int16_t)(gap_open + (int)i * gap_ext));
        H[0] = col0;
        GA[0] = col0;
        batch_v16_t gb = v_min;
        batch_v16_t prev_left = col0;

        for (size_t j = 1; j <= max_lb; j++) {
            const batch_v16_t prevH = H[j];
            const batch_v16_t eq = (av == Bt[j - 1]);
            const batch_v16_t sub = diag + v_mis + (eq & v_diff);
            diag = prevH;
            const batch_v16_t ga = b_max(GA[j] + v_ext, prevH + v_open);
            GA[j] = ga;
            gb = b_max(gb + v_ext, prev_left + v_open);
            prev_left = b_max(sub, b_max(ga, gb));
            H[j] = prev_left;
        }

        if (i >= min_la) {
            for (int k = 0; k < BATCH_LANES; k++) {
                if (i == la[k]) out_scores[k] = (score_t)H[lb[k]][k];
            }
        }
    }
}

// Dual-chain inter-sequence SIMD global affine-gap DP for 2*BATCH_LANES
// independent pairs simultaneously (hides the 4-cycle gb/prev_left loop-carried
// latency across parallel vector execution units on NEON and AVX2).
static void batch_run_uniform2(const uint8_t* A0[BATCH_LANES], const size_t la0[BATCH_LANES],
                               const uint8_t* B0[BATCH_LANES], const size_t lb0[BATCH_LANES],
                               const uint8_t* A1[BATCH_LANES], const size_t la1[BATCH_LANES],
                               const uint8_t* B1[BATCH_LANES], const size_t lb1[BATCH_LANES], size_t max_la,
                               size_t min_la, size_t max_lb, int16_t match_sc, int16_t mis_sc, int16_t gap_open,
                               int16_t gap_ext, batch_v16_t* H0, batch_v16_t* GA0, batch_v16_t* Bt0, batch_v16_t* H1,
                               batch_v16_t* GA1, batch_v16_t* Bt1, score_t out0[BATCH_LANES],
                               score_t out1[BATCH_LANES]) {
    const int16_t open_step = (int16_t)(gap_open + gap_ext);
    const batch_v16_t v_min = b_splat(BATCH_MIN16);
    const batch_v16_t v_mis = b_splat(mis_sc);
    const batch_v16_t v_diff = b_splat((int16_t)(match_sc - mis_sc));
    const batch_v16_t v_open = b_splat(open_step);
    const batch_v16_t v_ext = b_splat(gap_ext);

    for (size_t j = 0; j < max_lb; j++) {
        batch_v16_t bv0, bv1;
        for (int k = 0; k < BATCH_LANES; k++) {
            bv0[k] = j < lb0[k] ? (int16_t)B0[k][j] : (int16_t)255;
            bv1[k] = j < lb1[k] ? (int16_t)B1[k][j] : (int16_t)255;
        }
        Bt0[j] = bv0;
        Bt1[j] = bv1;
    }

    H0[0] = H1[0] = b_splat(0);
    GA0[0] = GA1[0] = v_min;
    for (size_t j = 1; j <= max_lb; j++) {
        const batch_v16_t init = b_splat((int16_t)(gap_open + (int)j * gap_ext));
        H0[j] = init;
        GA0[j] = v_min;
        H1[j] = init;
        GA1[j] = v_min;
    }

    for (size_t i = 1; i <= max_la; i++) {
        batch_v16_t av0, av1;
        for (int k = 0; k < BATCH_LANES; k++) {
            av0[k] = i <= la0[k] ? (int16_t)A0[k][i - 1] : (int16_t)254;
            av1[k] = i <= la1[k] ? (int16_t)A1[k][i - 1] : (int16_t)254;
        }

        batch_v16_t diag0 = H0[0], diag1 = H1[0];
        const batch_v16_t col0 = b_splat((int16_t)(gap_open + (int)i * gap_ext));
        H0[0] = GA0[0] = col0;
        H1[0] = GA1[0] = col0;
        batch_v16_t gb0 = v_min, gb1 = v_min;
        batch_v16_t pl0 = col0, pl1 = col0;

        for (size_t j = 1; j <= max_lb; j++) {
            const batch_v16_t prevH0 = H0[j];
            const batch_v16_t prevH1 = H1[j];
            const batch_v16_t sub0 = diag0 + v_mis + ((av0 == Bt0[j - 1]) & v_diff);
            const batch_v16_t sub1 = diag1 + v_mis + ((av1 == Bt1[j - 1]) & v_diff);
            diag0 = prevH0;
            diag1 = prevH1;
            const batch_v16_t ga0 = b_max(GA0[j] + v_ext, prevH0 + v_open);
            const batch_v16_t ga1 = b_max(GA1[j] + v_ext, prevH1 + v_open);
            GA0[j] = ga0;
            GA1[j] = ga1;
            gb0 = b_max(gb0 + v_ext, pl0 + v_open);
            gb1 = b_max(gb1 + v_ext, pl1 + v_open);
            pl0 = b_max(sub0, b_max(ga0, gb0));
            pl1 = b_max(sub1, b_max(ga1, gb1));
            H0[j] = pl0;
            H1[j] = pl1;
        }

        if (i >= min_la) {
            for (int k = 0; k < BATCH_LANES; k++) {
                if (i == la0[k]) out0[k] = (score_t)H0[lb0[k]][k];
                if (i == la1[k]) out1[k] = (score_t)H1[lb1[k]][k];
            }
        }
    }
}

// Inter-sequence SIMD global affine-gap DP for BATCH_LANES independent pairs
// under a general substitution matrix (e.g. BLOSUM62, PAM250, DNA with N).
// Uses branchless padded/transposed B codes and contiguous stack load for sv.
static void batch_run_matrix(const uint8_t* A[BATCH_LANES], const size_t la[BATCH_LANES], const uint8_t* B[BATCH_LANES],
                             const size_t lb[BATCH_LANES], size_t max_la, size_t min_la, size_t max_lb,
                             int16_t mat[BATCH_MAX_ALPHA][BATCH_MAX_ALPHA], int16_t gap_open, int16_t gap_ext,
                             batch_v16_t* H, batch_v16_t* GA, uint8_t* Bt_idx, score_t out_scores[BATCH_LANES]) {
    const int16_t open_step = (int16_t)(gap_open + gap_ext);
    const batch_v16_t v_min = b_splat(BATCH_MIN16);
    const batch_v16_t v_open = b_splat(open_step);
    const batch_v16_t v_ext = b_splat(gap_ext);

    for (size_t j = 0; j < max_lb; j++) {
        uint8_t* dst = Bt_idx + j * BATCH_LANES;
        for (int k = 0; k < BATCH_LANES; k++) dst[k] = j < lb[k] ? B[k][j] : 0;
    }

    H[0] = b_splat(0);
    GA[0] = v_min;
    for (size_t j = 1; j <= max_lb; j++) {
        H[j] = b_splat((int16_t)(gap_open + (int)j * gap_ext));
        GA[j] = v_min;
    }

    for (size_t i = 1; i <= max_la; i++) {
        const int16_t* arow[BATCH_LANES];
        for (int k = 0; k < BATCH_LANES; k++) {
            const uint8_t ca = i <= la[k] ? A[k][i - 1] : 0;
            arow[k] = mat[ca];
        }

        batch_v16_t diag = H[0];
        const batch_v16_t col0 = b_splat((int16_t)(gap_open + (int)i * gap_ext));
        H[0] = col0;
        GA[0] = col0;
        batch_v16_t gb = v_min;
        batch_v16_t prev_left = col0;

        for (size_t j = 1; j <= max_lb; j++) {
            const batch_v16_t prevH = H[j];
            const uint8_t* brow = Bt_idx + (j - 1) * BATCH_LANES;
            _Alignas(sizeof(batch_v16_t)) int16_t sv_arr[BATCH_LANES];
            for (int k = 0; k < BATCH_LANES; k++) sv_arr[k] = arow[k][brow[k]];
            batch_v16_t sv;
            __builtin_memcpy(&sv, sv_arr, sizeof(sv));
            const batch_v16_t sub = diag + sv;
            diag = prevH;
            const batch_v16_t ga = b_max(GA[j] + v_ext, prevH + v_open);
            GA[j] = ga;
            gb = b_max(gb + v_ext, prev_left + v_open);
            prev_left = b_max(sub, b_max(ga, gb));
            H[j] = prev_left;
        }

        if (i >= min_la) {
            for (int k = 0; k < BATCH_LANES; k++) {
                if (i == la[k]) out_scores[k] = (score_t)H[lb[k]][k];
            }
        }
    }
}

typedef struct {
    size_t idx;
    size_t la, lb;
} batch_item_t;

static int batch_item_cmp(const void* p1, const void* p2) {
    const batch_item_t *a = p1, *b = p2;
    if (a->la != b->la) return a->la < b->la ? -1 : 1;
    if (a->lb != b->lb) return a->lb < b->lb ? -1 : 1;
    return a->idx < b->idx ? -1 : (a->idx > b->idx ? 1 : 0);
}

typedef struct {
    const aln_batch_pair_t* pairs;
    const batch_item_t* items;
    size_t g_lo, g_hi; // group range [g_lo .. g_hi), each group = BATCH_LANES items
    const uint8_t* char_code;
    bool uniform;
    int16_t match_sc, mis_sc, gap_open, gap_ext;
    int16_t mat[BATCH_MAX_ALPHA][BATCH_MAX_ALPHA];
    score_t* scores_out;
    bool* handled_out;
} batch_worker_t;

static void* batch_worker_fn(void* arg) {
    batch_worker_t* w = arg;
    if (w->g_lo >= w->g_hi) return NULL;

    batch_v16_t* H = aln_aligned_alloc(sizeof(batch_v16_t), 2 * (BATCH_MAX_LEN + 1) * sizeof(batch_v16_t));
    batch_v16_t* GA = aln_aligned_alloc(sizeof(batch_v16_t), 2 * (BATCH_MAX_LEN + 1) * sizeof(batch_v16_t));
    batch_v16_t* Bt =
        w->uniform ? aln_aligned_alloc(sizeof(batch_v16_t), 2 * BATCH_MAX_LEN * sizeof(batch_v16_t)) : NULL;
    uint8_t* Bt_idx = !w->uniform ? aln_malloc((size_t)BATCH_MAX_LEN * BATCH_LANES) : NULL;
    uint8_t* enc_a = aln_malloc(2 * (size_t)BATCH_LANES * BATCH_MAX_LEN);
    uint8_t* enc_b = aln_malloc(2 * (size_t)BATCH_LANES * BATCH_MAX_LEN);
    if (H == NULL || GA == NULL || (w->uniform && Bt == NULL) || (!w->uniform && Bt_idx == NULL) || enc_a == NULL ||
        enc_b == NULL) {
        free(H);
        free(GA);
        free(Bt);
        free(Bt_idx);
        free(enc_a);
        free(enc_b);
        return NULL;
    }

    const uint8_t* cmap = w->char_code;
    size_t g = w->g_lo;
    if (w->uniform) {
        batch_v16_t* H1 = H + (BATCH_MAX_LEN + 1);
        batch_v16_t* GA1 = GA + (BATCH_MAX_LEN + 1);
        batch_v16_t* Bt1 = Bt + BATCH_MAX_LEN;
        for (; g + 2 <= w->g_hi; g += 2) {
            const size_t b0 = g * BATCH_LANES, b1 = (g + 1) * BATCH_LANES;
            const uint8_t *A0[BATCH_LANES], *B0[BATCH_LANES];
            const uint8_t *A1[BATCH_LANES], *B1[BATCH_LANES];
            size_t la0[BATCH_LANES], lb0[BATCH_LANES];
            size_t la1[BATCH_LANES], lb1[BATCH_LANES];
            size_t max_la = 0, min_la = SIZE_MAX, max_lb = 0;

            for (int k = 0; k < BATCH_LANES; k++) {
                const aln_batch_pair_t* p0 = &w->pairs[w->items[b0 + (size_t)k].idx];
                const aln_batch_pair_t* p1 = &w->pairs[w->items[b1 + (size_t)k].idx];
                la0[k] = p0->len_a;
                lb0[k] = p0->len_b;
                la1[k] = p1->len_a;
                lb1[k] = p1->len_b;
                if (la0[k] > max_la) max_la = la0[k];
                if (la1[k] > max_la) max_la = la1[k];
                if (la0[k] < min_la) min_la = la0[k];
                if (la1[k] < min_la) min_la = la1[k];
                if (lb0[k] > max_lb) max_lb = lb0[k];
                if (lb1[k] > max_lb) max_lb = lb1[k];
                uint8_t* ea0 = enc_a + (size_t)k * BATCH_MAX_LEN;
                uint8_t* eb0 = enc_b + (size_t)k * BATCH_MAX_LEN;
                uint8_t* ea1 = enc_a + (size_t)(BATCH_LANES + k) * BATCH_MAX_LEN;
                uint8_t* eb1 = enc_b + (size_t)(BATCH_LANES + k) * BATCH_MAX_LEN;
                for (size_t i = 0; i < la0[k]; i++) ea0[i] = cmap[(unsigned char)p0->a[i]];
                for (size_t j = 0; j < lb0[k]; j++) eb0[j] = cmap[(unsigned char)p0->b[j]];
                for (size_t i = 0; i < la1[k]; i++) ea1[i] = cmap[(unsigned char)p1->a[i]];
                for (size_t j = 0; j < lb1[k]; j++) eb1[j] = cmap[(unsigned char)p1->b[j]];
                A0[k] = ea0;
                B0[k] = eb0;
                A1[k] = ea1;
                B1[k] = eb1;
            }
            score_t out0[BATCH_LANES] = {0}, out1[BATCH_LANES] = {0};
            batch_run_uniform2(A0, la0, B0, lb0, A1, la1, B1, lb1, max_la, min_la, max_lb, w->match_sc, w->mis_sc,
                               w->gap_open, w->gap_ext, H, GA, Bt, H1, GA1, Bt1, out0, out1);
            for (int k = 0; k < BATCH_LANES; k++) {
                const size_t i0 = w->items[b0 + (size_t)k].idx;
                const size_t i1 = w->items[b1 + (size_t)k].idx;
                w->scores_out[i0] = out0[k];
                w->handled_out[i0] = true;
                w->scores_out[i1] = out1[k];
                w->handled_out[i1] = true;
            }
        }
    }
    for (; g < w->g_hi; g++) {
        const size_t base = g * BATCH_LANES;
        const uint8_t *A[BATCH_LANES], *B[BATCH_LANES];
        size_t la[BATCH_LANES], lb[BATCH_LANES];
        size_t max_la = 0, min_la = SIZE_MAX, max_lb = 0;

        for (int k = 0; k < BATCH_LANES; k++) {
            const size_t idx = w->items[base + (size_t)k].idx;
            const aln_batch_pair_t* pr = &w->pairs[idx];
            la[k] = pr->len_a;
            lb[k] = pr->len_b;
            if (la[k] > max_la) max_la = la[k];
            if (la[k] < min_la) min_la = la[k];
            if (lb[k] > max_lb) max_lb = lb[k];
            uint8_t* ea = enc_a + (size_t)k * BATCH_MAX_LEN;
            uint8_t* eb = enc_b + (size_t)k * BATCH_MAX_LEN;
            for (size_t i = 0; i < la[k]; i++) ea[i] = cmap[(unsigned char)pr->a[i]];
            for (size_t j = 0; j < lb[k]; j++) eb[j] = cmap[(unsigned char)pr->b[j]];
            A[k] = ea;
            B[k] = eb;
        }

        score_t out[BATCH_LANES] = {0};
        if (w->uniform) {
            batch_run_uniform(A, la, B, lb, max_la, min_la, max_lb, w->match_sc, w->mis_sc, w->gap_open, w->gap_ext, H,
                              GA, Bt, out);
        } else {
            batch_run_matrix(A, la, B, lb, max_la, min_la, max_lb, w->mat, w->gap_open, w->gap_ext, H, GA, Bt_idx, out);
        }
        for (int k = 0; k < BATCH_LANES; k++) {
            const size_t idx = w->items[base + (size_t)k].idx;
            w->scores_out[idx] = out[k];
            w->handled_out[idx] = true;
        }
    }

    free(H);
    free(GA);
    free(Bt);
    free(Bt_idx);
    free(enc_a);
    free(enc_b);
    return NULL;
}

#endif /* BATCH_SIMD */

void alignment_batch_score_global(const aln_batch_pair_t* pairs, size_t n, const scoring_t* scoring,
                                  score_t* scores_out, bool* handled_out, unsigned int threads) {
    memset(handled_out, 0, n * sizeof(bool));
#if !BATCH_SIMD
    (void)pairs;
    (void)scoring;
    (void)scores_out;
    (void)threads;
#else
    if (n < (size_t)BATCH_LANES || scoring == NULL) return;
    if (scoring->gap_open > 0 || scoring->gap_extend > 0 || scoring->no_start_gap_penalty ||
        scoring->no_end_gap_penalty || scoring->no_mismatches || scoring->no_gaps_in_a || scoring->no_gaps_in_b ||
        scoring->no_gaps_in_longest)
        return;

    // Scan characters present across candidate short pairs to build a compact
    // alphabet (<= BATCH_MAX_ALPHA = 32) and verify scoring completeness.
    bool seen[256] = {false};
    size_t ncand_rough = 0;
    for (size_t i = 0; i < n; i++) {
        if (pairs[i].len_a == 0 || pairs[i].len_b == 0 || pairs[i].len_a > BATCH_MAX_LEN ||
            pairs[i].len_b > BATCH_MAX_LEN)
            continue;
        ncand_rough++;
        for (size_t j = 0; j < pairs[i].len_a; j++) seen[(unsigned char)pairs[i].a[j]] = true;
        for (size_t j = 0; j < pairs[i].len_b; j++) seen[(unsigned char)pairs[i].b[j]] = true;
    }
    if (ncand_rough < (size_t)BATCH_LANES) return;

    // Map each seen byte (folded by case if !case_sensitive) to a compact code
    uint8_t char_code[256];
    memset(char_code, 0xff, sizeof(char_code));
    unsigned char code_rep[BATCH_MAX_ALPHA];
    size_t nalpha = 0;
    for (int c = 0; c < 256; c++) {
        if (!seen[c]) continue;
        int key = c;
        if (!scoring->case_sensitive && key >= 'a' && key <= 'z') key -= ('a' - 'A');
        if (char_code[key] != 0xff) {
            char_code[c] = char_code[key];
            continue;
        }
        if (nalpha >= BATCH_MAX_ALPHA) return;
        char_code[key] = (uint8_t)nalpha;
        char_code[c] = (uint8_t)nalpha;
        code_rep[nalpha] = (unsigned char)key;
        nalpha++;
    }
    if (nalpha == 0) return;

    // Build substitution matrix and check completeness + uniform match/mismatch
    int16_t mat[BATCH_MAX_ALPHA][BATCH_MAX_ALPHA];
    memset(mat, 0, sizeof(mat));
    int smax = INT_MIN, smin = INT_MAX;
    bool uniform = true;
    int u_match = 0, u_mis = 0;
    bool have_match = false, have_mis = false;
    bool bad_alpha = false;
    for (size_t a = 0; a < nalpha && !bad_alpha; a++) {
        for (size_t b = 0; b < nalpha; b++) {
            if (!scoring_has_pair(scoring, (char)code_rep[a], (char)code_rep[b])) {
                bad_alpha = true;
                break;
            }
            int sc = 0;
            bool is_match = false;
            scoring_lookup(scoring, (char)code_rep[a], (char)code_rep[b], &sc, &is_match);
            if (sc < -1000 || sc > 1000) {
                bad_alpha = true;
                break;
            }
            mat[a][b] = (int16_t)sc;
            if (sc > smax) smax = sc;
            if (sc < smin) smin = sc;
            if (a == b) {
                if (!have_match) {
                    u_match = sc;
                    have_match = true;
                } else if (sc != u_match)
                    uniform = false;
            } else {
                if (!have_mis) {
                    u_mis = sc;
                    have_mis = true;
                } else if (sc != u_mis)
                    uniform = false;
            }
        }
    }
    if (bad_alpha) return;
    if (!have_match || !have_mis) uniform = false;

    const int64_t go = (int64_t)scoring->gap_open;
    const int64_t ge = (int64_t)scoring->gap_extend;
    if (go < -1000 || ge < -1000) return;
    const int64_t worst_step = MAX3(-(int64_t)smin, -(go + ge), -ge);
    if ((int64_t)BATCH_MIN16 - worst_step < INT16_MIN + 1) return;

    batch_item_t* items = aln_malloc(ncand_rough * sizeof(batch_item_t));
    if (items == NULL) return;
    size_t nitems = 0;
    for (size_t i = 0; i < n; i++) {
        const size_t la = pairs[i].len_a, lb = pairs[i].len_b;
        if (la == 0 || lb == 0 || la > BATCH_MAX_LEN || lb > BATCH_MAX_LEN) continue;
        // For uniform DNA scoring above 512 bp, skip similar pairs so O(n*d) WFA
        // handles them faster than quadratic batch DP.
        if (uniform && MAX2(la, lb) > 512 && batch_uniform_likely_similar(pairs[i].a, la, pairs[i].b, lb, char_code))
            continue;
        const int64_t mn = (int64_t)MIN2(la, lb);
        const int64_t max_pos = mn * MAX2((int64_t)0, (int64_t)smax);
        const int64_t min_neg = mn * MIN2((int64_t)0, (int64_t)smin) + go + ((int64_t)la + (int64_t)lb) * ge;
        if (max_pos > 24000 || min_neg < -24000 || min_neg <= (int64_t)BATCH_MIN16 + worst_step) continue;
        items[nitems].idx = i;
        items[nitems].la = la;
        items[nitems].lb = lb;
        nitems++;
    }

    const size_t ngroups = nitems / BATCH_LANES;
    if (ngroups == 0) {
        free(items);
        return;
    }

    qsort(items, nitems, sizeof(batch_item_t), batch_item_cmp);

    unsigned int nt = threads > 1 ? threads : 1;
    if (nt > 32) nt = 32;
    if ((size_t)nt > ngroups) nt = (unsigned int)ngroups;

    batch_worker_t workers[32];
    pthread_t tids[32];
    unsigned int spawned = 0;
    for (unsigned int t = 0; t < nt; t++) {
        workers[t].pairs = pairs;
        workers[t].items = items;
        workers[t].g_lo = (ngroups * (size_t)t) / (size_t)nt;
        workers[t].g_hi = (ngroups * (size_t)(t + 1)) / (size_t)nt;
        workers[t].char_code = char_code;
        workers[t].uniform = uniform;
        workers[t].match_sc = (int16_t)u_match;
        workers[t].mis_sc = (int16_t)u_mis;
        workers[t].gap_open = (int16_t)scoring->gap_open;
        workers[t].gap_ext = (int16_t)scoring->gap_extend;
        memcpy(workers[t].mat, mat, sizeof(mat));
        workers[t].scores_out = scores_out;
        workers[t].handled_out = handled_out;
    }
    if (nt == 1) {
        batch_worker_fn(&workers[0]);
    } else {
        for (unsigned int t = 1; t < nt; t++) {
            if (pthread_create(&tids[t], NULL, batch_worker_fn, &workers[t]) == 0) {
                spawned++;
            } else {
                for (unsigned int u = t; u < nt; u++) batch_worker_fn(&workers[u]);
                break;
            }
        }
        batch_worker_fn(&workers[0]);
        for (unsigned int t = 1; t <= spawned; t++) pthread_join(tids[t], NULL);
    }
    free(items);
#endif
}
