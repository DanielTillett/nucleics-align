/*
 alignment_corridor.c
 Certified path-following corridor with per-piece semi-global cost floors.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <pthread.h>

#include "alignment_corridor.h"
#include "alignment_macros.h"
#include "alignment_alloc.h"

#if !defined(ALN_NO_SIMD) && (defined(__GNUC__) || defined(__clang__))
#define COR_SIMD 1
#if defined(__AVX2__)
#define COR_V16_LANES 16
#define COR_MYERS_LANES 4
typedef int16_t cor_v16_t __attribute__((vector_size(32)));
typedef uint64_t cor_vu64_t __attribute__((vector_size(32)));
#else
#define COR_V16_LANES 8
#define COR_MYERS_LANES 2
typedef int16_t cor_v16_t __attribute__((vector_size(16)));
typedef uint64_t cor_vu64_t __attribute__((vector_size(16)));
#endif
#else
#define COR_SIMD 0
#define COR_V16_LANES 1
#define COR_MYERS_LANES 1
#endif

static inline int64_t cor_min2(int64_t a, int64_t b) {
    return a < b ? a : b;
}
static inline int64_t cor_max2(int64_t a, int64_t b) {
    return a > b ? a : b;
}
static inline int64_t cor_min3(int64_t a, int64_t b, int64_t c) {
    return cor_min2(a, cor_min2(b, c));
}

// Classify alphabet characters into equivalence classes where s(r, c) == smax
// iff cls_r[r] == cls_c[c] (< nclasses). Non-matching characters (never
// achieving smax) get distinct sentinel classes >= nclasses so they never
// falsely match. Sets *mm_out to the highest non-smax score across active
// pairs. Returns false if the smax relation is not a disjoint equivalence
// relation or if n > 64 or there are no mismatches.
static bool corridor_classes(const sub_table_t* t, bool row_is_b, const char* rseq, size_t rlen, const char* cseq,
                             size_t clen, score_t smax, uint8_t cls_r[64], uint8_t cls_c[64], size_t* nclasses_out,
                             int* mm_out) {
    const size_t n = t->n;
    if (n == 0 || n > 64) return false;
    bool in_r[64] = {false}, in_c[64] = {false};
    for (size_t i = 0; i < rlen; i++) in_r[t->code[(unsigned char)rseq[i]]] = true;
    for (size_t j = 0; j < clen; j++) in_c[t->code[(unsigned char)cseq[j]]] = true;

    uint64_t rmatch[64] = {0};
    int mm = INT_MIN;
    bool has_mm = false;
    for (size_t r = 0; r < n; r++) {
        if (!in_r[r]) continue;
        for (size_t c = 0; c < n; c++) {
            if (!in_c[c]) continue;
            const int sc = row_is_b ? t->scores[r * n + c] : t->scores[c * n + r];
            if (sc == smax)
                rmatch[r] |= (uint64_t)1 << c;
            else if (sc > mm) {
                mm = sc;
                has_mm = true;
            }
        }
    }
    if (!has_mm || mm >= smax) return false;

    // Check that active r-match sets are either identical or disjoint
    int rc_map[64], cc_map[64];
    for (size_t i = 0; i < 64; i++) {
        rc_map[i] = -1;
        cc_map[i] = -1;
    }
    int next_cls = 0;
    for (size_t r = 0; r < n; r++) {
        if (!in_r[r] || rmatch[r] == 0) continue;
        if (rc_map[r] >= 0) continue;
        const uint64_t mask = rmatch[r];
        for (size_t r2 = r + 1; r2 < n; r2++) {
            if (!in_r[r2] || rmatch[r2] == 0) continue;
            const uint64_t inter = mask & rmatch[r2];
            if (inter != 0 && rmatch[r2] != mask) return false;
        }
        const int cid = next_cls++;
        for (size_t r2 = r; r2 < n; r2++) {
            if (in_r[r2] && rmatch[r2] == mask) rc_map[r2] = cid;
        }
        for (size_t c = 0; c < n; c++) {
            if ((mask >> c) & 1) {
                if (cc_map[c] >= 0 && cc_map[c] != cid) return false;
                cc_map[c] = cid;
            }
        }
    }
    if (next_cls <= 0 || next_cls > 62) return false;

    // Unmatched row chars get class next_cls (never appears in col);
    // unmatched col chars get class next_cls + 1 (never appears in row).
    for (size_t i = 0; i < 64; i++) {
        cls_r[i] = (uint8_t)(rc_map[i] >= 0 ? rc_map[i] : next_cls);
        cls_c[i] = (uint8_t)(cc_map[i] >= 0 ? cc_map[i] : next_cls + 1);
    }
    *nclasses_out = (size_t)next_cls;
    *mm_out = mm;
    return true;
}

typedef struct {
    int64_t M;      // 2*(smax - mm) > 0 (minimum mismatch penalty)
    int64_t O;      // -2*gap_open >= 0
    int64_t G;      // smax - 2*gap_extend > 0
    int64_t c_seed; // minimum penalty per broken disjoint k-mer
    int64_t c_edit; // minimum penalty per Levenshtein edit: min(M, G)
} cor_pen_t;

// Exact scalar semi-global affine penalty of P[0..L) against W[0..Wlen)
// with FREE initial GAP_A (A[0][j] = 0, H[0][j] = 0, B = INF).
// Uses class codes directly so rc == wc iff score == smax.
static int64_t semi_global_scalar(const uint8_t* P, size_t L, const uint8_t* W, size_t Wlen, const cor_pen_t* pen,
                                  int64_t* H, int64_t* A) {
    const int64_t INF = (int64_t)1 << 50;
    for (size_t j = 0; j <= Wlen; j++) {
        H[j] = 0;
        A[j] = 0;
    }
    const int64_t M = pen->M, G = pen->G, OG = pen->O + pen->G;
    for (size_t i = 0; i < L; i++) {
        const uint8_t pc = P[i];
        int64_t diag = H[0];
        A[0] = cor_min2(A[0] + G, H[0] + OG);
        H[0] = A[0];
        int64_t B = INF;
        int64_t prev_left = H[0];
        for (size_t j = 1; j <= Wlen; j++) {
            const int64_t prevH = H[j];
            const int64_t sub = diag + (pc == W[j - 1] ? 0 : M);
            diag = prevH;
            const int64_t ga = cor_min2(A[j] + G, prevH + OG);
            A[j] = ga;
            B = cor_min2(B + G, prev_left + OG);
            prev_left = cor_min3(sub, ga, B);
            H[j] = prev_left;
        }
    }
    int64_t best = INF;
    for (size_t j = 0; j <= Wlen; j++) best = cor_min2(best, H[j]);
    return best;
}

#if COR_SIMD
static inline cor_v16_t cor_v16_splat(int16_t x) {
    cor_v16_t v;
    for (int k = 0; k < COR_V16_LANES; k++) v[k] = x;
    return v;
}

static inline cor_v16_t cor_v16_min(cor_v16_t a, cor_v16_t b) {
    cor_v16_t r;
    for (int k = 0; k < COR_V16_LANES; k++) r[k] = a[k] < b[k] ? a[k] : b[k];
    return r;
}

// Inter-piece 16-bit SIMD exact semi-global DP (COR_V16_LANES pieces at once).
// Caller guarantees CORRIDOR_PIECE * max(M, O + G) <= 24000 so int16_t never
// overflows (INF16 = 28000).
static void semi_global_simd(const uint8_t* P[COR_V16_LANES], size_t L, const uint8_t* W[COR_V16_LANES], size_t Wlen,
                             const cor_pen_t* pen, cor_v16_t* H, cor_v16_t* A, cor_v16_t* Wt,
                             int64_t out_best[COR_V16_LANES]) {
    const int16_t INF16 = 28000;
    const cor_v16_t vzero = cor_v16_splat(0);
    const cor_v16_t vinf = cor_v16_splat(INF16);
    const cor_v16_t vM = cor_v16_splat((int16_t)pen->M);
    const cor_v16_t vG = cor_v16_splat((int16_t)pen->G);
    const cor_v16_t vOG = cor_v16_splat((int16_t)(pen->O + pen->G));

    for (size_t j = 0; j < Wlen; j++) {
        cor_v16_t wv;
        for (int k = 0; k < COR_V16_LANES; k++) wv[k] = (int16_t)W[k][j];
        Wt[j] = wv;
    }
    for (size_t j = 0; j <= Wlen; j++) {
        H[j] = vzero;
        A[j] = vzero;
    }

    for (size_t i = 0; i < L; i++) {
        cor_v16_t pc;
        for (int k = 0; k < COR_V16_LANES; k++) pc[k] = (int16_t)P[k][i];
        cor_v16_t diag = H[0];
        A[0] = cor_v16_min(A[0] + vG, H[0] + vOG);
        H[0] = A[0];
        cor_v16_t B = vinf;
        cor_v16_t prev_left = H[0];
        for (size_t j = 1; j <= Wlen; j++) {
            const cor_v16_t prevH = H[j];
            const cor_v16_t neq = (pc != Wt[j - 1]);
            const cor_v16_t sub = diag + (neq & vM);
            diag = prevH;
            const cor_v16_t ga = cor_v16_min(A[j] + vG, prevH + vOG);
            A[j] = ga;
            B = cor_v16_min(B + vG, prev_left + vOG);
            prev_left = cor_v16_min(sub, cor_v16_min(ga, B));
            H[j] = prev_left;
        }
    }
    cor_v16_t best = vinf;
    for (size_t j = 0; j <= Wlen; j++) best = cor_v16_min(best, H[j]);
    for (int k = 0; k < COR_V16_LANES; k++) out_best[k] = best[k];
}

// Register-resident COR_MYERS_LANES-at-once 512-bp (8-word) Myers bit-parallel
// semi-global Levenshtein filter. Returns minimum Levenshtein edit distance
// over all end columns j in [j0, j1) EXCEPT those strictly guaranteed to be
// covered by the pilot window [sk_lo[k], sk_hi[k]).
static void myers_512_vec(const uint8_t* P[COR_MYERS_LANES], size_t nclasses, const uint8_t* Ccode, size_t j0,
                          size_t j1, const size_t sk_lo[COR_MYERS_LANES], const size_t sk_hi[COR_MYERS_LANES],
                          int out_min[COR_MYERS_LANES]) {
    // peq[c][w]: bit i of word w is 1 iff piece k has class c at offset w*64+i.
    // Unmatched col characters have code nclasses+1 (mapped to all-zero row).
    const size_t peq_rows = nclasses + 2;
    cor_vu64_t peq[64][8];
    memset(peq, 0, peq_rows * sizeof(peq[0]));
    for (int k = 0; k < COR_MYERS_LANES; k++) {
        for (size_t i = 0; i < CORRIDOR_PIECE; i++) {
            const uint8_t c = P[k][i];
            if (c < nclasses) peq[c][i >> 6][k] |= (uint64_t)1 << (i & 63);
        }
    }
    cor_vu64_t all1, zero;
    for (int k = 0; k < COR_MYERS_LANES; k++) {
        all1[k] = ~(uint64_t)0;
        zero[k] = 0;
    }
    cor_vu64_t pv0 = all1, pv1 = all1, pv2 = all1, pv3 = all1, pv4 = all1, pv5 = all1, pv6 = all1, pv7 = all1;
    cor_vu64_t mv0 = zero, mv1 = zero, mv2 = zero, mv3 = zero, mv4 = zero, mv5 = zero, mv6 = zero, mv7 = zero;
    int sc[COR_MYERS_LANES], mn[COR_MYERS_LANES];
    for (int k = 0; k < COR_MYERS_LANES; k++) {
        sc[k] = CORRIDOR_PIECE;
        mn[k] = CORRIDOR_PIECE;
    }

#define COR_MYERS_STEP(pv, mv, eq, ph_in, mh_in, ph_out, mh_out)                                                       \
    do {                                                                                                               \
        const cor_vu64_t xv_ = (eq) | (mv);                                                                            \
        const cor_vu64_t eqh_ = (eq) | (mh_in);                                                                        \
        const cor_vu64_t xh_ = ((((eqh_ & (pv)) + (pv)) ^ (pv)) | eqh_);                                               \
        cor_vu64_t ph_ = (mv) | ~(xh_ | (pv));                                                                         \
        cor_vu64_t mh_ = (pv) & xh_;                                                                                   \
        (ph_out) = ph_ >> 63;                                                                                          \
        (mh_out) = mh_ >> 63;                                                                                          \
        ph_ = (ph_ << 1) | (ph_in);                                                                                    \
        mh_ = (mh_ << 1) | (mh_in);                                                                                    \
        (pv) = mh_ | ~(xv_ | ph_);                                                                                     \
        (mv) = ph_ & xv_;                                                                                              \
    } while (0)

    for (size_t j = j0; j < j1; j++) {
        const cor_vu64_t* eq = peq[Ccode[j]];
        cor_vu64_t ph_c = zero, mh_c = zero, ph_n, mh_n;
        COR_MYERS_STEP(pv0, mv0, eq[0], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv1, mv1, eq[1], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv2, mv2, eq[2], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv3, mv3, eq[3], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv4, mv4, eq[4], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv5, mv5, eq[5], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv6, mv6, eq[6], ph_c, mh_c, ph_n, mh_n);
        ph_c = ph_n;
        mh_c = mh_n;
        COR_MYERS_STEP(pv7, mv7, eq[7], ph_c, mh_c, ph_n, mh_n);
        for (int k = 0; k < COR_MYERS_LANES; k++) {
            sc[k] += (int)ph_n[k] - (int)mh_n[k];
            if (j < sk_lo[k] || j >= sk_hi[k]) {
                if (sc[k] < mn[k]) mn[k] = sc[k];
            }
        }
    }
#undef COR_MYERS_STEP

    for (int k = 0; k < COR_MYERS_LANES; k++) out_min[k] = mn[k];
}
#else
static int myers_512_scalar(const uint8_t* P, size_t nclasses, const uint8_t* Ccode, size_t j0, size_t j1, size_t sk_lo,
                            size_t sk_hi) {
    const size_t peq_rows = nclasses + 2;
    uint64_t peq[64][8];
    memset(peq, 0, peq_rows * sizeof(peq[0]));
    for (size_t i = 0; i < CORRIDOR_PIECE; i++) {
        const uint8_t c = P[i];
        if (c < nclasses) peq[c][i >> 6] |= (uint64_t)1 << (i & 63);
    }
    uint64_t pv[8], mv[8];
    for (int w = 0; w < 8; w++) {
        pv[w] = ~(uint64_t)0;
        mv[w] = 0;
    }
    int sc = CORRIDOR_PIECE, mn = CORRIDOR_PIECE;
    for (size_t j = j0; j < j1; j++) {
        const uint64_t* eq = peq[Ccode[j]];
        uint64_t ph_in = 0, mh_in = 0;
        for (int w = 0; w < 8; w++) {
            const uint64_t xv = eq[w] | mv[w];
            const uint64_t eqh = eq[w] | mh_in;
            const uint64_t xh = ((((eqh & pv[w]) + pv[w]) ^ pv[w]) | eqh);
            uint64_t ph = mv[w] | ~(xh | pv[w]);
            uint64_t mh = pv[w] & xh;
            const uint64_t ph_out = ph >> 63;
            const uint64_t mh_out = mh >> 63;
            ph = (ph << 1) | ph_in;
            mh = (mh << 1) | mh_in;
            pv[w] = mh | ~(xv | ph);
            mv[w] = ph & xv;
            ph_in = ph_out;
            mh_in = mh_out;
        }
        sc += (int)ph_in - (int)mh_in;
        if (j < sk_lo || j >= sk_hi) {
            if (sc < mn) mn = sc;
        }
    }
    return mn;
}
#endif

typedef struct {
    const uint8_t *Rcode, *Ccode;
    size_t len_rows, len_cols, P, nclasses;
    cor_pen_t pen;
    bool use_i16;
    bool use_kmer;
    ptrdiff_t D, lem1_bw;
    size_t W_pil;
    const int64_t *plo, *phi;
    // Shared read-only k-mer index (when use_kmer)
    const uint32_t* k_off;
    const uint32_t* k_pos;
    // Output
    int64_t* f_floor;
    // Slice [p_lo .. p_hi)
    size_t p_lo, p_hi;
    bool nomem;
} cor_worker_t;

static void* cor_worker_fn(void* arg) {
    cor_worker_t* w = arg;
    const size_t L = CORRIDOR_PIECE;
    const size_t W_pil = w->W_pil;
    const size_t np = w->p_hi - w->p_lo;
    if (np == 0) return NULL;

    int64_t* best_pil = aln_malloc(np * sizeof(int64_t));
    int64_t* sc_H = aln_malloc((W_pil + 1024) * sizeof(int64_t));
    int64_t* sc_A = aln_malloc((W_pil + 1024) * sizeof(int64_t));
#if COR_SIMD
    cor_v16_t* vH = w->use_i16 ? aln_aligned_alloc(sizeof(cor_v16_t), (W_pil + 1) * sizeof(cor_v16_t)) : NULL;
    cor_v16_t* vA = w->use_i16 ? aln_aligned_alloc(sizeof(cor_v16_t), (W_pil + 1) * sizeof(cor_v16_t)) : NULL;
    cor_v16_t* vWt = w->use_i16 ? aln_aligned_alloc(sizeof(cor_v16_t), (W_pil + 1) * sizeof(cor_v16_t)) : NULL;
    if (best_pil == NULL || sc_H == NULL || sc_A == NULL || (w->use_i16 && (vH == NULL || vA == NULL || vWt == NULL))) {
        free(best_pil);
        free(sc_H);
        free(sc_A);
        free(vH);
        free(vA);
        free(vWt);
        w->nomem = true;
        return NULL;
    }
#else
    if (best_pil == NULL || sc_H == NULL || sc_A == NULL) {
        free(best_pil);
        free(sc_H);
        free(sc_A);
        w->nomem = true;
        return NULL;
    }
#endif

    // Phase 1: Exact semi-global affine DP on each piece's pilot window
    size_t idx = 0;
#if COR_SIMD
    if (w->use_i16) {
        for (; idx + COR_V16_LANES <= np; idx += COR_V16_LANES) {
            bool same_w = true;
            for (int k = 0; k < COR_V16_LANES; k++) {
                const size_t p = w->p_lo + idx + (size_t)k;
                if ((size_t)(w->phi[p] - w->plo[p]) != W_pil) {
                    same_w = false;
                    break;
                }
            }
            if (same_w) {
                const uint8_t *Ps[COR_V16_LANES], *Ws[COR_V16_LANES];
                for (int k = 0; k < COR_V16_LANES; k++) {
                    const size_t p = w->p_lo + idx + (size_t)k;
                    Ps[k] = w->Rcode + p * L;
                    Ws[k] = w->Ccode + w->plo[p];
                }
                semi_global_simd(Ps, L, Ws, W_pil, &w->pen, vH, vA, vWt, best_pil + idx);
            } else {
                for (int k = 0; k < COR_V16_LANES; k++) {
                    const size_t p = w->p_lo + idx + (size_t)k;
                    best_pil[idx + (size_t)k] =
                        semi_global_scalar(w->Rcode + p * L, L, w->Ccode + w->plo[p], (size_t)(w->phi[p] - w->plo[p]),
                                           &w->pen, sc_H, sc_A);
                }
            }
        }
    }
#endif
    for (; idx < np; idx++) {
        const size_t p = w->p_lo + idx;
        best_pil[idx] = semi_global_scalar(w->Rcode + p * L, L, w->Ccode + w->plo[p], (size_t)(w->phi[p] - w->plo[p]),
                                           &w->pen, sc_H, sc_A);
    }

    // Phase 2: Certify all non-pilot positions in the Lemma 1 reachable interval
    if (w->use_kmer) {
        enum { K = 8, S_B = 128 };
        const size_t q = L / K; // 64 disjoint 8-mers
        const size_t nbins = (w->len_cols + S_B - 1) / S_B;
        uint16_t* bin_hits = aln_malloc(nbins * sizeof(uint16_t));
        uint32_t* bin_stamp = aln_calloc(nbins, sizeof(uint32_t));
        if (bin_hits == NULL || bin_stamp == NULL) {
            free(bin_hits);
            free(bin_stamp);
            free(best_pil);
            free(sc_H);
            free(sc_A);
#if COR_SIMD
            free(vH);
            free(vA);
            free(vWt);
#endif
            w->nomem = true;
            return NULL;
        }
        uint32_t stamp = 0;
        const int64_t D = (int64_t)w->D, bw = (int64_t)w->lem1_bw;
        const int64_t c_seed = w->pen.c_seed, O = w->pen.O, G = w->pen.G;

        // Batch failing straddle windows for COR_V16_LANES-at-a-time SIMD DP
        const size_t W_cand_cap = W_pil + 512;
        size_t cand_p[COR_V16_LANES] = {0};
        int64_t cand_wlo[COR_V16_LANES] = {0}, cand_whi[COR_V16_LANES] = {0}, cand_best[COR_V16_LANES] = {0};
        int ncand = 0;
#if COR_SIMD
        cor_v16_t* cH = w->use_i16 ? aln_aligned_alloc(sizeof(cor_v16_t), (W_cand_cap + 1) * sizeof(cor_v16_t)) : NULL;
        cor_v16_t* cA = w->use_i16 ? aln_aligned_alloc(sizeof(cor_v16_t), (W_cand_cap + 1) * sizeof(cor_v16_t)) : NULL;
        cor_v16_t* cWt = w->use_i16 ? aln_aligned_alloc(sizeof(cor_v16_t), (W_cand_cap + 1) * sizeof(cor_v16_t)) : NULL;
#endif

        for (size_t i = 0; i < np; i++) {
            const size_t p = w->p_lo + i;
            const size_t a0 = p * L;
            const int64_t rlo = cor_max2(0, (int64_t)a0 + cor_min2(0, D) - bw);
            const int64_t rhi = cor_min2((int64_t)w->len_cols, (int64_t)(a0 + L) + cor_max2(0, D) + bw);
            int64_t best = best_pil[i];
            // Any alignment with penalty < best has length <= L + (best-1)/G < L + best/G + 1
            const int64_t max_b_len = (int64_t)L + best / G + 1;
            const size_t bin_lo = (size_t)rlo / S_B;
            const size_t bin_hi = (size_t)(rhi > 0 ? rhi - 1 : 0) / S_B;
            memset(bin_hits + bin_lo, 0, (bin_hi - bin_lo + 1) * sizeof(uint16_t));

            const int64_t cov_lo = w->plo[p];
            const int64_t cov_hi = w->phi[p] - max_b_len;

            size_t free_kmers = 0;
            for (size_t qi = 0; qi < q; qi++) {
                uint32_t kkey = 0;
                bool valid_k = true;
                for (size_t t = 0; t < K; t++) {
                    const uint8_t c = w->Rcode[a0 + qi * K + t];
                    if (c >= 4) {
                        valid_k = false;
                        break;
                    }
                    kkey = (kkey << 2) | (uint32_t)c;
                }
                if (!valid_k) continue; // unmatched char can NEVER match in col_seq!
                const uint32_t s0 = w->k_off[kkey], s1 = w->k_off[kkey + 1];
                if (s1 - s0 > 256) {
                    free_kmers++;
                    continue;
                }
                stamp++;
                if (stamp == 0) {
                    memset(bin_stamp, 0, nbins * sizeof(uint32_t));
                    stamp = 1;
                }
                for (uint32_t kidx = s0; kidx < s1; kidx++) {
                    const int64_t pos = (int64_t)w->k_pos[kidx];
                    if (pos + (int64_t)K <= rlo || pos >= rhi) continue;
                    int64_t u_hi = pos / (int64_t)S_B;
                    const int64_t num = pos + (int64_t)K - max_b_len;
                    int64_t u_lo = num <= 0 ? 0 : (num + (int64_t)S_B - 1) / (int64_t)S_B - 1;
                    if (u_lo < (int64_t)bin_lo) u_lo = (int64_t)bin_lo;
                    if (u_hi > (int64_t)bin_hi) u_hi = (int64_t)bin_hi;
                    for (int64_t u = u_lo; u <= u_hi; u++) {
                        if (bin_stamp[u] != stamp) {
                            bin_stamp[u] = stamp;
                            bin_hits[u]++;
                        }
                    }
                }
            }

            int64_t min_fail_lb = best;
            size_t nfail = 0;
            int64_t fail_lo = -1, fail_hi = -1;
            for (size_t u = bin_lo; u <= bin_hi; u++) {
                const int64_t b1_lo = cor_max2(rlo, (int64_t)u * S_B);
                const int64_t b1_hi = cor_min2(rhi, ((int64_t)u + 1) * S_B);
                if (b1_lo >= cov_lo && b1_hi - 1 <= cov_hi) continue;
                const int64_t hits = (int64_t)bin_hits[u] + (int64_t)free_kmers;
                const int64_t lb = ((int64_t)q - hits) * c_seed - O;
                if (lb < best) {
                    nfail++;
                    if (fail_lo < 0) fail_lo = b1_lo;
                    fail_hi = b1_hi;
                    if (lb < min_fail_lb) min_fail_lb = lb;
                }
            }
            int64_t floor_p = min_fail_lb;
            // If EVERY failing bin lies within a single compact window [fail_lo, fail_hi),
            // queue for batched SIMD exact semi-global DP (widening slightly within
            // [0, len_cols] only increases the covered region, preserving admissibility).
            bool queued = false;
            if (nfail > 0 && nfail <= 8) {
                const int64_t wlo = fail_lo;
                const int64_t whi = cor_min2(rhi, fail_hi + max_b_len);
                if (whi > wlo && (size_t)(whi - wlo) <= W_cand_cap) {
#if COR_SIMD
                    if (w->use_i16 && cH != NULL && cA != NULL && cWt != NULL) {
                        cand_p[ncand] = p;
                        cand_wlo[ncand] = wlo;
                        cand_whi[ncand] = whi;
                        cand_best[ncand] = best;
                        ncand++;
                        queued = true;
                        if (ncand == COR_V16_LANES) {
                            size_t max_w = 0;
                            for (int k = 0; k < COR_V16_LANES; k++) {
                                const size_t wl = (size_t)(cand_whi[k] - cand_wlo[k]);
                                if (wl > max_w) max_w = wl;
                            }
                            bool all_fit = true;
                            const uint8_t *Ps[COR_V16_LANES], *Ws[COR_V16_LANES];
                            for (int k = 0; k < COR_V16_LANES; k++) {
                                int64_t lo_k = cand_wlo[k];
                                if (lo_k + (int64_t)max_w > (int64_t)w->len_cols)
                                    lo_k = (int64_t)w->len_cols - (int64_t)max_w;
                                if (lo_k < 0 || lo_k > cand_wlo[k] || lo_k + (int64_t)max_w < cand_whi[k]) {
                                    all_fit = false;
                                    break;
                                }
                                Ps[k] = w->Rcode + cand_p[k] * L;
                                Ws[k] = w->Ccode + lo_k;
                            }
                            if (all_fit) {
                                int64_t vals[COR_V16_LANES];
                                semi_global_simd(Ps, L, Ws, max_w, &w->pen, cH, cA, cWt, vals);
                                for (int k = 0; k < COR_V16_LANES; k++)
                                    w->f_floor[cand_p[k]] = cor_max2(0, cor_min2(cand_best[k], vals[k]));
                            } else {
                                for (int k = 0; k < COR_V16_LANES; k++) {
                                    const int64_t val =
                                        semi_global_scalar(w->Rcode + cand_p[k] * L, L, w->Ccode + cand_wlo[k],
                                                           (size_t)(cand_whi[k] - cand_wlo[k]), &w->pen, sc_H, sc_A);
                                    w->f_floor[cand_p[k]] = cor_max2(0, cor_min2(cand_best[k], val));
                                }
                            }
                            ncand = 0;
                        }
                    }
#endif
                    if (!queued) {
                        const int64_t val = semi_global_scalar(w->Rcode + a0, L, w->Ccode + wlo, (size_t)(whi - wlo),
                                                               &w->pen, sc_H, sc_A);
                        floor_p = cor_min2(best, val);
                    }
                }
            }
            if (!queued) w->f_floor[p] = cor_max2(0, floor_p);
        }
        // Flush remaining queued straddle candidates
        for (int k = 0; k < ncand; k++) {
            const int64_t val = semi_global_scalar(w->Rcode + cand_p[k] * L, L, w->Ccode + cand_wlo[k],
                                                   (size_t)(cand_whi[k] - cand_wlo[k]), &w->pen, sc_H, sc_A);
            w->f_floor[cand_p[k]] = cor_max2(0, cor_min2(cand_best[k], val));
        }
#if COR_SIMD
        free(cH);
        free(cA);
        free(cWt);
#endif
        free(bin_hits);
        free(bin_stamp);
    } else {
        // Myers bit-parallel Levenshtein filter across Lemma 1 reachable interval
        const int64_t D = (int64_t)w->D, bw = (int64_t)w->lem1_bw;
        const int64_t G = w->pen.G, c_edit = w->pen.c_edit;
#if COR_SIMD
        for (size_t i = 0; i < np; i += COR_MYERS_LANES) {
            const uint8_t* Ps[COR_MYERS_LANES];
            size_t sk_lo[COR_MYERS_LANES], sk_hi[COR_MYERS_LANES];
            size_t j0 = w->len_cols, j1 = 0;
            for (int k = 0; k < COR_MYERS_LANES; k++) {
                const size_t ii = (i + (size_t)k < np) ? (i + (size_t)k) : i;
                const size_t p = w->p_lo + ii;
                Ps[k] = w->Rcode + p * L;
                const int64_t rlo = cor_max2(0, (int64_t)(p * L) + cor_min2(0, D) - bw);
                const int64_t rhi = cor_min2((int64_t)w->len_cols, (int64_t)((p + 1) * L) + cor_max2(0, D) + bw);
                if ((size_t)rlo < j0) j0 = (size_t)rlo;
                if ((size_t)rhi > j1) j1 = (size_t)rhi;
                const int64_t mb = (int64_t)L + best_pil[ii] / G + 1;
                sk_lo[k] = (size_t)cor_min2(w->phi[p], w->plo[p] + mb);
                sk_hi[k] = (size_t)w->phi[p];
            }
            int mn[COR_MYERS_LANES];
            myers_512_vec(Ps, w->nclasses, w->Ccode, j0, j1, sk_lo, sk_hi, mn);
            for (int k = 0; k < COR_MYERS_LANES && i + (size_t)k < np; k++) {
                const size_t ii = i + (size_t)k;
                const size_t p = w->p_lo + ii;
                w->f_floor[p] = cor_max2(0, cor_min2(best_pil[ii], (int64_t)mn[k] * c_edit));
            }
        }
#else
        for (size_t i = 0; i < np; i++) {
            const size_t p = w->p_lo + i;
            const int64_t rlo = cor_max2(0, (int64_t)(p * L) + cor_min2(0, D) - bw);
            const int64_t rhi = cor_min2((int64_t)w->len_cols, (int64_t)((p + 1) * L) + cor_max2(0, D) + bw);
            const int64_t mb = (int64_t)L + best_pil[i] / G + 1;
            const size_t sk_lo = (size_t)cor_min2(w->phi[p], w->plo[p] + mb);
            const size_t sk_hi = (size_t)w->phi[p];
            const int mn =
                myers_512_scalar(w->Rcode + p * L, w->nclasses, w->Ccode, (size_t)rlo, (size_t)rhi, sk_lo, sk_hi);
            w->f_floor[p] = cor_max2(0, cor_min2(best_pil[i], (int64_t)mn * c_edit));
        }
#endif
    }

    free(best_pil);
    free(sc_H);
    free(sc_A);
#if COR_SIMD
    free(vH);
    free(vA);
    free(vWt);
#endif
    return NULL;
}

corridor_t* corridor_build(const sub_table_t* table, const scoring_t* scoring, const char* row_seq, size_t len_rows,
                           const char* col_seq, size_t len_cols, bool row_is_b, score_t lb, const size_t* j_pil,
                           int threads) {
    const size_t L = CORRIDOR_PIECE;
    if (len_rows < 16384 || len_cols < 16384 || len_rows < 4 * L) return NULL;
    if (scoring->gap_open > 0 || scoring->gap_extend >= 0) return NULL;
    if (scoring->no_start_gap_penalty || scoring->no_end_gap_penalty || scoring->no_mismatches) return NULL;

    const score_t smax = table->smax;
    const int64_t gamma = (int64_t)smax - 2LL * (int64_t)scoring->gap_extend;
    const int64_t O = -2LL * (int64_t)scoring->gap_open;
    if (gamma <= 0) return NULL;

    // Check overflow for U = smax*(len_rows + len_cols) - 2*lb
    if (len_rows > (size_t)INT64_MAX / 4 || len_cols > (size_t)INT64_MAX / 4) return NULL;
    const int64_t tot_len = (int64_t)len_rows + (int64_t)len_cols;
    if (smax != 0 && tot_len > (INT64_MAX / 4) / (smax > 0 ? smax : -smax)) return NULL;
    const int64_t U = (int64_t)smax * tot_len - 2LL * (int64_t)lb;
    if (U <= 0) return NULL;

    const int64_t lem1_bw = U / (2 * gamma);
    // Skip when Lemma 1 band is already narrow (standard banded SIMD is faster)
    if (lem1_bw < 512) return NULL;

    uint8_t cls_r[64], cls_c[64];
    size_t nclasses = 0;
    int mm = 0;
    if (!corridor_classes(table, row_is_b, row_seq, len_rows, col_seq, len_cols, smax, cls_r, cls_c, &nclasses, &mm))
        return NULL;

    const int64_t M = 2LL * ((int64_t)smax - (int64_t)mm);
    if (M <= 0) return NULL;
    const int64_t c_edit = cor_min2(M, gamma);

    // Quick divergence screen: Myers random-DNA edit rate is ~44%, so if the
    // average penalty per base exceeds 0.38 * c_edit, piece floors cannot beat
    // random background (e.g. unrelated random DNA).
    if ((double)U >= 0.38 * (double)c_edit * (double)len_rows) return NULL;

    // Per-8-mer break cost c_seed (same bound as alignment_seeds.c)
    int64_t c_seed = cor_min2(M, O + gamma);
    c_seed = cor_min2(c_seed, (O + 2 * gamma) / 2);
    c_seed = cor_min2(c_seed, 8LL * gamma);
    if (c_seed <= 0) return NULL;

    const size_t P = len_rows / L;
    const double avg_piece_pen = (double)U * (double)L / (double)len_rows;
    const int64_t max_kmer_lb = (int64_t)(L / 8) * c_seed - O;
    // Prefer k-mer pigeonhole on DNA/RNA (nclasses <= 4) whenever the 0-hit
    // floor has comfortable headroom above the mean piece penalty AND the
    // sequence is long enough (or Lemma 1 band wide enough) that k-mer wins
    // over 2/4-piece Myers.
    const bool use_kmer =
        (nclasses <= 4) && ((double)max_kmer_lb > 1.25 * avg_piece_pen) && (len_cols <= (size_t)UINT32_MAX - 16);

    const size_t W_pil = use_kmer ? 1280 : (j_pil != NULL ? 1024 : 1280);
    const int64_t left_pad = use_kmer ? 384 : (j_pil != NULL ? 256 : 384);
    if (len_cols < W_pil) return NULL;

    // Pre-encode row_seq and col_seq into class codes
    uint8_t* Rcode = aln_malloc(len_rows);
    uint8_t* Ccode = aln_malloc(len_cols);
    int64_t* plo = aln_malloc(P * sizeof(int64_t));
    int64_t* phi = aln_malloc(P * sizeof(int64_t));
    int64_t* f_floor = aln_calloc(P, sizeof(int64_t));
    if (Rcode == NULL || Ccode == NULL || plo == NULL || phi == NULL || f_floor == NULL) {
        free(Rcode);
        free(Ccode);
        free(plo);
        free(phi);
        free(f_floor);
        return NULL;
    }
    for (size_t i = 0; i < len_rows; i++) Rcode[i] = cls_r[table->code[(unsigned char)row_seq[i]]];
    for (size_t j = 0; j < len_cols; j++) Ccode[j] = cls_c[table->code[(unsigned char)col_seq[j]]];

    const ptrdiff_t D = (ptrdiff_t)len_cols - (ptrdiff_t)len_rows;
    for (size_t p = 0; p < P; p++) {
        int64_t j_exp;
        if (j_pil != NULL) {
            j_exp = (int64_t)j_pil[p];
        } else {
            const size_t a0 = p * L;
            j_exp = (int64_t)a0 + (int64_t)((double)a0 * (double)D / (double)len_rows);
        }
        int64_t lo = j_exp - left_pad;
        if (lo < 0) lo = 0;
        if (lo + (int64_t)W_pil > (int64_t)len_cols) lo = cor_max2(0, (int64_t)len_cols - (int64_t)W_pil);
        plo[p] = lo;
        phi[p] = cor_min2((int64_t)len_cols, lo + (int64_t)W_pil);
    }

    // Build shared 8-mer inverted index of col_seq when using k-mer pigeonhole
    uint32_t *k_off = NULL, *k_pos = NULL;
    if (use_kmer) {
        enum { K = 8, NKEYS = 1 << 16, KMASK = NKEYS - 1 };
        uint32_t* cnt = aln_calloc(NKEYS, sizeof(uint32_t));
        k_off = aln_malloc((NKEYS + 1) * sizeof(uint32_t));
        k_pos = aln_malloc((len_cols - K + 1) * sizeof(uint32_t));
        uint32_t* cur = aln_malloc(NKEYS * sizeof(uint32_t));
        if (cnt == NULL || k_off == NULL || k_pos == NULL || cur == NULL) {
            free(cnt);
            free(k_off);
            free(k_pos);
            free(cur);
            free(Rcode);
            free(Ccode);
            free(plo);
            free(phi);
            free(f_floor);
            return NULL;
        }
        uint32_t key = 0;
        size_t run = 0;
        for (size_t j = 0; j < len_cols; j++) {
            if (Ccode[j] < 4) {
                key = ((key << 2) | (uint32_t)Ccode[j]) & KMASK;
                if (++run >= K) cnt[key]++;
            } else {
                run = 0;
            }
        }
        k_off[0] = 0;
        for (size_t i = 0; i < NKEYS; i++) k_off[i + 1] = k_off[i] + cnt[i];
        memcpy(cur, k_off, NKEYS * sizeof(uint32_t));
        key = 0;
        run = 0;
        for (size_t j = 0; j < len_cols; j++) {
            if (Ccode[j] < 4) {
                key = ((key << 2) | (uint32_t)Ccode[j]) & KMASK;
                if (++run >= K) k_pos[cur[key]++] = (uint32_t)(j + 1 - K);
            } else {
                run = 0;
            }
        }
        free(cnt);
        free(cur);
    }

    const bool use_i16 = COR_SIMD && ((int64_t)L * cor_max2(M, O + gamma) <= 24000);
    const cor_pen_t pen = {M, O, gamma, c_seed, c_edit};

    int nt = threads > 1 ? threads : 1;
    if (nt > 32) nt = 32;
    if ((size_t)nt > P / 16) nt = (int)cor_max2(1, (int64_t)(P / 16));

    cor_worker_t workers[32] = {0};
    pthread_t tids[32];
    int spawned = 0;
    for (int t = 0; t < nt; t++) {
        workers[t] = (cor_worker_t){.Rcode = Rcode,
                                    .Ccode = Ccode,
                                    .len_rows = len_rows,
                                    .len_cols = len_cols,
                                    .P = P,
                                    .nclasses = nclasses,
                                    .pen = pen,
                                    .use_i16 = use_i16,
                                    .use_kmer = use_kmer,
                                    .D = D,
                                    .lem1_bw = (ptrdiff_t)lem1_bw,
                                    .W_pil = W_pil,
                                    .plo = plo,
                                    .phi = phi,
                                    .k_off = k_off,
                                    .k_pos = k_pos,
                                    .f_floor = f_floor,
                                    .p_lo = (P * (size_t)t) / (size_t)nt,
                                    .p_hi = (P * (size_t)(t + 1)) / (size_t)nt,
                                    .nomem = false};
    }
    if (nt == 1) {
        cor_worker_fn(&workers[0]);
    } else {
        for (int t = 1; t < nt; t++) {
            if (pthread_create(&tids[t], NULL, cor_worker_fn, &workers[t]) == 0) {
                spawned++;
            } else {
                // Run remaining slices inline on thread creation failure
                for (int u = t; u < nt; u++) cor_worker_fn(&workers[u]);
                break;
            }
        }
        cor_worker_fn(&workers[0]);
        for (int t = 1; t <= spawned; t++) pthread_join(tids[t], NULL);
    }

    bool any_nomem = false;
    for (int t = 0; t < nt; t++)
        if (workers[t].nomem) any_nomem = true;

    free(k_off);
    free(k_pos);
    free(Rcode);
    free(Ccode);
    free(plo);
    free(phi);

    if (any_nomem) {
        free(f_floor);
        return NULL;
    }

    int64_t* H_suf = aln_malloc((P + 1) * sizeof(int64_t));
    if (H_suf == NULL) {
        free(f_floor);
        return NULL;
    }
    H_suf[P] = 0;
    for (size_t p = P; p-- > 0;) H_suf[p] = H_suf[p + 1] + f_floor[p];
    free(f_floor);

    const int64_t F_total = H_suf[0];
    const int64_t slack = U > F_total ? U - F_total : 0;
    // Require at least ~2x narrowing over Lemma 1 to pay for strip tracking
    if (slack / gamma + (int64_t)L >= lem1_bw) {
        free(H_suf);
        return NULL;
    }

    corridor_t* cor = aln_malloc(sizeof(*cor));
    if (cor == NULL) {
        free(H_suf);
        return NULL;
    }
    cor->P = P;
    cor->len_rows = len_rows;
    cor->len_cols = len_cols;
    cor->smax = smax;
    cor->lb = lb;
    cor->U = U;
    cor->gamma = gamma;
    cor->lem1_bw = (ptrdiff_t)lem1_bw;
    cor->F_total = F_total;
    cor->H_suf = H_suf;
    return cor;
}

void corridor_free(corridor_t* cor) {
    if (cor == NULL) return;
    free(cor->H_suf);
    free(cor);
}

void corridor_narrow_row0(const corridor_t* cor, score_t* const row0[3], ptrdiff_t* dlo, ptrdiff_t* dhi) {
    if (cor == NULL || cor->P == 0) return;
    const int64_t U = cor->U, G = cor->gamma, smax = cor->smax;
    const int64_t h0 = cor->H_suf[0], h1 = cor->H_suf[1];
    const ptrdiff_t D = (ptrdiff_t)cor->len_cols - (ptrdiff_t)cor->len_rows;
    const ptrdiff_t g_lo = MIN2(0, D) - cor->lem1_bw;
    const ptrdiff_t g_hi = MAX2(0, D) + cor->lem1_bw;
    const size_t x_hi_lim = g_hi < 0 ? 0 : MIN2(cor->len_cols, (size_t)g_hi);

    ptrdiff_t nlo = PTRDIFF_MAX, nhi = PTRDIFF_MIN;
    for (size_t x = 0; x <= x_hi_lim; x++) {
        const int64_t v = MAX3(row0[MATCH][x], row0[GAP_A][x], row0[GAP_B][x]);
        const int64_t pen_fwd = smax * (int64_t)x - 2LL * v;
        if (pen_fwd + h0 > U) continue;
        const int64_t budget = U - pen_fwd - h1;
        if (budget < 0) continue;
        const ptrdiff_t shift = (ptrdiff_t)cor_min2(budget / G, (int64_t)cor->len_cols + (int64_t)cor->len_rows);
        const ptrdiff_t d = (ptrdiff_t)x;
        nlo = MIN2(nlo, d - shift);
        nhi = MAX2(nhi, d + shift);
    }
    if (nlo <= nhi) {
        *dlo = MAX2(*dlo, MAX2(g_lo, nlo));
        *dhi = MIN2(*dhi, MIN2(g_hi, nhi));
    }
}

void corridor_narrow(const corridor_t* cor, score_t* const row[3], score_t* const col0[3], size_t piece_idx, size_t c0,
                     size_t c1, ptrdiff_t* dlo, ptrdiff_t* dhi) {
    if (cor == NULL || piece_idx > cor->P) return;
    const size_t y = piece_idx * CORRIDOR_PIECE;
    const int64_t U = cor->U, G = cor->gamma, smax = cor->smax;
    const int64_t h_cur = cor->H_suf[piece_idx];
    const int64_t h_next = piece_idx < cor->P ? cor->H_suf[piece_idx + 1] : 0;
    const ptrdiff_t D = (ptrdiff_t)cor->len_cols - (ptrdiff_t)cor->len_rows;
    const ptrdiff_t g_lo = MIN2(0, D) - cor->lem1_bw;
    const ptrdiff_t g_hi = MAX2(0, D) + cor->lem1_bw;

    ptrdiff_t nlo = PTRDIFF_MAX, nhi = PTRDIFF_MIN;
    const size_t x_start = c0 == 0 ? 0 : c0 + 1;
    for (size_t x = x_start; x <= c1; x++) {
        const int64_t v = x == 0 ? MAX3(col0[MATCH][y], col0[GAP_A][y], col0[GAP_B][y])
                                 : MAX3(row[MATCH][x], row[GAP_A][x], row[GAP_B][x]);
        const int64_t pen_fwd = smax * ((int64_t)x + (int64_t)y) - 2LL * v;
        if (pen_fwd + h_cur > U) continue;
        const int64_t budget = U - pen_fwd - h_next;
        if (budget < 0) continue;
        const ptrdiff_t shift = (ptrdiff_t)cor_min2(budget / G, (int64_t)cor->len_cols + (int64_t)cor->len_rows);
        const ptrdiff_t d = (ptrdiff_t)x - (ptrdiff_t)y;
        nlo = MIN2(nlo, d - shift);
        nhi = MAX2(nhi, d + shift);
    }
    if (nlo <= nhi) {
        *dlo = MAX2(*dlo, MAX2(g_lo, nlo));
        *dhi = MIN2(*dhi, MIN2(g_hi, nhi));
    }
}
