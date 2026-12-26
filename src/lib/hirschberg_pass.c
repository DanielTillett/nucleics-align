/*
 hirschberg_pass.c
 Forward/reverse SIMD, banded, and scalar row passes for Hirschberg alignment.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#include <stdlib.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>
#include <limits.h>
#include <pthread.h>
#include <stdatomic.h>

#include "hirschberg_internal.h"

#ifdef HB_STRIPED

// What a block passes to the block on its right, for each row r = 0..rows:
// H[r] best score in its last column, F[r] the insertion gap score entering
// the next column. done counts the rows published so far (64-byte aligned
// to avoid false sharing between adjacent blocks)
typedef struct hb_boundary {
    _Alignas(64) score_t* H, *F;
    atomic_size_t done;
    atomic_uint waiters;
    pthread_mutex_t mu;
    pthread_cond_t cv;
} hb_boundary_t;

#define HB_PUB_ROWS 16

static inline void hb_publish_row(hb_boundary_t* right, size_t val) {
    atomic_store_explicit(&right->done, val, memory_order_release);
    atomic_thread_fence(memory_order_seq_cst);
    if (atomic_load_explicit(&right->waiters, memory_order_relaxed) > 0) {
        pthread_mutex_lock(&right->mu);
        pthread_cond_broadcast(&right->cv);
        pthread_mutex_unlock(&right->mu);
    }
}

// Wait until the block on the left has published row r
static inline void hb_wait_row(hb_boundary_t* left, size_t r, size_t* seen) {
    if (*seen > r) return;
    unsigned spins = 0;
    size_t cur;
    while ((cur = atomic_load_explicit(&left->done, memory_order_acquire)) <= r) {
        if (spins < 512) {
#if defined(__x86_64__) || defined(__i386__)
            __builtin_ia32_pause();
#endif
            spins++;
            continue;
        }
        pthread_mutex_lock(&left->mu);
        atomic_fetch_add_explicit(&left->waiters, 1, memory_order_seq_cst);
        atomic_thread_fence(memory_order_seq_cst);
        while ((cur = atomic_load_explicit(&left->done, memory_order_acquire)) <= r) {
            pthread_cond_wait(&left->cv, &left->mu);
        }
        atomic_fetch_sub_explicit(&left->waiters, 1, memory_order_relaxed);
        pthread_mutex_unlock(&left->mu);
        break;
    }
    *seen = cur;
}

// Where a strip of a banded pass starts (see hb_pass_banded()): its top row
// and the column on its left. A whole pass (NULL) starts at row 0
typedef struct hb_top {
    const score_t *H, *D; // top row, best score and ending in a deletion,
                          // indexed by column of the pass
    score_t col0;         // running deletion score in the left column, for column 0
    bool neg_left;        // left column outside the band: HB_NEG in every row
    bool real;            // every cell of the top row is a real score (no HB_NEG)
} hb_top_t;

// 8-bit difference-encoded lanes, four times as many per vector, for
// hb_block_pass_diff8()
typedef int8_t v8_t __attribute__((vector_size(HB_VL8 * sizeof(int8_t))));

ALN_INLINE v8_t v8splat(int8_t x) {
    return (v8_t){0} + x;
}

ALN_INLINE v8_t v8max(v8_t a, v8_t b) {
    v8_t gt = a > b;
    return (a & gt) | (b & ~gt);
}

ALN_INLINE v8_t v8shift(v8_t v, int8_t x) {
#if HB_VL8 == 64
    return __builtin_shufflevector(v, v8splat(x), 64, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
                                   19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39,
                                   40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60,
                                   61, 62);
#elif HB_VL8 == 32
    return __builtin_shufflevector(v, v8splat(x), 32, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
                                   19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30);
#else
    return __builtin_shufflevector(v, v8splat(x), 16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
#endif
}

ALN_INLINE bool v8any(v8_t v) {
    int8_t r = 0;
    for (int l = 0; l < HB_VL8; l++) r |= v[l];
    return r != 0;
}

// 8-bit Suzuki-Kasahara difference-encoded Hirschberg pass (4x SIMD width
// over 32-bit, 2x over 16-bit). Exact for any real-valued top/left boundary
// satisfying st->diff8_ok.
ALN_TARGET_CLONES
static void hb_block_pass_diff8(const hb_block_args_t* blk) {
    __atomic_add_fetch(&hirschberg_diff8_passes, 1, __ATOMIC_RELAXED);
    hb_state_t* const st = blk->st;
    const char *const a = blk->a, *const b = blk->b;
    const ptrdiff_t astep = blk->astep, bstep = blk->bstep, ostep = blk->ostep;
    const size_t rows = blk->rows, c0 = blk->c0, width = blk->width;
    const score_t t0 = blk->t0;
    score_t *const oc = blk->oc, *const od = blk->od;
    hb_boundary_t *const left = blk->left, *const right = blk->right;
    const hb_top_t* const top = blk->top;
    const scoring_t* scoring = st->scoring;
    const sub_table_t* t = &st->table;
    const score_t g = scoring->gap_open, h = scoring->gap_extend;
    const score_t U = st->diff8_ceil;
    const size_t seg = (width + HB_VL8 - 1) / HB_VL8;
    const v8_t vg = v8splat((int8_t)g), vh = v8splat((int8_t)h);
    const v8_t vF = v8splat((int8_t)HB8_NEG);

    v8_t* pV = blk->buf;
    v8_t *cV = pV + seg, *pOD = cV + seg, *cOD = pOD + seg;
    v8_t *cH = cOD + seg, *prof = cH + seg;
    v8_t* tmp;
    size_t r, k, l, i, c;

    memset(prof, 0, t->n * seg * sizeof(v8_t));
    for (i = 0; i < width; i++) {
        size_t row = t->code[(unsigned char)b[(ptrdiff_t)(c0 + i) * bstep]] * t->n;
        l = i / seg;
        k = i - l * seg;
        for (c = 0; c < t->n; c++) prof[c * seg + k][l] = (int8_t)t->scores[row + c];
    }

    score_t hfirst = 0, hlast = 0, hl = 0;
    score_t hlane[HB_VL8];
    for (i = 0; i < width; i++) {
        const score_t hv = top == NULL ? g + (score_t)(c0 + i + 1) * h : top->H[c0 + i + 1];
        const score_t dv = top == NULL ? hv + g : top->D[c0 + i + 1];
        k = i % seg;
        l = i / seg;
        pV[k][l] = (int8_t)(i == 0 ? 0 : (long long)hv - (long long)hl);
        pOD[k][l] = (int8_t)MAX2((long long)dv - (long long)hv, (long long)HB8_NEG);
        if (i == 0) hfirst = hv;
        if (k == seg - 1) hlane[l] = hv;
        hlast = hv;
        hl = hv;
    }
    for (l = (width - 1) / seg; l < HB_VL8; l++)
        if (l * seg + seg > width) hlane[l] = hlast;
    for (; i < seg * HB_VL8; i++) {
        k = i % seg;
        l = i / seg;
        pV[k][l] = 0;
        pOD[k][l] = 0;
    }

    if (right != NULL) {
        right->H[0] = hlast;
        right->F[0] = HB_NEG;
        hb_publish_row(right, 1);
    }

    score_t col0 = t0, col0_prev = 0, fstart;
    if (top != NULL && left == NULL) {
        col0 = top->col0;
        col0_prev = top->H[c0];
    }

    const size_t kl = (width - 1) % seg, ll = (width - 1) / seg;
    size_t left_seen = 0;

    for (r = 0; r < rows; r++) {
        const v8_t* pr = prof + (size_t)t->code[(unsigned char)a[(ptrdiff_t)r * astep]] * seg;

        if (left == NULL) {
            col0 += h;
            fstart = col0 + g + h;
        } else {
            hb_wait_row(left, r + 1, &left_seen);
            col0_prev = left->H[r];
            col0 = left->H[r + 1];
            fstart = left->F[r + 1];
        }

        pV[0][0] = (int8_t)((long long)hfirst - (long long)col0_prev);
        long long f0 = fstart <= HB_NEG / 2 ? (long long)HB8_NEG : (long long)fstart - (long long)col0_prev;
        f0 = MIN2(MAX2(f0, (long long)HB8_NEG), (long long)U);
        v8_t vf = v8shift(vF, (int8_t)f0);

        // Fused pass: compute cH, cV, and cOD for k = 1..seg-1 in one sweep,
        // deferring k = 0 until after the carry scan and lazy-F patch loop.
        const v8_t pv0 = pV[0];
        const v8_t vd0 = v8max(pOD[0], vg) + vh;
        const v8_t vm0 = pr[0] - pv0;
        const v8_t x0 = v8max(vd0, vm0);
        const v8_t vp0 = vf - pv0;
        v8_t hleft = v8max(x0, vp0);
        cH[0] = hleft;
        vf = v8max(vp0, x0 + vg) + vh;

        for (k = 1; k < seg; k++) {
            const v8_t pv = pV[k];
            const v8_t vd = v8max(pOD[k], vg) + vh;
            const v8_t vm = pr[k] - pv;
            const v8_t x = v8max(vd, vm);
            const v8_t vp = vf - pv;
            const v8_t hk = v8max(x, vp);
            cH[k] = hk;
            cV[k] = pv + hk - hleft;
            cOD[k] = v8max(vd - hk, vF);
            hleft = hk;
            vf = v8max(vp, x + vg) + vh;
        }

        const long long none = LLONG_MIN / 4;
        long long cin = none;
        v8_t vcarry = vF;
        for (l = 0; l + 1 < HB_VL8; l++) {
            long long out = (vf[l] == (int8_t)HB8_NEG) ? none : (long long)vf[l] + (long long)hlane[l];
            if (cin != none) {
                long long prop = cin + (long long)seg * (long long)h;
                out = (out == none) ? prop : MAX2(out, prop);
            }
            cin = out;
            if (cin != none) {
                long long rel = cin - (long long)hlane[l] - (long long)pV[0][l + 1];
                vcarry[l + 1] = (int8_t)MIN2(MAX2(rel, (long long)HB8_NEG), (long long)U);
            }
        }
        long long fo =
            (vf[HB_VL8 - 1] == (int8_t)HB8_NEG) ? none : (long long)vf[HB_VL8 - 1] + (long long)hlane[HB_VL8 - 1];
        if (cin != none) {
            long long prop = cin + (long long)seg * (long long)h;
            fo = (fo == none) ? prop : MAX2(fo, prop);
        }

        k = 0;
        while (v8any(vcarry > cH[k] + vg)) {
            const v8_t hk = v8max(cH[k], vcarry);
            cH[k] = hk;
            if (k > 0) {
                const v8_t vd = v8max(pOD[k], vg) + vh;
                cV[k] = pV[k] + hk - cH[k - 1];
                cOD[k] = v8max(vd - hk, vF);
            }
            if (++k == seg) break;
            vcarry = v8max(v8max(vcarry + vh, vF) - pV[k], vF);
        }
        if (k > 0 && k < seg) {
            cV[k] = pV[k] + cH[k] - cH[k - 1];
        }

        const score_t h0 = (score_t)((long long)col0 - (long long)col0_prev);
        cV[0] = pV[0] + cH[0] - v8shift(cH[seg - 1], (int8_t)h0);
        cOD[0] = v8max(vd0 - cH[0], vF);

        hfirst += (score_t)cH[0][0];
        hlast += (score_t)cH[kl][ll];
        for (l = 0; l < HB_VL8; l++) hlane[l] += (score_t)cH[seg - 1][l];

        if (right != NULL) {
            right->H[r + 1] = hlast;
            right->F[r + 1] = (fo == none || fo <= HB_NEG) ? HB_NEG : (score_t)fo;
            if (((r + 1) & (HB_PUB_ROWS - 1)) == 0 || r + 1 == rows) hb_publish_row(right, r + 2);
        }

        col0_prev = col0;
        tmp = pV;
        pV = cV;
        cV = tmp;
        tmp = pOD;
        pOD = cOD;
        cOD = tmp;
    }

    if (left == NULL) oc[(ptrdiff_t)c0 * ostep] = od[(ptrdiff_t)c0 * ostep] = col0;
    long long H = hfirst;
    for (i = 0; i < width; i++) {
        k = i % seg;
        l = i / seg;
        if (i != 0) H += (long long)pV[k][l];
        oc[(ptrdiff_t)(c0 + i + 1) * ostep] = (score_t)H;
        od[(ptrdiff_t)(c0 + i + 1) * ostep] = (score_t)(H + (long long)pOD[k][l]);
    }
}

// 16-bit lanes, twice as many per vector, for hb_block_pass16()
typedef int16_t v16_t __attribute__((vector_size(HB_VL16 * sizeof(int16_t))));

#define HB16_MAX_PARTS 1024

ALN_INLINE v16_t v16splat(int16_t x) {
    return (v16_t){0} + x;
}

ALN_INLINE v16_t v16max(v16_t a, v16_t b) {
    v16_t gt = a > b;
    return (a & gt) | (b & ~gt);
}

ALN_INLINE v16_t v16shift(v16_t v, int16_t x) {
#if HB_VL16 == 32
    return __builtin_shufflevector(v, v16splat(x), 32, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18,
                                   19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30);
#elif HB_VL16 == 16
    return __builtin_shufflevector(v, v16splat(x), 16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14);
#else
    return __builtin_shufflevector(v, v16splat(x), 8, 0, 1, 2, 3, 4, 5, 6);
#endif
}

ALN_INLINE bool v16any(v16_t v) {
    int16_t r = 0;
    int l;
    for (l = 0; l < HB_VL16; l++) r |= v[l];
    return r != 0;
}

// One part of a 16-bit block (see hb_block_pass16()): columns c0 ..
// c0+width-1 of the pass, its rows and profile, and its reference, the
// score of the column on its left in the row last filled
typedef struct {
    size_t c0, width, seg;
    v16_t *H, *Hn, *D, *prof;
    score_t ref;
} hb16_part_t;

// The next row of part s, given its left column's score in that row (col0)
// and the insertion gap entering it (fstart), from the row of the sequence
// whose character has code `code`. Gives the same for the part on the right:
// the score of the last column (*hlast) and the gap leaving it (*fout)
ALN_INLINE void hb16_row(hb16_part_t* s, size_t code, score_t col0, score_t fstart, score_t g, score_t h,
                         score_t* hlast, score_t* fout) {
    const size_t seg = s->seg;
    const v16_t vg = v16splat((int16_t)g), vh = v16splat((int16_t)h);
    const v16_t vneg = v16splat(HB16_NEG);
    const v16_t* pr = s->prof + code * seg;
    v16_t *H = s->H, *Hn = s->Hn, *D = s->D, vdiag, vf, vd, vc;
    size_t k, l;

    // The new reference less the old: off the row above
    const v16_t vdelta = v16splat((int16_t)(col0 - s->ref)), vhd = vh - vdelta;
    const long long frel = MAX2((long long)fstart - col0, (long long)HB16_NEG);

    vdiag = v16shift(H[seg - 1], 0) - vdelta; // the old reference less itself
    vf = v16shift(vneg, (int16_t)frel);
    for (k = 0; k < seg; k++) {
        vd = v16max(D[k], H[k] + vg) + vhd;
        vc = v16max(v16max(vd, vf), vdiag + pr[k]);
        vdiag = H[k] - vdelta;
        D[k] = vd;
        Hn[k] = vc;
        vf = v16max(vf, vc + vg) + vh;
    }

    long long fo = vf[HB_VL16 - 1];

    // Lazy F with the carries found first (see hb_block_pass())
    vf = v16shift(vf, HB16_NEG);
    for (l = 2; l < HB_VL16; l++) {
        long long carry = (long long)vf[l - 1] + (long long)seg * h;
        if (carry > vf[l]) vf[l] = (int16_t)carry;
    }
    fo = MAX2(fo, (long long)vf[HB_VL16 - 1] + (long long)seg * h);
    k = 0;
    while (v16any(vf > Hn[k] + vg)) {
        Hn[k] = v16max(Hn[k], vf);
        if (++k == seg) break;
        vf = v16max(vf + vh, vneg);
    }

    *hlast = Hn[seg - 1][HB_VL16 - 1] + col0;
    *fout = fo <= HB16_NEG ? HB_NEG : (score_t)(fo + col0);
    s->H = Hn;
    s->Hn = H;
    s->ref = col0;
}

// hb_block_pass() with 16-bit lanes: the same values, for a block whose top
// row (if any) is all real scores. The block is cut into parts of at most
// st->w16 columns (a multiple of HB_VL16 but the last), filled one row at a
// time, left to right; each part hands the next its last column's score
// and the insertion gap leaving it, as blocks do. A part keeps each row
// less one 32-bit score, the row's cell in the column on its left, and
// every cell of the row lies within HB16_RANGE of it: a cell is at least
// that cell plus a gap across the part, and at most the score of the best
// path from the left column down to it, which crosses the part's columns
// with at most one gap open, a substitution score per column and a gap
// extension per row it moves down more than across, while the left column
// loses one per row (see hb_state_init()). Moving to the next row's
// reference takes the difference off the cells above, in the gap extension
// for the deletion and once more for the diagonal
ALN_TARGET_CLONES
static void hb_block_pass16(const hb_block_args_t* blk) {
    hb_state_t* const st = blk->st;
    const char *const a = blk->a, *const b = blk->b;
    const ptrdiff_t astep = blk->astep, bstep = blk->bstep, ostep = blk->ostep;
    const size_t rows = blk->rows, c0 = blk->c0, width = blk->width;
    const score_t t0 = blk->t0;
    score_t *const oc = blk->oc, *const od = blk->od;
    void* const buf = blk->buf;
    hb_boundary_t *const left = blk->left, *const right = blk->right;
    const hb_top_t* const top = blk->top;
    const scoring_t* scoring = st->scoring;
    const sub_table_t* t = &st->table;
    const score_t g = scoring->gap_open, h = scoring->gap_extend;
    const size_t nparts = (width + st->w16 - 1) / st->w16;
    const size_t pw = ((width + nparts - 1) / nparts + HB_VL16 - 1) / HB_VL16 * HB_VL16;
    hb16_part_t parts[nparts];
    v16_t* next = buf;
    size_t r, s, k, l, p, c;
    if (nparts > 1) __atomic_add_fetch(&hirschberg_parts16, 1, __ATOMIC_RELAXED);

    // Each part's rows and profile, then its top row: row 0, or the strip's
    // top row, less the reference (padding lanes copy the last column, so
    // they stay in range too)
    score_t col0 = t0, fstart, hl, fo;
    for (s = 0; s < nparts; s++) {
        hb16_part_t* q = &parts[s];
        q->c0 = c0 + s * pw;
        q->width = s + 1 < nparts ? pw : width - s * pw;
        q->seg = (q->width + HB_VL16 - 1) / HB_VL16;
        const size_t seg = q->seg;
        q->H = next;
        q->Hn = q->H + seg;
        q->D = q->Hn + seg;
        q->prof = q->D + seg;
        next = q->prof + t->n * seg;

        memset(q->prof, 0, t->n * seg * sizeof(v16_t));
        for (p = 0; p < q->width; p++) {
            size_t row = t->code[(unsigned char)b[(ptrdiff_t)(q->c0 + p) * bstep]] * t->n;
            l = p / seg;
            k = p - l * seg;
            for (c = 0; c < t->n; c++) q->prof[c * seg + k][l] = (int16_t)t->scores[row + c];
        }

        if (s == 0 && left != NULL) {
            size_t seen0 = 0;
            hb_wait_row(left, 0, &seen0);
            q->ref = left->H[0];
        } else if (top != NULL)
            q->ref = top->H[q->c0];
        else
            q->ref = q->c0 == 0 ? 0 : g + (score_t)q->c0 * h;
        if (s == 0 && left == NULL && top != NULL) col0 = top->col0;

        for (k = 0; k < seg; k++)
            for (l = 0; l < HB_VL16; l++) {
                p = q->c0 + MIN2(l * seg + k, q->width - 1) + 1;
                score_t hv = top == NULL ? g + (score_t)p * h : top->H[p];
                score_t dv = top == NULL ? hv + g : top->D[p];
                q->H[k][l] = (int16_t)(hv - q->ref);
                q->D[k][l] = (int16_t)MAX2((long long)dv - (long long)q->ref, (long long)HB16_NEG);
            }
    }

    if (right != NULL) {
        right->H[0] = top == NULL ? g + (score_t)(c0 + width) * h : top->H[c0 + width];
        right->F[0] = HB_NEG; // not used
        hb_publish_row(right, 1);
    }

    size_t left_seen = 0;
    for (r = 0; r < rows; r++) {
        const size_t code = t->code[(unsigned char)a[(ptrdiff_t)r * astep]];

        if (left == NULL) {
            col0 += h;
            fstart = col0 + g + h;
        } else {
            hb_wait_row(left, r + 1, &left_seen);
            col0 = left->H[r + 1];
            fstart = left->F[r + 1];
        }
        hl = col0;
        fo = fstart;
        for (s = 0; s < nparts; s++) hb16_row(&parts[s], code, hl, fo, g, h, &hl, &fo);

        if (right != NULL) {
            right->H[r + 1] = hl;
            right->F[r + 1] = fo;
            if (((r + 1) & (HB_PUB_ROWS - 1)) == 0 || r + 1 == rows) hb_publish_row(right, r + 2);
        }
    }

    if (left == NULL) oc[(ptrdiff_t)c0 * ostep] = od[(ptrdiff_t)c0 * ostep] = col0;
    for (s = 0; s < nparts; s++) {
        const hb16_part_t* q = &parts[s];
        for (l = 0; l < HB_VL16; l++)
            for (k = 0, p = l * q->seg; k < q->seg && p < q->width; k++, p++) {
                oc[(ptrdiff_t)(q->c0 + p + 1) * ostep] = q->H[k][l] + q->ref;
                od[(ptrdiff_t)(q->c0 + p + 1) * ostep] = q->D[k][l] + q->ref;
            }
    }
}

// Striped SIMD (Farrar 2007) version of one pass of hb_diff() over the
// columns c0 .. c0+width-1 of the pass: gives exactly the same values as the
// scalar loops. Rows run over `rows` characters of a starting at a[0] and
// moving by astep (+1 forward, -1 reverse); columns run over characters of b
// the same way (bstep), b pointing at column 0 of the pass. t0 is tb or te.
// The last row is written to oc[p*ostep] (best score) and od[p*ostep]
// (ending in a deletion) for column p in pass order; the first block also
// writes column p = 0.
// The insertion (horizontal) gap feeds back into the best score of the same
// row, so Farrar's lazy F loop carries it across segment boundaries (with
// the carries found first, see the loop). That is
// exact only for gap_open <= 0 and gap_extend <= 0, which the caller checks.
// left / right are the boundaries shared with neighbouring blocks (NULL at
// the ends). A block with a right neighbour must have width a multiple of
// ALN_VL, so its last column is the last cell of its last lane.
// top, if not NULL, gives the top row and left column of a strip instead
ALN_TARGET_CLONES
static void hb_block_pass(const hb_block_args_t* blk) {
    hb_state_t* const st = blk->st;
    const char *const a = blk->a, *const b = blk->b;
    const ptrdiff_t astep = blk->astep, bstep = blk->bstep, ostep = blk->ostep;
    const size_t rows = blk->rows, c0 = blk->c0, width = blk->width;
    const score_t t0 = blk->t0;
    score_t *const oc = blk->oc, *const od = blk->od;
    void* const buf = blk->buf;
    hb_boundary_t *const left = blk->left, *const right = blk->right;
    const hb_top_t* const top = blk->top;
    // Four times the lanes (8-bit difference-encoded) where scores fit
    if ((top == NULL || top->real) && st->diff8_ok && width >= HB_VL8 && (right == NULL || width % HB_VL8 == 0)) {
        hb_block_pass_diff8(blk);
        return;
    }
    // Twice the lanes where the scores fit (see hb_block_pass16())
    // (parts of at least 4 vectors' columns keep its rows and profiles within
    // the space this block's 32-bit ones take; at most HB16_MAX_PARTS parts,
    // as their list is on the stack)
    if ((top == NULL || top->real) && st->w16 >= 4 * HB_VL16 && (width + st->w16 - 1) / st->w16 <= HB16_MAX_PARTS &&
        (right == NULL || width % HB_VL16 == 0)) {
        hb_block_pass16(blk);
        return;
    }

    const scoring_t* scoring = st->scoring;
    const sub_table_t* t = &st->table;
    const score_t g = scoring->gap_open, h = scoring->gap_extend;
    const vscore_t vg = vsplat(g), vh = vsplat(h), vneg = vsplat(HB_NEG);
    const size_t seg = (width + ALN_VL - 1) / ALN_VL;
    vscore_t *H = buf, *Hn = H + seg, *D = Hn + seg, *prof = D + seg;
    vscore_t *tmp, vdiag, vf, vd, vc;
    size_t r, k, l, p, c;

    // prof[c*seg + k] lane l: score of a character with code c against the
    // b character in column c0+l*seg+k (0 for padding past the block)
    memset(prof, 0, t->n * seg * sizeof(vscore_t));
    for (p = 0; p < width; p++) {
        size_t row = t->code[(unsigned char)b[(ptrdiff_t)(c0 + p) * bstep]] * t->n;
        l = p / seg;
        k = p - l * seg;
        for (c = 0; c < t->n; c++) prof[c * seg + k][l] = t->scores[row + c];
    }

    // Row 0: only insertions; or the strip's top row (padding: HB_NEG)
    for (k = 0; k < seg; k++)
        for (l = 0; l < ALN_VL; l++) {
            p = l * seg + k;
            if (top == NULL) {
                H[k][l] = g + (score_t)(c0 + p + 1) * h;
                D[k][l] = H[k][l] + g;
            } else {
                H[k][l] = p < width ? top->H[c0 + p + 1] : HB_NEG;
                D[k][l] = p < width ? top->D[c0 + p + 1] : HB_NEG;
            }
        }
    if (right != NULL) {
        right->H[0] = top == NULL ? g + (score_t)(c0 + width) * h : top->H[c0 + width];
        right->F[0] = HB_NEG; // not used
        hb_publish_row(right, 1);
    }

    // The column left of the block: column 0 (only deletions) for the first
    // block, otherwise the last column of the block on the left
    score_t col0 = t0, col0_prev = 0, fstart;
    const bool neg_left = top != NULL && top->neg_left;
    // (with a left block, its last column comes from the boundary instead:
    // the left block may be writing top->H[c0] as the strip's output)
    if (top != NULL && left == NULL) {
        col0 = top->col0;
        col0_prev = top->H[c0];
    }

    size_t left_seen = 0;
    for (r = 0; r < rows; r++) {
        const vscore_t* pr = prof + (size_t)t->code[(unsigned char)a[(ptrdiff_t)r * astep]] * seg;

        if (neg_left && left == NULL) {
            col0 = fstart = HB_NEG;
        } else if (left == NULL) {
            col0 += h;
            fstart = col0 + g + h;
        } else {
            hb_wait_row(left, r + 1, &left_seen);
            col0_prev = left->H[r];
            col0 = left->H[r + 1];
            fstart = left->F[r + 1];
        }

        vdiag = vshift(H[seg - 1], col0_prev);
        vf = vshift(vneg, fstart); // lanes after 0 are fixed below
        for (k = 0; k < seg; k++) {
            vd = vmax(D[k], H[k] + vg) + vh;
            vc = vmax(vmax(vd, vf), vdiag + pr[k]);
            vdiag = H[k];
            D[k] = vd;
            Hn[k] = vc;
            vf = vmax(vf, vc + vg) + vh;
        }

        // Insertion gap leaving the last lane: into the next block
        score_t fout = vf[ALN_VL - 1];

        // Lazy F with the carries found first: what lane l passes to lane l+1
        // is the better of its own and what it was passed, less seg gap
        // extensions (a scan over the lanes, as in alignment_diff.inc). Each
        // lane then takes its carry along its cells while it could still raise
        // a best score, once, rather than the carries going round the lanes
        // until they stop (up to ALN_VL-1 times). A carry stopped early can
        // never win later: the gap leaving that cell already beats it
        vf = vshift(vf, HB_NEG);
        for (l = 2; l < ALN_VL; l++) {
            long long carry = (long long)vf[l - 1] + (long long)seg * h;
            if (carry > vf[l]) vf[l] = (score_t)carry;
        }
        fout = (score_t)MAX2((long long)fout, (long long)vf[ALN_VL - 1] + (long long)seg * h);
        k = 0;
        while (vany(vf > Hn[k] + vg)) {
            Hn[k] = vmax(Hn[k], vf);
            if (++k == seg) break;
            vf = vmax(vf + vh, vneg);
        }

        if (right != NULL) {
            right->H[r + 1] = Hn[seg - 1][ALN_VL - 1];
            right->F[r + 1] = fout;
            if (((r + 1) & (HB_PUB_ROWS - 1)) == 0 || r + 1 == rows) hb_publish_row(right, r + 2);
        }

        tmp = H;
        H = Hn;
        Hn = tmp;
        col0_prev = col0;
    }

    if (left == NULL) oc[(ptrdiff_t)c0 * ostep] = od[(ptrdiff_t)c0 * ostep] = col0;
    for (l = 0; l < ALN_VL; l++)
        for (k = 0, p = l * seg; k < seg && p < width; k++, p++) {
            oc[(ptrdiff_t)(c0 + p + 1) * ostep] = H[k][l];
            od[(ptrdiff_t)(c0 + p + 1) * ostep] = D[k][l];
        }
}

// One column block of a pass, run on its own thread
static void* hb_block_thread(void* ptr) {
    hb_block_pass(ptr);
    return NULL;
}

// One pass of hb_diff() over the n columns c0+1 .. c0+n: as one block, or
// split into column blocks on several threads when it is big enough (see
// hb_block_pass()). A whole pass has c0 = 0 and top = NULL
void hb_pass_striped(const hb_block_args_t* pass, int threads) {
    hb_state_t* const st = pass->st;
    const size_t rows = pass->rows, c0 = pass->c0, n = pass->width;
    // At least one vector of columns per block, so no block is empty
    const size_t min_cols = MAX2(st->opts.hb_block_min_cols, (size_t)ALN_VL);
    size_t nblocks = 1, i;
    if (threads > 1 && (double)rows * (double)n >= (double)st->opts.hb_block_min_cells && n >= 2 * min_cols) {
        nblocks = MIN2((size_t)threads, n / min_cols);
    }

    if (nblocks <= 1) {
        hb_block_pass(pass);
        return;
    }

    // Blocks of equal width (a multiple of HB_VL8, HB_VL16 or ALN_VL);
    // the last takes the rest
    const size_t unit = (st->diff8_ok && n / nblocks >= HB_VL8) ? HB_VL8 : (n / nblocks >= HB_VL16 ? HB_VL16 : ALN_VL);
    size_t width = (n / nblocks) / unit * unit;
    size_t seg = (n - width * (nblocks - 1) + ALN_VL - 1) / ALN_VL; // widest
    size_t seg8 = (n - width * (nblocks - 1) + HB_VL8 - 1) / HB_VL8;
    size_t valign = MAX2(sizeof(vscore_t), (size_t)HB_VL8);
    if (seg > SIZE_MAX / sizeof(vscore_t) / (3 + st->table.n) || seg8 > SIZE_MAX / (size_t)HB_VL8 / (5 + st->table.n)) {
        hb_nomem(st);
        return;
    }
    size_t bufsize = MAX2((3 + st->table.n) * seg * sizeof(vscore_t), (5 + st->table.n) * seg8 * (size_t)HB_VL8);
    if (bufsize > SIZE_MAX - valign) {
        hb_nomem(st);
        return;
    }
    bufsize = (bufsize + valign - 1) / valign * valign;
    if (bufsize > SIZE_MAX / nblocks || rows + 1 > SIZE_MAX / (2 * sizeof(score_t)) / (nblocks - 1)) {
        hb_nomem(st);
        return;
    }
    // Per-block state on the heap: this runs on a pass thread, whose stack
    // (512 KB on macOS) thousands of blocks would not fit
    hb_block_args_t* args = aln_malloc(nblocks * sizeof(*args));
    hb_boundary_t* bounds = aln_aligned_alloc(64, (nblocks - 1) * sizeof(*bounds));
    pthread_t* thread_ids = aln_malloc(nblocks * sizeof(*thread_ids));
    bool* started = aln_malloc(nblocks * sizeof(*started));
    void* bufs = aln_aligned_alloc(valign, bufsize * nblocks);
    score_t* edges = aln_malloc(2 * (nblocks - 1) * (rows + 1) * sizeof(score_t));
    if (args == NULL || bounds == NULL || thread_ids == NULL || started == NULL || bufs == NULL || edges == NULL) {
        free(args);
        free(bounds);
        free(thread_ids);
        free(started);
        free(bufs);
        free(edges);
        hb_nomem(st);
        return;
    }

    for (i = 0; i + 1 < nblocks; i++) {
        bounds[i].H = edges + 2 * i * (rows + 1);
        bounds[i].F = bounds[i].H + (rows + 1);
        atomic_init(&bounds[i].done, 0);
        atomic_init(&bounds[i].waiters, 0);
        const bool mu_ok = pthread_mutex_init(&bounds[i].mu, NULL) == 0;
        if (!mu_ok || pthread_cond_init(&bounds[i].cv, NULL) != 0) {
            if (mu_ok) pthread_mutex_destroy(&bounds[i].mu);
            for (size_t j = 0; j < i; j++) {
                pthread_cond_destroy(&bounds[j].cv);
                pthread_mutex_destroy(&bounds[j].mu);
            }
            free(args);
            free(bounds);
            free(thread_ids);
            free(started);
            free(bufs);
            free(edges);
            hb_nomem(st);
            return;
        }
    }

    for (i = 0; i < nblocks; i++) {
        args[i] = *pass;
        args[i].c0 = c0 + i * width;
        args[i].width = i + 1 < nblocks ? width : n - i * width;
        args[i].buf = (char*)bufs + i * bufsize;
        args[i].left = i > 0 ? &bounds[i - 1] : pass->left;
        args[i].right = i + 1 < nblocks ? &bounds[i] : NULL;
    }

    // Block 0 runs here; the rest on their own threads. A block whose thread
    // cannot start runs here too, after the blocks to its left
    for (i = 1; i < nblocks; i++) started[i] = pthread_create(&thread_ids[i], NULL, hb_block_thread, &args[i]) == 0;
    hb_block_thread(&args[0]);
    for (i = 1; i < nblocks; i++) {
        if (started[i])
            pthread_join(thread_ids[i], NULL);
        else
            hb_block_thread(&args[i]);
    }
    for (i = 0; i + 1 < nblocks; i++) {
        pthread_cond_destroy(&bounds[i].cv);
        pthread_mutex_destroy(&bounds[i].mu);
    }

    free(args);
    free(bounds);
    free(thread_ids);
    free(started);
    free(bufs);
    free(edges);
}

// One whole pass of hb_diff() over the n columns 1 .. n (as
// hb_block_args_t, without the block fields), on up to threads threads:
// banded over the diagonals dlo .. dhi when dlo <= dhi
// (hb_pass_banded()), or saving the rows of save on the way
// (hb_pass_saving())
typedef struct {
    hb_state_t* st;
    const char* a;
    ptrdiff_t astep;
    size_t rows;
    const char* b;
    ptrdiff_t bstep;
    size_t n;
    score_t t0;
    score_t *oc, *od;
    ptrdiff_t ostep;
    void* buf;
    ptrdiff_t dlo, dhi;
    size_t total_m;
    score_t lower;
    int threads;
    const hb_chain_t* save;
} hb_pass_args_t;

// The block a pass runs as: the pass's fields, from row `from` of a, over
// rows rows and the columns c0+1 .. c0+width, writing oc / od by column
// with stride ostep (the pass's own, or 1 for a strip's top row)
static hb_block_args_t hb_pass_block(const hb_pass_args_t* p, size_t from, size_t rows, size_t c0, size_t width,
                                     score_t* oc, score_t* od, ptrdiff_t ostep, const hb_top_t* top) {
    hb_block_args_t blk = {p->st,    p->a + (ptrdiff_t)from * p->astep,
                           p->astep, rows,
                           p->b,     p->bstep,
                           c0,       width,
                           p->t0,    oc,
                           od,       ostep,
                           p->buf,   NULL,
                           NULL,     top};
    return blk;
}

// Banded version of hb_pass_striped() over all n columns: only cells on
// diagonals dlo <= j - i <= dhi (row i, column j of the pass) need to be
// right. The rows are cut into strips; each strip runs over just the columns
// its rows' diagonals reach, with HB_NEG for the column on its left and for
// top-row cells the strip above did not compute. Cells next to those come
// out too low, never too high, and cells whose best path stays inside the
// band are exact. Columns of the last row outside the strip get HB_NEG
static void hb_pass_banded(const hb_pass_args_t* p) {
    hb_state_t* const st = p->st;
    const size_t rows = p->rows, n = p->n;
    const score_t t0 = p->t0;
    score_t *const oc = p->oc, *const od = p->od;
    const ptrdiff_t ostep = p->ostep, dlo = p->dlo, dhi = p->dhi;
    const score_t g = st->scoring->gap_open, h = st->scoring->gap_extend;
    size_t strip = st->opts.hb_band_strip_rows;
    if (strip == 0) strip = MAX2(256, (size_t)(dhi - dlo + 1) / 4);

    // Last row of the strip above, by column; the first strip starts at row 0
    score_t* top_h = aln_malloc(2 * (n + 1) * sizeof(score_t));
    if (top_h == NULL) {
        hb_nomem(st);
        return;
    }
    score_t* top_d = top_h + n + 1;
    size_t i0, j, hs, c0 = 0, jr = n, jr_prev = n, c0_prev = 0;
    ptrdiff_t sdlo = dlo, sdhi = dhi;
    top_h[0] = top_d[0] = 0;
    for (j = 1; j <= n; j++) {
        top_h[j] = g + (score_t)j * h;
        top_d[j] = top_h[j] + g;
    }

    // Reusable buffers for peeling row 0 and column c0+1 of each strip so the
    // interior can run 8-bit diff or 16-bit relative SIMD instead of 32-bit
    const bool can_narrow = st->diff8_ok || st->w16 >= 4 * HB_VL16;
    score_t *prow_h = NULL, *prow_d = NULL, *pcol_h = NULL, *pcol_d = NULL, *pcol_f = NULL;
    size_t prow_cap = 0, pcol_cap = 0;

    for (i0 = 0; i0 < rows; i0 += hs) {
        if (c0_prev > 0) sdlo = MAX2(sdlo, (ptrdiff_t)c0_prev + 1 - (ptrdiff_t)(i0 + 1));
        const size_t span_d = sdhi >= sdlo ? (size_t)(sdhi - sdlo) + 1 : 1;
        const size_t srows = i0 == 0 ? strip : MIN2(strip, MAX2((size_t)32, span_d / 2));
        hs = MIN2(srows, rows - i0);
        // Columns the band reaches in rows i0+1 .. i0+hs
        ptrdiff_t lo = (ptrdiff_t)i0 + 1 + sdlo, hi = (ptrdiff_t)(i0 + hs) + sdhi;
        c0 = lo <= 1 ? 0 : (size_t)lo - 1;
        jr = hi <= 0 ? 0 : (hi >= (ptrdiff_t)n ? n : (size_t)hi);
        if (jr <= c0) {
            c0 = MIN2(c0, n);
            jr = c0;
            break;
        }
        c0_prev = c0;
        // Columns the strip above did not reach
        for (j = jr_prev + 1; j <= jr; j++) top_h[j] = top_d[j] = HB_NEG;
        jr_prev = jr;

        const size_t width = jr - c0;
        bool peeled = false;
        if (can_narrow && width >= 2 && hs >= 2) {
            if (width + 1 > prow_cap) {
                score_t* nh = aln_malloc(2 * (width + 1) * sizeof(score_t));
                if (nh != NULL) {
                    free(prow_h);
                    prow_h = nh;
                    prow_d = nh + (width + 1);
                    prow_cap = width + 1;
                }
            }
            if (hs + 1 > pcol_cap) {
                score_t* nc = aln_malloc(3 * (hs + 1) * sizeof(score_t));
                if (nc != NULL) {
                    free(pcol_h);
                    pcol_h = nc;
                    pcol_d = nc + (hs + 1);
                    pcol_f = nc + 2 * (hs + 1);
                    pcol_cap = hs + 1;
                }
            }
            if (prow_h != NULL && prow_cap >= width + 1 && pcol_h != NULL && pcol_cap >= hs + 1) {
                const sub_table_t* t = &st->table;
                const size_t tn = t->n;
                // Peel row r = 0 (sequence row i0)
                const int* col_a0 = t->scores + t->code[(unsigned char)p->a[(ptrdiff_t)i0 * p->astep]];
                score_t col0_val = c0 > 0 ? HB_NEG : (i0 == 0 ? t0 : top_h[0]) + h;
                score_t s_diag = top_h[c0];
                score_t c_val = col0_val;
                score_t e_val = c0 > 0 ? HB_NEG : col0_val + g;
                prow_h[0] = col0_val;
                prow_d[0] = col0_val;
                for (size_t i = 1; i <= width; i++) {
                    const size_t x = c0 + i;
                    const size_t rb = t->code[(unsigned char)p->b[(ptrdiff_t)(x - 1) * p->bstep]] * tn;
                    e_val = MAX2(e_val, c_val + g) + h;
                    const score_t d_val = MAX2(top_d[x], top_h[x] + g) + h;
                    c_val = MAX3(d_val, e_val, s_diag + col_a0[rb]);
                    s_diag = top_h[x];
                    prow_h[i] = c_val;
                    prow_d[i] = d_val;
                }
                // Peel column c0 + 1 for rows r = 0 .. hs - 1
                pcol_h[0] = prow_h[1];
                pcol_d[0] = prow_d[1];
                pcol_f[0] = HB_NEG;
                const size_t rb0 = t->code[(unsigned char)p->b[(ptrdiff_t)c0 * p->bstep]] * tn;
                score_t lc_prev = col0_val;
                score_t lc_cur = col0_val;
                for (size_t r = 1; r < hs; r++) {
                    const int* col_ar = t->scores + t->code[(unsigned char)p->a[(ptrdiff_t)(i0 + r) * p->astep]];
                    if (c0 == 0) {
                        lc_cur += h;
                        e_val = lc_cur + g + h;
                    } else {
                        lc_cur = HB_NEG;
                        e_val = HB_NEG;
                    }
                    const score_t d_val = MAX2(pcol_d[r - 1], pcol_h[r - 1] + g) + h;
                    const score_t h_val = MAX3(d_val, e_val, lc_prev + col_ar[rb0]);
                    pcol_h[r] = h_val;
                    pcol_d[r] = d_val;
                    pcol_f[r] = MAX2(e_val, h_val + g) + h;
                    lc_prev = lc_cur;
                }
                // Validate boundary invariants for narrow/diff interior
                const long long P = -((long long)g + h);
                const long long S = st->smax, T = -(long long)t->smin;
                const long long step_hi = S + P;
                bool valid = (pcol_h[0] > HB_NEG / 2);
                long long min_H = pcol_h[0];
                for (size_t i = 2; valid && i <= width; i++) {
                    const long long H = prow_h[i], diff = H - (long long)prow_h[i - 1];
                    if (H <= HB_NEG / 2 || diff < -P || diff > step_hi) valid = false;
                    min_H = MIN2(min_H, H);
                }
                for (size_t r = 1; valid && r < hs; r++) {
                    const long long H = pcol_h[r], diff = H - (long long)pcol_h[r - 1];
                    if (H <= HB_NEG / 2 || diff < -P || diff > step_hi) valid = false;
                    min_H = MIN2(min_H, H);
                }
                if (valid && min_H - (long long)(width + hs) * MAX2(T, P) <= HB_NEG / 2) valid = false;
                if (valid) {
                    if (c0 == 0) top_h[0] = top_d[0] = lc_cur;
                    for (size_t i = 1; i <= width; i++) {
                        top_h[c0 + i] = prow_h[i];
                        top_d[c0 + i] = prow_d[i];
                    }
                    hb_boundary_t peel_left;
                    peel_left.H = pcol_h;
                    peel_left.F = pcol_f;
                    atomic_init(&peel_left.done, hs + 1);
                    atomic_init(&peel_left.waiters, 0);
                    hb_top_t top = {top_h, top_d, pcol_h[0], false, true};
                    hb_block_args_t interior =
                        hb_pass_block(p, i0 + 1, hs - 1, c0 + 1, width - 1, top_h, top_d, 1, &top);
                    interior.left = &peel_left;
                    hb_pass_striped(&interior, p->threads);
                    top_h[c0 + 1] = pcol_h[hs - 1];
                    top_d[c0 + 1] = pcol_d[hs - 1];
                    peeled = true;
                }
            }
        }
        if (!peeled) {
            hb_top_t top = {top_h, top_d, i0 == 0 ? t0 : top_h[0], c0 > 0, false};
            const hb_block_args_t strip_pass = hb_pass_block(p, i0, hs, c0, width, top_h, top_d, 1, &top);
            hb_pass_striped(&strip_pass, p->threads);
        }
        // Out of memory in a strip: the ones below would build on stale rows
        if (__atomic_load_n(&st->nomem, __ATOMIC_RELAXED)) {
            free(prow_h);
            free(pcol_h);
            free(top_h);
            return;
        }
        if (c0 > 0) top_h[c0] = top_d[c0] = HB_NEG;

        // A*PA2 computational-volume strip narrowing when a lower bound is known
        sdlo = dlo;
        sdhi = dhi;
        if (p->lower != HB_NO_BOUND && h < 0 && i0 + hs < rows) {
            const size_t y = i0 + hs;
            const long long e2 = (long long)st->smax - 2LL * h;
            const ptrdiff_t D = (ptrdiff_t)n - (ptrdiff_t)p->total_m;
            ptrdiff_t nlo = PTRDIFF_MAX, nhi = PTRDIFF_MIN;
            const size_t jlo = c0 == 0 ? 0 : c0 + 1;
            for (j = jlo; j <= jr; j++) {
                if (top_h[j] <= HB_NEG / 2) continue;
                const size_t ri = p->total_m - y, rj = n - j;
                const long long bound = (long long)top_h[j] + (long long)st->smax * (long long)MIN2(ri, rj) +
                                        (long long)h * (long long)(ri > rj ? ri - rj : rj - ri);
                if (bound < p->lower) continue;
                const ptrdiff_t d = (ptrdiff_t)j - (ptrdiff_t)y;
                const ptrdiff_t dk = (ptrdiff_t)MIN2((bound - p->lower) / e2, (long long)(p->total_m + n));
                nlo = MIN2(nlo, MIN2(d, D) - dk);
                nhi = MAX2(nhi, MAX2(d, D) + dk);
            }
            if (nlo <= nhi) {
                sdlo = MAX2(sdlo, nlo);
                sdhi = MIN2(sdhi, nhi);
            }
        }
    }
    free(prow_h);
    free(pcol_h);

    for (j = 0; j <= n; j++) {
        bool in = j >= c0 && j <= jr;
        oc[(ptrdiff_t)j * ostep] = in ? top_h[j] : HB_NEG;
        od[(ptrdiff_t)j * ostep] = in ? top_d[j] : HB_NEG;
    }
    free(top_h);
}

// hb_pass_striped() over all n columns that also writes the rows of save
// (NULL: none) on the way: it runs in pieces, each starting from the row the
// one before wrote, as a strip of hb_pass_banded() starts from the strip
// above
static void hb_pass_saving(const hb_pass_args_t* p) {
    const hb_chain_t* save = p->save;
    hb_top_t top;
    const hb_top_t* tp = NULL;
    size_t done = 0, k;
    for (k = 0; save != NULL && k < save->len; k++) {
        const hb_block_args_t piece =
            hb_pass_block(p, done, save->rows[k] - done, 0, p->n, save->h[k], save->d[k], 1, tp);
        hb_pass_striped(&piece, p->threads);
        if (__atomic_load_n(&p->st->nomem, __ATOMIC_RELAXED)) return;
        top = (hb_top_t){save->h[k], save->d[k], save->h[k][0], false, true};
        tp = &top;
        done = save->rows[k];
    }
    const hb_block_args_t rest = hb_pass_block(p, done, p->rows - done, 0, p->n, p->oc, p->od, p->ostep, tp);
    hb_pass_striped(&rest, p->threads);
}

static void* hb_pass_thread(void* ptr) {
    const hb_pass_args_t* p = ptr;
    if (p->dlo <= p->dhi)
        hb_pass_banded(p);
    else
        hb_pass_saving(p);
    return NULL;
}

// Half-width of the band an m x n sub-problem needs for a path scoring at
// least `lower` (see alignment_band_width())
static size_t hb_band(const hb_state_t* st, size_t m, size_t n, score_t lower) {
    return alignment_band_width(st->smax, st->scoring->gap_extend, m, n, lower);
}

// Is a band of half-width w over n columns narrow enough to be worth it?
static bool hb_band_pays(const hb_state_t* st, size_t m, size_t n, size_t w) {
    if (!st->opts.hb_band || w >= n) return false;
    double cols = (double)(m > n ? m - n : n - m) + 2.0 * (double)w + 1;
    double strip = st->opts.hb_band_strip_rows ? (double)st->opts.hb_band_strip_rows : MAX2(256, cols / 4);
    return cols + strip < 0.6 * (double)n;
}

#endif /* HB_STRIPED */

// Forward and reverse passes of hb_diff() without SIMD, or just one of them
// (do_f, do_r). Each also writes the rows of its save chain (NULL: none)
void hb_passes_scalar(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, size_t imid, score_t tb,
                      score_t te, bool do_f, bool do_r, const hb_chain_t* fsave, const hb_chain_t* rsave) {
    const score_t g = st->scoring->gap_open, h = st->scoring->gap_extend;
    score_t *cc = st->cc, *dd = st->dd, *rr = st->rr, *ss = st->ss;
    score_t s, c, e, t;
    size_t i, j, k;
    // Substitution scores: column of the table for a[i], row for each b[j]
    const int* col;
    const size_t* row_b = st->row_b + (b - st->b);

    // Forward pass: best scores for a[0..imid) against b[0..j),
    // cc ending in any state, dd ending in a deletion
    if (do_f) {
        cc[0] = 0;
        t = g;
        for (j = 1; j <= n; j++) {
            t += h;
            cc[j] = t;
            dd[j] = t + g;
        }

        t = tb;
        for (i = 1, k = 0; i <= imid; i++) {
            col = st->table.scores + st->table.code[(unsigned char)a[i - 1]];
            s = cc[0];
            t += h;
            c = t;
            cc[0] = c;
            e = t + g;
            for (j = 1; j <= n; j++) {
                e = MAX2(e, c + g) + h;
                dd[j] = MAX2(dd[j], cc[j] + g) + h;
                c = MAX3(dd[j], e, s + col[row_b[j - 1]]);
                s = cc[j];
                cc[j] = c;
            }
            if (fsave != NULL && k < fsave->len && i == fsave->rows[k]) {
                memcpy(fsave->h[k], cc, (n + 1) * sizeof(score_t));
                memcpy(fsave->d[k], dd, (n + 1) * sizeof(score_t));
                fsave->d[k][0] = cc[0];
                k++;
            }
        }
        dd[0] = cc[0];
    }

    // Reverse pass: best scores for a[imid..m) against b[j..n),
    // rr starting in any state, ss starting with a deletion
    if (do_r) {
        rr[n] = 0;
        t = g;
        for (j = n; j-- > 0;) {
            t += h;
            rr[j] = t;
            ss[j] = t + g;
        }

        t = te;
        for (i = m, k = 0; i-- > imid;) {
            col = st->table.scores + st->table.code[(unsigned char)a[i]];
            s = rr[n];
            t += h;
            c = t;
            rr[n] = c;
            e = t + g;
            for (j = n; j-- > 0;) {
                e = MAX2(e, c + g) + h;
                ss[j] = MAX2(ss[j], rr[j] + g) + h;
                c = MAX3(ss[j], e, s + col[row_b[j]]);
                s = rr[j];
                rr[j] = c;
            }
            // in pass order: column n first
            if (rsave != NULL && k < rsave->len && m - i == rsave->rows[k]) {
                for (j = 0; j <= n; j++) {
                    rsave->h[k][n - j] = rr[j];
                    rsave->d[k][n - j] = ss[j];
                }
                rsave->d[k][0] = rr[n];
                k++;
            }
        }
        ss[n] = rr[n];
    }
}

bool hirschberg_check_striped = false;

#ifdef HB_STRIPED
// Testing aid: redo the passes without SIMD and count any difference. A
// banded row may be lower than the scalar one but never higher, and must
// give the same split
void hb_check_striped(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, size_t imid, score_t tb,
                      score_t te, bool banded) {
    size_t bytes = (n + 1) * sizeof(score_t), j;
    score_t* copy = malloc(4 * bytes);
    if (copy == NULL) {
        fprintf(stderr, "%s:%i: Out of memory\n", __FILE__, __LINE__);
        exit(EXIT_FAILURE);
    }
    size_t midj, midj2;
    int type, type2;
    score_t midc = hb_midpoint(st, n, &midj, &type);
    memcpy(copy, st->cc, bytes);
    memcpy(copy + (n + 1), st->dd, bytes);
    memcpy(copy + 2 * (n + 1), st->rr, bytes);
    memcpy(copy + 3 * (n + 1), st->ss, bytes);
    hb_passes_scalar(st, a, b, m, n, imid, tb, te, true, true, NULL, NULL);
    bool differs;
    if (banded) {
        differs = hb_midpoint(st, n, &midj2, &type2) != midc || midj2 != midj || type2 != type;
        for (j = 0; j <= n; j++)
            differs |= copy[j] > st->cc[j] || copy[n + 1 + j] > st->dd[j] || copy[2 * (n + 1) + j] > st->rr[j] ||
                       copy[3 * (n + 1) + j] > st->ss[j];
    } else {
        differs = memcmp(copy, st->cc, bytes) != 0 || memcmp(copy + (n + 1), st->dd, bytes) != 0 ||
                  memcmp(copy + 2 * (n + 1), st->rr, bytes) != 0 || memcmp(copy + 3 * (n + 1), st->ss, bytes) != 0;
    }
    // Alignments on several threads may count at once
    if (differs) __atomic_add_fetch(&hirschberg_striped_mismatches, 1, __ATOMIC_RELAXED);
    free(copy);
}

bool hb_ensure_vbuf(hb_state_t* st, bool need_second) {
    const size_t valign = MAX2(sizeof(vscore_t), (size_t)HB_VL8);
    if (st->vbuf == NULL) {
        st->vbuf = aln_aligned_alloc(valign, st->vbuf_bytes);
        if (st->vbuf == NULL) {
            hb_nomem(st);
            return false;
        }
    }
    if (need_second && st->vbuf2 == NULL) {
        st->vbuf2 = aln_aligned_alloc(valign, st->vbuf_bytes);
        if (st->vbuf2 == NULL) {
            hb_nomem(st);
            return false;
        }
    }
    return true;
}

void hb_passes_striped(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, size_t imid, score_t tb,
                       score_t te, ptrdiff_t dlo, ptrdiff_t dhi, score_t lower, bool do_f, bool do_r,
                       const hb_chain_t* fsave, const hb_chain_t* rsave) {
    if (!hb_ensure_vbuf(st, do_r)) return;
    // In the reverse pass, diagonal j - i becomes (n - m) - (j - i): the band
    // around 0 .. n-m maps onto itself
    hb_pass_args_t fwd = {
        st, a, 1, imid, b, 1, n, tb, st->cc, st->dd, 1, st->vbuf, dlo, dhi, m, lower, st->pass_threads, fsave};
    hb_pass_args_t rev = {
        st,  a + m - 1, -1, m - imid, b + n - 1,        -1,   n, te, st->rr + n, st->ss + n, -1, st->vbuf2,
        dlo, dhi,       m,  lower,    st->pass_threads, rsave};
    pthread_t thread;
    // Passes run at the same time share the threads: with the full count
    // each, twice as many threads as cores slowed 50 kb unrelated pairs
    // (0.31 -> 0.39 s) and tripled the CPU time. With one thread, they run
    // one after the other
    if (do_f && do_r && st->pass_threads >= 2 && (double)m * (double)n >= HB_THREAD_CELLS) {
        fwd.threads = rev.threads = MAX2(1, st->pass_threads / 2);
        if (pthread_create(&thread, NULL, hb_pass_thread, &rev) == 0) {
            hb_pass_thread(&fwd);
            pthread_join(thread, NULL);
            return;
        }
        fwd.threads = rev.threads = st->pass_threads; // one after the other
    }
    if (do_f) hb_pass_thread(&fwd);
    if (do_r) hb_pass_thread(&rev);
}

// Can the SIMD passes be used on an m x n sub-problem? Building the score
// profile costs O(n x alphabet), so only on those with enough rows to pay
// for it
bool hb_simd_ok(const hb_state_t* st, size_t m, size_t n) {
    return st->opts.striped && st->simd_ok && HB_FAST_VMAX() && st->scoring->gap_open <= 0 &&
           st->scoring->gap_extend <= 0 && n >= 2 * ALN_VL && m >= 32 && m >= 2 * st->table.n;
}

// Banded forward and reverse passes of hb_diff() (see hb_passes()). Cells
// too far from the main diagonals to be on a path scoring `lower` are
// skipped. Banded rows are never too high and are exact along every best
// path inside the band, so if the best score found (a real alignment's)
// needs no wider band, the band held every best path and the split is the
// same as without a band. Otherwise widen it and try again; with no bound
// to start from, try a narrow band first: it costs little, and its score
// shows how wide the band must be. Returns false, with nothing
// usable in the rows, once a band would be too wide to pay
bool hb_passes_banded(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, size_t imid, score_t tb,
                      score_t te, score_t lower) {
    size_t w = lower == HB_NO_BOUND ? st->opts.hb_band_min_width : hb_band(st, m, n, lower);
    const ptrdiff_t D = (ptrdiff_t)n - (ptrdiff_t)m;
    size_t midj;
    int type;

    score_t lb = lower;
    while (hb_band_pays(st, m, n, w)) {
        hb_passes_striped(st, a, b, m, n, imid, tb, te, MIN2(0, D) - (ptrdiff_t)w, MAX2(0, D) + (ptrdiff_t)w, lb, true,
                          true, NULL, NULL);
        if (st->nomem) return true; // hb_diff() stops
        if (hirschberg_check_striped) __atomic_add_fetch(&hirschberg_banded_passes, 1, __ATOMIC_RELAXED);
        score_t midc = hb_midpoint(st, n, &midj, &type);
        size_t need = hb_band(st, m, n, midc);
        if (need <= w) {
            if (hirschberg_check_striped) hb_check_striped(st, a, b, m, n, imid, tb, te, true);
            return true;
        }
        w = MAX2(need, 2 * w);
        if (lb == HB_NO_BOUND || midc > lb) lb = midc;
    }
    return false;
}
#endif
