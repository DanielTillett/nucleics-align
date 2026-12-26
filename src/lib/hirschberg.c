/*
 hirschberg.c
 url: https://github.com/DanielTillett/nucleics-align
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 license: BSD 3-Clause, see LICENSE
 date: Nov 2026
 */

#include <stdlib.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>
#include <limits.h>
#include <stdatomic.h>
#include <unistd.h>

#include "hirschberg_internal.h"
#include "alignment_cuts.h"
#include "alignment_fill_internal.h"
#ifdef HB_STRIPED
#include <pthread.h>
#endif

static void hb_emit_del(hb_state_t* st, const char* a, size_t n) {
    size_t i;
    for (i = 0; i < n; i++, st->pos++) {
        st->out_a[st->pos] = a[i];
        st->out_b[st->pos] = '-';
        st->ops[st->pos] = GAP_B;
    }
}

static void hb_emit_ins(hb_state_t* st, const char* b, size_t n) {
    size_t i;
    for (i = 0; i < n; i++, st->pos++) {
        st->out_a[st->pos] = '-';
        st->out_b[st->pos] = b[i];
        st->ops[st->pos] = GAP_A;
    }
}

// Column-block threading of a pass: blocks of columns run on separate
// threads, each one row behind the block to its left. Tests lower these
size_t hirschberg_block_min_cells = 4000000; // rows x columns
size_t hirschberg_block_min_cols = 1024;     // columns per block
int hirschberg_max_threads = 0;              // see hirschberg.h; 0: half the CPUs

// Banded passes (see hb_diff()). Tests lower the last two
bool hirschberg_band_enabled = true;
size_t hirschberg_band_strip_rows = 0; // rows per strip; 0: automatic
size_t hirschberg_band_min_width = 64; // first band to try with no bound
size_t hirschberg_banded_passes = 0;

// Rows reused down the recursion (see hb_diff())
size_t hirschberg_reuse_depth = 2;
size_t hirschberg_reuse_min_rows = 32;
size_t hirschberg_reused_rows = 0;

static void hb_chain_free(hb_chain_t* c) {
    while (c->len > 0) free(c->h[--c->len]);
}

// Drop the last row of c
static void hb_chain_pop(hb_chain_t* c) {
    free(c->h[--c->len]);
}

// Rows for a pass of `rows` rows over `width` columns to save: row r for
// the nearest sub-problem below it, then the rows of the sub-problems below
// that one, as long as they have enough rows. A forward pass serves the
// first half of each (r/2 rows next), a reverse pass the second (r - r/2).
// An allocation that fails only saves fewer rows
static void hb_chain_plan(const hb_state_t* st, hb_chain_t* c, size_t rows, size_t r, bool reverse, size_t width) {
    const size_t depth = MIN2(st->opts.hb_reuse_depth, (size_t)HB_CHAIN_MAX);
    const size_t min_rows = MAX2(st->opts.hb_reuse_min_rows, (size_t)2);
    size_t k;
    c->len = 0;
    // r falls at each step (r - r/2 < r for r >= 2) and stays below rows
    for (; c->len < depth && r >= min_rows && r < rows; r = reverse ? r - r / 2 : r / 2) {
        score_t* t = aln_malloc(2 * (width + 1) * sizeof(score_t));
        if (t == NULL) break;
        c->h[c->len] = t;
        c->d[c->len] = t + width + 1;
        c->rows[c->len++] = r;
    }
    // into rising order
    for (k = 0; k < c->len / 2; k++) {
        size_t o = c->len - 1 - k, r2 = c->rows[k];
        score_t *h = c->h[k], *d = c->d[k];
        c->h[k] = c->h[o];
        c->d[k] = c->d[o];
        c->rows[k] = c->rows[o];
        c->h[o] = h;
        c->d[o] = d;
        c->rows[o] = r2;
    }
}

// Keep columns 0 .. width (in pass order) of the rows of c, for a
// sub-problem that narrow: what the rows held down the recursion add up to
// stays within a few rows of the whole problem. If out of memory, drops them
static void hb_chain_trim(hb_chain_t* c, size_t width) {
    size_t k;
    for (k = 0; k < c->len; k++) {
        score_t* t = aln_malloc(2 * (width + 1) * sizeof(score_t));
        if (t == NULL) {
            hb_chain_free(c);
            return;
        }
        memcpy(t, c->h[k], (width + 1) * sizeof(score_t));
        memcpy(t + width + 1, c->d[k], (width + 1) * sizeof(score_t));
        free(c->h[k]);
        c->h[k] = t;
        c->d[k] = t + width + 1;
    }
}

// Copy the last row of c into a pass's rows h, d over columns 0 .. n (the
// reverse rows the other way round), and drop it
static void hb_chain_take(hb_chain_t* c, size_t n, bool reverse, score_t* h, score_t* d) {
    const size_t k = c->len - 1;
    size_t p;
    for (p = 0; p <= n; p++) {
        size_t j = reverse ? n - p : p;
        h[j] = c->h[k][p];
        d[j] = c->d[k][p];
    }
    hb_chain_pop(c);
    __atomic_add_fetch(&hirschberg_reused_rows, 1, __ATOMIC_RELAXED);
}

size_t hirschberg_striped_mismatches = 0;
size_t hirschberg_part16_max_cols = 0, hirschberg_parts16 = 0;
size_t hirschberg_diff8_passes = 0;
bool hirschberg_myers_enabled = true;
size_t hirschberg_myers_scores = 0;

// The score by Myers' bit-vector algorithm (alignment_myers_score()) where
// the scoring is unit cost and tests have not turned it off
static bool hb_myers(const hb_state_t* st, const char* a, size_t len_a, const char* b, size_t len_b, score_t* score) {
    if (!hirschberg_myers_enabled || !alignment_myers_score(&st->table, st->scoring, a, len_a, b, len_b, score))
        return false;
    __atomic_add_fetch(&hirschberg_myers_scores, 1, __ATOMIC_RELAXED);
    return true;
}

#ifdef HB_STRIPED
// As hb_myers(), with the banded phase only (declines on divergent pairs,
// which the striped passes then take on several threads)
static bool hb_myers_banded(const hb_state_t* st, const char* a, size_t len_a, const char* b, size_t len_b,
                            score_t* score) {
    if (!hirschberg_myers_enabled || !alignment_myers_score_banded(&st->table, st->scoring, a, len_a, b, len_b, score))
        return false;
    __atomic_add_fetch(&hirschberg_myers_scores, 1, __ATOMIC_RELAXED);
    return true;
}
#endif

bool hirschberg_simd_available(const alignment_options_t* options) {
#ifdef HB_STRIPED
    const bool striped = options ? options->striped : alignment_striped_enabled;
    return striped && HB_FAST_VMAX();
#else
    (void)options;
    return false;
#endif
}

score_t hb_midpoint(const hb_state_t* st, size_t n, size_t* midj, int* type) {
    const score_t g = st->scoring->gap_open;
    const score_t *cc = st->cc, *dd = st->dd, *rr = st->rr, *ss = st->ss;
    score_t midc = cc[0] + rr[0], c;
    size_t j;
    *midj = 0;
    *type = 1;

    for (j = 0; j <= n; j++) {
        c = cc[j] + rr[j];
        if (c > midc) {
            midc = c;
            *midj = j;
            *type = 1;
        }
        c = dd[j] + ss[j] - g; // gap open counted on both sides
        if (c > midc) {
            midc = c;
            *midj = j;
            *type = 2;
        }
    }
    return midc;
}

// Forward and reverse passes of hb_diff(), into cc, dd (row imid from the
// top) and rr, ss (from the bottom), unless out of memory (st->nomem).
// lower: see hb_diff(). fwd / rev: rows saved by the passes above (see
// hb_diff()), the last one this sub-problem's own row imid from the top /
// bottom if not empty. A pass over all columns takes that row instead of
// making it, or else saves rows for the sub-problems below. Afterwards fwd
// / rev hold the rows for those below
static void hb_passes(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, size_t imid, score_t tb,
                      score_t te, score_t lower, hb_chain_t* fwd, hb_chain_t* rev) {
    // Banded unit-cost Myers split rows: 64 cells per CPU word inside the
    // exact Ukkonen band when a lower bound is known (beats 32-bit/8-bit
    // striped SIMD on unit-cost pairs)
    if (hirschberg_myers_enabled && tb == 0 && te == 0 && lower != HB_NO_BOUND && lower <= 0 && fwd->len == 0 &&
        rev->len == 0 &&
        alignment_myers_row_banded(&st->table, st->scoring, a, imid, b, n, m, -(long long)lower, false, HB_NO_BOUND / 4,
                                   st->cc) &&
        alignment_myers_row_banded(&st->table, st->scoring, a + imid, m - imid, b, n, m, -(long long)lower, true,
                                   HB_NO_BOUND / 4, st->rr)) {
        memcpy(st->dd, st->cc, (n + 1) * sizeof(score_t));
        memcpy(st->ss, st->rr, (n + 1) * sizeof(score_t));
        return;
    }
#ifdef HB_STRIPED
    const bool simd = hb_simd_ok(st, m, n);
    if (simd && hb_passes_banded(st, a, b, m, n, imid, tb, te, lower)) {
        // Banded rows are not exact, so not saved; the ones below still are
        if (fwd->len > 0) hb_chain_pop(fwd);
        if (rev->len > 0) hb_chain_pop(rev);
        return;
    }
#endif
    const bool do_f = fwd->len == 0, do_r = rev->len == 0;
    const size_t rrows = m - imid; // rows of the reverse pass
    if (!do_f) hb_chain_take(fwd, n, false, st->cc, st->dd);
    if (!do_r) hb_chain_take(rev, n, true, st->rr, st->ss);
// Unit-cost Myers split rows on one thread (faster than unbanded striped
// SIMD on divergent unit-cost pairs; with gap_open == 0, type 2 in
// hb_midpoint() requires strict '>' and cannot win over type 1)
#ifdef HB_STRIPED
    const bool one_thread = st->pass_threads <= 1;
#else
    const bool one_thread = true;
#endif
    if (hirschberg_myers_enabled && tb == 0 && te == 0 && one_thread &&
        (!do_f || alignment_myers_row(&st->table, st->scoring, a, imid, b, n, false, st->cc)) &&
        (!do_r || alignment_myers_row(&st->table, st->scoring, a + imid, rrows, b, n, true, st->rr))) {
        if (do_f) memcpy(st->dd, st->cc, (n + 1) * sizeof(score_t));
        if (do_r) memcpy(st->ss, st->rr, (n + 1) * sizeof(score_t));
        return;
    }
    if (do_f) hb_chain_plan(st, fwd, imid, imid / 2, false, n);
    if (do_r) hb_chain_plan(st, rev, rrows, rrows - rrows / 2, true, n);
#ifdef HB_STRIPED
    if (simd) {
        hb_passes_striped(st, a, b, m, n, imid, tb, te, 0, -1, HB_NO_BOUND, do_f, do_r, fwd, rev);
        if (hirschberg_check_striped && !st->nomem) hb_check_striped(st, a, b, m, n, imid, tb, te, false);
        return;
    }
#endif
    (void)lower;
    hb_passes_scalar(st, a, b, m, n, imid, tb, te, do_f, do_r, fwd, rev);
}

// Align a[0..m) with b[0..n), appending to the output; stops, with the
// output incomplete, if out of memory (st->nomem).
// tb / te: score of opening a deletion that touches the start / end of this
// sub-problem; 0 if it continues a deletion already paid for by the caller.
// lower: a score some alignment of this sub-problem reaches (from the
// caller's split), or HB_NO_BOUND. It narrows the band of the SIMD passes.
// fwd / rev: rows saved for this sub-problem and those below it (taken over
// and freed here). A forward pass's row i depends only on tb, a[0..i) and
// the columns up to its own, so row i of this sub-problem's forward pass,
// cut to the first n_L + 1 columns, is row i of the forward pass of the
// first half (same corner, same tb, a and b starting at the same place).
// Likewise a reverse pass's row serves the second half, which shares the
// bottom-right corner and te. A pass over all columns saves the rows its
// half and the halves of that half will need, if they split at the same
// rows (a deletion across the middle row shifts them by one; such rows go
// unused). Banded rows are lower than exact off the best paths, so only
// unbanded passes save rows
#ifdef HB_STRIPED
static void hb_diff(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, score_t tb, score_t te,
                    score_t lower, hb_chain_t* fwd, hb_chain_t* rev);

typedef struct {
    hb_state_t st;
    const char *a, *b;
    size_t m, n;
    score_t tb, te, lower;
    hb_chain_t* rev;
} hb_diff_task_t;

static void* hb_diff_thread(void* ptr) {
    hb_diff_task_t* task = ptr;
    hb_chain_t none = {.len = 0};
    hb_diff(&task->st, task->a, task->b, task->m, task->n, task->tb, task->te, task->lower, &none, task->rev);
    return NULL;
}

// Run the left and right recursive sub-problems of hb_diff() in parallel
// when multiple threads are available and both halves are large enough.
// Returns true if both halves ran (or nomem occurred), false to fall back
// to the serial path
static bool hb_diff_parallel(hb_state_t* st, const char* a1, const char* b1, size_t m1, size_t n1, score_t tb1,
                             score_t te1, score_t lower1, hb_chain_t* fwd, const char* mid_a, size_t mid_del,
                             const char* a2, const char* b2, size_t m2, size_t n2, score_t tb2, score_t te2,
                             score_t lower2, hb_chain_t* rev) {
    if (st->pass_threads < 2 || m1 <= 1 || n1 == 0 || m2 <= 1 || n2 == 0) return false;
    const double w1 = (double)m1 * (double)n1;
    const double w2 = (double)m2 * (double)n2;
    if (w1 < HB_THREAD_CELLS || w2 < HB_THREAD_CELLS) return false;

    score_t* rrows = aln_malloc(4 * (n2 + 1) * sizeof(score_t));
    if (rrows == NULL) return false;

    const int orig_threads = st->pass_threads;
    int t_left = (int)(orig_threads * (w1 / (w1 + w2)) + 0.5);
    if (t_left < 1) t_left = 1;
    if (t_left >= orig_threads) t_left = orig_threads - 1;
    const int t_right = orig_threads - t_left;

    const size_t right_base = st->pos + m1 + n1 + mid_del;
    hb_diff_task_t task;
    task.st = *st;
    task.st.cc = rrows;
    task.st.dd = rrows + (n2 + 1);
    task.st.rr = rrows + 2 * (n2 + 1);
    task.st.ss = rrows + 3 * (n2 + 1);
    task.st.out_a = st->out_a + right_base;
    task.st.out_b = st->out_b + right_base;
    task.st.ops = st->ops + right_base;
    task.st.pos = 0;
    task.st.nomem = false;
    task.st.vbuf = NULL;
    task.st.vbuf2 = NULL;
    task.st.pass_threads = t_right;
    {
        const size_t seg = (n2 + ALN_VL - 1) / ALN_VL + 1;
        const size_t seg8 = (n2 + HB_VL8 - 1) / HB_VL8 + 1;
        const size_t valign = MAX2(sizeof(vscore_t), (size_t)HB_VL8);
        const size_t bytes32 = (3 + st->table.n) * seg * sizeof(vscore_t);
        const size_t bytes8 = (5 + st->table.n) * seg8 * (size_t)HB_VL8;
        const size_t vbytes = MAX2(bytes32, bytes8);
        task.st.vbuf_bytes = (vbytes + valign - 1) / valign * valign;
    }
    task.a = a2;
    task.b = b2;
    task.m = m2;
    task.n = n2;
    task.tb = tb2;
    task.te = te2;
    task.lower = lower2;
    task.rev = rev;

    pthread_t tid;
    if (pthread_create(&tid, NULL, hb_diff_thread, &task) != 0) {
        free(rrows);
        return false;
    }

    st->pass_threads = t_left;
    hb_chain_t none = {.len = 0};
    hb_diff(st, a1, b1, m1, n1, tb1, te1, lower1, fwd, &none);
    pthread_join(tid, NULL);

    st->pass_threads = orig_threads;
    free(task.st.vbuf);
    free(task.st.vbuf2);
    free(rrows);

    if (task.st.nomem) hb_nomem(st);
    if (st->nomem) return true;

    if (mid_del > 0) hb_emit_del(st, mid_a, mid_del);
    const size_t rlen = task.st.pos;
    if (rlen > 0) {
        if (st->pos != right_base) {
            memmove(st->out_a + st->pos, st->out_a + right_base, rlen);
            memmove(st->out_b + st->pos, st->out_b + right_base, rlen);
            memmove(st->ops + st->pos, st->ops + right_base, rlen);
        }
        st->pos += rlen;
    }
    return true;
}
#endif

static void hb_diff(hb_state_t* st, const char* a, const char* b, size_t m, size_t n, score_t tb, score_t te,
                    score_t lower, hb_chain_t* fwd, hb_chain_t* rev) {
    const scoring_t* scoring = st->scoring;
    const score_t g = scoring->gap_open, h = scoring->gap_extend;
    size_t j;

    if (n == 0 || m <= 1) {
        hb_chain_free(fwd);
        hb_chain_free(rev);
    }
    if (n == 0) {
        hb_emit_del(st, a, m);
        return;
    }
    if (m == 0) {
        hb_emit_ins(st, b, n);
        return;
    }

    if (m == 1) {
        // Either delete a[0] and insert all of b, or align a[0] with some b[j-1]
        score_t best = MAX2(tb, te) + h + hb_gap(scoring, n), c;
        size_t best_j = 0;

        for (j = 1; j <= n; j++) {
            c = hb_gap(scoring, j - 1) + hb_sub(scoring, a[0], b[j - 1]) + hb_gap(scoring, n - j);
            if (c > best) {
                best = c;
                best_j = j;
            }
        }

        if (best_j == 0) {
            // Put the deletion next to whichever neighbouring deletion it joins
            if (tb >= te) {
                hb_emit_del(st, a, 1);
                hb_emit_ins(st, b, n);
            } else {
                hb_emit_ins(st, b, n);
                hb_emit_del(st, a, 1);
            }
        } else {
            hb_emit_ins(st, b, best_j - 1);
            st->out_a[st->pos] = a[0];
            st->out_b[st->pos] = b[best_j - 1];
            st->ops[st->pos] = MATCH;
            st->pos++;
            hb_emit_ins(st, b + best_j, n - best_j);
        }
        return;
    }

    const score_t *cc = st->cc, *dd = st->dd, *rr = st->rr, *ss = st->ss;
    size_t imid = m / 2, midj;
    int type;

    hb_chain_t none = {.len = 0};

    // Saved rows other than this sub-problem's own are of no use
    if (fwd->len > 0 && fwd->rows[fwd->len - 1] != imid) hb_chain_free(fwd);
    if (rev->len > 0 && rev->rows[rev->len - 1] != m - imid) hb_chain_free(rev);

    hb_passes(st, a, b, m, n, imid, tb, te, lower, fwd, rev);
    if (st->nomem) {
        hb_chain_free(fwd);
        hb_chain_free(rev);
        return;
    }
    hb_midpoint(st, n, &midj, &type);
    hb_chain_trim(fwd, midj);
    hb_chain_trim(rev, n - midj);

    // The best score of each half is known now: a bound for its own band
    if (type == 1) {
        score_t left = cc[midj], right = rr[midj];
#ifdef HB_STRIPED
        if (hb_diff_parallel(st, a, b, imid, midj, tb, g, left, fwd, NULL, 0, a + imid, b + midj, m - imid, n - midj, g,
                             te, right, rev))
            return;
#endif
        hb_diff(st, a, b, imid, midj, tb, g, left, fwd, &none);
        if (st->nomem) {
            hb_chain_free(rev);
            return;
        }
        hb_diff(st, a + imid, b + midj, m - imid, n - midj, g, te, right, &none, rev);
    } else {
        // Without a[imid-1] (opening or extending the deletion) and with the
        // deletion's end free
        score_t left = dd[midj] - g - h, right = ss[midj] - g - h;
#ifdef HB_STRIPED
        if (hb_diff_parallel(st, a, b, imid - 1, midj, tb, 0, left, fwd, a + imid - 1, 2, a + imid + 1, b + midj,
                             m - imid - 1, n - midj, 0, te, right, rev))
            return;
#endif
        hb_diff(st, a, b, imid - 1, midj, tb, 0, left, fwd, &none);
        if (st->nomem) {
            hb_chain_free(rev);
            return;
        }
        hb_emit_del(st, a + imid - 1, 2);
        hb_diff(st, a + imid + 1, b + midj, m - imid - 1, n - midj, 0, te, right, &none, rev);
    }
}

score_t hirschberg_score_alignment(const char* result_a, const char* result_b, const scoring_t* scoring) {
    const score_t g = scoring->gap_open, h = scoring->gap_extend;
    enum Matrix prev = MATCH;
    score_t score = 0;
    size_t i;

    for (i = 0; result_a[i] != '\0' && result_b[i] != '\0'; i++) {
        if (result_a[i] == '-') {
            score += (prev == GAP_A ? h : g + h);
            prev = GAP_A;
        } else if (result_b[i] == '-') {
            score += (prev == GAP_B ? h : g + h);
            prev = GAP_B;
        } else {
            score += hb_sub(scoring, result_a[i], result_b[i]);
            prev = MATCH;
        }
    }

    return score;
}

// The score of the alignment written, from the steps taken rather than the
// '-' characters, so sequences containing '-' or '\0' score as
// needleman_wunsch_align() scores them
static score_t hb_score_ops(const hb_state_t* st, const scoring_t* scoring) {
    const score_t g = scoring->gap_open, h = scoring->gap_extend;
    int prev = MATCH;
    score_t score = 0;
    size_t i;

    for (i = 0; i < st->pos; i++) {
        if (st->ops[i] == MATCH)
            score += hb_sub(scoring, st->out_a[i], st->out_b[i]);
        else
            score += (st->ops[i] == prev ? h : g + h);
        prev = st->ops[i];
    }

    return score;
}

bool hirschberg_align(const char* a, const char* b, const scoring_t* scoring, alignment_t* result) {
    return hirschberg_align2(a, b, strlen(a), strlen(b), scoring, result);
}

// Options that need the full matrices. A positive gap_open (opening a gap
// earns points) breaks the Myers-Miller split: its scores then differ from
// Needleman-Wunsch, so it is refused too
static bool hb_unsupported(const scoring_t* scoring) {
    return scoring->gap_open > 0 || scoring->no_start_gap_penalty || scoring->no_end_gap_penalty ||
           scoring->no_gaps_in_a || scoring->no_gaps_in_b || scoring->no_gaps_in_longest || scoring->no_mismatches;
}

#define HB_DABS(x) ((x) < 0 ? -(double)(x) : (double)(x))

// Every value the passes compute, and the sum of two at the split, must
// fit in an int. Penalties large enough to break this are refused
static bool hb_scores_in_range(const scoring_t* scoring, const sub_table_t* table, size_t len_a, size_t len_b) {
    double go = HB_DABS(scoring->gap_open), ge = HB_DABS(scoring->gap_extend);
    double sub = MAX2((double)table->smax, -(double)table->smin);
    double len = (double)len_a + (double)len_b + 2;
    double lo = 3 * go + len * ge + sub, hi = len * sub;
    return 2 * lo + go < (double)INT_MAX && 2 * hi < (double)INT_MAX;
}

static void hb_state_free(hb_state_t* st);

// Returns false if out of memory, with nothing to free
static bool hb_state_init(hb_state_t* st, const char* a, const char* b, size_t len_a, size_t len_b,
                          const scoring_t* scoring, const alignment_options_t* opts) {
    memset(st, 0, sizeof(*st));
    st->scoring = scoring;
    alignment_options_resolve(opts, &st->opts);

    score_t* rows = aln_malloc(4 * (len_b + 1) * sizeof(score_t));
    st->cc = rows;
    st->b = b;
    st->row_b = aln_malloc((len_b + 1) * sizeof(size_t));
    if (rows == NULL || st->row_b == NULL || !sub_table_build(&st->table, scoring, a, len_a, b, len_b)) {
        hb_state_free(st);
        return false;
    }
    size_t j;
    for (j = 0; j < len_b; j++) st->row_b[j] = st->table.code[(unsigned char)b[j]] * st->table.n;

    st->in_range = hb_scores_in_range(scoring, &st->table, len_a, len_b);

#ifdef HB_STRIPED
    // Three striped rows plus a profile row per character code
    size_t seg = (len_b + ALN_VL - 1) / ALN_VL + 1;
    // HB_NEG must stay below every real score, with room to add penalties.
    // No path through the matrices (including padding columns) has more than
    // len_a + len_b + ALN_VL steps, each scoring at most |gap_open| +
    // |gap_extend| or the largest substitution score in magnitude. Beyond a
    // conservative bound use the scalar passes
    {
        double gap = HB_DABS(scoring->gap_open) + HB_DABS(scoring->gap_extend);
        st->smax = st->table.smax;
        double sub = MAX2((double)st->smax, -(double)st->table.smin);
        double steps = (double)len_a + (double)len_b + ALN_VL + 2;
        st->simd_ok = steps * (gap + sub) < (double)(1 << 27);

        // 16-bit blocks (hb_block_pass16()): a cell of a W-column block lies
        // within W (smax + e) + p of the reference (e and p the gap extension
        // and open penalties, negated), the cells above it within one more row
        // (p + e + sub), and a sum taken before the next max adds at most p + e
        // + sub again
        double per_col = (double)st->smax + HB_DABS(scoring->gap_extend);
        double fixed = 4 * gap + 2 * sub;
        st->w16 = 0;
        if (st->opts.narrow && fixed < HB16_RANGE) {
            double w = per_col > 0 ? (HB16_RANGE - fixed) / per_col : 1e18;
            st->w16 = w >= 1e15 ? (size_t)1e15 : (size_t)w / HB_VL16 * HB_VL16;
        }
        // Narrower parts for tests (never below the smallest used)
        if (hirschberg_part16_max_cols > 0 && st->w16 >= 4 * HB_VL16)
            st->w16 = MAX2(MIN2(st->w16, hirschberg_part16_max_cols / HB_VL16 * HB_VL16), 4 * HB_VL16);

        // 8-bit difference-encoded pass eligibility (Astra 6.3 band-safe bounds)
        st->diff8_ok = false;
        st->diff8_ceil = 0;
        if (st->opts.diff && scoring->gap_open <= 0 && scoring->gap_extend <= 0) {
            const long long P = -((long long)scoring->gap_open + scoring->gap_extend);
            const long long E = -(long long)scoring->gap_extend;
            const long long S = st->table.smax, T = -(long long)st->table.smin;
            const long long U = S + 2 * P;
            const long long D = U + MAX2(T, 2 * P);
            if (E >= 0 && E <= P && (long long)HB8_NEG - U >= INT8_MIN && (long long)HB8_NEG - P >= INT8_MIN &&
                2 * U <= INT8_MAX && (long long)HB8_NEG < -(D + U)) {
                st->diff8_ok = true;
                st->diff8_ceil = (score_t)U;
            }
        }
    }

    // Threads per pass: the forward and reverse passes already run at once
    st->pass_threads = st->opts.hb_max_threads;
    if (st->pass_threads <= 0) {
        static atomic_int cached_cpus = 0;
        int cpus = atomic_load_explicit(&cached_cpus, memory_order_relaxed);
        if (cpus <= 0) {
            long n = sysconf(_SC_NPROCESSORS_ONLN);
            cpus = n > 0 ? (int)n : 1;
            atomic_store_explicit(&cached_cpus, cpus, memory_order_relaxed);
        }
        st->pass_threads = cpus > 1 ? cpus / 2 : 1;
    }
    if (st->pass_threads > ALN_MAX_THREADS) st->pass_threads = ALN_MAX_THREADS;

    st->vbuf = NULL;
    st->vbuf2 = NULL;
    size_t seg8 = (len_b + HB_VL8 - 1) / HB_VL8 + 1;
    size_t valign = MAX2(sizeof(vscore_t), (size_t)HB_VL8);
    if (seg > SIZE_MAX / sizeof(vscore_t) / (3 + st->table.n) || seg8 > SIZE_MAX / (size_t)HB_VL8 / (5 + st->table.n)) {
        sub_table_free(&st->table);
        free(st->row_b);
        free(rows);
        return false;
    }
    size_t bytes32 = (3 + st->table.n) * seg * sizeof(vscore_t);
    size_t bytes8 = (5 + st->table.n) * seg8 * (size_t)HB_VL8;
    size_t vbytes = MAX2(bytes32, bytes8);
    if (vbytes > SIZE_MAX - valign) {
        sub_table_free(&st->table);
        free(st->row_b);
        free(rows);
        return false;
    }
    st->vbuf_bytes = (vbytes + valign - 1) / valign * valign;
#endif

    st->dd = rows + (len_b + 1);
    st->rr = rows + 2 * (len_b + 1);
    st->ss = rows + 3 * (len_b + 1);
    return true;
}

static void hb_state_free(hb_state_t* st) {
    free(st->cc); // all four rows
    free(st->row_b);
#ifdef HB_STRIPED
    free(st->vbuf);
    free(st->vbuf2);
#endif
    sub_table_free(&st->table);
}

bool hirschberg_align2(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                       alignment_t* result) {
    return hirschberg_align_opts(a, b, len_a, len_b, scoring, NULL, result);
}

// The unchecked aligners' result: true for ALN_OK, false for
// ALN_ERR_UNSUPPORTED (the scoring, or penalties too large), and the
// error printed and the program ended for anything else
static bool hb_unchecked(aln_status_t status, const aln_error_t* e) {
    if (status == ALN_OK) return true;
    if (status == ALN_ERR_UNSUPPORTED) return false;
    alignment_fprint_error(stderr, e);
    exit(EXIT_FAILURE);
}

// hirschberg_align_opts(), returning ALN_ERR_UNSUPPORTED where it returns
// false, or ALN_ERR_NOMEM with no alignment in result
static aln_status_t hb_align(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                             const alignment_options_t* opts, alignment_t* result) {
    if (hb_unsupported(scoring)) return ALN_ERR_UNSUPPORTED;

    alignment_options_t eff;
    if (opts != NULL)
        eff = *opts;
    else
        alignment_options_default(&eff);

    // Certified interior waypoint cuts (non-strict: optimal score & alignment
    // in strictly linear space, solving each independent segment with Hirschberg)
    if (eff.cuts) {
        sub_table_t ctable;
        if (!sub_table_build(&ctable, scoring, a, len_a, b, len_b)) return ALN_ERR_NOMEM;
        if (!hb_scores_in_range(scoring, &ctable, len_a, len_b)) {
            sub_table_free(&ctable);
            return ALN_ERR_UNSUPPORTED;
        }
        aln_cut_t* cuts = NULL;
        size_t ncuts = 0;
        if (alignment_find_cuts(&ctable, scoring, a, len_a, b, len_b, false, 0, &cuts, &ncuts)) {
            if (len_a > SIZE_MAX - len_b || len_a + len_b > SIZE_MAX - 1) {
                free(cuts);
                sub_table_free(&ctable);
                return ALN_ERR_NOMEM;
            }
            const size_t max_out = len_a + len_b;
            // Stage into temporary buffers so result stays untouched on failure
            char* tmp_a = aln_malloc(max_out + 1);
            char* tmp_b = aln_malloc(max_out + 1);
            alignment_t* seg_res = alignment_try_create(256);
            if (tmp_a == NULL || tmp_b == NULL || seg_res == NULL) {
                free(tmp_a);
                free(tmp_b);
                alignment_free(seg_res);
                free(cuts);
                sub_table_free(&ctable);
                return ALN_ERR_NOMEM;
            }
            alignment_options_t seg_opts = eff;
            seg_opts.cuts = false;
            size_t out_pos = 0;
            long long total_score = 0;
            aln_status_t status = ALN_OK;
            const size_t tn = ctable.n;
            for (size_t t = 0; t + 1 < ncuts; t++) {
                const size_t a0 = cuts[t].a, a1 = cuts[t + 1].a;
                const size_t b0 = cuts[t].b, b1 = cuts[t + 1].b;
                const size_t da = a1 - a0, db = b1 - b0;
                if (da == db) {
                    bool all_match = true;
                    long long seg_sc = 0;
                    for (size_t k = 0; k < da; k++) {
                        const size_t ca = ctable.code[(unsigned char)a[a0 + k]];
                        const size_t cb = ctable.code[(unsigned char)b[b0 + k]];
                        if (!ctable.is_match[cb * tn + ca]) {
                            all_match = false;
                            break;
                        }
                        seg_sc += ctable.scores[cb * tn + ca];
                    }
                    if (all_match) {
                        memcpy(tmp_a + out_pos, a + a0, da);
                        memcpy(tmp_b + out_pos, b + b0, da);
                        out_pos += da;
                        total_score += seg_sc;
                        continue;
                    }
                }
                status = hb_align(a + a0, b + b0, da, db, scoring, &seg_opts, seg_res);
                if (status != ALN_OK) break;
                if (out_pos + seg_res->length > max_out) {
                    status = ALN_ERR_UNSUPPORTED;
                    break;
                }
                memcpy(tmp_a + out_pos, seg_res->result_a, seg_res->length);
                memcpy(tmp_b + out_pos, seg_res->result_b, seg_res->length);
                out_pos += seg_res->length;
                total_score += seg_res->score;
            }
            alignment_free(seg_res);
            free(cuts);
            sub_table_free(&ctable);
            if (status == ALN_OK) {
                if (total_score < INT_MIN || total_score > INT_MAX) {
                    free(tmp_a);
                    free(tmp_b);
                    return ALN_ERR_UNSUPPORTED;
                }
                if (!alignment_reserve(result, out_pos)) {
                    free(tmp_a);
                    free(tmp_b);
                    return ALN_ERR_NOMEM;
                }
                memcpy(result->result_a, tmp_a, out_pos);
                memcpy(result->result_b, tmp_b, out_pos);
                result->result_a[out_pos] = '\0';
                result->result_b[out_pos] = '\0';
                result->length = out_pos;
                result->score = (score_t)total_score;
                result->pos_a = result->pos_b = 0;
                result->len_a = len_a;
                result->len_b = len_b;
                free(tmp_a);
                free(tmp_b);
                return ALN_OK;
            }
            free(tmp_a);
            free(tmp_b);
            if (status == ALN_ERR_NOMEM) return status;
            // Otherwise fall through to whole-pair Hirschberg
        } else {
            sub_table_free(&ctable);
        }
    }

    hb_state_t st;
    if (!hb_state_init(&st, a, b, len_a, len_b, scoring, opts)) return ALN_ERR_NOMEM;
    if (!st.in_range) {
        hb_state_free(&st);
        return ALN_ERR_UNSUPPORTED;
    }

    // Certified path-following corridor in strictly O(m + n) linear space;
    // if unavailable or out of memory, fall through to linear-space Hirschberg.
    if (st.opts.band && len_a >= 16384 && len_b >= 16384) {
        aln_status_t cst = alignment_corridor_align_linear(&st.table, scoring, a, len_a, b, len_b, &st.opts, result);
        if (cst == ALN_OK) {
            hb_state_free(&st);
            return ALN_OK;
        }
    }

    st.ops = aln_malloc(len_a + len_b + 1);
    if (st.ops == NULL || !alignment_reserve(result, len_a + len_b)) {
        free(st.ops);
        hb_state_free(&st);
        return ALN_ERR_NOMEM;
    }
    st.out_a = result->result_a;
    st.out_b = result->result_b;

    score_t lower = HB_NO_BOUND;
#ifdef HB_STRIPED
    if (st.opts.band && st.opts.band_wfa_budget > 0 && hb_simd_ok(&st, len_a, len_b) &&
        len_a <= SIZE_MAX / st.opts.band_wfa_budget) {
        score_t wfa_sc;
        if (alignment_wfa_score(&st.table, scoring, a, len_a, b, len_b, st.opts.band_wfa_budget * len_a, &wfa_sc))
            lower = wfa_sc;
    }
#endif

    hb_chain_t fwd = {.len = 0}, rev = {.len = 0};
    hb_diff(&st, a, b, len_a, len_b, scoring->gap_open, scoring->gap_open, lower, &fwd, &rev);
    hb_state_free(&st);
    if (st.nomem) {
        free(st.ops);
        result->result_a[0] = result->result_b[0] = '\0';
        result->length = 0;
        return ALN_ERR_NOMEM;
    }

    result->result_a[st.pos] = '\0';
    result->result_b[st.pos] = '\0';
    result->length = st.pos;
    result->score = hb_score_ops(&st, scoring);
    free(st.ops);
    result->pos_a = result->pos_b = 0;
    result->len_a = len_a;
    result->len_b = len_b;
    return ALN_OK;
}

bool hirschberg_align_opts(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                           const alignment_options_t* opts, alignment_t* result) {
    aln_error_t e = {ALN_OK, 0, 0};
    return hb_unchecked(hirschberg_align_checked(a, b, len_a, len_b, scoring, opts, result, &e), &e);
}

bool hirschberg_score(const char* a, const char* b, const scoring_t* scoring, score_t* score) {
    return hirschberg_score2(a, b, strlen(a), strlen(b), scoring, score);
}

static aln_status_t hb_score(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                             const alignment_options_t* opts, score_t* score);

// The checks the aligner makes before it would stop the program, in its
// order: options it refuses (and sizes it could not hold), then the
// scoring, then the range of scores
static aln_status_t hb_checked(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                               aln_error_t* err) {
    aln_error_t e = {ALN_OK, 0, 0};
    if (hb_unsupported(scoring)) e.status = ALN_ERR_UNSUPPORTED;
    // Rows of len_b + 1 scores, and the alignment's len_a + len_b steps
    else if (len_b >= SIZE_MAX / (4 * sizeof(score_t)) - 1 || len_a >= SIZE_MAX / 2 || len_b >= SIZE_MAX / 2)
        e.status = ALN_ERR_TOO_LONG;
    else
        alignment_scoring_complete(scoring, a, len_a, b, len_b, &e);
    if (err != NULL) *err = e;
    return e.status;
}

aln_status_t hirschberg_align_checked(const char* a, const char* b, size_t len_a, size_t len_b,
                                      const scoring_t* scoring, const alignment_options_t* opts, alignment_t* result,
                                      aln_error_t* err) {
    aln_status_t status = hb_checked(a, b, len_a, len_b, scoring, err);
    if (status == ALN_OK) {
        // ALN_ERR_UNSUPPORTED: penalties too large
        status = hb_align(a, b, len_a, len_b, scoring, opts, result);
        if (err != NULL) err->status = status;
    }
    if (status == ALN_ERR_NOMEM && result != NULL) {
        if (result->result_a != NULL) result->result_a[0] = '\0';
        if (result->result_b != NULL) result->result_b[0] = '\0';
        result->length = 0;
        result->score = 0;
        result->pos_a = result->pos_b = 0;
        result->len_a = result->len_b = 0;
    }
    return status;
}

aln_status_t hirschberg_score_checked(const char* a, const char* b, size_t len_a, size_t len_b,
                                      const scoring_t* scoring, const alignment_options_t* opts, score_t* score,
                                      aln_error_t* err) {
    aln_status_t status = hb_checked(a, b, len_a, len_b, scoring, err);
    if (status == ALN_OK) {
        status = hb_score(a, b, len_a, len_b, scoring, opts, score);
        if (err != NULL) err->status = status;
    }
    return status;
}

bool hirschberg_score2(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                       score_t* score) {
    return hirschberg_score_opts(a, b, len_a, len_b, scoring, NULL, score);
}

bool hirschberg_score_opts(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                           const alignment_options_t* opts, score_t* score) {
    aln_error_t e = {ALN_OK, 0, 0};
    return hb_unchecked(hirschberg_score_checked(a, b, len_a, len_b, scoring, opts, score, &e), &e);
}

// Cheap similarity gate for the --scoreonly WFA probe on short pairs
// (<= 4096 bp): skips WFA on unrelated pairs where wavefront expansion would
// exhaust its budget and add 2-3x overhead, while admitting similar pairs
// where WFA wins 2.4-3.6x.
static bool hb_wfa_likely_similar(const sub_table_t* table, const char* a, size_t len_a, const char* b, size_t len_b) {
    const size_t mx = MAX2(len_a, len_b);
    if (mx > 4096 || len_a == 0 || len_b == 0) return true;
    const size_t diff = len_a > len_b ? len_a - len_b : len_b - len_a;
    if (diff > mx / 4 + 16) return false;
    const unsigned char* code = table->code;
    const bool* is_match = table->is_match;
    const size_t tn = table->n;
    if (len_a < 64 || len_b < 64) {
        const size_t mn = MIN2(len_a, len_b);
        size_t matches = 0;
        for (size_t i = 0; i < mn; i++) {
            if (is_match[code[(unsigned char)b[i]] * tn + code[(unsigned char)a[i]]]) matches++;
        }
        return matches * 5 >= 2 * mn;
    }
    enum { K = 4, SAMPLES = 16, WIN = 16 };
    size_t hits = 0;
    for (size_t s = 0; s < SAMPLES; s++) {
        const size_t i = ((len_a - K) * s) / (SAMPLES - 1);
        const size_t ctr = (size_t)(((double)i * (double)(len_b - K)) / (double)(len_a - K));
        const size_t lo = ctr > WIN ? ctr - WIN : 0;
        const size_t hi = MIN2(len_b - K, ctr + WIN);
        const unsigned char ca0 = code[(unsigned char)a[i]];
        const unsigned char ca1 = code[(unsigned char)a[i + 1]];
        const unsigned char ca2 = code[(unsigned char)a[i + 2]];
        const unsigned char ca3 = code[(unsigned char)a[i + 3]];
        for (size_t j = lo; j <= hi; j++) {
            if (is_match[code[(unsigned char)b[j]] * tn + ca0] && is_match[code[(unsigned char)b[j + 1]] * tn + ca1] &&
                is_match[code[(unsigned char)b[j + 2]] * tn + ca2] &&
                is_match[code[(unsigned char)b[j + 3]] * tn + ca3]) {
                hits++;
                break;
            }
        }
    }
    return hits >= 5;
}

// hirschberg_score_opts(), returning ALN_ERR_UNSUPPORTED where it returns
// false, or ALN_ERR_NOMEM with score unset
static aln_status_t hb_score(const char* a, const char* b, size_t len_a, size_t len_b, const scoring_t* scoring,
                             const alignment_options_t* opts, score_t* score) {
    if (hb_unsupported(scoring)) return ALN_ERR_UNSUPPORTED;

    alignment_options_t eff;
    if (opts != NULL)
        eff = *opts;
    else
        alignment_options_default(&eff);
    if (eff.cuts) {
        sub_table_t ctable;
        if (!sub_table_build(&ctable, scoring, a, len_a, b, len_b)) return ALN_ERR_NOMEM;
        if (!hb_scores_in_range(scoring, &ctable, len_a, len_b)) {
            sub_table_free(&ctable);
            return ALN_ERR_UNSUPPORTED;
        }
        aln_cut_t* cuts = NULL;
        size_t ncuts = 0;
        if (alignment_find_cuts(&ctable, scoring, a, len_a, b, len_b, false, 0, &cuts, &ncuts)) {
            alignment_options_t seg_opts = eff;
            seg_opts.cuts = false;
            long long total_score = 0;
            aln_status_t status = ALN_OK;
            const size_t tn = ctable.n;
            for (size_t t = 0; t + 1 < ncuts; t++) {
                const size_t a0 = cuts[t].a, a1 = cuts[t + 1].a;
                const size_t b0 = cuts[t].b, b1 = cuts[t + 1].b;
                const size_t da = a1 - a0, db = b1 - b0;
                if (da == db) {
                    bool all_match = true;
                    long long seg_sc = 0;
                    for (size_t k = 0; k < da; k++) {
                        const size_t ca = ctable.code[(unsigned char)a[a0 + k]];
                        const size_t cb = ctable.code[(unsigned char)b[b0 + k]];
                        if (!ctable.is_match[cb * tn + ca]) {
                            all_match = false;
                            break;
                        }
                        seg_sc += ctable.scores[cb * tn + ca];
                    }
                    if (all_match) {
                        total_score += seg_sc;
                        continue;
                    }
                }
                score_t seg_s = 0;
                status = hb_score(a + a0, b + b0, da, db, scoring, &seg_opts, &seg_s);
                if (status != ALN_OK) break;
                total_score += seg_s;
            }
            free(cuts);
            sub_table_free(&ctable);
            if (status == ALN_OK) {
                if (total_score < INT_MIN || total_score > INT_MAX) return ALN_ERR_UNSUPPORTED;
                *score = (score_t)total_score;
                return ALN_OK;
            }
            if (status == ALN_ERR_NOMEM) return status;
        } else {
            sub_table_free(&ctable);
        }
    }

    hb_state_t st;
    if (!hb_state_init(&st, a, b, len_a, len_b, scoring, opts)) return ALN_ERR_NOMEM;
    if (!st.in_range) {
        hb_state_free(&st);
        return ALN_ERR_UNSUPPORTED;
    }
    const score_t g = scoring->gap_open;

    size_t midj;
    int type;

    // Unit-cost scoring: banded Myers beats speculative striped bands at any
    // thread count; on divergent pairs with multiple threads, let multi-threaded
    // striped SIMD handle the full pass instead of single-threaded full Myers
    bool scored;
#ifdef HB_STRIPED
    const bool simd = hb_simd_ok(&st, len_a, len_b);
    if (st.pass_threads <= 1)
        scored = hb_myers(&st, a, len_a, b, len_b, score);
    else
        scored = hb_myers_banded(&st, a, len_a, b, len_b, score);
#else
    scored = hb_myers(&st, a, len_a, b, len_b, score);
#endif

    if (scored) {
    } else if (st.opts.band && st.opts.band_wfa_budget > 0 && hb_wfa_likely_similar(&st.table, a, len_a, b, len_b)) {
        const size_t wfa_cap = (size_t)1 << 24;
        const size_t wb = st.opts.band_wfa_budget;
        const size_t wfa_budget = (wb <= wfa_cap / 4 && len_a <= wfa_cap / 4 / wb) ? 4 * wb * len_a : wfa_cap;
        if (alignment_wfa_score(&st.table, scoring, a, len_a, b, len_b, wfa_budget, score)) scored = true;
    }
    if (scored) {
    } else if (st.opts.band && len_a >= 16384 && len_b >= 16384) {
        if (alignment_corridor_score(&st.table, scoring, a, len_a, b, len_b, &st.opts, score) == ALN_OK) scored = true;
    }
    if (scored || st.nomem) {
    }
#ifdef HB_STRIPED
    // Banded forward and reverse passes of hb_diff(), which run at the same
    // time: every alignment crosses the middle row, so the best crossing is
    // the best score
    else if (simd && hb_passes_banded(&st, a, b, len_a, len_b, len_a / 2, g, g, HB_NO_BOUND)) {
        if (!st.nomem) *score = hb_midpoint(&st, len_b, &midj, &type);
    }
    // Otherwise one forward pass over every row of a: cc[len_b] is the best
    // score, ending in any state
    else if (simd && hb_ensure_vbuf(&st, false)) {
        const hb_block_args_t pass = {&st, a, 1, len_a, b, 1, 0, len_b, g, st.cc, st.dd, 1, st.vbuf, NULL, NULL, NULL};
        hb_pass_striped(&pass, st.pass_threads);
        if (!st.nomem) *score = st.cc[len_b];
    }
#endif
    else if (!st.nomem) {
        // with imid = len_a the reverse pass has no rows
        hb_passes_scalar(&st, a, b, len_a, len_b, len_a, g, g, true, false, NULL, NULL);
        *score = st.cc[len_b];
    }
    (void)midj;
    (void)type;

    hb_state_free(&st);
    return st.nomem ? ALN_ERR_NOMEM : ALN_OK;
}
