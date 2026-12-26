/*
 alignment_kernel.c
 Striped SIMD fill kernels, column-block threading, and Smith-Waterman scans.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#define _DEFAULT_SOURCE

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <limits.h>
#include <pthread.h>
#include <sched.h>
#include <stdatomic.h>
#include <unistd.h>

#include "alignment_fill_internal.h"
#include "alignment_macros.h"
#include "alignment_alloc.h"
#include "alignment_testing.h"

#ifdef ALN_STRIPED

// Publish progress every ALN_PUB_ROWS rows (plus the final row) to cut
// cross-core atomic traffic while keeping the pipeline full
#define ALN_PUB_ROWS 16

static inline void aln_publish_row(aln_done_t* d, size_t y) {
    atomic_store_explicit(&d->v, y, memory_order_release);
    atomic_thread_fence(memory_order_seq_cst);
    if (atomic_load_explicit(&d->waiters, memory_order_relaxed) > 0) {
        pthread_mutex_lock(&d->mu);
        pthread_cond_broadcast(&d->cv);
        pthread_mutex_unlock(&d->mu);
    }
}

static inline void aln_wake_right(aln_done_t* d) {
    if (d == NULL) return;
    // Publish SIZE_MAX so a late waiter registering after an abort never parks
    atomic_store_explicit(&d->v, SIZE_MAX, memory_order_release);
    atomic_thread_fence(memory_order_seq_cst);
    if (atomic_load_explicit(&d->waiters, memory_order_relaxed) > 0) {
        pthread_mutex_lock(&d->mu);
        pthread_cond_broadcast(&d->cv);
        pthread_mutex_unlock(&d->mu);
    }
}

// Wait until the block on the left has finished row y. Caches the last
// observed row in *seen so the common case needs no atomic load. Uses a
// bounded spin followed by a condition-variable wait to cut wasted CPU time.
// Returns false if a block stopped meanwhile (see alignment_block_t.stop)
static inline bool alignment_wait_row(aln_done_t* left_done, size_t y, atomic_bool* stop, size_t* seen) {
    if (*seen >= y) return true;
    unsigned spins = 0;
    size_t cur;
    while ((cur = atomic_load_explicit(&left_done->v, memory_order_acquire)) < y) {
        if (stop != NULL && atomic_load_explicit(stop, memory_order_relaxed)) return false;
        if (spins < 512) {
#if defined(__x86_64__) || defined(__i386__)
            __builtin_ia32_pause();
#endif
            spins++;
            continue;
        }
        pthread_mutex_lock(&left_done->mu);
        atomic_fetch_add_explicit(&left_done->waiters, 1, memory_order_seq_cst);
        atomic_thread_fence(memory_order_seq_cst);
        while ((cur = atomic_load_explicit(&left_done->v, memory_order_acquire)) < y &&
               (stop == NULL || !atomic_load_explicit(stop, memory_order_acquire))) {
            pthread_cond_wait(&left_done->cv, &left_done->mu);
        }
        atomic_fetch_sub_explicit(&left_done->waiters, 1, memory_order_relaxed);
        pthread_mutex_unlock(&left_done->mu);
        break;
    }
    if (stop != NULL && atomic_load_explicit(stop, memory_order_acquire)) return false;
    if (cur < y) return false;
    *seen = cur;
    return true;
}

#define ALN_K_SUFFIX 32
#define ALN_K_S score_t
#define ALN_K_VL ALN_VL
#define ALN_K_NARROW 0
#define ALN_K_BYTE 0
#include "alignment_kernel.inc"

#define ALN_K_SUFFIX 16
#define ALN_K_S int16_t
#define ALN_K_VL (2 * ALN_VL)
#define ALN_K_NARROW 1
#define ALN_K_BYTE 0
#include "alignment_kernel.inc"

#define ALN_K_SUFFIX 8
#define ALN_K_S int8_t
#define ALN_K_VL (4 * ALN_VL)
#define ALN_K_NARROW 1
#define ALN_K_BYTE 1
#include "alignment_kernel.inc"

#define ALN_D_SUFFIX 8
#define ALN_D_S int8_t
#define ALN_D_VL (4 * ALN_VL)
#include "alignment_diff.inc"

#define ALN_D_SUFFIX 16
#define ALN_D_S int16_t
#define ALN_D_VL (2 * ALN_VL)
#include "alignment_diff.inc"

#include "alignment_adiag.inc"

// Lanes for a difference-encoded Needleman-Wunsch fill with this table:
// 8 or 16 bits, or 0 where neither applies, with the floor that stands for
// -infinity in *floor and the most a cell lies above the one above it in
// *ceiling. With p the gap open penalty (gap_open + gap_extend)
// and e the gap extension penalty, both negated (gaps must not score above
// 0), and s+ and s- the highest and the most negative substitution scores
// (at least 0): a cell and the cell above or beside it differ by at most
// s+ + p, so every real difference lies within K = s- + 2 s+ + 5 p + e of
// 0. The floor must stay below every real value after one step adds to it
// (at most s+ + p), and no sum may leave the lane type: the most taken off
// in one go is e + s+ + p
int alignment_diff_bits(const sub_table_t* table, const scoring_t* scoring, score_t* floor, score_t* ceiling) {
    if (scoring->gap_open > 0 || scoring->gap_extend > 0) return 0;
    const long long p = -((long long)scoring->gap_open + scoring->gap_extend);
    const long long e = -(long long)scoring->gap_extend;
    const long long smax = table->smax, smin = -(long long)table->smin;
    const long long K = smin + 2 * smax + 5 * p + e, step = smax + p;
    *ceiling = (score_t)step; // no cell is more than this above the one above
    if (K + step < 100 && e + step <= 28) {
        *floor = -100;
        return 8;
    }
    if (K + step < 16000 && e + step <= 16000) {
        *floor = -16000;
        return 16;
    }
    return 0;
}

// Band-specific difference-encoded lane eligibility: strengthens the bounds
// for arbitrary peeled-edge strips so no SIMD intermediate (F - E - U, 2*U,
// -(D + U)) can ever overflow or clip a genuine interior state
int alignment_band_diff_bits(const sub_table_t* table, const scoring_t* scoring, score_t* floor, score_t* ceiling) {
    if (scoring->gap_open > 0 || scoring->gap_extend > 0) return 0;
    const long long P = -((long long)scoring->gap_open + scoring->gap_extend);
    const long long E = -(long long)scoring->gap_extend;
    if (E < 0 || E > P) return 0;
    const long long S = table->smax, T = -(long long)table->smin;
    const long long U = S + 2 * P;
    const long long D = U + MAX2(T, 2 * P);
    score_t df, dc;
    int base = alignment_diff_bits(table, scoring, &df, &dc);
    if (base == 0) return 0;
    if (base == 8 && (-100LL - E - U >= INT8_MIN) && (2 * U <= INT8_MAX) && (-100LL < -(D + U))) {
        *floor = -100;
        *ceiling = (score_t)U;
        return 8;
    }
    if ((-16000LL - E - U >= INT16_MIN) && (2 * U <= INT16_MAX) && (-16000LL < -(D + U))) {
        *floor = -16000;
        *ceiling = (score_t)U;
        return 16;
    }
    return 0;
}

// Whether a Smith-Waterman fill of len_i columns with this table may use
// lanes of `bits` bits (8 or 16), and the highest row best (*limit) that
// still keeps the next row in range. Cells are then never below 0 (min) nor
// above the best match score so far: no gap scores above 0, so gap cells
// take at most the score of a match cell before them, and a match cell at
// most the best of the row above plus the highest substitution score. Sums
// of a cell (at least 0) and a penalty stay in range as every penalty is
// at least the lane type's lowest value (-16000 for 16 bits, so a sum of
// two stays in range too). 16-bit lanes also hold segment numbers
bool alignment_narrow_limit(const sub_table_t* table, const scoring_t* scoring, score_t min, size_t len_i, int bits,
                            score_t* limit) {
    const long long open = (long long)scoring->gap_open + scoring->gap_extend;
    const long long ext = scoring->gap_extend;
    const long long lo = bits == 8 ? INT8_MIN : -16000;
    const score_t hi = bits == 8 ? INT8_MAX : INT16_MAX;
    if (min != 0 || open > 0 || ext > 0 || open < lo || ext < lo ||
        (bits == 16 && len_i / (2 * ALN_VL) + 1 >= INT16_MAX))
        return false;
    if (table->smin < lo || table->smax > -lo) return false;
    *limit = hi - table->smax;
    return *limit > 0;
}

// The narrowest lanes a Smith-Waterman fill of len_i columns from min may
// use with scores up to need in range: 8 bits where allow8 and opts allow
// them, then 16 where opts allow them, else 32 (0). *limit then holds the
// lanes' highest row best (see alignment_narrow_limit()); unchanged for 32
int alignment_lane_bits(const sub_table_t* table, const alignment_options_t* opts, const scoring_t* scoring,
                        score_t min, size_t len_i, score_t need, bool allow8, score_t* limit) {
    score_t lim;
    if (allow8 && opts->byte && alignment_narrow_limit(table, scoring, min, len_i, 8, &lim) && need <= lim) {
        *limit = lim;
        return 8;
    }
    if (opts->narrow && alignment_narrow_limit(table, scoring, min, len_i, 16, &lim) && need <= lim) {
        *limit = lim;
        return 16;
    }
    return 0;
}

// The narrowest lanes a Smith-Waterman fill of len_i columns may start
// with (tmpl->bits, and narrow_limit), allowed by opts: 8 bits, then 16,
// else 32 (bits 0). A target scan needs the target in range
void alignment_lanes(alignment_block_t* tmpl, const alignment_options_t* opts, const scoring_t* scoring, size_t len_i) {
    tmpl->bits =
        alignment_lane_bits(tmpl->table, opts, scoring, tmpl->min, len_i, tmpl->target, true, &tmpl->narrow_limit);
}

static void* alignment_block_thread(void* ptr) {
    alignment_block_t* p = ptr;
    if (p->diff == 8) {
        if (!p->band || !alignment_adiag_fill_8(p)) alignment_fill_diff_8(p);
    } else if (p->diff == 16)
        alignment_fill_diff_16(p);
    else if (p->bits == 8)
        alignment_fill_striped_8(p);
    else if (p->bits == 16)
        alignment_fill_striped_16(p);
    else
        alignment_fill_striped_32(p);
    // Always wake any downstream sleeper on normal or early (OOM/overflow/stop) exit
    aln_wake_right(p->done);
    return NULL;
}

// Lightweight per-aligner reusable worker team (avoids per-strip pthread_create
// and pthread_join across banded NW and banded SW strips)
#define ALN_POOL_MAX 64

typedef struct {
    pthread_mutex_t mu;
    pthread_cond_t cv_go, cv_done;
    pthread_t threads[ALN_POOL_MAX];
    size_t nworkers;
    size_t gen;
    size_t active;
    size_t pending;
    bool shutdown;
    alignment_block_t* jobs;
} aln_pool_t;

typedef struct {
    aln_pool_t* pool;
    size_t id; // 0 .. nworkers-1 (executes jobs[id + 1])
} aln_pool_worker_arg_t;

static void* aln_pool_worker(void* ptr) {
    aln_pool_worker_arg_t arg = *(aln_pool_worker_arg_t*)ptr;
    free(ptr);
    aln_pool_t* pool = arg.pool;
    const size_t id = arg.id;
    size_t my_gen = 0;

    for (;;) {
        pthread_mutex_lock(&pool->mu);
        while (!pool->shutdown && pool->gen == my_gen) pthread_cond_wait(&pool->cv_go, &pool->mu);
        if (pool->shutdown) {
            pthread_mutex_unlock(&pool->mu);
            break;
        }
        my_gen = pool->gen;
        alignment_block_t* job = id < pool->active ? &pool->jobs[id + 1] : NULL;
        pthread_mutex_unlock(&pool->mu);

        if (job != NULL) {
            alignment_block_thread(job);
            pthread_mutex_lock(&pool->mu);
            if (--pool->pending == 0) pthread_cond_signal(&pool->cv_done);
            pthread_mutex_unlock(&pool->mu);
        }
    }
    return NULL;
}

void aln_pool_free(void* pool_ptr) {
    aln_pool_t* pool = pool_ptr;
    if (pool == NULL) return;
    pthread_mutex_lock(&pool->mu);
    pool->shutdown = true;
    pthread_cond_broadcast(&pool->cv_go);
    pthread_mutex_unlock(&pool->mu);
    for (size_t i = 0; i < pool->nworkers; i++) pthread_join(pool->threads[i], NULL);
    pthread_cond_destroy(&pool->cv_done);
    pthread_cond_destroy(&pool->cv_go);
    pthread_mutex_destroy(&pool->mu);
    free(pool);
}

static aln_pool_t* aln_pool_ensure(aligner_t* aligner, size_t need_workers) {
    if (need_workers == 0 || need_workers > ALN_POOL_MAX) return NULL;
    aln_pool_t* pool = aligner->pool;
    if (pool == NULL) {
        pool = aln_calloc(1, sizeof(*pool));
        if (pool == NULL) return NULL;
        if (pthread_mutex_init(&pool->mu, NULL) != 0) {
            free(pool);
            return NULL;
        }
        if (pthread_cond_init(&pool->cv_go, NULL) != 0) {
            pthread_mutex_destroy(&pool->mu);
            free(pool);
            return NULL;
        }
        if (pthread_cond_init(&pool->cv_done, NULL) != 0) {
            pthread_cond_destroy(&pool->cv_go);
            pthread_mutex_destroy(&pool->mu);
            free(pool);
            return NULL;
        }
        aligner->pool = pool;
    }
    while (pool->nworkers < need_workers) {
        aln_pool_worker_arg_t* warg = aln_malloc(sizeof(*warg));
        if (warg == NULL) break;
        warg->pool = pool;
        warg->id = pool->nworkers;
        if (pthread_create(&pool->threads[pool->nworkers], NULL, aln_pool_worker, warg) != 0) {
            free(warg);
            break;
        }
        pool->nworkers++;
    }
    return pool->nworkers > 0 ? pool : NULL;
}

static int alignment_online_cpus(void) {
    static atomic_int cached = 0;
    int c = atomic_load_explicit(&cached, memory_order_relaxed);
    if (c <= 0) {
        long n = sysconf(_SC_NPROCESSORS_ONLN);
        c = n > 0 ? (int)n : 1;
        atomic_store_explicit(&cached, c, memory_order_relaxed);
    }
    return c;
}

// Threads (column blocks) for a striped fill of width x rows cells
// A fill across the whole width (whole: every fill but a band's strips)
// takes blocks of at least twice block_min_cols columns: thinner blocks
// finish a row too soon after the block on their left, so threads mostly
// wait (20 kb: 16 threads no faster than 10, with 0.79 -> 0.44 s of CPU).
// A band's strips take their own, smaller minimums (band_block_min_cols,
// band_block_min_cells): narrowed strips have few columns and few rows,
// and would otherwise run on one thread (1 Mb at 1%: 8.5 -> 2.4 s)
size_t alignment_fill_threads(const alignment_options_t* o, size_t width, size_t rows, bool whole) {
    int threads = o->max_threads;
    if (threads <= 0) {
        int cpus = alignment_online_cpus();
        threads = cpus > 1 ? cpus / 2 : 1;
    }
    if (threads > ALN_MAX_THREADS) threads = ALN_MAX_THREADS;
    // At least one vector of columns per block, so no block is empty
    const size_t min_cols = MAX2(whole ? 2 * o->block_min_cols : o->band_block_min_cols, (size_t)ALN_VL);
    const size_t min_cells = whole ? o->block_min_cells : o->band_block_min_cells;
    if (threads > 1 && (double)width * (double)rows >= (double)min_cells && width >= 2 * min_cols)
        return MIN2((size_t)threads, width / min_cols);
    return 1;
}

// Striped fill of the columns tmpl->c0+1 .. tmpl->c0+tmpl->width over rows
// tmpl->y0 .. tmpl->y1 (the whole matrix, or a strip of a banded fill): as
// one block, or split into column blocks on several threads when it is big
// enough. tmpl gives the settings for the first block; the others read
// their left column from the block before. With trace, the last cell's
// scores go to final_scores (once its row and column are filled) and the
// best cell (track_best) to best_score and best_index
// Returns false if out of memory, with nothing filled
bool alignment_fill_blocks(alignment_block_t* tmpl) {
    aligner_t* aligner = tmpl->aligner;
    const size_t w = aligner->score_width, h = aligner->score_height;
    const size_t len_i = tmpl->width, len_j = tmpl->y1 - tmpl->y0 + 1;
    size_t nblocks = alignment_fill_threads(&aligner->opts, len_i, len_j, !tmpl->band);
    // Narrow 8/16-bit banded strips run 2-4x faster per cell than 32-bit;
    // cap thread count so pipeline startup/drain never outweighs DP work
    // (respecting lowered test thresholds < 256 / 262144)
    if (nblocks > 1 && tmpl->band && aligner->opts.band_block_min_cells >= 262144 &&
        aligner->opts.band_block_min_cols >= 256) {
        const size_t eff_cols = tmpl->diff == 8 ? 1024 : (tmpl->diff == 16 ? 512 : 256);
        const size_t eff_cells = tmpl->diff == 8 ? 1048576 : (tmpl->diff == 16 ? 524288 : 262144);
        if ((double)len_i * (double)len_j < (double)eff_cells || len_i < 2 * eff_cols)
            nblocks = 1;
        else {
            size_t by_cols = len_i / eff_cols;
            size_t by_rows = MAX2((size_t)1, len_j / (ALN_PUB_ROWS * 2));
            nblocks = MIN2(nblocks, MIN2(by_cols, by_rows));
        }
    }
    size_t i, m;

    atomic_bool stop, nomem, gave_up;
    atomic_init(&stop, false);
    atomic_init(&nomem, false);
    atomic_init(&gave_up, false);
    if (tmpl->bits == 8) atomic_fetch_add(&aln_stat_byte_fills, 1);
    if (tmpl->bits == 16) atomic_fetch_add(&aln_stat_narrow_fills, 1);
    if (tmpl->diff != 0) atomic_fetch_add(&aln_stat_diff_fills, 1);

    const size_t col_rows = len_j + 1; // rows y0-1 .. y1

    // Zero-overhead single-block fast path (no heap block arrays or mutexes)
    if (nblocks <= 1) {
        score_t stack_cols[3 * 513];
        score_t* cols = NULL;
        bool heap_cols = false;
        if (tmpl->trace != NULL || tmpl->score_only) {
            if (col_rows <= 513)
                cols = stack_cols;
            else if (col_rows <= SIZE_MAX / sizeof(score_t) / 3) {
                cols = aln_malloc(3 * col_rows * sizeof(score_t));
                heap_cols = true;
            }
            if (cols == NULL) return false;
        }
        alignment_block_t b = *tmpl;
        b.trace_boff = 0;
        b.left_done = NULL;
        b.done = NULL;
        b.best_score = 0;
        b.best_x = b.best_y = 0;
        b.stop = &stop;
        b.nomem = &nomem;
        b.gave_up = &gave_up;
        b.rc_y0 = tmpl->y0 - 1;
        if (cols != NULL) {
            for (m = 0; m < 3; m++) b.rc[m] = cols + m * col_rows;
        }
        alignment_block_thread(&b);
        if (atomic_load(&nomem)) {
            if (heap_cols) free(cols);
            return false;
        }
        tmpl->given_up = atomic_load(&gave_up);
        if (tmpl->given_up) {
            if (heap_cols) free(cols);
            return true;
        }
        if (tmpl->bits != 0 && atomic_load(&stop)) {
            if (heap_cols) free(cols);
            if (tmpl->bits == 8) {
                atomic_fetch_add(&aln_stat_byte_retries, 1);
                tmpl->bits = alignment_lane_bits(tmpl->table, &aligner->opts, aligner->scoring, tmpl->min, len_i,
                                                 tmpl->target, false, &tmpl->narrow_limit);
            } else {
                atomic_fetch_add(&aln_stat_narrow_retries, 1);
                tmpl->bits = 0;
            }
            return alignment_fill_blocks(tmpl);
        }
        if (cols != NULL) {
            if (tmpl->y1 == h - 1 && tmpl->c0 + tmpl->width == w - 1)
                for (m = 0; m < 3; m++) aligner->final_scores[m] = b.rc[m][h - 1 - (tmpl->y0 - 1)];
            aligner->best_score = b.best_score;
            aligner->best_index = b.best_score > 0 ? b.best_y * w + b.best_x : 0;
            tmpl->tgt_x = b.tgt_x;
            tmpl->tgt_y = b.tgt_y;
            tmpl->best_score = b.best_score;
            if (heap_cols) free(cols);
        }
        return true;
    }

    // Blocks of equal width (a multiple of ALN_VL); the last takes the rest
    size_t width = (len_i / nblocks) / ALN_VL * ALN_VL;

    // Per-block state on the heap: thousands of blocks would not fit a small
    // thread stack (macOS gives threads 512 KB)
    alignment_block_t* args = aln_malloc(nblocks * sizeof(*args));
    aln_done_t* done = aln_aligned_alloc(64, nblocks * sizeof(*done));
    if (args == NULL || done == NULL) {
        free(args);
        free(done);
        return false;
    }

    // With trace, each block's last column goes here for the next block:
    // the rows of this fill (a band's strip, or the whole matrix) and the
    // row above them, not the whole matrix height (a 1 Mb pair's strips
    // would each map 12 MB per block for a few hundred rows)
    score_t* cols = NULL;
    if (tmpl->trace != NULL || tmpl->score_only) {
        if (col_rows > SIZE_MAX / sizeof(score_t) / 3 / nblocks)
            cols = NULL;
        else
            cols = aln_malloc(nblocks * 3 * col_rows * sizeof(score_t));
        if (cols == NULL) {
            free(args);
            free(done);
            return false;
        }
    }

    for (i = 0; i < nblocks; i++) {
        atomic_init(&done[i].v, 0);
        atomic_init(&done[i].waiters, 0);
        if (pthread_mutex_init(&done[i].mu, NULL) != 0) {
            for (size_t j = 0; j < i; j++) {
                pthread_cond_destroy(&done[j].cv);
                pthread_mutex_destroy(&done[j].mu);
            }
            free(cols);
            free(args);
            free(done);
            return false;
        }
        if (pthread_cond_init(&done[i].cv, NULL) != 0) {
            pthread_mutex_destroy(&done[i].mu);
            for (size_t j = 0; j < i; j++) {
                pthread_cond_destroy(&done[j].cv);
                pthread_mutex_destroy(&done[j].mu);
            }
            free(cols);
            free(args);
            free(done);
            return false;
        }
        alignment_block_t* b = &args[i];
        *b = *tmpl;
        b->c0 = tmpl->c0 + i * width;
        b->width = i + 1 < nblocks ? width : len_i - i * width;
        b->trace_boff =
            (tmpl->diff != 0 && tmpl->trace_rows == NULL) ? i * (aligner->trace_seg0 * aligner->trace_vl) : 0;
        b->left_done = i > 0 ? &done[i - 1] : NULL;
        b->done = i + 1 < nblocks ? &done[i] : NULL;
        b->best_score = 0;
        b->best_x = b->best_y = 0;
        b->stop = &stop;
        b->nomem = &nomem;
        b->gave_up = &gave_up;
        b->rc_y0 = tmpl->y0 - 1;
        for (m = 0; m < 3; m++) {
            if (cols != NULL) {
                b->rc[m] = cols + (i * 3 + m) * col_rows; // by row, from row y0-1
                if (i > 0) {
                    b->lc[m] = args[i - 1].rc[m];
                    b->lstride = 1;
                    b->ly0 = tmpl->y0 - 1;
                }
            } else
                b->lc[m] = tmpl->lc[m] + (b->c0 - tmpl->c0); // the matrices
        }
    }

    // Dispatch blocks 1..nblocks-1 to the reusable per-aligner worker team
    // when available (falls back to direct pthread_create or inline execution)
    aln_pool_t* pool = aln_pool_ensure(aligner, nblocks - 1);
    if (pool != NULL) {
        const size_t dispatched = MIN2(pool->nworkers, nblocks - 1);
        pthread_mutex_lock(&pool->mu);
        pool->jobs = args;
        pool->active = dispatched;
        pool->pending = dispatched;
        pool->gen++;
        pthread_cond_broadcast(&pool->cv_go);
        pthread_mutex_unlock(&pool->mu);

        alignment_block_thread(&args[0]);

        pthread_mutex_lock(&pool->mu);
        while (pool->pending > 0) pthread_cond_wait(&pool->cv_done, &pool->mu);
        pthread_mutex_unlock(&pool->mu);

        for (i = dispatched + 1; i < nblocks; i++) alignment_block_thread(&args[i]);
    } else {
        pthread_t* thread_ids = aln_malloc(nblocks * sizeof(*thread_ids));
        bool* started = aln_malloc(nblocks * sizeof(*started));
        if (thread_ids != NULL && started != NULL) {
            for (i = 1; i < nblocks; i++)
                started[i] = pthread_create(&thread_ids[i], NULL, alignment_block_thread, &args[i]) == 0;
            alignment_block_thread(&args[0]);
            for (i = 1; i < nblocks; i++) {
                if (started[i])
                    pthread_join(thread_ids[i], NULL);
                else
                    alignment_block_thread(&args[i]);
            }
        } else {
            for (i = 0; i < nblocks; i++) alignment_block_thread(&args[i]);
        }
        free(thread_ids);
        free(started);
    }
    for (i = 0; i < nblocks; i++) {
        pthread_cond_destroy(&done[i].cv);
        pthread_mutex_destroy(&done[i].mu);
    }
    free(done);

    if (atomic_load(&nomem)) {
        free(cols);
        free(args);
        return false;
    }
    tmpl->given_up = atomic_load(&gave_up);
    if (tmpl->given_up) {
        free(cols);
        free(args);
        return true;
    }

    // Scores grew past 8- or 16-bit lanes: all again with wider ones (16 bits
    // after 8 where they are allowed, else 32)
    if (tmpl->bits != 0 && atomic_load(&stop)) {
        free(cols);
        free(args);
        if (tmpl->bits == 8) {
            atomic_fetch_add(&aln_stat_byte_retries, 1);
            tmpl->bits = alignment_lane_bits(tmpl->table, &aligner->opts, aligner->scoring, tmpl->min, len_i,
                                             tmpl->target, false, &tmpl->narrow_limit);
        } else {
            atomic_fetch_add(&aln_stat_narrow_retries, 1);
            tmpl->bits = 0;
        }
        return alignment_fill_blocks(tmpl);
    }

    if (cols != NULL) {
        if (tmpl->y1 == h - 1 && tmpl->c0 + tmpl->width == w - 1)
            for (m = 0; m < 3; m++) aligner->final_scores[m] = args[nblocks - 1].rc[m][h - 1 - (tmpl->y0 - 1)];
        // Blocks are in column order, so on a tie the earlier block's cell wins
        aligner->best_score = 0;
        aligner->best_index = 0;
        for (i = 0; i < nblocks; i++) {
            if (args[i].best_score > aligner->best_score) {
                aligner->best_score = args[i].best_score;
                aligner->best_index = args[i].best_y * w + args[i].best_x;
            }
        }
        // Target scans: the highest column and row, and the best score seen
        tmpl->tgt_x = tmpl->tgt_y = 0;
        tmpl->best_score = 0;
        for (i = 0; i < nblocks; i++) {
            tmpl->tgt_x = MAX2(tmpl->tgt_x, args[i].tgt_x);
            tmpl->tgt_y = MAX2(tmpl->tgt_y, args[i].tgt_y);
            tmpl->best_score = MAX2(tmpl->best_score, args[i].best_score);
        }
        free(cols);
    }
    free(args);
    return true;
}

// Smith-Waterman scans of a against b in O(len_b) memory, for the best hit
// of smith_waterman.c. With target 0: the best match score and its first
// cell (lowest x, then y; *x, *y count from 1), as a full fill would rank
// it. With target > 0, for a scan in which no cell scores more than target:
// the highest x and the highest y of cells scoring target (0 if none).
// Returns false, with nothing found, where the striped fill does not apply
// or (target > 0) a cell scores more than target, or if out of memory.
// opts may be NULL (the defaults). short_hit: see alignment_sw_scan_short();
// ckpt, every: see alignment_sw_rows()
static bool alignment_sw_scan_any(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                                  score_t target, score_t min_expected, const alignment_options_t* opts, bool short_hit,
                                  score_t* ckpt, size_t every, score_t* best, size_t* x, size_t* y) {
    aligner_t tmp;
    aligner_init(&tmp);
    alignment_options_resolve(opts, &tmp.opts);

    if (!alignment_striped_applies(&tmp.opts, scoring, len_a, len_b, true)) return false;
    if (alignment_scores_may_overflow(scoring, a, len_a, b, len_b, true)) return false; // aligner_align() reports it

    tmp.scoring = scoring;
    tmp.seq_a = a;
    tmp.seq_b = b;
    tmp.score_width = len_a + 1;
    tmp.score_height = len_b + 1;

    // Row 0 and column 0 are all 0 in Smith-Waterman: row 0 is read across
    // the columns, column 0 through one cell (stride 0)
    score_t* zeros = aln_calloc(len_a + 1, sizeof(score_t));
    sub_table_t table;
    if (zeros == NULL || !sub_table_build(&table, scoring, a, len_a, b, len_b)) {
        free(zeros);
        return false;
    }
    alignment_block_t tmpl = {.aligner = &tmp,
                              .table = &table,
                              .min = 0,
                              .r0 = {zeros, zeros, zeros},
                              .lc = {zeros, zeros, zeros},
                              .lstride = 0,
                              .width = len_a,
                              .y0 = 1,
                              .y1 = len_b,
                              .score_only = true,
                              .track_best = target == 0,
                              .target = target,
                              .ckpt = ckpt,
                              .ckpt_every = every};
    alignment_lanes(&tmpl, &tmp.opts, scoring, len_a);
    // A known lower bound on the score past the lanes' range: wider ones
    if (min_expected > 0 && tmpl.bits != 0 && min_expected > tmpl.narrow_limit)
        tmpl.bits = alignment_lane_bits(&table, &tmp.opts, scoring, tmpl.min, len_a, MAX2(tmpl.target, min_expected),
                                        false, &tmpl.narrow_limit);
    // Row 0 is all 0 in Smith-Waterman (the fill writes the others; column 0
    // is never read back, see alignment_sw_trace_rows())
    if (ckpt != NULL) memset(ckpt, 0, 3 * (len_a + 1) * sizeof(score_t));
    if (short_hit) {
        // A hit scoring at least half the best substitution score per row of
        // b it has crossed (see _sw_align_rect() in smith_waterman.c)
        tmpl.giveup_rate = 0.5 * MAX2(table.smax, 1);
    }
    bool filled = alignment_fill_blocks(&tmpl);
    aln_pool_free(tmp.pool);
    sub_table_free(&table);
    free(zeros);
    if (!filled || tmpl.given_up) return false;

    if (target == 0) {
        *best = tmp.best_score;
        *x = tmp.best_index % tmp.score_width;
        *y = tmp.best_index / tmp.score_width;
        return true;
    }
    if (tmpl.best_score > target) return false;
    *best = tmpl.best_score;
    *x = tmpl.tgt_x;
    *y = tmpl.tgt_y;
    return true;
}

bool alignment_sw_scan(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                       score_t target, const alignment_options_t* opts, score_t* best, size_t* x, size_t* y) {
    return alignment_sw_scan_any(a, len_a, b, len_b, scoring, target, 0, opts, false, NULL, 0, best, x, y);
}

bool alignment_sw_scan_hint(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                            score_t target, score_t min_expected, const alignment_options_t* opts, score_t* best,
                            size_t* x, size_t* y) {
    return alignment_sw_scan_any(a, len_a, b, len_b, scoring, target, min_expected, opts, false, NULL, 0, best, x, y);
}

bool alignment_sw_scan_short(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                             const alignment_options_t* opts, score_t* best, size_t* x, size_t* y) {
    return alignment_sw_scan_any(a, len_a, b, len_b, scoring, 0, 0, opts, true, NULL, 0, best, x, y);
}

bool alignment_sw_rows(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                       const alignment_options_t* opts, size_t every, score_t* ckpt, score_t* best, size_t* x,
                       size_t* y) {
    if (every == 0) return false;
    return alignment_sw_scan_any(a, len_a, b, len_b, scoring, 0, 0, opts, false, ckpt, every, best, x, y);
}

bool alignment_sw_trace_rows_window(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                                    const sub_table_t* table, const alignment_options_t* opts, score_t max_score,
                                    const score_t* row, size_t y0, size_t y1, size_t c0, size_t xmax, uint8_t* trace) {
    aligner_t tmp;
    aligner_init(&tmp);
    alignment_options_resolve(opts, &tmp.opts);
    if (!tmp.opts.striped || c0 >= xmax || xmax > len_a || y0 == 0 || y0 > y1 || y1 > len_b) return false;

    tmp.scoring = scoring;
    tmp.seq_a = a;
    tmp.seq_b = b;
    tmp.score_width = len_a + 1;
    tmp.score_height = y1 + 1; // the fill's columns hold rows up to y1

    // Column 0 is all 0 in Smith-Waterman; for a narrowed window c0 > 0,
    // column c0 holds row[c0] at y0 - 1 and 0 on rows y0 .. y1. Cell (x, y)
    // of the strip at trace[(y - y0) * width + (x - c0 - 1)].
    const size_t w = len_a + 1;
    const size_t width = xmax - c0;
    const size_t height = y1 - y0 + 1;
    score_t zero = 0;
    ptrdiff_t* trace_rows = aln_malloc((y1 + 1) * sizeof(ptrdiff_t));
    if (trace_rows == NULL) return false;
    score_t* lcol = NULL;
    if (c0 > 0) {
        lcol = aln_calloc(3 * (height + 1), sizeof(score_t));
        if (lcol == NULL) {
            free(trace_rows);
            return false;
        }
        lcol[0] = row[c0];
        lcol[height + 1] = row[w + c0];
        lcol[2 * (height + 1)] = row[2 * w + c0];
    }
    sub_table_t local_table;
    const sub_table_t* use_table = table;
    if (use_table == NULL) {
        if (!sub_table_build(&local_table, scoring, a, len_a, b, len_b)) {
            free(lcol);
            free(trace_rows);
            return false;
        }
        use_table = &local_table;
    }
    size_t r;
    for (r = y0; r <= y1; r++) trace_rows[r] = (ptrdiff_t)((r - y0) * width) - (ptrdiff_t)(c0 + 1);
    alignment_block_t tmpl = {
        .aligner = &tmp,
        .table = use_table,
        .min = 0,
        .c0 = c0,
        .width = width,
        .y0 = y0,
        .y1 = y1,
        .ly0 = c0 > 0 ? y0 - 1 : 0,
        .r0 = {row, row + w, row + 2 * w},
        .lc = {c0 > 0 ? lcol : &zero, c0 > 0 ? lcol + (height + 1) : &zero, c0 > 0 ? lcol + 2 * (height + 1) : &zero},
        .lstride = c0 > 0 ? 1 : 0,
        .trace = trace,
        .trace_rows = trace_rows};
    // Use 8- or 16-bit lanes when the known global max_score fits safely,
    // each where the options allow it (as alignment_lanes() chooses them)
    if (max_score > 0)
        tmpl.bits = alignment_lane_bits(use_table, &tmp.opts, scoring, 0, width, max_score, true, &tmpl.narrow_limit);
    bool filled = alignment_fill_blocks(&tmpl);
    aln_pool_free(tmp.pool);
    if (table == NULL) sub_table_free(&local_table);
    free(lcol);
    free(trace_rows);
    return filled;
}

bool alignment_sw_trace_rows(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                             const sub_table_t* table, const alignment_options_t* opts, score_t max_score,
                             const score_t* row, size_t y0, size_t y1, size_t xmax, uint8_t* trace) {
    return alignment_sw_trace_rows_window(a, len_a, b, len_b, scoring, table, opts, max_score, row, y0, y1, 0, xmax,
                                          trace);
}

bool alignment_sw_scan_banded(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                              const sub_table_t* table, ptrdiff_t dlo, ptrdiff_t dhi, const alignment_options_t* opts,
                              score_t* best_out, size_t* bx_out, size_t* by_out) {
    aligner_t tmp;
    aligner_init(&tmp);
    alignment_options_resolve(opts, &tmp.opts);
    if (dlo > dhi || !alignment_striped_applies(&tmp.opts, scoring, len_a, len_b, true) ||
        alignment_scores_may_overflow(scoring, a, len_a, b, len_b, true))
        return false;

    const size_t w = len_a + 1;
    size_t strip = tmp.opts.band_strip_rows ? tmp.opts.band_strip_rows : MAX2((size_t)64, (size_t)(dhi - dlo + 1) / 4);
    strip = MIN2(strip, len_b);
    score_t* top_buf = aln_calloc(3 * w, sizeof(score_t));
    score_t* lcol_buf = aln_calloc(3 * (strip + 1), sizeof(score_t));
    if (top_buf == NULL || lcol_buf == NULL) {
        free(top_buf);
        free(lcol_buf);
        return false;
    }
    score_t* top[3] = {top_buf, top_buf + w, top_buf + 2 * w};
    score_t* lcol[3] = {lcol_buf, lcol_buf + (strip + 1), lcol_buf + 2 * (strip + 1)};
    sub_table_t local_table;
    const sub_table_t* use_table = table;
    if (use_table == NULL) {
        if (!sub_table_build(&local_table, scoring, a, len_a, b, len_b)) {
            free(top_buf);
            free(lcol_buf);
            return false;
        }
        use_table = &local_table;
    }

    tmp.scoring = scoring;
    tmp.seq_a = a;
    tmp.seq_b = b;
    tmp.score_width = w;
    tmp.score_height = len_b + 1;

    score_t best = 0;
    size_t bx = 0, by = 0, jr_prev = 0;
    bool ok = true;

    for (size_t y0 = 1; y0 <= len_b;) {
        const size_t y1 = MIN2(len_b, y0 + strip - 1);
        const ptrdiff_t lo = (ptrdiff_t)y0 + dlo;
        const ptrdiff_t hi = (ptrdiff_t)y1 + dhi;
        if (hi >= 1 && lo <= (ptrdiff_t)len_a) {
            const size_t c0 = lo <= 1 ? 0 : (size_t)(lo - 1);
            const size_t c1 = hi >= (ptrdiff_t)len_a ? len_a : (size_t)hi;
            if (c1 > c0) {
                for (size_t m = 0; m < 3; m++) {
                    for (size_t x = jr_prev + 1; x <= c1; x++) top[m][x] = 0;
                    lcol[m][0] = c0 == 0 ? 0 : top[m][c0];
                    for (size_t r = 1; r <= y1 - y0 + 1; r++) lcol[m][r] = 0;
                }
                jr_prev = MAX2(jr_prev, c1);

                alignment_block_t tmpl = {.aligner = &tmp,
                                          .table = use_table,
                                          .min = 0,
                                          .c0 = c0,
                                          .width = c1 - c0,
                                          .y0 = y0,
                                          .y1 = y1,
                                          .ly0 = y0 - 1,
                                          .lstride = 1,
                                          .r0 = {top[MATCH], top[GAP_A], top[GAP_B]},
                                          .lc = {lcol[MATCH], lcol[GAP_A], lcol[GAP_B]},
                                          .band = true,
                                          .score_only = true,
                                          .track_best = true,
                                          .lastrow = {top[MATCH], top[GAP_A], top[GAP_B]}};
                if (!alignment_fill_blocks(&tmpl)) {
                    ok = false;
                    break;
                }
                if (tmp.best_score > 0) {
                    const size_t sx = tmp.best_index % w, sy = tmp.best_index / w;
                    if (tmp.best_score > best || (tmp.best_score == best && (sx < bx || (sx == bx && sy < by)))) {
                        best = tmp.best_score;
                        bx = sx;
                        by = sy;
                    }
                }
                if (c0 > 0) top[MATCH][c0] = top[GAP_A][c0] = top[GAP_B][c0] = 0;
            }
        }
        y0 = y1 + 1;
    }

    aln_pool_free(tmp.pool);
    if (table == NULL) sub_table_free(&local_table);
    free(top_buf);
    free(lcol_buf);
    if (!ok) return false;
    *best_out = best;
    *bx_out = bx;
    *by_out = by;
    return true;
}

bool alignment_sw_banded_align(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                               const sub_table_t* table, ptrdiff_t dlo, ptrdiff_t dhi, score_t min_expected,
                               score_t min_score, const alignment_options_t* opts, alignment_t* result,
                               score_t* best_out, size_t* bx_out, size_t* by_out) {
    aligner_t tmp;
    aligner_init(&tmp);
    alignment_options_resolve(opts, &tmp.opts);
    if (dlo > dhi || !alignment_striped_applies(&tmp.opts, scoring, len_a, len_b, true) ||
        alignment_scores_may_overflow(scoring, a, len_a, b, len_b, true))
        return false;

    const size_t w = len_a + 1;
    size_t strip = tmp.opts.band_strip_rows ? tmp.opts.band_strip_rows : MAX2((size_t)64, (size_t)(dhi - dlo + 1) / 4);
    if (!tmp.opts.band_strip_rows) {
        size_t cap_strip;
        for (cap_strip = 64; cap_strip * cap_strip < 12 * len_b; cap_strip++) {
        }
        strip = MIN2(strip, cap_strip);
    }
    strip = MIN2(strip, len_b);
    const size_t max_strips = len_b / strip + 2;

    score_t* top_buf = aln_calloc(3 * w, sizeof(score_t));
    score_t* lcol_buf = aln_calloc(3 * (strip + 1), sizeof(score_t));
    size_t* ckpt_y0 = aln_malloc(max_strips * sizeof(size_t));
    size_t* ckpt_y1 = aln_malloc(max_strips * sizeof(size_t));
    size_t* ckpt_c0 = aln_malloc(max_strips * sizeof(size_t));
    size_t* ckpt_off = aln_malloc((max_strips + 1) * sizeof(size_t));
    size_t rows_cap = 3 * ((size_t)(dhi - dlo + 1) + strip + 2) * 4;
    score_t* ckpt_rows = aln_malloc(rows_cap * sizeof(score_t));
    if (top_buf == NULL || lcol_buf == NULL || ckpt_y0 == NULL || ckpt_y1 == NULL || ckpt_c0 == NULL ||
        ckpt_off == NULL || ckpt_rows == NULL) {
        free(top_buf);
        free(lcol_buf);
        free(ckpt_y0);
        free(ckpt_y1);
        free(ckpt_c0);
        free(ckpt_off);
        free(ckpt_rows);
        return false;
    }

    score_t* top[3] = {top_buf, top_buf + w, top_buf + 2 * w};
    score_t* lcol[3] = {lcol_buf, lcol_buf + (strip + 1), lcol_buf + 2 * (strip + 1)};
    sub_table_t local_table;
    const sub_table_t* use_table = table;
    if (use_table == NULL) {
        if (!sub_table_build(&local_table, scoring, a, len_a, b, len_b)) {
            free(top_buf);
            free(lcol_buf);
            free(ckpt_y0);
            free(ckpt_y1);
            free(ckpt_c0);
            free(ckpt_off);
            free(ckpt_rows);
            return false;
        }
        use_table = &local_table;
    }

    tmp.scoring = scoring;
    tmp.seq_a = a;
    tmp.seq_b = b;
    tmp.score_width = w;
    tmp.score_height = len_b + 1;

    score_t best = 0;
    size_t bx = 0, by = 0, jr_prev = 0, nstrips = 0, max_strip_cells = 0;
    ckpt_off[0] = 0;
    bool ok = true;

    for (size_t y0 = 1; y0 <= len_b;) {
        const size_t y1 = MIN2(len_b, y0 + strip - 1);
        const ptrdiff_t lo = (ptrdiff_t)y0 + dlo;
        const ptrdiff_t hi = (ptrdiff_t)y1 + dhi;
        if (hi >= 1 && lo <= (ptrdiff_t)len_a) {
            const size_t c0 = lo <= 1 ? 0 : (size_t)(lo - 1);
            const size_t c1 = hi >= (ptrdiff_t)len_a ? len_a : (size_t)hi;
            if (c1 > c0) {
                const size_t span = c1 - c0 + 1;
                for (size_t m = 0; m < 3; m++) {
                    for (size_t x = jr_prev + 1; x <= c1; x++) top[m][x] = 0;
                    lcol[m][0] = c0 == 0 ? 0 : top[m][c0];
                    for (size_t r = 1; r <= y1 - y0 + 1; r++) lcol[m][r] = 0;
                }
                jr_prev = MAX2(jr_prev, c1);

                // Save top row for replay during traceback
                if (ckpt_off[nstrips] + 3 * span > rows_cap) {
                    size_t ncap = MAX2(2 * rows_cap, ckpt_off[nstrips] + 3 * span);
                    score_t* grown = aln_realloc(ckpt_rows, ncap * sizeof(score_t));
                    if (grown == NULL) {
                        ok = false;
                        break;
                    }
                    ckpt_rows = grown;
                    rows_cap = ncap;
                }
                ckpt_y0[nstrips] = y0;
                ckpt_y1[nstrips] = y1;
                ckpt_c0[nstrips] = c0;
                for (size_t m = 0; m < 3; m++)
                    memcpy(ckpt_rows + ckpt_off[nstrips] + m * span, top[m] + c0, span * sizeof(score_t));
                ckpt_off[nstrips + 1] = ckpt_off[nstrips] + 3 * span;
                nstrips++;
                max_strip_cells = MAX2(max_strip_cells, (y1 - y0 + 1) * (c1 - c0));

                alignment_block_t tmpl = {.aligner = &tmp,
                                          .table = use_table,
                                          .min = 0,
                                          .c0 = c0,
                                          .width = c1 - c0,
                                          .y0 = y0,
                                          .y1 = y1,
                                          .ly0 = y0 - 1,
                                          .lstride = 1,
                                          .r0 = {top[MATCH], top[GAP_A], top[GAP_B]},
                                          .lc = {lcol[MATCH], lcol[GAP_A], lcol[GAP_B]},
                                          .band = true,
                                          .score_only = true,
                                          .track_best = true,
                                          .lastrow = {top[MATCH], top[GAP_A], top[GAP_B]}};
                if (!alignment_fill_blocks(&tmpl)) {
                    ok = false;
                    break;
                }
                if (tmp.best_score > 0) {
                    const size_t sx = tmp.best_index % w, sy = tmp.best_index / w;
                    if (tmp.best_score > best || (tmp.best_score == best && (sx < bx || (sx == bx && sy < by)))) {
                        best = tmp.best_score;
                        bx = sx;
                        by = sy;
                    }
                }
                if (c0 > 0) top[MATCH][c0] = top[GAP_A][c0] = top[GAP_B][c0] = 0;
            }
        }
        y0 = y1 + 1;
    }

    if (!ok || best < min_expected) {
        aln_pool_free(tmp.pool);
        if (table == NULL) sub_table_free(&local_table);
        free(top_buf);
        free(lcol_buf);
        free(ckpt_y0);
        free(ckpt_y1);
        free(ckpt_c0);
        free(ckpt_off);
        free(ckpt_rows);
        return false;
    }

    *best_out = best;
    *bx_out = bx;
    *by_out = by;

    if (best < min_score || best <= 0) {
        aln_pool_free(tmp.pool);
        if (table == NULL) sub_table_free(&local_table);
        free(top_buf);
        free(lcol_buf);
        free(ckpt_y0);
        free(ckpt_y1);
        free(ckpt_c0);
        free(ckpt_off);
        free(ckpt_rows);
        return true;
    }

    // Canonical exact traceback by replaying only strips touched by the hit
    uint8_t* ops = aln_malloc(bx + by + 1);
    uint8_t* trace = aln_malloc(max_strip_cells > 0 ? max_strip_cells : 1);
    ptrdiff_t* trace_rows = aln_malloc((len_b + 1) * sizeof(ptrdiff_t));
    if (ops == NULL || trace == NULL || trace_rows == NULL) {
        aln_pool_free(tmp.pool);
        free(ops);
        free(trace);
        free(trace_rows);
        if (table == NULL) sub_table_free(&local_table);
        free(top_buf);
        free(lcol_buf);
        free(ckpt_y0);
        free(ckpt_y1);
        free(ckpt_c0);
        free(ckpt_off);
        free(ckpt_rows);
        return false;
    }

    const score_t open = scoring->gap_open + scoring->gap_extend;
    const score_t ext = scoring->gap_extend;
    size_t x = bx, y = by, n = 0, loaded_y0 = 0;
    enum Matrix cur_m = MATCH;
    score_t cur_score = best;

    while (cur_score > 0) {
        if (n == 0 || y < loaded_y0) {
            size_t lo = 0, hi = nstrips - 1;
            while (lo < hi) {
                size_t mid = (lo + hi + 1) / 2;
                if (ckpt_y0[mid] <= y)
                    lo = mid;
                else
                    hi = mid - 1;
            }
            const size_t s = lo;
            const size_t sy0 = ckpt_y0[s], sc0 = ckpt_c0[s];
            const size_t span = (ckpt_off[s + 1] - ckpt_off[s]) / 3;
            const size_t sc1 = MIN2(sc0 + span - 1, x);
            if (y < sy0 || y > ckpt_y1[s] || sc1 <= sc0) {
                ok = false;
                break;
            }
            const size_t swidth = sc1 - sc0;
            for (size_t m = 0; m < 3; m++) {
                memcpy(top[m] + sc0, ckpt_rows + ckpt_off[s] + m * span, (swidth + 1) * sizeof(score_t));
                lcol[m][0] = sc0 == 0 ? 0 : top[m][sc0];
                for (size_t r = 1; r <= y - sy0 + 1; r++) lcol[m][r] = 0;
            }
            for (size_t r = sy0; r <= y; r++) trace_rows[r] = (ptrdiff_t)((r - sy0) * swidth) - (ptrdiff_t)(sc0 + 1);
            alignment_block_t tmpl = {.aligner = &tmp,
                                      .table = use_table,
                                      .min = 0,
                                      .c0 = sc0,
                                      .width = swidth,
                                      .y0 = sy0,
                                      .y1 = y,
                                      .ly0 = sy0 - 1,
                                      .lstride = 1,
                                      .r0 = {top[MATCH], top[GAP_A], top[GAP_B]},
                                      .lc = {lcol[MATCH], lcol[GAP_A], lcol[GAP_B]},
                                      .band = true,
                                      .trace = trace,
                                      .trace_rows = trace_rows};
            tmpl.bits = alignment_lane_bits(use_table, &tmp.opts, scoring, 0, swidth, best, true, &tmpl.narrow_limit);
            if (!alignment_fill_blocks(&tmpl)) {
                ok = false;
                break;
            }
            loaded_y0 = sy0;
        }
        const int next = (trace[(size_t)(trace_rows[y] + (ptrdiff_t)x)] >> (2 * (int)cur_m)) & 3;
        if (next == ALN_TRACE_NONE) {
            ok = false;
            break;
        }
        ops[n++] = (uint8_t)cur_m;
        score_t step;
        if (cur_m == MATCH)
            step = use_table->scores[use_table->code[(unsigned char)b[y - 1]] * use_table->n +
                                     use_table->code[(unsigned char)a[x - 1]]];
        else if (cur_m == GAP_A)
            step = next == GAP_A ? ext : open;
        else
            step = next == GAP_B ? ext : open;
        if (cur_m != GAP_A) x--;
        if (cur_m != GAP_B) y--;
        cur_m = (enum Matrix)next;
        cur_score -= step;
    }

    aln_pool_free(tmp.pool);
    free(trace);
    free(trace_rows);
    if (table == NULL) sub_table_free(&local_table);
    free(top_buf);
    free(lcol_buf);
    free(ckpt_y0);
    free(ckpt_y1);
    free(ckpt_c0);
    free(ckpt_off);
    free(ckpt_rows);

    if (!ok || !alignment_reserve(result, n)) {
        free(ops);
        return false;
    }
    size_t xa = x, yb = y;
    for (size_t i = 0; i < n; i++) {
        const enum Matrix op = (enum Matrix)ops[n - 1 - i];
        if (op != GAP_A) xa++;
        if (op != GAP_B) yb++;
        result->result_a[i] = op == GAP_A ? '-' : a[xa - 1];
        result->result_b[i] = op == GAP_B ? '-' : b[yb - 1];
    }
    free(ops);
    result->result_a[n] = result->result_b[n] = '\0';
    result->length = n;
    result->score = best;
    result->pos_a = x;
    result->pos_b = y;
    result->len_a = bx - x;
    result->len_b = by - y;
    return true;
}

#else

void aln_pool_free(void* pool_ptr) {
    (void)pool_ptr;
}

bool alignment_sw_scan(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                       score_t target, const alignment_options_t* opts, score_t* best, size_t* x, size_t* y) {
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)scoring;
    (void)target;
    (void)opts;
    (void)best;
    (void)x;
    (void)y;
    return false;
}

bool alignment_sw_scan_hint(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                            score_t target, score_t max_hint, const alignment_options_t* opts, score_t* best, size_t* x,
                            size_t* y) {
    (void)max_hint;
    return alignment_sw_scan(a, len_a, b, len_b, scoring, target, opts, best, x, y);
}

bool alignment_sw_scan_short(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                             const alignment_options_t* opts, score_t* best, size_t* x, size_t* y) {
    return alignment_sw_scan(a, len_a, b, len_b, scoring, 0, opts, best, x, y);
}

bool alignment_sw_rows(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                       const alignment_options_t* opts, size_t every, score_t* ckpt, score_t* best, size_t* x,
                       size_t* y) {
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)scoring;
    (void)opts;
    (void)every;
    (void)ckpt;
    (void)best;
    (void)x;
    (void)y;
    return false;
}

bool alignment_sw_trace_rows_window(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                                    const sub_table_t* table, const alignment_options_t* opts, score_t max_score,
                                    const score_t* row, size_t y0, size_t y1, size_t c0, size_t xmax, uint8_t* trace) {
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)scoring;
    (void)table;
    (void)opts;
    (void)max_score;
    (void)row;
    (void)y0;
    (void)y1;
    (void)c0;
    (void)xmax;
    (void)trace;
    return false;
}

bool alignment_sw_trace_rows(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                             const sub_table_t* table, const alignment_options_t* opts, score_t max_score,
                             const score_t* row, size_t y0, size_t y1, size_t xmax, uint8_t* trace) {
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)scoring;
    (void)table;
    (void)opts;
    (void)max_score;
    (void)row;
    (void)y0;
    (void)y1;
    (void)xmax;
    (void)trace;
    return false;
}

bool alignment_sw_scan_banded(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                              const sub_table_t* table, ptrdiff_t dlo, ptrdiff_t dhi, const alignment_options_t* opts,
                              score_t* best, size_t* x, size_t* y) {
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)scoring;
    (void)table;
    (void)dlo;
    (void)dhi;
    (void)opts;
    (void)best;
    (void)x;
    (void)y;
    return false;
}

bool alignment_sw_banded_align(const char* a, size_t len_a, const char* b, size_t len_b, const scoring_t* scoring,
                               const sub_table_t* table, ptrdiff_t dlo, ptrdiff_t dhi, score_t min_expected,
                               score_t min_score, const alignment_options_t* opts, alignment_t* result, score_t* best,
                               size_t* x, size_t* y) {
    (void)a;
    (void)len_a;
    (void)b;
    (void)len_b;
    (void)scoring;
    (void)table;
    (void)dlo;
    (void)dhi;
    (void)min_expected;
    (void)min_score;
    (void)opts;
    (void)result;
    (void)best;
    (void)x;
    (void)y;
    return false;
}

#endif /* ALN_STRIPED */
