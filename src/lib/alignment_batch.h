/*
 alignment_batch.h
 Inter-sequence SIMD batch global affine-gap scoring for short pairs.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

#ifndef ALIGNMENT_BATCH_HEADER_SEEN
#define ALIGNMENT_BATCH_HEADER_SEEN

#include <stddef.h>
#include <stdbool.h>

#include "alignment.h"

typedef struct {
  const char *a;
  size_t len_a;
  const char *b;
  size_t len_b;
} aln_batch_pair_t;

// Score a batch of global affine-gap pairs in parallel using length-bucketed
// inter-sequence 16-bit SIMD (8 lanes on NEON/SSE2, 16 lanes on AVX2) across
// up to `threads` threads.
//
// For every pair i in [0, n):
//   - If handled_out[i] is set to true, scores_out[i] holds the exact optimal
//     global affine-gap alignment score (guaranteed overflow-free).
//   - If handled_out[i] is set to false (unsupported scoring, length > 2048
//     or == 0, unknown character, int16_t range risk, similar uniform-scoring
//     pair longer than 512 bp left for WFA, ALN_NO_SIMD, or too few eligible
//     pairs), the caller must score pair i via its standard path.
void alignment_batch_score_global(const aln_batch_pair_t *pairs, size_t n,
                                  const scoring_t *scoring,
                                  score_t *scores_out, bool *handled_out,
                                  unsigned int threads);

#endif /* ALIGNMENT_BATCH_HEADER_SEEN */
