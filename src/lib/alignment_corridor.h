/*
 alignment_corridor.h
 Certified path-following corridor with per-piece semi-global cost floors.
 Copyright (c) 2026, Daniel Tillett
 SPDX-License-Identifier: BSD-3-Clause
 url: https://github.com/DanielTillett/nucleics-align
 license: BSD 3-Clause, see LICENSE
 */

// Private to the library: partitions row_seq into disjoint 512-bp pieces and
// computes a provably admissible semi-global affine penalty lower bound
// (allowing free initial GAP_A) for every piece across the Lemma 1 reachable
// region of col_seq. The suffix sums H_suf[p] narrow banded strip fills to a
// tight path-following corridor while preserving all optimal paths and
// byte-identical canonical Gotoh tie-breaking.

#ifndef ALIGNMENT_CORRIDOR_HEADER_SEEN
#define ALIGNMENT_CORRIDOR_HEADER_SEEN

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#include "alignment.h"

enum { CORRIDOR_PIECE = 512 };

typedef struct corridor_t {
  size_t P;           // number of full CORRIDOR_PIECE-length pieces
  size_t len_rows;    // length of partitioned sequence (y in band, a in hb)
  size_t len_cols;    // length of other sequence (x in band, b in hb)
  score_t smax;       // maximum substitution score in sub_table_t
  score_t lb;         // certified feasible global alignment score
  int64_t U;          // scaled penalty: smax*(len_rows + len_cols) - 2*lb
  int64_t gamma;      // smax - 2*gap_extend > 0
  ptrdiff_t lem1_bw;  // Lemma 1 half-width: U / (2*gamma)
  int64_t F_total;    // H_suf[0]: sum of all piece floors
  int64_t *H_suf;     // length P + 1: suffix sums of certified piece floors
} corridor_t;

// Build certified per-piece penalty floors for aligning row_seq[0..len_rows)
// against col_seq[0..len_cols).
// - row_is_b: true when row_seq is seq_b (alignment_band.c), false when seq_a.
// - lb: a feasible global alignment score (must be achievable by a valid
//   global alignment so every optimal path has penalty <= U).
// - j_pil: optional length-(P+1) array giving approximate column positions of
//   the pilot path at rows p*CORRIDOR_PIECE (NULL uses linear interpolation).
// - threads: worker threads to use (<= 1 runs serially).
// Returns NULL if the scoring is unsupported, sequences are too short, the
// floors cannot meaningfully narrow the Lemma 1 band, or on allocation failure.
corridor_t *corridor_build(const sub_table_t *table, const scoring_t *scoring,
                           const char *row_seq, size_t len_rows,
                           const char *col_seq, size_t len_cols,
                           bool row_is_b, score_t lb,
                           const size_t *j_pil, int threads);

void corridor_free(corridor_t *cor);

// Narrow the diagonal range [*dlo, *dhi] (col - row) for piece 0 (rows
// 1..min(len_rows, CORRIDOR_PIECE)) using row 0 scores and H_suf[0..1].
void corridor_narrow_row0(const corridor_t *cor, score_t *const row0[3],
                          ptrdiff_t *dlo, ptrdiff_t *dhi);

// Narrow the diagonal range [*dlo, *dhi] (col - row) for piece `piece_idx`
// (rows y+1 .. min(len_rows, y + CORRIDOR_PIECE), where y = piece_idx * 512)
// using row y's 3-state scores on columns (c0 == 0 ? 0 : c0 + 1) .. c1.
void corridor_narrow(const corridor_t *cor, score_t *const row[3],
                     score_t *const col0[3], size_t piece_idx,
                     size_t c0, size_t c1, ptrdiff_t *dlo, ptrdiff_t *dhi);

#endif /* ALIGNMENT_CORRIDOR_HEADER_SEEN */
