# Using the C library

[Documentation index](README.md)

The public API is declared in one header, `include/nucleics_align.h`, using `na_*` functions. It compiles as C11 and works in C++ without modification. After running `make`, link against `src/libalign.a` and pthreads (the library does not require `zlib`):

```sh
cc -O3 myprog.c -I include -L src -lalign -lpthread
c++ -O3 myprog.cpp -I include -L src -lalign -lpthread
```

## Minimal example

```c
#include <stdio.h>
#include <string.h>
#include "nucleics_align.h"

int main(void) {
  na_scoring_t *sc = na_scoring_new(1, -2, -4, -1); // match, mismatch, gap open, gap extend
  na_aligner_t *al = na_aligner_new();
  na_alignment_t *res = na_alignment_new();
  if(!sc || !al || !res) return 1;

  const char *a = "GATTACAGATTACA", *b = "GATCACAGTTACA";
  if(na_global_align(al, a, strlen(a), b, strlen(b), sc, res) != NA_OK) {
    char msg[128];
    na_error_format(na_aligner_last_error(al), msg, sizeof(msg));
    fprintf(stderr, "%s\n", msg);
    return 1;
  }
  printf("%s\n%s\nscore: %d\n", na_alignment_a(res), na_alignment_b(res),
         na_alignment_score(res));

  na_alignment_free(res);
  na_aligner_free(al);
  na_scoring_free(sc);
  return 0;
}
```

Complete C and C++ programs are in [`examples/`](../examples/README.md).

## The three objects

| Object | Constructor | Contents | Thread safety |
|---|---|---|---|
| `na_scoring_t` | `na_scoring_new()`, `na_scoring_new_preset()` | Match and mismatch scores, gap penalties, custom pairs, wildcards, and flags | Share one read-only object across threads after initialization |
| `na_aligner_t` | `na_aligner_new()` | Working memory, settings, and last error for one aligner | Use one object per thread |
| `na_alignment_t` | `na_alignment_new()` | One alignment result: aligned strings, score, and span | Use one object per thread and reuse it across calls |

All three types are opaque. Free them with the matching `na_*_free()` function, which accepts `NULL`. Reuse one aligner and one result buffer across a loop of pairs because their internal buffers grow on demand and stay allocated.

## Scoring

`na_scoring_new(match, mismatch, gap_open, gap_extend)` creates a scoring object where a gap of `k` letters scores `gap_open + k * gap_extend`. `na_scoring_new_preset(name)` accepts `"PAM30"`, `"PAM70"`, `"BLOSUM80"`, `"BLOSUM62"`, and `"DNA_HYBRIDIZATION"` (the names returned by `na_scoring_preset_names()`), as well as `"DEFAULT"` and `"DNA_DEFAULT"` for the default DNA scoring. It returns `NULL` for any other name. All scores must lie within `-INT_MAX/4 .. INT_MAX/4`; otherwise the setters return `NA_ERR_INVALID_ARG`.

- `na_scoring_set_flags(sc, flags)` **replaces** all existing flags with `flags`, so pass the complete flag set on each call. `NA_CASE_SENSITIVE` is one-way: once it is set, a later call without it returns `NA_ERR_INVALID_ARG` and changes nothing. Pairs and wildcards added before `NA_CASE_SENSITIVE` are copied to all case combinations, whereas pairs and wildcards added after it remain exact.
- `na_scoring_set_pair(sc, a, b, score)` sets the score for a specific character pair. `na_scoring_set_wildcard(sc, c, score)` sets a character that matches any letter. When two wildcards align to each other, the score is the lower of their two wildcard scores.
- `na_scoring_parse_matrix()` and `na_scoring_parse_pairs()` parse the scoring file formats in [`scoring/`](../scoring) from memory. On error, `sc` is unchanged and `err->line` records the failing line number.
- `na_scoring_lookup()` returns `NA_ERR_SCORING_PAIR` for any character pair that the scoring object does not define.

Flags for global alignment: `NA_FREE_START_GAP` makes a gap free along the first row or column (before any letter of the other sequence). `NA_FREE_END_GAP` makes a gap free along the last row or column (after all letters of the other sequence). `NA_NO_GAPS_A`, `NA_NO_GAPS_B`, `NA_NO_GAPS_LONGEST`, and `NA_NO_MISMATCHES` constrain the alignment. `na_global_align()` rejects `NA_NO_MISMATCHES` combined with any `NA_NO_GAPS_*` flag because such a pair may have no valid alignment.

## Global alignment

`na_global_align(al, a, len_a, b, len_b, sc, out)` writes an optimal global alignment of `a` and `b` into `out`. Sequences are byte arrays of the given lengths, so empty sequences and embedded NUL bytes are supported. On any error, `out` is cleared (length `0`, score `0`) and the error details are stored in `na_aligner_last_error(al)`.

`na_aligner_set_method()` selects the algorithm:

| Method | Algorithm | Settings used |
|---|---|---|
| `NA_METHOD_AUTO` (default) | Exact DP with one traceback byte per cell, certified interior cuts, exact banding, full-width strip checkpointing above the memory cap, and SIMD where applicable; follows the documented tie-breaking rules | `linear_above`, `linear_fallback`, `threads` |
| `NA_METHOD_FULL` | Three full score matrices (12 bytes per cell); required for `na_debug_fprint_matrices()` | `threads` |
| `NA_METHOD_LINEAR` | Certified interior cuts and parallel Hirschberg / Myers-Miller in linear memory; returns `NA_ERR_UNSUPPORTED` for free-gap, no-gap, or no-mismatch flags and for positive `gap_open` | `threads` |
| `NA_METHOD_WFA` | Certified interior cuts and bidirectional wavefront alignment within `wfa_budget` diagonal updates (explicit budgets run without cuts so the cap remains strict), falling back to `NA_METHOD_AUTO` if the budget is exceeded | `wfa_budget`, then `NA_METHOD_AUTO` settings |

Every method returns the same optimal score. `NA_METHOD_AUTO` and `NA_METHOD_FULL` return the same alignment according to the tie-breaking rules below. `NA_METHOD_LINEAR`, `NA_METHOD_WFA`, and `NA_METHOD_AUTO` (when `na_aligner_set_linear_above()` or `na_aligner_set_linear_fallback()` selects linear memory) may return a different alignment that has the same optimal score.

`na_global_score(al, a, len_a, b, len_b, sc, &score)` computes only the optimal global score in linear memory. Unit-cost scoring uses Myers' bit-vector algorithm, and similar affine pairs use budgeted vectorised or bidirectional WFA. This function ignores the configured method; for flags that linear memory does not support, it falls back to the compact matrix path and returns that score.

## Local alignment

`na_local_align(al, a, len_a, b, len_b, sc)` prepares local alignments, and `na_local_next(al, out)` retrieves them in descending score order. `na_local_next()` returns `NA_OK` when it writes a hit into `out`, `NA_DONE` when no qualifying hits remain, or an error status. Hits never share a DP cell with an earlier hit, so each hit is distinct. Only hits scoring at least `na_aligner_set_min_local_score()` are returned. The library default is `1` (every positive hit), and values below `1` are clamped to `1`. The command-line tool defaults to `match * max(0.2 * shorter_length, 2)` to limit hit counts on long sequences; set a higher minimum score explicitly when aligning long pairs through the library.

Keep `a`, `b`, and `sc` valid and unchanged until the next call to `na_local_align()`, `na_global_align()`, `na_global_score()`, or `na_aligner_free()`. Any of those calls ends the active local iteration, after which `na_local_next()` returns `NA_DONE`. The first hit of a long pair uses low-memory strip scanning; requesting a second hit allocates the full score matrices (12 bytes per cell).

`na_aligner_set_fast_local(al, true)` reconstructs the first hit of a long pair with wavefront or linear-memory alignment and verifies the result against the exact score. The optimal score is unchanged, but another equal-scoring path may be chosen, and because that path marks different cells as used, subsequent hits may also differ.

## Results

`na_alignment_a()` and `na_alignment_b()` return the aligned strings with `'-'` for gaps. `na_alignment_length()` returns the aligned length, `na_alignment_score()` returns the score, and `na_alignment_span()` writes the 0-based start position and consumed length in each sequence (for global alignment: `0, len_a, 0, len_b`). The returned strings are owned by `na_alignment_t` and remain valid until the next call that writes to or frees that object. Copy the strings if you need them after that point. Passing `NULL` to these accessors returns `""`, `0`, or leaves the span output parameters unchanged.

Do not pass the strings returned by an `na_alignment_t` as inputs to a call that writes to the same `na_alignment_t`.

`na_score_alignment(res_a, res_b, len, sc, &score)` scores a pair of aligned strings using the same rules as the aligner, including free start and end gap flags. A column containing two gaps returns `NA_ERR_INVALID_ARG`, and an undefined character pair (or a mismatch under `NA_NO_MISMATCHES`) returns `NA_ERR_SCORING_PAIR`.

## Settings

| Setter | Effect | Default |
|---|---|---|
| `na_aligner_set_threads(al, n)` | Sets the thread count within one alignment (`0` selects half of the CPU cores; capped at 4096) | `0` |
| `na_aligner_set_method(al, m)` | Selects the global alignment method listed above | `NA_METHOD_AUTO` |
| `na_aligner_set_linear_above(al, n)` | Under `NA_METHOD_AUTO`, uses linear memory when the longer sequence has at least `n` letters (`0` disables the threshold) | `0` |
| `na_aligner_set_linear_fallback(al, on)` | Under `NA_METHOD_AUTO`, falls back to linear memory when the matrices do not fit or allocation fails | `false` |
| `na_aligner_set_wfa_budget(al, n)` | Sets the diagonal-update budget that `NA_METHOD_WFA` uses before falling back to `NA_METHOD_AUTO` (`0` uses `min(2^28, 256 * (len_a + len_b))`) | `0` |
| `na_aligner_set_min_local_score(al, s)` | Sets the minimum local hit score returned by `na_local_next()` (clamped to at least `1`) | `1` |
| `na_aligner_set_fast_local(al, on)` | Enables wavefront or linear-memory reconstruction for the first local hit | `false` |

All settings apply to calls made after the setter returns.

## Errors

Every fallible function returns an `na_status_t`. Aligner functions also record the status and any diagnostic detail in `na_aligner_last_error(al)`, which remains valid until the next call on that aligner. `na_strerror()` returns a static string for a status code, and `na_error_format()` writes a formatted description (including the offending character pair or parse line number) into a caller-supplied buffer.

| Status | Meaning |
|---|---|
| `NA_OK` | Success |
| `NA_DONE` | No more local hits remain in `na_local_next()` |
| `NA_ERR_INVALID_ARG` | A required pointer is `NULL`, a flag is unknown, a score is out of range, or a scoring modification is disallowed |
| `NA_ERR_SCORING_PAIR` | A character pair in the input has no defined score (`err->a`, `err->b`) |
| `NA_ERR_TOO_LONG` | The score matrices exceed addressable memory limits |
| `NA_ERR_OVERFLOW` | Scores could exceed `INT_MAX` or reach the matrix floor |
| `NA_ERR_UNSUPPORTED` | The selected method does not support the requested flags or penalties (for example, Smith-Waterman rejects positive gap scores) |
| `NA_ERR_NOMEM` | Memory allocation failed; the aligner remains usable |
| `NA_ERR_PARSE` | A scoring file is malformed (`err->line` holds the line number) |

`na_debug_fprint_matrices(al, fp)` prints the three score matrices from the most recent `NA_METHOD_FULL` alignment so you can inspect a scoring rule by hand. The sequences and scoring object passed to that alignment must still be valid. After any other method, this function prints nothing.

## Equal-scoring alignments

When multiple alignments share the optimal score, `NA_METHOD_AUTO`, `NA_METHOD_FULL`, and the command-line tools choose one deterministic alignment across all full-matrix paths (score matrices, traceback bytes, certified interior cuts, exact bands, strip-checkpointed bands, and difference-encoded lanes):

<p align="center">
  <img src="figures/tie-breaking.svg" width="760" alt="Gotoh traceback tie-breaking: current state fixes the spatial step; GAP_A before GAP_B before MATCH picks the predecessor state, shifting gaps right">
</p>

- **Starting cell:** Needleman-Wunsch starts at the bottom-right cell `(len_a, len_b)` in the highest-scoring matrix, breaking ties in the order `GAP_A`, `GAP_B`, `MATCH`. Smith-Waterman starts in `MATCH` at the highest-scoring cell, breaking ties by the lowest end coordinate `x` in `seq_a`, then the lowest `y` in `seq_b`.
- **Each step back:** The current matrix determines the spatial step (`GAP_A` moves to `(x, y-1)`, `GAP_B` moves to `(x-1, y)`, and `MATCH` moves to `(x-1, y-1)`). At that predecessor cell, traceback selects the first matrix in the order `GAP_A`, `GAP_B`, `MATCH` whose score plus the step penalty equals the current score. This rule shifts gaps toward the right end of runs (for example, `AAA` vs `AA` yields `AA-`, and `ACCA` vs `ACA` yields `AC-A`).
- **Local hits:** Candidate hits are sorted by descending score, then by lowest end coordinate `x`, then by lowest `y`. Start positions are determined during traceback. Each hit terminates at score `0`, and any candidate path that touches a cell used by an earlier hit is discarded.
- **Linear memory and WFA:** `NA_METHOD_LINEAR` and `NA_METHOD_WFA` always return the same optimal score, but they use midpoint or wavefront tie-breaking.

## Internal API (`src/lib`)

The `na_*` functions wrap internal aligners in `src/lib` that the command-line tools and unit tests call directly. These internal headers are not a stable public interface, but they expose internals that `nucleics_align.h` omits (raw `aligner_t` matrices, direct wavefront and Myers entry points, and tuning globals). Compile against them with `-I include -I src/lib`.

| Function | Header | Purpose |
|---|---|---|
| `needleman_wunsch_align_checked()` | `needleman_wunsch.h` | Global alignment (`nw->compact = true` uses one traceback byte per cell) |
| `smith_waterman_align_checked()`, `smith_waterman_fetch_checked()` | `smith_waterman.h` | Local alignments in descending score order |
| `hirschberg_align_checked()`, `hirschberg_score_checked()` | `hirschberg.h` | Linear-memory global alignment and score |
| `alignment_wfa_align()`, `alignment_wfa_score()` | `alignment.h` | Wavefront alignment and score using a `sub_table_t` built by `sub_table_build()` |
| `alignment_myers_score()`, `alignment_myers_row_banded()` | `alignment.h` | Bit-vector unit-cost edit distance and banded split rows |
| `scoring_init()`, `scoring_system_by_name()`, `scoring_add_mutation()`, `scoring_add_wildcard()` | `alignment_scoring.h` | Scoring configuration |

Each aligner provides an unchecked form (`needleman_wunsch_align()`, `smith_waterman_align()`, `hirschberg_align()`) that prints an error and calls `exit()`, and a `*_checked()` form that returns an `aln_status_t` (`ALN_OK`, `ALN_ERR_SCORING`, `ALN_ERR_TOO_LONG`, `ALN_ERR_OVERFLOW`, `ALN_ERR_UNSUPPORTED`, `ALN_ERR_NOMEM`, which `na_status_t` mirrors) and populates an optional `aln_error_t` formatted by `alignment_fprint_error()`. `smith_waterman_fetch_checked()` returns `1` for a hit and `0` both when no hits remain and on error; check `err->status` to distinguish the two cases.

Performance and threading settings that do not alter the alignment are stored in `alignment_options_t` (initialize with `alignment_options_default()`, then pass via `nw->options = &opts`, `smith_waterman_set_options(sw, &opts)`, or `hirschberg_*_opts()`). Only `linear_fallback`, `linear_above`, and `wfa_align` can change which equal-scoring alignment is returned.

`alignment_wfa_align()` accepts a budget in diagonal updates. It returns `ALN_ERR_UNSUPPORTED` if the scoring is not uniform match/mismatch with affine gaps or if the budget is exhausted, and it returns `ALN_ERR_NOMEM` if memory allocation fails. Direct callers do not get an automatic fallback; `needleman_wunsch_align_checked()` with `opts.wfa_align` falls back to matrix alignment automatically.

`alignment_colour_fprint_against()` and `alignment_fprint_spacer()` (`alignment.h`) write coloured alignments and `|`/`*` match-marker lines to a `FILE *`.
