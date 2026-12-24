# Choosing scores

[Documentation index](README.md)

Scoring parameters determine which alignment an algorithm returns. Two alignments of the same sequences can differ substantially if you change the ratio of match reward to mismatch penalty, or if you reduce the gap-opening penalty.

Nucleics Align scores a gap of $n$ bases as:

$$\text{gap score}(n) = \text{gap\_open} + n \times \text{gap\_extend}$$

Both `gap_open` and `gap_extend` are normally zero or negative. Setting `gap_open = 0` produces a linear gap penalty.

<p align="center">
  <img src="figures/affine-gap-penalty.svg" width="760" alt="Affine vs linear gap penalty curve and worked example for a 6-base gap">
</p>

Because opening a gap incurs a larger penalty than extending an existing gap, affine gap penalties prefer one contiguous 6-base deletion (cost `-10` under the global DNA defaults) over six separate 1-base gaps (cost `-30`). Therefore, affine penalties model biological insertions and deletions more accurately than linear penalties.

## Built-in defaults

| Tool | Match | Mismatch | Gap open | Gap extend |
|---|---:|---:|---:|---:|
| `needleman_wunsch` | 1 | -2 | -4 | -1 |
| `smith_waterman` | 2 | -2 | -2 | -1 |

`smith_waterman` uses a higher match reward (`+2`) and a smaller gap-opening penalty (`-2`) because local alignment reports only regions that maintain a positive score.

## DNA and RNA

The NCBI BLAST+ nucleotide scoring manual recommends increasing the mismatch penalty relative to the match reward as sequence identity increases:

- **~99% conserved:** match `1`, mismatch `-3` (ratio `0.33`)
- **~95% conserved:** match `1`, mismatch `-2` (ratio `0.50`, `needleman_wunsch` default)
- **~75% conserved:** match `1`, mismatch `-1` (ratio `1.00`)

For `1 / -2` DNA scoring, the table below lists common `(gap_open, gap_extend)` combinations alongside Nucleics Align's built-in `-4 / -1` default:

| Open | Extend | Behavior |
|---:|---:|---|
| -5 | -2 | Strict: avoids opening gaps unless surrounding matches are strong |
| -4 | -1 | `needleman_wunsch` built-in default (strict affine open) |
| -3 | -1 | Balanced affine |
| -2 | -1 | Permissive affine (same gap penalties as `smith_waterman`, which uses `2/-2`) |
| -1 | -1 | Very permissive: allows frequent indels |
| -2 | -2 | Moderate open, steeper extension |
| -1 | -2 | Low open, steep extension |
| 0 | -2 | Linear gap penalty (no open cost) |

Two additional DNA options are available:
- `--scoring DNA_HYBRIDIZATION` selects a built-in hybridization matrix with `-10 / -10` gap penalties.
- `--wildcard N 0` scores ambiguous `N` bases as `0` against any base. Under default DNA scoring without this flag, `N/N` scores as a match and `N` against `A`, `C`, `G`, or `T` scores as a mismatch.

## Proteins

For protein searches, the NCBI BLAST+ manual provides provisional matrix choices by query length. Nucleics Align bundles those four matrices as `--scoring` presets with built-in gap penalties:

| Query length | Matrix | Built-in `--scoring` gaps (`--gapopen`, `--gapextend`) |
|---|---|---|
| < 35 aa | `PAM30` | `-9`, `-1` |
| 35 – 50 aa | `PAM70` | `-10`, `-1` |
| 51 – 85 aa | `BLOSUM80` | `-10`, `-1` |
| > 85 aa | `BLOSUM62` | `-10`, `-1` (`blastp` defaults to `-11`, `-1`) |

Passing `--scoring BLOSUM62` sets both the substitution table and the `-10 / -1` gap penalties automatically, and you can override either penalty with `--gapopen` and `--gapextend`. In contrast to `--substitution_matrix`, the built-in `--scoring` presets assign a fallback mismatch penalty to unknown letters (`-4` for `BLOSUM62`, `-17` for `PAM30`). A file loaded with `--substitution_matrix` returns an error on unlisted letters unless you also pass `--wildcard` or `--match`/`--mismatch`.

If you need another matrix (such as Gonnet, NUC.4.4, or other PAM and BLOSUM tables), the full collection in [`scoring/`](../scoring) is from the [NCBI BLAST matrix archive](https://ftp.ncbi.nlm.nih.gov/blast/matrices/) and loads with `--substitution_matrix <file>`.
