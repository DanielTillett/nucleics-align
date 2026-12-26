# Choosing scores

[Documentation index](README.md)

Choose the scoring rules before you compare alignments. A larger mismatch penalty favours gaps over mismatches, all else being equal. A larger gap-opening penalty favours fewer gaps.

For a gap of $n$ letters, the program adds the opening score once and the extension score for **every** letter, including the first.

$$\text{gap score}(n) = \text{gap\_open} + n \times \text{gap\_extend}$$

The global DNA defaults are `-4` to open and `-1` to extend. A one-base gap scores −5. One six-base gap scores −10, while six separate one-base gaps score −30. Set `--gapopen 0` for a linear penalty.

<p align="center">
  <img src="figures/affine-gap-penalty.svg" width="760" alt="Affine vs linear gap penalty curve and worked example for a 6-base gap">
</p>

## Built-in defaults

| Tool | Match | Mismatch | Gap open | Gap extend |
|---|---:|---:|---:|---:|
| `needleman_wunsch` | 1 | -2 | -4 | -1 |
| `smith_waterman` | 2 | -2 | -2 | -1 |

`smith_waterman` uses a higher match reward (`+2`) and a smaller gap-opening penalty (`-2`) because local alignment reports only regions that maintain a positive score.

## DNA and RNA

For closely related sequences, you can make mismatches more costly. With a match score of `1`, try `-3` for highly conserved sequences or `-1` for more divergent sequences. The global default is `-2`. Pass `--match` and `--mismatch` together.

The table compares gap scores with `--match 1 --mismatch -2`.

| Open | Extend | Behaviour |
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
- `--scoring DNA_HYBRIDIZATION` selects a built-in hybridisation matrix with `-10 / -10` gap penalties.
- `--wildcard N 0` scores ambiguous `N` bases as `0` against any base. Under default DNA scoring without this flag, `N/N` scores as a match and `N` against `A`, `C`, `G`, or `T` scores as a mismatch.

## Proteins

For protein searches, the NCBI BLAST+ manual provides provisional matrix choices by query length. Nucleics Align bundles those four matrices as `--scoring` presets with built-in gap penalties:

| Query length | Matrix | Built-in `--scoring` gaps (`--gapopen`, `--gapextend`) |
|---|---|---|
| < 35 aa | `PAM30` | `-9`, `-1` |
| 35–50 aa | `PAM70` | `-10`, `-1` |
| 51–85 aa | `BLOSUM80` | `-10`, `-1` |
| > 85 aa | `BLOSUM62` | `-10`, `-1` (`blastp` defaults to `-11`, `-1`) |

Use `--scoring BLOSUM62` to set the matrix and its gap penalties together. Override them with `--gapopen` and `--gapextend` if needed.

Built-in presets assign a fallback mismatch score to unknown letters (−4 for BLOSUM62 and −17 for PAM30). If you load a file with `--substitution_matrix`, unlisted letters cause an error unless you provide a wildcard or both match and mismatch scores.

If you need another matrix (such as Gonnet, NUC.4.4, or other PAM and BLOSUM tables), the full collection in [`scoring/`](../scoring) is from the [NCBI BLAST matrix archive](https://ftp.ncbi.nlm.nih.gov/blast/matrices/) and loads with `--substitution_matrix <file>`.
