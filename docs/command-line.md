# Command line tools

[Documentation index](README.md)

After running `make`, you have three tools in `bin/`:
- `needleman_wunsch`: optimal global alignment (end to end)
- `smith_waterman`: optimal local alignments, reported best first
- `lcs`: repeated substrings within a single sequence, longest first

`needleman_wunsch` and `smith_waterman` accept sequences on the command line or from FASTA, FASTQ, plain text, or `.gz` files. `lcs` takes a single positional sequence on the command line and does not parse files.

<p align="center">
  <img src="figures/alignment-modes.svg" width="760" alt="Global vs overlap vs local alignment of the same two DNA sequences">
</p>

## Global alignment (`needleman_wunsch`)

Pass two sequences on the command line to align them end to end:

```console
$ ./bin/needleman_wunsch --printscores --pretty GATTACAGATTACA GATCACAGTTACA
GATTACAGATTACA
|||*|||| |||||
GATCACAG-TTACA
score: 5
```

### Choosing a speed and memory mode

By default, `needleman_wunsch` stores one traceback byte per cell (12x less memory than three full score matrices), bands similar pairs so most cells are skipped, and checkpoints both narrowed bands and full-width fills in strips whenever a matrix would exceed `min(RAM/4, 256 MiB)`. Six flags provide additional control:

| Flag | When to use it | Trade-off |
|---|---|---|
| `--wfa` | Near-identical pairs (~0.1%–1% divergence up to 1 Mb) | Uses $O(s)$-space BiWFA with 32-byte AVX2 / 16-byte ARM64 NEON match extension and a default diagonal-update cap of `min(2^28, 256 * (len_a + len_b))` (override with `--wfabudget <n>`); falls back to matrix alignment if the cap is exceeded |
| `--wfabudget <n>` | Raise or tune the `--wfa` diagonal-update cap | Allows `--wfa` to finish longer 1% pairs (for example, 300 kb–1 Mb) instead of falling back |
| `--linear` | Long or divergent pairs (50 kb – 1 Mb+) | Uses $O(m+n)$ memory instead of gigabytes; combines certified interior cuts, certified path-following corridors (with an $O(m+n)$ checkpoint cap), parallel recursive Hirschberg with 8-bit/16-bit peeled-edge banded passes, and banded Myers bit-vector split rows for single-threaded unit-cost pairs |
| `--linearabove <n>` | Mixed batches of short and long pairs | Uses matrix alignment below `n` letters and linear memory at or above `n` letters |
| `--linearfallback` | Memory fallback for large batches | Switches to linear memory only if a pair would exceed available memory or matrix dimensions |
| `--scoreonly` | Optimal score without alignment strings | Fastest mode for scores alone (linear memory); uses length-bucketed inter-sequence batch SIMD for short pairs ($\le 2,048$ bp/aa) in regular files, Ukkonen-banded Myers bit-vector under unit costs (`0/-1/0/-1`), similarity-gated budgeted WFA on similar affine pairs, certified path-following corridors on divergent long pairs, and banded or striped SIMD fallback |

> [!NOTE]
> `--linear`, `--linearfallback`, `--linearabove`, and `--wfa` always return the same optimal score as the default aligner, but when several alignments tie for the best score they may select a different alignment. Do not combine `--linear`, `--linearfallback`, `--linearabove`, `--wfa`, or `--scoreonly` with `--printmatrices`. Do not combine `--scoreonly` with `--zam`, `--pretty`, or `--colour`. `--linear` exits with an error if you pass `--freestartgap`, `--freeendgap`, `--nogaps..`, `--nomismatches`, or a positive `--gapopen`; in contrast, `--scoreonly` and `--linearabove` fall back to matrix alignment for those options.

`--printmatrices` prints the three Gotoh dynamic programming matrices (`match`, `gap_a`, `gap_b`) before the alignment, which is useful when checking a custom scoring rule:

<details>
<summary>Example <code>--printmatrices</code> output</summary>

```console
$ ./bin/needleman_wunsch --printmatrices ACAGGT AAGGT
seq_a: ACAGGT
seq_b: AAGGT
match_scores:
  0:	  0	-2147483643	-2147483643	-2147483643	-2147483643	-2147483643	-2147483643
  1:	-2147483643	  1	 -7	 -5	 -9	-10	-11
  2:	-2147483643	 -4	 -1	 -3	 -7	 -8	 -9
  3:	-2147483643	 -8	 -6	 -3	 -2	 -6	-10
  4:	-2147483643	 -9	 -7	 -8	 -2	 -1	 -8
  5:	-2147483643	-10	 -8	 -9	-10	 -4	  0
gap_a_scores:
  0:	  0	-2147483643	-2147483643	-2147483643	-2147483643	-2147483643	-2147483643
  1:	 -5	-10	-11	-12	-13	-14	-15
  2:	 -6	 -4	 -9	-10	-11	-12	-13
  3:	 -7	 -5	 -6	 -8	-12	-13	-14
  4:	 -8	 -6	 -7	 -8	 -7	-11	-13
  5:	 -9	 -7	 -8	 -9	 -7	 -6	-11
gap_b_scores:
  0:	  0	 -5	 -6	 -7	 -8	 -9	-10
  1:	-2147483643	-10	 -4	 -5	 -6	 -7	 -8
  2:	-2147483643	-11	 -9	 -6	 -7	 -8	 -9
  3:	-2147483643	-12	-10	-11	 -8	 -7	 -8
  4:	-2147483643	-13	-11	-12	-13	 -7	 -6
  5:	-2147483643	-14	-12	-13	-14	-12	 -9
match: 1 mismatch: -2 gapopen: -4 gapexend: -1

ACAGGT
A-AGGT
```

</details>

## Local alignment (`smith_waterman`)

`smith_waterman` finds the highest-scoring local hits in descending order, showing the 0-based start (`pos`) and aligned span (`len`) in each sequence:

```console
$ ./bin/smith_waterman --pretty \
    acgtttgacgtacgtagctagctgatcgtagctagctagctgatcgatcgtagctagc \
    ttttttacgtttgacgtacgtagcccccgctgatcgtagctagctagctgatcgatcgtaggggggg
== Alignment 0 lengths (58, 67):

hit 0.0 score: 94
  acgtttgacgtacgtagcta--gctgatcgtagctagctagctgatcgatcgtag  [pos: 0; len: 53]
  ||||||||||||||||||**  |||||||||||||||||||||||||||||||||
  acgtttgacgtacgtagcccccgctgatcgtagctagctagctgatcgatcgtag  [pos: 6; len: 55]

hit 0.1 score: 35
  tga-cgtacg-tagctagctgatcg  [pos: 5; len: 23]
  ||| |||| | ||||||||||||||
  tgatcgta-gctagctagctgatcg  [pos: 30; len: 24]

==
```

Key flags for local alignment:
- `--maxhits 1`: Pass this flag whenever you need only the single highest-scoring hit. It uses certified exact banded Smith-Waterman on similar large pairs and $O(|B|)$-memory rectangle scans otherwise, avoiding full 12-byte score matrices and skipping sub-optimal hit indexing.
- `--fastlocal`: Opt-in best-hit reconstruction for single-hit runs (`--maxhits 1`). It uses banded forward and reverse $O(|B|)$-memory scans (when certified by WFA) to locate an optimal start and end coordinate pair, reconstructs the sub-rectangle with BiWFA or linear-space alignment, and verifies both the exact optimal local score and strictly positive local prefixes. On any verification mismatch, it falls back to exact Gotoh alignment. This mode reduces peak RAM to ~4 MiB at 20 kb, but it may select a different tied hit than default Gotoh.
- `--minscore <s>`: Ignore hits that score below `s`. Outside `--stdin`, the default is `match * MAX(0.2 * shorter_length, 2)` (truncated to an integer and clamped to the `score_t` range). Under `--stdin`, the default is `0`.
- `--context <n>`: Print `n` flanking bases on each side of every hit (marked with `.` on the `--pretty` line):

```console
$ ./bin/smith_waterman --maxhits 1 --context 4 --pretty \
    acgtttgacgtacgtagctagctgatcgtagctagctagctgatcgatcgtagctagc \
    ttttttacgtttgacgtacgtagcccccgctgatcgtagctagctagctgatcgatcgtaggggggg
== Alignment 0 lengths (58, 67):

hit 0.0 score: 94
      acgtttgacgtacgtagcta--gctgatcgtagctagctagctgatcgatcgtagctag  [pos: 0; len: 53]
      ||||||||||||||||||**  |||||||||||||||||||||||||||||||||....
  ttttacgtttgacgtacgtagcccccgctgatcgtagctagctagctgatcgatcgtaggggg  [pos: 6; len: 55]

==
```

## Reading files and batching

`--file <path>` reads two sequences at a time from FASTA, FASTQ, or plain text (plain or `.gz`):

```console
$ ./bin/needleman_wunsch --printscores --file dna.fa.gz
AC-AATAGAC
ACGAATAGAT
score: 1

ACGTGAC-AGAT
GTG-GACGAGTA
score: -12
```

- `--file -` reads a batch from standard input (piped).
- `--files <f1> <f2>` reads one sequence from `f1` and its partner from `f2`.

### Threads

By default, the tools use half of the available CPU threads (`--threads <n>` overrides this default). When reading from files, the tools align pairs concurrently across threads and write results in exact input order, so the output is byte-for-byte identical to `--threads 1`. Any pair larger than 4 million cells uses all configured threads for that single alignment. With `needleman_wunsch --scoreonly` on regular `--file` or `--files` inputs, short pairs ($\le 2,048$ letters) are additionally grouped into bounded chunks (up to 16 MiB) and scored in parallel using length-bucketed inter-sequence 16-bit SIMD; pipes, FIFOs, and `--file -` stay on the streaming path so interactive pipes and the Python wrapper never block. If a pair encounters an error (such as an undefined character pair or score overflow), the tool prints all earlier pairs first and exits with a non-zero status.

### Interactive mode (`--stdin`)

`--stdin` differs from `--file -`: it reads one plain-sequence pair at a time as you type or pipe it, with no gzip support and no batching, and `smith_waterman` rejects FASTA and FASTQ headers. After each local hit, `smith_waterman --stdin` prompts for `h` (next hit) or `a` (next alignment) and defaults `--minscore` to `0`. The [Perl modules](../README.md#perl) use `--stdin` to communicate with the binaries; for batch pipelines, use `--file -`.

## Scoring options

A gap of $n$ bases scores `gapopen + n * gapextend`. Defaults are `1 / -2 / -4 / -1` for `needleman_wunsch` and `2 / -2 / -2 / -1` for `smith_waterman`.

```console
$ ./bin/needleman_wunsch --scoring BLOSUM62 --printscores --pretty \
    MKTAYIAKQRQISFVKSHFSRQ MKTAHIAKQRISFVKSHFSRQ
MKTAYIAKQRQISFVKSHFSRQ
||||*||||| |||||||||||
MKTAHIAKQR-ISFVKSHFSRQ
score: 88
```

- `--scoring <name>`: Select a built-in matrix with its default gap penalties: `PAM30` (`-9/-1`), `PAM70` / `BLOSUM80` / `BLOSUM62` (`-10/-1`), or `DNA_HYBRIDIZATION` (`-10/-10`). `--gapopen` and `--gapextend` override those gap penalties regardless of flag order.
- `--substitution_matrix <file>`: Load a matrix file (see [`scoring/`](../scoring) for BLOSUM, PAM, Gonnet, NUC.4.4, and other tables).
- `--substitution_pairs <file>`: Load `a b score` lines (`#` starts a comment). Unlisted pairs fall back to `--match` and `--mismatch` if you set them; otherwise the tool exits with an error.
- `--wildcard <w> <s>`: Score character `w` as `s` against every character (for example, `--wildcard N 0`).
- `--case_sensitive`: Treat uppercase and lowercase letters as distinct characters (off by default).
- `--freestartgap`, `--freeendgap`: Remove penalties for leading or trailing gaps (global alignment only).
- `--nogaps`, `--nogapsin1`, `--nogapsin2`, `--nogapsinlongest`, `--nomismatches`: Forbid internal gaps (end gaps remain allowed) or mismatches.

Read [Choosing scores](scoring.md) for guidance on selecting matrices and gap penalties.

## Output options

| Option | Effect |
|---|---|
| `--printscores` | Print the score after each global alignment (local hits always print their scores) |
| `--pretty` | Print a middle marker line with `\|` (match), `*` (mismatch), and space (gap) |
| `--colour` | Highlight mismatches and indels with ANSI terminal colours |
| `--printfasta` | Print FASTA or FASTQ header lines |
| `--printseq` | Print the full input sequences before local hits (`smith_waterman`) |
| `--context <n>` | Print `n` flanking bases around each local hit (`smith_waterman`) |
| `--printmatrices` | Print the full DP score matrices |
| `--zam` | Print legacy `seq-align` format (`Br1:`/`Br2:`, `_` gaps, and mismatch/indel counts; do not combine with `--printscores`, `--printfasta`, `--pretty`, `--colour`, or `--scoreonly`) |

## Common errors

- **Setting only `--match` or only `--mismatch`:** Pass both flags together or neither flag (except `--match` alone is permitted with `--nomismatches`).
- **Undefined character pair:** When you use `--substitution_matrix` or `--substitution_pairs`, any letter that is absent from the table (such as `U` or `J` with `scoring/BLOSUM62.txt`, or `X` with `scoring/NUC.4.4.txt`) causes the tool to exit with an error unless you add `--wildcard <char> <score>` or fallback `--match` and `--mismatch` scores. In contrast, the built-in `--scoring` presets assign a fallback mismatch penalty to unknown letters (`-4` for `BLOSUM62`, `-17` for `PAM30`) instead of exiting with an error.
- **Conflicting output flags:** Do not combine `--scoreonly` with `--zam`, `--pretty`, `--colour`, or `--printmatrices`. Do not combine `--zam` with `--printscores`, `--printfasta`, `--pretty`, or `--colour`.
- **Unsupported `--linear` combinations:** `--linear` exits with an error if combined with `--freestartgap`, `--freeendgap`, `--nogaps..`, `--nomismatches`, `--printmatrices`, or a positive `--gapopen`. Use `--linearabove` or `--scoreonly` if you need automatic fallback to matrix alignment.

## Longest common substrings (`lcs`)

`lcs` takes one positional sequence on the command line (no file input) and prints repeated substrings in descending order of length with their 0-based start positions:

```console
$ ./bin/lcs ACGTACGTTACGACGT
ACGT [0,4]
ACGT [0,12]
TACG [3,8]
ACGT [4,12]
ACG [0,9]
ACG [9,12]
T [7,8]
T [8,15]
```

## Full `--help` reference

<details>
<summary><code>needleman_wunsch</code></summary>

```text
usage: ./bin/needleman_wunsch [OPTIONS] [seq1 seq2]
  Needleman-Wunsch optimal global alignment (maximises score).
  Takes a pair of sequences on the command line, or can read from a
  file and from sequence piped in.  Can read gzip files, FASTA and FASTQ.

  OPTIONS:
    --file <file>        Sequence file reading with gzip support - read two
                         sequences at a time and align them
    --files <f1> <f2>    Read one sequence from each file to align at one time
    --stdin              Read pairs from STDIN one at a time, interactively
                         (for a batch, use '--file -')

    --case_sensitive     Use case sensitive character comparison [default: off]

    --match <score>      [default: 1]
    --mismatch <score>   [default: -2]
    --gapopen <score>    [default: -4]
    --gapextend <score>  [default: -1]

    --scoring <PAM30|PAM70|BLOSUM80|BLOSUM62|DNA_HYBRIDIZATION>
    --substitution_matrix <file>  see details for formatting
    --substitution_pairs <file>   see details for formatting

    --wildcard <w> <s>   Character <w> matches all characters with score <s>

    --threads <n>        Threads to use, within an alignment and for aligning
                         pairs from a file at once [default: half the CPUs]


    --freestartgap       No penalty for gap at start of alignment
    --freeendgap         No penalty for gap at end of alignment

    --printscores        Print optimal alignment scores
    --zam                A funky type of output
    --linear             Align in linear memory (Hirschberg, Myers-Miller)
    --scoreonly          Print only the score (fast, linear memory)
    --linearfallback     Align in linear memory where too big for the matrices
                         (same score, but may pick another equal-scoring
                         alignment)
    --linearabove <n>    Align in linear memory where either sequence has at
                         least <n> letters (as --linearfallback)
    --wfa                Align similar pairs by the wavefront algorithm, much
                         faster for near-identical ones (same score, but may
                         pick another equal-scoring alignment)
    --wfabudget <n>      Diagonal-update cap for --wfa (default: automatic)
    --printmatrices      Print dynamic programming matrices
    --printfasta         Print fasta header lines
    --pretty             Print with a descriptor line
    --colour             Print with colour

  Experimental Options:
    --nogapsin1          No gaps allowed within the first sequence
    --nogapsin2          No gaps allowed within the second sequence
    --nogaps             No gaps allowed in either sequence
    --nogapsinlongest    No gaps allowed within the longer sequence
    --nomismatches       No mismatches allowed (cannot be used with --nogaps..)

 DETAILS:
  * For help choosing scoring, see docs/scoring.md.
  * Gap (of length N) penalty is: (open+N*extend)
  * To do alignment without affine gap penalty, set '--gapopen 0'.
  * Scoring files should be matrices, with entries separated by a single
    character or whitespace. See files in the 'scoring' directory for examples.

  https://github.com/DanielTillett/nucleics-align  (compiled: <date>)
```

</details>

<details>
<summary><code>smith_waterman</code></summary>

```text
usage: ./bin/smith_waterman [OPTIONS] [seq1 seq2]
  Smith-Waterman optimal local alignment (maximises score).
  Takes a pair of sequences on the command line, or can read from a
  file and from sequence piped in.  Can read gzip files, FASTA and FASTQ.

  OPTIONS:
    --file <file>        Sequence file reading with gzip support - read two
                         sequences at a time and align them
    --files <f1> <f2>    Read one sequence from each file to align at one time
    --stdin              Read pairs from STDIN one at a time, interactively
                         (for a batch, use '--file -')

    --case_sensitive     Use case sensitive character comparison [default: off]

    --match <score>      [default: 2]
    --mismatch <score>   [default: -2]
    --gapopen <score>    [default: -2]
    --gapextend <score>  [default: -1]

    --scoring <PAM30|PAM70|BLOSUM80|BLOSUM62|DNA_HYBRIDIZATION>
    --substitution_matrix <file>  see details for formatting
    --substitution_pairs <file>   see details for formatting

    --wildcard <w> <s>   Character <w> matches all characters with score <s>

    --threads <n>        Threads to use, within an alignment and for aligning
                         pairs from a file at once [default: half the CPUs]

    --minscore <score>   Minimum required score
                         [default: match * MAX(0.2 * length, 2)]
    --maxhits <hits>     Maximum number of results per alignment
                         [default: no limit]
    --fastlocal          Opt-in scan + BiWFA/linear sub-rectangle traceback
                         for single-hit runs (use with --maxhits 1; exact
                         optimal score, may pick another equal-scoring hit)

    --context <n>        Print <n> bases of context
    --printseq           Print sequences before local alignments
    --printmatrices      Print dynamic programming matrices
    --printfasta         Print fasta header lines
    --pretty             Print with a descriptor line
    --colour             Print with colour

  Experimental Options:
    --nogapsin1          No gaps allowed within the first sequence
    --nogapsin2          No gaps allowed within the second sequence
    --nogaps             No gaps allowed in either sequence
    --nogapsinlongest    No gaps allowed within the longer sequence
    --nomismatches       No mismatches allowed

 DETAILS:
  * For help choosing scoring, see docs/scoring.md.
  * Gap (of length N) penalty is: (open+N*extend)
  * To do alignment without affine gap penalty, set '--gapopen 0'.
  * Scoring files should be matrices, with entries separated by a single
    character or whitespace. See files in the 'scoring' directory for examples.

  https://github.com/DanielTillett/nucleics-align  (compiled: <date>)
```

</details>

<details>
<summary><code>lcs</code></summary>

```text
./bin/lcs [options] <sequence>
  Print substrings in decreasing order of length
```

</details>
