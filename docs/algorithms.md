# Algorithms and references

[Documentation index](README.md)

Nucleics Align starts from Isaac Turner's scalar Needleman-Wunsch and Smith-Waterman aligners in [seq-align](https://github.com/noporpoise/seq-align). Every speed-up added on top (striped SIMD, prefix-scan lazy-F, difference-encoded lanes, exact banding, A\*PA2 strip narrowing, linear-space Hirschberg/Myers-Miller, wavefront alignment, and Myers' bit-vector edit distance) was written from scratch in C11 directly from the published papers, with no external alignment libraries wrapped. If you use Nucleics Align in a paper, please cite [`CITATION.cff`](../CITATION.cff) along with the original papers for the methods you rely on.

<p align="center">
  <img src="figures/dp-banding-strips.svg" width="760" alt="Four ways Nucleics Align reduces DP work and memory: full matrix, exact banding in strips, linear space Hirschberg, and wavefront alignment">
</p>

## The core dynamic programming

| Method | Role in Nucleics Align | Reference |
|---|---|---|
| Global alignment | End-to-end optimal alignment | Needleman & Wunsch 1970, *J Mol Biol* 48:443–453 ([doi:10.1016/0022-2836(70)90057-4](https://doi.org/10.1016/0022-2836(70)90057-4)) |
| Local alignment | Highest-scoring local regions | Smith & Waterman 1981, *J Mol Biol* 147:195–197 ([doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5)) |
| Affine gaps (three matrices) | Separate `MATCH`, `GAP_A`, `GAP_B` states so gap open and extend are exact | Gotoh 1982, *J Mol Biol* 162:705–708 ([doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836(82)90398-9)); affine traceback subtleties in Altschul & Erickson 1986, *Bull Math Biol* 48:603–616 ([doi:10.1007/BF02462326](https://doi.org/10.1007/BF02462326)) |
| Linear-space alignment | Divide-and-conquer traceback in $O(n)$ memory | Hirschberg 1975, *Commun ACM* 18:341–343 ([doi:10.1145/360825.360861](https://doi.org/10.1145/360825.360861)) |
| Linear space with affine gaps | Extends Hirschberg to Gotoh's affine gap model (`--linear`) | Myers & Miller 1988, *Comput Appl Biosci* 4:11–17 ([doi:10.1093/bioinformatics/4.1.11](https://doi.org/10.1093/bioinformatics/4.1.11)); linear-space local alignment: Huang, Hardison & Miller 1990 ([doi:10.1093/bioinformatics/6.4.373](https://doi.org/10.1093/bioinformatics/6.4.373)) and Huang & Miller 1991 ([doi:10.1016/0196-8858(91)90017-D](https://doi.org/10.1016/0196-8858(91)90017-D)) |

## Exact speed-ups

| Method | Where it is used | Reference |
|---|---|---|
| Striped SIMD layout | Full matrices and linear-space passes | Farrar 2007, *Bioinformatics* 23:156–161 ([doi:10.1093/bioinformatics/btl582](https://doi.org/10.1093/bioinformatics/btl582)) |
| Prefix-scan lazy-F carries | Striped fills (replaces multi-sweep carry loops along bands for the horizontal `GAP_B` dependency) | Khajeh-Saeed et al. 2010, *J Comput Phys* 229:4247–4258 ([doi:10.1016/j.jcp.2010.02.009](https://doi.org/10.1016/j.jcp.2010.02.009)); `parasail` scan kernels: Daily 2016 ([doi:10.1186/s12859-016-0930-z](https://doi.org/10.1186/s12859-016-0930-z)); Block Aligner: Liu & Steinegger 2023 ([doi:10.1093/bioinformatics/btad487](https://doi.org/10.1093/bioinformatics/btad487)) |
| Difference-encoded 8/16-bit lanes | Needleman-Wunsch full and peeled-edge banded traceback-byte fills (`alignment_diff.inc`), plus 8-bit Hirschberg linear-space passes (`hb_block_pass_diff8()`, 32-byte logical lanes on AVX2 and ARM64 NEON) | Suzuki & Kasahara 2018, *BMC Bioinformatics* 19(Suppl 1):45 ([doi:10.1186/s12859-018-2014-8](https://doi.org/10.1186/s12859-018-2014-8)), as in `ksw2` |
| Certified interior waypoint cuts | Exact match-state decomposition (`alignment_cuts.c`) before global matrix, `--linear`, `--wfa`, and `--scoreonly` DP: certifies interior unique-anchor cut points via prefix/suffix gap-chain bounds (strict margin `> 0` preserves byte-identical canonical Gotoh traceback under `AUTO`) | Exact anchor-cut decomposition over Gotoh affine scoring; inspired by waypoint/cut-point exact alignment decomposition |
| Certified global band & computational volumes | Posterior out-of-band certificate ($S_{\text{out}}(b) < L$, Lemma 1), 256 MiB strip-checkpointing memory cap, and horizontal strip pruning in banded NW and Hirschberg passes | Fickett 1984, *Nucleic Acids Res* 12(1 Pt 1):175–179 ([doi:10.1093/nar/12.1Part1.175](https://doi.org/10.1093/nar/12.1Part1.175)); Spouge 1989 ([doi:10.1137/0149094](https://doi.org/10.1137/0149094)); Chao et al. 1992 ([doi:10.1093/bioinformatics/8.5.481](https://doi.org/10.1093/bioinformatics/8.5.481)); A\*PA2: Groot Koerkamp 2024, WABI, *LIPIcs* 312:17 ([doi:10.4230/LIPIcs.WABI.2024.17](https://doi.org/10.4230/LIPIcs.WABI.2024.17)) |
| Wavefront alignment (WFA / BiWFA) | Vectorised/bidirectional score-only (`--scoreonly`, band-width sizing, Hirschberg lower-bound seeding, and SW band certificates) and $O(s)$-space Bidirectional WFA (`--wfa`, `--wfabudget`) with wavefront trimming, GCD normalisation, reusable recursive ring pools, tightened termination, and 32-byte AVX2 / 16-byte ARM64 NEON match extension | Marco-Sola et al. 2021, *Bioinformatics* 37:456–463 ([doi:10.1093/bioinformatics/btaa777](https://doi.org/10.1093/bioinformatics/btaa777)); BiWFA: Marco-Sola et al. 2023, *Bioinformatics* 39:btad074 ([doi:10.1093/bioinformatics/btad074](https://doi.org/10.1093/bioinformatics/btad074)); match-to-penalty conversion from Eizenga & Paten 2022 ([doi:10.1101/2022.01.12.476087](https://doi.org/10.1101/2022.01.12.476087)) |
| Gap-chaining seed heuristic (A\*PA) | Narrowing band strips further with $O(n)$ 11-bit LSD radix indexing, repeat cutoffs, 64-seed suffix minima, Lipschitz sample bounds, and monotonic strip cursors (`alignment_seeds.c`) | Groot Koerkamp & Ivanov 2024, *Bioinformatics* 40:btae032 ([doi:10.1093/bioinformatics/btae032](https://doi.org/10.1093/bioinformatics/btae032)) |
| Certified exact banded Smith-Waterman | Best-hit local alignment (`smith_waterman_rect.c`): a budgeted WFA lower bound $L$ certifies exact diagonal band $[q_t - n, m - q_t]$ ($R = L - s_{\max} - 2P$, $q_t \le q - 1$) preserving optimal score, canonical end cell, and deterministic canonical traceback, and $[q - n, m - q]$ for opt-in `--fastlocal` scans | Exact diagonal lower-bound certificate (Lemmas 2–3 in [paper/manuscript.pdf](../paper/manuscript.pdf)) + Farrar 2007 striped scans |
| Bit-vector edit distance + Ukkonen banding | Unit-cost `--scoreonly` (`alignment_myers_score()`, `alignment_myers_score_banded()`) and banded unit-cost `--linear` split rows (`alignment_myers_row_banded()`) | Myers 1999, *J ACM* 46:395–415 ([doi:10.1145/316542.316550](https://doi.org/10.1145/316542.316550)); Ukkonen 1985, *Inf Control* 64:100–118 ([doi:10.1016/S0019-9958(85)80046-2](https://doi.org/10.1016/S0019-9958(85)80046-2)) |

Full correctness proofs for global banding (Lemma 1), affine seed admissibility (Proposition 1), local band certificates (Lemmas 2–3), and peeled-edge difference-encoded SIMD range safety are in Appendices A–D of [paper/manuscript.pdf](../paper/manuscript.pdf).

`--nogapsinlongest` (forbidding internal gaps in whichever sequence is longer, or the first on a tie) is an addition of this project.

## Ideas still on the list

- Two-piece convex (dual-affine) gap penalties `(q1, e1, q2, e2)` for long structural indels (planned future work).
