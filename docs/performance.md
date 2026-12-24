# Performance

[Documentation index](README.md)

The point of forking `seq-align` was to make exact affine-gap alignment fast enough that you do not have to reach for a heuristic tool just to align two 50 kb or 1 Mb sequences. Every default optimisation here produces the same score and alignment as the original code (see [CHANGELOG.md](../CHANGELOG.md) for the few intentional bug fixes).

## How a global alignment is dispatched

When you run `needleman_wunsch`, the CLI dispatches a pair in this order (`src/cli/nw_cmdline.c`, `src/lib/hirschberg.c`, `src/lib/needleman_wunsch.c`):

```mermaid
flowchart TD
    A[Pair of sequences] --> S0{"--scoreonly?"}
    S0 -- yes --> HS0{"hirschberg_score_checked()"}
    HS0 -- ALN_ERR_UNSUPPORTED --> NW
    HS0 -- other error --> ERR["nw_error() (exit non-zero)"]
    HS0 -- ok --> MY{"Unit cost (0/-1/0/-1)?"}
    MY -- yes --> MYR["Ukkonen-banded Myers (64 cells/word)<br/>(MT striped fallback if divergent)"] --> DONE[Output]
    MY -- no --> WS{"Budgeted WFA<br/>score finishes?"}
    WS -- yes --> DONE
    WS -- no --> HB{"Banded SIMD pass<br/>pays?"}
    HB -- yes --> DONE
    HB -- no --> FULLS["Full striped or scalar linear pass"] --> DONE

    S0 -- no --> L0{"--linear?"}
    L0 -- yes --> L1["hirschberg_align_checked()"]
    L1 -- ok --> DONE
    L1 -- error --> ERR["nw_error() (exit non-zero)"]

    L0 -- no --> NW["needleman_wunsch_align_checked()"]
    NW --> CUT{"Certified interior<br/>waypoint cuts?"}
    CUT -- yes --> SEGS["Split into exact segments<br/>(small <= 64x64 scalar; rest DP/WFA/linear)"] --> DONE
    CUT -- no --> W0{"--wfa?"}
    W0 -- yes --> WA["Wavefront alignment (WFA)<br/>within cell budget"]
    WA -- finished --> DONE
    WA -- "unsupported / over budget" --> LA
    W0 -- no --> LA{"len >= --linearabove?"}
    LA -- yes --> LAH["hirschberg_align_checked()"]
    LAH -- ok --> DONE
    LAH -- "unsupported / error" --> C
    LA -- no --> C{Options handled by<br/>striped fill?}
    C -- no --> S[Scalar fill of 3 score matrices] --> T[Traceback]
    C -- yes --> W["Exact score from WFA (budgeted),<br/>or high guess from 12-mer matches"]
    W --> D{Does a band pay?}
    D -- yes --> E["Banded traceback-byte fill in strips<br/>(peeled-edge 8/16-bit diff; A*PA2 + A*PA seeds)"]
    D -- no --> F["Whole traceback-byte fill<br/>(difference-encoded 8/16-bit lanes)"]
    E --> G{"Band fits in min(RAM/4, 256 MiB)?"}
    G -- yes --> T
    G -- no --> K["Keep 1 strip at a time;<br/>refill strips during traceback"] --> T
    F --> T
    S -. "TOO_LONG / NOMEM<br/>with --linearfallback" .-> LFB["hirschberg_align_checked()"] --> DONE
    E -. "TOO_LONG / NOMEM<br/>with --linearfallback" .-> LFB
    F -. "TOO_LONG / NOMEM<br/>with --linearfallback" .-> LFB
    T --> DONE
```

<p align="center">
  <img src="figures/dp-banding-strips.svg" width="760" alt="Full DP matrix vs exact banding in strips vs linear space Hirschberg vs wavefront alignment">
</p>

## Benchmarks on Linux (`pop-os`, AMD Ryzen 7 5700G, commit `7fcfa91`)

Measured on an 8-core / 16-thread desktop (AMD Ryzen 7 5700G, 62 GiB RAM, Pop!_OS 24.04 Linux, GCC 13.3.0, default `make` build at `-O3`, default 8 threads, default DNA scoring `+1 / -2 / -4 / -1`, commit `7fcfa91`, archived in [`benchmarks/results/pop-os-7fcfa91-journal.txt`](../benchmarks/results/pop-os-7fcfa91-journal.txt) alongside [`pop-os-7fcfa91.txt`](../benchmarks/results/pop-os-7fcfa91.txt) and [`pop-os-7fcfa91-extra.txt`](../benchmarks/results/pop-os-7fcfa91-extra.txt)). Standard pairs (`5 kb – 50 kb`) are min wall / median RSS of 3 runs; large pairs (`100 kb – 1 Mb`) are 1 run each, timed with millisecond precision (`time.perf_counter()` and GNU `time -v` in binary MiB). **Bold** marks the fastest global mode that returns a full alignment (excluding `--scoreonly` and `local --maxhits 1`).

<p align="center">
  <img src="figures/perf-pop-os.svg" width="760" alt="Global alignment wall time on pop-os (Ryzen 7 5700G) from 5 kb to 1 Mb">
</p>

### Standard lengths (5 kb – 50 kb, min of 3)

| Length | Div | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) | `local --maxhits 1` (wall / MiB) |
|---|---|---:|---:|---:|---:|---:|
| 5 kb | 1% | 2.6 ms / 3 MiB | **2.4 ms** / 2 MiB | 2.5 ms / 2 MiB | 2.2 ms / 2 MiB | 4.9 ms / 3 MiB |
| 5 kb | 10% | 11.0 ms / 9 MiB | 19.0 ms / 9 MiB | **6.0 ms** / 3 MiB | 5.2 ms / 3 MiB | 22.5 ms / 31 MiB |
| 5 kb | rand | 14.1 ms / 25 MiB | 21.9 ms / 26 MiB | **7.9 ms** / 3 MiB | 6.7 ms / 3 MiB | 30.7 ms / 31 MiB |
| 20 kb | 1% | 4.2 ms / 3 MiB | **3.9 ms** / 3 MiB | 4.4 ms / 3 MiB | 3.4 ms / 3 MiB | 29.2 ms / 5 MiB |
| 20 kb | 10% | 44.0 ms / 96 MiB | 73.2 ms / 97 MiB | **19.2 ms** / 5 MiB | 14.7 ms / 4 MiB | 59.7 ms / 14 MiB |
| 20 kb | rand | 66.9 ms / 387 MiB | 94.3 ms / 387 MiB | **24.0 ms** / 6 MiB | 18.7 ms / 5 MiB | 97.0 ms / 15 MiB |
| 50 kb | 1% | 7.8 ms / 4 MiB | **7.1 ms** / 4 MiB | 7.9 ms / 4 MiB | 5.5 ms / 4 MiB | 60.7 ms / 8 MiB |
| 50 kb | 10% | 134.6 ms / 27 MiB *(strips)* | 199.4 ms / 27 MiB | **58.4 ms** / 10 MiB | 41.3 ms / 7 MiB | 323.8 ms / 47 MiB |
| 50 kb | rand | 343.8 ms / 2,403 MiB | 409.3 ms / 2,404 MiB | **93.1 ms** / 10 MiB | 66.8 ms / 8 MiB | 489.2 ms / 47 MiB |

### Large lengths (100 kb – 1 Mb, 1 run)

| Length | Div | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) | `WFA2 BiWFA` (1T) |
|---|---|---:|---:|---:|---:|---:|
| 100 kb | 0.1% | 9.3 ms / 7 MiB | **8.4 ms** / 7 MiB | 8.5 ms / 7 MiB | 8.6 ms / 6 MiB | 4.6 ms / 5 MiB |
| 100 kb | 1% | 14.3 ms / 7 MiB | **12.5 ms** / 7 MiB | 15.4 ms / 7 MiB | 9.6 ms / 6 MiB | 55.4 ms / 8 MiB |
| 100 kb | 5% | 163.9 ms / 70 MiB *(strips)* | 269.2 ms / 70 MiB | **77.4 ms** / 7 MiB | 59.7 ms / 7 MiB | *(not run)* |
| 300 kb | 0.1% | **28.3 ms** / 19 MiB | 28.6 ms / 19 MiB | **28.3 ms** / 19 MiB | 25.3 ms / 19 MiB | 12.4 ms / 7 MiB |
| 300 kb | 1% | 45.1 ms / 19 MiB | **43.2 ms** / 19 MiB | 49.6 ms / 19 MiB | 31.4 ms / 19 MiB | 373.8 ms / 16 MiB |
| 300 kb | 5% | 1,150.0 ms / 91 MiB *(strips)* | 1,531.2 ms / 91 MiB | **728.2 ms** / 35 MiB | 417.0 ms / 21 MiB | *(not run)* |
| 1 Mb | 0.1% | 92.1 ms / 38 MiB | 88.9 ms / 38 MiB | **86.7 ms** / 38 MiB | 75.5 ms / 38 MiB | 76.7 ms / 16 MiB |
| 1 Mb | 1% | 146.0 ms / 37 MiB | **125.8 ms** / 38 MiB | 168.8 ms / 38 MiB | 89.1 ms / 38 MiB | 3,961.6 ms / 45 MiB |
| 1 Mb | 5% | *(not run)* | *(not run)* | **29,828.0 ms** / 133 MiB | 23,559.9 ms / 91 MiB | *(not run)* |

With certified interior waypoint cuts (`alignment_cuts.c`), **all three global modes align 1 Mb at 1% divergence in 126–169 ms and 37–38 MiB** (`--wfa` **125.8 ms**, `full` **146.0 ms** with byte-identical canonical Gotoh traceback, and `--linear` **168.8 ms**), which is **23.5–31.5× faster than single-threaded `WFA2 BiWFA` (`3,961.6 ms`)**. At 0.1% divergence, all three modes finish 1 Mb in **87–92 ms / 38 MiB**. At 100–300 kb 0.1%, unbudgeted `WFA2 BiWFA` finishes in 4.6–12.4 ms because it skips the linear-time seed-index pass.

For divergent and unrelated pairs where cuts do not certify, parallel recursive Hirschberg (`--linear`) leads at 5–50 kb 10%/rand and 100–300 kb 5% while keeping peak RAM at **3–133 MiB** even at 1 Mb and 5% divergence. Under the **256 MiB band checkpointing cap** and certified column-window strip replay, `full` uses strip-kept bands at 50 kb 10% (**134.6 ms / 27 MiB**), 100 kb 5% (**163.9 ms / 70 MiB**), and 300 kb 5% (**1,150.0 ms / 91 MiB**) while preserving fixed canonical Gotoh tie-breaking.

### Real genomes and proteins (`pop-os`, 8 threads, commit `7fcfa91`)

| Real Pair | Lengths | Identity | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) |
|---|---|---:|---:|---:|---:|---:|
| Human vs Neanderthal mtDNA | 16.6 / 16.6 kb | 98.72% | 3.90 ms / 3.2 MiB | **3.57 ms** / 3.2 MiB | 3.90 ms / 3.3 MiB | 3.29 ms / 3.2 MiB |
| Human vs Chimp mtDNA | 16.6 / 16.6 kb | 85.19% | 49.57 ms / 268.8 MiB | 73.31 ms / 269.0 MiB | **19.36 ms** / 5.1 MiB | 15.95 ms / 4.3 MiB |
| SARS-CoV-2 Wuhan vs Omicron | 29.9 / 29.7 kb | 99.03% | 3.75 ms / 3.3 MiB | 4.04 ms / 3.4 MiB | **3.72 ms** / 3.3 MiB | 3.61 ms / 3.4 MiB |
| SARS-CoV-2 vs SARS-CoV-1 | 29.9 / 29.8 kb | 79.54% | 74.61 ms / 19.7 MiB | 120.31 ms / 20.0 MiB | **35.02 ms** / 6.9 MiB | 25.55 ms / 5.0 MiB |
| Mpox Ref vs 2022 isolate | 197.2 / 197.2 kb | 99.92% | 17.91 ms / 10.9 MiB | **17.60 ms** / 10.9 MiB | 18.07 ms / 10.9 MiB | 15.17 ms / 10.9 MiB |
| *M. genitalium* G37 vs M2288 | 580.1 / 579.6 kb | 99.09% | 213.58 ms / 59.8 MiB | 206.32 ms / 59.9 MiB | **134.91 ms** / 35.7 MiB | 101.15 ms / 35.8 MiB |
| Human vs Mouse BRCA1 (BLOSUM62) | 1,863 / 1,812 aa | 55.76% | 5.70 ms / 6.7 MiB | **5.63 ms** / 7.0 MiB | 5.86 ms / 2.7 MiB | 3.62 ms / 2.5 MiB |

## Algorithmic speed-ups in `7fcfa91` (vs v2.2.0, `pop-os`)

Direct comparison of archived v2.2.0 (`pop-os-v2.2.0*.txt`) and commit `7fcfa91` (`pop-os-7fcfa91*.txt`) on AMD Ryzen 7 5700G (default portable `make`, GCC 13.3.0 `-O3`), measuring the combined effect of parallel recursive Hirschberg divide-and-conquer, single-pass fused difference-encoded SIMD kernels, and certified column-window strip replay:

| Workload | Mode | v2.2.0 (wall / RSS) | `7fcfa91` (wall / RSS) | Improvement |
|---|---|---:|---:|---:|
| 50 kb 10% (5-seed med, 8T) | `--linear` | 136.9 ms / 6.2 MiB | **57.65 ms / 9.3 MiB** | **2.37× faster** |
| 20 kb 10% (5-seed med, 8T) | `--linear` | 45.0 ms / 3.9 MiB | **19.67 ms / 5.3 MiB** | **2.29× faster** |
| 20 kb rand (5-seed med, 8T) | `--linear` | 53.6 ms / 4.3 MiB | **24.61 ms / 5.5 MiB** | **2.18× faster** |
| SARS-CoV-2 vs SARS-CoV-1 (8T) | `--linear` | 76.14 ms / 4.9 MiB | **35.02 ms / 6.9 MiB** | **2.17× faster** |
| Human vs Chimp mtDNA (8T) | `local1` | 96.87 ms / 17.9 MiB | **45.04 ms / 11.7 MiB** | **2.15× faster**, 1.5× less RAM |
| 100 kb 5% (8T) | `--linear` | 164.4 ms / 6 MiB | **77.4 ms / 7 MiB** | **2.12× faster** |
| 50 kb rand (5-seed med, 8T) | `--linear` | 191.0 ms / 7.4 MiB | **92.40 ms / 10.1 MiB** | **2.07× faster** |
| 300 kb 5% (8T) | `--linear` | 1,407.9 ms / 22 MiB | **728.2 ms / 35 MiB** | **1.93× faster** |
| 20 kb 10% local (5-seed med, 8T) | `sw --maxhits 1` | 117.1 ms / 22.8 MiB | **63.27 ms / 14.1 MiB** | **1.85× faster**, 1.6× less RAM |
| 50 kb 10% local (8T) | `sw --maxhits 1` | 577.4 ms / 83 MiB | **323.8 ms / 47 MiB** | **1.78× faster**, 1.8× less RAM |
| 50 kb rand (5-seed med, 1T) | `--linear` | 566.7 ms / 6.4 MiB | **333.97 ms / 6.5 MiB** | **1.70× faster** |
| 50 kb 10% (5-seed med, 1T) | `default` | 329.7 ms / 26.3 MiB | **195.52 ms / 26.7 MiB** | **1.69× faster** |
| 580 kb *M. genitalium* (8T) | `--linear` | 226.79 ms / 35.7 MiB | **134.91 ms / 35.7 MiB** | **1.68× faster** |
| 300 kb 5% (8T) | `full` | 1,667.2 ms / 132 MiB | **1,150.0 ms / 91 MiB** | **1.45× faster**, 1.5× less RAM |
| 1 Mb 5% (8T) | `--linear` | 42,181.7 ms / 97 MiB | **29,828.0 ms / 133 MiB** | **1.41× faster** |

## Algorithmic speed-ups in v2.2.0 (vs v2.1.0, `pop-os`)

Direct comparison of archived v2.1.0 (`pop-os-935cb0d*.txt`) and v2.2.0 (`pop-os-v2.2.0*.txt`) on AMD Ryzen 7 5700G (default portable `make`, GCC 13.3.0 `-O3`):

| Workload | Mode | v2.1.0 (wall / RSS) | v2.2.0 (wall / RSS) | Improvement |
|---|---|---:|---:|---:|
| 50 kb 1% (5-seed med, 1T) | `--wfa` | 41.8 ms / 3.2 MiB | **7.25 ms / 4.0 MiB** | **5.8× faster** |
| 50 kb 1% (5-seed med, 1T) | `default` | 67.4 ms / 22.7 MiB | **8.00 ms / 4.1 MiB** | **8.4× faster**, 5.5× less RAM |
| 50 kb 1% (5-seed med, 1T) | `--linear` | 116.8 ms / 4.3 MiB | **8.33 ms / 4.1 MiB** | **14.0× faster** |
| 50 kb 10% (5-seed med, 1T) | `default` | 498.3 ms / 558.8 MiB | **329.7 ms / 26.3 MiB** | **1.5× faster**, **21.2× less RAM** |
| 100 kb 1% (8T) | `full` | 161.5 ms / 82 MiB | **19.7 ms / 6 MiB** | **8.2× faster**, 13.7× less RAM |
| 100 kb 5% (8T) | `full` | 415.3 ms / 1,141 MiB | **209.7 ms / 69 MiB** | **2.0× faster**, **16.5× less RAM** |
| 300 kb 1% (8T) | `--wfa` | 1,038.5 ms / 728 MiB | **41.6 ms / 19 MiB** | **25.0× faster**, **38.3× less RAM** |
| 1 Mb 0.1% (8T) | `--linear` | 2,169.6 ms / 46 MiB | **93.1 ms / 38 MiB** | **23.3× faster** |
| 1 Mb 1% (8T) | `full` | 3,062.0 ms / 296 MiB | **149.0 ms / 38 MiB** | **20.6× faster**, 7.8× less RAM |
| 1 Mb 1% (8T) | `--wfa` | 3,814.6 ms / 297 MiB | **127.8 ms / 37 MiB** | **29.8× faster**, 8.0× less RAM |
| 580 kb *M. genitalium* (8T) | `full` | 1,680.6 ms / 3,234 MiB | **226.2 ms / 59.8 MiB** | **7.4× faster**, **54.1× less RAM** |
| 100 kb 10% ONT (Apple M5 Pro, 1T) | `--linear` | 1,637.5 ms | **975.0 ms** | **1.68× faster** (`HB_VL8=32` NEON) |

## Waypoint-protocol long-read & tandem-repeat benchmarks (`0 / -4 / -6 / -2`)

Because the Waypoint aligner's own source code and replay scripts are not publicly released (its public Zenodo record `10.5281/zenodo.25363292` and `Nth-Research-Collective/research/projects/waypoint` repository publish only the PDF and metadata), we constructed a 34-pair Waypoint-protocol single-affine benchmark (`match=0, mismatch=-4, gap_open=-6, gap_extend=-2`, 3 interleaved single-threaded repetitions per pair, exact optimal score verified on all 34 pairs) comparing Nucleics Align **v2.1.0**, **v2.2.0**, and **`WFA2 BiWFA` (`cf3eb92`, built at `-O3 -march=native`)** across three architectures:
- **`pop-os`** (AMD Ryzen 7 5700G, portable AVX2 `make`, [`pop-os-v2.2.0-waypoint.txt`](../benchmarks/results/pop-os-v2.2.0-waypoint.txt))
- **WSL2** (AMD Ryzen AI Max+ 395, `NATIVE=1` AVX-512, [`wsl-ryzen395-v2.2.0-waypoint.txt`](../benchmarks/results/wsl-ryzen395-v2.2.0-waypoint.txt))
- **`mac`** (Apple M5 Pro, `NATIVE=1` ARM64 NEON, [`mac-m5pro-v2.2.0-waypoint.txt`](../benchmarks/results/mac-m5pro-v2.2.0-waypoint.txt))

Representative single-threaded medians (ms; **bold** marks the fastest 1T exact aligner):

| Bucket / Case | `pop-os` (AVX2): BiWFA / v2.1 / **v2.2** | Ryzen 395 (AVX-512): BiWFA / v2.1 / **v2.2** | Apple M5 Pro (NEON): BiWFA / v2.1 / **v2.2** |
|---|---:|---:|---:|
| `OrigHiFi` 20k 1.0% | **0.90** / 1.19 / 1.05 | 0.74 / 1.78 / **0.60** | **0.54** / 0.66 / 0.89 |
| `ExtRevio` 30k 2.0% | 5.85 / 13.19 / **3.26** | 5.12 / 20.07 / **2.12** | 3.26 / 6.87 / **1.49** |
| `CompHiFi` 100k 1.0% | 8.62 / 26.36 / **6.88** | 7.54 / 34.70 / **4.05** | 4.83 / 13.95 / **3.09** |
| `CompHiFi` 500k 0.5% | 66.11 / 198.8 / **27.82** | 53.71 / 290.8 / **21.37** | 40.04 / 116.0 / **12.91** |
| `SynthLng` 80k 3% | 31.15 / 378.9 / **9.62** | 27.15 / 577.7 / **6.42** | 19.50 / 250.5 / **4.64** |
| `SynthLng` 100k 5% | 22.03 / 792.8 / **11.96** | 19.16 / 1,490 / **10.53** | 14.26 / 466.9 / **6.29** |
| `ONTlong` 25k 7% | 10.79 / 83.44 / **6.08** | 9.78 / 114.7 / **4.40** | 6.93 / 50.87 / **3.15** |
| `ONTlong` 100k 10% | **56.20** / 934.8 / 940.9 *(8T: 326)* | **46.80** / 784.0 / 585.4 *(MT: 335)* | **33.86** / 850.2 / 747.2 *(MT: 214)* |
| `Tandem` 100k p=7 2% | 35.53 / 95.89 / **15.13** | 30.91 / 69.00 / **11.47** | 22.92 / 64.02 / **8.71** |
| `Tandem` 100k p=7 5% | 97.51 / 569.0 / **52.07** | 108.07 / 369.7 / **52.68** | 65.18 / 545.5 / **33.14** |
| **Pooled 30-pair 1T median vs BiWFA** | **1.11× faster** | **1.61× faster** | 0.87× |

Key takeaways from the Waypoint-protocol suite:
- **HiFi, Revio, Composite HiFi (50–500 kb), and 3–5% synthetic long reads:** v2.2.0 (`--wfa`, `default`, and `--linear`) outperforms `-O3 -march=native` `WFA2 BiWFA` single-threaded across all three architectures by **1.25–4.23×** (and speeds up over v2.1.0 by **70–236×** on 250–500 kb Composite HiFi `AUTO_1T` / `LIN_1T`).
- **Tandem repeat islands (1/3 middle repeat, period 7, 60–100 kb):** certified cuts anchor cleanly in the flanking unique regions and isolate the repeat island as a single bounded segment, beating `WFA2 BiWFA` by **1.97–2.69×** on 100 kb tandem repeats (2% and 5%) and speeding up over v2.1.0 by up to **21.5×**.
- **High-divergence 35–100 kb ONT (8–10% + 500 bp SV):** when divergence is too dense for unique 19–15-mer cuts to certify and exceeds the default `--wfabudget`, Nucleics Align falls back to banded DP / Hirschberg (`--linear`), where unbudgeted `WFA2 BiWFA` stays ahead single-threaded (while on ARM64 NEON, `HB_VL8=32` cuts v2.2.0 `--linear` time by **1.62–1.68×** vs v2.1.0).

## Comparison with other exact aligners (`pop-os`, commit `7fcfa91`)

Five-seed median wall time and peak RSS on AMD Ryzen 7 5700G (`pop-os`, GCC 13.3.0 `-O3`, default DNA scoring `+1 / -2 / -4 / -1`; every tool is programmatically asserted to return the identical optimal score; archived in [`pop-os-7fcfa91.txt`](../benchmarks/results/pop-os-7fcfa91.txt) and [`pop-os-7fcfa91-extra.txt`](../benchmarks/results/pop-os-7fcfa91-extra.txt)).

### Global alignment, 20 kb (5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| seq-align (original, 1T) | 10,945.7 ms | 11,091.5 ms | 12,026.6 ms | 4,577 – 4,586 MiB |
| Nucleics Align `--wfa` (1T) | **4.18 ms** | 112.4 ms | 130.3 ms | **3.4** / 94.5 / 386.1 MiB |
| Nucleics Align default (1T) | 4.63 ms | 84.3 ms | 101.0 ms | **3.3** / 94.4 / 386.2 MiB |
| Nucleics Align default (8T) | 4.41 ms | 44.2 ms | 68.4 ms | **3.4** / 94.4 / 387.2 MiB |
| Nucleics Align `--linear` (1T) | 4.37 ms | 64.9 ms | 80.1 ms | **3.2 / 3.7 / 4.1 MiB** |
| Nucleics Align `--linear` (8T) | 4.39 ms | **19.67 ms** | **24.61 ms** | **3.3 / 5.3 / 5.5 MiB** |
| `WFA2 BiWFA` (1T) | 6.39 ms | 155.1 ms | 1,635.7 ms | 4.0 / 9.7 / 24.0 MiB |
| `WFA2` high-mem (1T) | 18.52 ms | 876.9 ms | 9,527.4 ms | 29.0 / 1,491 / 17,029 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 424.9 ms | 417.0 ms | 421.2 ms | 523 MiB |
| `ksw2` (enclosing band, 1T) | 16.94 ms | — | — | 16.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 930.0 ms | 938.8 ms | 940.4 ms | 1,528 MiB |

### Global alignment, 50 kb (5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| Nucleics Align `--wfa` (1T) | **7.24 ms** | 262.0 ms | 601.9 ms | **4.4** / 26.8 / 2,392 MiB |
| Nucleics Align default (1T) | 8.00 ms | 195.5 ms | 533.8 ms | **4.4 / 26.7** / 2,392 MiB |
| Nucleics Align default (8T) | 7.73 ms | 131.0 ms | 343.7 ms | **4.3 / 26.8** / 2,403 MiB |
| Nucleics Align `--linear` (1T) | 8.08 ms | 281.8 ms | 334.0 ms | **4.4 / 5.4 / 6.5 MiB** |
| Nucleics Align `--linear` (8T) | 8.25 ms | **57.65 ms** | **92.40 ms** | **4.4 / 9.3 / 10.1 MiB** |
| `WFA2 BiWFA` (1T) | 18.52 ms | 855.5 ms | 9,938.6 ms | 5.5 / 18.5 / 44.4 MiB |
| `WFA2` high-mem (1T) | 70.78 ms | 5,072.7 ms | *(OOM)* | 121 / 9,225 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,359.1 ms | 2,353.0 ms | 2,349.1 ms | 2,760 – 2,762 MiB |
| `ksw2` (enclosing band, 1T) | 83.35 ms | — | — | 89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 5,586.6 ms | 5,612.1 ms | 5,672.1 ms | 9,535 – 9,541 MiB |

### Best local hit, 20 kb (`smith_waterman --maxhits 1`, `+2/-2/-2/-1`, 5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| Nucleics Align (1T) | 41.90 ms | 215.1 ms | 485.0 ms | 4.5 / 13.2 / 13.4 MiB |
| Nucleics Align (8T) | 27.66 ms | **63.27 ms** | **99.04 ms** | 4.5 / 14.1 / 14.5 MiB |
| Nucleics Align `--fastlocal` (8T) | **18.47 ms** | 122.6 ms | 99.24 ms | **3.3 / 6.0 / 6.7 MiB** |
| `SSW` (1T) | 2,176.9 ms *(sat. 32,767)* | 125.6 ms | 523.6 ms | 884.6 / 7.8 / 95.6 MiB |
| `parasail` (sw32 AVX2, 1T) | 1,394.8 ms | 1,056.7 ms | 1,000.3 ms | 1,528 MiB |

### Unit-cost edit distance (`--scoreonly` vs `edlib v1.2.7`, 1T, 5-seed median)

| Tool | 20 kb 1% | 20 kb 10% | 20 kb rand | 50 kb 1% | 50 kb 10% | 50 kb rand |
|---|---:|---:|---:|---:|---:|---:|
| Nucleics Align `--scoreonly` (1T) | 3.46 ms | 8.22 ms | 27.85 ms | **5.03 ms** | 23.91 ms | 140.26 ms |
| `edlib` v1.2.7 (1T) | **3.43 ms** | **6.17 ms** | **18.02 ms** | 5.76 ms | **18.30 ms** | **72.54 ms** |

### Other workloads (proteins, long indels, and batching)

- **Real BLOSUM62 proteins (`pop-os`, 390–3,066 aa):** CLI `full` and `--linear` run in **2.2–10.8 ms** (1T) and **2.3–6.9 ms** (8T `--linear`, 2.4–2.7 MiB RSS, 3.0–7.2× less CLI RAM than `parasail` on the four larger proteins). Warm in-process `parasail scan` remains 2.3–4.9× faster than in-process `na_full_1t` (0.063–2.75 ms vs 0.309–7.52 ms), whereas `na_full_1t` is 1.3–3.0× faster than `parasail striped`.
- **Long-indel and unequal-length DNA (`pop-os`, 20 kb vs ~18.5 kb, 50–200 bp block indels):** `--wfa` (1T) **14.02 ms** (3.8 MiB), `--linear` (8T) **14.59 ms** (3.3 MiB), `full` (1T) **18.02 ms** (7.8 MiB) vs `WFA2 BiWFA` **33.50 ms** (6.9 MiB), `ksw2` **394.8 ms** (496 MiB), and `parasail scan32` **879.7 ms** (1,451 MiB).
- **Batch threading (3,000 DNA pairs, 0.2–2 kb, Ryzen AI Max+ 395):** `4.93 s → 0.50 s` (`needleman_wunsch`), `7.48 s → 0.69 s` (`--linear`), `2.54 s → 0.31 s` (`--scoreonly`), and `5.05 s → 0.63 s` (`smith_waterman --maxhits 1`), with byte-identical output.

Measured on AMD Ryzen AI Max+ 395 (16c/32t, WSL2 Ubuntu, GCC 15.2, default portable `make` `-O3` build, `benchmarks/gen_pairs.py` seed 11, best of 3 runs) comparing v2.0.0 against v2.1.0 (peeled-edge 8/16-bit banded NW & Hirschberg, vectorised/bidirectional WFA `--scoreonly`, certified exact banded Smith-Waterman, banded Myers split rows, $O(n)$ radix seed indexing, and reusable worker pools):

| Pair | Mode | v2.0.0 | v2.1.0 | Speedup |
|---|---|---:|---:|---:|
| 20 kb 1% | `sw --maxhits 1` | 135.2 ms | 36.0 ms | **3.8x** |
| 50 kb 1% | `sw --maxhits 1` | 579.7 ms | 99.5 ms | **5.8x** |
| 50 kb 10% | `full` | 1,308.4 ms | 128.3 ms | **10.2x** |
| 50 kb 10% | `full (1t)` | 1,654.8 ms | 357.3 ms | **4.6x** |
| 50 kb 10% | `--linear` | 237.5 ms | 126.2 ms | **1.9x** |
| 100 kb 0.1% | `--scoreonly` | 35.4 ms | 6.8 ms | **5.2x** |
| 100 kb 1% | `sw --maxhits 1` | 1,559.4 ms | 184.7 ms | **8.4x** |
| 100 kb 1% | `sw --fastlocal` | 1,054.9 ms | 165.7 ms | **6.4x** |
| 300 kb 0.1% | `--scoreonly` | 141.9 ms | 11.2 ms | **12.7x** |
| 300 kb 1% | `full` | 1,114.0 ms | 449.6 ms | **2.5x** |
| 300 kb 1% | `--linear` | 1,342.3 ms | 653.8 ms | **2.1x** |
| 50 kb 1% unit | `--linear` | 87.1 ms | 24.1 ms | **3.6x** |

## Where the speed comes from

Listed roughly in order of impact:

1. **One traceback byte per cell (12x less RAM):** Instead of storing three 4-byte score matrices, compact mode packs the three 2-bit predecessor directions into one byte per cell, avoiding gigabytes of page faults.
2. **Striped SIMD fills (Farrar 2007) and prefix-scan lazy F:** Implemented with portable GCC/clang vector extensions (AVX2, SSE4.1, and SSE2 multi-versioned on x86-64 Linux; AVX-512 with `NATIVE=1`; NEON on Arm64). Precomputing inter-lane carries with a single scan reduces lazy-F sweeps along bands from ~8 per row to 1.
3. **Single-pass fused 8- and 16-bit narrow / difference-encoded lanes:** Smith-Waterman starts in 8-bit lanes (4x width) and widens to 16- or 32-bit only if scores exceed the lane range. Needleman-Wunsch full fills, peeled-edge banded strips (`alignment_diff.inc`), and 8-bit Hirschberg passes (`hb_block_pass_diff8()`) store differences from the cell above (Suzuki & Kasahara 2018), keeping values in 8 bits for DNA and 16 bits for BLOSUM62 at any sequence length. Both difference-encoded kernels shorten the loop-carried horizontal-gap dependency chain and fuse the forward DP sweep with the vertical-difference and traceback updates into a single pass over `k = 1..seg-1`, removing intermediate scratch arrays and halving per-row L1 memory traffic.
4. **Certified interior waypoint cuts (`alignment_cuts.c`):** Before matrix, linear-space, or wavefront global DP on similar pairs, an exact open-addressing $k$-mer hash map, a strictly monotone unique-anchor chain, a narrow banded Gotoh pilot, and a disjoint-$k$-mer directional residual potential certificate prove interior match cut points that every optimal path must cross (`> 0` strict margin for canonical `AUTO` traceback so Gotoh tie-breaking stays byte-identical; `>= 0` for `--wfa`, `--linear`, and `--scoreonly`). Small segments (`<= 64 × 64`) resolve in a stack-allocated scalar canonical kernel, reducing 1 Mb 1% global alignment from 3.1–4.0 s to 126–169 ms in 37–38 MiB RAM.
5. **Exact banding, 256 MiB checkpoint cap, certified strip-replay windows, WFA sizing, and A\*PA seed narrowing:** Before filling a global matrix, a vectorised/bidirectional budgeted WFA score pass (or 12-mer sample guess) estimates the band width. Each strip is narrowed using the exact upper bound from the row above and tightened by seeds indexed via an $O(n)$ 11-bit LSD radix sort with repeat cutoffs and monotonic strip cursors (the gap-chaining seed heuristic of A\*PA), so each strip covers only the diagonals that an optimal path can use. If the band would exceed `min(RAM / 4, 256 MiB)`, only one strip's bytes are kept at a time (forward strips run score-only) and refilled during traceback inside a certified per-column score-bound window (`trace_strips_fill`), skipping unreachable columns while preserving exact canonical tie-breaking.
6. **Bidirectional wavefront alignment (`--wfa`, `--wfabudget`, `--scoreonly`):** On close pairs, trims empty wavefront diagonals, reuses a hoisted forward/reverse ring pool across divide-and-conquer levels, applies tightened termination bounds, uses 32-byte AVX2 or hybrid 8-byte GPR / 16-byte ARM64 NEON match extension, and finds breakpoints in $O(s)$ wavefront memory. Eligible affine `--scoreonly` runs also dispatch directly through budgeted vectorised or bidirectional WFA.
7. **Parallel linear-space global alignment (`--linear`) with row reuse and 32-byte lanes:** Hirschberg / Myers-Miller seeded with certified interior cuts and a budgeted WFA lower bound, running independent left and right recursive subproblems in parallel (`hb_diff_parallel()`) with area-proportional thread budgets, peeled-edge banded passes with A\*PA2 strip narrowing, single-pass fused 8-bit difference-encoded blocks (`HB_VL8 = 32` on both AVX2 and ARM64 NEON) and 16-bit relative blocks, two-level intermediate row reuse, and banded Myers bit-vector split rows for single-threaded unit-cost pairs.
8. **Ukkonen-banded Myers' bit-vector edit distance:** Under unit costs (`0 / -1 / 0 / -1`), `--scoreonly` computes 64 cells per CPU word inside an exponential Ukkonen diagonal band (5.03 vs 5.76 ms against `edlib` at 50 kb 1% on `pop-os`).
9. **Certified exact banded Smith-Waterman, certified-window strip replay, and `--fastlocal`:** On large single-hit searches, a budgeted WFA lower bound certifies an exact diagonal band that preserves the optimal score, canonical end cell, and deterministic canonical traceback; otherwise forward and reverse $O(n)$-memory scans with lane-width hints locate the exact rectangle of the best hit (switching to periodic row checkpoints when it exceeds $2^{28}$ cells) and replay each strip inside a certified per-column score-bound window (`sw_follow_strips()`). Opt-in `--fastlocal` uses banded forward and reverse scans and reconstructs the sub-rectangle with BiWFA or Hirschberg, verified against the exact local score.
10. **Column-block, worker-pool, and batch threading:** Large single alignments split columns across a reusable per-aligner worker pool with 64-byte aligned sync state, lane-width-aware strip thresholds, bounded 512-`pause` spins, and a zero-overhead single-block fast path. File batches align independent pairs in parallel and emit them in exact input order.

To reproduce the `5 kb – 50 kb` Nucleics Align timings (best of 3 with GNU `time` at 10 ms resolution, without `--wfa`), see [`benchmarks/README.md`](../benchmarks/README.md) and [`benchmarks/run.sh`](../benchmarks/run.sh). The `pop-os` `5 kb – 1 Mb` millisecond tables (including `--wfa`) were timed directly on simulated DNA pairs (`seed=11`, substitutions + indels) using Python's `time.perf_counter()` and GNU `time -v`.
