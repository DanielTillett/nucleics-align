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

## Benchmarks on Linux (`pop-os`, AMD Ryzen 7 5700G, v2.2.0)

Measured on an 8-core / 16-thread desktop (AMD Ryzen 7 5700G, 62 GiB RAM, Pop!_OS 24.04 Linux, GCC 13.3.0, default `make` build at `-O3`, default 8 threads, default DNA scoring `+1 / -2 / -4 / -1`, v2.2.0 library code, archived in [`benchmarks/results/pop-os-v2.2.0-journal.txt`](../benchmarks/results/pop-os-v2.2.0-journal.txt) alongside [`pop-os-v2.2.0.txt`](../benchmarks/results/pop-os-v2.2.0.txt), [`pop-os-v2.2.0-extra.txt`](../benchmarks/results/pop-os-v2.2.0-extra.txt), and [`pop-os-v2.2.0-waypoint.txt`](../benchmarks/results/pop-os-v2.2.0-waypoint.txt)). Standard pairs (`5 kb – 50 kb`) are min wall / median RSS of 3 runs; large pairs (`100 kb – 1 Mb`) are 1 run each, timed with millisecond precision (`time.perf_counter()` + GNU `time -v` in binary MiB). **Bold** marks the fastest global mode returning a full alignment (excluding `--scoreonly` and `local --maxhits 1`).

<p align="center">
  <img src="figures/perf-pop-os.svg" width="760" alt="Global alignment wall time on pop-os (Ryzen 7 5700G) from 5 kb to 1 Mb">
</p>

### Standard lengths (5 kb – 50 kb, min of 3)

| Length | Div | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) | `local --maxhits 1` (wall / MiB) |
|---|---|---:|---:|---:|---:|---:|
| 5 kb | 1% | 2.6 ms / 2 MiB | **2.2 ms** / 2 MiB | **2.2 ms** / 2 MiB | 2.1 ms / 2 MiB | 5.0 ms / 3 MiB |
| 5 kb | 10% | 11.6 ms / 9 MiB | 18.8 ms / 9 MiB | **9.8 ms** / 3 MiB | 5.4 ms / 3 MiB | 22.4 ms / 31 MiB |
| 5 kb | rand | 15.0 ms / 25 MiB | 23.7 ms / 25 MiB | **12.8 ms** / 3 MiB | 7.2 ms / 3 MiB | 30.6 ms / 31 MiB |
| 20 kb | 1% | 4.3 ms / 3 MiB | **4.1 ms** / 3 MiB | 4.3 ms / 3 MiB | 3.4 ms / 3 MiB | 28.6 ms / 4 MiB |
| 20 kb | 10% | 50.5 ms / 96 MiB | 76.4 ms / 96 MiB | **45.6 ms** / 4 MiB | 14.9 ms / 4 MiB | 116.7 ms / 23 MiB |
| 20 kb | rand | 68.1 ms / 387 MiB | 97.7 ms / 387 MiB | **54.1 ms** / 4 MiB | 20.2 ms / 5 MiB | 145.8 ms / 23 MiB |
| 50 kb | 1% | 8.4 ms / 4 MiB | **8.0 ms** / 4 MiB | 8.9 ms / 4 MiB | 5.8 ms / 4 MiB | 59.0 ms / 8 MiB |
| 50 kb | 10% | 162.4 ms / 26 MiB *(strips)* | 237.0 ms / 26 MiB | **134.6 ms** / 6 MiB | 44.3 ms / 6 MiB | 577.4 ms / 83 MiB |
| 50 kb | rand | 351.8 ms / 2,403 MiB | 425.9 ms / 2,403 MiB | **196.8 ms** / 7 MiB | 83.5 ms / 8 MiB | 685.5 ms / 82 MiB |

### Large lengths (100 kb – 1 Mb, 1 run)

| Length | Div | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) | `WFA2 BiWFA` (1T) |
|---|---|---:|---:|---:|---:|---:|
| 100 kb | 0.1% | **11.3 ms** / 6 MiB | 11.4 ms / 6 MiB | 11.5 ms / 6 MiB | 10.5 ms / 6 MiB | 6.1 ms / 5 MiB |
| 100 kb | 1% | 19.7 ms / 6 MiB | **17.3 ms** / 6 MiB | 21.7 ms / 6 MiB | 13.0 ms / 6 MiB | 74.7 ms / 8 MiB |
| 100 kb | 5% | 209.7 ms / 69 MiB *(strips)* | 306.9 ms / 69 MiB | **164.4 ms** / 6 MiB | 63.8 ms / 6 MiB | *(not run)* |
| 300 kb | 0.1% | 28.5 ms / 19 MiB | 28.0 ms / 19 MiB | **27.0 ms** / 19 MiB | 26.1 ms / 19 MiB | 11.8 ms / 8 MiB |
| 300 kb | 1% | 45.8 ms / 19 MiB | **41.6 ms** / 19 MiB | 49.5 ms / 19 MiB | 30.8 ms / 19 MiB | 375.5 ms / 16 MiB |
| 300 kb | 5% | 1,667.2 ms / 132 MiB *(strips)* | 2,003.5 ms / 133 MiB | **1,407.9 ms** / 22 MiB | 497.1 ms / 21 MiB | *(not run)* |
| 1 Mb | 0.1% | 103.8 ms / 38 MiB | 97.0 ms / 38 MiB | **93.1 ms** / 38 MiB | 78.3 ms / 38 MiB | 79.9 ms / 16 MiB |
| 1 Mb | 1% | 149.0 ms / 38 MiB | **127.8 ms** / 37 MiB | 165.9 ms / 38 MiB | 91.5 ms / 38 MiB | 3,959.9 ms / 45 MiB |
| 1 Mb | 5% | *(not run)* | *(not run)* | **42,181.7 ms** / 97 MiB | 31,647.1 ms / 91 MiB | *(not run)* |

With v2.2.0 certified interior waypoint cuts (`alignment_cuts.c`), **all three global modes align 1 Mb at 1% divergence in 128–166 ms and 37–38 MiB** (`--wfa` **127.8 ms**, `full` **149.0 ms** with byte-identical canonical Gotoh traceback, and `--linear` **165.9 ms**) — **20.6–29.8× faster than v2.1.0** and **23.9–31.0× faster than single-threaded `WFA2 BiWFA` (`3,959.9 ms`)**. At 0.1% divergence, all three modes finish 1 Mb in **93–104 ms / 38 MiB** (at 100–300 kb 0.1%, unbudgeted `WFA2 BiWFA` finishes in 6.1–11.8 ms because it avoids the linear-time seed-index pass).

For divergent and unrelated pairs where cuts do not certify, `--linear` leads at 5–50 kb 10%/rand and 100–300 kb 5% while keeping peak RAM at **3–97 MiB** even at 1 Mb and 5% divergence. Under the v2.2.0 **256 MiB band checkpointing cap**, `full` automatically switches to strip-kept bands at 50 kb 10% (**26 MiB** vs 559 MiB in v2.1.0) and 100 kb 5% (**69 MiB** vs 1,141 MiB in v2.1.0), simultaneously speeding up by 1.25–2.0× from L2/L3 cache locality while preserving fixed canonical Gotoh tie-breaking.

### Real genomes & proteins (`pop-os`, 8 threads, v2.2.0)

| Real Pair | Lengths | Identity | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) |
|---|---|---:|---:|---:|---:|---:|
| Human vs Neanderthal mtDNA | 16.6 / 16.6 kb | 98.72% | 3.99 ms / 3.2 MiB | **3.59 ms** / 3.2 MiB | 3.73 ms / 3.2 MiB | 3.07 ms / 3.2 MiB |
| Human vs Chimp mtDNA | 16.6 / 16.6 kb | 85.19% | 49.10 ms / 268.2 MiB | 73.61 ms / 268.5 MiB | **37.29 ms** / 4.3 MiB | 16.54 ms / 4.6 MiB |
| SARS-CoV-2 Wuhan vs Omicron | 29.9 / 29.7 kb | 99.03% | **3.66 ms** / 3.3 MiB | 4.04 ms / 3.2 MiB | 3.88 ms / 3.3 MiB | 3.81 ms / 3.3 MiB |
| SARS-CoV-2 vs SARS-CoV-1 | 29.9 / 29.8 kb | 79.54% | 94.35 ms / 19.4 MiB | 137.93 ms / 19.6 MiB | **76.14 ms** / 4.9 MiB | 26.56 ms / 5.2 MiB |
| Mpox Ref vs 2022 isolate | 197.2 / 197.2 kb | 99.92% | 18.94 ms / 10.8 MiB | **17.42 ms** / 11.0 MiB | 18.22 ms / 10.8 MiB | 16.29 ms / 10.8 MiB |
| *M. genitalium* G37 vs M2288 | 580.1 / 579.6 kb | 99.09% | 226.21 ms / 59.8 MiB | **212.97 ms** / 60.3 MiB | 226.79 ms / 35.7 MiB | 105.57 ms / 35.7 MiB |
| Human vs Mouse BRCA1 (BLOSUM62) | 1,863 / 1,812 aa | 55.76% | 5.31 ms / 6.5 MiB | **4.89 ms** / 6.4 MiB | 5.64 ms / 2.7 MiB | 3.96 ms / 2.2 MiB |

Compared with v2.1.0 on real genomes: 580 kb *M. genitalium* `full` dropped from 1,680.6 ms / 3,234 MiB to **226.2 ms / 59.8 MiB** (**7.4× faster, 54× less RAM**), `--wfa` from 2,576.7 ms to **213.0 ms** (**12.1× faster**), `--linear` from 1,469.3 ms to **226.8 ms** (**6.5× faster**), and SARS-CoV-2 vs SARS-CoV-1 (79.5% identity) `full` RSS fell **12.5×** (`241.6 → 19.4 MiB`).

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

## Comparison with other exact aligners (`pop-os`, v2.2.0)

Five-seed median wall time and peak RSS on AMD Ryzen 7 5700G (`pop-os`, GCC 13.3.0 `-O3`, default DNA scoring `+1 / -2 / -4 / -1`, every tool programmatically asserted to return the identical optimal score; archived in [`pop-os-v2.2.0.txt`](../benchmarks/results/pop-os-v2.2.0.txt) and [`pop-os-v2.2.0-extra.txt`](../benchmarks/results/pop-os-v2.2.0-extra.txt)).

### Global alignment, 20 kb (5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| seq-align (original, 1T) | 10,882.2 ms | 11,082.8 ms | 12,005.5 ms | 4,577 – 4,586 MiB |
| Nucleics Align `--wfa` (1T) | **4.19 ms** | 118.1 ms | 141.3 ms | **2.9** / 94.1 / 385.7 MiB |
| Nucleics Align default (1T) | 4.35 ms | 90.5 ms | 112.1 ms | **3.0** / 94.2 / 385.8 MiB |
| Nucleics Align default (8T) | 4.31 ms | 49.4 ms | 67.8 ms | **3.1** / 94.1 / 386.8 MiB |
| Nucleics Align `--linear` (1T) | 4.50 ms | 80.2 ms | 121.1 ms | **3.0 / 3.5 / 4.1 MiB** |
| Nucleics Align `--linear` (8T) | 4.62 ms | **45.0 ms** | **53.6 ms** | **3.1 / 3.9 / 4.3 MiB** |
| `WFA2 BiWFA` (1T) | 6.52 ms | 154.8 ms | 1,639.3 ms | 4.0 / 9.8 / 24.1 MiB |
| `WFA2` high-mem (1T) | 19.08 ms | 833.5 ms | 9,459.8 ms | 28.9 / 1,491 / 17,029 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 423.3 ms | 421.6 ms | 416.6 ms | 523 MiB |
| `ksw2` (enclosing band, 1T) | 15.75 ms | — | — | 16.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 907.4 ms | 916.1 ms | 929.0 ms | 1,528 MiB |

### Global alignment, 50 kb (5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| Nucleics Align `--wfa` (1T) | **7.25 ms** | 397.9 ms | 672.6 ms | **4.0** / 26.4 / 2,392 MiB |
| Nucleics Align default (1T) | 8.00 ms | 329.7 ms | 601.6 ms | **4.1 / 26.3** / 2,392 MiB |
| Nucleics Align default (8T) | 7.78 ms | 166.0 ms | 350.5 ms | **4.1 / 26.1** / 2,403 MiB |
| Nucleics Align `--linear` (1T) | 8.33 ms | 362.8 ms | 566.7 ms | **4.1 / 5.1 / 6.4 MiB** |
| Nucleics Align `--linear` (8T) | 8.13 ms | **136.9 ms** | **191.0 ms** | **4.0 / 6.2 / 7.4 MiB** |
| `WFA2 BiWFA` (1T) | 17.78 ms | 853.9 ms | 10,008.4 ms | 5.5 / 18.5 / 44.4 MiB |
| `WFA2` high-mem (1T) | 70.63 ms | 5,054.0 ms | *(OOM)* | 121 / 9,226 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,338.4 ms | 2,321.4 ms | 2,337.4 ms | 2,760 – 2,762 MiB |
| `ksw2` (enclosing band, 1T) | 81.55 ms | — | — | 89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 5,531.9 ms | 5,584.1 ms | 5,698.1 ms | 9,535 – 9,542 MiB |

### Best local hit, 20 kb (`smith_waterman --maxhits 1`, `+2/-2/-2/-1`, 5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| Nucleics Align (1T) | 42.08 ms | 331.5 ms | 590.3 ms | 4.2 / 21.6 / 21.2 MiB |
| Nucleics Align (8T) | 27.80 ms | **117.1 ms** | 148.8 ms | 4.3 / 22.8 / 22.3 MiB |
| Nucleics Align `--fastlocal` (8T) | **19.59 ms** | 141.7 ms | **134.6 ms** | **2.8 / 4.8 / 5.4 MiB** |
| `SSW` (1T) | 2,178.4 ms *(sat. 32,767)* | 135.1 ms | 521.5 ms | 884.7 / 7.8 / 95.6 MiB |
| `parasail` (sw32 AVX2, 1T) | 1,397.7 ms | 1,047.5 ms | 1,011.2 ms | 1,528 MiB |

### Unit-cost edit distance (`--scoreonly` vs `edlib v1.2.7`, 1T, 5-seed median)

| Tool | 20 kb 1% | 20 kb 10% | 20 kb rand | 50 kb 1% | 50 kb 10% | 50 kb rand |
|---|---:|---:|---:|---:|---:|---:|
| Nucleics Align `--scoreonly` (1T) | **3.35 ms** | 8.30 ms | 27.89 ms | **4.97 ms** | 24.06 ms | 140.15 ms |
| `edlib` v1.2.7 (1T) | 3.54 ms | **6.25 ms** | **17.99 ms** | 6.04 ms | **18.28 ms** | **72.80 ms** |

### Other workloads (proteins, long indels, & batching)

- **Real BLOSUM62 proteins (`pop-os`, 390–3,066 aa):** CLI `full` / `--linear` run in **2.1–10.5 ms** (1T) and **2.3–8.5 ms** (8T, 2.2–2.5 MiB RSS for `--linear`, 3.2–8.2× less CLI RAM than `parasail` on the four larger proteins); warm in-process `parasail scan` stays 2.3–4.4× faster than in-process `na_full_1t` (0.063–2.65 ms vs 0.278–6.56 ms), while `na_full_1t` is 1.5–3.4× faster than `parasail striped`.
- **Long-indel & unequal-length DNA (`pop-os`, 20 kb vs ~18.5 kb, 50–200 bp block indels):** `--wfa` (1T) **13.79 ms** (3.4 MiB), `--linear` (1T) **17.08 ms** (3.1 MiB), `full` (1T) **18.60 ms** (7.2 MiB) vs `WFA2 BiWFA` **33.93 ms** (6.7 MiB), `ksw2` **406.5 ms** (496 MiB), and `parasail scan32` **848.4 ms** (1,451 MiB).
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

In rough order of what made the biggest difference:

1. **One traceback byte per cell (12x less RAM):** Instead of storing three 4-byte score matrices, compact mode packs the three 2-bit predecessor directions into one byte per cell. Most of the old wall time was actually page-faulting gigabytes of RAM.
2. **Striped SIMD fills (Farrar 2007) + prefix-scan lazy F:** Written with portable GCC/clang vector extensions (AVX2/SSE4.1/SSE2 multi-versioned on x86-64 Linux, AVX-512 with `NATIVE=1`, NEON on Arm64). Precomputing inter-lane carries with a single scan cuts lazy-F sweeps along bands from ~8 per row down to 1.
3. **8- and 16-bit narrow / difference-encoded lanes:** Smith-Waterman starts in 8-bit lanes (4x width) and widens to 16- or 32-bit only if scores outgrow the lane. Needleman-Wunsch full fills and peeled-edge banded strips store differences from the cell above (Suzuki & Kasahara 2018), keeping values in 8 bits for DNA and 16 bits for BLOSUM62 at any sequence length. Linear-space Hirschberg passes similarly use 8-bit difference-encoded blocks for DNA and 16-bit relative blocks for wider scoring ranges.
4. **Certified interior waypoint cuts (`alignment_cuts.c`):** Before matrix, linear-space, or wavefront global DP on similar pairs, an exact open-addressing $k$-mer hash map, a strictly monotone unique-anchor chain, a narrow banded Gotoh pilot, and a disjoint-$k$-mer directional residual potential certificate prove interior match cut points that optimal paths must cross (`> 0` strict margin for canonical `AUTO` traceback so Gotoh tie-breaking stays byte-identical; `>= 0` for `--wfa`, `--linear`, and `--scoreonly`). Small segments (`<= 64 × 64`) resolve in a stack-allocated scalar canonical kernel, collapsing 1 Mb 1% global alignment from 3.1–4.0 s down to 128–166 ms in 37–38 MiB RAM.
5. **Exact banding, 256 MiB checkpoint cap, WFA sizing, and A\*PA seed narrowing:** Before filling a global matrix, a vectorised/bidirectional budgeted WFA score pass (or 12-mer sample guess) estimates the band width. Each strip is narrowed using the exact upper bound from the row above, tightened by seeds indexed via an $O(n)$ 11-bit LSD radix sort with repeat cutoffs and monotonic strip cursors (the gap-chaining seed heuristic of A\*PA), so a strip covers only the diagonals a best path can use, and strips get shorter as they get narrower. If the band would exceed `min(RAM / 4, 256 MiB)`, only one strip's bytes are kept at a time (forward strips run score-only, skipping discarded traceback bytes) and refilled on traceback with an $O(1)$ loaded-strip fast path.
6. **Bidirectional wavefront alignment (`--wfa`, `--wfabudget`, `--scoreonly`):** On close pairs, trims empty wavefront diagonals, reuses a hoisted forward/reverse ring pool across divide-and-conquer levels, applies tightened termination bounds, uses 32-byte AVX2 or hybrid 8-byte GPR / 16-byte ARM64 NEON match extension, and finds breakpoints in $O(s)$ wavefront memory. Eligible affine `--scoreonly` runs also dispatch directly through budgeted vectorised/bidirectional WFA.
7. **Linear-space global alignment (`--linear`) with row reuse & 32-byte NEON lanes:** Hirschberg / Myers-Miller seeded with certified interior cuts and a budgeted WFA lower bound, using peeled-edge banded passes with A\*PA2 strip narrowing, 8-bit difference-encoded blocks (`HB_VL8 = 32` on both AVX2 and ARM64 NEON) and 16-bit relative blocks, two-level intermediate row reuse, and banded Myers bit-vector split rows for single-threaded unit-cost pairs.
8. **Ukkonen-banded Myers' bit-vector edit distance:** Under unit costs (`0 / -1 / 0 / -1`), `--scoreonly` computes 64 cells per CPU word inside an exponential Ukkonen diagonal band (beating `edlib` at 20 kb 1% in 3.35 vs 3.54 ms and 50 kb 1% in 4.97 vs 6.04 ms on `pop-os`).
9. **Certified exact banded Smith-Waterman, rectangles, strip checkpoints, & `--fastlocal`:** On large single-hit searches, a budgeted WFA lower bound certifies an exact diagonal band preserving optimal score, canonical end cell, and deterministic canonical traceback; otherwise forward and reverse $O(n)$-memory scans with lane-width hints find the exact rectangle of the best hit (switching to periodic row checkpoints if it exceeds $2^{28}$ cells). Opt-in `--fastlocal` uses banded forward/reverse scans and reconstructs the sub-rectangle with BiWFA or Hirschberg, verified against the exact local score.
10. **Column-block, worker-pool & batch threading:** Large single alignments split columns across a reusable per-aligner worker pool with 64-byte aligned sync state, lane-width-aware strip thresholds, bounded 512-`pause` spins, and a zero-overhead single-block fast path; file batches align independent pairs in parallel and emit them in strict input order.

To reproduce the `5 kb – 50 kb` Nucleics Align timings (best of 3 with GNU `time` at 10 ms resolution, without `--wfa`), see [`benchmarks/README.md`](../benchmarks/README.md) and [`benchmarks/run.sh`](../benchmarks/run.sh). The `pop-os` `5 kb – 1 Mb` millisecond tables (including `--wfa`) were timed directly on simulated DNA pairs (`seed=11`, substitutions + indels) using Python's `time.perf_counter()` and GNU `time -v`.
