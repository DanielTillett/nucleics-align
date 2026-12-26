# Performance

[Documentation index](README.md)

The point of forking `seq-align` was to make exact affine-gap alignment fast enough that you do not have to reach for a heuristic tool just to align two 50 kb or 1 Mb sequences. Every default optimisation here produces the same score and alignment as the original code (see [CHANGELOG.md](../CHANGELOG.md) for the few intentional bug fixes).

## How a global alignment is dispatched

When you run `needleman_wunsch`, the CLI dispatches a pair in this order (`src/cli/nw_cmdline.c`, `src/lib/hirschberg.c`, `src/lib/needleman_wunsch.c`):

```mermaid
flowchart TD
    A[Pair of sequences] --> S0{"--scoreonly?"}
    S0 -- yes --> SB{"Regular file batch<br/>with len <= 2048?"}
    SB -- yes --> BATCH["Inter-sequence 16-bit batch SIMD<br/>(8/16 pairs/vec, DNA & BLOSUM62)"] --> DONE[Output]
    SB -- no --> HS0{"hirschberg_score_checked()"}
    HS0 -- ALN_ERR_UNSUPPORTED --> NW
    HS0 -- other error --> ERR["nw_error() (exit non-zero)"]
    HS0 -- ok --> MY{"Unit cost (0/-1/0/-1)?"}
    MY -- yes --> MYR["Ukkonen-banded Myers (64 cells/word)<br/>(MT striped fallback if divergent)"] --> DONE
    MY -- no --> WS{"Similarity-gated WFA<br/>score finishes?"}
    WS -- yes --> DONE
    WS -- no --> HC{"Certified path-following<br/>corridor pays?"}
    HC -- yes --> DONE
    HC -- no --> HB{"Banded SIMD pass<br/>pays?"}
    HB -- yes --> DONE
    HB -- no --> FULLS["Full striped or scalar linear pass"] --> DONE

    S0 -- no --> L0{"--linear?"}
    L0 -- yes --> L1["hirschberg_align_checked()<br/>(cuts -> corridor with O(m+n) cap -> Hirschberg)"]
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
    W --> COR{"Wide band / divergent long pair:<br/>certified path-following corridor?"}
    COR -- yes --> CT["Checkpointed strip corridor<br/>(512 bp piece floors + anti-diag 8-bit)"] --> T
    COR -- no --> D{Does a band pay?}
    D -- yes --> E["Banded traceback-byte fill in strips<br/>(peeled-edge 8/16-bit diff; A*PA2 + A*PA seeds)"]
    D -- no --> M{"mn > min(RAM/4, 256 MiB)?"}
    M -- yes --> FW["Full-width checkpointed strip corridor<br/>(anti-diagonal 8-bit score-only + striped replay)"] --> T
    M -- no --> F["Whole traceback-byte fill<br/>(difference-encoded 8/16-bit lanes)"]
    E --> G{"Band fits in min(RAM/4, 256 MiB)?"}
    G -- yes --> T
    G -- no --> K["Keep 1 strip at a time (anti-diagonal 8-bit<br/>score-only forward + certified-window striped replay)"] --> T
    F --> T
    S -. "TOO_LONG / NOMEM<br/>with --linearfallback" .-> LFB["hirschberg_align_checked()"] --> DONE
    E -. "TOO_LONG / NOMEM<br/>with --linearfallback" .-> LFB
    F -. "TOO_LONG / NOMEM<br/>with --linearfallback" .-> LFB
    T --> DONE
```

<p align="center">
  <img src="figures/dp-banding-strips.svg" width="760" alt="Full DP matrix vs exact banding in strips vs linear space Hirschberg vs wavefront alignment">
</p>

## Benchmarks on Linux (`pop-os`, AMD Ryzen 7 5700G, commit `31a7e3e`)

Measured on an 8-core / 16-thread desktop (AMD Ryzen 7 5700G, 62 GiB RAM, Pop!_OS 24.04 Linux, GCC 13.3.0, default portable `make` build at `-O3`, default 8 threads, default DNA scoring `+1 / -2 / -4 / -1`, commit `31a7e3e`, archived in [`benchmarks/results/pop-os-31a7e3e-journal.txt`](../benchmarks/results/pop-os-31a7e3e-journal.txt), [`pop-os-31a7e3e-real.txt`](../benchmarks/results/pop-os-31a7e3e-real.txt), and [`pop-os-31a7e3e.txt`](../benchmarks/results/pop-os-31a7e3e.txt)). Standard pairs (`5 kb – 50 kb`) are min wall / median RSS of 3 runs; large pairs (`100 kb – 1 Mb`) are 1 run each, timed with millisecond precision (`time.perf_counter()` and GNU `time -v` in binary MiB). **Bold** marks the fastest global mode that returns a full alignment (excluding `--scoreonly` and `local --maxhits 1`).

<p align="center">
  <img src="figures/perf-pop-os.svg" width="760" alt="Global alignment wall time on pop-os (Ryzen 7 5700G) from 5 kb to 1 Mb">
</p>

### Standard lengths (5 kb – 50 kb, min of 3)

| Length | Div | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) | `local --maxhits 1` (wall / MiB) |
|---|---|---:|---:|---:|---:|---:|
| 5 kb | 1% | **2.1 ms** / 2 MiB | **2.1 ms** / 2 MiB | **2.1 ms** / 2 MiB | 2.0 ms / 2 MiB | 4.8 ms / 3 MiB |
| 5 kb | 10% | 11.3 ms / 9 MiB | 18.6 ms / 9 MiB | **6.1 ms** / 3 MiB | 5.0 ms / 3 MiB | 22.2 ms / 31 MiB |
| 5 kb | rand | 14.2 ms / 25 MiB | 21.5 ms / 25 MiB | **8.0 ms** / 3 MiB | 7.0 ms / 3 MiB | 30.6 ms / 31 MiB |
| 20 kb | 1% | 3.6 ms / 2 MiB | **3.5 ms** / 2 MiB | 3.8 ms / 2 MiB | 2.8 ms / 3 MiB | 28.4 ms / 4 MiB |
| 20 kb | 10% | 44.1 ms / 96 MiB | 76.0 ms / 96 MiB | **19.1 ms** / 5 MiB | 14.1 ms / 4 MiB | 60.5 ms / 14 MiB |
| 20 kb | rand | 101.8 ms / 22 MiB *(strips)* | 129.4 ms / 21 MiB | **24.7 ms** / 6 MiB | 17.6 ms / 5 MiB | 96.8 ms / 14 MiB |
| 50 kb | 1% | 6.4 ms / 3 MiB | **5.9 ms** / 3 MiB | 6.9 ms / 3 MiB | 4.2 ms / 3 MiB | 69.3 ms / 8 MiB |
| 50 kb | 10% | 168.1 ms / 25 MiB *(strips)* | 226.5 ms / 25 MiB | **56.0 ms** / 9 MiB | 38.8 ms / 6 MiB | 328.1 ms / 47 MiB |
| 50 kb | rand | 399.1 ms / 63 MiB *(strips)* | 497.9 ms / 63 MiB | **90.3 ms** / 10 MiB | 65.2 ms / 7 MiB | 489.9 ms / 47 MiB |

### Large lengths (100 kb – 1 Mb, 1 run)

| Length | Div | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) | `WFA2 BiWFA` (1T) |
|---|---|---:|---:|---:|---:|---:|
| 100 kb | 0.1% | 6.0 ms / 3 MiB | 5.9 ms / 3 MiB | **5.8 ms** / 3 MiB | 5.0 ms / 3 MiB | 4.8 ms / 5 MiB |
| 100 kb | 1% | 11.3 ms / 3 MiB | **10.2 ms** / 3 MiB | 12.9 ms / 3 MiB | 6.5 ms / 3 MiB | 56.5 ms / 8 MiB |
| 100 kb | 5% | 160.4 ms / 69 MiB *(strips)* | 266.1 ms / 70 MiB | **75.2 ms** / 6 MiB | 58.1 ms / 4 MiB | *(not run)* |
| 300 kb | 0.1% | 14.4 ms / 5 MiB | 14.3 ms / 5 MiB | **14.0 ms** / 5 MiB | 11.4 ms / 5 MiB | 11.7 ms / 8 MiB |
| 300 kb | 1% | 32.4 ms / 5 MiB | **28.1 ms** / 5 MiB | 37.0 ms / 5 MiB | 16.5 ms / 5 MiB | 380.9 ms / 16 MiB |
| 300 kb | 5% | 1,592.4 ms / 91 MiB *(strips)* | 1,836.9 ms / 92 MiB | **721.1 ms** / 33 MiB | 394.3 ms / 20 MiB | *(not run)* |
| 1 Mb | 0.1% | 50.0 ms / 10 MiB | 46.3 ms / 10 MiB | **45.9 ms** / 11 MiB | 35.9 ms / 10 MiB | 80.4 ms / 16 MiB |
| 1 Mb | 1% | 105.2 ms / 10 MiB | **83.9 ms** / 10 MiB | 126.8 ms / 11 MiB | 49.7 ms / 10 MiB | 4,213.4 ms / 45 MiB |
| 1 Mb | 5% | *(not run)* | *(not run)* | **30,630.6 ms** / 140 MiB | 23,671.6 ms / 95 MiB | *(not run)* |

With the inverted disjoint-*k*-mer waypoint cut index (`alignment_cuts.c`), **all three global modes align 1 Mb at 1% divergence in 84–127 ms and 10–11 MiB** (`--wfa` **83.9 ms**, `full` **105.2 ms** with byte-identical canonical Gotoh traceback, and `--linear` **126.8 ms**), which is **33.2–50.2× faster than single-threaded `WFA2 BiWFA` (`4,213.4 ms`)** with **4× less RAM**. At 0.1% divergence, all three modes finish 1 Mb in **45.9–50.0 ms / 10–11 MiB**, outperforming `WFA2 BiWFA` (`80.4 ms / 16 MiB`) by **1.6–1.8×**.

For divergent and unrelated pairs where cuts do not certify, parallel recursive Hirschberg (`--linear`) leads at 5–50 kb 10%/rand and 100–300 kb 5% while keeping peak RAM at **3–140 MiB** even at 1 Mb and 5% divergence. Under the **256 MiB strip-checkpointing cap** (applied to both narrowed bands and full-width unbanded corridors) and certified column-window strip replay, `full` drops from 2,403 MiB to **63 MiB** on 50 kb unrelated (**38× less RAM**) and from 387 MiB to **22 MiB** on 20 kb unrelated (**18× less RAM**) while preserving fixed canonical Gotoh tie-breaking. At commit `5029a91`, the certified path-following corridor further reduces **1 Mb at 5%** from `30,630.6 ms` to **`1,689.9 ms`** (`--linear 8T`) and **`1,164.1 ms`** (`--scoreonly 8T`) on `pop-os`, and runs byte-identical canonical `default 8T` in **`1,736.9 ms`** (see the `5029a91` tables below).

### Real genomes and proteins (`pop-os`, 8 threads, commit `31a7e3e`)

| Real Pair | Lengths | Identity | `full` (wall / MiB) | `--wfa` (wall / MiB) | `--linear` (wall / MiB) | `--scoreonly` (wall / MiB) |
|---|---|---:|---:|---:|---:|---:|
| Human vs Neanderthal mtDNA | 16.6 / 16.6 kb | 98.72% | 3.23 ms / 2.3 MiB | 2.94 ms / 2.6 MiB | **2.93 ms** / 2.6 MiB | 2.37 ms / 2.3 MiB |
| Human vs Chimp mtDNA | 16.6 / 16.6 kb | 85.19% | 44.77 ms / 13.0 MiB | 68.34 ms / 13.3 MiB | **18.02 ms** / 5.0 MiB | 14.45 ms / 4.1 MiB |
| SARS-CoV-2 Wuhan vs Omicron | 29.9 / 29.7 kb | 99.03% | 3.10 ms / 2.9 MiB | 3.17 ms / 3.0 MiB | **2.93 ms** / 2.5 MiB | 2.64 ms / 2.7 MiB |
| SARS-CoV-2 vs SARS-CoV-1 | 29.9 / 29.8 kb | 79.54% | 87.39 ms / 19.1 MiB | 128.61 ms / 18.8 MiB | **34.45 ms** / 6.8 MiB | 24.53 ms / 4.7 MiB |
| Mpox Ref vs 2022 isolate | 197.2 / 197.2 kb | 99.92% | 10.86 ms / 3.9 MiB | **10.22 ms** / 3.9 MiB | 10.91 ms / 4.1 MiB | 8.87 ms / 3.7 MiB |
| *M. genitalium* G37 vs M2288 | 580.1 / 579.6 kb | 99.09% | 186.78 ms / 61.6 MiB | 179.41 ms / 62.3 MiB | **105.58 ms** / 10.2 MiB | 70.42 ms / 6.5 MiB |
| Human vs Mouse BRCA1 (BLOSUM62) | 1,863 / 1,812 aa | 55.76% | 5.47 ms / 6.8 MiB | **5.42 ms** / 6.6 MiB | 5.94 ms / 2.7 MiB | 3.80 ms / 2.4 MiB |

## Certified path-following corridor & batch SIMD speed-ups in `5029a91` (vs v2.4.0 / `affef06`)

Measured on both `pop-os` (AMD Ryzen 7 5700G, GCC 13.3.0 `-O3`, default portable `make` AVX2) and Apple M5 Pro (Apple clang 21.0.0, `NATIVE=1` NEON), archived in [`pop-os-5029a91-corridor-batch.txt`](../benchmarks/results/pop-os-5029a91-corridor-batch.txt), [`pop-os-5029a91-waypoint.txt`](../benchmarks/results/pop-os-5029a91-waypoint.txt), [`mac-m5pro-5029a91-corridor-batch.txt`](../benchmarks/results/mac-m5pro-5029a91-corridor-batch.txt), and [`mac-m5pro-5029a91-waypoint.txt`](../benchmarks/results/mac-m5pro-5029a91-waypoint.txt). Every score and alignment output matches `v2.4.0` exactly (`default` preserves byte-identical canonical Gotoh traceback).

### Divergent 1 Mb DNA scaling (`+1/-2/-4/-1`, `gen_pairs.py` seed 11, min of 3 CLI runs)

| Pair / Mode | `pop-os` v2.4.0 (`31a7e3e`) | `pop-os` `5029a91` | Apple M5 Pro `5029a91` | Score |
|---|---:|---:|---:|---:|
| `1m_4p` `default` (1T / 8T) | — | 1,086.0 / 1,083.4 ms | 688.7 / 686.4 ms | `796,513` |
| `1m_4p` `--linear` (1T / 8T) | — | 1,271.9 / **732.4 ms** | 1,003.3 / **509.3 ms** | `796,513` |
| `1m_4p` `--scoreonly` (8T) | — | 448.9 ms | 259.5 ms | `796,513` |
| `1m_5p` `default` (1T / 8T) | — | 1,854.7 / **1,736.9 ms** | 1,241.1 / **796.1 ms** | `746,477` |
| `1m_5p` `--linear` (1T / 8T) | — / 30,630.6 ms | 1,813.1 / **1,689.9 ms** (**18.1×**) | 1,228.3 / **767.0 ms** | `746,477` |
| `1m_5p` `--scoreonly` (8T) | 23,671.6 ms | **1,164.1 ms** (**20.3×**) | **475.3 ms** | `746,477` |

The certified per-piece corridor removes the 50× divergence cliff between 4% and 5% at 1 Mb: where v2.4.0 fell back to an unpruned wide Hirschberg pass (30.6 s on `pop-os`), `5029a91` stays inside a tight certified corridor and completes 1 Mb 5% in **1.69 s** on `pop-os` and **0.77 s** on Apple M5 Pro (`--linear 8T`, strictly $O(m+n)$ checkpoint memory) and **1.74 s** / **0.80 s** in canonical `default 8T`.

### Inter-sequence batch SIMD & short-pair WFA gate (`--scoreonly --file`, min of 3 CLI runs vs v2.4.0 `affef06`)

| Workload | `pop-os` 1T (`v2.4.0 → 5029a91`) | `pop-os` 8T (`v2.4.0 → 5029a91`) | M5 Pro 1T (`v2.4.0 → 5029a91`) | M5 Pro 8T (`v2.4.0 → 5029a91`) |
|---|---:|---:|---:|---:|
| DNA 150 bp unrelated × 4,000 | 297.6 → **16.1 ms** (**18.52×**) | 45.2 → **7.7 ms** (**5.86×**) | 197.7 → **17.9 ms** (**11.06×**) | 51.5 → **8.6 ms** (**5.97×**) |
| DNA 150 bp 5% × 4,000 | 73.8 → **16.7 ms** (**4.43×**) | 15.1 → **7.8 ms** (**1.93×**) | 37.5 → **17.5 ms** (**2.15×**) | 23.5 → **8.5 ms** (**2.75×**) |
| DNA 500 bp unrelated × 2,000 | 423.5 → **64.3 ms** (**6.59×**) | 59.7 → **17.6 ms** (**3.39×**) | 287.1 → **78.4 ms** (**3.66×**) | 60.2 → **19.3 ms** (**3.12×**) |
| DNA 500 bp 5% × 2,000 | 198.9 → **60.6 ms** (**3.28×**) | 30.5 → **17.7 ms** (**1.73×**) | 70.4 → 70.9 ms (0.99×) | 29.5 → **23.4 ms** (**1.26×**) |
| DNA 2 kb unrelated × 256 | 324.4 → **118.9 ms** (**2.73×**) | 45.1 → **27.3 ms** (**1.65×**) | 272.5 → **212.9 ms** (**1.28×**) | 186.3 → **144.5 ms** (**1.29×**) |
| BLOSUM62 300 aa unrelated × 2,000 | 148.8 → **65.8 ms** (**2.26×**) | 18.6 → **13.8 ms** (**1.35×**) | 120.9 → **48.5 ms** (**2.49×**) | 19.5 → **12.5 ms** (**1.55×**) |
| BLOSUM62 300 aa 10% × 2,000 | 116.0 → **60.8 ms** (**1.91×**) | 17.1 → **14.8 ms** (**1.15×**) | 117.3 → **47.0 ms** (**2.49×**) | 20.3 → **13.0 ms** (**1.56×**) |

## Algorithmic speed-ups and memory reductions in `31a7e3e` (vs v2.3.0 / `7fcfa91`)

Direct comparison of archived v2.3.0 (`7fcfa91`, `pop-os-7fcfa91*.txt`, `mac-m5pro-v2.3.0-waypoint.txt`) and `31a7e3e` / `0229c1e` (`pop-os-31a7e3e*.txt`, `mac-m5pro-0229c1e-waypoint.txt`), measuring the combined impact of the inverted disjoint-*k*-mer cut index (`alignment_cuts.c`), the full-width checkpointed strip corridor (`alignment_band.c`), and the register-resident zero-lazy-F anti-diagonal 8-bit score-only kernel (`alignment_adiag.inc`):

| Workload | Host / Mode | v2.3.0 (wall / RSS) | `31a7e3e` (wall / RSS) | Improvement |
|---|---|---:|---:|---:|
| 50 kb unrelated (5-seed med) | `pop-os` `default` (8T) | 343.7 ms / 2,403 MiB | 444.6 ms / **63.3 MiB** | **38.0× less RAM** *(M5 Pro 1T: **2.69× faster**, 31.5× less RAM)* |
| 20 kb unrelated (5-seed med) | `pop-os` `default` (1T) | 101.0 ms / 386.2 MiB | 133.6 ms / **21.6 MiB** | **17.9× less RAM** |
| Human vs Chimp mtDNA | `pop-os` `full` (8T) | 49.57 ms / 268.8 MiB | **44.77 ms / 13.0 MiB** | **1.11× faster**, **20.7× less RAM** |
| 1 Mb 0.1% | `pop-os` `--wfa` (8T) | 88.9 ms / 38 MiB | **46.3 ms / 10 MiB** | **1.92× faster**, **3.8× less RAM** |
| 1 Mb 1% | `pop-os` `--wfa` (8T) | 125.8 ms / 38 MiB | **83.9 ms / 10 MiB** | **1.50× faster**, **3.8× less RAM** |
| 1 Mb 1% | `pop-os` `full` (8T) | 146.0 ms / 37 MiB | **105.2 ms / 10 MiB** | **1.39× faster**, **3.7× less RAM** |
| 300 kb 0.1% | `pop-os` `--linear` (8T) | 28.3 ms / 19 MiB | **14.0 ms / 5 MiB** | **2.02× faster**, **3.8× less RAM** |
| 197 kb Mpox Ref vs 2022 | `pop-os` `--wfa` (8T) | 17.60 ms / 10.9 MiB | **10.22 ms / 3.9 MiB** | **1.72× faster**, **2.8× less RAM** |
| 580 kb *M. genitalium* | `pop-os` `--linear` (8T) | 134.9 ms / 35.7 MiB | **105.6 ms / 10.2 MiB** | **1.28× faster**, **3.5× less RAM** |
| `ont_100k_10%` (`0/-4/-6/-2`) | Apple M5 Pro `default` (1T) | 448.6 ms | **229.9 ms** | **1.95× faster** (**3.15× faster** than exact BiWFA) |
| `ont_100k_10%+SV` (`0/-4/-6/-2`) | Apple M5 Pro `default` (1T) | 475.8 ms | **262.9 ms** | **1.81× faster** (**2.92× faster** than exact BiWFA) |
| `tandem_100k_p7_5%` (`0/-4/-6/-2`) | Apple M5 Pro `default` (1T) | 242.8 ms | **154.2 ms** | **1.57× faster** (**1.37× faster** than exact BiWFA) |
| 30-pair long-read 1T median vs exact BiWFA | `pop-os` `default` (1T) | 1.37× (22/30 wins) | **1.53× (27/30 wins)** | +5 wins (`--wfa`: 1.38× → **1.62×**) |
| 30-pair long-read 1T median vs exact BiWFA | Apple M5 Pro `default` (1T) | 1.38× (22/30 wins) | **1.78× (23/30 wins)** | +29% median speedup (`--wfa`: 1.45× → **1.82×**) |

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

## Waypoint-inspired long-read & tandem-repeat benchmarks (`0 / -4 / -6 / -2`, exact `WFA2 BiWFA`)

Using `benchmarks/waypoint_suite.py` (34 deterministic simulated long-read and tandem-repeat pairs, `match=0, mismatch=-4, gap_open=-6, gap_extend=-2`, in-process `clock_gettime(CLOCK_MONOTONIC)` timing with separated alternating-order 1T and 8T passes and explicit `wf_heuristic_none` exact `WFA2 BiWFA` `cf3eb92`, exact optimal score verified across every mode on all 34 pairs) at commit `5029a91`:
- **`pop-os`** (AMD Ryzen 7 5700G, default portable `make` AVX2, `reps=3`, [`pop-os-5029a91-waypoint.txt`](../benchmarks/results/pop-os-5029a91-waypoint.txt))
- **Apple M5 Pro** (ARM64 NEON, `NATIVE=1`, `reps=3`, [`mac-m5pro-5029a91-waypoint.txt`](../benchmarks/results/mac-m5pro-5029a91-waypoint.txt))

Representative single-threaded medians (ms; **bold** marks the fastest 1T exact aligner):

| Bucket / Case | `pop-os` (AVX2): BiWFA / `default` / `--wfa` / `--linear` | Apple M5 Pro (NEON): BiWFA / `default` / `--wfa` / `--linear` |
|---|---:|---:|
| `OrigHiFi` 20k 1.0% | 1.25 / 1.26 / **1.04** / 1.32 | 0.68 / 0.66 / **0.59** / 1.05 |
| `ExtRevio` 30k 2.0% | 6.35 / 3.13 / **2.79** / 3.90 | 3.59 / 1.65 / **1.31** / 2.68 |
| `CompHiFi` 100k 1.0% | 15.41 / 6.55 / **5.30** / 7.16 | 9.40 / 3.54 / **3.05** / 5.23 |
| `CompHiFi` 500k 0.5% | 98.34 / 24.24 / **22.32** / 24.91 | 59.19 / 13.66 / **12.81** / 17.18 |
| `SynthLng` 80k 3% | 70.56 / 13.76 / **7.22** / 18.59 | 45.40 / 7.17 / **3.95** / 13.31 |
| `SynthLng` 100k 5% | 290.75 / 57.27 / **12.94** / 65.33 | 191.82 / 32.73 / **7.91** / 49.47 |
| `ONTlong` 25k 7% | 36.58 / 37.38 / **19.89** / 37.47 | 23.13 / 24.22 / **10.36** / 29.43 |
| `ONTlong` 50k 10% | 289.41 / 78.50 / 135.54 / **75.02** *(8T lin: 65.8)* | 192.82 / 52.70 / 84.23 / **50.46** *(8T lin: 35.0)* |
| `ONTlong` 100k 10% | 1,054.44 / **184.45** / 298.25 / 185.78 *(8T lin: 159.8)* | 732.11 / 123.64 / 187.50 / **119.51** *(8T lin: 72.6)* |
| `ONTlong` 100k 10%+SV | 1,119.54 / 206.70 / 320.37 / **203.83** *(8T lin: 167.6)* | 764.68 / 129.55 / 191.42 / **124.70** *(8T lin: 76.8)* |
| `Tandem` 100k p=7 2% | **55.11** / 158.48 / 83.73 / 123.17 *(8T lin: 120.2)* | **37.46** / 106.68 / 48.05 / 86.01 *(8T lin: 59.8)* |
| `Tandem` 100k p=7 5% | 318.53 / 206.03 / 320.64 / **167.24** *(8T lin: 146.1)* | 215.22 / 130.81 / 195.55 / **111.30** *(8T lin: 69.5)* |
| **Pooled 30-pair 1T median vs exact BiWFA** | **`default` 2.02× (27/30)**, **`--wfa` 1.93× (28/30)**, **`--linear` 1.95× (25/30)**, oracle **2.53×** | **`default` 2.10× (26/30)**, **`--wfa` 2.16× (26/30)**, **`--linear` 1.67× (21/30)**, oracle **2.61×** |

Key takeaways from the Waypoint-inspired suite:
- **HiFi, Revio, Composite HiFi (50–500 kb), and 3–5% synthetic long reads:** `--wfa` and `default` outperform exact `WFA2 BiWFA` single-threaded by **2.9–4.6×** on 100–500 kb Composite HiFi and **9.8–24.3×** on 80–100 kb 3–5% synthetic reads.
- **High-divergence 30–100 kb ONT (8–10% with 500 bp SVs):** With the certified path-following corridor paired with the anti-diagonal 8-bit score-only kernel, both `default 1T` and `--linear 1T` beat exact `WFA2 BiWFA` on all nine 30–100 kb ONT pairs on both architectures — reaching **5.72× faster** (`184.5 ms` vs `1,054.4 ms`) on `pop-os` and **5.92× faster** (`123.6 ms` vs `732.1 ms`; `--linear 1T` **6.13×** at `119.5 ms`) on Apple M5 Pro at 100 kb 10% (with 8T `--linear` dropping further to **72.6 ms** on M5 Pro and **159.8 ms** on `pop-os`).
- **Tandem repeat islands (period 7, 1/3 middle repeat):** Exact `WFA2 BiWFA` remains ahead single-threaded on low-divergence 2% tandem repeats where cuts cannot anchor inside the repeat island (`55.1 vs 83.7 ms` on `pop-os`, `37.5 vs 48.1 ms` on M5 Pro), whereas `default 1T` and `--linear 1T` lead clearly at 5–8% divergence (`111.3–130.8 vs 215.2 ms` at 100 kb 5% on M5 Pro; `167.2–206.0 vs 318.5 ms` on `pop-os`).

## Comparison with other exact aligners (`pop-os`, commit `31a7e3e`)

Five-seed median wall time and peak RSS on AMD Ryzen 7 5700G (`pop-os`, GCC 13.3.0 `-O3`, default portable `make`, DNA scoring `+1 / -2 / -4 / -1`; every tool is programmatically asserted to return the identical optimal score; archived in [`pop-os-31a7e3e.txt`](../benchmarks/results/pop-os-31a7e3e.txt); `ksw2` enclosing band and `parasail` 32-bit DNA controls from [`pop-os-7fcfa91-extra.txt`](../benchmarks/results/pop-os-7fcfa91-extra.txt)).

### Global alignment, 20 kb (5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| seq-align (original, 1T) | 11,027.2 ms | 11,200.2 ms | 12,195.7 ms | 4,577 – 4,586 MiB |
| Nucleics Align `--wfa` (1T) | **3.40 ms** | 113.2 ms | 163.1 ms | **2.6** / 94.2 / **21.8 MiB** |
| Nucleics Align default (1T) | 3.73 ms | 84.66 ms | 133.6 ms | **2.5** / 94.2 / **21.6 MiB** |
| Nucleics Align default (8T) | 3.70 ms | 45.56 ms | 104.7 ms | **2.6** / 94.2 / **21.4 MiB** |
| Nucleics Align `--linear` (1T) | 3.89 ms | 64.99 ms | 80.36 ms | **2.6 / 3.4 / 4.3 MiB** |
| Nucleics Align `--linear` (8T) | 3.74 ms | **19.47 ms** | **24.39 ms** | **2.5 / 4.7 / 5.7 MiB** |
| `WFA2 BiWFA` (1T) | 6.55 ms | 156.8 ms | 1,666.7 ms | 3.9 / 9.8 / 24.1 MiB |
| `WFA2` high-mem (1T) | 18.77 ms | 876.7 ms | 9,481.4 ms | 29.0 / 1,491 / 17,029 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 424.4 ms | 419.2 ms | 424.9 ms | 523 MiB |
| `ksw2` (enclosing band, 1T) | 16.94 ms | — | — | 16.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 930.0 ms | 938.8 ms | 940.4 ms | 1,528 MiB |

### Global alignment, 50 kb (5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| Nucleics Align `--wfa` (1T) | **5.89 ms** | *(falls back)* | *(falls back)* | **2.7 MiB** (1%) |
| Nucleics Align default (1T) | 6.48 ms | 195.8 ms | 699.3 ms | **2.9 / 25.4 / 64.0 MiB** |
| Nucleics Align default (8T) | 6.52 ms | 163.8 ms | 444.6 ms | **2.7 / 25.4 / 63.3 MiB** |
| Nucleics Align `--linear` (1T) | 6.74 ms | 283.0 ms | 336.0 ms | **2.9 / 4.9 / 6.4 MiB** |
| Nucleics Align `--linear` (8T) | 6.83 ms | **59.40 ms** | **93.57 ms** | **2.7 / 8.4 / 9.9 MiB** |
| `WFA2 BiWFA` (1T) | 18.38 ms | 874.2 ms | 9,938.6 ms *(7fcfa91)* | 5.5 / 18.4 / 44.4 MiB |
| `WFA2` high-mem (1T) | 69.68 ms | 5,047.9 ms | *(OOM)* | 121 / 9,225 MiB |
| `ksw2` (unbanded SSE4.1, 1T) | 2,347.7 ms | 2,332.1 ms | 2,338.4 ms | 2,759 – 2,762 MiB |
| `ksw2` (enclosing band, 1T) | 83.35 ms | — | — | 89.6 MiB |
| `parasail` (scan32 AVX2, 1T) | 5,586.6 ms | 5,612.1 ms | 5,672.1 ms | 9,535 – 9,541 MiB |

### Best local hit, 20 kb (`smith_waterman --maxhits 1`, `+2/-2/-2/-1`, 5-seed median)

| Tool | 1% | 10% | Unrelated | Peak RSS (1% / 10% / unrel.) |
|---|---:|---:|---:|---:|
| Nucleics Align (1T) | 42.31 ms | 215.0 ms | 487.9 ms | 4.5 / 13.1 / 13.3 MiB |
| Nucleics Align (8T) | **27.61 ms** | **61.05 ms** | **104.3 ms** | 4.4 / 14.0 / 14.4 MiB |
| Nucleics Align `--fastlocal` (8T, `7fcfa91`) | **18.47 ms** | 122.6 ms | 99.24 ms | **3.3 / 6.0 / 6.7 MiB** |
| `SSW` (1T) | 2,174.4 ms *(sat. 32,767)* | 129.4 ms | 523.4 ms | 884.6 / 7.8 / 95.4 MiB |
| `parasail` (sw32 AVX2, 1T) | 1,394.8 ms | 1,056.7 ms | 1,000.3 ms | 1,528 MiB |

### Unit-cost edit distance (`--scoreonly` vs `edlib v1.2.7`, 1T, 5-seed median)

| Tool | 20 kb 1% | 20 kb 10% | 20 kb rand | 50 kb 1% | 50 kb 10% | 50 kb rand |
|---|---:|---:|---:|---:|---:|---:|
| Nucleics Align `--scoreonly` (1T) | **2.78 ms** | 7.70 ms | 27.29 ms | **3.84 ms** | 22.55 ms | 139.24 ms |
| `edlib` v1.2.7 (1T) | 3.40 ms | **6.17 ms** | **17.73 ms** | 5.91 ms | **18.17 ms** | **72.58 ms** |

### Other workloads (proteins, long indels, and batching)

- **Real BLOSUM62 proteins (`pop-os`, 390–3,066 aa, [`pop-os-0229c1e-protein.txt`](../benchmarks/results/pop-os-0229c1e-protein.txt)):** CLI `full` and `--linear` run in **2.1–12.2 ms** (1T) and **3.0–7.8 ms** (8T `--linear`, 2.5–2.8 MiB RSS, **3.1–7.5×** less CLI RAM than `parasail` on the four larger proteins). Warm in-process `parasail scan` remains 2.3–4.9× faster than in-process `na_full_1t` (0.063–2.75 ms vs 0.309–7.52 ms), whereas `na_full_1t` is 1.3–3.0× faster than `parasail striped`.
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
3. **Single-pass fused 8- and 16-bit narrow / difference-encoded lanes and zero-lazy-F anti-diagonal sweeps:** Smith-Waterman starts in 8-bit lanes (4x width) and widens to 16- or 32-bit only if scores exceed the lane range. Needleman-Wunsch full fills, peeled-edge banded strips (`alignment_diff.inc`), and 8-bit Hirschberg passes (`hb_block_pass_diff8()`) store differences from the cell above (Suzuki & Kasahara 2018), keeping values in 8 bits for DNA and 16 bits for BLOSUM62 at any sequence length. For validated peeled-edge equivalence-class score-only strips in checkpointed corridors, `alignment_adiag.inc` sweeps anti-diagonals in 64-row slabs (32-row slabs when pipelined across threads) with zero lazy-F loop, keeping the steady-state sweep wholly in SIMD registers and lowering `adiag_max()` to single-instruction `vpmaxsb` / `smax.16b`, while traceback strips and Lemma 4(1) replays stay on the contiguous-row striped kernel.
4. **Certified interior waypoint cuts with inverted disjoint-*k*-mer indexing (`alignment_cuts.c`):** Before matrix, linear-space, or wavefront global DP on similar pairs, an inverted hash table over `A`'s `|A|/k` disjoint *k*-mers backed by a 1-bit per-bucket prefilter streams `B` once (10–14× smaller than indexing all overlapping *k*-mers of `B`), builds a strictly monotone unique-anchor chain, runs a narrow banded Gotoh pilot, and certifies interior match cut points that every optimal path must cross (`> 0` strict margin for canonical `AUTO` traceback so Gotoh tie-breaking stays byte-identical; `>= 0` for `--wfa`, `--linear`, and `--scoreonly`). Small segments (`<= 64 × 64`) resolve in a stack-allocated scalar canonical kernel, reducing 1 Mb 1% global alignment to **84–127 ms in 10–11 MiB RAM** (and 1 Mb 0.1% to **46–50 ms in 10–11 MiB RAM**).
5. **Certified path-following corridors (`alignment_corridor.c`):** On divergent long alignments (such as 30–100 kb 8–10% ONT reads or 1 Mb at 5% divergence) where interior cuts do not certify and global Lemma 1 bands grow wide, `A` is partitioned into 512 bp disjoint pieces and each piece's exact minimum free-initial-`GAP_A` semi-global penalty in `B` is precomputed in parallel using an 8-mer pigeonhole prefilter paired with either a batched 16-bit SIMD candidate DP or a register-resident 2/4-piece Myers bit-parallel Levenshtein filter. Suffix sums of piece floors tightly prune each strip's active diagonal range around the true optimal path without dropping any optimal cell — preserving byte-identical canonical Gotoh traceback in `default` and keeping checkpoint storage strictly $O(m+n)$ in `--linear` and `--scoreonly`.
6. **Exact banding, 256 MiB checkpoint cap (banded and full-width), certified strip-replay windows, WFA sizing, and A\*PA seed narrowing:** Before filling a global matrix, a vectorised/bidirectional budgeted WFA score pass (or 12-mer sample guess) estimates the band width. Each strip is narrowed using the exact upper bound from the row above and tightened by seeds indexed via an $O(n)$ 11-bit LSD radix sort with repeat cutoffs and monotonic strip cursors (the gap-chaining seed heuristic of A\*PA), so each strip covers only the diagonals that an optimal path can use. Whenever a band or an unbanded full-width fill would exceed `min(RAM / 4, 256 MiB)`, only one strip's bytes are kept at a time (forward strips run score-only via `alignment_adiag.inc` when eligible) and visited strips are refilled during traceback inside a certified per-column score-bound window (`trace_strips_fill`), dropping 50 kb unrelated `default` RAM from 2,403 MiB to **63 MiB** while preserving exact canonical tie-breaking.
7. **Bidirectional wavefront alignment (`--wfa`, `--wfabudget`, `--scoreonly`):** On close pairs, trims empty wavefront diagonals, reuses a hoisted forward/reverse ring pool across divide-and-conquer levels, applies tightened termination bounds, uses 32-byte AVX2 or hybrid 8-byte GPR / 16-byte ARM64 NEON match extension, and finds breakpoints in $O(s)$ wavefront memory. Eligible affine `--scoreonly` runs also dispatch directly through similarity-gated (`hb_wfa_likely_similar()`) budgeted vectorised or bidirectional WFA.
8. **Parallel linear-space global alignment (`--linear`) with row reuse and 32-byte lanes:** Hirschberg / Myers-Miller seeded with certified interior cuts, certified path-following corridors (with an $O(m+n)$ checkpoint cap), and a budgeted WFA lower bound, running independent left and right recursive subproblems in parallel (`hb_diff_parallel()`) with area-proportional thread budgets, peeled-edge banded passes with A\*PA2 strip narrowing, single-pass fused 8-bit difference-encoded blocks (`HB_VL8 = 32` on both AVX2 and ARM64 NEON) and 16-bit relative blocks, two-level intermediate row reuse, and banded Myers bit-vector split rows for single-threaded unit-cost pairs.
9. **Length-bucketed inter-sequence batch SIMD (`alignment_batch.c`) & Ukkonen-banded Myers edit distance:** For regular-file `--scoreonly --file` / `--files` inputs, short pairs ($\le 2,048$ bp/aa) are grouped into up to 16 MiB chunks, bucketed by `(len_a, len_b)`, and scored 8 (NEON/SSE) or 16 (AVX2) pairs per SIMD vector in 16-bit lanes — using a dual-chain uniform kernel for DNA and a branchless padded table lookup for BLOSUM62/PAM matrices (up to **18.5× faster** at 1T on `pop-os`). Under unit costs (`0 / -1 / 0 / -1`), `--scoreonly` computes 64 cells per CPU word inside an exponential Ukkonen diagonal band (3.84 vs 5.91 ms against `edlib` at 50 kb 1% on `pop-os`).
10. **Certified exact banded Smith-Waterman, certified-window strip replay, and `--fastlocal`:** On large single-hit searches, a budgeted WFA lower bound certifies an exact diagonal band that preserves the optimal score, canonical end cell, and deterministic canonical traceback; otherwise forward and reverse $O(n)$-memory scans with lane-width hints locate the exact rectangle of the best hit (switching to periodic row checkpoints when it exceeds $2^{28}$ cells) and replay each strip inside a certified per-column score-bound window (`sw_follow_strips()`). Opt-in `--fastlocal` uses banded forward and reverse scans and reconstructs the sub-rectangle with BiWFA or Hirschberg, verified against the exact local score.
11. **Column-block, worker-pool, and batch threading:** Large single alignments split columns across a reusable per-aligner worker pool with 64-byte aligned sync state, lane-width-aware strip thresholds, bounded 512-`pause` spins, and a zero-overhead single-block fast path. File batches align independent pairs in parallel and emit them in exact input order.

To reproduce the `5 kb – 50 kb` Nucleics Align timings (best of 3 with GNU `time` at 10 ms resolution, without `--wfa`), see [`benchmarks/README.md`](../benchmarks/README.md) and [`benchmarks/run.sh`](../benchmarks/run.sh). The `pop-os` `5 kb – 1 Mb` millisecond tables (including `--wfa`) were timed directly on simulated DNA pairs (`seed=11`, substitutions + indels) using Python's `time.perf_counter()` and GNU `time -v`.
