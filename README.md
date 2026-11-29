# Forty-seven streams

A season-median kernel for Sentinel-2 watershed monitoring, measured on edge ARM boards (Raspberry Pi 5, Orange Pi 5 Pro / RK3588S, Jetson Nano).

The question is why the kernel runs below the memory roofline, and which fix recovers it.

One growing season is 47 scenes. The median reads all 47 for every pixel. Stored one plane per scene, that is 47 concurrent read streams (141 for the fused kernel that reads the raw bands). Their pitch is a power of two, so they also collide in the same cache sets.

The study separates the possible causes on a microbenchmark, then measures what each one costs the real kernel:
- **cache-set aliasing**: same-offset lines compete for the same cache sets;
- **TLB-set aliasing**: planes 2 MiB apart share their low page-number bits, so their translations compete for the same set of a set-associative TLB;
- **physical set conflicts**: when Linux hands out physically contiguous frames, the power-of-two spacing survives into physical addresses and the planes collide in physically indexed caches;
- **prefetch coverage**, fixed by software prefetch;
- **TLB capacity pressure**;
- **a residual** at compulsory traffic.

Padding each plane fixes all three set effects at once, so two factors separate them. A pad factorial: a 1-line pad moves cache sets but not TLB sets, a 64-line pad the reverse. A touch-order factor: the same pages first-touched in random order, which scatters the physical frames behind unchanged virtual addresses. A trace-driven cache/TLB model predicts, for every board, which counters each pad should change; the predictions are committed before the boards run.

On the x86 development host the power-of-two penalty (3× at 47 streams) is L2 set conflicts through page color, at 4 KB and 2 MB pages alike. Building the physical layout page by page shows that aligning the planes' L2 color bits reproduces the whole penalty, while contiguous frames with random colors cost nothing. Ordered first touch causes the crowding on this VM although the guest's frame numbers do not show it, most likely through the hypervisor's mapping; the boards, with no hypervisor, show what Linux's allocator does by itself. A smaller page-offset L1D-set effect appears only at 141 streams, and the model's predicted TLB-set effect does not appear. See `REPORT.md`.

`DESIGN.md` has the hypotheses, decision rules and run plan. `REPORT.md` has the results so far. `docs/predictions/` has the model's predictions.

## What is here

| Path | Contents |
|---|---|
| `src/` | C kernels, harness and microbenchmarks; NEON, AVX-512 and AVX2 paths |
| `src/k1_ndvi.c` | per-scene cloud mask + NDVI |
| `src/k2_median.c`, `src/k2_scalar.c` | temporal median: SIMD sorting networks (float32, int16), quickselects, fused raw-to-median kernels, all five layouts |
| `src/k3_gistar.c` | Getis-Ord Gi\* hotspots |
| `src/ceilings.c` | STREAM-style bandwidth, k-stream bandwidth, compute ceilings, branch penalty |
| `tools/framebench.c` | the k-stream on constructed physical layouts: frames chosen page by page with `mremap` (DESIGN §2e) |
| `src/e2e.c` | compressed COG tiles → inflate → predictor undo → layout → median → Gi\*, timed per stage |
| `src/sysinfo.c` | pinning, cpufreq residency, temperatures, hardware counters via `perf_event_open` |
| `tools/gen_network.py` | generates and verifies the median network (Batcher, 543 → 341 comparators) |
| `tools/run.sh` | the board runner: POSIX sh, pins clocks, logs power, restores state |
| `tools/check_asm.sh` | checks that the scalar kernels are really branchy, branch-free or scalar |
| `tools/gen_kstream.py`, `tools/kstream_ipb.py` | generates the k-stream loops; measures their instructions per byte from the disassembly |
| `tools/cachesim.c`, `tools/predict.py` | trace-driven cache/TLB model of the k-stream benchmark; predicted counters per board |
| `tests/` | correctness suite, k-stream loop check, and a test of every decision rule on synthetic runs |
| `python/reference.py` | NumPy definitions of every kernel; the harness checks against them |
| `python/analyze.py` | tables, figures and verdicts from the runs |
| `python/ee_parity.py` | Earth Engine parity check of the composite and Gi\* |
| `data/` | fetchers for the Sentinel-2 inputs (tile 40SGF, Nov 2024 – May 2025) |
| `third_party/` | libdeflate 1.24 (MIT) and zlib 1.3.1 (zlib license), decompression sources only |

## 1. Prepare the data (once, on any machine with Python)

```sh
pip install numpy rasterio
python data/fetch.py              # 47 scenes over a 2048 window + one full tile (~1.2 GB)
python data/subblock.py           # the 1024 study block (one COG tile)
python data/fetch_cog.py          # its compressed COG tiles, for the end-to-end run (~120 MB)
python python/make_refs.py        # NumPy references and Gi* inputs
python data/fetch.py --verify     # SHA-256 check against the pinned manifest
```

The data comes from the AWS open-data Sentinel-2 archive through the Earth Search STAC API. The manifests pin scene IDs and checksums, so every machine gets identical bytes.

## 2. Build

On a Linux machine with `gcc-aarch64-linux-gnu` installed:

```sh
make cross        # static binaries: build/a76 (Pi 5, RK3588S big), build/a55 (RK3588S little), build/a57 (Nano)
make              # native build for this machine
make check-asm    # disassembly checks of the scalar kernels
sh tests/check_all.sh build/gcc/bench                                # correctness, native
RUNNER=qemu-aarch64-static sh tests/check_all.sh build/a76/bench     # correctness, emulated NEON
python3 tests/test_analyze.py                                        # decision rules on synthetic runs
python3 tools/kstream_ipb.py build/a76/ceilings aarch64-linux-gnu-objdump --md   # loop instructions per byte
```

Every integer path matches the NumPy reference bit for bit, and float paths match to the stated tolerance.

## 3. Run on a board

Copy the repository, including `build/` and `data/w1024`, to the board, for example with `rsync -a`. Then:

```sh
sudo sh tools/run.sh --only tune      # day 1: prefetch distance per cluster (stored for later runs)
sudo sh tools/run.sh                  # tier 1, every cluster of this board (runs the correctness check first)
sudo sh tools/run.sh --tier 2         # tier 1 + tier 2
sudo sh tools/run.sh --thp always --only kstream,pads   # one boot: the 2 MB-page test
```

The runner:
- detects the core clusters;
- pins each cluster to its maximum frequency, and later to the low DVFS point;
- sets THP to `never` and pins the DRAM devfreq;
- runs Jetson `nvpmodel -m 0` and `jetson_clocks`;
- logs the board's power sensor;
- restores everything on exit.

Results go to `results/<board>-<core>-boot<id>-<time>/`. Repeat tier 1 after two more reboots. On the Pi 5, also boot once with 4 KB pages; those runs are labelled `pi5-a76-p4k` and analysed as their own cluster.

Board checks on day 1:
- `ls /sys/bus/event_source/devices/*/events | head` shows the PMU events. `rockchip_ddr` should be there on the Orange Pi; it needs a mainline kernel.
- `cat /sys/devices/system/cpu/cpufreq/policy*/scaling_available_frequencies` shows the frequency steps.
- Pi 5 page size: `getconf PAGESIZE`. The 4 KB-page boot is `kernel=kernel8.img` in `/boot/firmware/config.txt`.
- Start the USB-C meter log before the run. The runs carry epoch timestamps for alignment.

## 4. Analyse

```sh
python python/analyze.py results/     # results/analysis/summary.md, verdicts.json, fig_*.png
```

## 5. Earth Engine parity (needs an Earth Engine login)

```sh
earthengine authenticate && earthengine set_project YOUR_PROJECT
python python/ee_parity.py --data data/w1024
```

It checks which scenes Earth Engine has, how its median treats an even count, and how closely the Earth Engine composite and Gi\* match the kernels.
