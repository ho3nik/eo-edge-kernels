# Forty-seven streams

Why the season-median step of a Sentinel-2 watershed pipeline runs below memory bandwidth on small ARM boards (Raspberry Pi 5, Orange Pi 5 Pro with the RK3588S chip, Jetson Nano), and which data layout fixes it.

A growing season is 47 scenes, and the median reads all 47 for every pixel. Stored one image per scene, that is 47 concurrent read streams. The fused kernel, which starts from the raw bands, reads 141. The images sit exactly 2 MiB apart, a power of two, so the reads for one pixel all land in the same cache sets.

## Results so far

Measured on an x86 cloud VM. The ARM board runs come next. [REPORT.md](REPORT.md) has every number with its confidence interval.

- The power-of-two spacing cuts read bandwidth 3.1× at 47 streams, from 13.0 to 4.2 GB/s. At 141 streams the loss is 5.3×. Padding each image by 37 cache lines removes it.
- The cost is L2 set conflicts through page color. When the physical layout is built page by page, lining up only address bits 12–16 across the images reproduces the whole penalty. Contiguous memory with random colors costs nothing.
- My advance prediction, that the second-level TLB's sets caused it, was refuted by a padding experiment designed to test it.
- End to end, decompression takes 9× as long as the median, so the median is not where the pipeline spends its time.

## How the study works

A microbenchmark reads k streams with the kernel's spacing and varies one thing at a time. Two factors separate the candidate causes. Pads of different sizes, from 1 to 65 cache lines, move cache sets and TLB sets differently. Touching pages in random order scatters the physical frames while the virtual addresses stay the same. A third test builds the physical layout page by page with `mremap`. A trace-driven cache and TLB model predicts what each board's counters should show. Each hypothesis and decision rule was committed and git-tagged before the runs that test it ([DESIGN.md](DESIGN.md)). Every kernel is checked against a NumPy reference, bit for bit on the integer paths.

## Layout

| Path | Contents |
|---|---|
| `src/` | kernels (NDVI, temporal median, Getis-Ord Gi\*), the benchmark harness and the bandwidth microbenchmarks; NEON, AVX-512 and AVX2 |
| `tools/run.sh` | board runner: pins clocks, replicates every point across processes, logs power, restores state |
| `tools/framebench.c` | the microbenchmark on physical layouts chosen page by page |
| `tools/cachesim.c`, `tools/predict.py` | cache and TLB model; predicted counters per board in `docs/predictions/` |
| `python/analyze.py` | statistics, decision rules, tables and figures |
| `tests/` | correctness suite, and every decision rule checked on synthetic data |
| `data/` | fetchers for the Sentinel-2 inputs, with checksummed manifests |
| `results/` | raw runs from the development VM |
| `third_party/` | libdeflate 1.24 (MIT) and zlib 1.3.1 (zlib license), decompression sources only |

## Running it

```sh
# data, once: 47 scenes from the AWS open-data Sentinel-2 archive (about 1.3 GB)
pip install numpy rasterio
python data/fetch.py && python data/subblock.py && python data/fetch_cog.py
python python/make_refs.py && python data/fetch.py --verify

# build and check
make                                   # native build
make cross                             # static ARM binaries for the A76, A55 and A57
sh tests/check_all.sh build/gcc/bench  # every kernel against the reference
python3 tests/test_analyze.py          # every decision rule on synthetic data

# measure on each board, as root, then analyse
sudo sh tools/run.sh --only tune       # prefetch distance, once per board
sudo sh tools/run.sh                   # tier 1; repeat after two reboots
python3 python/analyze.py results/     # writes results/analysis/summary.md and the figures
```

A tier-1 run takes about 2 hours per core cluster and needs no attention. On the Pi 5, also boot once with 4 KB pages (`kernel=kernel8.img`); those runs are analysed as their own cluster. On the Orange Pi, the DRAM counters need a mainline kernel. One boot per board with `--thp always --only kstream,pads` adds the 2 MB-page test.

## Status

Built, checked and run end to end on the development VM. The four ARM core clusters, and the Earth Engine comparison in `python/ee_parity.py` (it needs an Earth Engine login), are still to run.
