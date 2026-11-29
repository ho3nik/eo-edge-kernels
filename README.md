# Forty-seven streams

Satellite-image code for small computers like the Raspberry Pi, and a study that found and fixed a 3× memory slowdown in it.

## What it does

The Sentinel-2 satellites photograph the same ground every few days. To get one cloud-free picture of a growing season, this code takes 47 photos and keeps the middle value (the median) of each pixel. It also computes NDVI, which measures how green the plants are, and Gi*, a statistic that finds hot spots. The kernels are written in C. Each has vector versions for ARM (NEON) and Intel (AVX2 and AVX-512) that process many pixels per instruction.

## Results

So far everything was measured on an x86 cloud machine. [REPORT.md](REPORT.md) explains each result, and [docs/full-results.md](docs/full-results.md) has every number with its confidence interval.

1. A hidden 3× slowdown. The 47 photos sat exactly 2 MiB apart in memory. In a benchmark that reads memory the way the median does, that spacing cut read speed from 13.0 to 4.2 GB/s. With 141 images (three color bands per photo) it was 5.3× slower.
2. A tiny fix. Leaving a 2.3 KB gap (37 cache lines) after each photo brings back full speed. It costs 0.1% more memory.
3. The exact cause. The L2 cache works like a wall of lockers where each address may use only one row, picked by a few bits of the address. Photos exactly 2 MiB apart can all land in the same row. A row on this chip holds 16 items, so the 47 photos keep pushing each other out. To prove it, I built memory layouts page by page. Matching just 5 address bits across the photos recreates the whole slowdown. Whether the memory is contiguous barely matters.
4. Checked against a reference. All 52 kernel and layout combinations match a NumPy reference on x86 and on three ARM builds run under emulation. The integer results are bit-exact. Decoding all 141 compressed image tiles gives identical bytes on all four builds.
5. Predictions written down first. Each hypothesis and its pass/fail rule was committed and tagged in git before the experiment that tests it. One of my predictions failed its test: I expected the TLB (the cache of address translations) to cause the slowdown. The report says so.

## Status

Built, checked and run end to end on the cloud machine. The runs on the ARM boards come next: Raspberry Pi 5, Orange Pi 5 Pro and Jetson Nano. The scripts for them are ready.

## What's where

- `src/`: the kernels and the memory benchmarks
- `tools/`: the board runner and the page-by-page layout benchmark
- `python/`: statistics, figures and the pass/fail rules
- `tests/`: correctness checks
- `data/`: scripts that download the Sentinel-2 photos (about 1.3 GB)
- `results/`: raw runs
- [DESIGN.md](DESIGN.md): the questions, methods and pre-registered rules

## Run it

```sh
pip install numpy rasterio
python data/fetch.py && python data/subblock.py && python data/fetch_cog.py && python python/make_refs.py
make                                   # or: make cross, for ARM boards
sh tests/check_all.sh build/gcc/bench  # check every kernel against the reference
sudo sh tools/run.sh                   # measure, about 2 hours per core type
python3 python/analyze.py results/     # tables and figures
```
