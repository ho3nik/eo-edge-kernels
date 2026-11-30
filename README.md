# EARTH OBSERVATION EDGE KERNELS
# Forty-seven streams

My watershed-monitoring project runs on Google Earth Engine. For every pixel it takes all the Sentinel-2 photos from one growing season (47 in the test area here), works out how green the plants are in each one (NDVI), and keeps the middle value. The middle value throws out most clouds.

This repo rewrites that step in C so it can run on small boards like the Raspberry Pi 5. Then it digs into why reading the photos was much slower than it should be.

## What I found

Storing the 47 photos back to back, exactly 2 MiB apart, makes reading them about 3× slower: 4.2 GB/s instead of 13.0. With 141 images it's 5.3× slower. A 2.3 KB gap after each photo fixes it, for 0.1% more memory. In the full kernel, which reads 141 images, the gap gives a 1.6× speedup.

The cause is the L2 cache. Think of it as a wall of lockers where every address may only use one row, picked by a few bits of the address. Photos exactly 2 MiB apart can all end up in the same row. A row has 16 lockers, so 47 photos keep pushing each other out. To check this, I placed the photos' memory pages by hand. Matching just 5 address bits across the photos brought the whole slowdown back.

My first guess was the TLB, the cache of address translations. I committed that guess to git before running the test, and the test showed it was wrong.

Every kernel matches a NumPy reference, bit for bit on the integer paths. That holds on x86 and on three ARM builds run under emulation.

## Status

So far everything ran on an x86 cloud machine. The Raspberry Pi 5, Orange Pi 5 Pro and Jetson Nano are next.

## Read more

- [REPORT.md](REPORT.md): the results in plain words
- [docs/full-results.md](docs/full-results.md): every number with its confidence interval
- [DESIGN.md](DESIGN.md): the plan and the pass/fail rules, written before the experiments

The C kernels are in `src/`, the analysis is in `python/`, and the raw runs are in `results/`.

## Run it

```sh
pip install numpy rasterio
python data/fetch.py && python data/subblock.py && python data/fetch_cog.py && python python/make_refs.py
make                                   # or make cross, for ARM boards
sh tests/check_all.sh build/gcc/bench  # check every kernel against the reference
sudo sh tools/run.sh                   # measure, about 2 hours per core type
python3 python/analyze.py results/     # tables and figures
```
