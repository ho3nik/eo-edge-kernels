# EARTH OBSERVATION EDGE KERNELS

Per-pixel satellite-image kernels for small ARM boards, and a cache problem that the operating system makes worse.

## Summary

My watershed-monitoring project builds a cloud-free vegetation map for each growing season. For every pixel it takes all the Sentinel-2 satellite images of the season (47 in the test area), works out how green the plants are in each one (NDVI, a standard vegetation index), and keeps the middle value, the median. The median throws out most clouds.

This repository rewrites that step in C for small ARM boards and measures it on an Orange Pi 5 Pro. The main result:

- Storing the 47 images exactly 2 MiB apart makes the median kernel 2.2 to 2.7 times slower than it needs to be.
- Much of that slowdown comes from how Linux places memory pages, not from the program alone.
- A 2.3 KB gap after each image removes it, for 0.1% more memory.

Every result here held across three separate boots of the board, and the pass/fail rules were committed to git before the runs.

## The problem in one chart

![Read speed for 1 to 141 images at once, with and without the gap](docs/figures/board_bandwidth_a76.png)

The kernel reads the same pixel from every image, so it reads many images at once. This test does the same thing: it reads k images at once, 16 bytes from each in turn. The orange line stores the images exactly 2 MiB apart. The blue line adds a 2.3 KB gap after each one. With one or two images the two lines match. From four images on, the orange line falls behind. At the 47 images of the real workload it reads 7.2 times slower. These numbers come from the board's four fast cores.

## Why it happens

A cache is a small, fast memory next to the processor. Think of it as a wall of lockers where each piece of data may only go into one row, picked by a few bits of its memory address. Data whose addresses are exactly a large power of two apart, such as 2 MiB, get the same bits and land in the same row. A row holds only a few items, so the 47 images keep throwing each other out while most of the cache sits empty. These are called conflict misses.

The larger caches pick the row from the physical address, the actual location in the memory chips. A program only sees virtual addresses. The operating system decides which physical frame holds each 4 KB page of the program. If Linux scattered the pages at random, the images would spread across many rows. It doesn't. When a program fills its memory front to back, Linux mostly hands out neighboring frames: on this board, 88 to 93% of pages sat right after the previous one. So part of the 2 MiB pattern survives into the physical addresses, and more images collide in the same rows. In the median kernel's memory, every image ended up in the same group of rows.

![Slowdown with pages written in order and in random order](docs/figures/board_page_order_a76.png)

To test this, the benchmark first writes the same memory either front to back or in random order. The program's addresses stay the same, and only the physical frames change. On one fast core, at 47 images, the slowdown drops from 9.8 times to 2.3 times when the frames are scattered. The processor's own event counters agree. With neighboring frames, the second-level (L2) cache has to refill 8.7 times more lines.

The slowdown that remains comes from the address bits inside each 4 KB page. Every image shares those bits wherever Linux puts it, and they choose most of the row in the smallest (L1) cache. No page placement can change them. Only the gap does.

My first guess was the TLB, the small cache that remembers where each page lives. I committed that guess to git before the experiment. On the fast cores the measurements ruled it out at 47 images. On the small cores it plays a part.

## What it means for the real code

Table 1. How much faster the median kernel runs than with the images exactly 2 MiB apart. Each range covers one and four threads; [REPORT.md](REPORT.md) has the intervals.

| Change | Fast cores (Cortex-A76) | Small cores (Cortex-A55) |
|---|---|---|
| A 2.3 KB gap after each image | 2.2–2.4× | 2.6–2.7× |
| No gap, but pages written in random order | 1.9–2.3× | 1.9× |
| Each pixel's 47 values stored together | 3.5–4.6× | 5.4–5.7× |

The gap helps the real kernel on both kinds of core. Scattering the pages without any gap gets most of the way there, which shows how much of the cost is page placement. Storing each pixel's 47 values next to each other avoids the strided reads altogether and is fastest. The fused kernel, which also computes NDVI and so reads 141 planes (two bands and a cloud mask for each date), gains 1.6 to 2.2 times from the gap.

![The median kernel's speed for each memory layout on the fast cores](docs/figures/fig_ladder_rk-a76.png)

In this chart, pow2 is the images exactly 2 MiB apart, pad adds the gap, and blk stores each pixel's values together. "+pf" adds software prefetching, which asks the processor to load data before the code needs it. It helps the small cores (1.8 times on top of the gap) more than the fast ones (1.1 times).

## How I made sure the numbers hold

- I ran everything three times, rebooting the board in between. In each boot, every benchmark point ran in 8 separate processes and every kernel setting in 5, in random order.
- The results are medians. The intervals come from resampling boots and then processes; with three boots they are about the spread between boots.
- Every prediction and pass/fail rule was committed and tagged in git before the runs that test it.
- Every kernel matches a NumPy reference, bit for bit on the integer paths: 52 of 52 checks on every boot.
- The clock speeds were fixed. Runs where the chip slowed itself down from heat were thrown out: 59 of 4,774 in the first boot, and none after I added a fan.
- One pre-registered check failed. It compares the benchmark with a plain read loop. On the small cores, which run instructions strictly in order, the benchmark's loop puts each load right before the instruction that uses it, so the core waits on every load and reads 25% slower than the plain loop. I report the small cores' benchmark numbers but don't count them as confirmed. Their conclusions rest on the real kernels and the event counters.

## The board

The Orange Pi 5 Pro has a Rockchip RK3588S chip with four Cortex-A76 cores at 2.256 GHz and four Cortex-A55 cores at 1.8 GHz. Each A76 core has a 64 KB L1 data cache and a 512 KB L2. Each A55 core has a 32 KB L1 data cache and a 128 KB L2. All eight share a 3 MB L3. It ran Linux 6.1.43 with 4 KB pages.

## Before the board: an x86 cloud machine

The same benchmark first ran on an x86 cloud virtual machine, where the slowdown at 47 images was 3.1 times. There I placed the memory pages by hand and showed that matching five address bits across the images brings the whole slowdown back. The [report](REPORT.md) covers that work too.

## If you store image stacks

- Don't make the distance between images a power of two. Add an odd number of 64-byte cache lines; 37 lines (2.3 KB) works here.
- Or store each pixel's values next to each other.
- Don't count on the operating system to spread your pages for you.
- When you benchmark, note whether your buffers were filled front to back. It can change the result several times over.

## Run it

```sh
pip install numpy rasterio
python data/fetch.py && python data/subblock.py && python data/fetch_cog.py && python python/make_refs.py
make                                   # or make cross, for ARM boards
sh tests/check_all.sh build/gcc/bench  # check every kernel against the reference
sudo sh tools/run.sh                   # measure; about 9 hours per boot on the Orange Pi 5 Pro
python3 python/analyze.py results/rk-a*-boot* --out results/analysis-rk3588   # tables and figures
sudo sh tools/run_v64.sh               # DESIGN §2f: one boot of the frame-map runs; start right after boot
python3 python/analyze_v64.py results/v64 --out results/analysis-v64
```

## What's in the repository

- `src/`: the C kernels and benchmarks
- `python/`: the analysis and the NumPy reference
- `tools/`: the run script, the cache model and the code generators
- `tests/`: the correctness checks
- `results/`: every raw run, with the board's tables and figures in `results/analysis-rk3588/`
- `docs/`: the full results, the figures and the model's predictions

## Read more

- [REPORT.md](REPORT.md): the results in plain words
- [docs/full-results.md](docs/full-results.md): every number with its interval
- [results/analysis-rk3588/summary.md](results/analysis-rk3588/summary.md): the board's generated tables
- [DESIGN.md](DESIGN.md): the plan and the pass/fail rules, written before the experiments
