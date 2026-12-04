# EARTH OBSERVATION EDGE KERNELS

Per-pixel satellite-image kernels for small ARM boards, and a cache problem whose size depends on how Linux hands out memory.

## Summary

My watershed-monitoring project builds a cloud-free vegetation map for each growing season. For every pixel it takes all the Sentinel-2 satellite images of the season (47 in the test area), works out how green the plants are in each one (NDVI, a standard vegetation index), and keeps the middle value, the median. The median throws out most clouds.

This repository rewrites that step in C for small ARM boards and measures it on an Orange Pi 5 Pro. The main results:

- Storing the 47 images exactly 2 MiB apart made the median kernel up to 3.4 times slower than it needed to be. How much slower depended on the state of Linux's free memory when the program started. In the first hour or so after boot the cost was 2.7 to 3.4 times. After free memory had been broken into small pieces it was 1.0 to 1.5 times.
- With a 2.3 KB gap after each image, which costs 0.1% more memory, the kernel's time changed by less than 10% between memory states.
- The cost came from the input image stack. Writing only that buffer in random order gave the whole gain that writing every buffer in random order gave.

I ran two sets of experiments on the board, each on three separate boots, and committed the pass/fail rules to git before each set. Four of the second set's six tests failed at least one of their marks. [REPORT.md](REPORT.md) says what each failure changes.

## The problem in one chart

![Read speed for 1 to 141 images at once, with and without the gap](docs/figures/board_bandwidth_a76.png)

The kernel reads the same pixel from every image, so it reads many images at once. This test does the same: it reads k images at once, 16 bytes from each in turn. The orange line stores the images exactly 2 MiB apart, and the blue line adds a 2.3 KB gap after each one. From four images on, the orange line falls behind. At the 47 images of the real workload it reads 7.2 times slower. These numbers come from the board's four fast cores, in the first set of runs.

## It depends on the state of memory

![Slowdown at 47 images in four memory states](docs/figures/board_states_a76.png)

In the second set of runs, each boot put the memory through four states, one after the other:

- fresh: the first measurements, starting 1 to 2 minutes after boot;
- late: about 45 minutes after boot, after the fresh runs;
- fragmented: the page cache was filled with files, then a helper program took 80% of the free memory, wrote it, and gave back a random half of it page by page, so free memory was left in small pieces;
- released: the helper exited and the page cache was dropped.

The figure shows the slowdown at 47 images; points pool the three boots and bars span the boots. On the four fast cores, memory written front to back read 9.6 times slower without the gap in the fresh state, 9.0 times in the late state, 1.8 times in the fragmented state and 5.3 times after release. Written in random order, it read 1.8 times slower in every state. One fast core gave larger numbers (14.7, 13.1, 2.5 and 7.1 times, and 2.45 in random order), but one core fails a check that compares the benchmark with a plain read loop, so the four-core numbers are the safer ones. Because every boot went through the states in the same order, the state is mixed up with time since boot and with what ran before.

## Why it happens

A cache is a small, fast memory next to the processor. Think of it as a wall of lockers where each piece of data may only go into one row, picked by a few bits of its memory address. Data whose addresses are exactly a large power of two apart, such as 2 MiB, get the same bits and land in the same row. A row holds only a few items, so the 47 images keep throwing each other out while most of the cache sits empty. These are called conflict misses.

The larger caches pick the row from the physical address, the actual location in the memory chips. A program only sees virtual addresses. The operating system decides which physical frame holds each 4 KB page of the program, and Linux doesn't try to spread pages over the rows. Soon after boot, a program that fills its memory front to back mostly gets neighboring frames: 99% of the read test's pages sat right after the previous one. Then images 2 MiB apart keep the same row bits physically too.

I measured the crowding directly. Each process read the frame of every page from `/proc/self/pagemap` and computed M2, the share of image lines whose row in the L2 cache receives more of the images' lines than it has places (8 on the fast cores). M3 is the same for the shared L3 cache. In the fresh state's timing runs, at 47 images, writing front to back gave M2 = 0.98 and M3 = 0.94, and writing in random order gave 0.01 and 0.00. In the fragmented state, writing front to back gave 0.01 and 0.00 too, and the slowdown was the same as with random order. After release M2 was 0.81, M3 0.42 and the slowdown 7.1 times. The L2 cache's refill counter rose with M2 (rank correlation 0.87 over the front-to-back runs of all states, 0.70 without the fragmented state).

The benchmark can also place each page by hand in a frame of a chosen row group, using the `mremap` system call. With every image's pages in the same L2 and L3 row groups, the read at 47 images was 14.7 times slower, as slow as front-to-back writing in the fresh state. With only the L2 row groups shared it was 5.1 times slower. With random frames it was 2.3 times slower, the same as random-order writing in the same tool. So crowding the rows is enough to cause a slowdown of this size, at least in this one-stripe test, which I had not registered.

Two registered checks failed here. Across the stripes of each buffer, the stripes with more crowding should have read slower, and the rank correlation was 0.43 to 0.59, below the mark of 0.7. As registered, I withdraw crowding as the explanation of the read test's slowdown and report the frame maps as measurements. And the calibration of the event counters failed on the small cores, so I use the counters only to show that refills rise, not to say which cache refills.

My reading of the slowdown that remains with random order, which I did not register as a test: it fits the address bits inside each 4 KB page, which every image shares wherever Linux puts it. In the first set of runs, a gap of a single 64-byte line recovered 93% of what the full gap recovered with random order, and a gap of exactly one page recovered 4%. Only a gap changes those bits.

## What it means for the real code

Table 1. The median kernel's time on one core, in milliseconds, in the second set of runs. Medians over three boots.

| Memory state | Minutes after boot | Fast core, 2 MiB apart | Fast core, with gap | Small core, 2 MiB apart | Small core, with gap |
|---|---|---|---|---|---|
| Fresh | 14–33 | 249 | 74 | 1119 | 412 |
| Late | 53–64 | 238 | 72 | 1117 | 410 |
| Fragmented | 72–84 | 87 | 68 | 565 | 410 |
| Released | 87–99 | 195 | 71 | 1059 | 409 |

With the gap the kernel ran at nearly the same speed in every state. Without it, its time on one fast core changed 2.9 times over between states. On four fast cores it took 92 ms without the gap and 27 ms with it in the fresh state, and 25 and 26 ms in the fragmented state.

The kernel has several large buffers: the stack of 47 images and the arrays it works in and writes to. Writing only the image stack in random order made the kernel as fast as writing every buffer in random order. Writing every buffer except the stack in random order changed nothing. On one fast core, the gap and random order together were 9% faster than the gap alone in the fresh state and just over 6% faster in the late state, beyond the 6% I had registered as a tie.

In the first set of runs, storing each pixel's 47 values next to each other was faster still: 3.5 to 4.6 times faster than 2 MiB apart on the fast cores and 5.4 to 5.7 times on the small ones. The fused kernel, which also computes NDVI and so reads 141 planes (two bands and a cloud mask for each date), gained 1.6 to 2.2 times from the gap.

## How I made sure the numbers hold

- Two sets of runs, each on three boots of the board: 1 to 3 December, about 9 hours per boot, and 4 December, about 1.7 hours per boot starting right after boot. Within each boot, every benchmark point ran in 6 to 8 separate processes and every kernel setting in 5, in random order.
- The results are medians. The intervals come from resampling boots and then processes; with three boots they are not confidence intervals and can be wider than the spread between boots, so I also give the per-boot values.
- Every prediction and pass/fail rule was committed and tagged in git before the runs that test it: `prereg-v63` for the first set and `prereg-v64` for the second.
- Every kernel matches a NumPy reference, bit for bit on the integer paths: 52 of 52 checks on every boot of both sets.
- The clock speeds were fixed. Runs where the chip slowed itself down from heat were thrown out: 59 of 4,774 in the first boot, and none after I added a fan. In the second set, each process also locked its memory and read its frames before and after timing. No frame moved.
- One check of the first set failed: on the small cores, which run instructions strictly in order, the benchmark's read loop ran 25% slower than a plain read loop. Their conclusions rest on the real kernels.

## The board

The Orange Pi 5 Pro has a Rockchip RK3588S chip with four Cortex-A76 cores at 2.256 GHz and four Cortex-A55 cores at 1.8 GHz. Each A76 core has a 64 KB L1 data cache and a 512 KB L2. Each A55 core has a 32 KB L1 data cache and a 128 KB L2. All eight share a 3 MB L3. The board has 8 GB of memory. It ran Linux 6.1.43 with 4 KB pages and no transparent huge pages.

## If you store image stacks

- Don't make the distance between images a power of two. A gap of 37 cache lines (2.3 KB) worked here in every memory state; I tested too few other gap sizes to give a general rule.
- Or store each pixel's values next to each other.
- Don't count on the operating system to spread your pages, or to crowd them. The same program ran almost three times faster or slower depending on what had run before it.
- When you benchmark, note whether your buffers were filled front to back and which frames they got (for example their contiguity). `/proc/buddyinfo` helps but does not show the order of the free lists. Either can change the result several times over.

## Run it

```sh
pip install numpy rasterio
python data/fetch.py && python data/subblock.py && python data/fetch_cog.py && python python/make_refs.py
make                                   # or make cross, for ARM boards
sh tests/check_all.sh build/gcc/bench  # check every kernel against the reference
sudo sh tools/run.sh                   # first set: about 9 hours per boot on the Orange Pi 5 Pro
python3 python/analyze.py results/rk-a*-boot* --out results/analysis-rk3588   # its tables and figures
sudo sh tools/run_v64.sh               # second set: one boot; start it within 5 minutes of booting
python3 python/analyze_v64.py results/v64 --out results/analysis-v64          # its tables and figure
python3 python/paper_numbers.py                                                # per-boot values and the rest
python3 python/paper_figure.py                                                 # the states figure below
```

## What's in the repository

- `src/`: the C kernels and benchmarks
- `python/`: the analysis and the NumPy reference
- `tools/`: the run scripts, the frame-placement and calibration tools, the cache model and the code generators
- `tests/`: the correctness checks
- `results/`: every raw run. The first set's tables and figures are in `results/analysis-rk3588/` and the second set's in `results/analysis-v64/`. The second set's frame maps are packed per boot in `results/v64/framemaps-boot*.tar.xz`.
- `docs/`: the full results, the figures and the model's predictions

## Read more

- [REPORT.md](REPORT.md): the results in plain words, including the first experiments on an x86 cloud machine
- [docs/full-results.md](docs/full-results.md): every number of the first set with its interval
- [results/analysis-rk3588/summary.md](results/analysis-rk3588/summary.md) and [results/analysis-v64/summary.md](results/analysis-v64/summary.md): the board's generated tables, and [results/analysis-v64/paper_numbers.md](results/analysis-v64/paper_numbers.md): per-boot values, free memory and the other numbers they leave out
- [DESIGN.md](DESIGN.md): the plan and the pass/fail rules, written before the experiments
