# Report

This is the plain-language write-up. Every number of the first set of board runs with its interval, and every test, including the ones that failed or came out inconclusive, is in [docs/full-results.md](docs/full-results.md). The board's generated tables are in [results/analysis-rk3588/summary.md](results/analysis-rk3588/summary.md) for the first set and [results/analysis-v64/summary.md](results/analysis-v64/summary.md) for the second. [results/analysis-v64/paper_numbers.md](results/analysis-v64/paper_numbers.md) adds the per-boot values and the other numbers the summaries leave out.

## What I was trying to find out

My watershed-monitoring pipeline builds a cloud-free vegetation map for each growing season. For every pixel it takes NDVI, a measure of how green the plants are, from each satellite image of the season, and keeps the middle value, the median. In the test area a season has 47 images. I rewrote that step in C for small ARM boards. Reading 47 images at once turned out to be much slower than reading a few, so I set out to find out why.

I first studied the problem on an x86 cloud machine. Then I ran two sets of experiments on an Orange Pi 5 Pro, each on three boots of the board. The first set, from 1 to 3 December, measured the slowdown and what changes it. The second, on 4 December, recorded the physical location of every page of memory, put the memory through four states, and tested which of the kernel's buffers matters.

In short, storing the images exactly 2 MiB apart made the real median kernel 2.7 to 3.4 times slower than with a 2.3 KB gap after each image in the first hour or so after boot. How large the cost was depended on the state of Linux's free memory. After free memory had been broken into small pieces, the cost almost vanished. After that memory was released, part of it came back. With the gap, the kernel ran at the same speed in every state. Between memory states, the cost rose and fell with how crowded the cache sets were, which I computed from the physical frames Linux handed out, and putting every image's pages on one L3 color by hand gave a slowdown as large as the read test's, in a one-stripe test I had not registered. A registered test of crowding against speed within each buffer failed, though, so I don't claim that crowding explains the read test's slowdown.

None of this is a new phenomenon. Power-of-two spacing has been known to cause cache conflicts for a long time, and padding is a standard compiler fix for it (Rivera and Tseng, PLDI 1998). Kessler and Hill showed in 1992 how the physical page that data lands on decides which cache sets it uses (ACM TOCS). They also evaluated "page coloring", an older placement from MIPS systems that gives each page a frame with the same cache-set bits as its virtual address. Linux's neighboring frames can do part of the same thing by accident: soon after boot, with the memory written front to back, 97% of the read test's image lines and every line of the median kernel's input sat in over-full L2 sets. What I did is measure what this costs the pipeline on a real embedded board, and how much it depends on the state of the system.

## The board

The Orange Pi 5 Pro has a Rockchip RK3588S chip with four fast Cortex-A76 cores at 2.256 GHz and four small Cortex-A55 cores at 1.8 GHz. Each A76 core has a 64 KB L1 data cache and a 512 KB L2. Each A55 core has a 32 KB L1 data cache and a 128 KB L2. All eight cores share a 3 MB L3. The board has 8 GB of memory and a 3.9 GB compressed swap area in memory, of which the runs used at most 1.25 MB. It ran Linux 6.1.43 with 4 KB pages and no transparent huge pages. The clock speeds were fixed at their maximum, and any run during which the chip slowed itself down from heat was thrown out. That happened to 59 of 4,774 runs in the first boot, and to none after I added a fan.

## The slowdown

![read speed against the number of images read at once](docs/figures/board_bandwidth_a76.png)

The benchmark reads k images at once, 16 bytes from each in turn, the way the median does. The orange line has the images exactly 2 MiB apart. The blue line adds the 2.3 KB gap, which is 37 cache lines of 64 bytes. The chart shows the four fast cores working together, in the first set of runs.

With one or two images the two lines match. From four images on, the orange line falls behind. At 32 images it reads 7.9 times slower. At the workload's 47 images it reads 7.2 times slower [6.4, 7.8]. Numbers in brackets are bootstrap intervals over the three boots; with three boots they are not confidence intervals, and they can be wider than the spread between boots. The blue line slows down too as k grows, but it stays within 2.7 times of its single-image speed. In the second set, a few minutes after boot, the same point read 9.6 times slower. The section on memory states below shows why the number moves.

## Why: Linux's page placement

A cache is split into sets, and each 64-byte line of data can only go into one set, picked by some bits of its address. The L1 cache picks its set from the address the program sees, the virtual address. The larger caches pick their sets from the physical address, the actual location in the memory chips, and the operating system decides which physical frame holds each page of the program.

Images exactly 2 MiB apart share every set bit of their virtual addresses. Whether they also share them physically depends on the frames Linux hands out. So the benchmark first writes its memory in one of two orders: front to back, as programs normally fill an array, or in random order. The program's addresses stay the same in both. I read the frames back from `/proc/self/pagemap`.

![the slowdown with pages written in order and in random order](docs/figures/board_page_order_a76.png)

In the first set, written front to back, 88% of the pages on the A76 runs sat right after the previous page in physical memory (93% on the A55), so images 2 MiB apart can keep the same set bits physically too. On one fast core at 47 images, the slowdown was 9.8 times with the pages in order and 2.3 times with them scattered.

The event counters, which count what the hardware does, rose with the page order. With the pages in order, the A76's L2 refill counter counted 8.7 times more refills [8.3, 8.9] than with them scattered, and its L3 refill counter 4.2 times more. On the A55 the L2 counter barely changed (1.1 times) while the L3 counter rose 2.9 times. The second set checked these counters against tests with known answers, and the check failed on the A55. By the rule I had registered, I use the counters only to show that refills rise, not to say which cache refills.

## The part page placement can't fix

![bandwidth recovered by gaps of 1, 37 and 64 cache lines](docs/figures/fig_pads_rk-a76.png)

Even with scattered pages, a 2.3 times slowdown remained on one fast core in the first set. Two more gap sizes show where it lives.

- A 1-line gap moves each image to a different cache set but keeps it in the same TLB set. (The TLB is the small cache that remembers where each page lives.)
- A 64-line gap, exactly one page, moves the images to different pages but keeps the address bits inside the page aligned.

With scattered pages at 47 images, the 1-line gap recovers 93% of what the full gap recovers, and the 64-line gap recovers 4%. So at 47 images the TLB isn't the cause on the fast cores, because all 47 pages fit in their 48-entry first-level data TLB, and the rest of the slowdown comes from the address bits inside the page (bits 6 to 11). Those bits make up most of the A76's L1 set number and part of its L2 set number, and they are the same for every image wherever Linux puts it. Only a gap changes them.

The second set also tested which address picks the L1 set above the page offset. Lines that matched only in virtual address bits 12 and 13 crowded one set of the A76's L1 and missed on almost every read (0.999 refills per read). Lines that matched only in the physical bits did not miss (0.000). So the A76's L1 set comes entirely from the virtual address, which images 2 MiB apart share wherever their pages sit. (This test reads the L1 refill counter, and the A76 passed that counter's check.)

Before the experiments I predicted that the TLB was the cause. I committed that prediction to git, and on the fast cores it was wrong. On the small cores, by contrast, the 1-line gap recovers only 32% with scattered pages, so there the TLB does play a part.

## The real kernels

Table 1. Speedup over the 2 MiB layout in the first set, with bootstrap intervals over three boots.

| Kernel | Cores | Threads | With the gap | Pages scattered, no gap | Each pixel's dates stored together |
|---|---|---|---|---|---|
| Median, 47 images | A76 | 1 | 2.38 [1.96, 2.55] | 1.91 [1.58, 1.97] | 3.53 [2.90, 3.70] |
| | A76 | 4 | 2.22 [1.75, 2.44] | 2.27 [1.79, 2.42] | 4.62 [3.63, 4.92] |
| | A55 | 1 | 2.57 [2.44, 2.66] | 1.87 [1.77, 1.94] | 5.42 [5.13, 5.61] |
| | A55 | 4 | 2.74 [2.69, 2.81] | 1.90 [1.86, 1.94] | 5.66 [5.52, 5.80] |
| Fused NDVI and median, 141 images | A76 | 1 | 1.61 [1.55, 1.74] | 1.20 [1.15, 1.29] | 3.22 [3.07, 3.40] |
| | A76 | 4 | 1.78 [1.69, 1.93] | 1.32 [1.25, 1.44] | 3.67 [3.47, 3.99] |
| | A55 | 1 | 1.91 [1.83, 2.11] | 1.19 [1.14, 1.31] | 3.04 [2.92, 3.34] |
| | A55 | 4 | 2.18 [2.03, 2.34] | 1.26 [1.18, 1.35] | 3.51 [3.35, 3.76] |

The slowdown survives in the real kernels. On the median kernel, scattering the pages with no gap saves 82% of the time the gap saves on one fast core. On four fast cores the two speedups are the same within the boot spread (2.27 and 2.22 times). On the small cores it saves about three quarters. Storing each pixel's dates together avoids the strided reads altogether and is the fastest layout. The fused kernel computes NDVI from two bands and a cloud mask for each date, so it reads 141 planes, and it gains less from scattered pages. The second set ran the median kernel again, in six layouts and four memory states (below).

![the median and fused kernels for each layout on the fast cores](docs/figures/fig_ladder_rk-a76.png)

In this chart pow2 is the 2 MiB layout, pad adds the gap, blk stores each pixel's dates together, and "+pf" adds software prefetching, which asks the processor to load data before the code needs it. Prefetching adds 1.8 times on top of the gap on the small cores and 1.1 times on the fast ones.

## The small cores

The A55 cores run instructions strictly in order, and that matters for one of the pre-registered checks. The check compares the benchmark reading a single image with a plain read loop, and requires the two to be within 10% of each other. On the fast cores the check passes with four threads (0.91) and narrowly fails with one (1.11), for a reason I haven't found. On the small cores it fails at 0.75. The check only gates the slowdown verdicts. The touch-order verdicts compare two slowdowns measured with the same loop, so they stand, and on both kinds of core they call the effect physical at every image count.

The reason is in the machine code. To keep the 16-byte reads from being merged, the benchmark's loop puts each load right before the add that uses its value. An out-of-order core like the A76 hides that. An in-order core waits on every load. The plain loop issues eight loads before it uses any of them. So I report the small cores' benchmark numbers, but I don't count them as confirmed, and their conclusions rest on the real kernels.

## The second set: memory states, frame maps and the kernel's buffers

The first set left four questions open. Does cache crowding, measured over the whole buffer, go with the slowdown? Does the slowdown depend on the state of Linux's page allocator? Which of the median kernel's buffers carries the gain from random order? Do the event counters count what their names say? I wrote six experiments and their pass marks into [DESIGN.md](DESIGN.md) §2f and tagged them `prereg-v64` on 3 December. That was after the first set, so I chose the memory states knowing its results, and before any run of the second set.

Each boot ran all six experiments in about 1.7 hours, starting 1 to 2 minutes after boot. Every process locked its memory, read the physical frame of every page before and after timing, and saved the kernel's free-memory statistics first. No frame moved during timing and no process was throttled. The analysis used 2,745 processes.

To measure crowding I use two numbers. M2 is the share of image lines whose L2 set receives more of the images' lines than the set has ways (places), counting the lines that the read test reads together. M3 is the same for the shared L3. On the A76, the L2 has 1,024 sets of 8 ways and the L3 has 4,096 sets of 12 ways. Contiguity is the share of pages that sit right after the previous page in physical memory.

### Experiment 1: the read test's frame map

One fast core, fresh state, both write orders, timing runs (the counter runs came later, from 32 minutes after boot, and their buffers had lower M3, 0.69 to 0.88):

| Images | M2, in order | M2, random | M3, in order | Slowdown, in order | Slowdown, random |
|---|---|---|---|---|---|
| 16 | 0.96 | 0.00 | 0.91 | 4.77 | 1.71 |
| 24 | 0.97 | 0.00 | 0.91 | 9.75 | 2.94 |
| 32 | 0.97 | 0.00 | 0.93 | 19.34 | 2.98 |
| 47 | 0.98 | 0.01 | 0.94 | 14.71 | 2.45 |
| 64 | 0.97 | 0.04 | 0.94 | 10.45 | 2.07 |
| 141 | 0.98 | 0.65 | 0.94 | 11.09 | 2.36 |

Written front to back, 99% of pages followed the previous one, and almost every image line sat in an over-full set at every image count. Written in random order, almost none did. The exception is 141 images: 141 lines spread over the L2's 16 page colors overfill its sets even at random, while M3 stayed at 0. Across runs, M2 and the L2 refill counter moved together (rank correlation 0.92 over 36 runs).

The experiment failed one mark. Within a buffer, the stripes with more crowding should have read slower, with a rank correlation of at least 0.7 between a stripe's M2 and its read time. It was 0.43, 0.59 and 0.44 at 16, 32 and 47 images. In the fresh state the stripes' M2 varied little (standard deviations 0.05 to 0.15). As registered, I withdraw page colors as the explanation of the read test's slowdown and report the frame maps as measurements.

### Experiment 2: memory states

Each boot ran four states in a fixed order. Fresh: the first measurements, 1 to 2 minutes after boot. Late: after the fresh runs and the counter tests. Fragmented: files of about the size of memory were read to fill the page cache, then a helper program took 80% of the available memory, wrote it in random order, and gave back a random half of it page by page, keeping the rest while the state's runs went. Released: the helper exited and the page cache was dropped. The registered plan also asked the kernel to compact its free memory at that point, but this kernel can't, so the released state is the fallback the plan named. The fragmented state is a constructed extreme: 99% of free memory was left in blocks of one to eight pages, and the helper freed its pages in random order, so this state does not tell small blocks apart from the random order of the free lists. The fresh state changed as it went, too: free memory in blocks under 64 KB was about 20 MiB during the read test's timing runs and about 65 MiB, as in the late state, during the fresh state's later runs (hand placement, the small cores' kernels, the counter runs). And because every boot ran the states in the same order, a state is mixed up with the time since boot and with what ran before it.

One fast core and four fast cores, 47 images:

| State | Minutes after boot | Free memory in blocks of 2 MiB or more | Slowdown, in order (1 core) | Slowdown, random (1 core) | M2, in order | M3, in order | Slowdown, in order (4 cores) | Slowdown, random (4 cores) |
|---|---|---|---|---|---|---|---|---|
| Fresh | 1–15 | 98% | 14.71 | 2.45 | 0.98 | 0.94 | 9.64 | 1.76 |
| Late | 46–53 | 94% | 13.10 | 2.45 | 0.96 | 0.82 | 8.95 | 1.76 |
| Fragmented | 66–73 | 1% | 2.47 | 2.46 | 0.01 | 0.00 | 1.77 | 1.78 |
| Released | 81–88 | 72% | 7.10 | 2.46 | 0.81 | 0.42 | 5.31 | 1.77 |

![the slowdown in four memory states, and refills against crowding](docs/figures/board_states_a76.png)

Fragmented free memory took away the whole difference between the two write orders. Front-to-back writing got scattered frames (contiguity 0.02) and read as fast as random order. After release, contiguity came back to 0.81 and the slowdown to 7.1 times, with a wide spread between boots (4.5, 7.2 and 7.4 times in boot order). M2 was 0.79 to 0.82 in every boot, but M3 was 0.23, 0.42 and 0.46, in the same order as the slowdown. Across states and boots the slowdown followed M3 more closely than M2; I did not register this, so it is an observation, not a result. Within one buffer in the released state, the stripe written first got scattered frames (M2 0.05, 49 ms to read), and M2 reached 1.00 by the fourth stripe while read time kept rising, from 70 ms in the third stripe to 301 ms in the sixth: the allocator hands out its smallest free blocks first, and M2 alone does not set the time. The first boot, 403f1022, also stood out right after boot, where its padded read ran 7 to 10% faster than in the other two boots, and after release, where it had the most free memory in small blocks (354 MiB in the Normal zone, which held the buffers, against 266 to 275 MiB). Random order gave the same slowdown in every state, and so did the gap: with it, one fast core read 47 images at about 5.1 GB/s in every state and both orders (medians pooled over the three boots).

The experiment failed its first mark, which needed random order to beat front-to-back writing in every state; in the fragmented state the two were equal. So, as registered, the slowdown is reported per state, and the title and abstract of anything I write about it say that the effect can change with the allocator's state. The second mark passed: M2 and the L2 refill counter went together over the front-to-back runs of all states (rank correlation 0.87 over 36 runs).

One pattern I had named in advance turned up. On four cores, the slowdown at 47 images was 9.6 times in the fresh state and 9.0 times in the late state, with intervals 0.03 apart, while M2 was 0.97 and 0.96. On one core the pattern did not appear. M3 fell from 0.94 to 0.82 between the two, so the L3 crowding changed even though the L2 crowding didn't.

### Experiment 3: four cores

In the first set, the check that compares the benchmark with a plain read loop failed narrowly on one fast core and passed on four. So this experiment repeated the write-order test on four fast cores. The check passed again on its point estimate (0.91; 0.904, 0.907 and 0.995 in the three boots), as the rule requires, although its interval, 0.86 to 1.04, reached below the band. Random order cut the slowdown at 47 images from 9.6 to 1.8 times. The ratio of the two slowdowns was 0.18 [0.16, 0.20], below the mark of 0.8. Passed.

### Experiment 4: which of the kernel's buffers carries the gain

The median kernel has several large buffers: the stack of 47 images and the arrays it works in and writes to. It ran in six layouts: 2 MiB apart with every buffer written front to back; with every buffer written in random order; with only the stack in random order; with every buffer but the stack in random order; with the gap; and with the gap and random order.

Table 2. Speedup over the 2 MiB layout, fresh state.

| Cores | Threads | 2 MiB apart (ms) | Random, every buffer | Random, stack only | Random, all but the stack | Gap | Gap and random |
|---|---|---|---|---|---|---|---|
| A76 | 1 | 249 | 2.86 | 2.85 | 1.01 | 3.37 | 3.70 |
| A76 | 4 | 92 | 3.63 | 3.63 | 1.01 | 3.41 | 3.57 |
| A55 | 1 | 1119 | 1.98 | 1.98 | 1.00 | 2.72 | 2.73 |
| A55 | 4 | 291 | 1.98 | 1.98 | 1.00 | 2.86 | 2.87 |

In the fresh, late and released states, on both core types, writing only the stack in random order gave all of the gain that writing every buffer in random order gave, and the other buffers gave none (shares of -0.02 to 0.02, with wide intervals after release). In the fragmented state there was no gain to share out, because front-to-back writing already ran as fast as random order.

Table 3. The kernel's time in milliseconds in each state, without and with the gap.

| State | A76, 1 thread | A76, 4 threads | A55, 1 thread | A55, 4 threads |
|---|---|---|---|---|
| Fresh | 249 / 74 | 92 / 27 | 1119 / 412 | 291 / 102 |
| Late | 238 / 72 | 85 / 27 | 1117 / 410 | 291 / 102 |
| Fragmented | 87 / 68 | 25 / 26 | 565 / 410 | 147 / 102 |
| Released | 195 / 71 | 71 / 26 | 1059 / 409 | 281 / 102 |

With the gap the kernel's time changed by less than 10% between states. Without it, it changed up to 2.9 times.

The experiment failed one mark: the gap with random order should have tied the gap alone within 6%. On one fast core it was 8.9% faster in the fresh state and 6.0% faster in the late state, and 5.8% faster after release, inside the tie. On four fast cores and on the small cores the two tied. As registered, I don't link the stack's page colors to the kernel's speedup. What the experiment does show is which buffer carries the gain.

### Experiment 5: hand-placed frames

The x86 placement test needed 2 MB pages, which the board's kernel lacks, so I rebuilt it on 4 KB pages. The tool allocates three times the memory it needs, reads every page's frame, and moves pages into place with `mremap`. Page j of every image then gets a frame of a chosen color, the set bits above the page offset. One fast core read one stripe of k images:

| Placement | Slowdown at 16 | at 32 | at 47 | M2 at 47 | M3 at 47 |
|---|---|---|---|---|---|
| plain allocation, front to back | 1.84 | 3.60 | 3.13 | 0.76 | 0.03 |
| plain allocation, random order | 1.71 | 2.95 | 2.28 | 0.01 | 0.00 |
| random frames | 1.72 | 2.94 | 2.29 | 0.01 | 0.00 |
| same L2 color | 4.59 | 5.50 | 5.12 | 1.00 | 0.49 |
| same L3 color, which fixes the L2 color too | 5.48 | 21.35 | 14.67 | 1.00 | 1.00 |

Random frames read like random order, within 0.4%. Giving page j of every image the same L2 color made the read 5.1 times slower at 47 images. Giving it the same L3 color made it 14.7 times slower, as slow as front-to-back writing in the read test's fresh state. In this tool, plain front-to-back allocation gave only 3.1 times, with little L3 crowding (M3 0.03).

A graded version put only m of the 47 images on one shared L2 color and spread the rest. The slowdown rose once m passed the L2's 8 ways: 2.30 at m = 8, 2.42 at m = 12 and 2.83 at m = 24. The step from 8 to 12 was 1.055 times [1.039, 1.076]. All three marks passed, so crowding the sets is enough to cause a slowdown of this size in a one-stripe test. At 16 and 32 images the same L3 color gave 5.48 and 21.4 times, against 4.77 and 19.3 times for front-to-back writing in the read test.

### Experiment 6: the counters

Two tests have known answers. The first reads one line from a random place in every page of a 512 MiB buffer, so every read should miss every cache once: 1 to 1.125 refills per read, allowing one extra line of page tables per eight pages. The second reads 12 lines that share one L1 set, round robin, which should miss the L1 on almost every read and hit the L2.

The A76 passed both: 1.00, 1.16 and 1.18 refills per read at the L1, L2 and L3 in the first test, and 0.98 L1 refills per read with no L2 or L3 refills in the second. The A55 passed the first (1.00, 1.13 and 1.09) but gave 0.86 L1 refills per read in the second, below the mark of 0.9. So the experiment failed, and by the registered rule the counters in this report only show that refills rise, not which cache refills.

### What the failures change

- Experiment 1: page colors are withdrawn as the explanation of the read test's slowdown. The frame maps stand as measurements.
- Experiment 2: the slowdown is reported per memory state, and the effect is described as one that can change with the allocator's state.
- Experiment 4: no link is drawn between the stack's page colors and the kernel's speedup. The stack carries the gain.
- Experiment 6: the counters show that refills rise, not which cache refills.

Experiments 3 and 5 passed, so the write-order effect holds on four cores, and crowding the sets by hand is enough to cause the slowdown.

## Is the code right?

| Check | Result |
|---|---|
| Every kernel, variant and layout against a NumPy reference, on the Orange Pi 5 Pro | 52 of 52, on both core types, in every boot of both sets |
| The same on x86 | 52 of 52 |
| The same on three ARM builds, run under emulation | 52 of 52 on each |
| Decoding all 141 compressed image tiles | identical bytes on all four builds |
| Integer kernels | bit-exact |
| Benchmark loops read exactly the bytes they should | 216 of 216 on each build |
| M2, M3 and the other frame-map measures, on frame maps with known answers | all pass (`tests/physmap_check.c`) |
| The second set's analysis, on synthetic runs with known answers | all pass (`tests/test_analyze_v64.py`) |

## What the x86 machine showed first

The first measurements ran on an x86 cloud virtual machine with 2 MB of L2 per core. There, at 47 images, the 2 MiB layout read 3.1 times slower [2.86, 3.23]. At 141 images it read 5.3 times slower. With 2 MB memory pages, which almost remove TLB misses, the slowdown at 47 images grew to 4.1 times, so the TLB wasn't the cause there either.

On that machine I also placed the physical page behind every page of the program myself, using a pool of 2 MB pages and the `mremap` system call. The program's addresses stayed the same in every layout. Only the physical pages changed.

Table 4. Slowdown at 47 images for each physical layout on the x86 machine.

| Physical layout | Slowdown |
|---|---|
| the default: pages first written front to back | 3.37× |
| pages placed at random | 1.10× |
| contiguous runs of 64 pages, colors random | 1.08× |
| the same color for the same page of every image, pages scattered | 4.15× |
| whole 2 MB blocks, which match every bit below bit 21 | 4.46× |

A page's color is the value of the address bits that pick the L2 set above the 4 KB page offset, bits 12 to 16 on that machine. Matching the colors alone brought back the whole slowdown, and contiguous memory with random colors cost almost nothing.

One puzzle stayed open on the x86 machine. Its default layout crowded the colors, yet the program's own view of its physical pages showed nearly random colors. My guess was that the hypervisor, the software running the virtual machine, hands out host memory in the order the program first writes it. The board has no hypervisor, and it showed that Linux's own allocator hands out neighboring frames to pages written in order, as long as free memory is not fragmented.

## Other speedups

These come from the x86 machine.

- The vector (SIMD) version of the median, which works on many pixels per instruction, is 8.4× faster than the scalar one [6.8, 9.3].
- Computing NDVI inside the median kernel, instead of in a separate pass, makes it 1.39× faster on one thread [1.20, 1.45] and 1.23× faster on two.
- The whole pipeline takes about 400 ms on two threads for the study's 123 MB of compressed input, and the median is 33 ms of that. Decompressing the images takes 9.4× as long as the median [7.9, 12.0]. Decompression is what to speed up next.

## What the Pi 5 should show

This part is a prediction, not a measurement. A cache model replays the benchmark's exact addresses through the Pi 5's documented caches, with pages placed at random. I committed its output before any board run. The Pi 5 uses 16 KB pages by default, which leaves its L2 only 4 colors, so 47 images can't spread out even when their pages land at random. Without the gap, the model says each 64-byte line gets fetched about 4 times instead of once.

Table 5. Predicted misses per 64-byte line on the Pi 5, 16 KB pages, pages placed at random.

| Images | L1, no gap | L1, with gap | L2, no gap | L2, with gap |
|---|---|---|---|---|
| 47 | 4.00 | 1.00 | 3.83 | 1.00 |
| 141 | 4.00 | 1.00 | 4.00 | 1.00 |

On the Orange Pi the same model agreed with 71% of the measured fast-core ratios and 70% of the small-core ratios, so the Pi 5 run is still the real test.

## Keeping myself honest

I committed each prediction and its pass/fail rule to git, and tagged it, before running the experiment that tests it. Times are UTC.

| Tag | Commit | Committed | What it fixed in advance |
|---|---|---|---|
| `prereg-devhost-knee` | e53e3cc | 29 Nov, 09:04 | where the slowdown starts, and the effect of page size |
| `prereg-devhost-pads` | 9e2b6c9 | 29 Nov, 11:21 | the gap experiment and the TLB prediction |
| `prereg-model` | 0300dac | 29 Nov, 11:40 | the cache model's predictions for every board |
| `prereg-v61` | b9dba3e | 29 Nov, 13:19 | the rules that split the slowdown, test the 2048-line gap, and compare the model with the data |
| `prereg-v62` | ac36b72 | 29 Nov, 14:17 | the rule revised for the Pi 5's 16 KB pages |
| `prereg-v63` | e82f569 | 29 Nov, 14:35 | the physical-layout test |
| `prereg-v64` | 73646ee | 3 Dec, 20:45 | the second set: frame maps, memory states, the kernel's buffers, hand placement and the counter check (DESIGN §2f) |

The first set, from 1 to 3 December, used the rules up to `prereg-v63` unchanged. The second set's rules were committed at 20:45 UTC on 3 December and pushed to GitHub at 04:34 UTC on 4 December, as GitHub's activity log for the repository shows, and its runs went from 05:23 to 11:19 UTC that day. One commit went in between: 050ccd2, at 05:04, changed the order in which the counter check's L1 test first writes its memory, because a 15-minute smoke test on the board showed that the test could not find enough lines that matched in both virtual and physical address otherwise. It changed no pass mark, and the smoke test's runs are not in the repository. The board's clock was 10 hours 13 minutes behind during part of the second set's first boot, so some of its run folders carry times from before the rules' tag. The clock step in that boot's driver log and the uptime in every record give the true times.

On the board, every benchmark point ran in 6 to 8 separate processes and every kernel setting in 5, in a fresh random order, in each boot. The intervals come from resampling boots and then processes. With three boots they are not 95% confidence intervals, and they can be wider than the spread between boots. The pass marks that name an interval were judged on them, as registered; elsewhere I give the per-boot values.

I also found and fixed eight problems that would have given plausible but wrong results. In one, the metadata of 9 of the 47 scenes wrongly said a reflectance offset was still in the pixels, so the code would have subtracted it twice. The offset is now read from the pixels themselves. The full results list all eight.

## What's still open

- The Raspberry Pi 5 and the Jetson Nano are still to run. The Pi 5's 16 KB pages leave only 4 colors, so the model predicts the slowdown there even with random pages.
- Within a buffer, crowding didn't track stripe read time (experiment 1). I don't know why.
- On one fast core, the gap with random order beat the gap alone by 9% soon after boot (experiment 4). I don't know what random order adds once the gap is in place.
- The A55's L1 test gave 0.86 refills per read where about 1 was expected. Its replacement policy may keep some lines that the test assumes are evicted; I haven't checked.
- Every boot ran the four memory states in the same order, on one board and one Linux build. Other ways of loading the system, other kernels and other boards could give other states. A boot with the states in another order would separate the state from the time since boot.
- Why the first boot of the second set read faster right after boot and kept more free memory in small blocks after release.
- The cache model's largest misses are in the L1 between 16 and 32 images, so its account of the L1 is incomplete.
- The benchmark's loop could be rewritten to load ahead on in-order cores, and a short extra run on the small cores would then confirm their benchmark numbers.

These questions from the first set are now answered: the frame map of the whole read-test buffer (experiment 1), the effect of the allocator's state (experiment 2), the page-by-page placement test on the board (experiment 5), and the kernel runs that scatter only the stack or combine the gap with random order (experiment 4).
