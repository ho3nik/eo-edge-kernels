# Predicted counters from the cache/TLB model (tools/cachesim.c)

Misses per 64-byte data line (L1D, L2) and page walks per KB, one thread, 16-byte visits, mean of 3 random physical-page layouts. A compulsory miss is 1 per line; 4 per line means every 16-byte visit misses. Walks per KB: 0.25 is one per 4 KB page; 64 is one per visit. Base pages get random physical frames, which is the shuffled-touch condition of DESIGN §2c; with pages touched in order Linux often returns contiguous frames, and the boards measure both.

## x86-devhost

| model | page | k | L1D pow2 / pad37 | L2 pow2 / pad37 | walks/KB pow2 / pad37 | first k with walks/visit (pow2) | first k with L1D refetch (pow2) |
|---|---|---|---|---|---|---|---|
| DTLB 64x4-way | 4K | 47 | 4.00 / 1.00 | 1.00 / 1.00 | 64.00 / 0.25 | 24 | 16 |
| DTLB 64x4-way | 4K | 141 | 4.00 / 1.00 | 1.00 / 1.00 | 64.00 / 0.25 | 24 | 16 |
| DTLB 64x4-way | 2M | 47 | 4.00 / 1.00 | 4.00 / 1.00 | 0.00 / 0.00 | None | 16 |
| DTLB 64x4-way | 2M | 141 | 4.00 / 1.00 | 4.00 / 1.00 | 0.00 / 0.00 | None | 16 |
| DTLB 64 fully assoc. | 4K | 47 | 4.00 / 1.00 | 1.00 / 1.00 | 0.25 / 0.25 | 96 | 16 |
| DTLB 64 fully assoc. | 4K | 141 | 4.00 / 1.00 | 1.00 / 1.00 | 64.00 / 0.25 | 96 | 16 |
| DTLB 64 fully assoc. | 2M | 47 | 4.00 / 1.00 | 4.00 / 1.00 | 0.00 / 0.00 | None | 16 |
| DTLB 64 fully assoc. | 2M | 141 | 4.00 / 1.00 | 4.00 / 1.00 | 0.00 / 0.00 | None | 16 |

Pad signature at k = 47 (L1D misses per line; walks per KB) by pad n:

| model | page | n=0 | n=1 | n=8 | n=32 | n=37 | n=64 | n=65 |
|---|---|---|---|---|---|---|---|---|
| DTLB 64x4-way | 4K | 4.0; 64.0 | 1.0; 58.4 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |
| DTLB 64x4-way | 2M | 4.0; 0.0 | 1.0; 0.0 | 1.0; 0.0 | 4.0; 0.0 | 1.0; 0.0 | 4.0; 0.0 | 1.0; 0.0 |
| DTLB 64 fully assoc. | 4K | 4.0; 0.2 | 1.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |
| DTLB 64 fully assoc. | 2M | 4.0; 0.0 | 1.0; 0.0 | 1.0; 0.0 | 4.0; 0.0 | 1.0; 0.0 | 4.0; 0.0 | 1.0; 0.0 |

## pi5-a76

| model | page | k | L1D pow2 / pad37 | L2 pow2 / pad37 | walks/KB pow2 / pad37 | first k with walks/visit (pow2) | first k with L1D refetch (pow2) |
|---|---|---|---|---|---|---|---|
| L1D index bits 12-13 physical | 16K | 47 | 4.00 / 1.00 | 3.83 / 1.00 | 0.06 / 0.06 | 64 | 8 |
| L1D index bits 12-13 physical | 16K | 141 | 4.00 / 1.00 | 4.00 / 1.00 | 64.00 / 0.06 | 64 | 8 |
| L1D index bits 12-13 physical | 4K | 47 | 4.00 / 1.00 | 1.01 / 1.00 | 0.25 / 0.25 | 64 | 12 |
| L1D index bits 12-13 physical | 4K | 141 | 4.00 / 1.00 | 2.99 / 1.00 | 64.00 / 0.25 | 64 | 12 |
| L1D index bits 12-13 virtual | 16K | 47 | 4.00 / 1.00 | 3.83 / 1.00 | 0.06 / 0.06 | 64 | 8 |
| L1D index bits 12-13 virtual | 16K | 141 | 4.00 / 1.00 | 4.00 / 1.00 | 64.00 / 0.06 | 64 | 8 |
| L1D index bits 12-13 virtual | 4K | 47 | 4.00 / 1.00 | 1.01 / 1.00 | 0.25 / 0.25 | 64 | 8 |
| L1D index bits 12-13 virtual | 4K | 141 | 4.00 / 1.00 | 2.99 / 1.00 | 64.00 / 0.25 | 64 | 8 |

Pad signature at k = 47 (L1D misses per line; walks per KB) by pad n:

| model | page | n=0 | n=1 | n=8 | n=32 | n=37 | n=64 | n=65 |
|---|---|---|---|---|---|---|---|---|
| L1D index bits 12-13 physical | 16K | 4.0; 0.1 | 1.0; 0.1 | 1.0; 0.1 | 4.0; 0.1 | 1.0; 0.1 | 4.0; 0.1 | 1.0; 0.1 |
| L1D index bits 12-13 physical | 4K | 4.0; 0.2 | 1.0; 0.2 | 1.0; 0.2 | 3.6; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |
| L1D index bits 12-13 virtual | 16K | 4.0; 0.1 | 1.0; 0.1 | 1.0; 0.1 | 4.0; 0.1 | 1.0; 0.1 | 4.0; 0.1 | 1.0; 0.1 |
| L1D index bits 12-13 virtual | 4K | 4.0; 0.2 | 1.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |

## rk-a76

| model | page | k | L1D pow2 / pad37 | L2 pow2 / pad37 | walks/KB pow2 / pad37 | first k with walks/visit (pow2) | first k with L1D refetch (pow2) |
|---|---|---|---|---|---|---|---|
| L1D index bits 12-13 physical | 4K | 47 | 4.00 / 1.00 | 1.01 / 1.00 | 0.25 / 0.25 | 64 | 12 |
| L1D index bits 12-13 physical | 4K | 141 | 4.00 / 1.00 | 2.99 / 1.00 | 64.00 / 0.25 | 64 | 12 |
| L1D index bits 12-13 virtual | 4K | 47 | 4.00 / 1.00 | 1.01 / 1.00 | 0.25 / 0.25 | 64 | 8 |
| L1D index bits 12-13 virtual | 4K | 141 | 4.00 / 1.00 | 2.99 / 1.00 | 64.00 / 0.25 | 64 | 8 |

Pad signature at k = 47 (L1D misses per line; walks per KB) by pad n:

| model | page | n=0 | n=1 | n=8 | n=32 | n=37 | n=64 | n=65 |
|---|---|---|---|---|---|---|---|---|
| L1D index bits 12-13 physical | 4K | 4.0; 0.2 | 1.0; 0.2 | 1.0; 0.2 | 3.6; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |
| L1D index bits 12-13 virtual | 4K | 4.0; 0.2 | 1.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |

## rk-a55

| model | page | k | L1D pow2 / pad37 | L2 pow2 / pad37 | walks/KB pow2 / pad37 | first k with walks/visit (pow2) | first k with L1D refetch (pow2) |
|---|---|---|---|---|---|---|---|
| L1D index bit 12 physical | 4K | 47 | 4.00 / 1.00 | 3.52 / 1.00 | 64.00 / 0.25 | 24 | 8 |
| L1D index bit 12 physical | 4K | 141 | 4.00 / 1.00 | 4.00 / 1.00 | 64.00 / 0.25 | 24 | 8 |
| L1D index bit 12 virtual | 4K | 47 | 4.00 / 1.00 | 3.52 / 1.00 | 64.00 / 0.25 | 24 | 8 |
| L1D index bit 12 virtual | 4K | 141 | 4.00 / 1.00 | 4.00 / 1.00 | 64.00 / 0.25 | 24 | 8 |

Pad signature at k = 47 (L1D misses per line; walks per KB) by pad n:

| model | page | n=0 | n=1 | n=8 | n=32 | n=37 | n=64 | n=65 |
|---|---|---|---|---|---|---|---|---|
| L1D index bit 12 physical | 4K | 4.0; 64.0 | 1.0; 63.6 | 1.5; 60.6 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |
| L1D index bit 12 virtual | 4K | 4.0; 64.0 | 1.0; 63.6 | 1.0; 60.6 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |

## nano-a57

| model | page | k | L1D pow2 / pad37 | L2 pow2 / pad37 | walks/KB pow2 / pad37 | first k with walks/visit (pow2) | first k with L1D refetch (pow2) |
|---|---|---|---|---|---|---|---|
| PIPT | 4K | 47 | 4.00 / 1.00 | 1.00 / 1.00 | 64.00 / 0.25 | 47 | 4 |
| PIPT | 4K | 141 | 4.00 / 1.04 | 1.00 / 1.00 | 64.00 / 0.25 | 47 | 4 |

Pad signature at k = 47 (L1D misses per line; walks per KB) by pad n:

| model | page | n=0 | n=1 | n=8 | n=32 | n=37 | n=64 | n=65 |
|---|---|---|---|---|---|---|---|---|
| PIPT | 4K | 4.0; 64.0 | 1.0; 63.6 | 2.0; 60.6 | 4.0; 0.2 | 1.0; 0.2 | 4.0; 0.2 | 1.0; 0.2 |

