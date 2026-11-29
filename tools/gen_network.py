#!/usr/bin/env python3
"""Generate the branch-free median-selection network used by K2.

Batcher's odd-even merge sort on n = 2^p wires, then two prunings that are
exact for this use:

  1. Padding. Wires T..n-1 always hold the +inf sentinel. A comparator whose
     max wire is a known-sentinel wire does nothing; one whose min wire is a
     known sentinel just swaps a sentinel down, so we track it statically and
     drop it.
  2. Rank. The median of k <= T valid values needs only ranks (k-1)//2 and
     k//2, so at most rank R = T//2 (for T = 47: R = 23). Walking backwards from
     outputs 0..R, a comparator whose two outputs are both dead is dropped.

The result is written as a C header: a list of (i, j) pairs applied in order.
It is verified here on random inputs with random sentinel counts against a
full sort, and by the 0-1 principle on every input of a smaller instance.

Usage:  python tools/gen_network.py --T 47 --name NET > src/network.h
"""
import argparse
import itertools
import random
import sys


def batcher(n):
    """Comparator list (i < j) of Batcher's odd-even merge sort for n = 2^p."""
    out = []

    def merge(lo, hi, r):
        step = r * 2
        if step < hi - lo:
            merge(lo, hi, step)
            merge(lo + r, hi, step)
            for i in range(lo + r, hi - r, step):
                out.append((i, i + r))
        else:
            out.append((lo, lo + r))

    def sort(lo, hi):
        if hi - lo >= 1:
            mid = lo + (hi - lo) // 2
            sort(lo, mid)
            sort(mid + 1, hi)
            merge(lo, hi, 1)

    sort(0, n - 1)
    return out


def prune_padding(net, T, n):
    """Drop comparators that provably do nothing when wires >= T hold +inf.

    Tracks which wires hold a known sentinel. (i, j), i < j, puts min on i:
      - j known sentinel           -> no-op (min is whatever i holds)
      - i known sentinel, j real   -> they swap: i becomes real, j sentinel.
        We relabel instead of emitting the swap.
    Relabelling is done with a permutation `where`: logical wire -> physical.
    """
    sentinel = [w >= T for w in range(n)]
    perm = list(range(n))          # physical wire currently holding logical w
    kept = []
    for i, j in net:
        pi, pj = perm[i], perm[j]
        si, sj = sentinel[pi], sentinel[pj]
        if sj:
            continue                               # max wire already +inf
        if si and not sj:
            perm[i], perm[j] = pj, pi              # swap by relabelling
            continue
        kept.append((pi, pj))                      # both real: emit on physical wires
    # perm[w] = physical wire holding logical output w after the network
    return kept, perm


def prune_rank(net, perm, R):
    """Backward liveness: keep comparators feeding logical outputs 0..R."""
    live = {perm[w] for w in range(R + 1)}
    kept = []
    for i, j in reversed(net):
        if i in live or j in live:
            kept.append((i, j))
            live.add(i)
            live.add(j)
    kept.reverse()
    return kept


def apply(net, xs):
    xs = list(xs)
    for i, j in net:
        if xs[i] > xs[j]:
            xs[i], xs[j] = xs[j], xs[i]
    return xs


def verify(net, perm, T, n, R, trials=20000, seed=1):
    rng = random.Random(seed)
    INF = 1 << 20
    for _ in range(trials):
        k = rng.randint(0, T)
        vals = [rng.randint(-10000, 10000) for _ in range(T)]
        # invalid inputs are +inf sentinels at random positions among 0..T-1
        bad = set(rng.sample(range(T), T - k))
        xs = [INF if w in bad or w >= T else vals[w] for w in range(n)]
        ys = apply(net, xs)
        got = [ys[perm[w]] for w in range(R + 1)]
        want = sorted(xs)[:R + 1]
        if got != want:
            return False, (k, got[:5], want[:5])
    return True, None


def zero_one_check(T, n, R):
    """0-1 principle on a full instance: exhaustive over all 0/1 inputs on the
    T real wires (2^T cases), feasible for small T only."""
    net, perm = prune_padding(batcher(n), T, n)
    net = prune_rank(net, perm, R)
    for bits in itertools.product((0, 1), repeat=T):
        xs = list(bits) + [2] * (n - T)
        ys = apply(net, xs)
        if [ys[perm[w]] for w in range(R + 1)] != sorted(xs)[:R + 1]:
            return False
    return True


def build(T):
    n = 1
    while n < T:
        n *= 2
    R = T // 2
    full = batcher(n)
    pad, perm = prune_padding(full, T, n)
    final = prune_rank(pad, perm, R)
    return n, R, full, pad, final, perm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--T", type=int, default=47)
    ap.add_argument("--name", default=None)
    args = ap.parse_args()
    T = args.T
    n, R, full, pad, final, perm = build(T)
    ok, why = verify(final, perm, T, n, R)
    if not ok:
        sys.exit(f"network verification FAILED: {why}")
    for t in (5, 8, 11, 13):                       # 0-1 principle, small cases
        m = 1
        while m < t:
            m *= 2
        if not zero_one_check(t, m, t // 2):
            sys.exit(f"0-1 principle check failed for T={t}")
    name = args.name or f"NET_T{T}"
    print(f"/* Generated by tools/gen_network.py --T {T}. Do not edit.")
    print(f" * Batcher odd-even merge sort, n = {n}: {len(full)} comparators.")
    print(f" * After padding pruning (wires {T}..{n - 1} = +inf): {len(pad)}.")
    print(f" * After rank pruning (outputs 0..{R} only): {len(final)}.")
    print(f" * Verified: 20000 random inputs with random sentinel counts; 0-1")
    print(f" * principle exhaustively for T = 5, 8, 11, 13. */")
    print(f"#define {name}_T {T}")
    print(f"#define {name}_R {R}")
    print(f"#define {name}_LEN {len(final)}")
    print(f"static const unsigned char {name}[{len(final)}][2] = {{")
    for a in range(0, len(final), 8):
        print("    " + ", ".join(f"{{{i},{j}}}" for i, j in final[a:a + 8]) + ",")
    print("};")
    print(f"/* Straight-line form: {name}_UNROLLED(CMP) expands to every comparator")
    print(f" * as CMP(i, j), so the compiler can keep wires in registers. */")
    print(f"#define {name}_UNROLLED(CMP) \\")
    for a in range(0, len(final), 8):
        print("    " + " ".join(f"CMP({i},{j})" for i, j in final[a:a + 8]) + " \\")
    print("    /* end */")
    print(f"/* logical output rank r lives on physical wire {name}_OUT[r] */")
    print(f"static const unsigned char {name}_OUT[{R + 1}] = {{"
          + ", ".join(str(perm[w]) for w in range(R + 1)) + "};")
    return 0


if __name__ == "__main__":
    sys.exit(main())
