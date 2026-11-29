#!/usr/bin/env python3
"""Write float32 reference outputs for `bench --check`, from python/reference.py.

  refs/k1_tile.f32          K1 NDVI of the full tile
  refs/k1q_rows<R>.f32      K1 NDVI of the first R tile rows (layout study)
  refs/k2.f32               K2 median composite (float path)
  refs/k2_q.f32             K2 median of int16-quantized NDVI (int16 paths)
  refs/k3_r<r>.f32          K3 Gi* on the reference composite, r = 1, 3, 7, 15

Usage: python python/make_refs.py --data data/w2048 [--rows 2745]
Memory: processed in row chunks; peak ~2 GB at W = 2048.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference as ref  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/w2048")
    ap.add_argument("--rows", type=int, default=2745)
    ap.add_argument("--radii", default="1,3,7,15")
    args = ap.parse_args()
    man = json.load(open(os.path.join(args.data, "manifest.json")))
    T, W = man["stack"]["T"], man["stack"]["W"]
    off_t, offs = man["tile"]["dn_offset"], man["stack"]["dn_offset"]
    N = man["tile"]["shape"][0]
    out = os.path.join(args.data, "refs")
    os.makedirs(out, exist_ok=True)

    # K1: full tile, in row chunks (chunks are even so SCL rows align)
    td = os.path.join(args.data, "tile")
    b4 = np.memmap(os.path.join(td, "b04.u16"), np.uint16, "r", shape=(N, N))
    b8 = np.memmap(os.path.join(td, "b08.u16"), np.uint16, "r", shape=(N, N))
    sc = np.memmap(os.path.join(td, "scl.u8"), np.uint8, "r", shape=(N // 2, N // 2))
    k1 = np.memmap(os.path.join(out, "k1_tile.f32"), np.float32, "w+", shape=(N, N))
    step = 1098
    for r0 in range(0, N, step):
        r1 = min(N, r0 + step)
        k1[r0:r1] = ref.ndvi(b4[r0:r1], b8[r0:r1], sc[r0 // 2:r1 // 2], off_t)
    k1.flush()
    rows = args.rows - args.rows % 2
    np.asarray(k1[:rows]).tofile(os.path.join(out, f"k1q_rows{rows}.f32"))
    print("K1 references written")

    # K2: per-scene NDVI, then medians in pixel chunks
    sd = os.path.join(args.data, "stack")
    s4 = np.memmap(os.path.join(sd, "b04.u16"), np.uint16, "r", shape=(T, W, W))
    s8 = np.memmap(os.path.join(sd, "b08.u16"), np.uint16, "r", shape=(T, W, W))
    ss = np.memmap(os.path.join(sd, "scl.u8"), np.uint8, "r", shape=(T, W // 2, W // 2))
    nd = np.empty((T, W, W), np.float32)
    for t in range(T):
        nd[t] = ref.ndvi(s4[t], s8[t], ss[t], offs[t])
    comp = np.empty((W, W), np.float32)
    compq = np.empty((W, W), np.float32)
    for r0 in range(0, W, 256):
        blk = nd[:, r0:r0 + 256]
        comp[r0:r0 + 256] = ref.median_composite(blk)
        compq[r0:r0 + 256] = ref.median_composite_q(ref.quantize(blk))
    comp.tofile(os.path.join(out, "k2.f32"))
    compq.tofile(os.path.join(out, "k2_q.f32"))
    print("K2 references written")

    # K3 on the reference composite
    for r in (int(x) for x in args.radii.split(",")):
        ref.gistar(comp, r).tofile(os.path.join(out, f"k3_r{r}.f32"))
    print("K3 references written")

    # summary numbers used by the report
    valid = (~np.isnan(nd)).sum(axis=0)
    summ = {"T": T, "W": W, "valid_count_percentiles": {
        p: int(np.percentile(valid, p)) for p in (0, 10, 50, 90, 100)},
        "invalid_fraction": float(1 - valid.mean() / T),
        "composite_nan_fraction": float(np.isnan(comp).mean())}
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(summ))


if __name__ == "__main__":
    main()
