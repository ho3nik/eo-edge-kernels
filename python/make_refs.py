#!/usr/bin/env python3
"""Write the reference outputs (and K3 inputs) that `bench --check` compares
against, from python/reference.py.

  refs/k1_tile.f32       K1 NDVI of the full tile scene
  refs/k2.f32            K2 median composite of the study block (float path)
  refs/k2_q.f32          K2 median of int16-quantized NDVI (int16 paths)
  k3/k3_in_30m.f32       K3 input: the tile NDVI as 3x3 means of valid pixels
                         (30 m, 3660 x 3660), as the pipeline runs Gi* at 30 m
  k3/k3_in_10m.f32       K3 input: a 3660 x 3660 crop of the tile NDVI at 10 m
                         that contains the study block
  k3/k3_<in>_r<r>.f32    Gi* references: 30m at r = 1, 3; 10m at r = 3, 9
  refs/summary.json      statistics quoted in the report

Usage: python python/make_refs.py --data data/w1024
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference as ref  # noqa: E402

K3_RUNS = (("30m", 1), ("30m", 3), ("10m", 3), ("10m", 9))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default="data/w1024")
    ap.add_argument("--skip-tile", action="store_true", help="only the stack references")
    args = ap.parse_args()
    man = json.load(open(os.path.join(args.data, "manifest.json")))
    T, W = man["stack"]["T"], man["stack"]["W"]
    sd = os.path.join(args.data, "stack")
    offs = np.fromfile(os.path.join(sd, "offsets.i32"), np.int32)
    out = os.path.join(args.data, "refs")
    os.makedirs(out, exist_ok=True)

    # K2: per-scene NDVI, then medians
    s4 = np.memmap(os.path.join(sd, "b04.u16"), np.uint16, "r", shape=(T, W, W))
    s8 = np.memmap(os.path.join(sd, "b08.u16"), np.uint16, "r", shape=(T, W, W))
    ss = np.memmap(os.path.join(sd, "scl.u8"), np.uint8, "r", shape=(T, W // 2, W // 2))
    nd = np.empty((T, W, W), np.float32)
    for t in range(T):
        nd[t] = ref.ndvi(s4[t], s8[t], ss[t], int(offs[t]))
    comp = np.empty((W, W), np.float32)
    compq = np.empty((W, W), np.float32)
    for r0 in range(0, W, 128):
        blk = nd[:, r0:r0 + 128]
        comp[r0:r0 + 128] = ref.median_composite(blk)
        compq[r0:r0 + 128] = ref.median_composite_q(ref.quantize(blk))
    comp.tofile(os.path.join(out, "k2.f32"))
    compq.tofile(os.path.join(out, "k2_q.f32"))
    valid = (~np.isnan(nd)).sum(axis=0)
    summ = {"T": T, "W": W,
            "valid_count_percentiles": {str(p): int(np.percentile(valid, p)) for p in (0, 10, 50, 90, 100)},
            "valid_count_mean": float(valid.mean()),
            "even_count_share": float((valid % 2 == 0).mean()),
            "invalid_fraction": float(1 - valid.mean() / T),
            "composite_nan_fraction": float(np.isnan(comp).mean()),
            "adjacent_mask_disagreement": float((np.isnan(nd[:, :, 1:]) != np.isnan(nd[:, :, :-1])).mean()),
            "int16_vs_float_composite_maxabs": float(np.nanmax(np.abs(comp - compq)))}
    del nd
    print("K2 references written")

    if not args.skip_tile:
        td = os.path.join(args.data, "tile")
        N = man["tile"]["shape"][0]
        toff = int(np.fromfile(os.path.join(td, "offset.i32"), np.int32)[0])
        b4 = np.memmap(os.path.join(td, "b04.u16"), np.uint16, "r", shape=(N, N))
        b8 = np.memmap(os.path.join(td, "b08.u16"), np.uint16, "r", shape=(N, N))
        sc = np.memmap(os.path.join(td, "scl.u8"), np.uint8, "r", shape=(N // 2, N // 2))
        k1 = np.memmap(os.path.join(out, "k1_tile.f32"), np.float32, "w+", shape=(N, N))
        for r0 in range(0, N, 1098):
            r1 = min(N, r0 + 1098)
            k1[r0:r1] = ref.ndvi(b4[r0:r1], b8[r0:r1], sc[r0 // 2:r1 // 2], toff)
        k1.flush()
        print("K1 reference written")

        kd = os.path.join(args.data, "k3")
        os.makedirs(kd, exist_ok=True)
        x = np.asarray(k1)
        M = N // 3
        with np.errstate(invalid="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                x30 = np.nanmean(x[:3 * M, :3 * M].reshape(M, 3, M, 3), axis=(1, 3)).astype(np.float32)
        # a 3660 crop at 10 m containing the study block
        r0 = min(N - M, max(0, man["stack"]["row0"] + W // 2 - M // 2))
        c0 = min(N - M, max(0, man["stack"]["col0"] + W // 2 - M // 2))
        x10 = np.ascontiguousarray(x[r0:r0 + M, c0:c0 + M])
        x30.tofile(os.path.join(kd, "k3_in_30m.f32"))
        x10.tofile(os.path.join(kd, "k3_in_10m.f32"))
        for name, r in K3_RUNS:
            z = ref.gistar(x30 if name == "30m" else x10, r)
            z.tofile(os.path.join(kd, f"k3_{name}_r{r}.f32"))
        summ["k3"] = {"size": M, "crop_10m_origin": [int(r0), int(c0)],
                      "nan_30m": float(np.isnan(x30).mean()), "nan_10m": float(np.isnan(x10).mean())}
        print("K3 inputs and references written")
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)
    print(json.dumps(summ))


if __name__ == "__main__":
    main()
