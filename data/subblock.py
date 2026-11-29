#!/usr/bin/env python3
"""Cut the W = 1024 study block out of the W = 2048 window.

The block is one whole COG tile: the Sentinel-2 B04/B08 COGs use 1024 x 1024
internal tiles and SCL uses 512 x 512 tiles at 20 m, so a tile-aligned 1024
block at 10 m is exactly one tile of each band. The end-to-end study decodes
those tiles, so alignment means no wasted decode work. Of the four tiles in the
2048 window, the one whose season-median NDVI has the largest standard
deviation is used (more field structure, more distinct values).

Usage: python data/subblock.py --src data/w2048 --dst data/w1024
"""
import argparse
import hashlib
import json
import os
import shutil
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import reference as ref  # noqa: E402

B = 1024


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default="data/w2048")
    ap.add_argument("--dst", default="data/w1024")
    ap.add_argument("--quadrant", type=int, default=None, help="force quadrant 0..3 (row-major)")
    args = ap.parse_args()
    man = json.load(open(os.path.join(args.src, "manifest.json")))
    T, W = man["stack"]["T"], man["stack"]["W"]
    assert W == 2 * B and man["stack"]["row0"] % B == 0 and man["stack"]["col0"] % B == 0
    sd = os.path.join(args.src, "stack")
    b4 = np.memmap(os.path.join(sd, "b04.u16"), np.uint16, "r", shape=(T, W, W))
    b8 = np.memmap(os.path.join(sd, "b08.u16"), np.uint16, "r", shape=(T, W, W))
    sc = np.memmap(os.path.join(sd, "scl.u8"), np.uint8, "r", shape=(T, W // 2, W // 2))
    offs = np.fromfile(os.path.join(sd, "offsets.i32"), np.int32)

    stds = []
    for q in range(4):
        r0, c0 = (q // 2) * B, (q % 2) * B
        nd = np.stack([ref.ndvi(b4[t, r0:r0 + B, c0:c0 + B], b8[t, r0:r0 + B, c0:c0 + B],
                                sc[t, r0 // 2:(r0 + B) // 2, c0 // 2:(c0 + B) // 2], int(offs[t]))
                       for t in range(T)])
        comp = ref.median_composite(nd)
        stds.append(float(np.nanstd(comp)))
        print(f"quadrant {q}: composite NDVI std {stds[-1]:.4f}, NaN {np.isnan(comp).mean():.4f}")
    q = int(np.argmax(stds)) if args.quadrant is None else args.quadrant
    r0, c0 = (q // 2) * B, (q % 2) * B

    dd = os.path.join(args.dst, "stack")
    os.makedirs(dd, exist_ok=True)
    np.ascontiguousarray(b4[:, r0:r0 + B, c0:c0 + B]).tofile(os.path.join(dd, "b04.u16"))
    np.ascontiguousarray(b8[:, r0:r0 + B, c0:c0 + B]).tofile(os.path.join(dd, "b08.u16"))
    np.ascontiguousarray(sc[:, r0 // 2:(r0 + B) // 2, c0 // 2:(c0 + B) // 2]).tofile(os.path.join(dd, "scl.u8"))
    shutil.copyfile(os.path.join(sd, "offsets.i32"), os.path.join(dd, "offsets.i32"))
    # the full-tile scene is shared, not copied
    tl = os.path.join(args.dst, "tile")
    if not os.path.exists(tl):
        os.symlink(os.path.relpath(os.path.join(args.src, "tile"), args.dst), tl)

    m = json.loads(json.dumps(man))
    m["stack"].update(W=B, row0=man["stack"]["row0"] + r0, col0=man["stack"]["col0"] + c0,
                      parent=os.path.basename(os.path.normpath(args.src)), quadrant=q,
                      quadrant_composite_std=stds)
    m["sha256"] = {k: v for k, v in man["sha256"].items() if k.startswith("tile/")}
    for k in ("stack/b04.u16", "stack/b08.u16", "stack/scl.u8", "stack/offsets.i32"):
        m["sha256"][k] = sha256(os.path.join(args.dst, k))
    json.dump(m, open(os.path.join(args.dst, "manifest.json"), "w"), indent=1)
    print(f"wrote {args.dst}: quadrant {q}, tile rows {m['stack']['row0']}.., cols {m['stack']['col0']}..")


if __name__ == "__main__":
    main()
