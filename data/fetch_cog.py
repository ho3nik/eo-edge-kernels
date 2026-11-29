#!/usr/bin/env python3
"""Fetch the compressed COG tiles that cover the study block, for the
end-to-end benchmark (src/e2e.c).

The block is one internal tile of each COG: a 1024 x 1024 tile of B04 and of
B08 (10 m) and a 512 x 512 tile of SCL (20 m). This reads each COG's first IFD
(the full-resolution image) with HTTP range requests, finds the tile's byte
range, and stores the raw deflate stream exactly as it sits in the file.

Writes <data>/cog/:
  b04.bin, b08.bin, scl.bin   the 47 compressed tiles of each band, back to back
  index.i64                   [T][3][2] int64: (offset, length) of each tile in
                              its band file; band order b04, b08, scl
  index.json                  the same plus the TIFF parameters read from the
                              tags (compression, predictor, tile size, dtype)

It then decodes every tile in Python (zlib + predictor undo) and checks it is
bit-identical to the stack the benchmarks use.

Usage: python data/fetch_cog.py --data data/w1024
"""
import argparse
import concurrent.futures as cf
import json
import os
import struct
import sys
import urllib.request
import zlib

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fetch  # noqa: E402

TAGS = {256: "width", 257: "height", 258: "bits", 259: "compression", 317: "predictor",
        322: "tile_w", 323: "tile_h", 324: "tile_offsets", 325: "tile_counts", 339: "sample_format"}
TYPES = {1: ("B", 1), 3: ("H", 2), 4: ("I", 4), 16: ("Q", 8)}


def get_range(url, start, length):
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{start + length - 1}"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            if len(data) != length:
                raise IOError(f"short read {len(data)} of {length}")
            return data
        except Exception as e:                      # noqa: BLE001
            if attempt == 3:
                raise
            print(f"  retry {url.split('/')[-1]}: {e}", file=sys.stderr)


def first_ifd(url):
    """Tags of the first IFD (classic TIFF or BigTIFF, little-endian)."""
    head = get_range(url, 0, 65536)
    if head[:2] != b"II":
        raise SystemExit(f"{url}: not a little-endian TIFF")
    big = struct.unpack_from("<H", head, 2)[0] == 43
    if big:
        off = struct.unpack_from("<Q", head, 8)[0]
        n = struct.unpack_from("<Q", head, off)[0]
        ent, size = off + 8, 20
    else:
        off = struct.unpack_from("<I", head, 4)[0]
        n = struct.unpack_from("<H", head, off)[0]
        ent, size = off + 2, 12
    tags = {}
    for i in range(n):
        p = ent + i * size
        if big:
            tag, typ, cnt = struct.unpack_from("<HHQ", head, p)
            valpos, inline = p + 12, 8
        else:
            tag, typ, cnt = struct.unpack_from("<HHI", head, p)
            valpos, inline = p + 8, 4
        if tag not in TAGS or typ not in TYPES:
            continue
        fmt, w = TYPES[typ]
        nbytes = cnt * w
        if nbytes <= inline:
            raw = head[valpos:valpos + nbytes]
        else:
            vo = struct.unpack_from("<Q" if big else "<I", head, valpos)[0]
            raw = head[vo:vo + nbytes] if vo + nbytes <= len(head) else get_range(url, vo, nbytes)
        vals = struct.unpack(f"<{cnt}{fmt}", raw)
        tags[TAGS[tag]] = vals if cnt > 1 else vals[0]
    return tags


def undo_predictor(a):
    """TIFF predictor 2: cumulative sum along each row, modulo the dtype."""
    return np.cumsum(a, axis=1, dtype=a.dtype)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default="data/w1024")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    man = json.load(open(os.path.join(args.data, "manifest.json")))
    T, W, r0, c0 = man["stack"]["T"], man["stack"]["W"], man["stack"]["row0"], man["stack"]["col0"]
    by_id = {f["id"]: f for f in fetch.search(fetch.SEASON)}
    items = [by_id[i] for i in man["stack"]["ids"]]
    bands = (("red", "b04", r0, c0), ("nir", "b08", r0, c0), ("scl", "scl", r0 // 2, c0 // 2))

    def one(t):
        out = []
        for asset, _, rr, cc in bands:
            url = items[t]["assets"][asset]["href"]
            tg = first_ifd(url)
            tw, th = tg["tile_w"], tg["tile_h"]
            if rr % th or cc % tw:
                raise SystemExit(f"{asset}: block not aligned to {th}x{tw} tiles")
            across = (tg["width"] + tw - 1) // tw
            k = (rr // th) * across + cc // tw
            data = get_range(url, tg["tile_offsets"][k], tg["tile_counts"][k])
            params = {k2: tg[k2] for k2 in ("compression", "predictor", "tile_w", "tile_h", "bits")}
            params["sample_format"] = tg.get("sample_format", 1)
            out.append((data, params))
        return out

    cd = os.path.join(args.data, "cog")
    os.makedirs(cd, exist_ok=True)
    with cf.ThreadPoolExecutor(args.workers) as ex:
        res = list(ex.map(one, range(T)))
    index = np.zeros((T, 3, 2), np.int64)
    params = [None, None, None]
    for b, (_, name, _, _) in enumerate(bands):
        with open(os.path.join(cd, f"{name}.bin"), "wb") as f:
            pos = 0
            for t in range(T):
                data, p = res[t][b]
                if params[b] is None:
                    params[b] = p
                elif p != params[b]:
                    raise SystemExit(f"{name}: TIFF parameters differ between scenes")
                f.write(data)
                index[t, b] = (pos, len(data))
                pos += len(data)
    index.tofile(os.path.join(cd, "index.i64"))
    meta = {"bands": ["b04", "b08", "scl"], "params": params, "T": T,
            "bytes": {name: int(index[:, b, 1].sum()) for b, (_, name, _, _) in enumerate(bands)}}
    json.dump(meta, open(os.path.join(cd, "index.json"), "w"), indent=1)
    print("compressed bytes:", meta["bytes"], "params:", params)

    # check: decode in Python and compare with the stack
    sd = os.path.join(args.data, "stack")
    stack = {"b04": np.memmap(os.path.join(sd, "b04.u16"), np.uint16, "r", shape=(T, W, W)),
             "b08": np.memmap(os.path.join(sd, "b08.u16"), np.uint16, "r", shape=(T, W, W)),
             "scl": np.memmap(os.path.join(sd, "scl.u8"), np.uint8, "r", shape=(T, W // 2, W // 2))}
    for b, (_, name, _, _) in enumerate(bands):
        p = params[b]
        if p["compression"] not in (8, 32946) or p["predictor"] not in (1, 2):
            raise SystemExit(f"{name}: unsupported compression {p['compression']} / predictor {p['predictor']}")
        dt = np.uint16 if p["bits"] == 16 else np.uint8
        blob = open(os.path.join(cd, f"{name}.bin"), "rb").read()
        for t in range(T):
            o, n = index[t, b]
            a = np.frombuffer(zlib.decompress(blob[o:o + n]), dt).reshape(p["tile_h"], p["tile_w"])
            if p["predictor"] == 2:
                a = undo_predictor(a)
            if not np.array_equal(a, stack[name][t]):
                raise SystemExit(f"{name} scene {t}: decoded tile differs from the stack")
    print(f"all {3 * T} tiles decode bit-identically to the stack")


if __name__ == "__main__":
    main()
