#!/usr/bin/env python3
"""Fetch and pack the Sentinel-2 L2A inputs used by every benchmark.

Two datasets, both from tile 40SGF (Mashhad plain, Khorasan-Razavi), read from
the AWS open-data mirror through the Earth Search STAC API:

  stack/  all growing-season scenes (Nov 2024 - May 2025) over a 2048 window:
          b04.u16 and b08.u16 as [T][W][W], scl.u8 as [T][W/2][W/2]
  tile/   one full 10980 x 10980 tile from the clearest April 2025 scene:
          b04.u16, b08.u16 [H][W], scl.u8 [H/2][W/2]

Files are raw little-endian arrays, so the C harness can mmap them on any
board. manifest.json pins scene ids, the window, the DN offset of each scene
(decided from the pixels, see decide_offset) and SHA-256 sums: run with
--verify on a board to check it has identical bytes.

Usage:
    python data/fetch.py                     # W = 2048 window + full tile
    python data/subblock.py                  # cut the W = 1024 study block
    python data/fetch.py --verify            # check sums against manifest

Behind a TLS-intercepting proxy, point GDAL at its CA bundle with
GDAL_CURL_CA_BUNDLE=/path/to/ca.crt (rasterio otherwise forces certifi's).
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import os
import sys
import time
import urllib.request

import numpy as np

STAC = "https://earth-search.aws.element84.com/v1/search"
COLLECTION = "sentinel-2-l2a"
TILE = "MGRS-40SGF"
POINT = [59.45, 36.35]                      # inside 40SGF, west of Mashhad
SEASON = ("2024-11-01T00:00:00Z", "2025-05-31T23:59:59Z")
TILE_MONTH = ("2025-04-01T00:00:00Z", "2025-04-30T23:59:59Z")
HERE = os.path.dirname(os.path.abspath(__file__))
FULL = 10980


def _post(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def search(dt_range):
    """All items of TILE in the date range, oldest first, paginated."""
    body = {"collections": [COLLECTION],
            "intersects": {"type": "Point", "coordinates": POINT},
            "datetime": f"{dt_range[0]}/{dt_range[1]}", "limit": 100}
    items, r = [], _post(STAC, body)
    while True:
        items += [f for f in r["features"]
                  if f["properties"].get("grid:code") == TILE]
        nxt = [l for l in r.get("links", []) if l.get("rel") == "next"]
        if not nxt:
            break
        link = nxt[0]
        r = (_post(link["href"], link.get("body", body))
             if link.get("method", "GET") == "POST"
             else json.load(urllib.request.urlopen(link["href"], timeout=120)))
    items.sort(key=lambda f: (f["properties"]["datetime"], f["id"]))
    return items


def dn_offset(item, asset="red"):
    """Additive DN offset: NDVI is computed on (DN + offset).

    Processing baseline >= 04.00 stores DN = 10000 * reflectance + 1000. The
    Earth Search `sentinel-2-l2a` collection has already removed that 1000:
    such items carry `earthsearch:boa_offset_applied: true`, while their band
    metadata still lists offset -0.1. Same scene and window: red DN median 1352
    here vs 2352 in `sentinel-2-c1-l2a`. So the item flag wins over the band
    metadata; pixel_guard() below checks the result against the data."""
    p = item["properties"]
    if p.get("earthsearch:boa_offset_applied") is True:
        return 0
    rb = item["assets"][asset].get("raster:bands", [{}])[0]
    scale, off = rb.get("scale", 1e-4), rb.get("offset", 0.0)
    return int(round(off / scale))


def _env():
    """GDAL settings for fast, cache-friendly COG range reads."""
    import rasterio
    return rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR",
                        CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif",
                        GDAL_HTTP_MERGE_CONSECUTIVE_RANGES="YES",
                        GDAL_HTTP_MULTIPLEX="YES",
                        GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="2",
                        VSI_CACHE="TRUE", VSI_CACHE_SIZE=str(64 << 20))


def read(href, window=None, out_shape=None):
    """One band of a COG: a window, a decimated read (served from overviews),
    or the whole image. Retried, since public buckets occasionally drop."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.windows import Window
    for attempt in range(4):
        try:
            with _env(), rasterio.open(href) as ds:
                if window is not None:
                    r0, c0, h, w = window
                    return ds.read(1, window=Window(c0, r0, w, h))
                if out_shape is not None:
                    return ds.read(1, out_shape=out_shape, resampling=Resampling.nearest)
                return ds.read(1)
        except Exception as e:                    # noqa: BLE001 (network errors vary)
            if attempt == 3:
                raise
            print(f"  retry {href.split('/')[-1]}: {e}", file=sys.stderr)
            time.sleep(2 * (attempt + 1))


def ndvi_overview(item, factor):
    """NDVI and SCL of a whole tile at 1/factor resolution (for window choice)."""
    n = FULL // factor
    b4 = read(item["assets"]["red"]["href"], out_shape=(n, n)).astype(np.float64)
    b8 = read(item["assets"]["nir"]["href"], out_shape=(n, n)).astype(np.float64)
    sc = read(item["assets"]["scl"]["href"], out_shape=(n, n))
    ok = np.isin(sc, (4, 5, 6, 7)) & (b4 > 0) & (b8 > 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        nd = np.where(ok, (b8 - b4) / (b8 + b4), np.nan)
    return nd, sc


def pick_window(item, W, factor=16):
    """The W x W window (aligned to the COGs' 1024 tiles) with the most NDVI
    variation on the given scene, among windows that are >= 95% valid land and
    <= 5% water. Only used when no manifest pins the window."""
    nd, sc = ndvi_overview(item, factor)
    best, score = None, -1.0
    step, w = 1024, W // factor
    for r0 in range(0, FULL - W + 1, step):
        for c0 in range(0, FULL - W + 1, step):
            a, b = r0 // factor, c0 // factor
            win, s = nd[a:a + w, b:b + w], sc[a:a + w, b:b + w]
            if np.isnan(win).mean() > 0.05 or (s == 6).mean() > 0.05:
                continue
            v = float(np.nanstd(win))
            if v > score:
                best, score = (r0, c0), v
    if best is None:
        raise SystemExit("no window passes the validity filters")
    return best, score


def sha256(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def fetch_stack(items, r0, c0, W, outdir, workers):
    """All scenes over one window: b04/b08 [T][W][W] uint16, scl [T][W/2][W/2]."""
    os.makedirs(outdir, exist_ok=True)
    T = len(items)
    paths = {k: os.path.join(outdir, k) for k in ("b04.u16", "b08.u16", "scl.u8")}
    b04 = np.memmap(paths["b04.u16"], np.uint16, "w+", shape=(T, W, W))
    b08 = np.memmap(paths["b08.u16"], np.uint16, "w+", shape=(T, W, W))
    scl = np.memmap(paths["scl.u8"], np.uint8, "w+", shape=(T, W // 2, W // 2))

    def one(t):
        a = items[t]["assets"]
        b04[t] = read(a["red"]["href"], window=(r0, c0, W, W))
        b08[t] = read(a["nir"]["href"], window=(r0, c0, W, W))
        scl[t] = read(a["scl"]["href"], window=(r0 // 2, c0 // 2, W // 2, W // 2))
        return items[t]["id"]

    with cf.ThreadPoolExecutor(workers) as ex:
        for i, name in enumerate(ex.map(one, range(T))):
            print(f"  [{i + 1}/{T}] {name}")
    for m in (b04, b08, scl):
        m.flush()
    return paths


def fetch_tile(item, outdir):
    """One whole tile: b04/b08 [10980][10980] uint16, scl [5490][5490]."""
    os.makedirs(outdir, exist_ok=True)
    paths = {}
    for band, name in (("red", "b04.u16"), ("nir", "b08.u16"), ("scl", "scl.u8")):
        a = read(item["assets"][band]["href"])
        paths[name] = os.path.join(outdir, name)
        a.tofile(paths[name])
        print(f"  tile {name}: {a.shape} {a.dtype}")
    return paths


def pixel_guard(b04, scl, offset, what):
    """Fail if more than 1% of vegetation pixels (SCL = 4) would get negative
    red reflectance with this offset: the offset is then wrong."""
    s = np.repeat(np.repeat(scl, 2, axis=-2), 2, axis=-1)
    v = b04[s == 4].astype(np.int32)
    if v.size == 0:
        return
    bad = float(((v + offset) < 0).mean())
    if bad > 0.01:
        raise SystemExit(f"{what}: offset {offset} gives negative red reflectance on "
                         f"{bad:.1%} of vegetation pixels; the offset is wrong")


BASELINE_OFFSET = -1000          # processing baseline >= 04.00: DN = 1e4 * rho + 1000
APPLIED_MIN, PRESENT_MAX = 0.02, 0.005


def _share(b04, scl, classes):
    """share of red DNs < 1000 among pixels whose SCL is in `classes`"""
    s = scl if scl.shape == b04.shape else np.repeat(np.repeat(scl, 2, axis=-2), 2, axis=-1)
    v = b04[np.isin(s, classes)]
    return (float((v < 1000).mean()) if v.size else None), int(v.size)


def decide_offset(item, b04, scl, allow_network=True):
    """DN offset for one scene, decided by its pixels in both directions.

    The metadata cannot be trusted either way: 9 of the 47 season scenes carry
    earthsearch:boa_offset_applied=false, yet their vegetation red DNs show the
    1000 already removed. Vegetation (SCL = 4) and water (SCL = 6) red
    reflectance is almost always below 0.1, so with the offset removed a good
    share of their red DNs is below 1000; with it present, DN < 1000 means
    negative reflectance, which is rare noise. Rule on that share f:
      f >= 2%    offset removed          -> 0
      f <= 0.5%  offset still in the DNs -> -1000 (for baseline >= 04.00)
      between    no decision: fail
    Evidence, in order, first that has enough pixels: vegetation in the window
    (>= 1000 pixels), water in the window (>= 1000), then vegetation and then
    water over the whole tile from its 8x overview (>= 100 overview pixels,
    each the mean of 64). The source is recorded. A scene with no evidence at
    all returns None."""
    ev = {"id": item["id"], "flag": item["properties"].get("earthsearch:boa_offset_applied"),
          "metadata_offset": dn_offset(item)}
    f, n, src = None, 0, "none"
    for cls, name in (((4,), "window_vegetation"), ((6,), "window_water")):
        f, n = _share(b04, scl, cls)
        if n >= 1000:
            src = name
            break
    if src == "none" and allow_network:
        nn = FULL // 8
        tb = read(item["assets"]["red"]["href"], out_shape=(nn, nn))
        ts = read(item["assets"]["scl"]["href"], out_shape=(nn, nn))
        for cls, name in (((4,), "tile_vegetation"), ((6,), "tile_water")):
            f, n = _share(tb, ts, cls)
            if n >= 100:
                src = name
                break
    ev.update(source=src, pixels=n)
    if src == "none":
        return None, ev
    ev["red_below_1000"] = round(f, 4)
    if f >= APPLIED_MIN:
        return 0, ev
    if f <= PRESENT_MAX:
        return BASELINE_OFFSET, ev
    raise SystemExit(f"{item['id']}: {f:.2%} of vegetation red DNs below 1000; cannot tell "
                     f"whether the baseline offset is in the data")


def write_offsets(root, items, tile_item, W, guard=True):
    """stack/offsets.i32 (one int32 per scene) and tile/offset.i32, read by
    the C harness. Returns (offsets, evidence list)."""
    T = len(items)
    sd, td = os.path.join(root, "stack"), os.path.join(root, "tile")
    b04 = np.memmap(os.path.join(sd, "b04.u16"), np.uint16, "r", shape=(T, W, W))
    scl = np.memmap(os.path.join(sd, "scl.u8"), np.uint8, "r", shape=(T, W // 2, W // 2))
    dec, evid = [], []
    for t in range(T):
        o, ev = decide_offset(items[t], b04[t], scl[t])
        dec.append(o)
        evid.append(ev)
    known = [o for o in dec if o is not None]
    major = max(set(known), key=known.count) if known else 0
    for o, ev in zip(dec, evid):
        if o is None:
            ev["decided"] = f"majority ({major}); no vegetation evidence anywhere in the tile"
    offs = np.array([major if o is None else o for o in dec], np.int32)
    if guard:
        for t in range(T):
            pixel_guard(b04[t], scl[t], int(offs[t]), items[t]["id"])
    offs.tofile(os.path.join(sd, "offsets.i32"))
    if os.path.isdir(td):
        tb = np.memmap(os.path.join(td, "b04.u16"), np.uint16, "r", shape=(FULL, FULL))
        ts = np.memmap(os.path.join(td, "scl.u8"), np.uint8, "r", shape=(FULL // 2, FULL // 2))
        to, tev = decide_offset(tile_item, tb[:4096, :4096], ts[:2048, :2048], allow_network=False)
        to = major if to is None else to
        if guard:
            pixel_guard(tb[:4096, :4096], ts[:2048, :2048], to, tile_item["id"])
        np.array([to], np.int32).tofile(os.path.join(td, "offset.i32"))
        evid.append({"tile": tile_item["id"], **tev, "decided": to})
    return offs, evid


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--window", type=int, default=2048, choices=(1024, 2048))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--skip-tile", action="store_true")
    ap.add_argument("--verify", action="store_true",
                    help="only check files against manifest.json")
    ap.add_argument("--offsets-only", action="store_true",
                    help="recompute DN offsets for the pinned scenes, re-check and rewrite them")
    args = ap.parse_args()
    W = args.window
    root = os.path.join(HERE, f"w{W}")
    mpath = os.path.join(root, "manifest.json")

    if args.verify:
        man = json.load(open(mpath))
        bad = [k for k, v in man["sha256"].items()
               if sha256(os.path.join(root, k)) != v]
        print("OK, identical bytes" if not bad else f"MISMATCH: {bad}")
        return 1 if bad else 0

    if args.offsets_only:
        man = json.load(open(mpath))
        by_id = {f["id"]: f for f in search(SEASON)}
        items = [by_id[i] for i in man["stack"]["ids"]]
        tile_item = next(f for f in search(TILE_MONTH) if f["id"] == man["tile"]["id"])
        offs, evid = write_offsets(root, items, tile_item, W, guard=True)
        man["stack"]["dn_offset"] = [int(o) for o in offs]
        man["tile"]["dn_offset"] = int(np.fromfile(os.path.join(root, "tile/offset.i32"), np.int32)[0])
        man["offset_evidence"] = evid
        man["offset_note"] = ("DN offset decided per scene from vegetation pixels (decide_offset): "
                              "Earth Search l2a DNs already have the baseline-04.00 offset "
                              "removed, including scenes whose flag says otherwise")
        for k in ("stack/offsets.i32", "tile/offset.i32"):
            man["sha256"][k] = sha256(os.path.join(root, k))
        json.dump(man, open(mpath, "w"), indent=1)
        print("offsets:", sorted(set(man["stack"]["dn_offset"])), "tile:", man["tile"]["dn_offset"])
        return 0

    # Pinned scenes/window from an earlier run win, so every board fetches the
    # same bytes even if the archive later gains or reprocesses scenes.
    pinned = json.load(open(mpath)) if os.path.exists(mpath) else None
    season = search(SEASON)
    if pinned:
        by_id = {f["id"]: f for f in season}
        items = [by_id[i] for i in pinned["stack"]["ids"]]
        tile_item = next(f for f in search(TILE_MONTH) if f["id"] == pinned["tile"]["id"])
        r0, c0 = pinned["stack"]["row0"], pinned["stack"]["col0"]
        print(f"using pinned manifest: T={len(items)}, window ({r0},{c0})")
    else:
        items = season
        april = search(TILE_MONTH)
        tile_item = min(april, key=lambda f: f["properties"]["eo:cloud_cover"])
        print(f"{len(items)} season scenes; clearest April scene {tile_item['id']} "
              f"({tile_item['properties']['eo:cloud_cover']:.1f}% cloud)")
        (r0, c0), score = pick_window(tile_item, W)
        print(f"window ({r0},{c0}) size {W}, NDVI std {score:.3f}")

    os.makedirs(root, exist_ok=True)
    sp = fetch_stack(items, r0, c0, W, os.path.join(root, "stack"), args.workers)
    tp = {} if args.skip_tile else fetch_tile(tile_item, os.path.join(root, "tile"))
    offs_, evid_ = write_offsets(root, items, tile_item, W, guard=True)

    man = {
        "collection": COLLECTION, "tile": {"id": tile_item["id"], "shape": [FULL, FULL],
                                           "dn_offset": int(np.fromfile(os.path.join(root, "tile/offset.i32"), np.int32)[0]) if not args.skip_tile else None,
                                           "datetime": tile_item["properties"]["datetime"],
                                           "cloud_cover": tile_item["properties"]["eo:cloud_cover"]},
        "stack": {"ids": [f["id"] for f in items],
                  "datetimes": [f["properties"]["datetime"] for f in items],
                  "dn_offset": [int(o) for o in offs_],
                  "cloud_cover": [f["properties"]["eo:cloud_cover"] for f in items],
                  "T": len(items), "W": W, "row0": r0, "col0": c0},
        "crs": "EPSG:32640",
        "valid_scl": [4, 5, 6, 7],
        "offset_evidence": evid_,
        "sha256": {},
    }
    for k, p in list(sp.items()):
        man["sha256"][f"stack/{k}"] = sha256(p)
    for k, p in tp.items():
        man["sha256"][f"tile/{k}"] = sha256(p)
    json.dump(man, open(mpath, "w"), indent=1)
    print(f"wrote {mpath}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
