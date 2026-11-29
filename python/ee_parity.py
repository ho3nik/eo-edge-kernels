#!/usr/bin/env python3
"""Earth Engine parity check (DESIGN.md §6). Run where you have an Earth Engine
login (earthengine authenticate; earthengine set_project YOUR_PROJECT).

    python python/ee_parity.py --data data/w1024 [--project YOUR_PROJECT]

It answers four questions and writes <data>/refs/ee_parity.json:
  1. Which of the 47 Earth Search scenes exist in COPERNICUS/S2_SR_HARMONIZED
     (matched by date and spacecraft), including both 2024-12-13 tandem scenes.
  2. How Earth Engine's median handles an even count: a 4-image constant
     collection (1, 2, 3, 4) gives 2.5 (mean of the two middle values, as
     numpy.nanmedian and the kernels), 2 or 3.
  3. Per-pixel agreement of the Earth Engine season median of NDVI, with the
     same SCL mask, against refs/k2.f32 over the study block.
  4. Gi* (r = 3) computed as the pipeline's spatial.getis_ord does, on the
     Earth Engine composite at 10 m, against python/reference.py's gistar on
     the same composite (raster-wide statistics in both).
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import reference as ref  # noqa: E402

COLL = "COPERNICUS/S2_SR_HARMONIZED"
CRAFT = {"S2A": "Sentinel-2A", "S2B": "Sentinel-2B", "S2C": "Sentinel-2C"}


def pixels(ee, img, transform, n, band):
    """img on the study block's 10 m grid as an n x n numpy array (NaN = masked)."""
    req = {"expression": img.select([band]).unmask(-9999), "fileFormat": "NUMPY_NDARRAY",
           "grid": {"dimensions": {"width": n, "height": n},
                    "affineTransform": {"scaleX": transform[0], "shearX": 0, "translateX": transform[2],
                                        "shearY": 0, "scaleY": transform[4], "translateY": transform[5]},
                    "crsCode": "EPSG:32640"}}
    a = ee.data.computePixels(req)
    a = np.asarray(a[band] if a.dtype.names else a, np.float64)
    return np.where(a == -9999, np.nan, a)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default="data/w1024")
    ap.add_argument("--project", default=os.environ.get("EE_PROJECT"))
    args = ap.parse_args()
    import ee
    ee.Initialize(project=args.project) if args.project else ee.Initialize()

    man = json.load(open(os.path.join(args.data, "manifest.json")))
    W, r0, c0 = man["stack"]["W"], man["stack"]["row0"], man["stack"]["col0"]
    t = man["tile"]["proj_transform"]                   # [10, 0, x0, 0, -10, y0]
    tr = [t[0], 0, t[2] + c0 * t[0], 0, t[4], t[5] + r0 * t[4]]
    x0, y0 = tr[2], tr[5]
    region = ee.Geometry.Rectangle([x0, y0 + W * tr[4], x0 + W * tr[0], y0], ee.Projection("EPSG:32640"), False)
    out = {}

    # 1. scene matching
    ids = man["stack"]["ids"]
    want = {(i.split("_")[2], CRAFT[i.split("_")[0]]) for i in ids}
    col = (ee.ImageCollection(COLL).filter(ee.Filter.eq("MGRS_TILE", "40SGF"))
           .filterDate("2024-11-01", "2025-06-01"))
    info = col.aggregate_array("system:index").getInfo()
    craft = col.aggregate_array("SPACECRAFT_NAME").getInfo()
    have = {}
    for idx, sc in zip(info, craft):
        have.setdefault((idx[:8], sc), []).append(idx)
    out["scenes"] = {"earth_search": len(ids), "matched": sum(1 for k in want if k in have),
                     "missing": sorted(f"{d} {s}" for d, s in want if (d, s) not in have),
                     "duplicates": {f"{d} {s}": v for (d, s), v in have.items() if len(v) > 1 and (d, s) in want},
                     "tandem_2024_12_13": {s: ("20241213", s) in have for s in ("Sentinel-2A", "Sentinel-2C")}}
    keep = [v[0] for k, v in have.items() if k in want]

    # 2. even-count rule
    four = ee.ImageCollection([ee.Image.constant(v).toFloat() for v in (1, 2, 3, 4)]).median()
    out["even_count_median_of_1_2_3_4"] = four.reduceRegion(ee.Reducer.first(), ee.Geometry.Point([59.8, 36.4]),
                                                            10).getInfo().get("constant")

    # 3. composite parity, same SCL rule as the kernels
    def ndvi(img):
        scl = img.select("SCL")
        ok = scl.gte(4).And(scl.lte(7)).And(img.select("B4").gt(0)).And(img.select("B8").gt(0))
        return img.normalizedDifference(["B8", "B4"]).rename("ndvi").updateMask(ok)
    imgs = ee.ImageCollection(COLL).filter(ee.Filter.inList("system:index", keep)).map(ndvi)
    comp = imgs.median()
    e = pixels(ee, comp, tr, W, "ndvi")
    k2 = np.fromfile(os.path.join(args.data, "refs", "k2.f32"), np.float32).reshape(W, W).astype(np.float64)
    both = ~np.isnan(e) & ~np.isnan(k2)
    d = np.abs(e - k2)[both]
    out["composite"] = {"pixels": int(W * W), "nan_agree": float(np.mean(np.isnan(e) == np.isnan(k2))),
                        "max_abs_diff": float(d.max()) if d.size else None,
                        "share_within_1e-6": float(np.mean(d <= 1e-6)) if d.size else None,
                        "share_within_1e-3": float(np.mean(d <= 1e-3)) if d.size else None}

    # 4. Gi* as spatial.getis_ord computes it, raster-wide statistics
    k = ee.Kernel.square(radius=3, units="pixels", normalize=False)
    x = comp.rename("v")
    ls, lc = x.reduceNeighborhood(ee.Reducer.sum(), k), x.reduceNeighborhood(ee.Reducer.count(), k)
    st = x.reduceRegion(ee.Reducer.mean().combine(ee.Reducer.stdDev(), sharedInputs=True)
                        .combine(ee.Reducer.count(), sharedInputs=True),
                        region, 10, crs="EPSG:32640", maxPixels=1e10)
    xbar, s, n = ee.Number(st.get("v_mean")), ee.Number(st.get("v_stdDev")), ee.Number(st.get("v_count"))
    inner = lc.multiply(ee.Image(n).subtract(lc)).divide(n.subtract(1)).max(1e-9)
    gi = ls.subtract(lc.multiply(xbar)).divide(inner.sqrt().multiply(s)).rename("gi")
    ge = pixels(ee, gi, tr, W, "gi")
    gr = ref.gistar(e.astype(np.float32), 3).astype(np.float64)
    ok = ~np.isnan(ge) & ~np.isnan(gr)
    dz = np.abs(ge - gr)[ok]
    out["gistar"] = {"max_abs_dz": float(dz.max()) if dz.size else None,
                     "class_agreement_1.96": float(np.mean((np.abs(ge[ok]) > 1.96) == (np.abs(gr[ok]) > 1.96))),
                     "ee_stats": st.getInfo()}
    path = os.path.join(args.data, "refs", "ee_parity.json")
    json.dump(out, open(path, "w"), indent=1)
    print(json.dumps(out, indent=1))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
