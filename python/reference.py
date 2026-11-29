"""NumPy reference implementations: the definition of correct for every kernel.

They mirror the source Earth Engine pipeline:
  - NDVI = (NIR - Red) / (NIR + Red) on reflectance, per scene
  - growing-season composite = per-pixel median of per-scene NDVI
  - Gi* = (sum - m*mean) / (s * sqrt(m*(n-m)/(n-1))), square binary window,
    mask-aware counts m, global mean, sample std s and count n over valid pixels

The one deliberate difference is the cloud mask: the pipeline uses Cloud
Score+ (an Earth Engine product); offline and on board, the Sentinel-2 L2A
scene classification (SCL) is what exists.
"""
import numpy as np

VALID_SCL = (4, 5, 6, 7)        # vegetation, not-vegetated, water, unclassified
NDVI_Q = 10000                  # int16 quantization: NDVI * 1e4
I16_INVALID = np.int16(32767)   # +inf sentinel for the int16 sorting network


def upsample_scl(scl):
    """20 m -> 10 m nearest neighbour: pixel (i, j) uses SCL(i//2, j//2)."""
    return np.repeat(np.repeat(scl, 2, axis=-2), 2, axis=-1)


def valid_mask(b04, b08, scl):
    s = upsample_scl(scl)
    return np.isin(s, VALID_SCL) & (b04 > 0) & (b08 > 0)


def ndvi(b04, b08, scl, dn_offset=0):
    """K1. float32 NDVI, NaN where invalid.

    NDVI = (B08 - B04) / (B08 + B04) on the delivered DNs: the 1e-4 scale
    cancels, and the Earth Search L2A DNs already have the baseline-04.00
    offset removed (dn_offset = 0, decided per scene from the pixels by
    data/fetch.py). The offset parameter exists for raw baseline >= 04.00 data;
    reflectance is then (DN + offset), clipped at 0. Valid pixels have
    B04 > 0 and B08 > 0, so the denominator is positive and |NDVI| < 1.
    Computed in float64, returned float32.
    """
    ok = valid_mask(b04, b08, scl)
    r = np.maximum(b04.astype(np.int32) + dn_offset, 0).astype(np.float64)
    n = np.maximum(b08.astype(np.int32) + dn_offset, 0).astype(np.float64)
    den = n + r
    ok &= den > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        v = (n - r) / den
    return np.where(ok, v, np.nan).astype(np.float32)


def quantize(v):
    """float32 NDVI -> int16 NDVI*1e4, round-half-even of the float32 product
    (the C rule exactly); NaN -> the 32767 sentinel."""
    v = np.asarray(v, np.float32)
    q = np.rint(v * np.float32(NDVI_Q))
    return np.where(np.isnan(v), I16_INVALID, np.nan_to_num(q)).astype(np.int16)


def median_composite(stack):
    """K2. Per-pixel median over axis 0 of valid (non-NaN) values: the mean of
    the two middle values for even counts, NaN where none (numpy.nanmedian)."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmedian(stack.astype(np.float64), axis=0).astype(np.float32)


def median_composite_q(qstack):
    """K2 on int16-quantized NDVI, float32 output computed exactly as the C
    code does: ((float32)(a + b) * 0.5) / 10000 for the two middle values
    (a == b for odd counts); NaN where no scene is valid."""
    q = np.sort(qstack, axis=0)                      # sentinel 32767 sorts last
    k = (qstack != I16_INVALID).sum(axis=0)
    lo = np.clip((k - 1) // 2, 0, None)
    hi = k // 2
    a = np.take_along_axis(q, lo[None], axis=0)[0].astype(np.int32)
    b = np.take_along_axis(q, np.minimum(hi, q.shape[0] - 1)[None], axis=0)[0].astype(np.int32)
    out = (np.float32(1) * (a + b).astype(np.float32) * np.float32(0.5)) / np.float32(NDVI_Q)
    return np.where(k > 0, out, np.nan).astype(np.float32)


def _box_sum(a, r):
    """Sum over the (2r+1)^2 window, truncated at the image border (pixels
    outside the image count as masked). float64 summed-area table."""
    H, W = a.shape
    S = np.zeros((H + 1, W + 1), np.float64)
    S[1:, 1:] = np.cumsum(np.cumsum(a, axis=0, dtype=np.float64), axis=1)
    i = np.arange(H)
    j = np.arange(W)
    i0 = np.clip(i - r, 0, H)[:, None]
    i1 = np.clip(i + r + 1, 0, H)[:, None]
    j0 = np.clip(j - r, 0, W)[None, :]
    j1 = np.clip(j + r + 1, 0, W)[None, :]
    return S[i1, j1] - S[i0, j1] - S[i1, j0] + S[i0, j0]


def gistar(x, r=3):
    """K3. Getis-Ord Gi* z-scores, float32, NaN where the centre is invalid."""
    valid = ~np.isnan(x)
    v = x[valid].astype(np.float64)
    n = v.size
    if n < 2:
        return np.full(x.shape, np.nan, np.float32)
    xbar = v.mean()
    s = v.std(ddof=1)
    xf = np.where(valid, x, 0).astype(np.float64)
    local_sum = _box_sum(xf, r)
    m = _box_sum(valid.astype(np.float64), r)
    num = local_sum - m * xbar
    inner = np.maximum(m * (n - m) / (n - 1), 1e-9)
    z = num / (np.sqrt(inner) * s)
    return np.where(valid, z, np.nan).astype(np.float32)


def gistar_stats(x):
    """Global (mean, sample std, n) over valid pixels, float64."""
    v = x[~np.isnan(x)].astype(np.float64)
    return float(v.mean()), float(v.std(ddof=1)), int(v.size)
