#!/usr/bin/env python3
"""Checks python/analyze.py's decision rules on synthetic runs with known
answers: four board clusters with chosen bandwidths, counters, DVFS
sensitivities and end-to-end times, plus one cluster whose k = 1 harness
check fails. Every verdict asserted below follows from DESIGN.md §2 and §2b
applied to the chosen numbers.

    python3 tests/test_analyze.py        (exit 0 when every check passes)
"""
import json
import math
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import analyze  # noqa: E402

rng = np.random.default_rng(7)
F_HI, F_LO = 2_400_000, 1_000_000
PX, T = 1 << 20, 47


def noisy(x, n, proc_sd=0.02, rep_sd=0.01):
    base = x * math.exp(rng.normal(0, proc_sd))
    return [base * math.exp(rng.normal(0, rep_sd)) for _ in range(n)]


def sysd(fk):
    return {"freq": [{"cpu": 0, "seconds": 2.0, "mean_mhz": fk / 1000, "top_mhz": fk / 1000, "top_share": 1.0}]}


def wrap(cluster, boot, section, fk, res):
    return {"cluster": cluster, "boot": boot, "section": section, "freq_khz": fk, "rc": 0, "t0": 0, "t1": 1, "result": res}


def kstream(cluster, boot, section, fk, th, k, g, pad, pf, bw, page, pmu=None, pid="p"):
    pitch = analyze.pitch_name(pad)
    res = {"test": "kstream", "isa": "neon", "threads": th, "k": k, "g": g, "pitch": pitch, "pad_lines": pad, "pf_bytes": pf,
           "plane_bytes": 2 << 20, "stripes": 2, "footprint_mb": 600, "llc_kb": 2048, "bytes_per_rep": 1e9,
           "page": page, "proc": pid, "pmu_reps": 2, "pmu": pmu or {}, "sys": sysd(fk)}
    reps = noisy(bw, 2) if not pmu else [bw, bw]
    res.update({"reps": reps, "median": float(np.median(reps))})
    return wrap(cluster, boot, section, fk, res)


def kernel(cluster, boot, section, fk, th, kern, var, layout, t, bpp, order="real", pmu=None, extra=None):
    runs = noisy(t, 2) if not pmu else [t, t, t]
    res = {"kernel": kern, "variant": var, "layout": layout, "order": order, "mask": "real", "threads": th, "isa": "neon",
           "page": 16384, "T": T, "W": 1024, "pf": 4, "pixels": PX, "bytes_per_px": bpp, "calls_per_run": 1,
           "runs": runs, "pmu_calls": 3, "pmu": pmu or {}, "sys": sysd(fk)}
    res.update(extra or {})
    return wrap(cluster, boot, section, fk, res)


def ceil(cluster, boot, fk, th, test, bw):
    return wrap(cluster, boot, "ceilings", fk, {"test": test, "threads": th, "reps": noisy(bw, 5), "page": 16384, "sys": sysd(fk)})


def cluster_runs(name, al47=2.0, al141=3.6, k1_over_read=1.0, rk55=False, page=16384, tlb16=False,
                 cache_fused=False, flat_incore=False, flat_refill47=False, k1_speedup=None):
    """one cluster, 3 boots x 8 processes. BW in GB/s at 1 thread; all-thread
    numbers are 3.2x, with a residual that grows."""
    out = []
    for b in ("b1", "b2", "b3"):
        for th in (1, 4):
            sc = 1.0 if th == 1 else 3.2
            bw1 = 5.0 * sc
            for p in range(8):
                pid = f"{b}-{th}-{p}"
                for freq, fk, sec in (("hi", F_HI, "kstream"), ("lo", F_LO, "dvfs")):
                    m = 1.0 if freq == "hi" else 0.98          # memory: almost frequency-insensitive
                    pts = {(1, 16, 37, 0): bw1 * k1_over_read, (1, 16, 37, 512): bw1 * k1_over_read,
                           (47, 16, 0, 0): bw1 * 0.8 / al47, (47, 16, 37, 0): bw1 * 0.8, (47, 16, 37, 512): bw1 * 0.8 * 1.02,
                           (141, 16, 0, 0): bw1 * 0.72 / al141, (141, 16, 37, 0): bw1 * 0.72, (141, 16, 37, 512): bw1 * 0.72 * 1.2,
                           (47, 64, 0, 0): bw1 * 0.6, (47, 64, 37, 0): bw1 * 0.85, (141, 128, 0, 0): bw1 * 0.4, (141, 128, 37, 0): bw1 * 0.75}
                    if th > 1:                                  # residual grows with threads
                        pts[(47, 16, 37, 512)] *= 0.85
                        pts[(141, 16, 37, 512)] *= 0.85
                    for (k, g, pad, pf), bw in pts.items():
                        if freq == "lo" and (k, g) not in ((1, 16), (47, 16), (141, 128)):
                            continue
                        out.append(kstream(name, b, sec, fk, th, k, g, pad, pf, bw * m, page, pid=pid))
                    if freq == "hi":
                        out.append(ceil(name, b, fk, th, "read16", bw1))
                        out.append(ceil(name, b, fk, th, "read", bw1))
            # pad factorial at 1 thread: a TLB-set effect (pads 64, 65 recover; pad 1 does not)
            if th == 1:
                for p in range(8):
                    for k in (24, 32, 47, 64):
                        bpow2, b37 = 2.0, 4.0
                        for pad, bw in ((0, bpow2), (37, b37), (1, bpow2 * 1.05), (8, bpow2 * 1.1), (32, bpow2 * 1.1),
                                        (64, b37 * 0.95), (65, b37)):
                            out.append(kstream(name, b, "pads", F_HI, 1, k, 16, pad, 0, bw, page, pid=f"{b}-pads-{p}"))
            # counters (3 processes per point): refills per line, DTLB refills per KB, LLC traffic
            for p in range(3):
                def cnt(k, pad, pf, l1, l2, tlb, llc):
                    lines = 1e9 * 2 / 64
                    kb = 1e9 * 2 / 1024
                    pmu = {"cpu_cycles": 1e9, "l1d_cache_refill": l1 * lines, "l2d_cache_refill": l2 * lines,
                           "l3d_cache_refill": llc * lines * 0.9, "l3d_cache_wb": llc * lines * 0.1,
                           "l1d_tlb_refill": tlb * kb, "dtlb_walk": tlb * kb * 0.1}
                    return kstream(name, b, "knee", F_HI, th, k, 16 if k != 1 or pf != -1 else 64, pad, pf, 1.0, page, pmu=pmu)
                tl = 0.05 if not tlb16 else 0.02
                out.append(cnt(47, 0, 0, 1.0 if flat_refill47 else 3.5, 1.0 if flat_refill47 else 1.2, tl * 5, 1.0))
                out.append(cnt(47, 37, 0, 1.0, 1.0, tl * 5, 1.0))
                out.append(cnt(47, 37, 512, 1.0, 1.0, tl * 5, 1.05))
                out.append(cnt(141, 0, 0, 3.8, 3.0 if page == 16384 else 1.5, tl * 6, 1.0))
                out.append(cnt(141, 37, 0, 1.0, 1.0, tl * 6, 1.0))
                out.append(cnt(141, 37, 512, 1.0, 1.0, tl * 6, 1.3))
                out.append(cnt(1, 37, 0, 1.0, 1.0, tl, 1.0))
                calib = kstream(name, b, "ceilings", F_HI, th, 1, 64, 37, 0, 1.0, page,
                                pmu={"l1d_cache_refill": 1e9 * 2 / 64, "l3d_cache_refill": 0.9e9 * 2 / 64, "l3d_cache_wb": 0.1e9 * 2 / 64})
                out.append(calib)
            # kernels: times in seconds per call; blk at 0.9 x M_STREAM (memory-bound), fused blk in-core-bound
            bpp_i16 = 2 * T + 4
            m_stream = bw1 * 1e9 / bpp_i16                     # pixels/s
            t_blk = PX / (0.9 * m_stream)
            tl = {"pow2": t_blk * 2.0, "pow2pf": t_blk * 1.9, "pad": t_blk * 1.3, "pf": t_blk * 1.05, "blk": t_blk, "blkpf": t_blk}
            if rk55:                                            # A55: in-core, layouts within 5%
                tl = {l: t_blk * 2.0 * (1.05 if l in ("pow2", "pad", "pow2pf", "pf") else 1.0) for l in tl}
            for p in range(5):
                for freq, fk, sec in (("hi", F_HI, "kernels"), ("lo", F_LO, "dvfs")):
                    for lay, t in tl.items():
                        f = 1.03 if not rk55 else 2.3
                        out.append(kernel(name, b, sec, fk, th, "k2", "net_i16", lay, t * (f if freq == "lo" else 1), bpp_i16))
                        out.append(kernel(name, b, sec, fk, th, "fused", "fused_i16", lay, t * 0.8 * (2.3 if freq == "lo" else 1), 4.25 * T + 4))
                    out.append(kernel(name, b, sec, fk, th, "unfused", "net_i16", "blk", t_blk * 1.5 * (1.04 if freq == "lo" else 1), 8.25 * T + 4))
                    out.append(kernel(name, b, sec, fk, th, "k2", "net_f32_i16", "blk", t_blk * 1.1 * (1.03 if freq == "lo" else 1), bpp_i16))
                    for kern, var, tin in (("k2", "net_i16", t_blk * 0.4), ("k2", "net_f32_i16", t_blk * 0.6), ("fused", "fused_i16", t_blk * 0.75)):
                        out.append(kernel(name, b, "incore" if freq == "hi" else "dvfs", fk, th, kern, var, "incore",
                                          tin * ((1.2 if flat_incore else 2.4) if freq == "lo" else 1), bpp_i16))
                    # RQ5 mixed: half the clock sensitivity of the in-core ceiling (s = 0.5)
                    out.append(kernel(name, b, sec, fk, th, "k2", "net_f32", "blk", t_blk * 1.2 * (2.4 ** 0.5 if freq == "lo" else 1), 4 * T + 4))
                    if k1_speedup:                              # K1: IEEE divide vs reciprocal + Newton
                        out.append(kernel(name, b, sec, fk, th, "k1", "simd_div", "blk", t_blk * k1_speedup, 4 * T + 4))
                        out.append(kernel(name, b, sec, fk, th, "k1", "simd_rcp", "blk", t_blk, 4 * T + 4))
                if cache_fused:                                 # RQ5 cache: in-core-like scaling, but L1D refills
                    pmu = {"l1d_cache_refill": 0.2 * PX * T * 3}                     # 0.2 per pixel-date
                    out.append(kernel(name, b, "counters", F_HI, th, "fused", "fused_i16", "blk", 1.0, 4.25 * T + 4, pmu=pmu))
            if th == 1:                                         # RQ3 ladder
                mps = {"real": 8, "shuf25": 10, "shuf50": 12, "shuf75": 14, "shuffled": 16, "sorted": 4}
                for p in range(5):
                    for o, mp in mps.items():
                        cyc = 400 + 15 * mp
                        t = cyc * PX / (F_HI * 1e3)
                        work = {"cmp_per_px": 67.3, "swaps_per_px": 24.6}
                        out.append(kernel(name, b, "ladder", F_HI, 1, "k2", "qs_branchy", "blk", t, 4 * T + 4, order=o, extra=work))
                        out.append(kernel(name, b, "ladder", F_HI, 1, "k2", "qs_branchless", "blk", t / 1.4 if o == "real" else t / 1.6,
                                          4 * T + 4, order=o, extra={"cmp_per_px": 67.3, "swaps_per_px": 49.3}))
                for o, mp in mps.items():
                    pmu = {"cpu_cycles": (400 + 15 * mp) * PX * 3, "br_mis_pred_retired": mp * PX * 3, "inst_retired": 900 * PX * 3}
                    out.append(kernel(name, b, "ladder", F_HI, 1, "k2", "qs_branchy", "blk", 1.0, 4 * T + 4, order=o, pmu=pmu,
                                      extra={"cmp_per_px": 67.3, "swaps_per_px": 24.6}))
        # end to end (all threads): decode 5x the median
        for p in range(5):
            st = {"read": [0.02] * 2, "inflate": noisy(0.45, 2), "predictor": noisy(0.05, 2), "layout": noisy(0.04, 2),
                  "decode_fused": [0.0] * 2, "median": noisy(0.1, 2), "gistar": [0.002] * 2}
            out.append(wrap(name, b, "e2e", F_HI, {"kernel": "e2e", "decoder": "libdeflate", "mode": "separate", "threads": 4,
                                                   "runs": 2, "T": T, "stages_runs": st, "stages_med": {k: float(np.median(v)) for k, v in st.items()}}))
    return out


TOUCH_PS = {1: 1.0, 16: 1.0, 24: 1.0, 32: 1.0, 47: 1.0, 64: 1.6, 141: 1.6}    # virtual factor P_s
TOUCH_PH = {1: 1.0, 16: 1.0, 24: 1.3, 32: 2.0, 47: 3.0, 64: 2.5, 141: 3.0}    # physical factor P_o / P_s


def phys_cluster(name):
    """§2c/§2d: both touch orders in one section. Physical factor at k >= 24; under
    shuffled touch a TLB-set effect at k = 64 (pads 1, 8, 32 keep it) and an L1D-set
    effect at k = 141 (pads 8, 32, 64 keep it). Counters: ordered L2D refills high at
    k = 47 (L2 sets), ordered L3D refills high at k = 141 (L3 sets)."""
    out = []
    for b in ("b1", "b2", "b3"):
        for touch in ("seq", "shuffle"):
            for p in range(8):
                pid = f"{b}-{touch}-{p}"
                for k, Ps in TOUCH_PS.items():
                    P = Ps * (TOUCH_PH[k] if touch == "seq" else 1.0)
                    for pad in (0, 1, 8, 32, 37, 64, 65):
                        keeps = (k == 64 and pad in (1, 8, 32)) or (k == 141 and pad in (8, 32, 64))
                        bw = 4.0 / P if pad == 0 else 4.0 / Ps if keeps else 4.0
                        r = kstream(name, b, "phys", F_HI, 1, k, 16, pad, 0, bw, 4096, pid=pid)
                        r["result"].update({"touch": touch, "phys_contig": 0.9 if touch == "seq" else 0.0,
                                            "color_load": 0.5 if touch == "seq" else 0.1})
                        out.append(r)
            for p in range(3):
                for k in (16, 24, 32, 47, 64, 141):
                    for pad in (0, 37):
                        pw = pad == 0
                        l1 = 4.0 if pw and k == 141 else 1.0
                        l2 = 3.0 if pw and k == 47 and touch == "seq" else 1.0
                        l3 = 2.0 if pw and k == 141 and touch == "seq" else 1.0
                        wk = 64.0 if pw and k == 64 else 0.25
                        lines, kb = 1e9 * 2 / 64, 1e9 * 2 / 1024
                        pmu = {"l1d_cache_refill": l1 * lines, "l2d_cache_refill": l2 * lines, "l3d_cache_refill": l3 * lines,
                               "dtlb_walk": wk * kb}
                        r = kstream(name, b, "phys", F_HI, 1, k, 16, pad, 0, 1.0, 4096, pmu=pmu)
                        r["result"]["touch"] = touch
                        out.append(r)
        out.append(kstream(name, b, "ceilings", F_HI, 1, 1, 64, 37, 0, 1.0, 4096,
                           pmu={"l1d_cache_refill": 1e9 * 2 / 64, "l3d_cache_refill": 1e9 * 2 / 64}))
    return out


def model_csv(path):
    """a synthetic predictions.csv for rk-a76 at 4 KB pages: 'good' matches
    phys_cluster's shuffled-touch data; 'bad' predicts L1D, L2 and TLB-set
    aliasing from k = 16-24"""
    rows = ["cluster,variant,page,k,pad,l1_mpl,l2_mpl,l3_mpl,dtlb_mpkb,walks_pkb"]
    for k in analyze.KGRID:
        for pad in (0, 1, 8, 32, 37, 64, 65):
            g1 = 4.0 if k == 141 and pad in (0, 8, 32, 64) else 1.0
            gw = 64.0 if k == 64 and pad in (0, 1, 8, 32) else 0.25
            rows.append(f"rk-a76,good,4K,{k},{pad},{g1},1.0,1.0,{gw},{gw}")
            b1 = 4.0 if k >= 16 and pad in (0, 8, 32, 64) else 1.0
            b2 = 4.0 if k >= 24 and pad in (0, 8, 32) else 1.0
            bw = 64.0 if k >= 24 and pad in (0, 1, 8, 32) else 0.25
            rows.append(f"rk-a76,bad,4K,{k},{pad},{b1},{b2},1.0,{bw},{bw}")
    open(path, "w").write("\n".join(rows) + "\n")


PAD2048_P = {16: 1.0, 24: 1.5, 32: 2.0, 47: 3.0, 64: 3.0, 141: 5.0}
PAD2048_F = {16: 0.0, 24: 0.0, 32: 0.0, 47: 0.0, 64: 0.5, 141: 1.0}


def phys16_cluster(name):
    """§2d Rule 1 at 16 KB pages, shaped like the committed pi5-a76 predictions with
    random frames at k = 47: pow2 misses 4.0 per line in the L1D and 3.83 in the L2;
    pad 64 (a quarter page) clears the L2 but not the L1D; the one-page pad (256)
    clears neither. Bandwidth follows the L2: f_1 = f_64 = 1, f_256 = 0. Ordered
    touch adds a physical factor of 1.5, which every pad removes."""
    out, Ps, Ph = [], 1.8, 1.5
    for b in ("b1", "b2", "b3"):
        for touch in ("seq", "shuffle"):
            for p in range(8):
                for k in (1, 47):
                    P = 1.0 if k == 1 else Ps * (Ph if touch == "seq" else 1.0)
                    for pad in (0, 1, 37, 64, 256):
                        bw = 4.0 / P if pad == 0 else 4.0 / Ps if (pad == 256 and k == 47) else 4.0
                        r = kstream(name, b, "phys", F_HI, 1, k, 16, pad, 0, bw, 16384, pid=f"{b}-{touch}-{p}")
                        r["result"].update({"touch": touch, "phys_contig": 0.9 if touch == "seq" else 0.0})
                        out.append(r)
            for p in range(3):
                for pad in (0, 37):
                    lines, kb = 1e9 * 2 / 64, 1e9 * 2 / 1024
                    pmu = {"l1d_cache_refill": (4.0 if pad == 0 else 1.0) * lines,
                           "l2d_cache_refill": (3.83 if pad == 0 else 1.0) * lines, "dtlb_walk": 0.0625 * kb}
                    r = kstream(name, b, "phys", F_HI, 1, 47, 16, pad, 0, 1.0, 16384, pmu=pmu)
                    r["result"]["touch"] = touch
                    out.append(r)
    return out


def fb_cluster(name, persist):
    """§2e: constructed layouts. persist=True: contiguous runs reproduce the
    ordered penalty and aligned colors do not; False: the reverse"""
    Pm = {"ordered": 3.0, "shuffled": 1.0, "rand": 1.0, "run4": 1.3 if persist else 1.0, "run16": 2.2 if persist else 1.0,
          "run64": 3.0 if persist else 1.0, "crowd": 1.0 if persist else 3.5, "align": 1.0 if persist else 3.6,
          "block": 4.2}
    out = []
    for b in ("b1", "b2", "b3"):
        for p in range(6):
            for m, P in Pm.items():
                for k in (47, 141):
                    for pad, bw in ((0, 12.0 / P), (37, 12.0)):
                        reps = noisy(bw, 2)
                        out.append(wrap(name, b, "framebench", F_HI, {"test": "framebench", "mode": m, "k": k, "pad_lines": pad,
                                                                     "reps": reps, "phys_contig": 0.0, "color_load": 0.1,
                                                                     "same_bits12_20": 0.0}))
    return out


def pad2048_cluster(name):
    """§2d Rule 2 on the dev host: f_2048 = 0 (L2 sets) at k = 24-47, 0.5 (mixed)
    at 64, 1 (LLC or DRAM side) at 141"""
    out = []
    for b in ("b1", "b2", "b3"):
        for p in range(8):
            for k, P in PAD2048_P.items():
                b0 = 4.0 / P
                for pad, bw in ((0, b0), (37, 4.0), (2048, b0 + PAD2048_F[k] * (4.0 - b0))):
                    out.append(kstream(name, b, "pad2048", F_HI, 1, k, 16, pad, 0, bw, 4096, pid=f"{b}-{p}"))
                if k in (47, 64, 141):          # §2b at 2 MB pages: pad 64 recovers (L1D excluded); none at k = 32
                    for pad, bw in ((0, b0), (37, 4.0), (64, 4.0)):
                        out.append(kstream(name, b, "pads", F_HI, 1, k, 16, pad, 0, bw, 4096, pid=f"{b}-pads-{p}"))
    return out


def energy_runs(name):
    """an e2e process drawing 3 W above a 2 W idle for 0.5 s of stage time per run"""
    out = []
    idle = wrap(name, "b1", "idle", F_HI, None)
    idle.update({"t0": 0.0, "t1": 10.0})
    out.append(idle)
    st = {"read": [0.0, 0.0], "inflate": [0.2, 0.2], "predictor": [0.0, 0.0], "layout": [0.0, 0.0],
          "decode_fused": [0.0, 0.0], "median": [0.05, 0.05], "gistar": [0.0, 0.0]}
    for i in range(5):
        r = wrap(name, "b1", "e2e", F_HI, {"kernel": "e2e", "decoder": "libdeflate", "mode": "separate", "threads": 4,
                                           "runs": 2, "T": T, "stages_runs": st, "stages_med": {k: float(np.median(v)) for k, v in st.items()}})
        r.update({"t0": 20.0 + 10 * i, "t1": 28.0 + 10 * i})
        out.append(r)
    power = "\n".join(f"{t / 10:.1f},0,{2.0 if t < 200 else 5.0}" for t in range(0, 700))
    return out, power


def main():
    recs = []
    recs += cluster_runs("pi5-a76", k1_speedup=1.05)
    recs += cluster_runs("pi5-a76-p4k", page=4096, tlb16=False, cache_fused=True, flat_refill47=True)
    recs += cluster_runs("rk-a76", al47=1.3, al141=2.0, page=4096, flat_incore=True)
    recs += cluster_runs("rk-a55", rk55=True, page=4096, k1_speedup=1.5)
    recs += cluster_runs("bad-x86", k1_over_read=0.8, page=4096)
    recs += phys_cluster("rk-a76-phys")
    recs += phys16_cluster("pi5-a76-16k")
    recs += fb_cluster("x86-fb-persist", True)
    recs += fb_cluster("x86-fb-crowd", False)
    recs += pad2048_cluster("vm-x86-thpalways")
    tmp = tempfile.mkdtemp()
    os.makedirs(os.path.join(tmp, "r"))
    os.makedirs(os.path.join(tmp, "e"))
    with open(os.path.join(tmp, "r", "runs.jsonl"), "w") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")
    erecs, power = energy_runs("pi5-a76-energy")
    with open(os.path.join(tmp, "e", "runs.jsonl"), "w") as f:
        for r in erecs:
            f.write(json.dumps(r) + "\n")
    open(os.path.join(tmp, "e", "power.csv"), "w").write(power + "\n")
    model_csv(os.path.join(tmp, "pred.csv"))
    analyze.PRED_CSV = os.path.join(tmp, "pred.csv")
    analyze.NBOOT = 1000
    cl, results = analyze.run([os.path.join(tmp, "r"), os.path.join(tmp, "e")], os.path.join(tmp, "out"))
    V = {name: {(q, w): v for q, w, c, v in res[1]} for name, res in results.items()}
    C = {name: {(q, w): c for q, w, c, v in res[1]} for name, res in results.items()}
    fails = []

    def check(name, q, w, expect, startswith=True):
        got = V.get(name, {}).get((q, w))
        ok = got is not None and (got.startswith(expect) if startswith else got == expect)
        print(("ok   " if ok else "FAIL ") + f"{name} | {q} | {w}: {got!r} (want {expect!r})")
        if not ok:
            fails.append((name, q, w))

    pi = "pi5-a76"
    check(pi, "Harness check: BW(k=1, g=16) / 16-byte STREAM read (valid if 0.9–1.1, point estimate)", "1 thread", "valid")
    check(pi, "RQ1 power-of-two penalty (pad / pow2; any set effect)", "k=47, 1 thread", "supported")
    check(pi, "RQ1 prefetch coverage/MLP (pad+pf / pad)", "k=47, 1 thread", "refuted")
    check(pi, "RQ1 prefetch coverage/MLP (pad+pf / pad)", "k=141, 1 thread", "supported")
    check(pi, "RQ1 residual (pad+pf / padded plateau)", "k=47, 1 thread", "supported")
    check(pi, "RQ1 residual (pad+pf / padded plateau)", "k=141, 1 thread", "inconclusive")
    check(pi, "RQ1 TLB pressure (DTLB refills per KB, k vs 1)", "k=47, 1 thread", "present")
    check(pi, "RQ1 largest mechanism", "k=47, 1 thread", "power-of-two penalty")
    check(pi, "RQ1 residual grows from 1 to all threads", "k=47", "yes")
    check(pi, "§2b pad factorial: which set effect", "k=47, 1 thread", "TLB-set dominant")
    check(pi, "RQ5 class", "k2 net_i16 blk, 1 thread", "memory")
    check(pi, "RQ5 class", "fused fused_i16 blk, 1 thread", "in-core")
    check(pi, "Thesis 1 kernel clause: blk ≥ 0.85 × STREAM in pixel units", "net_i16, 1 thread", "supported")
    check(pi, "RQ2 pow2 penalty pow2→pad", "net_i16, 1 thread", "faster (RQ5: start memory-bound)")
    check(pi, "RQ2 pow2 penalty pow2→pad", "fused_i16, 1 thread", "not applicable (RQ5: start in-core-bound)")
    check(pi, "RQ4a fusion (unfused / fused time)", "1 thread", "not applicable (RQ5: unfused memory, fused in-core")
    check(pi, "RQ3 (a) select vs branch, real order", "1 thread", "supported")
    check(pi, "RQ3 (b) real vs shuffled, branch variant", "1 thread", "supported")
    check(pi, "RQ3 (c) misprediction stall share (real order)", "1 thread", "inconclusive")
    check(pi, "RQ6 decode / median (inflate + predictor vs fused blocked int16 median)", "libdeflate, all (4) threads", "supported")
    check("rk-a55", "Thesis 2: int16 network blk vs pad ≤ 1.1×", "1 thread", "supported")
    check("rk-a55", "Thesis 2: int16 network on pad is in-core-bound (RQ5)", "1 thread", "in-core")
    check("bad-x86", "RQ1 power-of-two penalty (pad / pow2; any set effect)", "k=47, 1 thread", "invalid")
    check("bad-x86", "RQ1 prefetch coverage/MLP (pad+pf / pad)", "k=141, 1 thread", "invalid")
    check("cross-cluster", "Prediction 1: RK-A76 (4 KB pages) power-of-two penalty at k=47 smaller than Pi5-A76", "1 thread", "supported")
    check("cross-cluster", "RQ1 power-of-two penalty, Pi 5 page-size clause (L2D refill ratio higher at 16 KB)", "k=141", "supported")
    check("cross-cluster", "Contrast, same memory (RK3588S), different core: power-of-two penalty", "k=47, 1 thread", "differ")
    # RQ1 refill clause; RQ5 classes; K1
    check("pi5-a76-p4k", "RQ1 power-of-two penalty (pad / pow2; any set effect)", "k=47, 1 thread", "inconclusive (refill clause not met)")
    check("pi5-a76-p4k", "RQ5 class", "fused fused_i16 blk, 1 thread", "cache")
    check(pi, "RQ5 class", "k2 net_f32 blk, 1 thread", "mixed")
    check("rk-a76", "RQ5 class", "k2 net_i16 blk, 1 thread", "uninformative")
    check(pi, "K1 reciprocal + Newton vs IEEE divide (speedup)", "1 thread", "supported")
    check("rk-a55", "K1 reciprocal + Newton vs IEEE divide (speedup)", "1 thread", "supported")
    # §2c and §2d
    ph = "rk-a76-phys"
    check(ph, "§2c physical layout: is the pow2 gap physical or virtual?", "k=47, 1 thread", "physical")
    check(ph, "§2d Rule 1 physical effect (q = P_s / P_o)", "k=47, 1 thread", "present")
    check(ph, "§2d Rule 1 TLB-set effect", "k=47, 1 thread", "absent")
    check(ph, "§2d Rule 1 larger factor", "k=47, 1 thread", "physical")
    check(ph, "§2d Rule 1 TLB-set effect", "k=64, 1 thread", "present (")
    check(ph, "§2d Rule 1 page-offset L1D-set effect", "k=64, 1 thread", "absent")
    check(ph, "§2d Rule 1 page-offset L1D-set effect", "k=141, 1 thread", "present")
    check(ph, "§2d Rule 1 page-offset L2 set conflicts (L2D clause)", "k=141, 1 thread", "not shown")
    p16 = "pi5-a76-16k"                  # 16 KB pages: the L2 conflict that random frames keep (v6.2 fix)
    check(p16, "§2d Rule 1 physical effect (q = P_s / P_o)", "k=47, 1 thread", "present")
    check(p16, "§2d Rule 1 TLB-set effect", "k=47, 1 thread", "absent (f_1 exceeds f_256)")
    check(p16, "§2d Rule 1 page-offset L1D-set effect", "k=47, 1 thread", "present")
    check(p16, "§2d Rule 1 page-offset L2 set conflicts (L2D clause)", "k=47, 1 thread", "present")
    check(ph, "§2d Rule 1 TLB-set effect", "k=141, 1 thread", "absent")
    check(ph, "§2d Rule 2 physical structure (counters, ordered / shuffled refills)", "k=47, 1 thread", "L2 sets")
    check(ph, "§2d Rule 2 physical structure (counters, ordered / shuffled refills)", "k=141, 1 thread", "L3 sets")
    check(ph, "§2d Rule 3 model agreement", "rk-a76, 4K, good", "agrees")
    check(ph, "§2d Rule 3 model agreement", "rk-a76, 4K, bad", "disagrees")
    check(ph, "§2d Rule 3 preferred model variant", "rk-a76, 4K", "good")
    check("x86-fb-persist", "§2e which structure behind the 4 KB ordered-touch penalty", "k=47, 1 thread", "run persistence")
    check("x86-fb-crowd", "§2e which structure behind the 4 KB ordered-touch penalty", "k=47, 1 thread", "color crowding")
    check("x86-fb-crowd", "§2e contiguity adds to alignment", "k=47, 1 thread", "yes")
    check("x86-fb-persist", "§2e bits 17-20 add to bits 12-16", "k=47, 1 thread", "no")
    x = "vm-x86-thpalways"
    check(x, "§2d Rule 2 physical structure, 2 MB pages (f_2048)", "k=16, 1 thread", "not evaluated")
    check(x, "§2d Rule 2 physical structure, 2 MB pages (f_2048)", "k=47, 1 thread", "L2 sets")
    check(x, "§2d Rule 2 physical structure, 2 MB pages (f_2048)", "k=32, 1 thread", "bits 6-16 (L1D not excluded: no §2b pad-64 data)")
    check(x, "§2d Rule 2 physical structure, 2 MB pages (f_2048)", "k=64, 1 thread", "mixed")
    check(x, "§2d Rule 2 physical structure, 2 MB pages (f_2048)", "k=141, 1 thread", "LLC or DRAM side")
    check("pi5-a76-energy", "Energy per scene above idle (board sensor; e2e)", "libdeflate separate",
          f"{3.0 * 0.5 / (2 * T) * 1e3:.1f} mJ per scene")
    # per-boot ratios are reported, and the stall-share fit recovers p = 15
    c = C[pi][("RQ1 power-of-two penalty (pad / pow2; any set effect)", "k=47, 1 thread")]
    ok = c is not None and len(c["per_boot"]) == 3 and abs(c["ratio"] - 2.0) < 0.1
    print(("ok   " if ok else "FAIL ") + f"per-boot penalty ratios: {c and c['per_boot']}")
    fails += [] if ok else [("per-boot",)]
    v = V[pi][("RQ3 (c) misprediction stall share (real order)", "1 thread")]
    ok = "fitted p = 15.0" in v
    print(("ok   " if ok else "FAIL ") + f"p fit: {v}")
    fails += [] if ok else [("p-fit",)]
    print(f"\n{'all checks passed' if not fails else f'{len(fails)} checks FAILED'}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
