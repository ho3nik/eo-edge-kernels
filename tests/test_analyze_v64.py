#!/usr/bin/env python3
"""Checks python/analyze_v64.py's pass marks (DESIGN §2f) on synthetic runs
with known answers: one campaign built to pass every mark, then campaigns that
each break one experiment the way the design names, plus the two discard rules
(throttled processes and moved frames).

    python3 tests/test_analyze_v64.py        (exit 0 when every check passes)
"""
import copy
import json
import math
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))
import analyze_v64 as V  # noqa: E402

rng = np.random.default_rng(11)
FK = 2_256_000
BOOTS = ("b1", "b2")
STATES = ("fresh", "late", "frag", "compact")
M2_SEQ = {1: 0.0, 16: 0.35, 24: 0.45, 32: 0.5, 47: 0.7, 64: 0.8, 141: 0.95}
M2_RND = {1: 0.0, 16: 0.0, 24: 0.0, 32: 0.002, 47: 0.006, 64: 0.03, 141: 0.6}


def noisy(x, n=2, sd=0.01):
    b = x * math.exp(rng.normal(0, sd))
    return [b * math.exp(rng.normal(0, sd / 2)) for _ in range(n)]


def sysd():
    return {"freq": [{"cpu": 4, "seconds": 2.0, "mean_mhz": FK / 1000, "top_mhz": FK / 1000, "top_share": 1.0}]}


class Camp:
    def __init__(self):
        self.lines, self.n = [], 0

    def add(self, cluster, boot, section, state, results, uptime=100.0, throttle=False):
        self.n += 1
        for res in results:
            res = dict(res)
            res["sys"] = sysd()
            if throttle:
                res["sys"]["freq"][0]["top_share"] = 0.5
            self.lines.append({"cluster": cluster, "boot": boot, "section": section, "state": state, "proc_n": self.n,
                               "pre": self.n, "uptime": uptime, "freq_khz": FK, "rc": 0, "t0": self.n, "t1": self.n + 1,
                               "result": res})

    def write(self, d):
        with open(os.path.join(d, "runs.jsonl"), "w") as f:
            for r in self.lines:
                f.write(json.dumps(r) + "\n")


def ks(k, pad, touch, th, m2, bw, pmu=None, stripes=None, m3=0.0, moved=0):
    r = {"test": "kstream", "threads": th, "k": k, "g": 16, "pitch": "pow2" if pad == 0 else "pad", "pad_lines": pad,
         "pf_bytes": 0, "plane_bytes": 2 << 20, "stripes": 6, "bytes_per_rep": 6 * k * (2 << 20), "pmu_reps": 2,
         "touch": touch, "phys_contig": 0.9 if touch == "seq" else 0.0, "m2": m2 if pad == 0 else 0.0,
         "m3": m3 if pad == 0 else 0.0, "d_share": 0.05 if touch == "seq" else 0.94, "frames_moved": moved,
         "reps": noisy(bw), "median": bw}
    if pmu:
        r["pmu"] = pmu
    if stripes:
        r["m2_stripes"], r["stripe_ms"] = stripes
    return r


def bw_of(k, pad, m2, th):
    """address-order slowdown grows with M2; the pad removes it"""
    base = 5.0 if th == 1 else 18.0
    return base if pad else base / (1 + 2.5 * m2)


def fmap_campaign(c, cluster="rk-a76", boots=BOOTS, states=STATES, rnd=M2_RND, gap_rnd=None):
    for b in boots:
        for st in states:
            k1 = (1, 16, 24, 32, 47, 64, 141) if st == "fresh" else (16, 32, 47)
            k4 = (1, 16, 32, 47) if st == "fresh" else (47,)
            up = 120.0 if st == "fresh" else 3000.0
            for p in range(6):
                for touch in ("seq", "shuffle"):
                    M = M2_SEQ if touch == "seq" else rnd
                    out = []
                    for k in k1:
                        for pad in (0, 37):
                            m2 = M[k]
                            g = m2 if touch == "seq" or gap_rnd is None else gap_rnd
                            stripes = None
                            if pad == 0 and touch == "seq" and k >= 2:
                                ms = np.clip(m2 + rng.normal(0, 0.15, 6), 0, 1)
                                stripes = (list(ms), [10 * (1 + 2.5 * m) * math.exp(rng.normal(0, 0.01)) for m in ms])
                            out.append(ks(k, pad, touch, 1, m2, bw_of(k, pad, g, 1), stripes=stripes,
                                          m3=0.3 if (k == 47 and touch == "seq") else 0.0))
                    c.add(cluster, b, "fmap", st, out, uptime=up + p)
                    out = [ks(k, pad, touch, 4, M[k], bw_of(k, pad, M[k] if touch == "seq" or gap_rnd is None else gap_rnd, 4))
                           for k in k4 for pad in (0, 37)]
                    c.add(cluster, b, "fmap", st, out, uptime=up + p)
                c.add(cluster, b, "fmap", st, [{"test": "read16", "threads": 1, "reps": noisy(5.0), "median": 5.0}])
                c.add(cluster, b, "fmap", st, [{"test": "read16", "threads": 4, "reps": noisy(18.0), "median": 18.0}])
            for p in range(3):                    # counter processes: L2 refills per line follow M2
                for touch in ("seq", "shuffle"):
                    M = M2_SEQ if touch == "seq" else rnd
                    out = []
                    for k in k1:
                        m2 = float(np.clip(M[k] + rng.normal(0, 0.02), 0, 1))
                        lines = 6 * k * (2 << 20) * 2 / 64
                        for pad in (0, 37):
                            pm = {"cpu_cycles": 1e9, "l2d_cache_refill": lines * (1.0 + 3 * (m2 if pad == 0 else 0))}
                            out.append(ks(k, pad, touch, 1, m2, 1.0, pmu=pm))
                    c.add(cluster, b, "fmapcnt", st, out)


def bench(core, th, layout, touch, t, cl):
    return {"kernel": "k2", "variant": "net_i16", "layout": layout, "touch": touch, "threads": th, "order": "real",
            "mask": "real", "runs": noisy(t), "t_med": t,
            "frames": {"stack": {"color_load": cl, "m2": 0.8 if touch in ("seq", "shuffle-other") and layout == "pow2"
                                 else 0.0, "frames_moved": 0}}}


KT = {("pow2", "seq"): (1.0, 0.9), ("pow2", "shuffle"): (0.6, 0.1), ("pow2", "shuffle-stack"): (0.62, 0.12),
      ("pow2", "shuffle-other"): (0.98, 0.9), ("pad", "seq"): (0.55, 0.3), ("pad", "shuffle"): (0.56, 0.1)}


def kstack_campaign(c, kt=KT):
    for b in BOOTS:
        for st in STATES:
            for cluster in ("rk-a76", "rk-a55"):
                for th in (1, 4):
                    for (lay, tch), (t, cl) in kt.items():
                        for p in range(5):
                            c.add(cluster, b, "kstack", st, [bench(cluster[-3:], th, lay, tch, t * (2 if "a55" in cluster else 1), cl)])


PLACE = {"ordered": (2.0, 0.7), "shuffled": (4.5, 0.0), "rand4k": (4.4, 0.0), "samel2": (1.8, 1.0),
         "samel3": (1.7, 1.0), "graded6": (4.6, 0.0), "graded8": (4.6, 0.0), "graded12": (3.6, 0.26),
         "graded24": (2.6, 0.51)}


def place_campaign(c, place=PLACE):
    for b in BOOTS:
        for p in range(6):
            for m, (bw, m2) in place.items():
                kk = (47,) if m.startswith("graded") else (16, 32, 47)
                out = []
                for k in kk:
                    for pad in (0, 37):
                        out.append({"test": "framebench", "mode": m, "k": k, "pad_lines": pad, "m2": m2 if pad == 0 else 0,
                                    "m3": 0.0, "phys_contig": 0.0, "frames_moved": 0,
                                    "reps": noisy(bw if pad == 0 else 5.0)})
                c.add("rk-a76", b, "place", "fresh", out)


def calib_campaign(c, scale=1.0):
    for b in BOOTS:
        for cluster in ("rk-a76", "rk-a55"):
            for p in range(3):
                n = 524288
                c.add(cluster, b, "calib", "calib", [{"test": "calib", "mode": "randline", "reads": n, "pmu": {
                    "l1d_cache_refill": 1.02 * n * scale, "l2d_cache_refill": 1.10 * n * scale,
                    "l3d_cache_refill": 1.08 * n * scale, "dtlb_walk": 1.0 * n}}])
                n = 100000000
                for match, lines, l1 in (("both", 12, 0.97), ("both", 5, 0.7), ("va", 12, 0.98), ("pa", 12, 0.01)):
                    c.add(cluster, b, "calib", "calib", [{"test": "calib", "mode": "l1set", "match": match, "nlines": lines,
                                                         "reads": n, "pmu": {"l1d_cache_refill": l1 * n * scale,
                                                                             "l2d_cache_refill": 0.01 * n,
                                                                             "l3d_cache_refill": 0.0}}])


def analyze(c):
    with tempfile.TemporaryDirectory() as d:
        run_dir = os.path.join(d, "rk-a76-boot-x")
        os.makedirs(run_dir)
        c.write(run_dir)
        res, L = V.run([d], os.path.join(d, "out"))
        summary = open(os.path.join(d, "out", "summary.md")).read()
    return res, L, summary


FAILS = []


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg)
    if not cond:
        FAILS.append(msg)


def full(**kw):
    c = Camp()
    fmap_campaign(c, **kw.get("fmap", {}))
    kstack_campaign(c, **kw.get("kstack", {}))
    place_campaign(c, **kw.get("place", {}))
    calib_campaign(c, **kw.get("calib", {}))
    return c


def main():
    # 1. a campaign built to pass every mark
    c = full()
    res, L, summary = analyze(c)
    for e in "123456":
        check(res[e] == "pass", f"passing campaign: experiment {e} passes (got {res[e]})")
    bad = [m for m in L.V if m["verdict"] == "fail"]
    check(not bad, "passing campaign: no single mark fails" + (f" ({bad[0]['mark']}, {bad[0]['where']})" if bad else ""))

    # 2. discard rules: a throttled process and a process whose frames moved drop out entirely
    c2 = full()
    c2.add("rk-a76", "b1", "fmap", "fresh", [ks(47, 0, "seq", 1, 0.0, 99.0)], throttle=True)
    c2.add("rk-a76", "b1", "fmap", "fresh", [ks(47, 0, "seq", 1, 0.0, 99.0, moved=3), ks(47, 37, "seq", 1, 0.0, 99.0)])
    with tempfile.TemporaryDirectory() as d:
        os.makedirs(os.path.join(d, "r"))
        c2.write(os.path.join(d, "r"))
        R, info = V.load([d])
    check(len(info["throttled"]) == 1 and len(info["moved"]) == 1, "one throttled and one moved process are found")
    check(not any(x["res"].get("reps") and max(x["res"]["reps"]) > 90 for x in R),
          "both discarded processes are gone, including the moved process's padded record")

    # 3. experiment 1 fails when random order also crowds sets (M2 random 0.2 at 16-47)
    rnd = {k: (0.2 if 16 <= k <= 47 else v) for k, v in M2_RND.items()}
    res, L, _ = analyze(full(fmap={"rnd": rnd}))
    check(res["1"] == "fail", f"random-order M2 of 0.2: experiment 1 fails (got {res['1']})")

    # 4. experiments 2 and 3 fail when random order keeps the slowdown (no physical effect)
    res, L, summary = analyze(full(fmap={"gap_rnd": 0.7}))
    check(res["2"] == "fail" and res["3"] == "fail", f"random order keeps the gap: experiments 2 and 3 fail "
                                                     f"(got {res['2']}, {res['3']})")

    # 5. experiment 4 fails when the gain comes from the other buffers
    kt = dict(KT)
    kt[("pow2", "shuffle-stack")] = (0.97, 0.12)
    kt[("pow2", "shuffle-other")] = (0.63, 0.9)
    res, L, _ = analyze(full(kstack={"kt": kt}))
    check(res["4"] == "fail", f"gain from the other buffers: experiment 4 fails (got {res['4']})")
    # ...and a configuration whose layout 2 saves < 10% is reported but not evaluated
    kt = {k: (v[0] if k[0] == "pad" else 1.0 - 0.05 * (k[1] != "seq"), v[1]) for k, v in KT.items()}
    res, L, summary = analyze(full(kstack={"kt": kt}))
    check(res["4"] == "not tested" and "not evaluated" in summary,
          f"layout 2 saves 5%: experiment 4 not evaluated (got {res['4']})")

    # 6. experiment 5 fails when same-color placement does not slow the read
    pl = dict(PLACE)
    pl["samel2"] = (4.5, 1.0)
    res, L, _ = analyze(full(place={"place": pl}))
    check(res["5"] == "fail", f"same-color placement without slowdown: experiment 5 fails (got {res['5']})")
    # ...and when there is no step from m = 8 to m = 12
    pl = dict(PLACE)
    pl["graded12"] = (4.6, 0.26)
    res, L, _ = analyze(full(place={"place": pl}))
    check(res["5"] == "fail", f"no step from 8 to 12 planes: experiment 5 fails (got {res['5']})")

    # 7. experiment 6 fails when counters count twice
    res, L, _ = analyze(full(calib={"scale": 2.0}))
    check(res["6"] == "fail", f"counters double: experiment 6 fails (got {res['6']})")

    # 8. the registered pre-v6.4 analysis ignores the §2f sections
    import analyze as A
    recs = [dict(r, _dir="x") for r in full().lines]
    check(A.index(recs) == {} or all(not c.ks and not c.kern for c in A.index(recs).values()),
          "analyze.py reads none of the §2f sections")
    print(f"\n{'all passed' if not FAILS else f'{len(FAILS)} failed'}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
