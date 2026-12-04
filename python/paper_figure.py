#!/usr/bin/env python3
"""The letter's Fig. 1 from the second set of board runs.

    python3 python/paper_figure.py            -> docs/figures/board_states_a76.png

(a) Read test on Cortex-A76 cores at 47 planes: slowdown BW(37-line pad) /
BW(power of two) by memory state, one core (filled) and four cores (open),
address order and random order. Each point is the ratio of medians pooled over
the three boots; bars span the three per-boot ratios. (b) One core, counter
processes of all states, power-of-two pitch, 16 to 141 planes: count of the
L2D_CACHE_REFILL event per 64-byte line read against M2. One point per boot,
state, plane count and order. Same records and filters as analyze_v64.py.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze as A  # noqa: E402
import analyze_v64 as V  # noqa: E402

ADDR, RAND = "#D55E00", "#0072B2"          # address order, random order
NAMES = ["Fresh", "Late", "Fragm.", "Released"]


def points(R):
    pts = {}
    for th in (1, 4):
        for touch in ("seq", "shuffle"):
            for st in V.STATES:
                g = V.gap(V.A_G(R, st, 47, "pad", touch, th), V.A_G(R, st, 47, "pow2", touch, th))
                pts[(th, touch, st)] = (g["ratio"], min(g["per_boot"]), max(g["per_boot"]))
    return pts


def draw(R, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedFormatter, FixedLocator, NullLocator
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8,
                         "ytick.labelsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                         "ytick.direction": "out", "savefig.dpi": 400, "savefig.bbox": "tight"})
    Rc = [x for x in R if x["core"] == "a76"]
    pts = points(Rc)
    cells = V.m2_l2_cells(Rc, states=V.STATES, ks=(16, 24, 32, 47, 64, 141), touches=("seq", "shuffle"), th=1)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(3.5, 1.6), gridspec_kw={"wspace": 0.6})
    x = np.arange(len(V.STATES))
    for th, dxs, face in ((1, {"seq": -0.2, "shuffle": 0.0}, None), (4, {"seq": -0.07, "shuffle": 0.13}, "white")):
        for touch, col in (("seq", ADDR), ("shuffle", RAND)):
            y = np.array([pts[(th, touch, s)][0] for s in V.STATES])
            lo = np.clip(y - np.array([pts[(th, touch, s)][1] for s in V.STATES]), 0, None)
            hi = np.clip(np.array([pts[(th, touch, s)][2] for s in V.STATES]) - y, 0, None)
            ax1.errorbar(x + dxs[touch], y, yerr=[lo, hi], fmt="o", ms=3.6, color=col, ecolor=col, elinewidth=0.9,
                         capsize=1.5, zorder=3, markerfacecolor=face if face else col, markeredgewidth=0.9)
    ax1.set_yscale("log")
    ax1.set_ylim(1.4, 25)
    ax1.yaxis.set_major_locator(FixedLocator([2, 5, 10, 20]))
    ax1.yaxis.set_major_formatter(FixedFormatter(["2", "5", "10", "20"]))
    ax1.yaxis.set_minor_locator(NullLocator())
    ax1.set_xticks(x)
    ax1.set_xticklabels(NAMES, rotation=35, ha="right", rotation_mode="anchor")
    ax1.set_xlim(-0.5, len(V.STATES) - 0.5)
    ax1.set_ylabel("Power-of-two slowdown")
    ax1.text(1.45, 19.5, "address order", color=ADDR, fontsize=7, ha="left", va="center")
    ax1.text(0.9, 3.25, "random order", color=RAND, fontsize=7, ha="center", va="center")
    h = [Line2D([], [], ls="", marker="o", ms=3.6, color="#4D4D4D"),
         Line2D([], [], ls="", marker="o", ms=3.6, color="#4D4D4D", markerfacecolor="white", markeredgewidth=0.9)]
    ax1.legend(h, ["1 core", "4 cores"], loc="upper right", bbox_to_anchor=(1.02, 0.86), fontsize=6.5, frameon=False,
               handletextpad=0.1, borderaxespad=0.1, labelspacing=0.2)
    for touch, col in (("seq", ADDR), ("shuffle", RAND)):
        ax2.scatter([c[0] for c in cells if c[2][3] == touch], [c[1] for c in cells if c[2][3] == touch], s=9,
                    color=col, alpha=0.8, linewidths=0, zorder=3)
    ax2.set_xlim(-0.06, 1.06)
    ax2.set_xticks([0, 0.5, 1])
    ax2.set_xticklabels(["0", "0.5", "1"])
    ax2.set_ylim(bottom=0)
    ax2.margins(y=0.05)
    ax2.set_xlabel("Over-full share M2")
    ax2.set_ylabel("L2D refills per line")
    for ax, letter in ((ax1, "a"), (ax2, "b")):
        ax.text(-0.18, 1.05, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", ha="right", va="bottom")
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out)
    plt.close(fig)
    return pts, cells


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("path", nargs="?", default="results/v64")
    ap.add_argument("--out", default="docs/figures/board_states_a76.png")
    a = ap.parse_args()
    R, _ = V.load([a.path])
    pts, cells = draw(R, a.out)
    print(f"wrote {a.out}: {len(cells)} cells in panel b")


if __name__ == "__main__":
    main()
