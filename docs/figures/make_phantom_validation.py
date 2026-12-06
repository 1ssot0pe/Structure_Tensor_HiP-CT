"""Figure 3: does rho* recover the true best scale? Phantoms with known directions.

a     two of the 27 phantoms (z vertical): mildest and strongest bending.
b, c  rho that best matches the refined field against rho that best matches
      the true directions, with the field refined looking ahead only (b, the
      recorded method) or both ways along the fibre (c).
d     median error to the true direction, per run, grouped by bending.

Reads results/phantom_rho.json (4_optimising_parameters/phantom_validation.py).
Writes phantom_validation.png (600 dpi) and phantom_validation.pdf (vector).

    python docs/figures/make_phantom_validation.py
"""

import json
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import numpy as np                                       # noqa: E402
from matplotlib.lines import Line2D                      # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [HERE, os.path.join(ROOT, "4_optimising_parameters")]
from figstyle import (BLACK, BLUE, GREEN, GREY, LABEL, MM, PANEL, PURPLE, SMALL,  # noqa: E402
                      VERMILION, apply)
from phantom_validation import N, N_SEEDS, make_phantom  # noqa: E402

OUT = os.path.join(HERE, "phantom_validation")
W, H = 190, 64                                           # mm
BENDS = {96: "Mild", 48: "Medium", 24: "Strong"}
STARTS = {1.41: (BLUE, "o"), 2.45: (VERMILION, "^")}


def load():
    with open(os.path.join(ROOT, "results", "phantom_rho.json")) as f:
        d = json.load(f)
    runs = {"forward": [], "both": []}
    for r in d["runs"].values():
        if r["n_seeds"] == N_SEEDS:
            runs[r.get("cone", "forward")].append(r)   # the first records predate --cone
    assert len(runs["forward"]) == len(runs["both"]) == 54, "grid incomplete"
    return np.array(d["rhos"]), runs


def main():
    apply()
    rhos, runs = load()
    fig = plt.figure(figsize=(W * MM, H * MM))

    def axes(x, y, w, h):                                # in mm
        return fig.add_axes([x / W, y / H, w / W, h / H])

    def letter(x, s):
        fig.text(x / W, 59 / H, s, fontsize=PANEL, fontweight="bold", va="center")

    def title(x, s):
        fig.text(x / W, 59 / H, s, fontsize=LABEL, ha="center", va="center")

    y0, side = 11, 44
    # a: example phantoms
    s = 20.5
    letter(6, "a")
    title(6 + s / 2, "Phantoms")
    for i, (wl, noise) in enumerate(((96, 1), (24, 3))):
        ax = axes(6, y0 + side - s - i * (s + 3), s, s)
        vol, _ = make_phantom(N, 6, wl, noise)
        ax.imshow(vol[:, N // 2], cmap="gray", vmin=np.percentile(vol, 1),
                  vmax=np.percentile(vol, 99), interpolation="nearest")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        ax.set_xlabel(f"{BENDS[wl]}, noise {noise}", fontsize=SMALL, labelpad=1)

    # b, c: rho_ref against rho_true
    lim = (1.25, 9.4)
    for x, ch, cone, name in ((38, "b", "forward", "Looking ahead (recorded)"),
                              (91, "c", "both", "Looking both ways")):
        ax = axes(x, y0, side, side)
        letter(x - (8 if ch == "b" else 5), ch)
        title(x + side / 2, name)
        ax.plot(lim, lim, color=GREY, lw=0.6, ls=(0, (3, 2)), zorder=1)
        cells = defaultdict(list)
        for r in runs[cone]:
            cells[int(np.argmin(r["to_truth"])),
                  int(np.argmin(r["to_refined"]))].append(round(r["rho0"], 2))
        for (i, j), starts in cells.items():             # runs sharing a cell sit side by side
            for k, s0 in enumerate(sorted(starts)):
                col, mk = STARTS[s0]
                ax.plot(rhos[i] * np.exp(0.042 * (k - (len(starts) - 1) / 2)), rhos[j],
                        mk, color=col, ms=2.7, mew=0)
        for set_ in ("x", "y"):
            getattr(ax, f"set_{set_}scale")("log", base=2)
            a = getattr(ax, f"{set_}axis")
            a.set_major_locator(FixedLocator([2, 4, 8]))
            a.set_minor_locator(NullLocator())
            a.set_major_formatter(lambda v, _p: f"{v:g}")
        ax.set_xlim(lim); ax.set_ylim(lim)
        ax.set_xlabel(r"True best $\rho$ (voxels)")
        if cone == "forward":
            ax.set_ylabel(r"$\rho$*, from the refined field (voxels)")
            ax.legend(handles=[Line2D([], [], ls="none", marker=m, ms=3, mew=0, color=c,
                                      label=rf"{k:.2f}") for k, (c, m) in STARTS.items()],
                      title=r"Starting $\rho$", loc="lower right", handletextpad=0.1,
                      borderaxespad=0, labelspacing=0.2)

    # d: error to the truth
    ax = axes(147, y0, 41, side)
    letter(139, "d")
    title(147 + 20.5, "Error to the true direction")
    series = (("Start", GREY, "forward", lambda r: r["start_error"]),
              ("Ahead", PURPLE, "forward", lambda r: r["refined_error"]),
              ("Both ways", GREEN, "both", lambda r: r["refined_error"]),
              ("Best plain tensor", BLACK, "both", lambda r: min(r["to_truth"])))
    for g, wl in enumerate(BENDS):
        for k, (_n, col, cone, val) in enumerate(series):
            v = np.sort([val(r) for r in runs[cone] if r["wavelength"] == wl])
            x = g + 0.21 * (k - 1.5)
            ax.plot(x + 0.05 * np.resize([-1, 0, 1], len(v)), v, "o", ms=1.7, mew=0,
                    color=col, alpha=0.5)
            ax.plot([x - 0.09, x + 0.09], [np.median(v)] * 2, color=col, lw=1.6,
                    solid_capstyle="butt")
    ax.set_xticks(range(3)); ax.set_xticklabels(BENDS.values())
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.5, 2.5); ax.set_ylim(0, 52); ax.set_yticks([0, 10, 20, 30, 40])
    ax.set_xlabel("Bending")
    ax.set_ylabel("Median error (°)")
    ax.legend(handles=[Line2D([], [], color=c, lw=1.6, label=n) for n, c, *_ in series],
              loc="upper left", ncol=2, handlelength=1.0, columnspacing=0.8,
              handletextpad=0.5, labelspacing=0.2, borderaxespad=0)

    fig.savefig(f"{OUT}.png", dpi=600)
    fig.savefig(f"{OUT}.pdf")
    print(f"wrote {OUT}.png and {OUT}.pdf")


if __name__ == "__main__":
    main()
