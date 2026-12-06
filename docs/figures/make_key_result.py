"""Figure 2: one plain structure-tensor scale reproduces the tractography-refined
field, and it is wider than the image-only choice. Shown on every recorded run.

Top (a-g), one row per i74 region: the image; the Stage 3 refined field; the
plain tensor at Stage 1's scale and at that region's best rho (rho*); the
per-voxel angle to the refined field for each; and the median angle over the
whole (sigma, rho) grid.

Bottom (h-j), every recorded Stage 3 run (three regions, 77 to 5,000 seeds, MSE
and MAE objectives): the rho curves; the error at Stage 1's rho against rho*;
and, on the 48^3 chunk, the rho curve by distance from the chunk centre, where
the refined field is near-uniform.

Everything is recomputed from each run's saved image and refined field
(results/<run>/image_vec1.nii.gz, refined_field_vec1.npz; unzip the v1.0.0
release archive at the repository root). The rho curve of results/seed_5000 is
checked against results/seed_rho_curves.json before anything is drawn. The
numbers are cached in results/key_result.json; pass --recompute to rebuild it.

    python docs/figures/make_key_result.py [--recompute]

Writes key_result.png (600 dpi) and key_result.pdf, 190 mm wide, in the shared
style of figstyle.py.
"""

import argparse
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import matplotlib.patheffects as pe                       # noqa: E402
import nibabel as nib                                    # noqa: E402
import numpy as np                                       # noqa: E402
from matplotlib.lines import Line2D                      # noqa: E402
from matplotlib.patches import Circle, Patch             # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "1_sigma_rho_selection"))
from core.reconstruction import tissue_mask             # noqa: E402
from core.tensor import tensor_field                    # noqa: E402
from select_scales import select_scales                 # noqa: E402
from figstyle import (BLACK, BLUE, GREY, LABEL, MM, PANEL, PURPLE,  # noqa: E402
                      SMALL, VERMILION, apply)

RES = os.path.join(ROOT, "results")
CACHE = os.path.join(RES, "key_result.json")
OUT = os.path.join(HERE, "key_result")

SIGMA = 1.0
RHOS = list(np.exp(np.linspace(np.log(0.7071), np.log(8.0), 14)))   # recorded grid
SIGMAS = [0.5 * 2 ** (k / 3) for k in range(7)]                     # 0.5 ... 2
BALL = 16       # 48^3: radius of the core that Stage 2 painted with HOST directions
VOXEL_UM = 20.0

REGIONS = {                                  # (colour, label)
    "c384_48": (BLACK, "48³, centre 384"),
    "c384_24": (BLUE, "24³, centre 384"),
    "c450_24": (VERMILION, "24³, centre 450"),
}
RUNS = [  # run dir, region, objective
    ("seed_1000", "c384_48", "MSE"), ("seed_2000", "c384_48", "MSE"),
    ("seed_3000", "c384_48", "MSE"), ("seed_4000", "c384_48", "MSE"),
    ("seed_5000", "c384_48", "MSE"), ("seed_5000_mae", "c384_48", "MAE"),
    ("acc_r12", "c384_24", "MSE"), ("acc_r12_mae", "c384_24", "MAE"),
    ("c450_mse", "c450_24", "MSE"), ("c450_mae", "c450_24", "MAE"),
]
MAP_ROWS = ["seed_5000", "acc_r12", "c450_mse"]


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------

def nifti_zyx(path):
    return np.asanyarray(nib.load(path).dataobj).astype(np.float32).transpose(2, 1, 0)


def angle(a, b):
    n = np.linalg.norm(a, axis=0) * np.linalg.norm(b, axis=0)
    c = np.abs(np.sum(a * b, axis=0)) / np.where(n > 0, n, 1)
    return np.degrees(np.arccos(np.clip(c, 0, 1)))


def load_run(run):
    d = os.path.join(RES, run)
    img = nifti_zyx(os.path.join(d, "image_vec1.nii.gz"))
    ref = np.load(os.path.join(d, "refined_field_vec1.npz"))["vec1"]
    meta = json.load(open(os.path.join(d, "descent_loop.json")))
    return img, ref, tissue_mask(img), meta


def radius(shape):
    c = (shape[0] - 1) / 2
    zz, yy, xx = np.indices(shape)
    return np.sqrt((zz - c) ** 2 + (yy - c) ** 2 + (xx - c) ** 2)


def compute():
    out = {"rhos": RHOS, "sigmas": SIGMAS, "runs": {}}
    for run, region, obj in RUNS:
        img, ref, m, meta = load_run(run)
        r = radius(img.shape)
        curve, inner, outer = [], [], []
        for rho in RHOS:
            e = angle(tensor_field(img, SIGMA, rho, invariants=False)["e3"], ref)
            curve.append(float(np.median(e[m])))
            if img.shape[0] == 48:
                inner.append(float(np.median(e[m & (r < BALL)])))
                outer.append(float(np.median(e[m & (r >= BALL)])))
        rho1 = select_scales(img, verbose=False)["rho_global"]      # Stage 1's pick
        e1 = angle(tensor_field(img, SIGMA, rho1, invariants=False)["e3"], ref)
        rec = dict(region=region, objective=obj, n=int(img.shape[0]),
                   seeds=int(meta["n_seeds"]),
                   updates=int(meta["runs"]["vec1"].get("field_updates", 0)),
                   curve=curve, rho_stage1=float(rho1),
                   stage1=float(np.median(e1[m])))
        if inner:
            rec.update(inner=inner, outer=outer,
                       outer_frac=float((m & (r >= BALL)).sum() / m.sum()),
                       stage1_outer=float(np.median(e1[m & (r >= BALL)])))
        if run in MAP_ROWS:
            rec["landscape"] = [[float(np.nanmedian(angle(
                tensor_field(img, s, rho, invariants=False)["e3"], ref)[m]))
                for rho in RHOS] for s in SIGMAS]
        out["runs"][run] = rec
        j = int(np.argmin(curve))
        print(f"  {run:14s} rho*={RHOS[j]:.2f} {curve[j]:.1f} deg, "
              f"stage1 rho={rho1:.2f} {rec['stage1']:.1f} deg")
    ref = json.load(open(os.path.join(RES, "seed_rho_curves.json")))["res"]["5000"]["median"]
    got = out["runs"]["seed_5000"]["curve"]
    assert max(abs(a - b) for a, b in zip(got, ref)) < 0.01, "does not reproduce Fig. 2"
    json.dump(out, open(CACHE, "w"), indent=1)
    return out


# ---------------------------------------------------------------------------
# Drawing
# ---------------------------------------------------------------------------

def dec(field, mask, k):
    """Direction colour, R = |x|, G = |y|, B = |z|; fields are (z, y, x)."""
    v = np.abs(field[:, k])
    rgb = np.stack([v[2], v[1], v[0]], axis=-1)
    rgb /= np.maximum(rgb.max(-1, keepdims=True), 1e-6)
    return rgb * mask[k][..., None]


def logx(ax, ticks, lo, hi):
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlim(lo, hi)


def inset(ax, text, x=0.5, ha="center"):
    """Small white-on-black value tag along the bottom of an image."""
    ax.text(x, 0.04, text, transform=ax.transAxes, ha=ha, va="bottom",
            fontsize=SMALL, color="white",
            bbox=dict(fc="black", alpha=0.6, lw=0, pad=1.2))


def line_style(rec):
    return "-" if rec["objective"] == "MSE" else (0, (3, 1.5))


def main(recompute=False):
    apply()
    D = compute() if recompute or not os.path.exists(CACHE) else json.load(open(CACHE))
    R = D["runs"]
    rhos = np.array(D["rhos"])
    star = {k: int(np.argmin(v["curve"])) for k, v in R.items()}

    W, H = 190, 150
    fig = plt.figure(figsize=(W * MM, H * MM))
    # One grid for the whole figure: seven map columns on top; h, i and j
    # below share its outer edges and one y axis.
    x0, w, gap, gx = 0.09, 0.108, 0.0085, 0.045      # gx: room for g's sigma axis
    h = w * W / H
    vgap = 0.02
    y_top = 0.95

    def col(ci):
        return x0 + ci * (w + gap) + (gx if ci == 6 else 0)

    right = col(6) + w
    cmap = plt.get_cmap("magma").copy()
    norm = plt.Normalize(0, 60)
    titles = ["Image", "Refined field", "Stage 1 scale", r"Best scale, $\rho$*",
              "Error, Stage 1", r"Error, $\rho$*", r"Error over ($\sigma$, $\rho$)"]

    for ri, run in enumerate(MAP_ROWS):
        rec = R[run]
        img, ref, m, _ = load_run(run)
        n, k = img.shape[0], img.shape[0] // 2
        rs = rhos[star[run]]
        rho1 = rec["rho_stage1"]
        e1 = tensor_field(img, SIGMA, rho1, invariants=False)["e3"]
        es = tensor_field(img, SIGMA, rs, invariants=False)["e3"]
        lo, hi = np.percentile(img[m], [1, 99])
        y = y_top - h - ri * (h + vgap)
        fig.text(col(0) - 0.012, y + h / 2,
                 f"{n}³, centre {rec_centre(run)}\n{rec['seeds']:,} seeds",
                 rotation=90, ha="right", va="center", multialignment="center",
                 fontsize=LABEL, linespacing=1.3)
        for ci in range(7):
            ax = fig.add_axes([col(ci), y, w, h])
            if ci < 6:
                ax.set_xticks([]); ax.set_yticks([])
                for s in ax.spines.values():
                    s.set_visible(False)
            if ci == 0:
                ax.imshow(img[k], cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
                um = 200 if n == 48 else 100
                bar = um / VOXEL_UM
                ax.plot([n * 0.06, n * 0.06 + bar], [n * 0.79] * 2, color="white",
                        lw=1.3, solid_capstyle="butt",
                        path_effects=[pe.Stroke(linewidth=2.2, foreground="black",
                                                alpha=0.6), pe.Normal()])
                inset(ax, f"{um} µm", x=0.04, ha="left")
            elif ci in (1, 2, 3):
                f = {1: ref, 2: e1, 3: es}[ci]
                ax.imshow(dec(f, m, k), interpolation="nearest")
                if ci == 2:
                    inset(ax, rf"$\rho$ = {rho1:.2f}")
                if ci == 3:
                    inset(ax, rf"$\rho$* = {rs:.2f}")
            elif ci in (4, 5):
                e = angle(e1 if ci == 4 else es, ref)[k]
                ax.imshow(np.where(m[k], e, np.nan), cmap=cmap, norm=norm,
                          interpolation="nearest")
                med = rec["stage1"] if ci == 4 else rec["curve"][star[run]]
                inset(ax, f"median {med:.1f}°")
            else:
                L = np.array(rec["landscape"])
                ax.pcolormesh(rhos, D["sigmas"], L, cmap=cmap, norm=norm,
                              shading="nearest", rasterized=True)
                ax.set_xscale("log", base=2); ax.set_yscale("log", base=2)
                ax.xaxis.set_major_locator(FixedLocator([1, 2, 4, 8]))
                ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2]))
                ax.xaxis.set_minor_locator(NullLocator())
                ax.yaxis.set_minor_locator(NullLocator())
                ax.set_xticklabels(["1", "2", "4", "8"])
                ax.set_yticklabels(["0.5", "1", "2"])
                ax.plot(rho1, SIGMA, "o", ms=3.5, mfc="none", mec="white", mew=0.8)
                ax.plot(rs, SIGMA, "*", ms=6, mfc="white", mec="black", mew=0.4)
                if ri == 1:
                    ax.set_ylabel(r"$\sigma$ (voxels)", labelpad=1.5)
                if ri == len(MAP_ROWS) - 1:
                    ax.set_xlabel(r"$\rho$ (voxels)", labelpad=1.5)
                else:
                    ax.set_xticklabels([])
            if n == 48 and ci in (1, 5):
                ax.add_patch(Circle(((n - 1) / 2, (n - 1) / 2), BALL, fill=False,
                                    ec="white", lw=0.6, ls=(0, (2, 2))))
            if ri == 0:
                ax.set_title(titles[ci], fontsize=LABEL, loc="center", pad=3)
                b = ax.get_position()
                # on the title line, at the panel's own left edge
                fig.text(b.x0 - (0.03 if ci == 6 else 0), b.y1 + 3 / 72 / (H * MM),
                         "abcdefg"[ci], fontsize=PANEL, fontweight="bold",
                         ha="left", va="baseline")

    # ---- keys under the maps: direction/circle/markers under a-d, colour under e-f
    y_maps = y_top - 3 * h - 2 * vgap
    yk = y_maps - 0.05
    cax = fig.add_axes([col(4), yk, col(5) + w - col(4), 0.009])   # under e-f; g clear
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                      orientation="horizontal", extend="max", ticks=[0, 20, 40, 60])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(size=2, width=0.4)
    cb.set_label("Error: angle to the refined field (°)", fontsize=LABEL, labelpad=2)
    fig.text((col(0) + col(3) + w) / 2, yk + 0.002,
             "b–d: fibre direction, R = |x|, G = |y|, B = |z|.  "
             f"Dashed circle: $r$ = {BALL} voxels.\n"
             r"g: $\circ$ Stage 1 scale,  $\star$ best scale ($\sigma$ = 1.00, $\rho$*).",
             fontsize=SMALL, ha="center", va="center", multialignment="center",
             linespacing=1.6)

    # ---- every run: h, i, j share the grid's outer edges and one y axis --------
    yb, hb, wb, wi = 0.075, 0.27, 0.28, 0.13
    YMAX, YT = 76, [0, 20, 40, 60]
    ah = fig.add_axes([x0, yb, wb, hb])
    aj = fig.add_axes([right - wb, yb, wb, hb])
    ai = fig.add_axes([(x0 + wb + right - wb) / 2 - wi / 2 + 0.01, yb, wi, hb])
    for ax, ch in ((ah, "h"), (ai, "i"), (aj, "j")):
        b = ax.get_position()
        fig.text(b.x0 - 0.06, b.y1 + 0.012, ch,
                 fontsize=PANEL, fontweight="bold", ha="left", va="bottom")
        ax.set_ylim(0, YMAX); ax.set_yticks(YT)
        ax.set_ylabel("Median error (°)")

    def stage1_line(ax, rho1, colour=GREY, label=True):
        """Dashed line at Stage 1's rho, stopping below the legend."""
        ax.plot([rho1] * 2, [0, 50], color=colour, lw=0.6, ls=(0, (3, 2)), zorder=1)
        if label:
            ax.text(rho1 * 0.94, 1, "Stage 1", fontsize=SMALL, ha="right", va="bottom")

    def curve(ax, c, col, n, ls="-"):
        """Line, filled markers where the 4-rho window fits the chunk, open beyond."""
        c = np.asarray(c)
        inside = rhos <= (n / 2) / 4
        ax.plot(rhos, c, color=col, ls=ls, lw=0.9)
        ax.plot(rhos[inside], c[inside], "o", ms=1.8, color=col)
        ax.plot(rhos[~inside], c[~inside], "o", ms=1.8, mfc="white", mec=col, mew=0.5)
        j = int(np.argmin(c))
        ax.plot(rhos[j], c[j], "v", ms=3.5, color=col, mec="white", mew=0.3, zorder=5)
        return j

    # h: rho curves
    ax = ah
    s48 = [R[f"seed_{s}"]["curve"] for s in (1000, 2000, 3000, 4000, 5000)]
    ax.fill_between(rhos, np.min(s48, 0), np.max(s48, 0), color=BLACK, alpha=0.15, lw=0)
    stage1_line(ax, R["seed_5000"]["rho_stage1"])
    stage1_line(ax, R["c450_mse"]["rho_stage1"], VERMILION, label=False)
    for run in ("seed_5000", "seed_5000_mae", "acc_r12", "acc_r12_mae",
                "c450_mse", "c450_mae"):
        rec = R[run]
        curve(ax, rec["curve"], REGIONS[rec["region"]][0], rec["n"], line_style(rec))
    logx(ax, [1, 2, 4, 8], 0.65, 8.8)
    ax.set_xlabel(r"Integration scale $\rho$ (voxels)")
    hl = [Line2D([], [], color=c, lw=0.9, label=l) for c, l in REGIONS.values()]
    hl += [Patch(fc=BLACK, alpha=0.15, lw=0, label="1,000–5,000 seeds"),
           Line2D([], [], color="k", lw=0.9, label="MSE"),
           Line2D([], [], color="k", lw=0.9, ls=(0, (3, 1.5)), label="MAE"),
           Line2D([], [], ls="none", marker="o", ms=2.5, mfc="white", mec="k",
                  mew=0.5, label=r"window > chunk"),
           Line2D([], [], ls="none", marker="v", ms=3.5, color="k", label=r"$\rho$*")]
    ax.legend(handles=hl, loc="upper center", ncol=2, labelspacing=0.2,
              handlelength=1.6, columnspacing=1.0, borderaxespad=0)

    # i: Stage 1 against rho*, every run
    ax = ai
    for run, rec in R.items():
        col_ = REGIONS[rec["region"]][0]
        weak = rec["updates"] <= 1
        ax.plot([0, 1], [rec["stage1"], rec["curve"][star[run]]], color=col_,
                ls=line_style(rec), lw=0.8, marker="o", ms=2.5,
                mfc="white" if weak else col_, mec=col_, mew=0.6)
    hi_ = []
    for region, (col_, _lab) in REGIONS.items():
        vals = sorted({rhos[star[k]] for k, v in R.items() if v["region"] == region})
        hi_.append(Line2D([], [], color=col_, lw=0.9,
                          label=r"$\rho$* " + ", ".join(f"{v:.2f}" for v in vals)))
    ax.legend(handles=hi_, loc="upper center", handlelength=1.4, labelspacing=0.2,
              borderaxespad=0)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Stage 1\nscale", "Best\nscale"], fontsize=SMALL)
    ax.set_xlim(-0.3, 1.3)
    ax.spines["bottom"].set_bounds(0, 1)

    # j: 48^3 chunk by distance from its centre
    ax = aj
    rec = R["seed_5000"]
    stage1_line(ax, rec["rho_stage1"])
    for key, col_, lab in (("curve", BLACK, "all tissue"),
                           ("outer", BLUE, rf"$r$ ≥ {BALL} ({rec['outer_frac']:.0%})"),
                           ("inner", PURPLE, rf"$r$ < {BALL} ({1 - rec['outer_frac']:.0%})")):
        j = curve(ax, rec[key], col_, rec["n"])
        edge = j == len(rhos) - 1
        lab += r",  $\rho$* " + ("at grid edge" if edge else f"{rhos[j]:.2f}")
        ax.plot([], [], color=col_, lw=0.9, marker="o", ms=1.8, label=lab)
    logx(ax, [1, 2, 4, 8], 0.65, 8.8)
    ax.set_xlabel(r"Integration scale $\rho$ (voxels)")
    lg = ax.legend(title="48³ chunk, distance $r$ from centre", loc="upper right",
                   handlelength=1.4, borderaxespad=0, labelspacing=0.2)
    lg._legend_box.align = "left"

    fig.savefig(f"{OUT}.png", dpi=600)
    fig.savefig(f"{OUT}.pdf")
    print(f"wrote {OUT}.png and {OUT}.pdf")


def rec_centre(run):
    return 450 if run.startswith("c450") else 384



if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute", action="store_true")
    main(ap.parse_args().recompute)
