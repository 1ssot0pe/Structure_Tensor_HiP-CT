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

Writes key_result.png (600 dpi) and key_result.pdf: 190 mm wide, Arial 7 pt.
"""

import argparse
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
import nibabel as nib                                    # noqa: E402
import numpy as np                                       # noqa: E402
from matplotlib.lines import Line2D                      # noqa: E402
from matplotlib.patches import Circle, Patch             # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
from core.reconstruction import tissue_mask             # noqa: E402
from core.tensor import tensor_field                    # noqa: E402

RES = os.path.join(ROOT, "results")
CACHE = os.path.join(RES, "key_result.json")
OUT = os.path.join(HERE, "key_result")

SIGMA = 1.0
RHO_STAGE1 = 2 ** 0.5                       # Stage 1's pick on every chunk here
RHOS = list(np.exp(np.linspace(np.log(0.7071), np.log(8.0), 14)))   # recorded grid
SIGMAS = [0.5 * 2 ** (k / 3) for k in range(7)]                     # 0.5 ... 2
BALL = 16                                   # 48^3: radius of the near-uniform core
VOXEL_UM = 20.0

BLACK, BLUE, VERMILION, GREY = "#000000", "#0072B2", "#D55E00", "#808080"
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
MM = 1 / 25.4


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
        e1 = angle(tensor_field(img, SIGMA, RHO_STAGE1, invariants=False)["e3"], ref)
        rec = dict(region=region, objective=obj, n=int(img.shape[0]),
                   seeds=int(meta["n_seeds"]),
                   updates=int(meta["runs"]["vec1"].get("field_updates", 0)),
                   curve=curve, stage1=float(np.median(e1[m])))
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
              f"stage1 {rec['stage1']:.1f} deg")
    ref = json.load(open(os.path.join(RES, "seed_rho_curves.json")))["res"]["5000"]["median"]
    got = out["runs"]["seed_5000"]["curve"]
    assert max(abs(a - b) for a, b in zip(got, ref)) < 0.01, "does not reproduce Fig. 2"
    json.dump(out, open(CACHE, "w"), indent=1)
    return out


# ---------------------------------------------------------------------------
# Drawing
# ---------------------------------------------------------------------------

def style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "custom", "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "font.size": 7, "axes.labelsize": 7,
        "xtick.labelsize": 6, "ytick.labelsize": 6,
        "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "legend.fontsize": 6,
        "pdf.fonttype": 42, "savefig.facecolor": "white",
    })


def dec(field, mask, k):
    v = np.abs(field[:, k])                              # (3, y, x), (z, y, x) comps
    rgb = np.stack([v[2], v[1], v[0]], axis=-1)
    rgb /= np.maximum(rgb.max(-1, keepdims=True), 1e-6)
    return rgb * mask[k][..., None]


def label(ax, s, x=-0.02, y=1.0):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=8, fontweight="bold",
            va="bottom", ha="right")


def logx(ax, ticks, lo, hi):
    ax.set_xscale("log", base=2)
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.set_xlim(lo, hi)


def inset(ax, text):
    ax.text(0.97, 0.03, text, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=5.5, color="white", bbox=dict(fc="black", alpha=0.55, lw=0, pad=1))


def main(recompute=False):
    style()
    D = compute() if recompute or not os.path.exists(CACHE) else json.load(open(CACHE))
    R = D["runs"]
    rhos = np.array(D["rhos"])
    star = {k: int(np.argmin(v["curve"])) for k, v in R.items()}

    fig = plt.figure(figsize=(190 * MM, 150 * MM))
    W, H = 190, 150
    x0, w, gap = 0.085, 0.104, 0.0085
    h = w * W / H
    y_top = 0.93
    cmap = plt.get_cmap("magma").copy()
    norm = plt.Normalize(0, 60)
    titles = ["Image", "Refined field\n(Stage 3)",
              "Plain tensor,\n" + rf"Stage 1 $\rho$ {RHO_STAGE1:.2f}",
              "Plain tensor,\n" + r"$\rho$*",
              "Angle to refined,\n" + rf"$\rho$ {RHO_STAGE1:.2f}",
              "Angle to refined,\n" + r"$\rho$*",
              r"Median angle over ($\sigma$, $\rho$)"]
    for ri, run in enumerate(MAP_ROWS):
        rec = R[run]
        img, ref, m, _ = load_run(run)
        n, k = img.shape[0], img.shape[0] // 2
        rs = rhos[star[run]]
        e1 = tensor_field(img, SIGMA, RHO_STAGE1, invariants=False)["e3"]
        es = tensor_field(img, SIGMA, rs, invariants=False)["e3"]
        lo, hi = np.percentile(img[m], [1, 99])
        y = y_top - h - ri * (h + 0.02)
        for ci in range(7):
            ax = fig.add_axes([x0 + ci * (w + gap) + (0.028 if ci == 6 else 0), y, w, h])
            if ci < 6:
                ax.set_xticks([]); ax.set_yticks([])
                for s in ax.spines.values():
                    s.set_visible(False)
            if ci == 0:
                ax.imshow(img[k], cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
                um = 200 if n == 48 else 100
                bar = um / VOXEL_UM
                ax.plot([n * 0.06, n * 0.06 + bar], [n * 0.93] * 2, color="white",
                        lw=1.3, solid_capstyle="butt")
                ax.annotate(f"{um} µm", (n * 0.06 + bar / 2, n * 0.93), xytext=(0, 2),
                            textcoords="offset points", color="white", ha="center",
                            va="bottom", fontsize=5.5)
                region = REGIONS[rec["region"]][1]
                ax.text(-0.1, 0.5, f"i74, {region}\n{rec['seeds']:,} seeds, "
                        f"{rec['objective']}", transform=ax.transAxes, rotation=90,
                        ha="right", va="center", fontsize=6, linespacing=1.2)
            elif ci in (1, 2, 3):
                f = {1: ref, 2: e1, 3: es}[ci]
                ax.imshow(dec(f, m, k), interpolation="nearest")
                if ci == 3:
                    inset(ax, rf"$\rho$* {rs:.2f}")
            elif ci in (4, 5):
                e = angle(e1 if ci == 4 else es, ref)[k]
                ax.imshow(np.where(m[k], e, np.nan), cmap=cmap, norm=norm,
                          interpolation="nearest")
                inset(ax, f"median {rec['stage1'] if ci == 4 else rec['curve'][star[run]]:.1f}°")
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
                ax.tick_params(length=2, pad=1.5)
                ax.plot(RHO_STAGE1, SIGMA, "o", ms=3.5, mfc="none", mec="white", mew=0.8)
                ax.plot(rs, SIGMA, "*", ms=6, mfc="white", mec="black", mew=0.4)
                gi = np.unravel_index(np.argmin(L), L.shape)
                ax.plot(rhos[gi[1]], D["sigmas"][gi[0]], "+", ms=5, color="#00c0ff", mew=0.9)
                ax.set_ylabel(r"$\sigma$ (voxels)", labelpad=1, fontsize=6)
                if ri == len(MAP_ROWS) - 1:
                    ax.set_xlabel(r"$\rho$ (voxels)", labelpad=1)
            if n == 48 and ci in (1, 5):
                ax.add_patch(Circle(((n - 1) / 2, (n - 1) / 2), BALL, fill=False,
                                    ec="white", lw=0.6, ls=(0, (2, 2))))
            if ri == 0:
                ax.set_title(titles[ci], fontsize=6.3, loc="left", pad=3,
                             linespacing=1.12)
                label(ax, "abcdefg"[ci], x=0.0, y=1.31)

    # keys
    yk = y_top - 3 * h - 2 * 0.02 - 0.058
    cax = fig.add_axes([x0 + 4 * (w + gap), yk, 3 * w + 2 * gap + 0.028, 0.009])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                      orientation="horizontal", extend="max", ticks=[0, 20, 40, 60])
    cb.outline.set_linewidth(0.4); cb.ax.tick_params(size=2, width=0.4, labelsize=6)
    cb.set_label("Angle to refined field (°)", fontsize=6.5, labelpad=2)
    fig.text(x0, yk + 0.0045,
             "Colour in b–d: R = |x|, G = |y|, B = |z|.  Dashed circle: "
             f"r = {BALL} voxels.\n"
             + r"g: $\circ$ Stage 1,  $\star$ $\rho$* at $\sigma$ 1.00,  + grid minimum.",
             fontsize=6, va="center", color="#333333", linespacing=1.5)

    # ---- every run ----------------------------------------------------------
    yb, hb = 0.075, 0.27
    shade = "#ececec"

    # h: rho curves
    ax = fig.add_axes([0.085, yb, 0.27, hb]); label(ax, "h", x=-0.13, y=1.02)
    s48 = [R[f"seed_{s}"]["curve"] for s in (1000, 2000, 3000, 4000, 5000)]
    ax.fill_between(rhos, np.min(s48, 0), np.max(s48, 0), color=BLACK, alpha=0.15, lw=0)
    ax.axvline(RHO_STAGE1, color=GREY, lw=0.6, ls=(0, (3, 2)))
    ax.text(RHO_STAGE1 * 0.95, 1, "Stage 1", fontsize=6, ha="right", va="bottom")
    for run in ("seed_5000", "seed_5000_mae", "acc_r12", "acc_r12_mae",
                "c450_mse", "c450_mae"):
        rec = R[run]
        col = REGIONS[rec["region"]][0]
        ls = "-" if rec["objective"] == "MSE" else (0, (3, 1.5))
        c = np.array(rec["curve"])
        inside = rhos <= (rec["n"] / 2) / 4
        ax.plot(rhos, c, color=col, ls=ls, lw=0.9)
        ax.plot(rhos[inside], c[inside], "o", ms=1.8, color=col)
        ax.plot(rhos[~inside], c[~inside], "o", ms=1.8, mfc="white", mec=col, mew=0.5)
        j = star[run]
        ax.plot(rhos[j], c[j], "v", ms=3.5, color=col, mec="white", mew=0.3, zorder=5)
    logx(ax, [1, 2, 4, 8], 0.65, 8.8)
    ax.set_ylim(0, 68); ax.set_yticks([0, 10, 20, 30, 40, 50, 60])
    ax.set_xlabel(r"Integration scale $\rho$ (voxels), $\sigma$ = 1.00")
    ax.set_ylabel("Median angle to refined field (°)")
    hl = [Line2D([], [], color=c, lw=0.9, label=l) for c, l in REGIONS.values()]
    hl += [Line2D([], [], color="k", lw=0.9, label="MSE"),
           Line2D([], [], color="k", lw=0.9, ls=(0, (3, 1.5)), label="MAE"),
           Patch(fc=BLACK, alpha=0.15, lw=0, label="1,000–5,000 seeds"),
           Line2D([], [], ls="none", marker="o", ms=2.5, mfc="white", mec="k",
                  mew=0.5, label="4ρ > half-width"),
           Line2D([], [], ls="none", marker="v", ms=3.5, color="k", label=r"$\rho$*")]
    ax.legend(handles=hl, loc="upper right", fontsize=5.5, labelspacing=0.15,
              handlelength=1.6, borderaxespad=0, ncol=2, columnspacing=0.8)

    # i: Stage 1 vs rho*, every run
    ax = fig.add_axes([0.43, yb, 0.22, hb]); label(ax, "i", x=-0.16, y=1.02)
    for run, rec in R.items():
        col = REGIONS[rec["region"]][0]
        ls = "-" if rec["objective"] == "MSE" else (0, (3, 1.5))
        j = star[run]
        weak = rec["updates"] <= 1
        ax.plot([0, 1], [rec["stage1"], rec["curve"][j]], color=col, ls=ls, lw=0.8,
                marker="o", ms=2.5, mfc="white" if weak else col, mec=col, mew=0.6,
                alpha=0.9)
    # rho* per region, written at the right
    for region, (col, lab) in REGIONS.items():
        rr = [rhos[star[k]] for k, v in R.items() if v["region"] == region]
        ys = [R[k]["curve"][star[k]] for k, v in R.items() if v["region"] == region]
        txt = " / ".join(sorted({f"{x:.2f}" for x in rr}, key=float))
        ax.text(1.08, float(np.median(ys)), rf"$\rho$* {txt}", color=col, fontsize=5.5,
                va="center")
    ax.set_xticks([0, 1])
    ax.set_xticklabels([rf"Stage 1" + "\n" + rf"$\rho$ {RHO_STAGE1:.2f}",
                        r"$\rho$*" + "\n" + r"($\sigma$ 1.00)"])
    ax.set_xlim(-0.25, 1.75); ax.set_ylim(0, 40); ax.set_yticks([0, 10, 20, 30, 40])
    ax.spines["bottom"].set_bounds(0, 1)
    ax.set_ylabel("Median angle to refined field (°)")

    # j: 48^3 by distance from the centre
    ax = fig.add_axes([0.745, yb, 0.235, hb]); label(ax, "j", x=-0.16, y=1.02)
    rec = R["seed_5000"]
    ax.axvspan(6, 8.8, color=shade, lw=0)
    for key, col, lab in (("curve", BLACK, "all tissue"),
                          ("outer", BLUE, f"r ≥ {BALL} ({rec['outer_frac']:.0%})"),
                          ("inner", "#CC79A7", f"r < {BALL} ({1 - rec['outer_frac']:.0%})")):
        c = np.array(rec[key])
        j = int(np.argmin(c))
        ax.plot(rhos, c, color=col, lw=0.9, marker="o", ms=1.8, label=lab)
        ax.plot(rhos[j], c[j], "v", ms=3.5, color=col, mec="white", mew=0.3, zorder=5)
        ax.annotate(f"{rhos[j]:.2f}", (rhos[j], c[j]), xytext=(0, -5),
                    textcoords="offset points", ha="center", va="top", fontsize=5.5,
                    color=col)
    ax.axvline(RHO_STAGE1, color=GREY, lw=0.6, ls=(0, (3, 2)))
    logx(ax, [1, 2, 4, 8], 0.65, 8.8)
    ax.set_ylim(0, 52); ax.set_yticks([0, 10, 20, 30, 40, 50])
    ax.set_xlabel(r"Integration scale $\rho$ (voxels)")
    ax.set_ylabel("Median angle (°)")
    ax.set_ylim(0, 60)
    ax.legend(title="48³, 5,000 seeds, by distance r\nfrom the chunk centre (voxels)",
              title_fontsize=5.5, loc="upper right", fontsize=5.5, handlelength=1.4,
              borderaxespad=0, labelspacing=0.2)

    fig.savefig(f"{OUT}.png", dpi=600)
    fig.savefig(f"{OUT}.pdf")
    print(f"wrote {OUT}.png and {OUT}.pdf")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute", action="store_true")
    main(ap.parse_args().recompute)
