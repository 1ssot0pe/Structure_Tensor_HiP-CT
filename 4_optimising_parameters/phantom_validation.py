r"""
phantom_validation.py -- is rho* (the plain-tensor scale that best matches the
Stage 3 refined field) also the scale that best matches the TRUE directions?

On i74 the only reference is the refined field itself. Here the true direction
is known at every voxel, so one rho sweep can be scored twice:

    rho_ref   minimises the median angle to the refined field  (what Stage 4 does)
    rho_true  minimises the median angle to the true direction (unknown on i74)

Phantom
-------
Parallel fibres on a jittered lattice, bent by a smooth map. With u(x,y,z) and
v(x,y,z) the bent cross-section coordinates, the image is I = T(u, v): constant
where u and v both are, so the fibre direction is exactly grad u x grad v.
Straight fibres would not do: with no curvature a wider window is always better.
White noise is added, then the same clip and rescale the real volume gets.

    spacing      fibre spacing (voxels); fibre width is spacing / 4
    wavelength   of the bending (voxels); shorter = more curved. Peak tilt fixed.
    noise        noise s.d. / fibre-signal s.d.

Pipeline
--------
The real Stage 3 code (TDI objective, FA seeding, "relax" turn, refine-field)
and the rho grid of the recorded i74 result. Two deliberate differences:

  * Stage 1 is replaced by its two possible answers. Its rho grid is [1, 2, 3],
    so it can only return 1.41 or 2.45. Each phantom is run from both, which
    shows whether rho_ref follows the fibres or the starting field.
  * Stage 2 is skipped. Every phantom has one fibre per voxel.

    python 4_optimising_parameters/phantom_validation.py --jobs 12
    python 4_optimising_parameters/phantom_validation.py --jobs 12 --cone both

--cone both refines the field by looking both ways along the fibre instead of
only ahead (see cone_field_smooth.py).

Writes results/phantom_rho.json. Finished runs are kept, so it can be resumed.
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one thread per worker process

import argparse                                                # noqa: E402
import contextlib                                              # noqa: E402
import io                                                      # noqa: E402
import itertools                                               # noqa: E402
import json                                                    # noqa: E402
import sys                                                     # noqa: E402
import time                                                    # noqa: E402
import types                                                   # noqa: E402
import warnings                                                # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np                                             # noqa: E402
from scipy.spatial import cKDTree                              # noqa: E402

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
for _p in (_ROOT, os.path.join(_ROOT, "1_sigma_rho_selection"),
           os.path.join(_ROOT, "2_host_classification"),
           os.path.join(_ROOT, "3_global_tractography")):
    sys.path.insert(0, _p)

from core.preprocess import preprocess_volume                  # noqa: E402
from core.reconstruction import tissue_mask                    # noqa: E402
from core.tensor import tensor_field                           # noqa: E402

OUT = os.path.join(_ROOT, "results", "phantom_rho.json")
N = 48                                       # chunk side, as in the main i74 result
SIGMA = 1.0
RHOS = np.exp(np.linspace(np.log(0.7071), np.log(8.0), 14))    # the recorded grid
STARTS = (2 ** 0.5, 6 ** 0.5)                # the only rho values Stage 1 can return
SPACINGS, WAVELENGTHS, NOISES = (6, 4, 8), (24, 48, 96), (1, 2, 3)
N_SEEDS, MAX_ITERS = 250, 12


def make_phantom(n=N, spacing=6.0, wavelength=48.0, noise=1.0, seed=0, tilt=1.0):
    """(preprocessed volume, true direction (3, Z, Y, X) in z, y, x components)."""
    rng = np.random.default_rng(seed)
    z, y, x = np.indices((n,) * 3).astype(float)
    k = 2 * np.pi / wavelength
    a, m = tilt / k, 0.3 * k                 # bend amplitude; in-plane variation
    p = rng.uniform(0, 2 * np.pi, 2)
    A, B = k * z + m * y + p[0], k * z + m * x + p[1]
    u, v = x - a * np.sin(A), y - a * np.sin(B)
    cu, cv, one = a * np.cos(A), a * np.cos(B), np.ones_like(x)
    grad_u = np.stack([-k * cu, -m * cu, one])
    grad_v = np.stack([-k * cv, one, -m * cv])
    d = np.cross(grad_u, grad_v, axis=0)
    d /= np.linalg.norm(d, axis=0)

    c = np.arange(min(u.min(), v.min()) - 2 * spacing,
                  max(u.max(), v.max()) + 2 * spacing, spacing)
    lattice = np.stack(np.meshgrid(c, c), -1).reshape(-1, 2)
    lattice = lattice + rng.uniform(-0.3 * spacing, 0.3 * spacing, lattice.shape)
    dist, _ = cKDTree(lattice).query(np.stack([u, v], -1).reshape(-1, 2), k=4)
    img = np.exp(-dist ** 2 / (2 * (spacing / 4) ** 2)).sum(1).reshape(x.shape)
    img = img / img.std() + noise * rng.standard_normal(x.shape)
    return preprocess_volume(img).astype(np.float32), d


def angle(a, b):
    c = np.abs((a * b).sum(0)) / (np.linalg.norm(a, axis=0)
                                  * np.linalg.norm(b, axis=0) + 1e-12)
    return np.degrees(np.arccos(np.clip(c, 0, 1)))


def _stage3():
    """Stage 3's modules. They import HOST (dipy) at load time but nothing here
    calls it, so an empty stand-in lets this run where dipy is not installed."""
    if "core.host_fod" not in sys.modules:
        stub = types.ModuleType("core.host_fod")
        stub.__getattr__ = lambda name: None
        sys.modules["core.host_fod"] = stub
    import cone_field_smooth
    import tdi_mse
    from cone_descent import FLOOR_FRAC, seed
    from dense_field import DenseField
    from gradient_optimise import Problem, descend
    return cone_field_smooth, tdi_mse, FLOOR_FRAC, seed, DenseField, Problem, descend


def refine(vol, rho0, n_seeds=N_SEEDS, max_iters=MAX_ITERS, cone="forward"):
    """descent_loop's vec1 / relax / refine-field run from a plain tensor field.
    Returns (start field, refined field, info)."""
    CFS, TM, FLOOR_FRAC, seed, DenseField, Problem, descend = _stage3()
    tissue = tissue_mask(vol)
    t = tensor_field(vol, SIGMA, rho0)
    dense = DenseField.from_e3(t["e3"], tissue=tissue)
    s, sd = seed(dense, tissue, t["FA"], "fa", n=n_seeds)
    state = dict(field=np.asarray(dense.vec1, float), updates=0)
    start, oriented = state["field"], dense.n_dirs >= 1
    if len(s) == 0:
        return start, start, dict(seeds=0, updates=0)
    prob = Problem(vol, start, s, sd, FLOOR_FRAC * float(vol.max()),
                   objective=TM.TdiMse(vol, tissue, smooth=0.0, metric="mse"),
                   turn="relax")
    prob.field_op = lambda L, th, al: state["field"]

    def commit(u, it):
        L, th, al = np.exp(u)
        state["field"] = CFS.smooth_array(state["field"], oriented, L, th,
                                          min(al, 1.0), both=cone == "both")
        state["updates"] += 1

    L, th, al, _ = descend(prob, L0=4.0, theta0=0.15, alpha0=0.5,
                           max_iters=max_iters, verbose=False, on_accept=commit)
    return start, state["field"], dict(seeds=int(len(s)), updates=state["updates"],
                                       L=L, theta=th, alpha=al)


def run(job):
    spacing, wavelength, noise, rho0, n_seeds, cone = job
    warnings.filterwarnings("ignore")
    t0 = time.time()
    vol, truth = make_phantom(N, spacing, wavelength, noise)
    m = tissue_mask(vol)
    with contextlib.redirect_stdout(io.StringIO()):
        start, ref, info = refine(vol, rho0, n_seeds, cone=cone)
    med = lambda a, b: float(np.nanmedian(angle(a, b)[m]))      # noqa: E731
    e3 = [tensor_field(vol, SIGMA, r, invariants=False)["e3"] for r in RHOS]
    return dict(spacing=spacing, wavelength=wavelength, noise=noise, rho0=rho0,
                n_seeds=n_seeds, cone=cone,
                to_refined=[med(e, ref) for e in e3],
                to_start=[med(e, start) for e in e3],
                to_truth=[med(e, truth) for e in e3],
                start_error=med(start, truth), refined_error=med(ref, truth),
                FA_median=float(np.nanmedian(tensor_field(vol, SIGMA, STARTS[0])["FA"][m])),
                seconds=time.time() - t0, **info)


def key(job):
    name = "sp{:g}_wl{:g}_noise{:g}_rho{:.2f}_seeds{:d}".format(*job[:5])
    return name + ("_both" if job[5] == "both" else "")


def main(jobs=1, only=None, n_seeds=N_SEEDS, cone="forward"):
    out = dict(sigma=SIGMA, rhos=list(RHOS), n=N, max_iters=MAX_ITERS, runs={})
    if os.path.exists(OUT):
        with open(OUT) as f:
            out["runs"] = json.load(f)["runs"]
    todo = [j for j in itertools.product(SPACINGS, WAVELENGTHS, NOISES, STARTS,
                                          (n_seeds,), (cone,))
            if key(j) not in out["runs"]][:only]
    print(f"{len(todo)} runs to do, {len(out['runs'])} already done", flush=True)
    failed = []
    with ProcessPoolExecutor(jobs) as pool:
        futures = {pool.submit(run, j): key(j) for j in todo}
        for fut in as_completed(futures):
            try:
                r = fut.result()
            except Exception as e:           # one bad run must not lose the rest
                failed.append(futures[fut])
                print(f"{futures[fut]:38s} FAILED: {e!r}", flush=True)
                continue
            k = key((r["spacing"], r["wavelength"], r["noise"], r["rho0"],
                     r["n_seeds"], r["cone"]))
            out["runs"][k] = r
            with open(OUT, "w") as f:
                json.dump(out, f, indent=1)
            print(f"{k:38s} rho_ref {RHOS[np.argmin(r['to_refined'])]:.2f}  "
                  f"rho_true {RHOS[np.argmin(r['to_truth'])]:.2f}  error "
                  f"{r['start_error']:.1f} -> {r['refined_error']:.1f} deg "
                  f"(best plain {min(r['to_truth']):.1f})  {r['updates']} updates, "
                  f"{r['seeds']} seeds, {r['seconds'] / 60:.1f} min", flush=True)
    if failed:
        sys.exit(f"{len(failed)} runs failed: {', '.join(failed)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--jobs", type=int, default=1, help="worker processes")
    ap.add_argument("--only", type=int, default=None, help="run the first N only")
    ap.add_argument("--seeds", type=int, default=N_SEEDS,
                    help="tractography seeds per run (a compute budget)")
    ap.add_argument("--cone", choices=("forward", "both"), default="forward",
                    help="field refinement looks ahead only, or both ways")
    a = ap.parse_args()
    main(a.jobs, a.only, a.seeds, a.cone)
