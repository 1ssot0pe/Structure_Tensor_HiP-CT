<div align="center">

<h1>Optimising the Structure Tensor Analysis of<br>White Matter Fibres in Synchrotron Tomography</h1>

Isabella Hezhao<sup>1</sup> · Andrew Keenlyside<sup>2</sup>

<sup>1</sup>Department of Medical Physics and Biomedical Engineering, University College London<br>
<sup>2</sup>UCL Hawkes Institute, University College London

[![CI](https://github.com/1ssot0pe/HiP-CT_Structure_Tensor/actions/workflows/ci.yml/badge.svg)](https://github.com/1ssot0pe/HiP-CT_Structure_Tensor/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24289711.svg)](https://doi.org/10.5281/zenodo.24289711)

[Pipeline](docs/PIPELINE.md) | [Work log](docs/WORKLOG.md) | [Release](https://github.com/1ssot0pe/HiP-CT_Structure_Tensor/releases) | [Citation](#citation)

<img src="docs/figures/pipeline_overview.png" width="100%" alt="Pipeline overview in five panels: a, input image; b, the two tensor scales sigma and rho; c, the crossing gate, with one orientation per patch or two where fibres cross; d, crossing versus touching fibres and the brightness ratio S; e, angular error against rho with its minimum at 3.79.">

</div>

<sub><b>Figure 1.</b> Pipeline overview, drawn on a 2D phantom of two fibre
bundles crossing at 85°. In <b>c</b> the gate decision is computed; at routed
patches the two segments show the phantom's true directions. <b>e</b> is the
measured curve from Figure 2. Script:
<a href="docs/figures/make_pipeline_overview.py"><code>make_pipeline_overview.py</code></a>.</sub>

## Motivation

Along a fibre, image intensity barely changes; across it, intensity changes
sharply. The structure tensor uses this to give one fibre orientation per
voxel. It has two scales: the derivative scale **σ** (how finely gradients are
measured) and the integration scale **ρ** (how widely they are averaged). The
orientation depends on both, and both are usually set by hand. Where two fibres
cross, a single orientation is also simply wrong.

This repository sets σ and ρ from the data, resolves crossings, and tests the
result with tractography. It was written for Hierarchical Phase-Contrast
Tomography (HiP-CT) of human brain white matter.

## Method

1. **Scale selection** ([`1_sigma_rho_selection`](1_sigma_rho_selection/)).
   Choose σ and ρ for each 32³-voxel block from the image itself (Lindeberg
   scale selection).
2. **Crossing gate** ([`2_host_classification`](2_host_classification/)).
   Keep one orientation where a patch is clearly directional. Elsewhere, fit up
   to two with the higher-order structure tensor
   ([HOST](2_host_classification/README.md#how-host-is-used-in-the-pipeline)).
3. **Tractography** ([`3_global_tractography`](3_global_tractography/)).
   Track fibres through the field, test each crossing with a brightness ratio,
   and refine the field.
4. **Optimisation** ([`4_optimising_parameters`](4_optimising_parameters/)).
   Find the single (σ, ρ) whose plain structure tensor best reproduces the
   refined field, and test on phantoms whether that is the right scale.

## Result

<img src="docs/figures/key_result.png" width="100%" alt="Three rows of i74 maps (image, refined field, plain tensor at Stage 1's rho and at rho*, per-voxel angle for each, and the median angle over sigma and rho), above three plots: rho curves for all ten recorded runs, the error at Stage 1's rho against rho* for each run, and the 48-cubed chunk split by distance from its centre.">

<sub><b>Figure 2.</b> The plain structure tensor that best matches the
tractography-refined field, for every recorded run. <b>a–g</b> Three i74 regions
(20 µm voxels, centre plane): <b>a</b> image; <b>b</b> refined field;
<b>c, d</b> plain tensor at Stage 1's ρ and at the region's best ρ (ρ*), as
direction colour; <b>e, f</b> per-voxel angle to the refined field;
<b>g</b> median angle over the (σ, ρ) grid. <b>h</b> ρ curves for all ten
recorded runs (77–5,000 seeds, MSE and MAE objectives); open markers (h, j): the
4ρ window exceeds the chunk's half-width; dashed vertical lines: Stage 1's ρ (grey,
centre 384; orange, centre 450). <b>i</b> Median angle at Stage 1's ρ and
at ρ* for each run; open markers: a run with one field update. <b>j</b> The 48³
chunk split by distance from its centre; the dashed circle in b and f marks
16 voxels. Data:
<a href="results/key_result.json"><code>key_result.json</code></a>. Script:
<a href="docs/figures/make_key_result.py"><code>make_key_result.py</code></a>.</sub>

**On i74**, the plain tensor that best reproduces the refined field uses a wider
integration window than Stage 1 chose in nine of ten runs; in the tenth the two
agree to within the ρ grid. ρ\* lies between 1.80 and 3.79, and using it lowers
the median angle by 0.2–11.5°. σ = 1.00 is the best derivative scale in all three
regions (g). On the 48³ chunk the optimum, **σ = 1.00, ρ = 3.79** (median 20.2°
at 5,000 seeds), does not change with seed count or objective.

<img src="docs/figures/phantom_validation.png" width="100%" alt="Four panels: two example phantoms; rho* from the refined field against the true best rho, refining by looking ahead only and by looking both ways, with no correlation in either; and the error to the true direction before refinement, after each kind of refinement, and for the best plain tensor.">

<sub><b>Figure 3.</b> ρ* does not recover the true best scale on phantoms.
<b>a</b> Two of 27 phantoms of bent fibres with known directions (48³ voxels; noise
relative to the fibre signal). <b>b, c</b> ρ* against the ρ that best matches the
true directions, one marker per run; dashed line: equality. The field is refined
by looking ahead only, as in every i74 run (b), or both ways along the fibre (c).
Markers that share a grid point are drawn side by side. <b>d</b> Median error to
the true direction, per run; bars: median of 18 runs. Data:
<a href="results/phantom_rho.json"><code>phantom_rho.json</code></a>. Script:
<a href="docs/figures/make_phantom_validation.py"><code>make_phantom_validation.py</code></a>.</sub>

**On phantoms**, where the true directions are known, ρ\* does not follow the true
best ρ (Spearman −0.15 looking ahead, −0.13 looking both ways; 54 runs each). It is
almost always wider than the starting ρ, whether or not a wider window is better.
Looking ahead only, refinement moved the field away from the truth in 47 of 54
runs. Looking both ways improved 31 and worsened 21, but never beat the best plain
tensor. **The i74 ρ\* therefore describes the refined field; it is not evidence of
the best scale for the tissue.** A fixed ρ of 3.15 was, on average, within 0.7° of
the best plain tensor on these phantoms (at most 3.2°).
Full results: [4_optimising_parameters](4_optimising_parameters/README.md).

## Limitations

- Real data has no ground truth, and on phantoms the Stage 3 field refinement
  does not recover the best ρ (Figure 3). Those phantoms have one fibre direction
  per voxel, skip Stage 2 and use 250 seeds.
- Stage 1 can only return ρ = 1.41 or 2.45 as configured, so a wider ρ\* is
  partly built in.
- ρ\* is resolved only to the grid spacing (about 20%), and it varies between
  regions (1.80–3.79). About 14–21° of error remains at the optimum (4.5° in a
  run with a single field update).
- Three i74 regions so far. On the 48³ chunk the field is nearly uniform within
  16 voxels of the centre, because seven Stage 2 patches each assign one HOST
  direction to every voxel around them. This favours large ρ; over the remaining
  84% of tissue, ρ\* is 3.15 (Figure 2j).
- HOST over-calls crossings on i74, and crossings of three or more fibres are
  not resolved.
- i74 has no half-reconstructions, so its noise model is borrowed from lung
  data.

## Setup

Tested with Python 3.13 on Windows and Linux. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

`requirements.txt` pins the versions the results were produced with.
`requirements-dev.txt` adds optional extras: a notebook kernel, Human Organ
Atlas download tools and formatters. If the repository is in a synced folder
(OneDrive, Dropbox), create the environment outside it, because syncing can
corrupt the install.

## Usage

Test the installation. These checks have known answers and need no data:

```bash
python 3_global_tractography/test_frame_convention.py
python 3_global_tractography/run_pipeline.py --radius 16 --iters 1
```

Reproduce Figure 2 (needs the i74 volume, see [Data](#data)). Stage 3 writes
the refined field; the ρ sweep then compares the result with the recorded one
and exits with an error if they differ:

```bash
python 3_global_tractography/descent_loop.py --radius 24 --seeds 5000 \
    --turn relax --refine-field --variant vec1 --outdir results/seed_5000
python 4_optimising_parameters/rho_sweep.py --runs results/seed_5000 \
    --labels 5000 --out results/rerun.json --check results/seed_rho_curves.json
```

Reproduce Figure 3 (no data needed; several hours on six cores). Runs already in
`results/phantom_rho.json` are skipped, so delete that file to start afresh:

```bash
python 4_optimising_parameters/phantom_validation.py --jobs 6
python 4_optimising_parameters/phantom_validation.py --jobs 6 --cone both
python docs/figures/make_phantom_validation.py
```

For Figure 2 without running Stage 3, unzip the
[v1.0.0 release](https://github.com/1ssot0pe/HiP-CT_Structure_Tensor/releases)
archive at the repository root; it holds all five recorded runs.

## Data

The real-data steps use the i74 brain volume (20 µm voxels) from the
[Human Organ Atlas](https://human-organ-atlas.esrf.fr/). It is not
redistributed here. The noise study uses two half-reconstructions of the
LADAF-2022-13 left lung (16.547 µm voxels), set with `LUNG_HALF_A_DIR` and
`LUNG_HALF_B_DIR`. Everything else runs on synthetic phantoms. If you use
Human Organ Atlas data, cite the datasets as the Atlas asks.

### Using any dataset

A volume is a folder of single-slice `*.tif` files. Set two environment
variables before running:

- `HIPCT_VOLUME_DIR`: the folder (default `data/i74`). Relative paths resolve
  from the repository root.
- `HIPCT_VOXEL_UM`: the isotropic voxel size in µm (default `20`).

```bash
export HIPCT_VOLUME_DIR=data/lung_overview HIPCT_VOXEL_UM=16.547   # bash
$env:HIPCT_VOLUME_DIR = "data/lung_overview"                       # PowerShell
```

Real-data scripts analyse a cube cut from the volume (`--centre`, `--radius`),
so check that it fits.

## Repository structure

```
core/                      shared code: volume loading, tensors, HOST, phantoms
1_sigma_rho_selection/     Stage 1
2_host_classification/     Stage 2
3_global_tractography/     Stage 3
4_optimising_parameters/   Stage 4
mass_conservation/         side study: crossings from brightness
noise_model/               side study: noise from half-reconstructions
docs/                      pipeline description, work log, figures
results/                   JSON summaries of recorded runs
tools/                     repository checks and run_all.ps1
notebooks/                 early exploration
```

## Citation

```bibtex
@software{hezhao2026structuretensor,
  author    = {Hezhao, Isabella and Keenlyside, Andrew},
  title     = {Optimising the Structure Tensor Analysis of White Matter
               Fibres in Synchrotron Tomography},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24289711},
  url       = {https://doi.org/10.5281/zenodo.24289711}
}
```

## Acknowledgements

We thank Claire Walsh and Peter D. Lee (Department of Mechanical Engineering,
University College London) for their guidance and support. The HiP-CT data
were acquired at the European Synchrotron Radiation Facility (ESRF) by the
[Human Organ Atlas](https://human-organ-atlas.esrf.fr/) project.

## License

The code is released under the [MIT License](LICENSE). The license covers the
code only, not the HiP-CT data. Questions and bug reports:
[open an issue](https://github.com/1ssot0pe/HiP-CT_Structure_Tensor/issues).
