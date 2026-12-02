# Nanophotonic 2D FDTD project, Option 2: photonic nanojet

Joshua Dakim Solomon, Electromagnetic Modelling of Micro-Nano Structured Surfaces,
Université Jean Monnet, Saint-Étienne, December 2026.

2D FDTD (TE mode: Ex, Ey, Hz) simulation of the photonic nanojet produced by
polystyrene spheres (n = 1.6, D = 4 µm) lit by a 10 fs Gaussian pulse at 800 nm,
in air, water and oil. The code is built on the 2D TE FDTD code with split-field
Berenger PML by S. C. Hagness (given in the course), modified step by step.
Each `fdtd2D_stepX.m` contains everything of the previous step plus the new part.

## Requirements

MATLAB. Keep all the files in the same folder (`lbmap.m` is the colormap).

## Quick start

```matlab
run_all_project      % runs everything in the order of the report (~80 runs)
```

Or step by step (each `run_` script ends with its own analysis):

| Report slide | Step | Run | Analysis / figures | Main results files |
|---|---|---|---|---|
| 3 | 1: Gaussian pulse in vacuum | `fdtd2D_step1` | animation | `results_step1.mat` |
| 4 | 2: nanojet, 1 or 3 spheres, air/water/oil | `run_step3` (or `run_all_media`) | `compare_media` | `results_<medium>_<n>sph.mat` |
| 5 | 3: local field enhancement | `run_step3` | `enhancement_step3` | same |
| 6 | 4: absorbing spheres, Joule heating, nanojet criterion | `run_step4` | `analysis_step4` | `res4_*.mat` |
| 7 | Challenge: Fourier spectrum along the jet axis | `run_challenge` | `spectrum_challenge` | `resch_*.mat` |
| 8 | 5: two spheres versus gap (Gaussian and flat-top beam) | `run_step5` | `analysis_step5` | `res5_*.mat`, `step5_summary_*.mat` |
| all | figures of the report | | `make_report_figures` | `fig1_vacuum.png` ... `fig6_gap.png` |

To watch one case with the animation, set the parameters and call the simulation, e.g.
```matlab
nbsph=1; medium=2; fdtd2D_step3          % 1 sphere in water
nbsph=1; medium=1; absorb=2; fdtd2D_step4 % weakly absorbing sphere in air
nbsph=2; gap=0.5e-6; flatbeam=1; fdtd2D_step5
```

## Parameters (set before calling a simulation, otherwise defaults are used)

| Variable | Meaning | Values |
|---|---|---|
| `medium` | background | 1 air (n = 1), 2 water (1.33), 3 oil (1.515) |
| `nbsph` | number of spheres | 0 (reference, no sphere), 1, 2, 3 |
| `absorb` | absorption of the spheres (step 4+) | 1 lossless, 2 weak (κ = 0.01), 3 strong (κ = 0.1) |
| `gap` | edge-to-edge gap between spheres (step 5) | in m, e.g. 0.5e-6 |
| `flatbeam` | beam profile (step 5) | 0 Gaussian (Δy = 5 µm), 1 flat top (30 µm box) |
| `showplots` | animation | 1 on, 0 off (used for the batches) |

## Numerical set-up

- Grid 400 × 400 cells (600 in y for the flat beam), dx = dy = λ/16 = 50 nm
  (10 cells per wavelength inside the sphere), dt = dx/(2c), 8-cell PML.
- PML matched to the background medium (impedance and permittivity).
- Soft line source on Ey: E0 exp(-((t-t0)/Δt)²) sin(ωt) × exp(-((y-y0)/Δy)²),
  λ = 800 nm, Δt = 10 fs, t0 = 3Δt, Δy = 5 µm.
- The jet is measured with the fluence ∫|E|²dt. Enhancement = run with spheres
  divided by the same run without sphere (`nbsph=0`).
- Joule heating: σ = 2nκωε0, U = ∫σE²dt (real time-domain fields).

## Run time

Each `run_` script switches the animation off. Step 3: 9 runs, step 4: 21 runs,
challenge: 9 runs, step 5: 42 runs. `run_all_project` takes about one hour
on a laptop, depending on the machine.
