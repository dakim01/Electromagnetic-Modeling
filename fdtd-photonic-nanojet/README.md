# FDTD Simulation of Photonic Nanojets from Dielectric Spheres

**Author:** Joshua Dakim Solomon
**Course:** Electromagnetic Modelling of Micro-Nano Structured Surfaces (J.-P. Colombier), Université Jean Monnet, Saint-Étienne
**Date:** December 2026
**Language:** MATLAB (computations also tested in GNU Octave 8)

This project uses a 2D **finite-difference time-domain (FDTD)** code to study the *photonic nanojet*: the narrow, intense beam that forms behind a dielectric sphere a few wavelengths wide. A polystyrene sphere ($`n = 1.6`$, $`D = 4`$ µm $`= 5\lambda`$) is lit by a 10 fs Gaussian pulse at $`\lambda = 800`$ nm, in air, water or oil. The code is built on the 2D TE FDTD code with Berenger PML by S. C. Hagness given in the course, and is extended step by step (option 2 of the project brief):

1. **Step 1 – vacuum.** Propagation of the Gaussian pulse; origin of the $`E_x`$ component.
2. **Step 2 – nanojet.** One sphere, or a column of three touching spheres, in air, water and oil.
3. **Step 3 – local field enhancement.** Maps of the enhancement and of the $`E_x`$ and $`E_y`$ contributions.
4. **Step 4 – Joule heating.** Absorbing spheres, absorption efficiency, formal nanojet criterion.
5. **Challenge – spectrum.** Fourier spectrum of the field along the jet axis: dependence on size and index contrast.
6. **Step 5 – interacting spheres.** Two spheres with a variable gap.

![Step 2: the field crosses the sphere and the fluence builds the nanojet](figures/step2_movie.gif)

The full movie of all the steps (2 min) is [`figures/fdtd_nanojet_movie.mp4`](figures/fdtd_nanojet_movie.mp4) and the 9-slide report is [`report/Report_FDTD_Nanojet_Joshua_Dakim_Solomon.pdf`](report/Report_FDTD_Nanojet_Joshua_Dakim_Solomon.pdf).

### Main results

| | Result |
|---|---|
| Step 1: $`E_x/E_y`$ of the Gaussian beam in vacuum | 0.023 (estimate from $`\nabla\cdot\mathbf{E}=0`$: 0.022) |
| Step 2: jet in air ($`m = 1.60`$) | 6.9 × incident, at the surface, FWHM 0.65 µm |
| Step 2: jet in water ($`m = 1.20`$) | 6.5 × incident, 1.5 µm from the surface, twice as long |
| Step 2: jet in oil ($`m = 1.06`$) | 3.5 × incident, FWHM ≈ 1.05 µm > λ: not a nanojet |
| Step 3: enhancement (with / without sphere), 1 sphere in air | 7.6 |
| Step 3: three touching spheres in air (outer / middle) | 8.3 / 6.5 |
| Step 4: absorption efficiency, κ = 0.01 / 0.1 (air) | 0.46 / ≈ 1 |
| Step 4: hot spot at the back of the sphere, air vs. oil | 6 × denser |
| Challenge: jet position versus λ (710–920 nm) | constant: broadband jet |
| Step 5: two touching spheres, flat beam | jets 2–9 % weaker; independent beyond a gap of ≈ 1 µm |

---

## Contents

1. [Repository structure and how to run](#1-repository-structure-and-how-to-run)
2. [Method: 2D FDTD](#2-method-2d-fdtd)
3. [Step 1: Gaussian pulse in vacuum](#3-step-1-gaussian-pulse-in-vacuum)
4. [Step 2: the nanojet behind the spheres](#4-step-2-the-nanojet-behind-the-spheres)
5. [Step 3: local field enhancement](#5-step-3-local-field-enhancement)
6. [Step 4: Joule heating in absorbing spheres](#6-step-4-joule-heating-in-absorbing-spheres)
7. [Challenge: spectrum along the jet axis](#7-challenge-spectrum-along-the-jet-axis)
8. [Step 5: two interacting spheres](#8-step-5-two-interacting-spheres)
9. [Discussion and limits](#9-discussion-and-limits)
10. [Conclusion](#10-conclusion)
11. [References](#11-references)

---

## 1. Repository structure and how to run

```
fdtd-photonic-nanojet/
├── README.md
├── code/
│   ├── fdtd2D_step1.m          step 1: pulse in vacuum
│   ├── fdtd2D_step2.m          step 2: spheres (1 or 3), air / water / oil
│   ├── fdtd2D_step3.m          step 3: + Ex, Ey and peak-intensity maps, reference run
│   ├── fdtd2D_step4.m          step 4: + absorbing spheres, Joule heating
│   ├── fdtd2D_challenge.m      challenge: + time traces along the jet axis
│   ├── fdtd2D_step5.m          step 5: + gap between spheres, flat-top beam
│   ├── run_*.m                 batches of runs for each step
│   ├── compare_media.m, enhancement_step3.m, analysis_step4.m,
│   │   spectrum_challenge.m, analysis_step5.m      analysis and figures
│   ├── make_report_figures.m   the six figures of this README / report
│   ├── run_all_project.m       runs everything in order
│   ├── lbmap.m                 colormap
│   └── README.md               parameters and run times
├── figures/                    figures, GIF and full movie
└── report/                     report (PDF and LaTeX source)
```

Each `fdtd2D_*.m` contains the previous step plus the new part. Keep all the files in the same folder and run

```matlab
run_all_project      % ~80 FDTD runs, about one hour
```

or one step at a time (`run_step3`, `run_step4`, `run_challenge`, `run_step5`). A single case can be watched with the animation, for example

```matlab
nbsph=1; medium=2; fdtd2D_step3            % one sphere in water
nbsph=1; medium=1; absorb=2; fdtd2D_step4  % weakly absorbing sphere in air
nbsph=2; gap=0.5e-6; flatbeam=1; fdtd2D_step5
```

| Parameter | Meaning | Values |
|---|---|---|
| `medium` | background | 1 air ($`n_b = 1`$), 2 water (1.33), 3 oil (1.515) |
| `nbsph` | number of spheres | 0 (reference, no sphere), 1, 2, 3 |
| `absorb` | absorption of the spheres | 1 lossless, 2 weak ($`\kappa = 0.01`$), 3 strong ($`\kappa = 0.1`$) |
| `gap` | edge-to-edge gap (m) | e.g. `0.5e-6` |
| `flatbeam` | beam profile in y | 0 Gaussian ($`\Delta y = 5`$ µm), 1 flat top |
| `showplots` | animation | 1 on, 0 off (batches) |

---

## 2. Method: 2D FDTD

In 2D with the electric field in the $`(x,y)`$ plane (TE mode: $`E_x, E_y, H_z`$), Maxwell's curl equations are discretised on the staggered Yee grid with a leapfrog scheme. For example, for $`E_y`$:

```math
E_y^{n+1}\big|_i = c_a\,E_y^{n}\big|_i - c_b\,\frac{H_z^{n+1/2}\big|_{i+1/2}-H_z^{n+1/2}\big|_{i-1/2}}{\Delta x},
\qquad c_a=\frac{1-a}{1+a},\quad c_b=\frac{\Delta t/(\varepsilon_0\varepsilon_r)}{1+a},\quad a=\frac{\sigma\,\Delta t}{2\varepsilon_0\varepsilon_r}.
```

| Choice | Value | Reason |
|---|---|---|
| grid | 400 × 400 cells (600 in y for the flat beam) | 20 × 20 µm box |
| cell size | $`\Delta x = \lambda/16 = 50`$ nm | 10 cells per wavelength inside the sphere ($`\lambda/n = 500`$ nm) |
| time step | $`\Delta t = \Delta x/2c`$ | Courant number 0.5 < $`1/\sqrt{2}`$ |
| boundaries | split-field Berenger PML, 8 cells | matched to the background: impedance $`\eta_0/n_b`$ and permittivity $`\varepsilon_0 n_b^2`$ |
| source | soft line source on $`E_y`$ | $`E_0\,e^{-((t-t_0)/\Delta t)^2}\sin(\omega t)\,e^{-((y-y_0)/\Delta y)^2}`$, $`\Delta t = 10`$ fs, $`t_0 = 3\Delta t`$, $`\Delta y = 5`$ µm |

The jet is measured with the **fluence** $`\int|E|^2dt`$, normalised by the incident fluence on the axis. The **enhancement** is the fluence with spheres divided by the fluence of the same run without sphere, which removes the Gaussian profile of the beam.

In 2D, a "sphere" is a circle, i.e. an infinite cylinder along $`z`$: it focuses in one direction only.

---

## 3. Step 1: Gaussian pulse in vacuum

![Step 1](figures/step1_vacuum.png)

**Observation.** The pulse crosses the box and leaves through the PML without visible reflection. A weak $`E_x`$ appears: two lobes of opposite sign on each side of the axis, zero on the axis, about 2.3 % of $`E_y`$.

**Comment.** The beam has a finite width, so $`\partial E_y/\partial y \neq 0`$, and Gauss's law $`\nabla\cdot\mathbf{E}=0`$ forces $`\partial E_x/\partial x = -\partial E_y/\partial y`$. $`E_x`$ is odd in $`y`$ like $`\partial E_y/\partial y`$, and its size is $`E_x/E_y \approx \sqrt{2}\,e^{-1/2}/(k\Delta y) = 0.022`$, as measured.

---

## 4. Step 2: the nanojet behind the spheres

![Step 2](figures/step2_media.png)

| one sphere | air ($`m = 1.60`$) | water ($`m = 1.20`$) | oil ($`m = 1.06`$) |
|---|---|---|---|
| peak / incident | 6.9 | 6.5 | 3.5 |
| distance to the surface | 0.03 µm | 1.5 µm | 6.6 µm |
| FWHM | 0.65 µm | 0.55 µm | 1.05 µm |
| length above half maximum | 1.25 µm | 2.6 µm | ≥ 5.3 µm |

**Comment.** What controls the jet is the index contrast $`m = n/n_b`$. When $`m`$ decreases, the sphere bends the light less: the jet moves away from the surface and becomes longer and weaker (ball-lens focus $`f = mD/4(m-1)`$ from the centre: 2.7 µm in air, 6 µm in water, 19 µm in oil). Water is the best compromise. In oil the jet is wider than $`\lambda`$, so it is no longer a nanojet. With three touching spheres, each sphere makes its own jet; the middle one is 10–20 % weaker than an isolated sphere.

---

## 5. Step 3: local field enhancement

![Step 3](figures/step3_enhancement.png)

| enhancement (with / without spheres) | air | water | oil |
|---|---|---|---|
| 1 sphere | 7.6 | 6.7 | 3.5 |
| 3 spheres, outer | 8.3 | 7.0 | 3.5 |
| 3 spheres, middle | 6.5 | 5.9 | 2.8 |

**Comment.** The middle sphere loses light to both neighbours through the contact points; the outer spheres receive extra light from one neighbour. $`E_x`$ carries 13–25 % of the jet energy in air but under 1 % in oil: a high contrast bends the wavefronts strongly. $`E_x`$ is zero on the axis, so it widens the jet but does not raise its peak. The peak of $`|E|^2`$ in time gives the same enhancement as the fluence.

---

## 6. Step 4: Joule heating in absorbing spheres

![Step 4](figures/step4_joule.png)

The sphere keeps $`n = 1.6`$ and gets an extinction coefficient $`\kappa`$: $`\varepsilon = (n+i\kappa)^2`$, so $`\varepsilon_r = n^2-\kappa^2`$ and $`\sigma = 2n\kappa\,\omega\varepsilon_0`$. The heating density is $`U = \int\sigma E^2\,dt`$ (real time-domain fields: the factor 1/2 of the phasor form does not apply). The absorption efficiency is $`Q_{abs}`$ = absorbed energy / incident energy crossing the diameter. A nanojet is defined here as enhancement > 2 and FWHM < $`\lambda`$.

| one sphere | air | water | oil |
|---|---|---|---|
| $`Q_{abs}`$, $`\kappa = 0.01`$ | 0.46 | 0.43 | 0.40 |
| $`Q_{abs}`$, $`\kappa = 0.1`$ | ≈ 1 | ≈ 1 | 0.96 |
| jet peak, $`\kappa = 0`$ | 7.6 | 6.7 | 3.5 |
| jet peak, $`\kappa = 0.01`$ | 4.3 | 3.9 | 2.2 |
| nanojet? | yes | yes | no |

**Comment.** With weak losses the total absorption barely changes between media, but its distribution does: in air the sphere focuses light onto its own back surface and the hot spot is 6 times denser than in oil, where the heat simply decays from the front. With strong losses the light is absorbed within 0.6 µm of the front surface and no jet forms. Focusing also lengthens the path inside the sphere, so $`Q_{abs}`$ is higher than the Beer–Lambert estimate (≈ 0.37).

---

## 7. Challenge: spectrum along the jet axis

![Challenge](figures/challenge_spectrum.png)

The time traces of $`E_x, E_y`$ are recorded along the axis and Fourier transformed. The spectral enhancement is

```math
G(x,\lambda) = \frac{|E_x(\omega,x)|^2+|E_y(\omega,x)|^2}{|E_{x,ref}(\omega,x)|^2+|E_{y,ref}(\omega,x)|^2},
```

which removes the source spectrum. Without material dispersion only $`D/\lambda`$ matters, so the pulse spectrum (710–920 nm) scans an equivalent diameter $`D_{eq} = D \times 800\ \text{nm}/\lambda`$ from 3.5 to 4.5 µm.

| $`\lambda`$ (nm) | 750 | 800 | 850 |
|---|---|---|---|
| $`D_{eq}`$ at 800 nm (µm) | 4.27 | 4.00 | 3.77 |
| $`G_{max}`$, air | 8.1 | 7.5 | 7.5 |
| $`G_{max}`$, water | 6.8 | 6.7 | 6.4 |
| $`G_{max}`$, oil | 3.7 | 3.5 | 3.3 |

**Comment.** At 800 nm, $`G_{max}`$ matches the fluence enhancement of step 3 within 1 %. Larger spheres give a slightly stronger jet (+5 to 10 % over the band), but the contrast dominates (× 2 from oil to air). The jet position (cyan line) does not depend on $`\lambda`$: the nanojet is broadband, which is why it works with ultrashort pulses. The fringes inside the sphere are internal standing waves.

---

## 8. Step 5: two interacting spheres

![Step 5](figures/step5_gap.png)

**Observation.** With the Gaussian beam of the brief centred between the two spheres, the jets look up to 25 % stronger and tilt outwards. With a flat-top beam (uniform light on both spheres, 30 µm box) most of this disappears: it came from the light gradient across each sphere, not from the coupling.

**Comment.** The real coupling is short-range. Touching spheres lose 2–9 % (light leaks through the contact point); beyond a gap of about 1 µm ($`\approx\lambda`$) the jets are independent within ±2 % in air and water. Interference fringes appear between the jets, but the FWHM does not change and no merged jet forms on the symmetry axis.

---

## 9. Discussion and limits

* **2D model.** A circle in 2D is an infinite cylinder that focuses in one direction only. Our FWHM (0.7–0.8 $`\lambda`$) is wider than the ≈ $`\lambda/2`$ reported for 3D spheres [1–3]; a 3D sphere would also give a stronger jet.
* **Resolution.** 10 cells per wavelength inside the sphere: widths are measured to ± 1 cell (50 nm). Higher indices ($`n \gtrsim 1.6`$) or shorter wavelengths need a finer grid.
* **Spectral range.** The 10 fs pulse covers only ± 12 % in $`\lambda`$; a wider size scan needs a shorter pulse and a finer grid.
* **Illumination.** Step 5 shows that a non-uniform beam can be mistaken for coupling between particles; the flat-top beam is not in the brief but is needed to separate the two.
* **Jet tilt in air.** The air jet is only ≈ 0.75 µm long (15 cells), too short for a reliable tilt fit.

---

## 10. Conclusion

* The 2D FDTD code (Yee scheme, PML matched to the background) propagates the pulse cleanly, and the $`E_x`$ predicted by $`\nabla\cdot\mathbf{E}=0`$ appears with the expected size.
* A polystyrene sphere ($`D = 5\lambda`$) gives a nanojet 7.6 times the incident level in air, at the surface. In water it moves 1.5 µm away and is twice as long; in oil ($`m = 1.06`$) it is no longer a nanojet.
* Weak absorption concentrates the heat at the back of the sphere; strong absorption destroys the jet.
* The jet is broadband, and the index contrast matters more than the size.
* Neighbouring spheres interact only over about one wavelength.
* The trends (lower contrast gives longer, weaker, more distant jets; $`m \gtrsim 2`$ focuses inside the sphere) agree with the literature [1–3].

---

## 11. References

1. Z. Chen, A. Taflove, V. Backman, "Photonic nanojet enhancement of backscattering of light by nanoparticles: a potential novel visible-light ultramicroscopy technique," *Opt. Express* **12**, 1214–1220 (2004).
2. A. Darafsheh, "Photonic nanojets and their applications," *J. Phys. Photonics* **3**, 022001 (2021). https://doi.org/10.1088/2515-7647/abdb05
3. J. Zhu, L. L. Goddard, "All-dielectric concentration of electromagnetic fields at the nanoscale: the role of photonic nanojets," *Nanoscale Adv.* **1**, 4615–4643 (2019). https://doi.org/10.1039/c9na00430k
4. A. Taflove, S. C. Hagness, *Computational Electrodynamics: The Finite-Difference Time-Domain Method*, 3rd ed., Artech House (2005).
5. J.-P. Berenger, "A perfectly matched layer for the absorption of electromagnetic waves," *J. Comput. Phys.* **114**, 185–200 (1994).
6. K. S. Yee, "Numerical solution of initial boundary value problems involving Maxwell's equations in isotropic media," *IEEE Trans. Antennas Propag.* **14**, 302–307 (1966).
7. J.-P. Colombier, *Electromagnetic Modelling of Micro-Nano Structured Surfaces*, lecture notes and project brief (Nanophotonic 2D FDTD project), Université Jean Monnet / Télécom Saint-Étienne.
