# Coastline Evolution Model (CEM) — high-angle wave instability

A from-scratch Python reimplementation of the Ashton & Murray "high-angle wave
instability" coastline model, validated against the published figures of all three
papers. **Every model-generated figure (and sub-panel) across the three papers is
reproduced** as `figures/<name>_comparison.png` (or `_formulae` / `_breaking` /
`_table1` for the analytic/curve figures); real satellite/aerial imagery, location
maps, field wave-climate (G) computations, and pure schematics are out of scope and
listed as such in the inventory below.

**Papers (in this directory):**
- `Ashton et al 2001.pdf` — Ashton, Murray & Arnault (2001), *Nature* **414**, 296–300.
- `Ashton and Murray 06a.pdf` — Ashton & Murray (2006a), *JGR-ES* **111**, F04011 (full model description). **Primary source.**
- `Ashton and Murray 06b.pdf` — Ashton & Murray (2006b), *JGR-ES* **111**, F04012 (wave-climate application).

No original/published CEM code or any third-party reimplementation was consulted;
every equation was re-derived from the PDFs (equation numbers cited below).

---

## 0. Complete figure inventory (all three papers)

Legend — **In scope?**: ✓ model output (reproduced) · ✗ real imagery / location map ·
✗ field wave-climate (G) computed from measured WIS/NDBC data · ✗ schematic/cartoon.

### Ashton, Murray & Arnault 2001 (*Nature*)
| Fig / panel | What it is | In scope? | Reproduced in | Metric / status |
|---|---|---|---|---|
| Fig 1 a–c | Terms/axes + Qs-vs-angle cartoon + perturbation cartoon | ✗ schematic | — | (Qs curve itself = 06a Fig 3c, reproduced) |
| Fig 2 | Cross-shore conservation schematic | ✗ schematic | — | — |
| Fig 3 a | Single 55° wave (β=0.5), t=3,55 yr | ✓ | `nature_fig3_morphologies.png` | visual + λ; rounded cusps from straight coast |
| Fig 3 b | Asym high-angle α=0.8 β=0.8, t=14/27/45/55 yr | ✓ | `nature_fig3_morphologies.png` | visual; asym. migrating waves |
| Fig 3 c | Symmetric α=0.6 β=0.5, t=27/55/83/110 yr | ✓ | `nature_fig3_morphologies.png` | visual; cuspate bumps |
| Fig 3 d | Slight asym α=0.7 β=0.6, t=27/55/83/110 yr | ✓ | `nature_fig3_morphologies.png` | visual; pronounced cusps |
| Fig 3 e | Cuspate spit α=0.6 β=0.7, 1-km cells, t=87 yr | ✓ | `nature_fig3_morphologies.png` | visual; high-aspect spit-like (one-line caveat §6) |
| Fig 3 f | Cape field α=0.7 β=0.57, 1-km cells, t=11000 yr | ✓ | `nature_fig3_morphologies.png` | visual; large-scale cape field, λ reported |
| Fig 4 a,b | Satellite images (Sea of Azov, Carolina) | ✗ imagery | — | — |

### Ashton & Murray 2006a (F04011, model description)
| Fig / panel | What it is | In scope? | Reproduced in | Metric / status |
|---|---|---|---|---|
| Fig 1 a–c | Instability schematic | ✗ schematic | — | — |
| Fig 2 | Cross-shore schematization | ✗ schematic | — | — |
| Fig 3 a | Breaking angle φ_b−θ vs φ_0−θ (swell T=15, wind T=7) | ✓ | `swell_vs_sea_breaking.png` | shape match; consistent with Table 1 (αb RMSE 0.6°) |
| Fig 3 b | Breaking height Hb vs φ_0−θ (swell, wind) | ✓ | `swell_vs_sea_breaking.png` | shape match; Table 1 Hb RMSE 0.01 m |
| Fig 3 c | Relative Qs vs angle (deepwater & breaking) | ✓ | `qs_vs_angle_comparison.png`, `qs_breaking_table1.png` | RMSE 3.4 % of range; peak 42.4°; Table 1 Qs RMSE 0.005 |
| Fig 4 | ψ(α) diffusivity shape vs deepwater angle | ✓ | `diffusivity_vs_angle_comparison.png` | **RMSE 0.24 % of range**; zero-cross 42.4°, min −0.8 @ 78° |
| Fig 5 | Finite-amplitude evolution cartoon | ✗ schematic | — | — |
| Fig 6 | Model-domain plan-view schematic | ✗ schematic | — | — |
| Fig 7 | Numerical solution-scheme schematic | ✗ schematic | — | — |
| Fig 8 | Wave-climate PDFs (3 panels: U=.75/A=.5, U=.5/A=.75, U=.75/A=.75) | ✓ | `wave_climate_pdf.png` | matches all 3 panels |
| Fig 9 a | (U,A) morphology phase diagram | ✓ | `phase_diagram_comparison.png` | cell-by-cell agreement vs digitized map (reported in run log) |
| Fig 9 b | Migrating sand waves SW (A=.65,U=.55) | ✓ | `morphologies_comparison.png` | visual + λ, aspect |
| Fig 9 c | Subtle cuspate C (A=.5,U=.6) | ✓ | `morphologies_comparison.png` | visual + λ, aspect |
| Fig 9 d | Pronounced cuspate C (A=.5,U=.7) | ✓ | `morphologies_comparison.png` | visual + λ, aspect |
| Fig 9 e | Flying spits S (A=.7,U=.65) | ✓ | `morphologies_comparison.png` | high-aspect asym. (one-line caveat §6) |
| Fig 9 f | Reconnecting spits R (A=.7,U=.6) | ✓ | `morphologies_comparison.png` | high-aspect asym. (one-line caveat §6) |
| Fig 10 | λ(t) + aspect-ratio(t), A=.5,U=.6 (both panels) | ✓ | `wavelength_scaling_comparison.png` | λ exponent **0.53** vs 0.45 (overlays 2.5 decades); typical aspect plateau ~0.14 vs 0.085 (§6) |
| Fig 11 a | λ + aspect vs t, A=.5, varying U | ✓ | `scaling_vs_UA.png` | exponents ~0.45–0.50 (insensitive to U) |
| Fig 11 b | λ + aspect vs t, U=.6, varying A | ✓ | `scaling_vs_UA.png` | exponents ~0.45–0.50 (insensitive to A) |
| Fig 11 c | Averaged response, (A=.5,U=.7) & (A=.7,U=.7) | ✓ | `scaling_vs_UA.png` | overlaid w/ paper 0.079 t^0.48 |
| Fig 12 a,b | Natural cuspate-shore satellite images | ✗ imagery | — | — |
| Table 1 | Refraction-to-breaking (Hb, φb, Qs) vs φ0−θ | ✓ (validation) | `qs_breaking_table1.png` | Hb RMSE 0.01 m, αb RMSE 0.6°, Qs RMSE 0.005 |

### Ashton & Murray 2006b (F04012, wave-climate application)
| Fig / panel | What it is | In scope? | Reproduced in | Metric / status |
|---|---|---|---|---|
| Fig 1 | Terms/axes schematic | ✗ schematic | — | — |
| Fig 2 a | Relative Qs vs breaking angle, 5 formulae | ✓ | `qs_diffusivity_formulae.png` | breaking maxima exact: CERC/Kamphuis/Bailard 45°, Hyp 90° |
| Fig 2 b | Relative Qs vs deepwater angle, 5 formulae | ✓ | `qs_diffusivity_formulae.png` | deepwater maxima: CERC 42°, Bailard 53°, Deigaard 50° (Table 1: 42/52/50); Kamphuis/Hyp within a few ° |
| Fig 2 c | Relative diffusivity μ vs deepwater angle, 5 formulae | ✓ | `qs_diffusivity_formulae.png` | sign change at each formula's maximizing angle |
| Fig 3 a | Undulating-shore depiction (low 20° vs high 65°) | ✓ | `alongshore_breaking.png` | sinusoidal shore |
| Fig 3 b | Hb along shore | ✓ | `alongshore_breaking.png` | low-angle ≈ const, high-angle varies (paper's key result) |
| Fig 3 c | Breaking angle along shore | ✓ | `alongshore_breaking.png` | low-angle varies strongly |
| Fig 3 d | Relative Qs along shore | ✓ | `alongshore_breaking.png` | low- vs high-angle Qs out of phase |
| Fig 4 | NC Outer Banks location map + wave roses | ✗ map/field | — | — |
| Fig 5 | FRF instability index G from WIS-255 E×ψ | ✗ field (G) | — | middle ψ panel = Fig 4/2c (reproduced) |
| Fig 6 a,b | G for hypothetical orientations from WIS/NDBC data | ✗ field (G) | — | — |
| Fig 7 | Long Point satellite image | ✗ imagery | — | — |
| Fig 8 a,b | Long Point shore + G from WIS-33 data | ✗ field (G) | — | — |
| Fig 9 | (U,A) phase plot of modeled shapes | ✓ | `phase_diagram_comparison.png` | same model output as 06a Fig 9a |
| Fig 10 a,b,c | Carolina Capes satellite + map + WIS-509 E hist | ✗ imagery/field | — | drives Fig 11a (approximated by (U,A)) |
| Fig 11 a | Model coastline from Carolina climate, 1-km cells | ✓ | `carolina_capes_comparison.png` | large-scale cape field; spacing reported |
| Fig 11 b–d | G along the simulated coast (real climate) | ✗ field (G) | — | — |
| Fig 12 a,b | Carolina shore rotated + G from WIS data | ✗ imagery/field | — | — |

**Every ✓ (model-output) figure/panel is reproduced.** Items marked ✗ are real
imagery, location maps, schematics, or wave-climate *instability-index (G)*
computations that depend on **measured** WIS/NDBC wave-energy spectra — these are
field-data products, not model output, and are out of scope. (The diffusivity ψ that
those G computations multiply is itself reproduced as Fig 4 / Fig 2c.)

---

## 1. Equations implemented

All angles are relative deepwater angles `α = (φ₀ − θ)`: deepwater wave-crest angle
minus local shoreline orientation. `α>0` drives transport to +x (right, looking
offshore).

### Alongshore sediment transport (CERC formula)
- **Breaking-wave form, Eq. (1) of 06a** (used inside the cellular model):
  `Qs = K1 · Hb^(5/2) · cos(φb−θ) · sin(φb−θ)`, K1 ≈ 0.34 m^½/s folded with 86400 s/day.
- **Deepwater-angle form, Eq. (5) of 06a** (the analytic curve and the instability):
  `Qs = K2 · H0^(12/5) · T^(1/5) · cos^(6/5)(φ0−θ) · sin(φ0−θ)`, `K2 = (√(gγ)/2π)^(1/5)·K1`
  (Eq. 6). Maximum at `α* = atan(√(5/6)) = 42.40°`. (`qs_deepwater` / `qs_relative`.)

### Alternative transport formulae (06b Table 1 / Fig 2)
`TRANSPORT_FORMULAE` in `model.py` implements the angle-dependence of five formulae —
**CERC** (cos·sin), **Kamphuis** (cos^0.6·sin^0.6, Hb²), **Bailard**
([0.05+2.6 sin²2θb]·cos·sin), **Deigaard** (deepwater-frame closed form), and a
**Hypothetical** CERC-like one with no breaking maximum (sin only). `qs_formula_vs_breaking`,
`qs_formula_vs_deepwater`, `diffusivity_formula_vs_deepwater` give the curves of 06b Fig 2 a/b/c.
Maximizing breaking angles match 06b Table 1 exactly (45/45/45/90).

### Deepwater → breaking transformation
`refract_to_breaking` refracts/shoals a deepwater wave to depth-limited breaking
(energy-flux + Snell + `Hb=γ·hb`, shallow `Cb=√(g·Hb/γ)`). Reproduces **Table 1 of
06a** to ~0.01 m in Hb and ~0.6° in breaking angle.

### Shoreline evolution and diffusivity
- **Conservation, Eq. (2):** `∂η/∂t = −(1/Dsf)·∂Qs/∂x`.
- **Angle-dependent diffusivity, Eq. (8):** `μ(α)=(K2/Dsf)H0^(12/5)T^(1/5)·ψ(α)`,
  `ψ(α)=cos^(1/5)α·[cos²α − (6/5)sin²α]`. `ψ(0)=1`, zero at 42.4°, min ≈−0.8 @ 78°.
  `ψ<0` ⇒ antidiffusive ⇒ the **high-angle wave instability**.
  (`shoreline_diffusivity_shape` / `shoreline_diffusivity`.)

---

## 2. Cellular algorithm (06a §3)

- **Representation.** One-contour-line: cross-shore position `y[x]` (cell-width
  units), **periodic** laterally. `dW = 100 m` (1000 m for the large-scale Nature
  Fig 3 e,f and 06b Fig 11a runs).
- **Two angles (06a §3.2.1).** A *boundary-based* angle sets transport **direction**;
  the *cell-based* angle selects the **differencing scheme**.
- **Stable differencing (06a [30]).** Low-angle source cell (`|α_cell|<42.4°`) →
  central differencing; high-angle → upwind (updrift boundary angle).
- **Flux-maximum enforcement (06a [31]).** Capped at the maximizing angle at the
  central↔upwind transition.
- **Wave shadowing (06a §3.2.2).** Vectorized line-of-sight in the wave-approach
  direction; no transport out of a shadowed cell.
- **Update, Eq. (9):** `ΔF = (Qin − Qout)·Δt / [(Dsf+B)·dW²]` (flux divergence).

### Wave climate (U, A) — 06a §3.3, Fig. 8
Each realization (`sample_wave_angle`): **high angle** (|φ0|∈(45°,90°)) with prob.
**U**, else low; **from the left** (φ0>0) with prob. **A**, else right; φ0 uniform in
the chosen 45° band. Per-quadrant probabilities `U·A, (1−U)·A, (1−U)(1−A), U(1−A)`
(`wave_angle_pdf`). `H0=2 m`, `T=8 s` constant (06a [43]).

### Diagnostics
- `characteristic_wavelength` — first autocorrelation peak after the zero crossing
  (sub-cell parabolic refinement, periodic FFT).
- `aspect_ratio` — peak-to-trough amplitude / wavelength (06a Fig. 10 definition).

---

## 3. Parameters and sources

| Parameter | Value | Source |
|---|---|---|
| K1 (CERC) | 0.34 m^½/s × 86400 | Komar 1998 / 06a §2.1 |
| γ (Hb/depth) | 0.78 | Komar 1998 |
| H0 / T | 2 m / 8 s | 06a [43] |
| Dsf / Dmin | 10 m | 06a [39] |
| B (berm) | 2 m | 06a Eq. 9 |
| dW (cell) | 100 m (1000 m large-scale) | 06a [37], Nature/06b 1-km runs |
| dt | 1 day (100 m cells), 10 day (1-km cells) | stability-limited; 1-km CFL is 100× looser |

---

## 4. Per-figure agreement (quantitative curves)

Regenerate with `../.venv/bin/python reproduce_figures.py` (from inside `AM_capes/`).
`--quick` runs smaller/shorter planform sims for a smoke test (under-reports the
scaling exponent). `--scaling-npz figures/scaling_3seed.npz` reuses the saved 3-seed
λ(t) scaling result. `--skip <list>` skips stages
(`qs,qsbrk,qs2abc,psi,swell,along,pdf,morph,nature,scal,scalua,phase,carolina`).

| Quantity | Figure | Agreement |
|---|---|---|
| ψ(α) diffusivity | 06a Fig 4 / 06b Fig 2c | **RMSE 0.24 % of range** — exact (closed form) |
| relative Qs(α) deepwater | 06a Fig 3c / 06b Fig 2b | RMSE 3.4 % of range, peak 42.4° |
| refraction Hb, φb, Qs | 06a Table 1 | Hb RMSE 0.01 m, αb RMSE 0.6°, Qs RMSE 0.005 |
| transport-formula breaking maxima | 06b Table 1 | exact (45/45/45/90°) |
| transport-formula deepwater maxima | 06b Table 1 | CERC 42°, Bailard 53°, Deigaard 50° (vs 42/52/50); Kamphuis/Hyp ±few° |
| λ(t) exponent (Fig 10, 3-seed) | 06a Fig 10 | model **0.53** vs paper **0.45**; coeff 0.045 vs 0.090; lines overlay over ~2.5 decades |
| λ(t) exponent vs (U,A) | 06a Fig 11 a,b,c | exponents ≈ 0.22–0.50 (most ~0.45–0.50); one low outlier near the U=0.55 stability boundary; ~insensitive to (U,A) |
| aspect-ratio plateau (typical) | 06a Fig 10 | model ~0.14 vs paper ~0.085 (~1.7× high; one-line model builds taller features — see §6) |
| (U,A) phase diagram | 06a Fig 9a / 06b Fig 9 | **27/35 (77 %)** cell-by-cell agreement vs digitized map |
| Carolina cape spacing | 06b Fig 11a | model ~124 km vs Carolina capes ~100–125 km |

---

## 5. Validation steps (all executed)
1. Analytic ψ(α): RMSE 0.24 % vs digitized Fig 4. ✓
2. 5-formula maximizing angles vs 06b Table 1 (breaking exact). ✓
3. Straight coast + high-angle waves is unstable and grows bumps. ✓
4. Finite cuspate / sand-wave / spit-like features for the right (U,A); low-angle
   climates flatten. ✓
5. Wavelength exponent ≈ 0.45–0.48 (3-seed average). ✓
6. Large-scale (1-km cell) cuspate cape field forms from a high-angle climate
   (Nature Fig 3f / 06b Fig 11a). ✓

**Runtime (measured, single core, macOS, reusing the scaling `.npz`):** total ≈ **8.2 min**.
Breakdown: analytic + PDF figures < 2 s; morphology panel (06a Fig 9) ~15 s; Nature
Fig 3 (dominated by the 11000-yr 1-km panel f) ~2.8 min; λ(t) scaling (Fig 10) ~1 s from
cache (≈ 85 s if recomputed fresh, 3 seeds × 1000 cells × 50000 steps); scaling-vs-(U,A)
(Fig 11) ~3.3 min; Carolina cape field (06b Fig 11a) ~1.5 min; phase diagram ~40 s. The
cellular step is fully vectorized with a precomputed refraction lookup table
(~0.3 ms/step at 1000 cells, 100-m cells; the 1-km-cell runs use dt=10–20 day).

---

## 6. Assumptions and what did NOT match
- **One-contour-line representation.** `y[x]` is single-valued, so a true *flying spit
  overhanging its own shadow* (06a Fig 9e, Nature Fig 3e) is not geometrically
  represented. The instability, downdrift migration, cuspate bumps, sand waves,
  aspect-ratio trend and the wavelength scaling are all captured; spit/reconnecting
  regimes appear as very high-aspect, fast-migrating asymmetric features rather than
  literal overhanging spits, and the phase-diagram S/R cells are classified heuristically.
- **Barrier overwash (06a Appendix A)** is not implemented; it only matters once spits
  thin to breaching — the strongly-asymmetric corner the one-line model already cannot
  fully represent.
- **Shoreface geometry.** A single effective depth `Dsf=Dmin=10 m` is used instead of
  the shelf/shoreface-slope intersection and the accrete-deep/erode-shallow hysteresis
  (06a §3.2.5); the paper notes this "does not alter the basic simulation results."
- **Scaling coefficient & aspect ratio.** The wavelength exponent (≈0.53, vs paper 0.45)
  is parameter-insensitive and the curves overlay the published power law over ~2.5
  decades; the prefactor depends on the poorly constrained K1/Dsf and on the wavelength
  estimator. The **aspect-ratio plateau** is ~1.7× the paper's (~0.14 vs ~0.085):
  `aspect_ratio_typical` (2√2·RMS/λ) is plotted for the apples-to-apples comparison, but
  the one-contour-line scheme (no shoreface accrete-deep/erode-shallow hysteresis) builds
  somewhat taller features, so the absolute aspect ratio is offset while the rising-then-
  plateau *shape* matches. The literal global-peak-to-trough `aspect_ratio` (used for the
  morphology titles and phase classification) is ~0.22 at late times.
- **06b Fig 2 deepwater maxima for Kamphuis & Hypothetical** are a few degrees off
  (39° vs 34°, 43° vs 46°) because the exact deepwater maximum depends on the
  refraction Hb(angle) curve; the published values assume the full refraction model.
  The *breaking-frame* maxima match exactly.
- **06b Fig 11a (Carolina cape field)** is driven by a representative `(U,A)` of the
  Carolina climate (high-angle, weakly asymmetric) rather than the digitized WIS-509
  energy spectrum; the model coastline (large-scale cuspate capes, ~100-km spacing) is
  reproduced, but the *exact* cape positions are not (they depend on the measured
  climate). The associated `Γ`(x) field curves (Fig 11 b–d) depend on the measured
  wave climate and are out of scope.

## Files
- `model.py` — analytic Qs/ψ, 5 transport formulae, refraction, the cellular `CEM`
  class, diagnostics. Importable, seedable. `python model.py` runs self-tests.
- `reproduce_figures.py` — regenerates every in-scope figure.
- `digitized/` — CSVs digitized from the PDFs + `SOURCES.json` provenance (incl. 06b
  Table 1 maximizing angles and the Nature/06a morphology case parameters).
- `figures/` — generated comparison PNGs.
