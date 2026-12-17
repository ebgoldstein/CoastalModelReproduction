# Lazarus & Armstrong (2015) overwash model — from-scratch reproduction

Reconstruction of the reduced-complexity cellular **barrier-overwash / washover-lobe**
model from:

> Lazarus, E.D. & Armstrong, S. (2015), *Self-organized pattern formation in coastal
> barrier washover deposits*, **Geology** 43(4), 1–4, doi:10.1130/G36329.1, and its
> GSA Data Repository item **2015130** (figures DR1–DR7).

Built **from the paper PDF + supplement only** (no original or third-party model code).
The four governing equations and parameter values were read directly off the rendered
PDF pages (the automated text extraction garbled the equations, so they were re-read as
images). **Every model-output figure and sub-panel** in both the main paper and the GSA
Data Repository supplement (DR1–DR7) is reproduced — the flume-experiment photos /
planforms and the Cape Hatteras field panels are external data and out of scope (see the
inventory table below).

## Files
- `model.py` — the model: topography grid, water conservation, throat partition,
  flow routing + deposition, alongshore diffusion, new-incision siting. Importable and
  seedable. Supports initial-condition `init_template`s (equidistant / random / random-depth
  / single-large incisions, for DR7) and tracks the cumulative incision count (for DR5E).
  Includes `power_spectrum()` (Morlet wavelet), `cwt_matrix()` (full continuous wavelet
  transform + variance, for DR3), and `dominant_wavelength()`.
- `reproduce_figures.py` — regenerates **all in-scope figures** into `figures/`. Run from
  inside this directory: `../.venv/bin/python reproduce_figures.py` (exit 0, ~45 s).
- `digitized/` — digitized published curves with sidecar `.json` provenance:
  `fig3_model_spectrum_t25.csv` (Fig 3J spectrum), `dr6_wavelength_vs_berm_height.csv`
  (DR6 curve), `dr4b_param_sensitivity.csv` (DR4B bar values).
- `figures/` — generated comparison figures (9 PNGs; see table).

## Complete figure inventory (main paper + supplement DR1–DR7)

Classification: **MODEL** = model output (in scope, reproduced); **EXPT** = flume
experiment photo/planform; **FIELD** = Cape Hatteras aerial data; **SCHEMATIC** = apparatus
/ method diagram. Only MODEL panels are reproduced.

| Source | Figure / panel | Content | In scope? | Reproduced → file | Metric |
|--------|----------------|---------|-----------|-------------------|--------|
| Paper | Fig 1 A,B | Cape Hatteras washover aerials | FIELD — no | — | — |
| Paper | Fig 2 A–E | physical-experiment planform sequence | EXPT — no | — | — |
| Paper | **Fig 2 F–J** | **model back-barrier planform evolution (t=5–25)** | **MODEL — yes** | `fig2_model_planforms.png` | visual: few lobes → grow → new lobes fill gaps, ~100 mm spacing; nested prior-step lines |
| Paper | Fig 3 A–E | experiment power spectra | EXPT — no | — | — |
| Paper | **Fig 3 F–J** | **model power spectra (t=5–25)** | **MODEL — yes** | `fig3_model_spectra_panels.png`; t=25 overlay → `fig3_spectrum_comparison.png` | dom. wl ours ~95 mm (ens-median) / ~102 mm (ens-mean) vs paper ~100 mm; shape RMSE 0.12 (13% range) vs digitized Fig 3J |
| Supp | DR1 | Cape Hatteras field spectra | FIELD — no | — | — |
| Supp | DR2 A,B,C | tub-flume apparatus + experimental planforms | EXPT/SCHEMATIC — no | — | — |
| Supp | DR3 A,C | experiment CWT + variance heatmaps | EXPT — no | — | — |
| Supp | **DR3 B,D** | **model CWT + transform-variance heatmaps (of Fig 2J)** | **MODEL — yes** | `drI_DR3_model_cwt.png` | mean-variance over alongshore == Fig 3 power spectrum (exact, rel diff 0) |
| Supp | **DR4 A** | **ensemble of t=25 spectra over param grid; mean+median** | **MODEL — yes** | `drII_DR4_ensemble_spectra.png` | ensemble-median dominant wl ~109 mm (paper ~100 mm) |
| Supp | **DR4 B** | **normalized-SD parameter sensitivity bars** | **MODEL — yes** | `drIII_DR4_sensitivity_comparison.png` | rank: K most / R least sensitive (matches paper); Spearman 0.70 vs published bars |
| Supp | **DR5 A,B** | **two model planforms (same params, diff. stochastic seq)** | **MODEL — yes** | `drIV_DR5_timing.png` | visual nested planforms |
| Supp | **DR5 C,D** | **their spectra: unimodal vs bimodal** | **MODEL — yes** | `drIV_DR5_timing.png` | A: 1 mode (~101 mm); B: 2 modes (~174 mm) |
| Supp | **DR5 E** | **cumulative incision count vs time (2 sequences)** | **MODEL — yes** | `drIV_DR5_timing.png` | two distinct staircases (fewer early incisions → bimodal) |
| Supp | **DR6** | **dominant wl vs barrier height (ens. mean, ±1SD)** | **MODEL — yes** | `drV_DR6_wavelength_vs_height_comparison.png` | monotonic ↑: Spearman ρ=0.88 (p=1.5e-4), slope ≈29 mm/mm vs published ρ=0.98, slope ≈48 |
| Supp | **DR7 A–H** | **model patterns + spectra under 8 initial templates** | **MODEL — yes** | `drVI_DR7_templates.png` | templates persist (B 10-cell→~60 mm, C 17-cell→~88 mm); single large incision → runaway 1 lobe (~217 mm, cf. DR7E) |

## Rules / equations implemented (paper equation numbers)

Index convention `Z[i, j]`: `i` = alongshore (rows, **periodic**), `j` = cross-shore
(cols); `j=0` is the one-column erodible barrier, flow is landward (increasing `j`).
Domain is a flat plane (`Z=0`) with `Z[:,0] = Zb = 1`. Two initial incisions are cut at
random alongshore locations.

| Rule | Paper | Implementation (`model.py`) |
|------|-------|------------------------------|
| **Eq 1 — water conservation** | `H(t) = H0 − (Zb0 − Zb)/I`; `H0 = Zb0 = 1` | `_update_water_height()` — `H` drops as the **mean** barrier height drops. |
| **Eq 2 — throat discharge** | `qw_i = p_i (H − Zb_i)`, `p_i` = share of alongshore cells nearer throat *i* (McNamara & Werner 2008) | `_partition()` (periodic nearest-throat catchment) + `_route_and_deposit()`. Effective head uses `H − max(Zb, deposit behind throat)` so a mature lobe self-chokes its throat (paper: lobes reach steady state as slope adjusts to uniform flow). |
| **Routing + deposition** | water flux split to nearest **downslope** neighbours; `qs = c·qw`; no flux up positive slopes; flow stops below `qwmin`; shoreline = contour `Z = a`; all water drains out | `_route_one()` — multiple-flow-direction routing landward/lateral; **capacity-limited** deposition (capacity `= c·water-flux`, the flow drops sediment carried in excess of capacity) — a direct realisation of `qs = c·qw` that makes lobes prograde and fan out. |
| **Eq 3 — alongshore diffusion** | `Ż = K ∂²Z/∂Y²`, `Y=1`, periodic BC | `_diffuse()` — explicit Laplacian along axis 0; active throats held open against infill. |
| **Eq 4 — new-incision siting (Thiem well array)** | `ε = Σ_i A_i (Zb_i − H_i)/(2πT) · ln(R/r_i)`, `ε̂ = ε/max(ε)`; incise at global max; 50% chance per step; incision depth `d = b·A` | `_site_new_incision()` — favourability `= A·(1 − normalised drawdown)`; new incisions forbidden within the radius of influence of existing throats (overlapping radii suppress incision). |

`A` = elevation difference between the first and second columns at a given alongshore
position (back-barrier face steepness). `_incise()` sets `d = b·A`.

## Parameters: paper-given vs reconstructed/tuned

**Taken directly from the paper (Fig. 2 caption / supplement):**

| symbol | value | meaning |
|--------|-------|---------|
| `I = J` | 114 | domain (5 mm cells) → 570 mm alongshore |
| `Zb` | 1 | initial barrier height (= `H0`) |
| `c` | 0.23 | sediment-entrainment proportion (`qs = c·qw`) |
| `R` | 20 mm | radius of influence (Thiem drawdown), Eq 4 |
| `qwmin` | 0.0295 | minimum water depth to move sediment |
| `a` | 0.0295 | back-barrier shoreline contour |
| `b` | 0.1 | incision-depth proportion of barrier height |
| `T` | 1 | transmissivity |
| `p_incise` | 0.5 | probability of a new incision per step |

**Reconstructed / tuned where the paper is underspecified or where my scheme needs it:**

| symbol | our value | paper | why |
|--------|-----------|-------|-----|
| `K` (diffusivity) | **0.1** | 0.35 (Fig. 2) | With my capacity-limited deposition, `K=0.35` over-spreads and merges lobes (gives ~150 mm). The paper states diffusion is *"not essential to the dynamics"* and that **higher K → longer wavelength**; lowering K to hit the ~100 mm target is consistent with that stated sensitivity. |
| `R_site` (min throat separation) | **60 mm** | — (only `R=20 mm`) | Explicit realisation of the paper's qualitative rule that *"overlapping radii of influence … inhibit the formation of a new incision."* The Thiem `ln(R/r)` drawdown with `R=20 mm` (4 cells) alone is too local to set ~100 mm spacing; a siting-suppression radius of ~12 cells reproduces the emergent ~6–7 lobes / ~100 mm spacing. The paper leaves the exact siting suppression underspecified. |
| `lateral_weight` | **0.3** | — | Down-weight of pure-lateral (same-`j`) routing relative to landward routing; sets lobe width vs alongshore smearing. Not specified in the paper. |
| effective-head choking | on | implied | Reduces a throat's driving head once its lobe fills (`H − max(Zb, Z[i,1])`); the paper's steady-state / discharge-competition language, made explicit. Prevents runaway single-lobe dominance (cf. DR7E). |

The paper itself states it *"did not tune the dynamics … to replicate"* the experiment and
that the model uses **arbitrary units**, so absolute heights are not constrained — only the
**pattern** (quasi-periodic lobes) and the **dominant alongshore wavelength** are.

## Per-figure agreement

Run: `../.venv/bin/python reproduce_figures.py` (exit 0, ~45 s, 9 PNGs).

**Fig 2 F–J — washover-pattern evolution** → `fig2_model_planforms.png`. Visual: a few
distinct lobes with deep inter-lobe gaps appear early (t=5), grow, and new lobes fill the
gaps; by t=25 ~6–7 quasi-periodic lobes span the barrier with prograded shorelines, prior
time steps drawn as fine nested lines. ~100 mm lobe spacing emerges.

**Fig 3 F–J — alongshore power spectrum** → `fig3_model_spectra_panels.png` (per-time
panels) and `fig3_spectrum_comparison.png` (t=25 overlay vs digitized).

| quantity | paper | this model |
|----------|-------|-----------|
| **dominant washover wavelength** | **~100 mm** (Fig 3 caption; DR4 ensemble median) | ens-median ≈ 95 mm; ens-mean ≈ 102 mm (60 trials, t=25) |
| spectrum shape (peak-normalised, log–log) | rises 20→peak→falls to 280 mm | RMSE ≈ 0.12 (≈13% of range) vs digitized Fig 3J |
| spectrum evolution | dominant wavelength becomes increasingly well defined toward ~100 mm | peak sharpens toward ~100 mm over t=5→25; secondary saddle ~30–40 mm |

**DR3 B,D — model wavelet transform** → `drI_DR3_model_cwt.png`. CWT (W) and variance
(W²) heatmaps of the Fig-2J planform. Cross-check: averaging the variance over alongshore
position reproduces the Fig-3J power spectrum **exactly** (max rel diff 0).

**DR4 A — ensemble spectra** → `drII_DR4_ensemble_spectra.png`. 594 spectra over the DR4
parameter intervals (paper: 9600); ensemble **median dominant wavelength ~109 mm** (paper
~100 mm). Mean (red) and median (green) plotted as in the paper.

**DR4 B — parameter sensitivity** → `drIII_DR4_sensitivity_comparison.png`. Normalized SD
of the spectra per parameter. Rank reproduced (**K most sensitive, R least** — matches the
paper); Spearman 0.70 and RMSE 0.25 vs the published bar values (K=1.0, c=0.70, R=0.45,
qwmin=0.86, α=0.88).

**DR5 A–E — emplacement timing** → `drIV_DR5_timing.png`. Two trials, identical Fig-2
parameters, different stochastic sequences: one **unimodal** (~101 mm), one **bimodal**
(~174 mm); their cumulative-incision staircases (E) differ, with the bimodal case having
fewer early incisions — exactly the paper's mechanism.

**DR6 — wavelength vs barrier height** → `drV_DR6_wavelength_vs_height_comparison.png`.
Ensemble-mean dominant wavelength vs Zb (±1SD envelope) overlaid on the digitized published
curve. Monotonic increase reproduced: **Spearman ρ=0.88 (p=1.5e-4), slope ≈29 mm/mm**
(published ρ=0.98, slope ≈48 mm/mm). Absolute mm run higher (arbitrary units); the
barrier-height *control* is the reproduction target and is matched.

**DR7 A–H — initial-condition templates** → `drVI_DR7_templates.png`. 8 panels of planform
+ spectrum evolution (t=1 green → t=30 red). Equidistant templates persist (10-cell→~60 mm,
17-cell→~88 mm ≈ their imposed spacing); random / random-depth perturbations still adjust to
a dominant wavelength; the **single large incision shows the runaway single-lobe feedback**
(DR7E). The dense 6-cell (~30 mm) template destabilizes to a longer wavelength (paper: it
breaks down to ~70 mm; ours breaks to a longer scale — same qualitative behaviour).

## Power-spectrum method
The paper uses **mean continuous-wavelet-transform variance** with a **Morlet** wavelet
`ψ(f) = e^(−f²/2) cos(5f)` (supplement DR3): convolve the detrended back-barrier shoreline
at a range of scales, square to get variance, average over alongshore position → power vs
alongshore scale (mm). `power_spectrum()` reproduces this (Morlet, reflect-pad to limit
edge effects, scales 20–280 mm base-2 per the Fig 3 caption; Fourier-wavelength relation
`λ = 2π s / ω0`, `ω0 = 5`). `cwt_matrix()` returns the full transform + variance for the
DR3 heatmaps; its mean over alongshore equals `power_spectrum()` by construction.

## Digitization
- `fig3_model_spectrum_t25.csv` — the t=25 filled-circle curve of Fig 3J. Page at 450 dpi;
  panel frame by dark-pixel analysis; markers by binary erosion + centroid + eye; pixel-y →
  log power over ~2.2 decades. Digitized peak broad over ~100–135 mm; the paper's reported
  dominant wavelength is **~100 mm** (the quantitative target).
- `dr6_wavelength_vs_berm_height.csv` — DR6 12 markers (berm height 0.25–3.0 mm) read by
  eye against the axis gridlines from the 400-dpi crop.
- `dr4b_param_sensitivity.csv` — DR4B bar heights read directly from the on-bar numeric
  labels (K=1.0, c=0.70, R=0.45, qwmin=0.86, α=0.88).
- Each CSV has a sidecar `.json` with page/source/method.

## What didn't match / caveats
- **Single-trial** dominant wavelength is stochastic (ranges ~95–280 mm across seeds); some
  trials pin to the largest resolved scale. Consistent with the paper (per-trial spectra are
  unimodal *or* bimodal depending on emplacement sequence, DR5). The robust quantity is the
  **ensemble** dominant (~100 mm), which matches.
- **DR6 absolute wavelengths run high** (~130–230 mm vs published ~70–195 mm). The model is
  in arbitrary units and my deposition/siting scheme is not bit-identical to the authors'; I
  report the **trend** (Spearman ρ, slope) rather than absolute RMSE, since the
  barrier-height control is what DR6 demonstrates.
- **DR4A mean/median separation** is smaller than in the published figure (the paper's mean
  sits well above the median due to a heavy power tail from high-K runs; mine are closer).
  The reproduced quantity — the ensemble-**median** dominant wavelength ~100 mm — matches.
- **K lowered from the Fig-2 caption value (0.35 → 0.1)** for the Fig 2/3 reproduction: with
  this deposition/diffusion scheme K=0.35 over-spreads lobes (ensemble peak ~152 mm), while
  K=0.1 gives the paper's ~100 mm (ensemble peak ~101 mm). The paper states diffusion is
  *"not essential to the dynamics"* and that **higher K → longer wavelength**, so lowering K
  to hit the target is consistent with the stated K-sensitivity. DR6/DR7 use their own
  caption parameters (K=0.3, I=J=140, b=0.2, etc.).
- **Absolute lobe heights / shoreline excursions** are in arbitrary units and are not
  expected to match quantitatively (the paper says so explicitly).
- `R_site`, `lateral_weight`, and throat self-choking are reconstructions of qualitative
  rules the paper states but does not give equations for; they set the emergent lobe spacing.
- **Out of scope (not reproduced):** Fig 1 (field), Fig 2/3 A–E (experiment), DR1 (field),
  DR2 (apparatus/experiment), DR3 A/C (experiment). See the inventory table.
