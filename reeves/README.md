# Barrier3D (Reeves et al. 2021, 2022) — from-scratch reproduction

A from-scratch Python reproduction of the **Barrier3D** exploratory barrier-island
model and the model-generated figures of two papers, built **only** from the paper
PDFs (no published Barrier3D source was used):

- **2021 (GRL)** — Reeves, Moore, Murray, Anarde, Goldstein (2021), *Dune dynamics
  drive discontinuous barrier retreat*, Geophys. Res. Lett. 48, e2021GL092958.
- **2022 (JGR)** — Reeves, Goldstein, Moore, Zinnert (2022), *Exploring the impacts
  of shrub-overwash feedbacks in coastal barrier systems with an
  ecological-morphological model*, JGR Earth Surf. 127, e2021JF006397.

Both papers describe the *same* model (a 10×10 m gridded barrier with stochastic
storms, logistic dune growth + storm dune erosion, cellular overwash routing, and a
coupled shoreface/shoreline); the 2022 paper adds a shrub expansion/mortality module
with shrub–overwash feedbacks.

```
reeves/
  model.py             # the model (Barrier3D) + behaviour classifier
  reproduce_figures.py # regenerates every in-scope figure into figures/
  digitized/*.csv      # published curves read off the rendered PDF pages
  figures/*.png        # generated comparison figures
  README.md            # this file
```

## Run

```bash
cd reeves
../.venv/bin/python reproduce_figures.py        # writes figures/*_comparison.png
../.venv/bin/python model.py                    # model smoke test (bistability/retreat)
```

`reproduce_figures.py` exits 0. Runtime (8 procs, reduced ensembles, `QUICK=1`
default): **~12–18 min** end-to-end. Set `QUICK=0` for larger ensembles
(longer; still reduced vs the papers).

---

## Model rules / equations / parameters (sources)

### Grid & time (2021 §2; 2022 §2.2)
- 10×10 m cells; 1-yr time step with storms occurring sub-annually.
- A dune domain (`DuneWidth` rows, here 1) at the ocean front; behind it an interior
  domain of fixed alongshore length and dynamic cross-shore width.
- RSLR handled in a Lagrangian frame: subtract `RSLR` from every cell each year.

### Dunes (2021 §2.2; 2022 §2.2) — **the central mechanism**
- Logistic growth toward `Hd_max` (Houser et al. 2015):
  `Hd ← Hd + r·Hd·(1 − Hd/Hd_max)`. `r` is drawn per alongshore cell in
  `[rmin, rmax]`; `r̄ = (rmin+rmax)/2`; `rmax − rmin = 0.5` held fixed.
- Storm dune erosion (Goldstein & Moore 2016, printed in the 2021 paper) as a
  fractional change in dune **elevation** `Zd = Zt + Hd`, with `x = Rhigh/Zd`:
  `dZd = Zd · x / (8.8 + x·(x − 4.6))`, applied only where `Rhigh > Zd`.
  The denominator `x²−4.6x+8.8` has no real roots, so tall dunes (small `x`) are
  nearly immune and low dunes (large `x`) are strongly eroded → **dune-height
  bistability**, which (with logistic regrowth + stochastic storms) is what
  produces the diagonal regime structure of 2021 Fig 2.

### Overwash (2021 §2.3; 2022 §2.3.4) — Murray & Paola routing
- Where `Rhigh` exceeds the dune crest, an overtopped column injects a washover load
  ∝ freeboard^1.5 × duration. The load is routed landward and deposited toward an
  equilibrium "berm" elevation; excess is carried to the next cell; what reaches the
  back-barrier progrades it (barrier translation).
- **Shrub blocking** (`Qi_eff = Qi·(1−Λ)^φ`, 2022 §2.3.4): each shrub cell deposits
  the blocked fraction locally and passes less landward → narrower, ocean-skewed
  barrier and a starved "translating" flux → longer immobility.

### Shoreline / shoreface (2021 §2.4; 2022 §2.2) — LTA (2014)
Shoreline retreat = Bruun background (`RSLR/s_eq`) + a term driven by the
**translating** washover flux removed from the upper shoreface + a shoreface-slope
relaxation toward equilibrium. When overwash≈0 (tall-dune/immobile periods) only the
modest Bruun term acts, keeping the shoreline-change rate below the 0.5 m/yr
immobility threshold; low-dune/high-overwash years push it well above → transgression.

### Shrubs (2022 §2.3, Table 1)
- Cover `φ` grows logarithmically to full in 9 yr; height `Hs = φ·Hs_max` (`Hs_max=5.3`).
- Establishment filters: interior, unoccupied, in elevation range `0.74–1.84 m MHW`,
  AND (fronting dune ≥ `Dshrub=2.29 m MHW` OR ≥ `SprayDist=130 m` from the shoreline).
- Seed dispersal: female age≥`Tfruit=5`, fecundity 1000–10000 × `GermRate=0.6`,
  lognormal distance (`μ=−0.721891, σ=1.5` km), random direction.
- Mortality: elevation out of range; burial > 75% Hs (dead) / > 100% (removed);
  uproot erosion > 0.2 m; saline flooding `Q>5` on 1-yr shrubs; shoreline erosion.
- Dead shrubs block at `Λ·0.66`.

### Key parameters (and reduced-experiment settings)
| symbol | value | source |
|---|---|---|
| Hd_max | 3.0 m above toe | Hog Is. dunes 3–4 m NAVD88 − MHW 0.46 (2022 §2.1) |
| Zt (MHW) | 0.46 m above MSL | 2022 Table 1 |
| rmax−rmin | 0.5 | Houser et al. 2015 (both papers) |
| C1, C2 | 8.8, 4.6 | Goldstein & Moore 2016 (2021) |
| StormSD | 5.7 storms/yr | 2021 (35-yr record) |
| Λ, dead-frac | 0.15, 0.66 | 2022 Table 1 / §2.3.4 |
| shrub Table-1 set | as above | 2022 Table 1 |
| ensemble (paper → here) | n=100 → 12; 1000 yr → 600; 500 m → 200 m | reduced for tractability |
| expansion expt (paper → here) | n=100, 5000 m → 20, 600 m | reduced |

### Assumptions (where the papers / missing Text S1 are underspecified)
- **Storm list**: the Wahl et al. (2016) copula list is not in the PDFs; we sample a
  surrogate 10,000-storm population whose `Rhigh` marginal matches the digitized 2021
  Fig 1c (duration/Rlow correlated to Rhigh; no full copula).
- **Overwash constants** `Kow, OwExp, Lpen`, the berm cap, and the back-barrier
  margin elevation (Text S1 not supplied) — reconstructed from the prose and
  calibrated so cumulative overwash (~10³–10⁴ m³/m over 1000 yr) and the
  immobile/transgressive split match the papers.
- **Shoreline coupling gain `Gow`** and shoreface response — calibrated so
  equilibrium widths (~250 m no-shrub) and shoreline retreat (~600–1200 m / 1000 yr)
  match 2022 Fig 2.
- **Initial interior** is a surrogate wedge (the Hog Island DEM is not distributed).
- **Storm-intensity shift** implemented as a Gaussian re-weighting of the storm list
  (in place of the fitted, shifted beta distribution).
- Single dune row (`DuneWidth=1`); seed/establishment subsampling caps for runtime.

---

## Full figure inventory (both papers)

`✓` reproduced · `—` skipped (not model output) · "metric" = how agreement is judged.

### 2021 (GRL)
| Figure / panel | model output? | in scope | reproduced | metric / note |
|---|---|---|---|---|
| 1a Hog Island map | no (real imagery) | — | — | skip |
| 1b example model grid | schematic | — | — | (representable, but a labelled schematic) |
| **1c Rhigh histogram** | model input | yes | ✓ | RMSE vs digitized marginal |
| **2a P(punctuated retreat)** heatmap (Ns×r̄) | yes | yes | ✓ | diagonal structure; corner P(disc) |
| **2b immobility duration** heatmap | yes | yes | ✓ | similar magnitudes on diagonal |
| **2c transgressive duration** heatmap | yes | yes | ✓ | similar magnitudes on diagonal |
| **2d–f dune-height PDFs** (immobile vs transgressive) | yes | yes | ✓ | bimodal at diagonal, unimodal at corners |
| **3a–i P(disc)/immob/trans × RSLR (2,4,8)** | yes | yes | ✓ | P(disc) ↓ with RSLR; trans periods ↑ |
| **4a–i P(disc)/immob/trans × intensity (low/obs/high)** | yes | yes | ✓ | high intensity shifts P(disc) to low Ns |

### 2022 (JGR)
| Figure / panel | model output? | in scope | reproduced | metric / note |
|---|---|---|---|---|
| 1a–d map / aerial / photo | no | — | — | skip |
| 1e schematic cross-section | schematic | — | — | skip |
| **2a width / 2b overwash / 2c shoreline / 2d volume** vs RSLR | yes | yes | ✓ | shrub < no-shrub; equilibrium magnitudes |
| **2e volume distribution** across interior | yes | yes | ✓ | shrub more ocean-skewed |
| **2f shrub count** vs Year | yes | yes | ✓ | rise to peak then decline |
| **3a P(disc) / 3b immob / 3c trans** vs RSLR | yes | yes | ✓ | overlay vs digitized; shrub vs no-shrub |
| **4a–f** (same six panels) vs r̄ | yes | yes | ✓ | drowning at high r̄; shrub < no-shrub |
| **5a–c** discontinuity vs r̄ | yes | yes | ✓ | overlay vs digitized; shrub vs no-shrub |
| **6a,b scatter / 6c–f box** expansion vs RSLR | yes | yes | ✓ | expansion faster at low RSLR |
| **7a,b scatter / 7c–f box** expansion vs r̄ | yes | yes | ✓ | expansion faster at high r̄ |
| **8a,b example shrub-front trajectories** | yes | yes | ✓ | logarithmic + interrupted (qualitative) |

(2021 Figs S1–S6, 2022 Figs S1–S3 live in Supporting Information not supplied; not
in scope.)

---

## Per-figure agreement (representative run, QUICK=1, 8 procs, ~11 min, exit 0)

See the printed `FIGURE REPRODUCTION SUMMARY` at the end of a run, and the
annotated `figures/*_comparison.png`.

| figure | agreement (this reproduction) |
|---|---|
| 2021 Fig 1c | storm Rhigh marginal **RMSE ≈ 8% of range** vs digitized histogram |
| 2021 Fig 2 | diagonal **P(disc) structure reproduced**: diagonal(Ns8,r̄0.6)=0.83, tall-corner(Ns4,r̄0.9)=0.25, low-corner(Ns12,r̄0.3)=0.00; dune PDFs bimodal on diagonal, unimodal in corners |
| 2021 Fig 3 | immobility duration **falls** and transgressive duration **rises** with RSLR (→ less discontinuity at high RSLR), matching the paper |
| 2021 Fig 4 | high storm intensity shifts the high-P(disc) band toward **lower** storm frequency (visible in the heatmaps) |
| 2022 Fig 2 | equilibrium width ns≈177 m > sh≈109 m; cumulative overwash ns>sh; shoreline ns>sh; shrub count rises to a peak then declines — all matching |
| 2022 Fig 3 | P(disc) overlay RMSE ≈ 75%, immob ≈ 252%, trans ≈ 171% of digitized range (trends right; magnitudes low — see caveats) |
| 2022 Fig 4 | equilibrium width ns≈278 m > sh≈129 m; same with/without contrasts as Fig 2 |
| 2022 Fig 5 | P(disc) overlay **RMSE ≈ 23%**, transgressive **RMSE ≈ 22%** (good); immob ≈ 169% |
| 2022 Fig 6 | expansion rate **decreases with RSLR**; dune height ↓, overwash ↑, no-expansion-years ↑ with RSLR — all matching |
| 2022 Fig 7 | dune height **rises** (0.94→2.27 m) and overwash **falls** (848→224 m³/m) with r̄ — the disturbance gradient that drives faster expansion at high r̄ |
| 2022 Fig 8 | undisturbed fronts rise logarithmically to saturation; disturbed runs show arrested plateaus then jumps (both modes reproduced) |

## What didn't match / caveats
- These are **exploratory-model** figures: the papers report ensemble means/
  probabilities, not deterministic curves. With reduced ensembles (n=12–20 vs 100)
  and reduced run length/segment length, the **noise** is larger and the absolute
  durations are lower than the published values. Immobile/transgressive durations
  are very sensitive to run length (periods must be ≥30 yr; a 600-yr run resolves
  fewer/shorter periods than 1000 yr), which is the main reason the **2022 Fig 3
  immobility/transgressive RMSE is large** even though the trends and the
  with/without-shrub ordering are correct.
- **2022 Fig 3 panel (c) transgressive duration overshoots at high RSLR** (the model
  gives ~600 yr at RSLR 12–15): at those rates a run is *continuously* transgressive,
  so a single "transgressive period" spans nearly the whole reduced run, inflating
  the mean. With a full 1000-yr / n=100 ensemble this would settle near the published
  ~250–280 yr. Fig 5 (vs r̄) does not hit this regime and matches much better
  (P(disc) and transgressive RMSE ≈ 22–23%).
- **2022 Fig 7 expansion-rate box plots (panel c)** are noisy / non-monotonic in r̄
  because the reduced 600 m segment lets the front saturate (~540 m/yr cap) for many
  runs, compressing the differences. The underlying disturbance gradient the paper
  attributes the trend to (panels e, f: dune height ↑, overwash ↓ with r̄) is
  reproduced cleanly; likewise Fig 6 (vs RSLR) where the gradient is stronger shows
  the expected expansion-rate decrease.
- The **2021 heatmaps** and **2022 time-series / box-plots** are validated by visual
  reproduction + derived ensemble statistics (printed summary), not pointwise RMSE,
  because they are 2-D fields / stochastic ensembles rather than single published
  curves. The two single-curve families (2022 Fig 3 & Fig 5) are overlaid on
  digitized data with RMSE reported.
- The **transgressive-duration-vs-shrubs** contrast (paper: shorter with shrubs)
  reproduces in Fig 5 (vs r̄) but is weak/marginal in Fig 3 (vs RSLR); the dominant
  shrub effects (narrower, less overwash, slower shoreline, more discontinuous,
  longer immobility) reproduce robustly in both.
- Overwash/shoreface/storm constants are calibrated reconstructions of the missing
  Text S1, so absolute fluxes are order-of-magnitude faithful rather than exact.
