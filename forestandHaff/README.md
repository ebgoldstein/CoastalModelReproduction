# Forrest & Haff (1992) — Wind-Ripple Stratigraphy: from-scratch reproduction

Reimplementation of the cellular saltation–reptation wind-ripple model of

> S. B. Forrest and P. K. Haff, **"Mechanics of Wind Ripple Stratigraphy,"**
> *Science* **255** (5049), 1240–1243 (6 March 1992).

Built **only** from the prose description in the paper PDF (`Forrest and Haff 1992.pdf`).
The paper contains **no equations** — the model is described qualitatively as a
"physically based cellular automaton" that tracks sand grain by grain — so every
rule below is my translation of the text into a concrete, seedable algorithm. No
original or third-party model code was consulted.

```
forestandHaff/
├── model.py               # the cellular model (importable, seedable)
├── reproduce_figures.py   # regenerates every model figure -> figures/*.png
├── digitized/             # quantities read off the paper (CSV + JSON)
├── figures/               # comparison outputs + summary_metrics.json
└── README.md
```

Run:
```bash
cd forestandHaff
../.venv/bin/python reproduce_figures.py      # ~160 s, writes figures/ + summary_metrics.json
../.venv/bin/python model.py                  # quick self-test / demo
```

---

## 1. Model rules implemented

The model is a **2-D vertical cross-section** (downwind `x`, height `z`). The bed
is an integer array of column heights `h[x]` (units = grain cells; one cell = one
grain diameter). `x` is **periodic**. Wind and ripple migration are to the right
(`+x`), as in the paper figures.

One model time step = **one saltation impact**:

1. **Impact shadowing** (`shadow_mask`). Saltating grains arrive from the left at
   a low angle (paper: **11.5°**). A column is in the *impact shadow* of an upwind
   crest if the straight 11.5° impact ray cleared by that crest passes above it.
   Computed with a single downwind sweep that decays a "ray ceiling" by
   `tan(11.5°)` per cell and resets at each crest the ray clears (two periods, so
   wrap-around shadow is captured). Shadowed (lee) columns receive no impacts —
   this is the paper's "impact shadow zones."

2. **Impact-site selection** (`_choose_impact_site`). Only illuminated columns can
   be struck. Among them the site is chosen with probability proportional to the
   **projected flux on the local slope**, `sin(α+β)/sin(α)` clipped at 0, where
   `α` = 11.5° impact angle and `β` = local surface inclination (positive on
   upwind/stoss faces). This realises the paper's central instability —
   *"Surface areas sloping upwind then tend to be impacted more frequently than
   horizontal or downwind-oriented surfaces"* — and the bounded form keeps tall
   crests from receiving runaway flux, so the ripple train **saturates** instead
   of collapsing to a single bedform.

3. **Splash / reptation** (the splash function). The impact ejects `n` low-energy
   **reptating** grains, `n ~ Poisson(n̄)` with **n̄ = 4.4** (paper, Fig. 1). Each
   reptating grain is removed from the impact column and hops a short distance
   downwind, `a` cells, then is re-deposited. Hop length is drawn from a capped
   exponential (mean `reptation_mean`, max `reptation_max`), matching the paper's
   *"a few to as many as a few hundred grain diameters."* Grains landing on a
   shadowed lee slope come to rest there (the paper's lower-reentrainment trap).

4. **Deposition / climb.** A fraction `deposit_prob` of impacts also **adds the
   saltator to the bed** (it hops downwind like an ejectum and is buried),
   producing net accumulation — the paper: *"impacting grains were deposited by
   adding them to the distribution of ejected particles."* `deposit_prob` is the
   single knob that sets the **angle of climb** (subcritical → supercritical).

5. **Avalanche to the angle of repose** (`_avalanche`). After every modified
   column, any neighbour height difference exceeding the repose step
   (`round(tan(34°)) = 1` cell, paper: **repose 34°**) topples downslope until
   stable, by a local relaxation seeded at the touched columns.

6. **Wind reversal** (`wind = ±1`). Transport is coded for rightward wind; for
   `wind = -1` the bed is mirrored, the rightward step is run, and it is mirrored
   back, giving leftward transport with the same code — used for the cyclic
   cross-bedding experiment (Fig. 2B).

**Initial condition:** flat bed of height `h0` with ±`init_noise` cell white noise
(paper: *"an initially flat bed"*).

**Stratigraphy** (`stratigraphy_grid`). Every `stain_interval` impacts the current
surface profile is recorded as a "stained" snapshot (paper: *"we periodically
stained the uppermost grain layer of the instantaneous surface"*). The preserved
record is reconstructed exactly, **with erosional truncations**: a cell `(x,z)` is
dated to the earliest stain epoch `k` for which the running minimum of all later
surfaces stays above `z` (i.e. `z` is buried from `k` on and never re-exposed).
This yields true climbing-ripple laminae and erosion surfaces.

**Measurement helpers:** `wavelength()` (autocorrelation first peak),
`wavelength_fft()` (spectral peak), `n_crests()` (robust zero-up-crossing count of
the smoothed surface) and `wavelength_crests()` (= L / crests, the primary
coarsening measure — monotone under merging), `amplitude()` (= 2σ of the surface),
`migration_rate()` (cross-correlation lag between two surfaces; >0 = downwind).

---

## 2. Parameters and their sources

| Parameter | Value | Source in paper |
|---|---|---|
| Impact angle α | **11.5°** | Fig. 1 caption; text p. 1241 |
| Impact speed | 3 m s⁻¹ | text p. 1241 (used to set the splash rule; not needed in the cellular step) |
| Angle of repose | **34°** | Fig. 1 caption |
| Mean ejecta per impact n̄ | **4.4** (Fig. 1); **2.4** (Fig. 3 supercritical) | text p. 1242 |
| Ejecta-number sensitivity range | 1.2 – 5.4 | text p. 1242 |
| Mean ejecta angle | 64° (40–130°) | text p. 1242 (informs the splash rule) |
| Mean ejection velocity | 0.35 m s⁻¹ (0.30–1.5) | text p. 1242 |
| Grain diameter d | 0.02–0.04 cm (splash sand 0.23 mm) | text p. 1241 |
| Fig. 1 amplitude | **2.3 cm** | text p. 1242 |
| Natural ripple wavelength / amplitude | 7–14 cm / 0.5–1.0 cm | text p. 1241 |
| Fig. 1 panel increments | A 100, B 130, C 160, D 180 saltation impacts | Fig. 1 caption |

These are stored in `digitized/paper_facts.json`. The Fig. 1 ripple-count
coarsening trend read off the four panels is in
`digitized/fig1_ripple_count.csv`.

Cell→cm conversion uses `GRAIN_CM = 0.023` cm/cell (mid fine-sand / the 0.23 mm
splash sand), used only for reporting.

---

## 3. Figures reproduced and agreement

The paper has **three model figures** (Figs. 1–3); all are qualitative
topography/stratigraphy panels (no quantitative line plots). I reproduce all
three plus the coarsening/migration behaviour the text describes. Metrics are in
`figures/summary_metrics.json`.

### Fig. 1 — `figures/fig1_comparison.png` (+ `fig1_coarsening_comparison.png`)
Spontaneous ripple emergence on a flat bed, coarsening by merger, and
**subcritical climbing** stratigraphy (`deposit_prob = 0.12`). Four stages mapped
to the paper's panels A–D.

| stage | impacts | crests | λ (cells / cm) | amp (cells / cm) |
|---|---|---|---|---|
| A nascent | 4000 | 7 | 71 / 1.64 | 5.4 / 0.12 |
| B growing/merging | 9000 | 5 | 100 / 2.30 | 8.3 / 0.19 |
| C well-developed | 18000 | 4 | 125 / 2.88 | 13.3 / 0.31 |
| D mature + merger | 34000 | 3 | 167 / 3.83 | 18.1 / 0.42 |

Reproduces: spontaneous emergence from noise, coarsening (crests 7→3,
wavelength ~71→167 cells), thickening climbing-lamina set, lee laminae preserved
and **truncated on the stoss side** (subcritical), and a late merger. The
coarsening overlay vs the digitized panel trend gives **RMSE ≈ 0.63 crests
(~42 % of the small 1.5-crest range)** after domain-scaling the model's larger
frame to the paper's 2-crest mature state. Match is on the *trend* (monotone
decrease to a stable train), which is the figure's quantitative content.

### Fig. 2 — `figures/fig2_comparison.png`
- **2A — deposition hiatus.** Climb → `deposit_prob = 0` (ripples still migrate)
  → climb again. Produces a **plane erosion surface truncating climbing laminae**,
  with a new climbing set above it — exactly the paper's description. Hiatus
  spanned stain epochs 66–106.
- **2B — wind reversal.** `wind` flipped +1→−1 mid-run. Migration **reverses
  sign** (measured **+18 cells before, −13 cells after** per 2000 impacts →
  `migration_reversed = True`), producing **cyclic cross-bedding** with laminae
  dipping in opposite directions — the paper's Fig. 2B.

### Fig. 3 — `figures/fig3_comparison.png`
**Supercritical climbing** (`deposit_prob = 0.85`, n̄ = 2.4). The climb angle
exceeds the stoss slope so **both stoss and lee laminae are preserved** in a
continuous, untruncated climbing set. Quantified by
`climb_continuous_fraction = 0.865` (fraction of columns whose preserved laminae
span >½ the deposition history) — vs subcritical where troughs scour to the base.
Amplitude 26.7 cells, λ ≈ 133 cells, 3 crests.

### Coarsening & migration — `figures/coarsening_migration_comparison.png`
Emergent behaviour the paper states in words ("formed, merged, grew at an ever
decreasing rate … moved downwind … smaller bedforms translated faster"),
quantified over 5 seeds:
- **Wavelength grows then saturates**: 34 → 183 cells (`wavelength_saturates = True`).
- **Amplitude grows** monotonically: 2.5 → ~19 cells.
- **Downwind migration, slowing with size**: +0.0087 → +0.0055 cells/impact, all
  positive (`migration_positive_downwind = True`) — larger ripples migrate slower,
  as the paper states.

**Runtime:** full `reproduce_figures.py` ≈ **160 s** on this machine (pure
Python/NumPy, single thread; the per-impact loop and per-column avalanche
relaxation dominate).

---

## 4. Assumptions where the paper is underspecified

The paper gives the physics but not the numerical scheme, so I made explicit,
documented choices:

- **Reptation-hop distribution.** Paper says "a few to a few hundred grain
  diameters"; I use a capped exponential (`reptation_mean = 5`, `reptation_max =
  40` cells). The ripple wavelength scales with this hop length (the standard
  Anderson 1987 result), so it sets the absolute scale of cells↔cm.
- **Impact-flux weighting.** The paper says upwind slopes are hit more often but
  gives no formula; I use the geometric projection `sin(α+β)/sin(α)`. Its bounded
  form is what makes the train saturate at a stable crest spacing (the paper's
  "constant number of ripples per unit length").
- **Climb control.** Net deposition is implemented as a probability
  `deposit_prob` that the saltator is buried. This is the single knob spanning
  subcritical (Fig. 1) → critical → supercritical (Fig. 3), matching the paper's
  statement that climb style depends on deposition rate vs ripple speed.
- **Panel-time mapping.** The paper's "100–180 saltation impacts" cannot be
  literal single-grain impacts (far too few to build 2.3 cm bedforms); they are
  coarse increments. I map panels A–D to model impact counts (4 k–34 k) that
  reproduce the same coarsening *stages* and report the mapping, rather than
  forcing a literal count.
- **Single impact angle / speed.** Per the paper, impacting grains are given
  identical velocity and angle to limit simulation size; the splash variability
  lives in the ejecta. I follow this (fixed 11.5° shadow geometry).
- **GRAIN_CM = 0.023.** Chosen within the paper's 0.02–0.04 cm grain range; used
  only to print cm values.

---

## 5. What did not match / limitations

- **Absolute amplitude is in arbitrary cells, not 2.3 cm.** The cell↔cm scaling is
  tied to the (underspecified) reptation-hop length, so I match ripple *geometry,
  asymmetry, coarsening, migration and stratigraphic style* rather than the exact
  2.3 cm figure. Reported cm values use `GRAIN_CM` and land in the right
  order of magnitude (sub-cm to ~1 cm) but are not a calibrated match.
- **Terminal coarsening to one ripple in small domains.** With a small `L`, the
  train eventually merges to a single bedform (finite-size effect); a large
  domain (`L = 500`) delays this and shows the stable multi-ripple train the
  paper describes. The migration metric aliases once λ approaches `L`, so
  migration is measured over short intervals before terminal coarsening.
- **Ripple symmetry.** My ripples are fairly symmetric; the paper explicitly notes
  the same ("more symmetrical than natural ripples in fine sand") and that
  slope-dependent resting was needed to get realistic asymmetry — a refinement I
  did not add (it is a documented paper sensitivity, not a discrepancy).
- **Quantitative figure agreement is necessarily coarse**, because the paper
  publishes only photographs of simulated cross-sections with no plotted data.
  Agreement is therefore reported as derived metrics (crest count / wavelength /
  amplitude / migration sign / climb continuity) and visual side-by-sides, not
  pointwise curve RMSE — except the Fig. 1 ripple-count coarsening trend, which is
  digitized and overlaid.
```
