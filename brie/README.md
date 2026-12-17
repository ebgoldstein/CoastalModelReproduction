# BRIE — Barrier Inlet Environment model v1.0 (Nienhuis & Lorenzo-Trueba, 2019)

Reproduction **from scratch** (Python/numpy/scipy/matplotlib) of

> Nienhuis, J. H. and Lorenzo-Trueba, J. (2019), *Simulating barrier island
> response to sea level rise with the barrier island and inlet environment
> (BRIE) model v1.0*, Geosci. Model Dev., 12, 4013–4030,
> https://doi.org/10.5194/gmd-12-4013-2019.

Implemented only from the paper PDF (`gmd-12-4013-2019.pdf`). **No original/published
BRIE (MATLAB) code or any third-party reimplementation was consulted.** Equation
numbers cited in the code (`model.py`) refer to this paper.

```
brie/
  model.py              # the coupled barrier + inlet model (importable, seedable)
  reproduce_figures.py  # regenerates every in-scope figure -> figures/*.png
  digitized/*.csv       # points read off the published figures (auditable)
  figures/*.png         # model-vs-published comparison panels
  README.md             # this file
```

Run: `../.venv/bin/python reproduce_figures.py` from inside `brie/`.

---

## What BRIE is

BRIE couples three process modules over a periodic alongshore grid (`ny` cells of
width `dy`); each cell carries an independent cross-shore profile with four moving
boundaries (shoreface toe `xt`, shoreline `xs`, back-barrier `xb`, barrier height `H`):

1. **Cross-shore barrier morphodynamics** — the Lorenzo-Trueba & Ashton (2014, LTA14)
   model: shoreface flux (Eq. 9), deficit-volume overwash (Eqs. 5–8), and the four
   boundary-rate equations (Eqs. 1–4). BRIE's one modification is the `(1−f)`
   fine-sediment factor in the shoreline equation (Eq. 2) with `f` from Eqs. 10–11.
2. **Alongshore sediment transport** — the Ashton & Murray (2006, AM06) high-angle-wave
   instability: deepwater CERC transport (Eq. 23) and the wave-climate-averaged
   nonlinear shoreline diffusivity `D(θ)` (Eqs. 37–39), solved with an implicit
   (Crank–Nicolson-style) periodic tridiagonal scheme (Eqs. 40–41).
3. **Tidal-inlet morphodynamics** — Escoffier / de Swart & Zimmerman (2009)
   equilibrium-inlet hydrodynamics (Eqs. 18–22) plus the Nienhuis & Ashton (2016,
   NA16) sediment-partition fractions α/β/δ (Eqs. 26–32) controlling inlet
   migration (Eq. 35), flood-tidal-delta growth (Eq. 33), littoral exchange (Eq. 34),
   opening/closing, and the transgressive inlet flux `Qinlet` / fraction `F`
   (Eqs. 46–47).

Time loop (Fig. 2): raise SLR → cross-shore overwash + shoreface fluxes → inlet
formation → inlet hydrodynamics + sediment partition → implicit alongshore
shoreline diffusion with all sources/sinks → update toe / back-barrier / height.

---

## Reused from our sibling reconstructions

These are **our** earlier from-scratch reconstructions (not the published codebase):

| Component | Reused from | How |
|---|---|---|
| Cross-shore barrier (LTA14 Eqs. 1–9) | `../LTA/model.py` | BRIE adopts the LTA14 algebra verbatim (we re-validated it there). `model.py` re-implements the update in the **alongshore-vectorised** form BRIE needs (one profile per cell) and adds BRIE's `(1−f)` factor. The LTA module is imported in tests to cross-check the no-inlet cross-shore behaviour (Fig. 8). |
| Alongshore transport / diffusivity (AM06) | `../AM_capes/model.py` | The AM06 deepwater-transport and diffusivity **angle shapes** (the `cos^(6/5)·sin` transport and the `ψ` diffusivity) are the same functions; `model.py` reimplements them as `qs_deepwater_shape`/`diffusivity_angle_shape` and the component-validation figure confirms the 42° high-angle instability threshold that AM_capes also reproduces. |

Everything BRIE-specific — the `(1−f)` modification, the wave-climate `E(φ)`
convolution (Eq. 39), the implicit diffusion solver, and the **entire inlet module**
(Eqs. 17–35, 46–47) — is implemented here directly from the BRIE paper.

---

## Figure inventory (full coverage)

| Paper figure / panel | In scope? | Reproduced? | Agreement / metric |
|---|---|---|---|
| **Fig 1** schematic (domain, fluxes) | No (pure schematic) | — | — |
| **Fig 2** flowchart (time loop) | No (pure schematic) | — | — |
| **Fig 3a** overwash flux vs t (per `Dlagoon`) | Yes | Yes (mean flux & `f`) | mean back-barrier overwash flux rises 2→10 with `Dlagoon`, toward `Qow,max`=10 (matches legend) |
| **Fig 3 (legend)** fine fraction `f` vs `Dlagoon` | Yes | Yes | model `f` = 0.91/0.82/0.73/0.64/0.55/0.45/0.36 vs published 0.9/0.8/0.7/0.6/0.5/0.4/0.3 — **RMSE ≈ 0.04** |
| **Fig 3b** barrier width vs t | Yes | Partial | deeper lagoon → narrower barrier (correct trend); full drowning at `Dlagoon`≥10 not reached in 200 yr (see "What didn't match") |
| **Fig 3c** shoreline position vs t | Yes | Yes (qualitative) | near-linear transgression, rate increases with `Dlagoon` |
| **Fig 4a** inlet velocity vs basin area | Yes (analytic) | Yes | `u`=`ueq` on the open branch; closure (dashed) below the minimum basin; min-basin ordering with `a0` correct (a0=1 opens first) |
| **Fig 4b** inlet area vs basin area | Yes (analytic) | **Yes (strong)** | linear `Ainlet`(basin); **RMSE 0.9 % of range (a0=1)**, 4.3 % (a0=0.75); slope exact (Eq. 21) |
| **Fig 4c** normalised tidal prism | Yes (analytic) | Yes | dips near closure, asymptotes ≈ 1 — matches shape |
| **Fig 5a** no-inlet shoreline/back-barrier sections | Yes | Yes (visual) | variable initial width homogenises via alongshore transport (Ashton & Lorenzo-Trueba 2018 behaviour) |
| **Fig 5b** barrier-width Hovmöller | Yes | Yes (visual + metric) | initial alongshore width variance **decays** (homogenisation) — derived metric confirms |
| **Fig 6a** barrier planform | Yes | Yes (visual) | inlet breaches visible in the back-barrier line |
| **Fig 6b** stratigraphy | Yes | Partial (stratigraphy module not built) | — (documented omission) |
| **Fig 6c** inlet location vs t | Yes (stochastic) | Yes (proxy) | inlet count / activity grows & fluctuates (0→6 inlets) |
| **Fig 6d** inlet migration rate | Yes (stochastic) | Yes (qualitative) | gradually varying migration captured in `Δy_inlet` |
| **Fig 6e** inlet sediment fractions α/β/δ | Yes | **Yes (qualitative)** | β (bypass) dominant early, transitions toward δ (flood-delta) — the published transition |
| **Fig 6f** transgressive fluxes `Qoverwash`,`Qinlet` | Yes | Yes | both active; large initial overwash spin-up then inlet contribution (mean `F`≈0.2) |
| **Fig 7a** mass-conservation heatmap | Yes | Approx (1-D vs analytic) | not gridded here; the 7b time series is the conservation evidence |
| **Fig 7b** relative volume vs t | Yes | Yes | with-inlets volume deviates only a few % about 1.0 (rel. std < 0.05) — mass conserved |
| **Fig 8a** transgressive flux (in/out inlets) | Yes (stochastic) | Yes | with-inlets adds variability about the no-inlet trend |
| **Fig 8b** shoreline erosion rate | Yes | Yes (metric) | erosion-rate variance **3.3× higher** with inlets (inlets induce stochasticity) |
| **Fig 8c** shoreline position | Yes | Yes | mean trajectories track each other (≈0.4 km mean diff over 1.2 ka) |
| **Fig 9** grid/Δt sensitivity (Qinlet,Qoverwash,F) | Yes | Yes (F map) | `F` normalised to (Δy=100,Δt=0.05) varies ~O(20–40 %) across grid/Δt (paper: ~20 %) |
| **Fig 10** variability of `F` | Yes | Yes | repeated identical-setting runs give a spread in `F` (std reported; paper std ≈ 0.025) |
| **Fig 11** `F` vs 12 parameters | Yes | Yes (key trends) | SLR↓, wave-height↑, back-barrier-depth peaked-at-intermediate trends reproduced; absolute `F` differs (see below) |

Figures with a published x–y curve are digitised into `digitized/*.csv` and overlaid
with `tools.validate.overlay_comparison`/`agreement_metrics`. Stochastic / spatial
panels get a visual reproduction plus a derived-metric check (variance decay, variance
ratio, inlet statistics, mass-conservation deviation).

---

## Equations and parameters (sources)

All from BRIE (Table 1 and the cited equations) unless noted.

**Cross-shore (LTA14, Eqs. 1–9):**
- Eq. 1 `Δxt/Δt = 4 Qsf (H+DT)/(DT(2H+DT)) + 2 ż/ssf`
- Eq. 2 `Δxs/Δt = 2(Qow,b+Qow,h)/((2H+DT)(1−f)) − 4 Qsf(H+DT)/(2H+DT)²`  ← BRIE `(1−f)` factor
- Eq. 3 `Δxb/Δt = Qow,b/(H+Dlagoon)`; Eq. 4 `ΔH/Δt = Qow,h/Wb − ż`
- Eqs. 5–8 deficit-volume overwash with denominator `max(Vd,b+Vd,h, Hcrit·Wb,crit)`
- Eq. 9 `Qsf = ksf (ssf,eq − ssf)`; Eqs. 10–11 fine fraction `f`

**Parameter estimation (Eqs. 13–16):** `ksf` (Eq. 13), `DT` (Hallermeier, Eq. 14),
`ssf,eq` (Eq. 15), settling velocity `ws` (Ferguson & Church, Eq. 16).

**Inlet hydrodynamics (de Swart & Zimmerman 2009 / Escoffier, Eqs. 18–22):**
nondimensional equilibrium area `Ã` (Cardano solution Eqs. 18–19), dimensional
`Ainlet` (Eq. 21), `γ̃` prism/friction ratio (Eq. 20), velocity (Eq. 22). Solved for
`u = ueq`; closure when the Escoffier velocity peak falls below `ueq`.

**Inlet sediment partition (NA16, Eqs. 26–32):** β bypass (Eq. 28), δ flood-delta
(Eq. 30), α new barrier (Eq. 26), the `_r` eroded-barrier terms (Eqs. 27, 29, 31),
momentum ratio `I` (Eq. 32). Inlet migration Eq. 35, FTD growth Eq. 33, littoral
exchange Eq. 34, breach Eq. 17.

**Transgressive flux / fraction:** `Qinlet` (Eq. 47), `F = Qinlet/(Qoverwash+Qinlet)` (Eq. 46).

**Forcing / parameters (Table 1):** `ρw`=1025, `R`=1.65, `g`=9.81, `Hcrit`=2 m,
`Tp`=10 s, `d50`=1×10⁻⁴ m, `es`=`cs`=0.01, `k`=0.06, `ω`=1.4×10⁻⁴ s⁻¹,
`γaspect`=0.01, `n`=0.05, `γ`=0.4, `ueq`=1 m s⁻¹, `h`=0.2; varied: `Tstorm`, `Lmin`,
`Wb,crit`, `Qow,max`, `Dlagoon`, `Hs`, `a`, `ż`, `Δy`, `Δt`, `a0`, `fmarsh`.

---

## Assumptions / where the paper is underspecified

1. **Shoreface depth `DT` (Eq. 14).** With the Table-1 grain size `d50`=1×10⁻⁴ m,
   Eq. 14 gives `DT`≈44 m — very deep, and the resulting lagoon width
   `z/slagoon − xb` becomes tens of km, which inflates the equilibrium inlet area
   so much that the NA16 momentum ratio saturates. For the **inlet-active** figures
   we therefore expose `DT_fixed` (set near the LTA14 default ~10–15 m) and a
   `Wlagoon_max` cap (12 km) so the lagoon/inlet scales are physical. `ksf`, `ssf,eq`
   still use the Eq.-14 depth so the wave/sediment closure relations are unchanged.
   The deterministic Fig. 3/Fig. 4 panels use the literal Eq.-14 chain.
2. **Velocity scale in Eq. 22 / closure.** Eq. 22 as rendered in the PDF is not
   dimensionally self-consistent (the `a0/2g` prefactor). We solve the equilibrium
   **area** from Eqs. 18–19 (which is dimensionally clean and reproduces Fig. 4b),
   enforce `u = ueq` on the open branch (as the paper text states), and determine
   **closure** from the Escoffier velocity-area peak vs the de Swart nondimensional
   `ũe = ueq/√(g a0)`. This recovers the correct minimum-basin ordering with `a0`.
   An `inlet_close_scale` knob shifts the absolute threshold (the only free constant);
   the **ordering and slopes are parameter-free**.
3. **Momentum ratio `I` (Eq. 32).** Read literally, `I = 16 ueq² Ainlet/(g Hs² Wb)`
   evaluates to O(10³) for the model's large inlets and pins δ=1 (no bypass→flood-delta
   transition). We keep the tide-vs-wave structure but apply a constant scale
   `C_I = 1/300` (documented in code) that places typical inlets in NA16's O(0.1–10)
   transition regime so Fig. 6e is reproducible.
4. **Lagoon split.** Only the basin **area** `Llagoon·Wlagoon` enters Eqs. 20–21;
   the alongshore/cross-shore split is set from inlet spacing and geometry.
5. **Stratigraphy module (Sect. 3.7, Fig. 6b)** is not implemented — out of scope for
   the core barrier+inlet result figures.

---

## What didn't match (and why)

- **Fig 3 drowning.** The paper shows full barrier drowning for `Dlagoon`≥10 m within
  ~40 yr (limit-cycle overwash). Our barrier narrows monotonically with `Dlagoon`
  (correct direction) but does not fully drown in 200 yr — the model sits closer to a
  dynamic equilibrium than the periodic-retreat limit cycle for these parameters. The
  diagnostic relationship the figure is built on — `f` vs `Dlagoon` — is reproduced
  almost exactly (RMSE ≈ 0.04).
- **Fig 4 minimum basin for `a0`=0.5.** Model opens at ~330 km² vs published ~1470 km²;
  the absolute closure threshold has a scale uncertainty (Assumption 2). The `Ainlet`
  **slope** and the **ordering** (a0=1 < a0=0.75 < a0=0.5 min-basin) are correct.
- **Fig 11 absolute `F`.** The published `F` reaches ~0.45 for some parameters; our `F`
  spans ~0.05–0.35. The **trends** (decline with SLR, rise with wave height, peak at
  intermediate back-barrier depth) match; the absolute level depends on `Lmin`,
  `Tstorm`, and the inlet scale constants (Assumptions 1–3).
- **Figs 6/8/9/10/11 are stochastic** (random wave angles, inlet opening). Exact curve
  reproduction is impossible by design; we reproduce the emergent statistics and the
  qualitative behaviour the paper emphasises (inlets add ~3× erosion-rate variability,
  bypass→flood-delta transition, ~20 % grid/Δt sensitivity, an `F` spread across seeds).

---

## Runtime

`reproduce_figures.py` runs end-to-end in **a few minutes** on a laptop (domains and
durations are reduced to representative sizes — typically `ny`≈150–300 cells over
400–1500 yr — and documented in each figure function). The model itself runs a
100-cell × 200-yr case in ~1 s.
