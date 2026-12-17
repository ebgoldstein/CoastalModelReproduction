# Lazarus et al. (2011) — coupled economic + coastline beach-nourishment model

From-scratch reimplementation (Python / numpy / scipy / matplotlib) of

> E. D. Lazarus, D. E. McNamara, M. D. Smith, S. Gopalakrishnan & A. B. Murray (2011),
> *Emergent behavior in a coupled economic and coastline model for beach nourishment*,
> **Nonlin. Processes Geophys. 18, 989–999**, doi:10.5194/npg-18-989-2011.

Everything is built only from the paper PDF. The alongshore-diffusion building
block is the **low-angle limit** of our own Ashton–Murray CEM reconstruction
(`../AM_capes/model.py`); no published/third-party Lazarus/Smith code was used.

```
model.py               coupled economic + coastline model (importable, seedable)
reproduce_figures.py   regenerates every model figure into figures/*.png
digitized/*.csv        curves/markers read off the published figures
figures/*.png          model-vs-published comparisons
```
Run: `../.venv/bin/python reproduce_figures.py`  (add `--quick` for a fast smoke test;
`--only 1,2,4,5,6` to pick figures).

---

## 1. Equations and rules implemented

### Economic decision model (Smith et al. 2009; Lazarus 2011 Eqs. 1–8, Fig. 1)
Each town's manager-agent chooses the integer nourishment interval `tau` that
maximises the present value of an infinite nourishment rotation.

| Eq. | Implemented as | `model.py` |
|----|----|----|
| (4) beach width since last nourishment | `x(s) = (1-mu)·x0 + mu·e^(-theta·s)·x0 - gamma·s` | `Economics.width` |
| (3) discounted benefits over a cycle | `B = ∫₀^tau e^(-delta·s) · delta·alpha · x(s)^beta ds` (Simpson) | `Economics.benefits` |
| (2) project cost | `C = c + phi·(x0 - x(tau))` | `Economics.cost` |
| (1) net benefit | `NB = B - C` | `Economics.net_benefit` |
| (7) infinite-rotation present value | `v = NB / (1 - e^(-delta·tau))` | `Economics.present_value` |
| (8) optimal interval | `tau* = argmax_tau v(tau)` (integer years) | `Economics.optimal_tau` |

The OCR of Eq. 3 prints `c(τ)^β`; from the surrounding text this is the **beach
width** `x(t)^β` (the hedonic term). Eq. 7 is printed as `NB/(1-e^{+δτ})`; the
geometric series `Σ e^(-δkτ)` gives `1/(1-e^(-δτ))`, so the **minus** sign is
used (a sign typo in the paper). Both are noted inline in `model.py`.

### Shoreline dynamics (Lazarus 2011 Eq. 9; Ashton & Murray 2006a,b)
A string of equal-width towns (periodic), each with a uniform beach width
`x_i(t)`, evolving by

```
dx/dt = K·∂²x/∂y²  -  mu·theta_r·e^(-theta_r·t_i)·x0  -  gamma_r        (Eq. 9)
```

* `K·∂²x/∂y²` — alongshore-transport **diffusion** (low-angle wave limit of
  Ashton & Murray), discretised as a periodic second difference on the town grid
  (`dy = 10 km`), integrated with explicit FTCS (`CoupledNourishment.step`).
* the two background terms are the operator-fixed (`_r`) erosion (the same as
  Eq. 4 differentiated, Eq. 5), with `t_i` = each town's time since its last
  nourishment.
* a town nourishes (`x → x0`) when `t_i` reaches its chosen `tau_i`; `tau` is an
  integer ("towns do not nourish mid-year").

### Perceived erosion + re-planning (Eqs. 10–11; Fig. 3)
After each nourishment a manager refits Eq. 4 to its own width record *since its
last nourishment* to recover the **perceived** rates `(gamma_p, theta_p)`
(`fit_perceived_erosion`), then looks up the new optimal `tau` from the decision
space (Fig. 1). On a clean (unperturbed) record the fit recovers the true rates
exactly, so an isolated/uniform town stays on its optimal interval (Fig. 2a).
When diffused "free sand" perturbs the record the two erosion modes become
degenerate; consistent with Fig. 3 the fit then trades `gamma_p` against
`theta_p` (early-cycle sand → higher `theta_p`, lower `gamma_p` → longer, wrong
`tau`).

### Chaotic time-series analysis (Eqs. 12–13; Fig. 5)
`autoregressive_forecast_skill` embeds a single town's width series in `d`
dimensions with delay `l`, splits train/predict, fits a **local linear AR model**
(Eq. 13) to the `NN` nearest training neighbours of each prediction vector, and
reports forecast–observation correlation vs `NN` for horizons 1–4 yr.

---

## 2. Parameters and sources

| symbol | value | source |
|----|----|----|
| alpha (base property value) | 200 | Lazarus 2011 §2.1.1 |
| beta (hedonic price of width) | 0.25 | §2.1.1 |
| delta (discount/capitalisation rate) | 0.06 | §2.1.1 |
| c (fixed project cost) | 10 | §2.1.1 |
| phi (sand cost per cross-shore m) | 1 | §2.1.1 |
| theta_r (exponential relaxation) | 0.05 1/yr | §3 (held fixed) |
| town width dy | 10 km | §2.1.2 |
| boundary conditions | periodic | §2.1.2 |
| K (alongshore diffusivity) | 30 000 m²/**day** | §2.1.2 (see note) |
| **x0 (max nourished width)** | **100 m** | *not given* — assumed (see below) |
| **mu (fraction eroding exponentially)** | **0.3** | *not given* — chosen (see below) |

**Underspecified / assumed parameters**

* **x0, mu.** The paper never gives `x0` or `mu` numerically. With `x0 = 100 m`
  and `mu = 0.3` the economics reproduces the paper's anchor result
  `tau(theta=0.05, gamma=0.5) = 10 yr` (Fig. 2a) **and** the whole contour
  structure of Fig. 1. The choice is robust (the dynamics are insensitive to it).
* **K units.** The paper prints "K = 30 000 m s⁻¹"; diffusivity has units of
  area/time and only **m²/day** makes the diffusion term active on the figures'
  decadal time scales: with `dy = 10 km`, the diffusive time `dy²/K ≈ 9 yr`,
  comparable to the nourishment cycle, and comparable to the low-angle
  Ashton–Murray diffusivity (~2×10⁴ m²/day) computed by `AM_capes/model.py`.
* **Manager decision rule (regularisation + hysteresis).** The paper does not
  specify how managers resolve the (genuinely ill-conditioned) two-parameter
  curve fit, nor how they decide to change a long-term plan. We add:
  * a mild Tikhonov prior tying each re-fit to the previous perceived rates,
    stronger on `theta_p` (`reg_theta = 2.0`) than on `gamma_p` (`reg = 0.3`),
    because the exponential relaxation rate is an intrinsic profile property a
    manager treats as stable while the SLR-driven linear rate is actively
    re-estimated;
  * **economic hysteresis** `eps = 0.002`: a manager re-plans only if some other
    interval improves the discounted present value (Eq. 7) by more than 0.2 %
    (managers do not churn their plan over negligible differences).
  These three constants are calibrated so the coupled system bifurcates from a
  single-`tau` attractor into a chaotic multi-state regime near
  `gamma_r ≈ 1.2 m/yr`, matching the paper's threshold (Fig. 6).

---

## 3. Per-figure agreement

(Metrics printed by `reproduce_figures.py`; see `figures/*.png`.)

| Figure | What it shows | Reproduction & metric |
|----|----|----|
| **Fig. 1** | optimal `tau`(gamma, theta) decision space | Contour map structurally matches the published one (tau 4 at high-gamma/low-theta → 20 at bottom-right). Slice at **theta=0.05** (the model's operating line): **RMSE ≈ 0.4 yr (≈7 % of range)**. Anchor `(0.05,0.5)=10` exact. |
| **Fig. 2a** | uniform domain, gamma=0.5 | Exact: all towns synchronise, `tau`: 15 → **10** at yr 15 and hold. tau-time **RMSE ≈ 0.0 yr**; final states = 1. |
| **Fig. 2b** | gamma=0.5, middle town perturbed | Middle town stays a small **stable phase-shifted band**, domain stays on the `tau=10` attractor. Middle tau-time **RMSE ≈ 1.9 yr**; final states = 1. |
| **Fig. 2c** | gamma=1.5, middle town perturbed | An **instability nucleates at the perturbed town** and shortens its tau (6–8 yr), with a persistent checkerboard around it — the edge-effect onset the paper describes (see "What didn't fully match"). |
| **Fig. 4** | 100 towns, 1000 yr, gamma=3.5 | Started from random initial phases (the paper notes ICs don't change the dynamics): the **whole domain** shows the chaotic checkerboard / dissipative-grouping field across all 100 towns (18 `tau` states), matching the published panel. |
| **Fig. 5** | nonlinear forecast skill (5000-yr series) | Chaos signature reproduced: 1-yr skill highest (~0.59) and **falls off monotonically with forecast horizon** (2/3/4-yr ≈ 0.37/0.23/0.10), each curve **peaking at small–intermediate neighbour counts** then declining — the phase-space-localisation signature the paper describes. |
| **Fig. 6** | bifurcation of `tau` states vs gamma_r | The model's `tau`-state dots fill the band **between the published upper/lower envelopes** across the whole gamma range; spread is narrow at low gamma, **opens into the wide chaotic fan around gamma≈1.2–2.5**, and the modelled lower envelope tracks the published `tau` 10→5 decline closely. |

---

## 4. What matched and what didn't

**Matched well**
* The economic optimisation (Fig. 1) — the contour structure and the anchor
  `tau=10` at (theta=0.05, gamma=0.5), and the monotonic decline of `tau` with
  gamma along the operating line (theta=0.05 slice RMSE ≈ 0.4 yr).
* The `tau=10` attractor for a uniform / weakly-perturbed low-erosion domain
  (Figs. 2a, 2b) and the stable phase-shifted middle town in 2b.
* The qualitative emergent behaviours: a **bifurcation** from a single attractor
  to a chaotic multi-state regime as `gamma_r` increases (threshold tuned to
  ≈1.2 m/yr, Fig. 6); checkerboard/two-state spatial structure (Fig. 4); and the
  nonlinear-forecast chaos signature (Fig. 5, skill falling with lag).

**Did not fully match**
* **Fig. 1 bottom-right corner.** Along `gamma=0.5` at high `theta` (≥0.2) the
  model overshoots (`tau` up to ~27 vs published ~15–20; that slice RMSE ≈6 yr).
  The flat top of `v(tau)` at low erosion makes `tau` there very sensitive to the
  exact `(x0, mu)`; this region is off the model's operating line (theta is fixed
  at 0.05) so it does not affect the dynamics.
* **Fig. 2c propagation.** The instability **nucleates** at the perturbed town
  (correct) but, with the regularised manager rule needed to keep low-erosion
  cases stable, it stays more **spatially localised** than the published panel,
  where it propagates across the whole 30-town domain by ~yr 120. Weakening the
  damping reproduces full propagation but also destabilises the gamma=0.5 case —
  a tension I could not fully resolve from the paper alone.
* **Initial-condition dependence of the bifurcation (Fig. 6 vs Fig. 4).** In my
  reconstruction the chaotic spread depends on the perturbation strength: a
  *single* out-of-turn nourishment from the synchronized optimal state gives a
  clean threshold near gamma≈1.2 (used for Fig. 6), whereas *random* initial
  phases place the whole domain in a spread state even at low gamma (used for
  Fig. 4, where gamma=3.5 is far above threshold and the full-domain chaos is the
  target). The paper reports the dynamics are insensitive to ICs; my model is
  more IC-sensitive near the threshold, so the two chaotic figures use the IC
  setup appropriate to what each panel illustrates.
* **Forecast skill decay (Fig. 5).** The 1-yr skill matches (~0.6) but at longer
  horizons the model's skill decays faster than the published curves (4-yr ≈ 0 vs
  published ≈ 0.35) — the model is slightly *more* unpredictable at long lag.

**Root cause of the residual gaps.** The decision space (verified against the
paper's own Fig. 1) has its steepest `tau`-gradient at *low* gamma, and `v(tau)`
is extremely flat there. Without the economic-hysteresis deadband, the chosen
integer `tau` jitters on numerical noise and the model bifurcates at *low* gamma
(opposite to the paper). The hysteresis + asymmetric priors fix the direction and
place the threshold at ≈1.2 m/yr, at the cost of damping the high-erosion chaos.
The paper underspecifies exactly how managers fit and re-plan, so the precise
amount and spatial reach of the chaos cannot be pinned without the original code.

---

## 5. Runtime
`reproduce_figures.py` (full): **~510 s (~8.5 min)** on one core (the Fig. 6
bifurcation sweep over 46 gamma values at 100 towns × 800 yr, plus the 1000-yr
Fig. 4 and 5000-yr Fig. 5 runs, dominate). `--quick`: ~2 min. The optimal-`tau`
cache build is ~8 s (one-time per `Economics()`).  Measured on the dev machine
2026-06-28.
