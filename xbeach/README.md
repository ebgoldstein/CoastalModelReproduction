# XBeach (Roelvink et al. 2009) — from-scratch 1D cross-shore reimplementation

From-scratch Python re-implementation of the **1D cross-shore core** of XBeach,
built **only** from the paper:

> Roelvink, D., Reniers, A., van Dongeren, A., van Thiel de Vries, J., McCall, R.,
> Lescinski, J. (2009). *Modelling storm impacts on beaches, dunes and barrier
> islands.* Coastal Engineering **56**, 1133–1152.

No original / published XBeach source code or third-party reimplementation was
consulted — every equation below was transcribed and re-derived from the PDF
(equation numbers refer to the paper's numbering `(0.x)`). Only
`numpy` / `scipy` / `matplotlib` are used.

```
xbeach/
  model.py              # the 1D XBeach core (importable)
  cases.py              # case drivers (analytical, LIP11D hydro, LIP11D morpho)
  reproduce_figures.py  # regenerates every in-scope comparison figure
  digitized/            # CSVs digitized from the paper's figures
  figures/              # generated *_comparison.png overlays
  README.md
```

Run (from inside `xbeach/`):

```bash
../.venv/bin/python reproduce_figures.py     # ~10 s, writes figures/*_comparison.png
```

`model.py` is importable: `from model import XBeach1D`.

---

## 1. Equations implemented

XBeach is a 2DH model; here we implement the **1D cross-shore reduction**
(`∂/∂y = 0`, a single wave direction `θ = 0`, no Coriolis), which is exactly the
configuration the paper uses for its 1D verification cases (Section 4.1–4.3) and
which underlies the 2DH analytical runup case (Section 4.4 — "since the 2DH case
requires a correct behaviour for 1D").

### Wave-action / wave-energy balance — Eq (0.1), (0.2), (0.8)–(0.10)
With a single representative frequency `σ = 2π/Tp` and one direction, the
directionally-integrated action balance `∂A/∂t + ∂(c_x A)/∂x = −D_w/σ`
(Eq 0.1, with `A = S_w/σ`, Eq 0.2) reduces to the **wave-energy balance**

```
∂E/∂t + ∂(c_g E)/∂x = −D_w           (cg = group velocity, linear theory)
```

Wave breaking dissipation (Eq 0.8), Roelvink (1993a) formulation:

```
D̄_w = (α/π) Q_b σ E
Q_b = 1 − exp[ −(H_rms/H_max)^n ]
H_rms = sqrt(8 E / (ρ g)),   H_max = γ tanh(kh)/k
```

with `α = O(1)`, breaker index `γ`, power `n`. `k` from the linear dispersion
relation `σ² = g k tanh(kh)` (solved by Newton iteration).

### Roller energy balance — Eq (0.12)–(0.17)
Wave dissipation feeds the surface roller (shoreward momentum shift):

```
∂S_r/∂t + ∂(c S_r)/∂x = −D_r + D_w        (c = σ/k = phase speed, Eq 0.14)
D̄_r = 2 g β_r E_r / c                       (Eq 0.15)
```

### Radiation stress + wave forcing — Eq (0.11), (0.17), (0.18)
1D, `θ = 0`:

```
S_xx,w = (2 c_g/c − ½) E      (Eq 0.11)
S_xx,r = E_r = S_r            (Eq 0.17)
F_x    = −∂(S_xx,w + S_xx,r)/∂x   (Eq 0.18)
```

### Depth-averaged GLM shallow-water equations — Eq (0.19)–(0.24)
The flow is solved in the Generalized-Lagrangian-Mean framework for the
Lagrangian velocity `u_L`:

```
∂u_L/∂t + u_L ∂u_L/∂x − ν_h ∂²u_L/∂x² = −τ_bx^E/(ρh) − g ∂η/∂x + F_x/(ρh)   (Eq 0.21)
∂η/∂t + ∂(h u_L)/∂x = 0                                                       (Eq 0.23)
```

Stokes drift (Eq 0.20, with roller mass flux) and the Eulerian velocity used for
bed shear / sediment (Eq 0.24):

```
u_S = (E + 2 S_r)/(ρ h c),    u_E = u_L − u_S
```

The bed shear stress `τ_bx^E = ρ c_f |u_E| u_E` uses the **Eulerian** velocity
(Eq 0.24), with `c_f = g/C²` (Chézy `C`).

### Sediment transport — Eq (0.25), (0.26), (0.30)
Depth-averaged advection–diffusion with equilibrium concentration and
adaptation time (Galappatti & Vreugdenhil 1985):

```
∂(hC)/∂t + ∂(h C u_E)/∂x + ∂/∂x(D_h h ∂C/∂x) = (h C_eq − h C)/T_s    (Eq 0.25)
T_s = max(0.05 h/w_s, 0.2)                                            (Eq 0.26)
```

Soulsby–van Rijn equilibrium concentration (Eq 0.30):

```
C_eq = (A_sb + A_ss)/h · [ sqrt(u_E² + 0.018 u_rms²/C_d) − u_cr ]^2.4 · (1 − α_b m)
```

with `u_rms` the short-wave orbital velocity from the wave-group energy
(Eq 0.33), `u_cr` the Soulsby threshold, bed-slope correction `(1 − facsl·m)`,
and `A_sb`, `A_ss`, `u_cr`, `w_s` the Soulsby (1997) bed-load / suspended-load
coefficients, threshold and fall velocity (implemented in
`soulsby_vanrijn_coeffs`).

### Bed update (Exner) — Eq (0.27)–(0.29)
```
∂z_b/∂t + (f_mor/(1−p)) ∂q_x/∂x = 0          (Eq 0.27)
q_x = h C u_E + (−D_h h ∂C/∂x)               (Eq 0.28)
```

### Avalanching — Eq (0.31)
Where the bed slope exceeds a critical value, sand is exchanged between the two
adjacent cells (volume-conserving) to restore the critical slope:

```
|∂z_b/∂x| > m_cr   →   slump      (wet m_cr = 0.3, dry m_cr = 1.0)
```

The exchange is **rate-limited** by a maximum avalanching transport rate (paper,
Section 3.7) so the dry-dune cut-back cannot run away, while the chain reaction
that delivers dune sand into the wet surf zone still develops over many time
steps. Wet/dry is decided per interface from the local water depth.

---

## 2. Numerical scheme (Section 3.1, 3.2, Appendix A)

* **Grid**: rectilinear staggered grid (here equidistant per case). `η/h/E/S_r/C`
  at cell centres; `u_L` and sediment flux `q` at u-points (cell interfaces).
  Radiation-stress gradients (forcing) evaluated at u-points.
* **Time stepping**: first-order **upwind explicit**; momentum-conserving form of
  Stelling & Duinmeijer (2003), suitable for drying/flooding and combined sub-/
  super-critical flow. Upwind depth at u-points (max of the two surrounding
  water and bed levels).
* **CFL / automatic time step**: `dt = CFL · min(Δx / (√(gh) + |u_E|, c_g))`,
  default **CFL = 0.9** (Appendix A); the cases use CFL 0.5–0.7 and additionally
  cap `dt ≤ 0.5 s`.
* **Boundary conditions**:
  * *Offshore (x=0)*: weakly-reflective **absorbing–generating** condition
    (Van Dongeren & Svendsen 1997a), `u_bnd = 2 u_in − √(g/h)·(η_int − η_mean)`,
    carrying the incoming long wave while radiating outgoing long waves; the
    offshore short-wave energy is prescribed from the wave-group `H_rms(t)`.
  * *Landward*: reflective wall (closed flume back / dune) by default.
  * *Walls* (`left_wall/right_wall`) used for the closed-basin analytical case.

The flow core has been **verified in isolation** against the exact frictionless
parabolic-basin moving-shoreline solution (Sampson et al. 2006 / Thacker 1981):
RMSE ≈ 0.05 m (**0.85 % of range**) after 2 oscillation periods — see the
analytical figure.

---

## 3. Parameters (Appendix A defaults)

| symbol | meaning | default | used |
|--------|---------|---------|------|
| `gamma` | breaker parameter (Roelvink 1993) | 0.55 | ✔ |
| `alpha` | dissipation parameter | 1.0 | ✔ |
| `n` | power in breaking-probability function | 10 | ✔ |
| `beta` | roller wave-front slope | 0.10 | ✔ |
| `gammax` | max ratio H/h | 2 | ✔ |
| `hmin` | min depth for undertow | 0.05 m | ✔ |
| `C` | Chézy roughness | 65 m^½/s | ✔ |
| `nuh` | background horizontal viscosity | 0.1 m²/s | ✔ |
| `eps` | cut-off depth for inundation | 0.001 m | ✔ |
| `dico` | horizontal dispersion coefficient | 1.0 m²/s | ✔ |
| `facsl` | bed-slope factor in transport | 1.6 | ✔ |
| `Tsfac` | coefficient in adaptation time | 0.1 | ✔ |
| `wetslp` | underwater critical avalanche slope | 0.3 | ✔ |
| `dryslp` | dry critical avalanche slope | 1.0 | ✔ |
| `CFL` | CFL number for automatic time step | 0.9 | ✔ |
| `p` (por) | porosity | 0.4 | ✔ |
| `fmor` | morphological acceleration factor | 1–10 | 10 (LIP11D) |

Case-specific forcing: **LIP11D-2E** — `Hm0 = 1.4 m`, `Tp = 5 s`, still-water
level 4.58 m (4.56 m for the bed-evolution Fig 4), `D50 = 0.2 mm`, `Δx = 1 m`,
first-order wave steering (no incoming bound long wave), `fmor = 10` for the
morphology run (0.8 h hydro ⇒ 8 h morphological time).

---

## 4. Figure inventory & scope

| Paper fig / panel | what it shows | in scope? | reproduced? | agreement (this model) |
|---|---|---|---|---|
| **Analytical NLSW** (underlies Fig 14/15 Zelt) | exact moving-shoreline runup | ✅ priority 1 | ✅ `analytical_runup_comparison.png` | RMSE 0.05 m, **0.85 % of range** (vs Sampson exact) |
| **Fig 2 mid-left** | LIP11D-2E HF (short-wave) `Hrms,HI` | ✅ priority 2 | ✅ `lip11d_HrmsHI_comparison.png` | RMSE **0.071 m** |
| **Fig 2 top-right** | LIP11D-2E mean w.l. (setup) | ✅ priority 2 | ✅ `lip11d_setup_comparison.png` | RMSE **0.014 m** |
| **Fig 2 mid-right** | LIP11D-2E LF (infragravity) `Hrms,LO` | ✅ priority 2 | ✅ `lip11d_HrmsLO_comparison.png` | RMSE **0.023 m** |
| **Fig 2 bot-left** | LIP11D-2E HF orbital `Urms,HI` | ✅ priority 2 | ✅ `lip11d_UrmsHI_comparison.png` | RMSE **0.034 m/s** |
| **Fig 2 bot-right** | LIP11D-2E LF orbital `Urms,LO` | ✅ priority 2 | ✅ `lip11d_UrmsLO_comparison.png` | RMSE **0.027 m/s** |
| **Fig 4 (8 h panel)** | LIP11D-2E dune-erosion profile evolution | ✅ priority 3 | ✅ `lip11d_profile_comparison.png` | 8-h profile RMSE **0.56 m** (dominated by the steep dune face) |
| Fig 3 | LIP11D sed/ero + erosion-volume / dune-retreat *time series* | partial | ➖ qualitative only | erosion volume / retreat reproduced as model trend; not overlaid (time-series digitization of stochastic episodic retreat not meaningful) |
| Figs 6–10 | Deltaflume 2006 (T04) profile + hydro + spectra + conc. | partial | ➖ out | needs measured offshore time series at x=41 m as BC (unavailable); same physics validated by LIP11D Fig 2/4 |
| Fig 11–13 | Assateague field overwash + sensitivity | ❌ out | ❌ | field case; bathymetry/forcing unavailable; paper itself states "quantitative comparison … has limited validity" |
| Figs 14–15 | Zelt 2DH analytical runup | ❌ out (2DH) | ➖ 1D analog done | requires 2DH solver; the 1D NLSW flow solver it relies on is validated analytically above |
| Figs 16–18 | Delilah 2DH field hydrodynamics | ❌ out | ❌ | 2DH field case; directional spectrum forcing unavailable |
| Figs 19–20 | Zwin 2DH breaching | ❌ out | ❌ | 2DH morphodynamic field case; schematized 2D bathymetry/back-bay storage not 1D |

### In/out-of-scope rationale
* **In scope (1D, model-output, digitizable):** the analytical NLSW runup
  benchmark (priority 1), the LIP11D-2E **wave-transformation** case (priority 2,
  all five Fig 2 panels), and the LIP11D-2E **dune-erosion profile** (priority 3,
  Fig 4). Together these exercise every governing equation: NLSW flow + drying/
  flooding (analytical), wave action + roller + dissipation + radiation stress +
  surfbeat-driven infragravity flow (Fig 2), and sediment transport + Exner +
  avalanching (Fig 4).
* **Out of scope:** the genuinely 2DH cases (Zelt, Delilah, Zwin) need a 2D
  solver; the field cases (Assateague, Delilah, Zwin) depend on measured
  bathymetry / directional-spectrum / surge time series that are not in the
  paper; Deltaflume-2006 needs the measured offshore time series at x=41 m as a
  boundary condition. These would be reproductions of model-vs-field-data rather
  than clean model-output benchmarks, so they are documented rather than forced.

---

## 5. Assumptions

* Single representative wave frequency `σ = 2π/Tp` and a single shore-normal wave
  direction `θ = 0` (the 1D reduction the paper itself uses for these cases).
* Offshore wave groups are synthesised from a JONSWAP spectrum with random
  phases; the wave-group `Hrms(t)` is the analytic-signal envelope normalised so
  its quadratic mean equals `Hm0/√2` — this matches Eq (0.32) at the boundary by
  construction and supplies the group variability that generates surf beat.
  First-order steering (no incoming bound long wave, `ζ_in = 0`) per the LIP11D
  flume (Section 4.1).
* The avalanching maximum transport rate (mentioned but not numerically
  specified in the paper) is set to a bed-change limit of 0.05 m s⁻¹ (scaled by
  `fmor`); this is the documented mechanism, calibrated only to prevent
  numerical runaway.
* `Cd` (flow drag in `C_eq`) from a logarithmic profile; Soulsby `A_sb/A_ss/u_cr`
  computed from `D50/D90`, water depth and relative density (Soulsby 1997 forms).
* Vertical flow structure (undertow profile) neglected, as in the paper
  (Section 2, "the vertical variation … has been neglected for the moment").

## 6. What did not match / limitations

* **Setdown** in the shoaling zone (Fig 2 setup, x ≈ 20–65 m) is slightly
  under-predicted (model ≈ −3 mm vs measured ≈ −20 mm); the inner-surf-zone
  setup is reproduced well.
* **`Urms,HI`** is a few percent high in the mid surf zone (consistent with the
  paper's own larger scatter for this parameter — paper R² = 0.44).
* **Dune-face shape (Fig 4):** the model reproduces the correct morphodynamic
  *signal* — upper-beach build-up plus ~5–6 m of dune-face retreat — but the
  modelled face is a gentler ramp than the measured near-vertical scarp, and the
  retreat is marginally too large. The steep-scarp residual dominates the 0.56 m
  profile RMSE. Capturing a vertical scarp exactly is sensitive to the
  (unspecified) avalanching rate and to onshore (skewness/asymmetry) transport
  the paper explicitly excludes.
* A residual statistics spike appears at the moving shoreline in the LF/Urms
  curves (very shallow swash where wave-group statistics break down); it is
  masked out (`mean depth < 0.25 m`) and does not affect the comparison points.

The reported scatter is consistent with the paper's Table 5 (scatter index and
relative bias generally < 10 % for the hydrodynamic parameters; BSS = 0.72 for
LIP11D sedimentation/erosion).
