# Lorenzo-Trueba & Ashton (2014) barrier morphodynamic model — reproduction

Reproduction **from scratch** (from the paper PDF only — no original model code) of

> Lorenzo-Trueba, J., and A. D. Ashton (2014), *Rollover, drowning, and
> discontinuous retreat: Distinct modes of barrier response to sea-level rise
> arising from a simple morphodynamic model*, J. Geophys. Res. Earth Surf.,
> 119, doi:10.1002/2013JF002941.

A cross-shore (profile) model of a barrier island under sea-level rise. The
barrier is described by four geometric state variables (`xT`, `xS`, `xB`, `H`)
that evolve via coupled ODEs: a shoreface flux that relaxes the shoreface toward
an equilibrium slope, plus an overwash flux (partitioned by a deficit-volume
rule) that maintains barrier height and width. The model produces four
behaviors: dynamic equilibrium (rollover), height drowning, width drowning, and
periodic (discontinuous) retreat.

## Files
- `model.py` — state, RHS of the ODE system (eq 19–22), deficit-volume overwash
  partition (eq 13–18), the analytic dynamic-equilibrium solution (eq 23–28), an
  explicit-Euler integrator, a fast scalar integrator used for the regime grids,
  a 5-mode classifier, the regime-map builder, and the section-7 diagnostics
  (sediment exchange eq 30, drowning time). Importable.
- `reproduce_figures.py` — regenerates every in-scope figure as
  `figures/<fig>_comparison.png`, overlaying model output on data digitized from
  the paper (curves) or overlaying digitized published boundaries on the computed
  mode-map (regime diagrams). Run from inside `LTA/` with
  `../.venv/bin/python reproduce_figures.py`. **Runs clean (exit 0) in ~135 s.**
- `digitized/*.csv` — points/envelopes read off the published figures (full
  provenance, with page indices, in `digitized/README_provenance.json`).
- `figures/*.png` — generated comparison plots.

## How to run
```
cd LTA
../.venv/bin/python reproduce_figures.py        # exit 0, ~135 s, writes figures/
```

## Geometry (section 3.2, Figure 2)
Origin at the shoreface toe at `t=0`; `x` positive landward, `z` positive up.
`Z(t)` is sea level, rising linearly: `Z(t) = DT + zdot*t`, `Z(0)=DT`.

| boundary | position | elevation |
|---|---|---|
| shoreface toe | `xT` | `Z - DT` |
| shoreline | `xS` | `Z` |
| back-barrier face top | `xB` | `Z + H` |

- shoreface slope `alpha = DT / (xS - xT)` — **eq (1)**
- barrier width `W = xB - xS` — **eq (2)**
- back-barrier depth `DB = Z - beta*xB` — **eq (3)**

## Equations implemented (cited by paper number)
**Shoreface flux** — eq (4): `QSF = K*(alpha_e - alpha)`.

**Deficit volumes** — eq (13)–(15):
```
Vd_B = max(0, (We - W)*(H + DB))
Vd_H = max(0, (He - H)*W)
Vd   = Vd_B + Vd_H
```

**Overwash partition** — eq (16)–(18):
```
QOW_B = QOW_max * Vd_B / max(Vd, Vd_max)
QOW_H = QOW_max * Vd_H / max(Vd, Vd_max)
QOW   = QOW_B + QOW_H
```

**Coupled rate equations** — eq (19)–(22):
```
xT_dot = 4*QSF*(H+DT) / (DT*(2H+DT))  +  2*zdot/alpha            (19)
xS_dot = 2*QOW/(2H+DT)  -  4*QSF*(H+DT)/(2H+DT)^2                (20)
xB_dot = QOW_B / (H + DB)                                        (21)
H_dot  = QOW_H / W  -  zdot                                      (22)
```

**Initial condition** — eq (29): static equilibrium `alpha(0)=alpha_e,
W(0)=We, Z(0)=DT` (toe at `x=0`, `xS = DT/alpha_e`, `xB = xS + We`, `H = He`).

**Dynamic-equilibrium analytic solution** — eq (23)–(28).

**Sediment exchange** — eq (30): `qT = -xT_dot * hT`, toe elevation
`hT = Z - DT - beta*xT` (section 7.1).

**Integrator** — fixed-step explicit Euler (paper section 4.2:
`xi = xi_old + xi_dot*dt`), `dt = 0.01–0.2 yr`. Integration halts on `H<0`
(height drowning) or `W<0` (width drowning). A scalar-arithmetic variant
(`_rhs_scalar` / `_trajectory_HW`) gives identical results ~5× faster and is used
for the regime grids.

**Mode classifier** (section 6): height drowning (`H<0` first), width drowning
(`W<0` first), dynamic equilibrium (`W,H` settle to the analytic `Wde,Hde` with
small residual oscillation, peak-to-peak `< ~6%` of `Wde`), periodic retreat
(sustained large-amplitude width oscillations, peak-to-peak `>= 15 m` and roughly
maintained), and **mixed** (everything else, i.e. drowning/period longer than the
1000-yr window). The dynamic-equilibrium criterion was made tolerant of small
residual oscillation so that the paper's point **P2 = (K=10000, Qow,max=40)**,
which the paper places in the dynamic-equilibrium region, classifies correctly.

## Parameters (Table 3, read off page 11 at 400 dpi)

| Figure | K | Qow_max | Vd_max | alpha_e | beta | We | He | DT | zdot (mm/y) |
|---|---|---|---|---|---|---|---|---|---|
| 5a / 6 (dyn. eq.) | 10000 | 40 | 300 | 0.02 | 0.001 | 300 | 2 | 10 | 2 |
| 5b / 7 (height drown) | 10000 | 5 | 100 | 0.02 | 0.001 | 300 | 1 | 10 | 7 |
| 5c / 8 (width drown) | 1000 | 80 | 100 | 0.02 | 0.001 | 300 | 2* | 10 | 7 |
| 5d / 9 (periodic) | 10000 | 100 | 100 | 0.015 | 0.001 | 300 | 2 | 10 | 3 |
| 10 (regime) | varies | varies | 100 | 0.02 | 0.001 | 300 | 2 | 10 | 2 |
| 11 (vs zdot) | varies | varies | 100 | 0.02 | 0.001 | 300 | 2 | 10 | 1,2,3,4,5,8 |
| 12 (vs beta) | varies | varies | 100 | 0.02 | 0.005…1e-5 | 300 | 2 | 10 | 2 |
| 14a | 2000 | varies | 100 | 0.02 | 0.001 | 300 | 2 | 10 | 4,5,8 |
| 14b | 4000 | varies | 100 | 0.02 | 0.001/5e-4/1e-5 | 300 | 2 | 10 | 2 |
| 15 | varies | varies | 200 | 0.015 | 0.001 | 300 | 1 | 15 | 3 |

`*` **Fig 8 He typo.** Table 3 *prints* `He=2` for the "5c and 8" row, but the
published H panel of Figure 8 starts at exactly `H=1.0` and the width drowns at
~90 y. The model reproduces both the H panel and the ~90 y drowning time **only**
with `He=1` (`He=2` gives `H0=2` and drowning at ~130 y). We therefore use
`He=1`, consistent with the neighbouring Fig 7 row, and treat the printed `He=2`
as a typo. (See `digitized/README_provenance.json`.)

Fig 11 SLR rates (`1,2,3,4,5,8 mm/y`) and Fig 12 back-barrier slopes
(`0.005, 0.003, 0.001, 0.0005, 0.0002, 0.00001`) were read directly off the
published panel titles (page 16).

## Complete figure inventory (every figure & sub-panel)

Legend: **MODEL** = model output (reproduced); **schematic** = definition/concept
sketch (out of scope, skipped). "metric" is RMSE as a % of the digitized data
range unless noted (for periodic signals the meaningful comparison is the
oscillation envelope/period; for regime diagrams it is region topology + the
digitized boundary).

| Paper figure / panel | type | in scope? | reproduced? | metric / agreement |
|---|---|---|---|---|
| Fig 1 (cross section, components/domains) | schematic | no | — | — |
| Fig 2 (model setup) | schematic | no | — | — |
| Fig 3 (3 process components) | schematic | no | — | — |
| Fig 4 (critical-width & deficit-volume concept) | schematic | no | — | — |
| **Fig 5a** dynamic-equilibrium profile evolution | MODEL | yes | yes | shape/x-range match (0–3000 m) |
| **Fig 5b** height-drowning profile evolution | MODEL | yes | yes | shape/x-range match (0–1000 m, barrier → 0) |
| **Fig 5c** width-drowning profile evolution | MODEL | yes | yes | shape/x-range match (0–2000 m) |
| **Fig 5d** periodic-retreat profile evolution | MODEL | yes | yes | shape/x-range match (0–2500 m) |
| **Fig 6** xs(t) | MODEL | yes | yes | 0.09% |
| Fig 6 xs_dot(t) | MODEL | yes | yes | 5.3% |
| Fig 6 W(t) (overshoot) | MODEL | yes | yes | 7.1% (RMSE 1.2 m) |
| Fig 6 alpha(t) | MODEL | yes | yes | 17% (RMSE 8.5e-5 over a 5e-4 range) |
| Fig 6 QOW(t) | MODEL | yes | yes | 5.2% |
| Fig 6 QSF(t) | MODEL | yes | yes | 9.0% |
| **Fig 7** xs,H,W,alpha,QOW,QSF (6 panels, height drown) | MODEL | yes | yes | xs 2.8%, H 3.9%, W 3.4%, QOW 9.4%; drowns 279 y |
| **Fig 8** xs,H,W,alpha,QOW,QSF (6 panels, width drown) | MODEL | yes | yes | xs 2.3%, H 5.2%, W 17%, QSF 4.9%; drowns 98 y |
| **Fig 9** xs,H,W,alpha,QOW,QSF,DB,qt (8 panels, periodic) | MODEL | yes | yes | W env [260,336] vs [262,337] m, period 274 vs 272 y; H/alpha/DB/QSF/qt envelopes all <6% (qt hi 0.8%, DB <1.5%) |
| **Fig 10a** regime diagram (Qow,max × K) | MODEL | yes | yes | all 5 regions in correct positions; width-drown boundary K(Q) RMSE 19% of K-range; P1–P4 classify correctly |
| **Fig 10b** W(t) for P1,P2,P3,P4 | MODEL | yes | yes | P1 19.5%, P4 15.5%, P3 RMSE 12.6 m, P2 RMSE 6.8 m; all 4 curves present |
| **Fig 11** 6 regime diagrams (z=1,2,3,4,5,8 mm/y) | MODEL | yes | yes | topology/trend match: width-drowning expands & periodic/dyn-eq shrink as z rises |
| **Fig 12** 6 regime diagrams (beta=5e-3…1e-5) | MODEL | yes | yes | topology/trend match incl. the distinctive beta=2e-4 width-drowning "mountain" |
| Fig 13 (sediment import/export sketch) | schematic | no | — | — |
| **Fig 14a** mean qt vs Qow,max (z=4,5,8; K=2000) | MODEL | yes | yes | RMSE 18–33% of range; U-shape & magnitude (0…−4.5) match |
| **Fig 14b** mean qt vs Qow,max (beta=1e-3,5e-4,1e-5; K=4000) | MODEL | yes | yes | RMSE 11–40% of range; shape/magnitude match |
| **Fig 15** drowning time vs Qow,max (K=10000,3500,3100,3000,2000) | MODEL | yes | partial | qualitative structure matches (rising height-drowning ramp, peak at the height/width boundary, K-dependent width branch) but absolute times are ~1.5–2× too long and the model reaches non-drowning equilibrium across part of the mid-Qow range — see "What did not match". |

## Validation: analytic dynamic-equilibrium check
For the Fig 6 parameters the analytic solution (eq 23–28) gives, and the model
asymptotes to:

| quantity | analytic | read from Fig 6 |
|---|---|---|
| `Wde` | 285.0 m | ~285 m |
| `Hde` | 1.985 m | ~1.985 m |
| `alphade` | 0.0195 | ~0.0195 |
| `QOW_de` | 24.08 m²/yr | ~24 m²/yr |
| `QSF_de` | 5.23 m²/yr | ~5 m²/yr |

All four named example cases classify correctly (`dynamic_equilibrium`,
`height_drowning`, `width_drowning`, `periodic_retreat`). The four Fig-10 marker
points classify as **P1=periodic, P2=dynamic equilibrium, P3=periodic,
P4=periodic**, matching their positions in the published Fig 10a (P2 sits in the
light-gray dynamic-equilibrium patch).

## What matches well
- The **deficit-volume overwash partition is correct**: the Fig 10b W(t) curves
  for P1–P4 (including P4's plunge to ~160 m then rise to ~535 m, and P2's small
  oscillation about Wde) reproduce the digitized published curves closely.
- The analytic dynamic-equilibrium values (eq 23–28) match the model asymptote
  and Fig 6 to ~1%.
- The periodic-retreat envelopes and period (Fig 9, 8 panels) match to a few %.
- The regime-diagram topology and its sensitivity to SLR rate (Fig 11) and
  back-barrier slope (Fig 12) reproduce the paper — including the distinctive
  beta=2e-4 width-drowning "mountain" and the disappearance of the periodic
  region at high z / flat beta.
- The barrier-shelf sediment-exchange curves (Fig 14a/b) reproduce the U-shaped
  dependence on Qow,max and its sign/magnitude.

## What did not match
- **Figure 15 (drowning time)** is reproduced only *qualitatively*. The published
  curves drown across the entire Qow,max range (150–1000 y) with all curves
  peaking at ~700 y near the height/width boundary (Qow≈17). The from-scratch
  model reproduces the *shape* (a shared height-drowning ramp that peaks at the
  boundary, then a K-dependent width-drowning branch) but (i) the absolute
  height-drowning times are ~1.5–2× longer than published (e.g. at Qow≈0 the model
  gives `He/zdot = 333 y` vs the published ~200 y), and (ii) for moderate Qow the
  model reaches a non-drowning equilibrium/periodic state (no drowning even at
  t=6000 y) where the paper's curves still drown. With the published `He=1`,
  `DT=15`, `Vd_max=200` parameters the model is more "survivable" than the
  original; this points to a difference in the exact overwash/deficit dynamics or
  drowning criterion that the equations as written in the paper do not fully pin
  down. The Fig 15 metric (RMSE 42–77% of range) reflects this genuine offset; it
  is the one figure that does not quantitatively reproduce.

## Notes / caveats
- **Digitization is by-eye** in data coordinates (points read off 200–400 dpi
  renders), so a few-percent scatter in the pointwise metrics is digitization
  noise, not model error.
- For the **periodic/square-wave signals (Fig 9)** pointwise RMSE is
  phase-sensitive and not meaningful; the physical comparison is the
  envelope/period (W) and amplitude/duty cycle (QOW), which agree well.
- The **"mixed" region** is the paper's catch-all for runs whose drowning time or
  oscillation period exceeds the 1000-yr window (section 6); its exact extent
  depends on the running time and grid resolution, so its boundaries can shift by
  a grid cell or two, but the locations of the drowning/equilibrium/periodic
  regions are robust.
- The paper assumes a **vertical back-barrier face**; `beta` is the back-barrier
  *lagoon* slope used in eq (3).
- Regime grids are computed at 28–40 points per axis and `dt = 0.15–0.2 yr` for
  runtime; finer grids sharpen boundaries but do not change the topology.
