# Marani et al. (2007 + Aux + 2010) tidal biomorphodynamic point model — from-scratch reproduction

A 0-D ("point") coupled model of tidal-platform elevation `z(t)` and above-ground
halophytic biomass `B(t)`. Inorganic settling + trapping + organic accretion compete
against wind-wave erosion and relative sea-level rise (RSLR), producing multiple
stable equilibria (subtidal platform / tidal flat / vegetated marsh) and catastrophic
shifts between them. Implemented **only** from the papers (no original model code):

- Marani, D'Alpaos, Lanzoni, Carniello, Rinaldo (2007), *Biologically-controlled
  multiple equilibria of tidal landforms and the fate of the Venice lagoon*,
  GRL **34**, L11402 — and its **Auxiliary Material** (flux closures, Venice params).
- Marani, D'Alpaos, Lanzoni, Carniello, Rinaldo (2010), *The importance of being
  coupled: Stable states and catastrophic shifts in tidal biomorphodynamics*,
  JGR **115**, F04004 — the fuller treatment (used as primary reference here).
- Carniello, Defina, Fagherazzi, D'Alpaos (2005), *A combined wind wave–tidal model
  for the Venice lagoon*, JGR **110**, F04007 — source of the wind-wave physics that
  Marani's erosion term `E(z)` is built on (see "Wave closure" below).

Files: `model.py` (the model), `reproduce_figures.py` (figure regeneration +
overlays), `digitized/` (data read off published figures + `SOURCES.json`),
`figures/` (`<fig>_comparison.png` / `<fig>.png`).

```
cd Marani
../.venv/bin/python reproduce_figures.py
```

Runs end-to-end in ~4–5 min (exit 0), regenerating every in-scope figure and
printing an agreement table.

## Equations implemented (numbering from Marani 2010 unless noted)

**Elevation balance (eq. 1):**
```
dz/dt = QS(z,B) + QT(z,B) + QO(B) - E(z,B,MPB(z)) - R
```
All fluxes in m/yr; figures in mm/yr.

**Intratidal suspended-sediment balance (eqs. 4-5)** for water-column concentration
`C(z,B,t)` over one sinusoidal tidal cycle (`h(t)=H sin(ωt)`, depth `D=h-z`):
```
d/dt[ D C ] = -ws C - α B^β C + C̃ dh/dt ,   C̃ = C0 (flood, dh/dt>0); C (ebb, dh/dt<0)
```
Marched as `dC/dt = [ -ws C - αB^β C + C̃ dh/dt - C dD/dt ]/D`. A permanently
submerged platform is iterated to a **periodic steady state** (`C(0)=C(T)`); a
platform that dries re-fills at `C0` on flooding. (`QS_QT()` in `model.py`.)

**Settling and trapping fluxes (eqs. 2-3):**
```
QS = (ws/ρ_b) · nT · (1/T) ∫_T C dt        QT = (α B^β/ρ_b) · nT · (1/T) ∫_T C dt
```
`ρ_b = ρ_s(1-λ)` bulk density; `nT` = tidal cycles per year. (2007 divides by `ρ_s`
instead — see parameter table.)

**Organic accretion (eq. 6):** `QO = γ B`.

**Wind-wave erosion (eqs. 7-12):** bare-bed only (`I(B)=1` iff `B=0`):
```
τ   = ½ ρ c_f u_m²                                    (eq. 7)
c_f = 1.39 (u_m T_w / (2π·d50/12))^(-0.52)            (eq. 8, Soulsby 1997)
u_m = π H_w / (T_w sinh(kD))                          (eq. 9)
2π  = T_w [g k tanh(kD)]^(1/2)  → k                   (eq. 10, dispersion)
Ew  = e (e/ρ_b) I(B) (1/T) ∫_T [(τ-τc)/τc]_+ dt       (eq. 11)
E   = ∫ Ew(z,B,MPB,Uw) f(Uw) dUw                      (eq. 12, wind-pdf average)
```
`τc` = critical shear stress with **MPB switch** (eq. text / 2007 Aux): `0.4 Pa` for
`z<-H`, `0.8 Pa` for `z>-H` (microphytobenthos biostabilization); `0.4 Pa`
everywhere if MPB disrupted. `H_w(D,Uw)` requires the Carniello (2005) wind-wave
energy balance — see "Wave closure".

**Vegetation (eqs. 13-17):** logistic biomass with elevation-dependent rates:
```
dB/dt = r(z) B (1 - B/Bmax) - m(z) B                  (eq. 14)
Bs(z) = Bmax [1 - m(z)/r(z)]   (z≥0; Bs=0 for z<0)    (eq. 15)
multispecies:  r = 0.5 z/H + 0.5,  m = -0.5 z/H + 0.5 (eq. 16)
Spartina:      r = -0.5 z/H + 1,   m =  0.5 z/H       (eq. 17)
```

**Equilibria & stability (eqs. 18-24):** below MSL the state is 1-D (`B≡0`, eq. 18).
Between MSL and MHWL the coupled system (eq. 19) `dz/dt=F(z,B)-R`, `dB/dt=G(z,B)` is
analysed via the Jacobian trace/determinant (eqs. 22-23): stable node iff `Tr(J)<0`
and `Det(J)>0`. The **equilibrium-vegetation reduction** (eq. 24) substitutes
`B=Bs(z)` so equilibria are roots of `F(z)=R` (`find_equilibria`,
`equilibria_from_table`); 1-D stability from the sign of `d(F-R)/dz`.

## Wave closure (the one underspecified piece) — Carniello (2005)

Marani 2010 (after eq. 10) states the wave height `H_w` "is computed from an equation
of wave energy conservation forced by the shear stress induced by wind on the water
surface (see Carniello et al. [2005])", taken **fully developed / fetch-unlimited**
(fetch ≳ 2 km). The Carniello physics IS in this directory, so we extracted it:
wave-action conservation (Carniello eq. 9/11) `∂N/∂t + ∂(c_g N)/∂x = S/σ`, `N=E/σ`,
with source `S = S_wg − S_bf − S_wc − S_brk`:

| term | Carniello eq. | form |
|---|---|---|
| wind input | 13-17 | `a + bE`, `a = 80 ρ_a²σ/(ρ_w²g²k²) c_d² U⁴`, `b = 5(ρ_a/ρ_w) f (U/c − 0.90)` |
| bottom friction | 18-19 | `S_bf = 4·0.015·(πH/T_w)·k/(sinh kD · sinh 2kD)·E` (Collins 1972) |
| white-capping | 20 | `S_wc = 3.33e-5·(γ/γ_PM)²·E`, `γ = Eσ⁴/g²`, `γ_PM=4.57e-3` (Komen 1984) |
| depth breaking | 21-22 | `H ≤ 0.78 D` (McCowan / Battjes-Janssen) |

**Finding (verified, scratch tests in this session):** the *literal* point-wise /
fetch-marched balance `S=0` is **not closeable for this 0-D application**. With
Marani's fixed `T_w≈2 s`, the Komen white-capping steepness `γ = Eσ⁴/g²` is ~10⁴×
`γ_PM` for any significant wave (σ⁴≈97 at T_w=2 s), so `S_wc` collapses `H_w` to ~mm
(peak `τ`≈0.01–0.05 Pa instead of the 0.34–0.86 Pa of Fig. 2a). Carniello's
constants are calibrated for their **2-D spatial** model on the Venice mesh, with a
period that grows along fetch — not for a point balance at a fixed 2-s period.
Reproducing `H_w(D,Uw)` literally would require their full 2-D solver + bathymetry,
which the PDFs do not contain. (We also tried a 1-D fetch march and an SPM
depth-limited closure with emergent period: both give physical `H_w`≈0.1–0.36 m but
peak `τ` at `D`≈0.5–0.7 m, *too shallow*, pushing the erosion peak and subtidal
equilibrium the wrong way.)

**Closure used:** the parametric *solution* of the same fully-developed wind-wave
energy balance, of the depth-limited Young & Verhagen (1996) / SMB family,
```
H_w = A1 · tanh(B1 d̂^n1) · Uw²/g ,   d̂ = gD/Uw² ,   H_w ≤ 0.96 D
```
with `A1,B1,n1` **least-squares fit to the digitized Fig. 2a τ(D,Uw)** curves
(Uw=5,10,15,20 m/s; Uw=4 is noisy), and `T_w=2 s` plus eqs. 7-10 applied exactly as
in Marani. Fitted `A1=0.574, B1=0.617, n1=0.891`; this reproduces Fig. 2a to
**~6.4 %** of range and gives the digitized high-wind peak depth (`D≈0.82` m, vs.
digitized 0.84–0.89 m). A single dimensionless `erosion_scale=0.053` then sets the
overall magnitude so the no-biology `E(z)` peak matches Fig. 5d (**25.5 mm/yr**);
this absorbs the combined uncertainty in `e` (paper range 1e-5..1e-3, two decades),
the off-figure 2-D wave balance, and the digitized wind pdf. The wind-speed pdf
`f(Uw)` (Fig. 2a inset, Venice) is read off the histogram; per the paper (¶24) it
only affects the **subtidal** equilibrium (intertidal erosion ≈0 by biostabilization).

**What the Carniello extraction changed vs. the previous version:** the wave-height
coefficients were re-fit against the freshly re-digitized Fig. 2a (was
`A1=0.584,B1=0.559,n1=0.868`; now `0.574/0.617/0.891`), `erosion_scale` recalibrated
0.065→0.053, and the closure is now documented against the actual Carniello equation
numbers with the explicit non-closeability finding. Net effect on equilibria: the
no-biology `E(z)` peak is now exactly 25.5 mm/yr (Fig. 5d), and the subtidal
equilibrium moved from −1.82 m to **−1.86 m** (paper −2.0 m) — a small improvement;
the marsh/tidal-flat equilibria are essentially unchanged and excellent.

## Parameters and sources

| symbol | 2010 value | 2007 value | source |
|---|---|---|---|
| `H` (tidal half-amplitude) | 0.50 m (2H=1 m) | 0.74 m (2H=1.48 m) | 2010 §2.3 / 2007 ¶6 |
| `T` (tidal period) | 12 h | 12 h | 2010 §2.3 |
| `ws` (settling velocity) | 0.2 mm/s (d50=50 µm) | same | 2010 §2.1 / Aux |
| flux density divisor | `ρ_b=ρ_s(1-λ)`=1325 | `ρ_s`=2650 | 2010 §2.1 / 2007 Aux |
| `C0` (reference SSC) | 20 g/m³ (0–100) | 20 g/m³ (40 for 16th c.) | 2010 §2.3 / 2007 ¶6,10 |
| `β` (trapping exponent) | 0.382 | 0.38 | 2010 §2.1 (Mudd 2004) |
| `α` | `1.02e6 d50² U^1.7`, U=0.02 | `1.0e6 (m²/kg)` | 2010 §2.1 / 2007 Aux |
| `γ` (organic) | 2.0e-3 m³/yr/kg (1–3e-3) | 2.5e-3 | 2010 eq. 6 / 2007 ¶6 |
| `e` (erosion coeff) | 1e-4 kg/m²/s (1e-5..1e-3) | same | 2010 §2.1 / Aux |
| `T_w` (wave period) | 2 s | 2 s | 2010 §2.1 / Carniello |
| `τc` | 0.4 / 0.8 Pa (no MPB / MPB) | same | 2010 §2.1 (Amos 1998) |
| `Bmax` | 1000 g/m² = 1 kg/m² | `δ` carrying capacity | 2010 Fig. 3 |
| `R` (RSLR) | 3.5 mm/yr (2+1.5 subsidence) | same | 2010 §2.3 / 2007 ¶6 |

The 2010 figures use the reference set; the 2007 figures use the `p2007()` overrides
(H=0.74, γ=2.5e-3, divide by `ρ_s` — emulated with `porosity=0`).

## Figure inventory (2007 / Aux / 2010): in-scope = model output

`reproduce_figures.py` regenerates every model-output figure below as
`figures/<fig>...png`. Field maps, photos and pure schematics are out of scope.

### Marani 2010 (JGR)
| paper figure / panel | in scope? | reproduced as | metric / checkpoint |
|---|---|---|---|
| Fig 1 (flux sketch) | **No** (schematic) | — | — |
| Fig 2a τ(D,Uw) | Yes | `fig2a_comparison.png` | RMSE ≈ 6–7 % of range |
| Fig 2b ⟨(τ-τc)/τc⟩ vs z (±MPB) | Yes | `fig2b_excess_shear.png` | qualitative (no digitized curve in paper) |
| Fig 3a–d r(z), m(z), Bs(z) | Yes | `fig3_veg.png` | analytic (eqs. 16-17) — exact |
| Fig 4a–c phase portraits + 1-D phase line | Yes | `fig4_phase_portraits.png` | subtidal z_eq vs −2.0 m |
| Fig 5a QS(z) | Yes | `fig5a_QS_comparison.png` | RMSE ≈ 5 % (~10.6 mm/yr) |
| Fig 5b QT(z) | Yes | `fig5b_QT_comparison.png` | ratio matches; ~2× magnitude (minor) |
| Fig 5c QO(z) (both veg) | Yes | `fig5c_QO_{multispecies,spartina}_comparison.png` | ~3 % |
| Fig 5d E(z) (no biology) | Yes | `fig5d_E_comparison.png` | peak 25.5 mm/yr |
| Fig 6a–f QS, QT, QS+QT @ U=0.02/0.10 | Yes | `fig6_QSQT_velocity.png` | complementarity reproduced |
| Fig 7a–b dz/dt(z), C0=10/20 | Yes | `fig7{a,b}_dzdt_comparison.png` | marsh z_eq vs caption |
| Fig 8a–b dz/dt(z), γ sensitivity | Yes | `fig8{a,b}_gamma_comparison.png` | marsh z_eq vs γ (caption) |
| Fig 9a–c bifurcation z_eq(R) | Yes | `fig9{a,b,c}_bifurcation_comparison.png` | branches + R-thresholds |
| Fig 10 (top/bottom) z_eq(C0) | Yes | `fig10_vs_C0.png` | branch RMSE; onset C0 |
| Fig 11 (top/bottom) hysteresis | Yes | `fig11_hysteresis.png` | up/down R thresholds 7.2 / 5.5 |

### Marani 2007 (GRL) — H=0.74, γ=2.5e-3, ÷ρ_s
| paper figure / panel | in scope? | reproduced as | metric / checkpoint |
|---|---|---|---|
| Fig 1A phase portrait + Jacobian inset | Yes | `m2007_fig1_comparison.png` (left) | stable-node Jacobian |
| Fig 1B bifurcation z_eq(R) | Yes | `m2007_fig1_comparison.png` (right) | subtidal branch RMSE |
| Fig 2A–D dz/dt(z) (Spartina/multi, R=3.5/4.4) | Yes | `m2007_fig2_dzdt.png` | with/without biology curves |
| Fig 3A dz/dt(z), C0=20 vs 40 | Yes | `m2007_fig3_sediment.png` | sediment-scenario shift |
| Fig 3B Venice-lagoon map | **No** (field map) | — | — |

### Marani 2007 Auxiliary Material
Text-only supplement (flux-closure equations and Venice parameters). **No figures** —
its equations are implemented in `model.py` and cross-checked against the 2010 set.

## Per-figure agreement (model vs digitized) — from the last clean run (exit 0, 285 s)

Verbatim from the agreement table printed by `reproduce_figures.py`
(`%range` = RMSE as a percent of the data range; n = number of compared points):

| figure | n | RMSE | % range |
|---|---|---|---|
| Fig 2a τ(D,Uw) | 2221 | 0.0633 Pa | **6.33** |
| Fig 4c subtidal z_eq | 1 | 0.140 m | 14.0 |
| Fig 5a QS(z) | 16 | 0.484 mm/yr | **4.61** |
| Fig 5b QT(z) spartina | 12 | 0.342 | 68.4 (minor flux, see below) |
| Fig 5b QT(z) multispecies | 12 | 0.227 | 45.3 (minor flux) |
| Fig 5c QO(z) multispecies | 11 | 0.0648 | **3.24** |
| Fig 5c QO(z) spartina | 11 | 0.0648 | **3.24** |
| Fig 5d E(z) no-biology | 18 | 1.25 mm/yr | **4.91** (peak 25.5) |
| Fig 7a marsh z_eq (multispecies) | 1 | 0.0194 m | **1.94** |
| Fig 7b marsh z_eq (spartina) | 1 | 0.0113 m | **1.13** |
| Fig 8a marsh z_eq vs γ (spartina) | 3 | 0.0143 | **2.85** |
| Fig 8b marsh z_eq vs γ (multispecies) | 3 | 0.0160 | **3.21** |
| Fig 9a marsh branch | 3 | 0.0226 | **2.26** |
| Fig 9a subtidal branch | 7 | 0.446 m | 22.3 (subtidal limitation) |
| Fig 9b marsh branch | 9 | 0.0145 | **1.45** |
| Fig 10 spartina marsh branch | 7 | 0.0283 | **1.13** |
| Fig 10 multispecies marsh branch | 7 | 0.052 | **2.08** |
| Fig 10 multispecies subtidal branch | 7 | 0.0441 | **1.76** |
| Fig 11 marsh→flat R threshold | 1 | 0.359 mm/yr | 12.0 |
| 2007 Fig 1B subtidal | 5 | 0.172 m | 8.62 |

**Equilibrium elevations** (R=3.5 mm/yr), paper vs model:

| case | paper | model |
|---|---|---|
| multispecies C0=20: subtidal / marsh | −2.0 / 0.31 m | −1.86 / **0.329** m |
| multispecies C0=10: subtidal / tidal flat | −2.27 / −0.15 m | −2.24 / **−0.19** m |
| Spartina C0=20: subtidal / marsh | −2.0 / 0.28 m | −1.86 / **0.29** m |
| Spartina C0=10: subtidal / flat / marsh | −2.27 / −0.15 / 0.15 m | −2.24 / −0.19 / **0.16** m |
| 2007 multispecies C0=20: subtidal / marsh | −2.14 / 0.30 m | −1.96 / 0.45 m |

**Bifurcation R-thresholds** (Fig. 9), paper vs model: multispecies marsh→tidal-flat
≈ 5.4 (model ~5.5); Spartina marsh upper limit ≈ 7.2 (model ~7.5); subtidal fold
≈ −14.9 (model ≈ −14.9); subtidal disappears ≈ 10.1 (model ≈ 10.1).

**Stability:** Jacobian eigenvalues at the multispecies marsh equilibrium are real and
negative (≈ −0.01, −0.66 yr⁻¹) → **stable node**, as stated; the ~60× eigenvalue
separation reproduces the "quasi-instantaneous biomass adjustment / nearly vertical
phase-space trajectories" remark.

## What matches and what doesn't
- **Matches well:** `QS(z)` shape & ~10.6 mm/yr magnitude; `QO=γB`; vegetation forms;
  `E(z)` shape and peak; `τ(D,Uw)` (~6 %); the **marsh and tidal-flat equilibrium
  elevations** (within ~0.01–0.04 m); the **bifurcation structure and R-thresholds**;
  C0-dependence (Fig. 10) incl. Spartina-vs-multispecies onset C0; Jacobian stability.
- **Approximate:** the **subtidal equilibrium** sits ~0.14 m shallower (−1.86 vs
  −2.0 m) and the erosion-peak / `dz/dt`-minimum is ~0.15 m too shallow. Both trace to
  the substituted wave closure (the true 2-D Carniello `H_w(D)` keeps growing into
  deeper water, peaking `τ` slightly deeper). The 2007 marsh equilibrium runs ~0.15 m
  high (the 2007 γ=2.5e-3 and the simplified α).
- **Calibrated, not derived:** the wave-height coefficients (`A1,B1,n1`) and the
  overall `erosion_scale`. These are the only fitted quantities; they stand in for the
  Carniello (2005) 2-D wave-energy balance the PDFs do not fully specify (and which,
  as shown above, cannot be closed point-wise at T_w=2 s). Everything else
  (deposition, organic, vegetation, dispersion, Soulsby friction, equilibria,
  stability) is derived directly from the equations.
- **Trapping `QT`** differs from Fig. 5b magnitude at the literal α (Spartina ~2×,
  multispecies ~½); the *ratio* and z-dependence match. `QT` is a minor,
  parametrically-insensitive flux (paper varies U over a decade with "little
  sensitivity"), so this does not affect equilibria materially.
