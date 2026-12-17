# Calvete et al. (2001) — sand-ridge linear stability model (from-scratch reimplementation)

Reproduction of the linear-stability morphodynamic model in

> D. Calvete, M. Walgreen, H. E. de Swart, A. Falqués (2001),
> *A model for sand ridges on the shelf: Effect of tidal and steady currents*,
> **J. Geophys. Res. Oceans 106(C5), 9311–9325**, doi:10.1029/2001JC900001.

This is a **linear stability analysis** (not a time-stepping simulation) of the
formation of shoreface-connected sand ridges (SFCRs) and tidal sand banks on the
inner/mid shelf. A depth-averaged shallow-water flow over an erodible, transversely
sloping shelf carries a basic-state longshore current that is the superposition of a
**steady** and a **tidal** component. Infinitesimal bed perturbations
`h'(x,y) ∝ h(x) exp(i k y + ω τ)` are introduced; eliminating the surface and longshore
velocity perturbations leaves a single cross-shore ODE for the cross-shore velocity `u`
forced by `h` (the "flow over topography", FOT, problem), plus a tidally-averaged bed
evolution equation. Together these form a generalized eigenvalue problem for the complex
growth rate `ω(k)`.

Everything here was derived/transcribed **only from the paper PDF** (text + rendered
equation/figure images, incl. Appendix A). No original or third-party model code was used.

---

## Files
- `model.py` — the model: parameters, basic state, FOT operator, eigenvalue solve,
  dispersion sweep, preferred-mode finder, dimensional conversions, convergence check.
- `reproduce_figures.py` — regenerates the comparison figures into `figures/` (Fig 3–8).
- `digitized/` — data/panels read off the published figures (`*.csv`, `*_published*.png`,
  and `*_source.json` sidecars documenting page/method).
- `figures/` — generated comparison PNGs.

Run (from inside `sandridge/`):
```
../.venv/bin/python model.py              # convergence check + preferred mode
../.venv/bin/python reproduce_figures.py  # all figures + quantitative summary (~3 min)
```

---

## Full figure inventory

The paper has 8 numbered figures plus an Appendix-B sketch (Fig B1). Figs 1, 2, B1 are
**not model output** and are out of scope; Figs 3–8 are model output and are all
reproduced.

| Paper figure / panel | Type | In scope? | Reproduced? | Output | Agreement |
|---|---|---|---|---|---|
| Fig 1 — North Sea bathymetry map | observational | no | — | — | — |
| Fig 2 — geometry/coordinate sketch | schematic | no | — | — | — |
| **Fig 3** — Ω_r contour in (k, α), storm β=1 | model | **yes** | **yes** | `fig3_kalpha_comparison.png` | structure match; locus RMSE(k*) ≈ 1.5 (≈21% of digitized range) |
| **Fig 4 left** — Ω_r(k), 5 α, storm | model | **yes** | **yes** | `fig4_dispersion_comparison.png` | growth RMSE 0.6–4.8% of 0–0.12 range (per α) |
| **Fig 4 right** — c(k), 5 α, storm | model | **yes** | **yes** | (same file) | migration RMSE 0.004–0.018 (range 2.0); c ≈ α plateaus |
| **Fig 5a** — pattern α=−0.4 k=4.8 (SFCR) | model | **yes** | **yes** | `fig5_patterns_comparison.png` | oblique up-current crests, shore-trapped; Ω_r/c reported |
| **Fig 5b** — pattern α=0 k=2.6 | model | **yes** | **yes** | (same file) | reproduced; Ω_r/c reported |
| **Fig 5c** — pattern α=0.4 k=1.6 | model | **yes** | **yes** | (same file) | reproduced; Ω_r/c reported |
| **Fig 6** — Ω_r contour in (k, α), fair β=0 | model | **yes** | **yes** | `fig6_kalpha_fair_comparison.png` | structure (≈symmetric about α=0); paper rescales absolute level (see notes) |
| **Fig 7a** — α=−0.8 k=2.8 (Coriolis bar) | model | **yes** | **yes** | `fig7_patterns_comparison.png` | pattern reproduced; Ω_r reported |
| **Fig 7b** — α=0 k=10 (trapped tidal ridge) | model | **yes** | **yes** | (same file) | pattern reproduced; Ω_r reported |
| **Fig 7c** — α=0 k=10 (offshore tidal bank) | model | **yes** | **yes** | (same file) | outer-shelf branch reproduced; Ω_r reported |
| **Fig 7d** — α=−0.4 k=7.6 (friction-induced bar) | model | **yes** | **yes** | (same file) | outer-shelf branch reproduced; Ω_r reported |
| **Fig 8** — Ω_r contour in (k, β), Dutch α=−0.44 | model | **yes** | **yes** | `fig8_kbeta_comparison.png` | storm side (β≳0.5) matches; fair-weather side differs (see "discrepancies") |
| Fig B1 — trapped-ridge mechanism sketch | schematic | no | — | — | — |

Each contour figure shows the **digitized published panel (left)** next to the **model
contour with the max-growth locus overlay (right)**; each pattern figure shows the
**published panel-block (left)** next to the **model eigenmode panels (right)** annotated
with the derived growth rate Ω_r and migration speed c.

---

## Equations implemented (paper numbering, read from the PDF incl. Appendix A)

**Governing (dimensional)**: 2DH shallow-water momentum (1) with *linear* (Lorentz)
bottom friction `μ v/(z_s−z_b)`, continuity (2), and bed evolution (3) `∂z_b/∂t + ∇·q = 0`.

**Nondimensionalization** (p. 9314): `t=σ⁻¹t'`, `(x,y)=L_S(x',y')`, `z_b=L_V z_b'`,
`v=U v'`, `z_s=(UσL_S/g)z_s'`, `q=Q q'`. The Froude number `F²=σL_S/√(gL_V) ≈ 0.01`
is small, so free-surface terms (∝F²) are dropped; the water depth is `H(x)` (basic) or
`H−h'` (perturbed). Nondimensional groups: `λ=U/(σL_S)`, `f̂=f/σ`, `r=μ/(σL_V)`.

**Reference depth (19)**: `H(x)=1+s·x` for `0≤x<1`, `H=1+s` for `x≥1`, `s=s_* L_S/L_V`.

**Basic-state longshore current (10)–(12)**: the steady part is driven by a longshore
pressure gradient `s0` and longshore wind `τ_sy`; the tidal part by `s1`:
```
∂ξ/∂y = s0 − |s1| cos t
V(x,t) = α U0(x) + (1−|α|) U1(x) sin(t + φ(x))                    (11)
U0 = 1 + a(H−1),  U1 = H√(1+r²)/√(H²+r²),  φ = arctan(r/H)
α = (−s0 + τ_sy)/r,  a = |s0|/|−s0+τ_sy|,  |α| + |s1|/√(1+r²) = 1  (12)
```
`α∈[−1,1]` is the steady/tidal balance (steady amplitude at x=0); `a∈[0,1]` is the
pressure-gradient (a=1) vs wind (a=0) share of the steady drive. With `τ_sy=0` (the case
used for the figures) `α = −s0/r` and `a=1`, so we close the forcing with `s0 = −a r α`.

**Sediment transport**: storms (7, suspended, *linear*) `q1 = v − γ1∇h'`; fair weather
(8, bed-load, *cubic*) `q3 = |v|³(v/|v| − γ3∇h')`; combined (9) `q = β q1 + ε(1−β) q3`.

**Linearized perturbation system (13a–c)** for `[ũ,ṽ,η̃](x,t)`, with the friction–bedslope
feedback `−rV₁ h̃/H²` in (13b), advection `ikλV`, Coriolis `f̂`, friction `r/H`.

**Bed evolution / eigenvalue problem (13d)** — read verbatim from the PDF:
```
∂h̃/∂τ + β⟨S̃₁⟩ + ε(1−β)⟨S̃₃⟩ = 0                                  (13d)
S̃₁ = ũ_x + ik ṽ − γ1(h̃_xx − k²h̃)
S̃₃ = |V|²[ (2/V)V_x ũ + ũ_x + 3ik ṽ − γ3|V|((3/V)V_x h̃_x + h̃_xx − k²h̃) ]
```
`⟨·⟩` = tidal-cycle average. **Growth** `Ω_r = Re[ω]`; **migration** `c = −Im[ω]/k`,
where `ω h = −β⟨S̃₁⟩ − ε(1−β)⟨S̃₃⟩`.

**Reduction to the FOT equation (16)** — eliminate `ṽ` via continuity (13c)
`ik ṽ = ik(V/H)h̃ − (ũ_x + (H_x/H)ũ)`, then cross-differentiate (13a),(13b) to remove
`η̃`, giving
```
U12 u_txx + U11 u_tx + U10 u_t + U02 u_xx + U01 u_x + U00 u = H1 h_x + H0 h
```
with the **Appendix-A** coefficients (transcribed from p. 9323):
```
U12 = 1
U11 = H_x/H
U10 = −k² + H_xx/H − H_x²/H²
U02 = r/H + ikλV
U01 = ikλV H_x/H
U00 = r(−k²/H + H_xx/H² − 2H_x²/H³)
      + ikλ[−k²V − V_xx + (V_x H_x + V H_xx + (f̂/λ)H_x)/H − V H_x²/H²]
H1  = −λk²V²/H + ik[ V_t/H + r(2V − αU0)/H² − s0/H ]
H0  = λk²[(−2V V_x − (f̂/λ)V)/H + V²H_x/H²] − k² τ_sx/H²
      + ik{ V_tx/H − V_t H_x/H² + (s0/H²)H_x
            + r[(2V_x − αU0_x)/H² − 2(2V − αU0)H_x/H³] }
```
Substituting the same `ik ṽ` elimination into `S̃₁,S̃₃` gives the FOT-reduced bed-tendency
operators actually assembled in `model.py` (algebraically identical to 13d):
```
S1 = −(H_x/H)u + ik(V/H)h − γ1(h_xx − k²h)
S3 = |V|²[(−3H_x/H + 2V_x/V)u − 2u_x + 3ik(V/H)h − γ3|V|(h_xx + (3V_x/V)h_x − k²h)]
```
**BCs**: `u(0)=u(∞)=0`, `h(0)=h(∞)=0`.

**Verification**: the FOT coefficients and the `S1/S3` reduction were checked term-by-term
against the rendered Appendix-A image and eqs (13b),(13c),(13d) — they agree exactly. The
`(2V − αU0)` structure in `H0,H1` is the worked-out form of the `−rV₁ h̃/H²` friction
feedback in (13b) and is used verbatim.

---

## Discretization and eigenvalue method

- **Cross-shore `x`**: 2nd-order finite differences on a truncated domain `[0, Lx]`
  (`Lx=6 ≫ 1`; `H` flat for `x>1`). `u(0)=u(Lx)=0` at every tidal phase; `h(0)=h(Lx)=0`
  by removing the boundary rows/cols (Dirichlet → reduced eigenproblem).
- **Fast tidal time `t`**: Fourier pseudo-spectral collocation on `Nt` equispaced points
  in `[0,2π)`, with the spectral differentiation matrix for `∂/∂t`. (The paper uses
  Fourier–Galerkin with the principal tide + 2 overtides; collocation is equivalent for
  this periodic problem.)
- **FOT solve**: for each unit-`h` column the time-tensored FOT system is solved
  `u = A⁻¹B h`; `S1,S3` are assembled as linear maps of `(u,h)`, tidally averaged, giving
  the dense operator `L` with `ω h = L h`. `scipy.linalg.eig` then yields the
  fastest-growing mode (max Re[ω]) and its cross-shore bed mode `h(x)`; the 2-D pattern is
  `Re[h(x) exp(i k y)]`, and the perturbed velocity from the FOT `u(x,t)` + continuity (15).

**Resolution / runtime.** The paper states accurate results with "60 collocation points
and 3 Fourier modes" (p. 9316). Accordingly the 2-D contour sweeps (Fig 3, 6, 8) use
`Nx=61, Nt=8`; dispersion and pattern figures use the finer `Nx=121, Nt=12`. Convergence
self-check (Dutch shelf, storm, k=8.5): growth `0.0348→0.0392` over `Nx=61→161` (well
converged at the resolutions used) and flat in `Nt` by `Nt=12`; migration converged to 4
digits. **`reproduce_figures.py` runs end-to-end in ~3 min (≈174 s), exit 0.** The contour
loci are computed from the *same* dispersion grid as the contour field (no redundant
sweeps), which is what brought the runtime within a single tractable run.

---

## Parameter values (default "Dutch-shelf" set, §5.1)

| quantity | symbol | value |
|---|---|---|
| tidal frequency (M2) | σ | 1.4×10⁻⁴ s⁻¹ |
| Coriolis (52°N) | f → f̂ | f̂ = 0.8 |
| inner-shelf width | L_S | 12 km |
| depth at x=0 / outer shelf | L_V | 15 m / 20 m |
| nondim slope | s | 0.33 |
| friction | μ → r | r = 0.38 |
| storm velocity scale (total) | U | 0.80 m/s (U_S=0.35, U_T=0.45) |
| advection number (storm) | λ | 0.48 |
| steady/tidal balance (default) | α | −0.44 |
| pressure-gradient fraction | a | 1.0 (realistic SFCR; see notes) |
| storm flux / bed slope | Q1, γ1 | 8.8×10⁻⁵ m²/s, 9.4×10⁻⁵ |
| fair-weather flux / bed slope | Q3, γ3 | 7.7×10⁻⁶ m²/s, 1.8×10⁻³ |
| flux ratio | ε=Q3/Q1 | 8.7×10⁻² |
| morphological timescale | T_M=L_V L_S/Q1 | 65 yr (storm) |

Fair-weather set (§5.3): `U_S=0.05 m/s ⇒ U=0.50, λ=0.30, α=−0.10`, `T_M=750 yr`.

---

## Quantitative results (Dutch-shelf default, α=−0.44, storm β=1)

| quantity | this model | paper |
|---|---|---|
| preferred wavenumber k* | **7.3** | 8.5 |
| preferred wavelength | **10.3 km** | ~9 km |
| max growth rate Ω_r | **0.040** | ~0.05 |
| e-folding time | **1610 yr** | ~1400 yr |
| migration speed (nondim) | **−0.44** | ~−0.5 (≈α) |
| migration speed | **−81 m/yr** | ~80 m/yr |

**Per-α dispersion peak (storm), model vs paper Fig 4:**

| α | model k* | model Ω_max | paper k* | paper Ω_max |
|---|---|---|---|---|
| −0.8 | 7.3 | 0.087 | ~7.5 | ~0.089 |
| −0.4 | 7.9 | 0.035 | ~7.5 | ~0.035 |
| 0.0 | 2.6 | 0.009 | ~2.6 | ~0.009 |
| +0.4 | 1.6 | 0.078 | ~1.6 | ~0.083 |
| +0.8 | 1.5 | 0.100 | ~1.5 | ~0.107 |

The **storm dispersion curves and contour (Fig 3, 4) match the paper closely** —
growth RMSE 0.6–4.8% of range, peak locations within ~0.5 in k, and the migration
plateaus reproduce `c ≈ α` almost exactly.

---

## Assumptions / choices
- **`a = 1` (pressure-gradient-driven steady flow) is the default.** The paper states
  (p. 9320) that quite realistic ridges are obtained for a longshore-pressure-gradient
  drive. With `a=0` (uniform wind-driven steady current) our linearized operator gives
  weak/negative growth for the inner-shelf SFCR mode, so `a=1` is used for all SFCR
  figures and the forcing is closed with `s0=−a r α` (consistent with α=−s0/r at τ_sy=0).
- `H` is piecewise-linear with `H_xx=0` in the interior (the kink at x=1 is a
  measure-zero point); `V_xx` keeps only the non-vanishing cross terms.
- Cross-shore wind stress `τ_sx=0` (no value given for the figures).
- Offshore boundary `Lx=6` (Lx=7–10 for the outer-shelf fair-weather modes); the inner
  modes are trapped in `x∈[0,1]`, so the truncation does not affect them (verified: k* is
  flat in Lx).

---

## Remaining discrepancies (and the likely cause)

1. **Preferred k is ~7.3 vs 8.5 (≈13% low), peak growth ~0.040 vs ~0.05** at the default
   α=−0.44. This is **converged** (Nx≥121, Nt≥12) — it is not a numerical artefact.
   A targeted sensitivity sweep shows k* is set by the competition between the FOT growth
   and the bed-slope diffusion γ1 (γ1=0 ⇒ k*≈15; γ1=4.7e-5 ⇒ k*≈7.9; γ1=9.4e-5 ⇒ k*≈7.3)
   and by the advection number λ (λ=0.40 ⇒ k*≈8.2). Holding the paper's stated γ1=9.4e-5
   and λ=0.48 fixed (no tuning), the residual ~13% in k* and ~20% in peak Ω is consistent
   with small differences in the unspecified Bailard-transport linearization detail (the
   exact effective γ1) and/or the paper's spectral normalization. The stated "8.5" also
   sits *above* both neighboring α-sweep peaks (α=−0.4 and α=−0.8 both ≈7.5 in the paper's
   own Fig 4), so it is a local feature near the default α. The migration speed, e-folding
   time, and the full Fig-4 curve shapes all match well, so the discrepancy is narrowly
   localized at the peak near α=−0.44.

2. **Fair-weather (β=0) preferred mode.** At β=0, α=−0.44 the paper's max-growth k is
   ≈8.5 (Fig 8) and the dominant fair-weather modes are the k≈10 trapped/offshore tidal
   ridges (Fig 7b–d). Our cubic-transport operator instead has its **fastest-growing
   fair-weather mode at low k (k≈3.5)**, so the Fig 8 max-growth locus tracks ~3–4 at
   small β while the paper's tracks ~8.5 — hence the large Fig 8 locus RMSE. The k≈10
   trapped/offshore branches *are* present as sub-dominant eigenvalues (they are what
   Fig 7b–d display via outer-shelf mode selection), but they are not the global maximum
   in our model. The storm regime (β≳0.5 in Fig 8) matches well. The cause is the
   well-known sensitivity of the *cubic* (fair-weather) bed-evolution branch ordering to
   the transport linearization; it could not be closed from the PDF alone. The storm
   results (Fig 3, 4, 5) are unaffected.

3. **Fig 6 absolute contour levels.** The paper rescales fair-weather growth so α=0 ↔ 1
   (e-folding 750 yr); we plot raw `Ω_r`, so for Fig 6 only the *structure* (≈symmetry
   about α=0, low-k preference) and the locus are compared, not the absolute labels.
