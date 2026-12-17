# A 1-D impulse model of coastal foredune height

From-scratch reimplementation of:

> Goldstein, E. B., and L. J. Moore (2016), *Stability and bistability in a
> one-dimensional model of coastal foredune height*, J. Geophys. Res. Earth
> Surf., 121, 964–977, doi:10.1002/2015JF003783.

Implemented purely from the paper PDF (no original/third-party code). The model
treats foredune height as a 0-D variable that **grows continuously** (logistic)
between storms and is **eroded instantaneously** at discrete storm times. The
combined system is an impulsive differential equation analyzed as a 1-D
stroboscopic (Poincaré) map; its fixed points are equilibrium dune heights and
saddle-node (fold) bifurcations of the map create a bistable regime.

## Files
- `model.py` — growth solution, both erosion variants, the stroboscopic map,
  fixed-point/stability finder, bifurcation/stability helpers, time-series.
- `reproduce_figures.py` — regenerates each figure into `figures/` and overlays
  our model on the digitized published data, printing agreement metrics.
- `digitized/` — digitized published curves/boundaries (+ `README_digitization.md`).
- `figures/` — generated `*_comparison.png` overlays.

Run: from inside `1d_dunes/`, `../.venv/bin/python reproduce_figures.py`
(self-check: `../.venv/bin/python model.py`). The full run takes ~2 min
(exit 0) and writes 15 comparison PNGs (one per in-scope figure/panel group).

## Equations implemented (paper numbering)

**Logistic dune growth (eq. 1)** — continuous between storms:

    dD/dt = r D (1 − D/Dmax)

with analytic solution `D(t) = D0 Dmax / (D0 + (Dmax−D0) e^{−r t})`.

**Storm erosion rule (eq. 2)** — genetic-programming fit to Long et al. [2014]:

    ΔD/D = (R/D) / ( C1 + (R/D)·((R/D) − C2) )

This is the curve plotted in Figure 1 (`erosion_fraction`).

**Nondimensionalization (section 2.4):** `D* = D/Dmax`, `t* = r t`,
`R* = R/Dmax`, `S* = S/r`; interstorm interval = `1/S*`.

**Growth map (eq. 3a / 9)** — logistic growth over one storm period:

    f(D*) = D* / ( D* + (1−D*) e^{−1/S*} )

**Erosion impulse (eq. 3b / 6)** — absolute drop applied to the pre-storm height
(numerator becomes `R*` after substituting `R/D = R*/D*`):

    ΔD* = R* / ( C1 + (R*/D*)·((R*/D*) − C2) )

**Stroboscopic map (eqs. 7–9)** — post-storm height after one period 1/S*:

    D*_{t+1/S} = f(D*_t) − R* / ( C1 + (R*/f(D*_t))·(R*/f(D*_t) − C2) )

**Threshold (Heaviside) variant (section 3.2):** ΔD* = 0 when R*/D* < 1
(no erosion in the collision regime); otherwise eq. 2.

**Fixed points & stability:** solve `step(D*) = D*` on [0,1] (dense scan +
bisection, plus the boundary points D*=0,1); a fixed point is stable iff
`|d step / dD*| < 1` (the genuine separatrix is the unstable root between the two
stable states).

## Parameter values and sources
| Quantity | Value | Source |
|---|---|---|
| Erosion coeffs, optimized | C1 = 8.8, C2 = 4.6 | eq. 2, "last cliff" GP fit |
| Erosion coeffs, upper envelope (max erosion) | C1 = 6, C2 = 4 | section 3.1 / Fig 4 |
| Erosion coeffs, lower envelope (min erosion) | C1 = 32, C2 = 7 | section 3.1 / Fig 4 |
| Post-storm floor (upper envelope only) | D* = 0.01 | section 3.1 |
| Growth rate range (dimensional) | 0.05 ≤ r ≤ 0.55 | Houser et al. [2015] |
| Max dune height (dimensional) | Dmax = 2–5 m | section 3.1 |
| Bifurcation slices | R* = 0.1, 0.3, 0.8 | Fig 3b–d |
| Time-series (basic/threshold) | R*=0.2, S*=3 | Fig 6 (separatrix D*=0.13) |
| Bottleneck time-series (threshold) | R*=0.4, S* = 0.1–2 | Fig 7 (onset ≈ 0.68) |

Note: the model is purely nondimensional; `r` and `Dmax` only set the physical
scale and do not affect the (S*, R*) results.

## Complete figure inventory (every paper figure / sub-panel)

| Paper fig/panel | What it shows | In scope? | Reproduced? | Output file | Metric |
|---|---|---|---|---|---|
| **Fig 1** | ΔD/D vs R/D fitted curve over Long et al. field scatter | Yes (fitted curve only) | Yes | `fig1_optimized_comparison.png` | RMSE 0.030 (3.0% of range) |
| Fig 1 (upper env.) | C1=6, C2=4 dashed envelope | Yes | Yes | `fig1_upper_comparison.png` | RMSE 0.048 (4.8%) |
| Fig 1 (lower env.) | C1=32, C2=7 dashed envelope | Yes | Yes | `fig1_lower_comparison.png` | RMSE 0.011 (1.1%) |
| **Fig 2a/b/c** | observed-vs-predicted scatter + 1:1 line (field data) | Partial — only the 1:1 line is "model" | 1:1 line drawn | `fig2_one_to_one_comparison.png` | n/a (no field testing data; scatter not reproducible) |
| **Fig 3a** | stability diagram (optimized), S*-R* | Yes | Yes | `fig3a_stability_comparison.png` | onset RMSE 0.09 S* (12% of onset span); fold RMSE 0.33 S* (1.9%) |
| **Fig 3b** | bifurcation, basic, R*=0.1 | Yes | Yes | `fig3b_R0.1_comparison.png` | resistant 2.3%; separatrix 3.0% |
| **Fig 3c** | bifurcation, basic, R*=0.3 | Yes | Yes | `fig3c_R0.3_comparison.png` | resistant 2.4%; separatrix 5.5% |
| **Fig 3d** | bifurcation, basic, R*=0.8 | Yes | Yes | `fig3d_R0.8_comparison.png` | resistant 3.7%; separatrix 10.5%* |
| **Fig 4a** | stability diagram, upper envelope (C1=6,C2=4) | Yes | **Yes (added)** | `fig4_stability_comparison.png` (panel a) | onset 2.5%; fold 1.0% (of S* axis) |
| **Fig 4b** | stability diagram, optimized (== Fig 3a) | Yes | Yes | `fig4_stability_comparison.png` (panel b) | onset 0.5%; fold 0.4% |
| **Fig 4c** | stability diagram, lower envelope (C1=32,C2=7) | Yes | **Yes (added)** | `fig4_stability_comparison.png` (panel c) | onset 0.4%; fold 0.5% |
| **Fig 5a** | threshold stability diagram | Yes | Yes | `fig5a_threshold_comparison.png` | 95.3% of space bistable (paper: almost all) |
| **Fig 5b** | threshold bifurcation, R*=0.1 | Yes | **Yes (added)** | `fig5b_R0.1_comparison.png` | separatrix RMSE 0.017 (1.7%) |
| **Fig 5c** | threshold bifurcation, R*=0.3 | Yes | **Yes (added)** | `fig5c_R0.3_comparison.png` | separatrix RMSE 0.008 (0.8%) |
| **Fig 5d** | threshold bifurcation, R*=0.8 | Yes | **Yes (added)** | `fig5d_R0.8_comparison.png` | separatrix RMSE 0.029 (2.9%) |
| **Fig 6a/b** | time series basic/threshold, R*=0.2, S*=3 | Yes | Yes | `fig6_timeseries_comparison.png` | basic separatrix D*=0.128 (paper 0.13) |
| **Fig 7** | threshold bottleneck time series, R*=0.4 | Yes | Yes | `fig7_bottleneck_comparison.png` | bistability onset S*=0.67 (paper ≈ 0.68) |

Every model-output figure and sub-panel is now reproduced. The full run writes
**15 comparison PNGs** (Fig 1 ×3, Fig 2 ×1 [3-panel], Fig 3a + 3b/c/d ×4,
Fig 4 ×1 [3-panel], Fig 5a ×1, Fig 5b/c/d ×3, Fig 6 ×1 [2-panel], Fig 7 ×1),
exits 0, and takes ~120 s.

\* The Fig 3d separatrix and the onset boundaries are near-vertical curves
spanning a small range (the R*=0.8 separatrix rises ~0 → 0.5 over S* ≈ 0.8–1.4;
onset boundaries span only S* ≈ 0.5–1.2). For such steep/short features a
±1-pixel digitization error inflates the percentage-of-feature-span metric even
though the curves visually coincide and the topology/fold locations match.
Absolute errors are small (≤ 0.1 in S* and ≤ 0.1 in D*); Fig 4 onset/fold are
reported relative to the full 20-unit S* axis (all ≤ 2.5%).

## Assumptions / choices made
- **Erosion impulse numerator = R\*** (eq. 6): the fractional rule (eq. 2)
  multiplied by D\* and substituting R/D = R\*/D\* gives a numerator of R\*
  (not R\*/D\*). Confirmed against eqs. (3b), (6), (7) on PDF p. 5.
- **Upper-envelope floor D\* = 0.01** applied only to the upper coefficient set
  (paper §3.1), implemented via `floor=True`; basic/lower/optimized use a 0 floor.
- **Counting grid:** stability diagrams call the fixed-point finder at
  `n_grid=1001` (vs the 4001 default used for precise root location). This only
  changes 0.3% of cells, all right at the boundary, and roughly halves runtime.
- **Fig 2:** reproduced only as the 1:1 perfect-prediction line; the
  observed-vs-predicted scatter requires the raw Long et al. [2014] testing data,
  which is not in the paper, so no point-by-point comparison is possible.
- **Fig 5b–d / Fig 4 digitization:** boundaries/separatrices were extracted
  automatically from the rendered MATLAB panels (color thresholding +
  contiguous-run / binned-median analysis), see `digitized/README_digitization.md`.

## Reproduced behaviors (qualitative landmarks, all matched)
- Erosion curve peak ΔD/D = 0.75 at R/D ≈ 3.0 (Fig 1).
- Bistable region: single resistant state at low S*, single overwash-flat at
  high S*+R*, bistable wedge between (Fig 3a / 4b topology).
- Coefficient sensitivity (Fig 4): the bistable (white) region **shrinks** for
  the upper envelope (4a) and **expands toward lower S*** for the lower envelope
  (4c), matching the paper's statement that boundaries move but bistability
  always exists.
- Fold onset of bistability: R*=0.1 → S*≈0.7–0.75 (paper 0.75);
  R*=1.0 → S*≈0.59–0.60 (paper 0.61). Resistant-dune disappears at the right
  fold: R*=0.1 → S*≈19.7, R*=0.3 → S*≈5.3, R*=0.8 → S*≈1.4 (match Fig 3b–d).
- Two attractors at R*=0.2, S*=3: D*=0.021 (overwash) and 0.903 (resistant),
  separatrix D*=0.128 — "effectively identical" to Durán & Moore [2015]
  (D*≈0.05 and 0.8–1) per the paper.
- Threshold model: resistant state pinned at D*=1 everywhere; separatrix → R*
  as S* grows (Fig 5b/c/d asymptote to 0.1 / 0.3 / 0.8); almost the entire
  parameter space is bistable (Fig 5a, 95.3%).
- Critical slowing down / "ghost" of the fold: trajectory for S*=2 (near the
  R*=0.4 onset S*≈0.68) lingers in a long transient bottleneck before escaping
  to the resistant state (Fig 7).

## What did not match perfectly
- Nothing failed at the model level — every model-output figure/panel reproduces
  to within a few percent of data range (smooth curves), or to the correct
  regime topology with matching fold locations (stability diagrams).
- The only elevated percentage metrics (Fig 3d separatrix 10.5%, Fig 3a onset
  12%) are artifacts of digitizing near-vertical curves over a short feature span,
  not model discrepancies — absolute errors stay ≤ 0.1.
- Fig 5d's published separatrix at very low S* (S* ≲ 1.5) is steep with sparse
  dashes, so those few digitized points are approximate; the model curve passes
  through the steep rise correctly and the plateau (→ 0.8) matches to ~3%.
