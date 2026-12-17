# Numerical-correctness review: `cuspmodel/core.py`, `model.py`, `diagnostics.py`

Reviewer key: `numerics`. Date: 2026-10-09.
Scripts: `review/numerics/` (run each from the project folder, e.g. `python3 review/numerics/t04_timestep.py`).
Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was modified. `python3 -m pytest tests -q`: 12 passed before and after.

## Verdict

The kernels do what their docstrings say in the default configuration. I found no arithmetic error in the particle motion on a plane beach, in the footprint routines, or in the sediment bookkeeping of the single-grain model. Sediment is conserved to round-off in every configuration I tried except the one that is documented not to conserve.

The serious finding is not a coding slip. The default smoothing (`relax`, theta = 1) flattens a 5 x 5 patch once per particle step whatever the amount exchanged, so the time step sets the strength of bed diffusion. Halving the time step with the lag held fixed leaves the horn count unchanged but slows cusp growth by a third, and at the low end of the published alpha range it decides whether cusps form at all. Scaling theta with the time step removes the dependence, which identifies the cause.

Seven smaller defects are demonstrable; none changes a headline number in the stored reproduction results.

## Findings

### N1 (major). Growth rate, relief and the alpha threshold for cusps are set by the time step

Where: `core.swash_cycle` (calls `footprint_change` once per particle step whenever `amount != 0.0`), `core.footprint_change` mode 3, `model.Params.dt` / `theta`.

Mode 3 returns `dz = amount/n - theta * residual`. The flattening term does not depend on `amount`: an exchange of 1e-300 m moves exactly as much sediment as one of 1e-2 m (`t05_footprint.py`: 0.12157 m-cells in both cases). So the bed is diffused once per particle step, and the number of steps per cycle is proportional to 1/dt.

Ensemble, 24 seeds, 62 x 292 cells, x_swash = 2.2 m, lag held at 0.04 s (`t04_timestep.py`), mean +/- standard error:

| dt (s) | lag_steps | horns at 200 | relief at 200 (m) | cycles to relief 0.3 Hs | swash net at 200 (m2/m) |
|---|---|---|---|---|---|
| 0.08 | 0.5 | 8.50 +/- 0.10 | 0.259 +/- 0.010 | 66 +/- 2 | 0.0123 |
| 0.04 (default) | 1 | 8.08 +/- 0.13 | 0.187 +/- 0.004 | 85 +/- 2 | 0.0171 |
| 0.02 | 2 | 8.17 +/- 0.16 | 0.142 +/- 0.003 | 115 +/- 3 | 0.0225 |
| 0.01 | 4 | 8.25 +/- 0.17 | 0.087 +/- 0.003 | 237 +/- 15 (19 of 24 seeds; 5 never within 400) | 0.0383 |

The horn count at 200 cycles is insensitive to the time step. Relief, formation time and the swash-zone budget are not, and they do not converge as dt goes to zero.

Cause, by two controls:
- theta scaled with dt (16 seeds, `t08_comb_and_theta.py`): dt 0.02 with theta 0.5 gives 82.5 +/- 3.0 cycles and relief 0.191; dt 0.01 with theta 0.25 gives 80.3 +/- 2.8 and 0.194; the default gives 83.4 +/- 2.4 and 0.184. The dependence is gone.
- `smoothing="plane"` (amount-limited fill/shave): 53.8, 53.8, 51.9 cycles at dt 0.04, 0.02, 0.01. No dependence.

Consequence for existence of cusps (8 seeds, 800 cycles, `t04c_threshold_vs_dt.py`):

| alpha | dt 0.04 | dt 0.02 | dt 0.01 |
|---|---|---|---|
| 0.007 | relief 0.068 m, 7 of 8 seeds form cusps | 0.004 m, 0 of 8 | 0.003 m, 0 of 8 |
| 0.010 | 0.203 m, 8 of 8 | 0.152 m, 8 of 8 | 0.004 m, 0 of 8 |
| 0.013 | 0.230 m, 8 of 8 | 0.213 m, 8 of 8 | 0.158 m, 8 of 8 |

So the "no cusps at very small alpha" boundary and the formation-time curve of Fig. 2, the cycles-to-appearance of Fig. 3 and the particle-spacing curve are properties of the pair (dt, theta), not of alpha alone. The stored `sensitivity.json` already shows the trend with three seeds (`dt|0.5`: 130, 125, 115 cycles against 90, 100, 80).

Related facts about the relax rule (`t04b_lag_and_relax.py`, `t02_conservation.py`, stored `sensitivity.json`):
- After 50 cycles one flattening moves a median of 2.3 times the volume the particle exchanged in that step; after 200 cycles 4.0 times (mean 6.0).
- Footprint R = 3 leaves relief 2 to 4 mm at 200 and 400 cycles (stored `sensitivity.json`), R = 4 leaves 1.4 mm at 300 cycles: no cusps. The papers report spacing independent of footprint size.
- The repose rule is almost inert: default and repose-off beds are bit-identical until cycle 84 (seed 1), relief at 400 cycles 0.198 against 0.197, and the stored formation times are 90/100/80 cycles at every angle from 20 to 35 degrees and with the rule off. The published lengthening of formation time at lower repose angles cannot appear.

The implementation choice is described accurately in `model.py`; what is missing is the statement that dt is then a physical parameter. Suggested fix: make the flattening fraction a rate per unit path length, for example `theta_step = 1 - (1 - theta) ** (step_length / dx)`, or tie it to the exchanged amount; then repeat the dt test. Until then report formation times and the alpha threshold as calibrated through dt, and keep horn count and spacing as the time-step-robust results.

### N2 (minor for the present experiments, grows with run length). Two-fraction repose transfer moves bed level without the sediment

Where: `core.repose_sweep`, `two=True` branch, `eb = e if e < 0.9 * T else 0.9 * T`.

The bed moves by `e`; the active layers move by `eb`. When a transfer exceeds 90 % of the donor's active layer the bed level and the book-kept column disagree. Per-fraction inventories still close, so `inventory_error()` and the 60-cycle test do not see it.

Unit case (`t12_repose_two_fraction.py`): a 0.30 m spike over a 0.02 m active layer drops 0.227 m in bed level while its sediment column loses 0.020 m.

Model runs, mismatch = (h - h_initial) - change of (active layer + substrate):
- Default physics, neutral grains, 2000 cycles: first non-zero at cycle 210 to 510; maximum 3.0, 5.6, 6.3 cm for seeds 1, 2, 3; 595 of 18104 cells off by more than a micron for seed 2. With `repose_deg=0` the mismatch is 7e-13 m, which attributes it to this branch.
- Reference setting of `experiments/exp2f.py`, seeds 1 to 5 (`t12b_repose_2f_reference.py`): zero at 200 cycles; at 600 cycles up to 2.9 cm, 2 to 72 cells off by more than 1 mm, at most 1 cell of 2336 inside the 0.5 to 0.95 S band that E8 reads. At 800 cycles up to 79 cells.
- Non-default smoothing at 400 cycles: 0.38 m (`plane`), 0.29 m (`constant`), 3 cm (theta 0.1).

Suggested fix: cap `e` itself at what the donor's active layer can supply, or exhume from the substrate before the transfer (`restore_cell` on the donor), so elevation and sediment move together. Add the bed-level/column identity to the tests at 600+ cycles.

### N3 (minor). The lag is 1.5 steps from where the capacity changed, and "same lag" time-step tests do not hold it fixed

Where: `core.exchange_cell` (`xe = xn + lag * u`), `model.Params.lag_steps` comment, `experiments/repro_coco.py` `dt` group.

The bed change of the step x -> xn is applied at `xn + lag*u`. Measured from the step mid-point, where the change belongs, the offset is `(dt/2 + lag) * u`: 0.06 u at the default, 0.05 u when dt is halved with `lag_steps` doubled.

Net swash-zone gain after one cycle on the plane beach, 6 seeds (`t04b_lag_and_relax.py`):
- lag 0.04 s: 3.50e-4 (dt 0.08), 1.96e-4 (default), 1.66e-4, 1.54e-4, 1.48e-4 m2/m (dt 0.005). The default is 32 % above its own small-dt limit.
- offset from mid-point held at 0.06 s (`lag_steps` 2.5, 5.5, 11.5): 2.19e-4, 2.24e-4, 2.30e-4.

Suggested fix: define the lag from the step mid-point (`xe = 0.5*(x+xn) + lag*u`), or document the half step, and use `lag_steps = 1.5*(dt0/dt) - 0.5` in time-step tests.

### N4 (minor). First-order kinematics add 1 to 2.5 % kinetic energy on developed beds

Where: `core.move_particle` (slope taken at the start of the step for the whole step).

Plane beach: exact. Excursion, round-trip time and return speed agree with theory for slopes 2 to 20 degrees, speeds 1 to 7 m/s and four time steps; worst exit-energy error 4e-13 (`t01_kinematics.py`).

Curved beds, bed frozen:
- Alongshore-uniform concave profile (h = plane + 0.03 (x - x_sw)^2): exit speed^2 / launch speed^2 - 1 = +1.77 %, +0.86 %, +0.46 %, +0.25 % at dt 0.04, 0.02, 0.01, 0.005. Convex (-0.015): -1.28 %, -0.58 %, -0.32 %, -0.16 %. First order in dt.
- Developed model beds, 6 seeds, 4000 particles (`t01b_energy_budget.py`), excess of dt 0.04 over dt 0.00125: +1.4 points at 50 cycles, +2.2 at 100, +2.5 at 200, +1.6 at 400, +1.2 at 800.

Capacity goes as speed squared, so this is a spurious export from the swash zone of 0.5e-4 to 1.0e-4 m2/m per cycle, a quarter to a half of what the lag rule imports on the plane beach (1.96e-4). It bears on the Fig. 5 magnitude, which was used to choose the lag. Consistent with it, the `plane`-smoothing swash budget at 200 cycles goes -0.126, -0.075, -0.051 m2/m at dt 0.04, 0.02, 0.01.

Two things are properties of the published equations rather than of this code, and I record them only as notes: the dt -> 0 limit on Coco's eq. 8 surface is still +0.28 % (eps 0.1) and +0.45 % (eps 0.25), because g sin(beta_x), g sin(beta_y) evaluated per cell is not a gradient field; and sin(beta) applied to the horizontal coordinate makes a particle climb 1/cos(beta) times u0^2/2g (1.5 % at 10 degrees).

Suggested fix: a mid-point (second-order) evaluation of the slope, or state the size of the error next to the Fig. 5 comparison.

### N5 (minor). Wrong root when a particle would turn round inside its entry step: it sticks at the boundary

Where: `core.move_particle`, `if 0.0 <= ta < t1: t1 = ta`.

On the entry step `xn` is set exactly to `x_sw`, so `c0 = 0` and `ta = (u - |u|)/ax = 0` for u > 0. If the particle would return within the rest of the step (u < ax * t_left / 2, 0.034 m/s on the 10 degree plane), the code takes t = 0, flags a crossing with u still positive, parks the particle at `x_sw - 1e-12`, and repeats for ever.

Evidence: `t11_crossing_root.py`, 200000 random steps: 69249 crossings, 2747 wrong, all 2747 of this type, none other; no missed or false crossings. `t01_kinematics.py`: with `u_rand = 1.0`, 4 of 40 cycles ran to `max_steps` = 20000 and 4 particles were cut off. Not reachable with `u_rand <= 0.8` (minimum speed 0.5 m/s; maximum steps 235, none cut), so no stored result is affected.

Suggested fix: when `c0 == 0` and `u > 0` take the positive root `2u/ax`; equivalently require `ta > 0` in that case.

### N6 (minor). `launch="comb"` makes the pattern migrate alongshore with no alongshore forcing

Where: `core.swash_cycle` (particles updated in index order, bed updated immediately) with `model.CuspModel._launch` comb positions, which are in ascending y.

v_mean = 0, cycles 100 to 400 (`t08_comb_and_theta.py`, `t08b_comb_order.py`):
- comb, as coded (ascending y): drift -0.0671 +/- 0.0029 cm/cycle, 36 of 36 seeds negative; 0.67 m per 1000 cycles.
- same comb, particles updated in descending y: +0.0665 +/- 0.0029.
- same comb, shuffled order: -0.0001 +/- 0.0019.
- default random launch: -0.0011 +/- 0.0019 (48 seeds).

The default is clean, and no experiment uses the comb. It matters if anyone switches to the comb for a migration or oblique-wave study. Suggested fix: permute the particle order each cycle in `_launch`.

### N7 (minor). The angle of repose is not enforced outside the default smoothing

Where: `core.repose_sweep` (`for sweep in range(8)`, window R+1 round the exchange cell only).

Largest neighbour step and count of pairs more than 1 % over the limit at 400 cycles, 12 seeds (`t06b_repose_enforced.py`, `t06c_repose_global.py`):
- default relax: 8 +/- 3 pairs, worst 1.2 times the limit.
- relax with repose 20: 81 pairs, 2.4 times.
- `plane`: 1330 pairs, 4.0 times on average (4.6 times in seed 1: 0.267 m over one 0.1 m cell, 69 degrees). One further call at that pair makes 359 transfers and still leaves 1.33 times the limit.
- `constant`: 2000 pairs; `pyramid`: 2040; theta 0.1: 658; footprint 1: 1170.

Adding a fully converged whole-grid pass after every cycle changes none of horns at 200 or 400, relief, or formation time beyond the standard error in any of the seven configurations, so the stored sensitivity numbers stand.

The sweep order (j ascending; neighbours +i, -i, +j, -j) is not mirror symmetric: a symmetric spike sends 0.279 to +j and 0.201 to -j, 0.47 landward and 0.26 seaward (`t03b_chirality.py`). No pattern drift follows from it: seven configurations, 48 seeds each, all within 1.3 standard errors of zero.

Suggested fix: iterate to convergence (or a much larger cap), and alternate the sweep direction.

### N8 (minor). `peakedness` is not a measure of cusp development as coded

Where: `diagnostics.peakedness`.

`2 * sum(k P^2) / (sum P)^2` omits the wavenumber increment, so it has units of cycles per metre (`t07_diagnostics.py`):
- pure sinusoid of any amplitude: exactly 2 k0. 0.274 for 4 cusps in 29.2 m, 0.548 for 8, 0.822 for 12; identical at amplitude 1e-6 m and 0.1 m.
- white-noise bed: 2/L. 0.138, 0.069, 0.034, 0.017 for L = 14.6, 29.2, 58.4, 116.8 m.
- 2 mm undulations 7 to 15 m long score 0.12 to 0.24, the published "well developed" level.

In the stored results: `fig3.json`, `u_rand` 0.6 and 0.8, relief 5 to 18 mm (no cusps), `qp_200` = 0.217, 0.063, 0.264, 0.109, 0.050, 0.241, against 0.13 to 0.19 for developed cusps; `fig2.json` `n_qp_0p2` is `None` for 6 of the 15 runs with alpha >= 0.007 and ranges from 15 to 560 cycles for the rest. The flat-bed value of 0.069 sitting near the published 0.05 is a consequence of L = 29.2 m. The docstring's "comparable between runs of this code" holds only at fixed domain length and spacing.

Suggested fix: do not use Q_p thresholds as a development criterion; if it is kept for Figs 6 to 8, multiply by L (Goda's dimensionless form), use a smoothed spectrum, and gate it on relief.

### N9 (minor). Mid-point of a strip step that straddles the periodic seam

Where: `core.exchange_cell`, `ye = ... else yn_wrapped`.

The code falls back to the end point. 4 of 6 hand-built straddling steps go to the wrong column (`t03c_seam.py`); the same step across an interior cell edge is right. It breaks exact translation invariance: launch positions shifted by 37 cells give a bed that differs from the shifted bed from cycle 1 to 6 on (2e-4 to 8e-4 m, at the seam of one run or the other; 6 seeds).

It is statistically invisible: 240 seeds, across-seed variance at columns 290, 291, 0, 1 is 0.98 to 1.04 of the mean; distance from the seam to the nearest horn 0.950 +/- 0.040 m against 0.945, 0.945, 0.903 at three interior references (`t10_seam_statistics.py`). Suggested fix: `ye = (y + 0.5*dy) mod Ly` with the unwrapped displacement.

### Notes (robustness, no result affected)

- **N10. `horn_positions` has no absolute threshold.** Correct on every synthetic bed with real horns: 3 to 20 sinusoidal horns in three phases including a crest on the seam, 8 Gaussian horns with one on the seam, and unchanged by a 0.5 m bar plus a quadratic profile. On featureless beds it returns about 16 "horns" (range 12 to 22 over 200 white-noise beds of 1 micron), a spacing of 1.0 S. Stored counts of that kind: `sensitivity.json` `footprint|3` (relief 2 to 4 mm, 10 to 14 horns), `fig2.json` alpha 0.002 (1 mm, 9 to 13), `thesis53.json` S = 1.0 (18 to 26), `wf_checks.json` slope 14 (11 to 14). `plot_repro.fig_scaling` filters on relief; the JSON does not. Positions are reported at the left cell edge (mean error -0.050 m). Minor crests lower than 0.25 sd above the mean are dropped (8 crests count as 4 when alternate ones are 10 % of the height).
- **N11. Landward edge.** A particle reaching the last row has u set to zero and dumps its load there: exit energy 0.60 of launch with the edge at 3.3 m, and 7 to 11 cm of deposit in the last three rows after 30 cycles. Not reached in the experiments: most landward row visited in 2000 cycles of the FIG9 preset is 49 of 61 (4.95 m; it was 40 until cycle 400). A warning when the last rows are visited would be cheap.
- **N12. `drop_on_cutoff=False` destroys sediment**: mean bed level -4.1 cm in 100 cycles at `cycle_factor` 0.8. Not used. The comment in `step_cycle` ("sediment is conserved") is untrue for that option.
- **N13. No guard on `footprint_R`.** R > 5 overruns the 121-element work arrays in nopython mode (not executed); 2R+1 > ny repeats columns (ny = 4, R = 2: 25 entries, 20 distinct cells).
- **N14. `expo_samealpha|5.0` in `sensitivity.json` is a blow-up** (relief 87087 to 368254 m). I reproduce it (relief 535 m after 60 cycles, volume still conserved to 3e-10, 5 particles cut at 20000 steps). It is a parameter regime, not a kernel fault, but the rows should not sit in the results unflagged.

## Checked and found correct

- `move_particle` on a plane beach: exact excursion, period and return speed (above). Crossing-time root correct in all 66502 genuine cases other than N5, with both signs of bed slope.
- `footprint_change`: 16000 random cases, R 0 to 5, footprints truncated at either cross-shore edge and wrapping the seam. Conservation to round-off in all four modes (worst absolute error 6e-15 m). Plane residuals equal a full `numpy.linalg.lstsq` fit. Mode 0 fill/shave equals a bisection water-fill to 4e-13 of the amount. Mode 3 with theta = 1 leaves truncated footprints planar to 3e-17.
- `repose_sweep`: volume conserved to 1.4e-14 over 3000 random calls including seam and edge centres; terminates.
- `swash_cycle` conservation: maximum volume error 1.5e-11 (of 9896) over 2000 cycles and at most 4e-11 for alpha up to 0.10, exponent 4, exponent 5 with rescaled alpha, ny = 30, R = 4 and 5, launch at 23, 45 and 67 degrees, `u_rand` 0.8, all four smoothing modes, repose off and at 10 degrees, `deposit_at_mid`, lag 0, `cap_limit`, surf modes 1 and 2, comb launch, and `cycle_factor` 0.8 and 1.0 with `drop_on_cutoff=True`. No particle trapped or cut off in the default runs (maximum 191 steps per cycle).
- Mirror symmetry: a run with mirrored launch gives the mirror-image bed to 1e-14 m over 100 cycles in the default configuration and with oblique launch; it holds exactly until the repose rule first fires in the other modes. Statistics under v_mean -> -v_mean, 160 seeds per sign at 0.44 m/s: drift +0.1330 and -0.1301 cm/cycle (sum 0.2 standard errors), horns 7.69 and 7.70, relief 0.2124 and 0.2116.
- Determinism (same seed, bit-identical), flow accumulators and per-cycle metrics are passive, `h0` is copied.
- `cusp_metrics`: `lam_fft`, `lam_acf`, `lam_count` exact for 3 to 20 sinusoidal horns; `lam_fft` and `lam_acf` stay at 3.65 m with cell noise equal to the cusp amplitude, `lam_count` falls to 2.81 m.

## Scripts

| Script | Covers |
|---|---|
| `t01_kinematics.py`, `t01b_energy_budget.py`, `t11_crossing_root.py` | N4, N5, N11, plane-beach exactness |
| `t02_conservation.py`, `t09_misc.py` | conservation, extremes, N12, N14 |
| `t03_mirror.py`, `t03b_chirality.py`, `t03c_seam.py`, `t03d_oblique_mirror.py`, `t10_seam_statistics.py` | mirror and translation symmetry, N7 (order), N9 |
| `t04_timestep.py`, `t04b_lag_and_relax.py`, `t04c_threshold_vs_dt.py`, `t08_comb_and_theta.py`, `t08b_comb_order.py` | N1, N3, N6 |
| `t05_footprint.py` | footprint routines, N13 |
| `t06_repose.py`, `t06b_repose_enforced.py`, `t06c_repose_global.py` | N7 |
| `t07_diagnostics.py` | N8, N10 |
| `t12_repose_two_fraction.py`, `t12b_repose_2f_reference.py` | N2 |

`t03d_oblique_mirror.py` imports `review_numerics_helpers.py` from the same folder. The ensembles use 6 worker processes. `scipy` is broken in this Python environment (import error in `scipy.sparse`); none of the scripts need it.
