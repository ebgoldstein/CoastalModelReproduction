# Review of the two-grain-size extension (core2f.py, strat.py, model2f.py)

Reviewer key: `twofraction`. Date: 2026-10-09.
Scope: `cuspmodel/core2f.py`, `cuspmodel/strat.py`, `cuspmodel/model2f.py`, read against `research/physics.md` and
`research/observational_targets.md`. Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was changed.
All scripts and their outputs are in `review/twofraction/`; run them from the project folder.

Standard test domain unless stated: `Params(nx=62, ny=292, x_swash=2.2)` (the FIG9 preset), default smoothing
("relax", theta = 1), lag_steps = 1, 30 degree repose, La = 0.02 m. "Reference rules" means
overpass = 3, trap = 3, exch = 0.2, thr = 0.05, fc0 = 0.5. dfc = surface coarse fraction on horns minus bays
(`diagnostics.sorting_metrics`, rows 0.2-0.9 S). dt0 = 0.04 s.

## 1. Verdict in brief

What holds:

- **Neutral limit.** Bed bit-identical to the single-grain model and composition constant to 1.4e-14 in all 8
  combinations of smoothing mode (relax, plane, constant, pyramid) and deposit_at_mid (True, False), and in 9 further
  configurations (repose 15 degrees, cycle cut-off, surf_mode 2, cap_limit, lag_steps 2, exponent 2.5, theta 0.3,
  footprint_R 3). On a non-uniform bed the fractions are passive tracers: label swap (fc and 1 - fc) agrees to 3e-14,
  linear superposition to 1.5e-14.
- **Per-fraction budgets on mixed beds.** 51 extreme settings (fc0 0.02 and 0.98, La 2 mm, exch 1, thr 0.5,
  overpass 20, trap 20, infil 0.9, alpha 0.05 and 0.2, all smoothing modes, repose 15 degrees, cut-off, nz 2-8):
  relative budget error at most 3e-13, most negative thickness -2e-18 m, fc inside [0, 1], active layer equal to La
  to 2e-16 after every cycle. Stack overflow and underflow are accounted for by the budget terms. The exceptions
  are the five cases listed under F11 and F12 (take() guard, drop_on_cutoff = False, a 4-layer stack).
- **No sorting from bookkeeping alone.** Neutral rules with random initial composition, and exch alone, give
  dfc = 0.000 (4 seeds, 1500 cycles). mob = 2 and mob = 0.5 give exactly opposite contrasts (+0.156, -0.156), as label
  symmetry requires.
- **No grid-scale sorting pattern.** Even with overpass = trap = 20 the composition pattern sits at the cusp
  wavelength; 0.3-0.7 % of the alongshore fc variance is at wavelengths below 1 m.
- **Active-layer thickness.** dfc is insensitive to La: 0.081, 0.082, 0.082, 0.085, 0.090, 0.095 for
  La = 2.5 mm, 5 mm, 1 cm, 2 cm, 4 cm, 8 cm (seed s.d. 0.015).
- **Infiltration calibration.** On a clean coarse plane beach the water left after one swash is 0.899, 0.696, 0.097
  for infil = 0.1, 0.3, 0.9.

What does not hold (details in section 2):

| ID | Severity | One line |
|---|---|---|
| F1 | critical | Pure-coarse bed (fc0 = 1) with exch > 0 under the default smoothing: per-fraction budget and fc diverge exponentially from about cycle 110; with infil > 0 the bed is corrupted too |
| F2 | major | Angle-of-repose transfer book-keeps at most 0.9 of the donor's active layer: bed level and sediment column drift apart by 6 cm in 570 cells after 2000 default cycles |
| F3 | major | exch is a fraction per particle step, so the gross exchange scales with the number of steps; halving dt cuts dfc by 29 % on a fixed bed |
| F4 | major | The competence threshold does not stop coarse entrainment on fines-poor beds (89 % of sub-competence erosion is coarse at fc0 = 0.9) and never changes the bulk transport |
| F5 | major | The horn-bay contrast is a decaying transient; in the reference setting it halves between 500 and 3000 cycles and has reversed sign by 6000 |
| F6 | note | The sign of dfc is set directly by the entrainment mobility ratio; "overpass = 3" makes coarse grains about 3 times more mobile than fines on any bed with more than 30 % fines |
| F7 | note | The plane-fit smoothing moves 5.5 times more sediment than the particles deposit and carries composition unselectively; the horn-bay coarse budget is a small difference of two large terms |
| F8 | note | Grain size reaches the morphology only through infil; with infil = 0 the bed is bit-identical for any grain parameters, and infil is inert when bulk fines exceed lam_c |
| F9 | note | Infiltration on a clean coarse bed has no equilibrium short of the repose angle: swash +0.53 m3/m, seaward edge -0.66 m, cusps gone, bed static after 1500 cycles |
| F10 | note | The surf strip acts as a composition reservoir; cross-shore sorting depends on La by a factor of 3 |
| F11 | minor | take() gives up silently after 1000 sub-steps (single removals above 500 La) |
| F12 | minor | Assorted edge cases and mis-descriptions (no input checks, unused gp[11], fc_noise, fc_base, inventory_error on pure beds, drop_on_cutoff = False) |
| F13 | note | The bulk model is not converged in the time step (spacing 2.5 S at dt0, 3.4-4.1 S at dt0/2), which limits any time-step test of sorting |

## 2. Findings

### F1 (critical). Pure-coarse limit with gross exchange diverges

Where: `core2f.take()` (the two caps), the smoothing pool in `swash_cycle_2f` block (1), and the load split
`Lf0 = load - lc` in blocks (2) and (3).

Evidence.

- `fc0 = 1.0, exch = 0.2` (also 0.05 and 0.3), default smoothing: coarse budget error passes 1e-7 m at cycle 110
  and is 1e41 m at cycle 400; fc ranges to 7e15 (`t1c_blowup.py`).
- The configuration of the repository test `test_single_fraction_limits_reproduce_baseline`
  (`Params(seed=5, ny=150)`, fc0 = 1, sel_dep 3, mob 0.5, overpass 3, exch 0.2): fine thickness is already
  -3.4e-13 m at cycle 40 (the test's length), relative budget error exceeds 1e-10 at cycle 118, fc range is
  [0.46, 13.3] at cycle 160 and [0.018, 1399] at cycle 200 (`t7_misc.py` part A). The test passes because it compares
  only the bed, which does not depend on composition when infil = 0 (see F8).
- With infiltration the damage reaches the bed. Pure coarse, infil = 0.3: adding exch = 0.2 (which can only swap
  coarse for coarse) changes the bed by 2.6 cm at cycle 150 and 35 cm at cycle 300; mean water left is 0.288 against
  0.799 at cycle 200 (`t7_misc.py` part B).
- Not triggered in: plane or constant smoothing, relax with theta = 0.3 (400 cycles); fc0 = 0.999; mixed beds in
  which 3 % of cells have been stripped of fines (1500 cycles); fc0 = 0 (coarse quantities stay exactly zero);
  pure coarse without exch (1500 cycles).

Mechanism (confirmed by a seeded test, `dbg_fc1b.py`, `dbg_fc1c.py`: af = -1e-8 m everywhere, one cycle, neutral
rules: +1.10e-5 m of coarse sediment created, all of it by the smoothing block; none in constant mode; none with a
positive seed):

1. The load is stored as (total, coarse), so on a pure-coarse bed the fine load `load - lc` is round-off of either
   sign. Block (3) and the deposit branch then hand a negative fine thickness to the bed.
2. In `take()`, `if ef > af: ef = af; ec = a_ - ef` is meant to cap the fines taken at what is available. When
   `af < 0` it instead moves the cell's whole negative fine thickness into whatever is being taken, however small
   the amount, so the coarse fraction of the take can be far above 1.
3. In the smoothing pool, `fpool = pool_c / pool`. With theta = 1 a patch that was re-graded on the previous step is
   planar to round-off, so `pool` is of order 1e-17 m while `pool_c` holds the swept-up negative fines. The
   receivers get `fpool * r`, and the sum of positive r equals `pool` only to absolute round-off, so a finite share
   of the negative thickness is created or destroyed. It feeds back through (1).

Suggested fix (tested, `make_fix.py`, `t8_fix.py`): compute shares and caps in `take()` from
`max(ac, 0)` and `max(af, 0)`; floor `Lf0` at zero in the share formulas; give the receivers
`pool_c * r / sum(r > 0)`. With these the pure-coarse runs keep fc = 1 exactly for 1500 cycles (budget error
-7e-10 m) and exch no longer changes the bed under infiltration (1.6e-14 m against 7.8e-2 m at cycle 250).
Also extend the single-fraction test to run at least 300 cycles and to assert the budget and fc.

### F2 (major). Angle-of-repose transfer leaves the sediment column out of step with the bed

Where: `core.repose_sweep()` with `two=True` (`eb = e if e < 0.9 * T else 0.9 * T`), called from
`swash_cycle_2f`.

The bed moves by e but only min(e, 0.9 T) is moved between the active layers, and the donor is not topped up from
the substrate, so repeated transfers within one cycle run the donor's layer down. Per-fraction totals still close;
what breaks is the invariant that h - h_initial equals the change in substrate thickness.

Evidence (`t1b_column.py`, neutral rules, seed 3):

| configuration | cycles | cells off | largest mismatch | repose volume not book-kept |
|---|---|---|---|---|
| default, La 2 cm | 300 | 4 | 1.4 mm | 0.02 % |
| default, La 2 cm | 2000 | 570 | 6.1 cm | 9.5 % (8.1 of 85.4) |
| default, La 5 mm | 2000 | 1542 | 8.6 cm | 36 % |
| default, La 2 mm | 2000 | 2024 | 9.9 cm | 59 % |
| FIG1 preset (8 degrees) | 2000 | 2446 | 17.9 cm | 8.8 % |
| FIG5 preset | 2000 | 1224 | 11.2 cm | 17 % |
| repose 15 degrees | 2000 | 1625 | 13.9 cm | 1.2 % |
| plane smoothing | 300 | 1611 | 39 cm (part is stack underflow) | 0.3 % |
| lag_steps 2 | 300 | 211 | 5.2 cm | 0.2 % |
| deposit_at_mid | 300 | 293 | 3.4 cm | 6.6 % |

The repository test asserts this invariant to 1e-9 and passes only because it runs 60 cycles on a 150-cell domain,
before the cusps reach the repose angle.

Consequence: the stratigraphy is displaced vertically by up to several times La in a few per cent of swash cells,
so exhumed composition is wrong there. Surface composition is little affected in the cases tried (see the fix test).

Suggested fix (tested): make the transfer with `take(..., e, 1.0)` on the donor and add the result to the receiver.
Mismatch falls from 6.06e-2 m to 4.5e-14 m; the bed stays bit-identical; fc changes by at most 5e-3 (La 2 cm) or
2.6e-2 (La 5 mm) in single cells; dfc is unchanged to four decimals (0.0721).

### F3 (major). exch is a per-step fraction, so sorting depends on the number of particle steps

Where: `swash_cycle_2f` block (3), `X = exch * load[p]`; `GrainParams.exch`.

Evidence. Fixed-bed test (`t4b_frozen.py`): the bed of a default run at cycle 1000 is held fixed while the
composition evolves for 400 cycles from uniform fc0 = 0.5; only dt differs (lag time held at dt0).

| rules | dfc at dt0 | dt0/2 | dt0/4 | what scales |
|---|---|---|---|---|
| reference, exch per step | 0.0590 | 0.0416 | 0.0293 | exchange volume / deposit volume: 5.7, 11.4, 22.6 |
| reference, exch scaled with dt | 0.0590 | 0.0564 | 0.0524 | 5.7, 5.7, 5.7 |
| overpass 3 only | 0.1151 | 0.1037 | 0.0944 | smoothing volume / deposit volume: 6.4, 9.5, 14.0 |
| mob 2 only | 0.0769 | 0.0695 | 0.0636 | same |
| neutral, noise | -0.0005 | 0.0000 | -0.0001 | |

Free runs (4 seeds, 1500 cycles, `t4_sens.py dt`): dfc 0.085 (s.d. 0.015) at dt0, 0.027 (0.017) at dt0/2 and
0.022 (0.003) at dt0/4 with the shipped settings; but the morphology changes too (F13).

Because the step count per swash is about 4 S / dx, the same per-step exch also means a different exchange per
swash when dx or the launch speed changes (any excursion sweep).

Suggested fix: define the exchange as a rate, X = (1 - exp(-dt / t_x)) * load, with t_x a turnover time
(exch = 0.2 at dt0 corresponds to t_x = 0.18 s, about 16 turnovers of the load per swash). The residual 4-7 % per
halving then comes from the smoothing (F7).

### F4 (major). The competence threshold is not a threshold on fines-poor beds

Where: `swash_cycle_2f` (`below`, `m_eff = 0`, forced drop in block (3)); `take()` ("fines only while any remain").
Module docstring: "no coarse sediment is entrained and the coarse load is dropped".

Evidence (`t3_logic.py`, 500 cycles, thr alone):

| fc0 | thr | swash steps below competence | coarse share of erosion while below | share of the forced drop handed back as coarse |
|---|---|---|---|---|
| 0.5 | 0.05 | 7.4 % | 0.0 % | 0.0 % |
| 0.5 | 0.3 | 40 % | 1.6 % | 2.2 % |
| 0.7 | 0.5 | 64 % | 59.5 % | 85.0 % |
| 0.9 | 0.3 | 40 % | 89.1 % | 94.5 % |
| 0.98 | 0.3 | 40 % | 98.1 % | 99.1 % |

Once the active layer has run out of fines, the bulk rule still demands the erosion, so coarse sediment is entrained
below competence at the full rate, and the forced drop becomes a swap of coarse for coarse (12,600 m of pointless
exchange at fc0 = 0.9, more than the whole deposit volume). The rule therefore works as described only where fines
are plentiful, which is not where a competence limit matters. In addition the threshold never changes the bulk
transport or the bed (F8): below competence the load is kept at capacity by mining fines.

Also: thr = 0.05 is effectively off (dfc +0.005 against +0.236 for overpass alone); the band is about one cell wide.

Suggested fix: state the limitation in the docstring, or let the bulk capacity fall where the bed cannot supply
fines (which gives up bit-identity of the bed for thr > 0, by design); skip the forced drop when the bed returns
coarse.

### F5 (major). The horn-bay contrast is a transient, and its sign can reverse

Evidence (`t6_long.py`, 4 seeds, mean and seed s.d.):

| cycle | reference rules: dfc | r(elevation, fc) | overpass 3 only: dfc | relief (m) | spacing / S |
|---|---|---|---|---|---|
| 500 | +0.114 (0.009) | +0.82 | +0.263 (0.018) | 0.23 | 2.2 |
| 1500 | +0.085 (0.015) | +0.65 | +0.236 (0.020) | 0.26 | 2.5 |
| 3000 | +0.057 (0.022) | +0.38 | +0.192 (0.020) | 0.29 | 2.9 |
| 4500 | +0.002 (0.030) | -0.01 | +0.131 (0.038) | 0.44 | 3.4 |
| 6000 | -0.056 (0.031) | -0.43 | +0.096 (0.069) | 0.66 | 11.8 |

The contrast is set up while horns accrete and bays erode, then decays while the relief and spacing are still
roughly steady (500 to 3000 cycles), and in the reference setting changes sign as the cusps coarsen. A value quoted
at one cycle would be mistaken for a steady result. Report dfc as a time series with the cycle stated, with seed
spread, and say whether the morphology was steady.

### F6 (note). The sign of the contrast is an input

Evidence (`t4_sens.py rules`, 4 seeds, 1500 cycles): overpass 3 alone +0.236; mob 2 alone +0.156; mob 0.5 alone
-0.156; trap 3 alone -0.039; sel_dep 2 alone -0.034; thr 0.05 alone +0.005; exch alone 0.000; overpass + trap
+0.210; with exch 0.05, 0.2, 0.8 added: +0.136, +0.085, +0.039.

- The more mobile fraction at entrainment ends up on the horns; preferential deposition of coarse grains (sel_dep,
  trap) makes horns finer, not coarser.
- With f0 = 0.15, hide() is 0.28, 0.63, 0.87, 0.97 at fines fractions 0.05, 0.15, 0.3, 0.5, so overpass = 3 gives
  m_eff = 1.6, 2.3, 2.7, 2.9. It acts as a plain mobility ratio of about 3 on any bed that is not nearly pure gravel.
- physics.md (from Wilcock and Crowe) puts the coarse/fine transport ratio per unit surface fraction at 0.1-0.85,
  that is below 1 even on a sandy surface. To represent that, mob should be about 0.2-0.5 with overpass 2-3, which
  keeps m_eff below 1 and in this model gives finer horns. Coarse horns (target R4) are obtained only by making the
  coarse fraction the more mobile one.
- exch only damps the contrast.

### F7 (note). The smoothing operator dominates the lateral movement of composition

Evidence (`t3_logic.py`, reference rules, 500 cycles): deposit volume 11,206 m (summed cell thickness);
moved between cells by the plane-fit re-grading 62,127 m (5.5 times); gross exchange 59,547 m (5.3 times, 46 % of it
in the surf strip); repose 17 m. Net coarse thickness added to horn columns minus bay columns: particle exchange
+674 mm, smoothing -443 mm, gross exchange -137 mm, forced drop -7 mm, total +86 mm (unsorted expectation
fc0 times bulk = +79 mm).

The smoothing ratio is 4.9, 3.1, 2.3 for theta = 1, 0.5, 0.25 and 6.4 at dt0/2 (`t7_misc.py` part E). The size of
any sorting signal is therefore set by a numerical operator whose composition rule (donor mixture, unselective) is
a modelling choice, and it is the reason dfc still falls about 10 % per halving of dt without exch (F3 table).
Theta = 1 is also what makes pools reach round-off size in F1.

### F8 (note). One-way coupling

With infil = 0 nothing in the bed update reads the composition, so the bed is bit-identical to the single-grain
run for any grain parameters (checked for fc0 = 0.5 with sel_dep 3, trap 5, mob 0.5, overpass 5, thr 0.2, exch 0.3;
with La 2 mm; and with thr 0.9, exch 1, overpass 20, trap 20; `t2_neutral.py`). Consequences:

- Spacing, relief, formation time and their dependence on mixture are unchanged by construction unless infil > 0.
  Targets R6, R13, R14, R15 cannot be tested without it.
- `test_single_fraction_limits_reproduce_baseline` cannot fail.
- infil does nothing while the surface fines fraction exceeds lam_c = 0.35: water left 1.0000 at fc0 = 0.64 and
  0.5, 0.9997 at 0.66, 0.936 at 0.8 (infil 0.3). In the reference setting (fc0 = 0.5) with infil = 0.3 the mean
  water left stays at 1.000 for 3000 cycles and the swash volume differs from the infil = 0 run by less than
  0.01 m3/m: the switch is on but almost nothing happens.

### F9 (note). Infiltration on a clean coarse bed runs away

Evidence (`t5_infil.py`, fc0 = 1, infil = 0.3, no other rules): swash volume +0.30, +0.45, +0.53 m3/m at 500,
1000, 1500 cycles. By cycle 1500 the beach from the seaward edge to x = 3.05 m (0.85 m into the swash zone) has
been re-graded to the 30 degree repose angle (mean bed change -0.66 m at the seaward edge, +0.54 m at x = 3.05 m),
relief has fallen to 0.02 m, and the summary numbers do not change again to cycle 3000 (bed change under 1 cm per
50 cycles). Lost water never returns, the back-wash carries less than the up-rush, and the fixed surf strip is the
only source. At fc0 = 0.8 the effect is
mild (water left 0.94, swash +0.12 m3/m at 3000 cycles, cusps persist). The loss of cusps resembles the ridge of
Coco et al. (2004) at high conductivity, but the end state is set by the width of the surf strip and the repose
angle. State the cycle and the surf-strip width with any infiltration result.

### F10 (note). Surf strip as reservoir; cross-shore sorting depends on La

- Every particle picks up and sets down its whole load in the surf strip, where capacity is an imposed linear
  ramp. With trap = 3 or sel_dep = 2 alone the strip develops a gradient from fc 0.27 at the seaward edge to 0.67
  at the junction, and the base of the swash is coarse (0.63-0.65) while the top is not (0.48). A coarse "step"
  (target R3) would be a product of the loading strip.
- Swash base minus swash top surface fc in the reference setting: 0.029, 0.041, 0.057, 0.072, 0.082, 0.088 for
  La = 2.5 mm to 8 cm; mean swash surface fc 0.483 to 0.543. The horn-bay contrast does not share this dependence.

### F11 (minor). take() abandons a removal after 1000 sub-steps

Each sub-step takes at most half the layer, so a single removal above about 500 La is left incomplete while the
load and the bed are still changed in full. La = 2e-5 m, default alpha: 956 hits in 60 cycles, fines budget off by
5e-4; La = 1e-5 m: 12,994 hits, 6.6e-3. alpha = 0.2 with La = 2 mm and extreme rules: 3570 hits, 314 m not taken,
fines budget off by 8.4 %. Not reachable with La of 1 mm or more at sensible alpha. Replace the loop bound by an
error, or draw the remainder from the substrate in one step.

### F12 (minor). Edge cases and descriptions

- No input checks: lam_c = 0 divides by zero; exch > 1 over-draws the load; negative mob or sel_dep are accepted.
- `gp[11]` (cap_mix) is documented in the module docstring but never read.
- `fc_noise` is described as variation of the surface composition but is applied to the whole column, and the
  clipping shifts the mean when fc0 is near 0 or 1.
- The basement composition is the scalar `fc0` even when `fc_init` is an array.
- `inventory_error()` divides by max(inventory, 1e-30), so on a pure bed it returns numbers like 2.4e18 for a
  2.4e-12 m error.
- `drop_on_cutoff = False` removes loads without a budget entry (budget error -1.4e-2 in the battery).
- Hiding, trapping and permeability read the composition of the exchange cell, one step downstream of the particle.
- With very small stacks (nz = 4, dz = 2 mm; 800 m of throughput) the budget accumulators carry round-off of 1e-9
  relative, above the 1e-10 the tests assert.

### F13 (note, for the baseline reviewer). Bulk model and the time step

Free runs, 4 seeds, 1500 cycles (`t4_sens.py dt`): spacing / S is 2.54 (0.16) at dt0; 4.08 (0.14) at dt0/2 and
3.63 (0.41) at dt0/4 with lag_steps = 1; 3.38 (0.41) at dt0/2 and 12.5 (5.0, no regular cusps, relief 0.18) at dt0/4
with the lag time held at dt0; relief 1.36 m at 2 dt0. The time step is a tuning parameter of the baseline, so the
time-step dependence of sorting can only be isolated on a fixed bed (F3). In the long runs of F5 the spacing also
keeps growing after about 3000 cycles (2.9 S at 3000, 11.8 S at 6000 in a 15.9 S domain).

## 3. Rule-by-rule physics assessment

| Rule | Sign and form | Artefact risk found |
|---|---|---|
| sel_dep, trap (coarse share of a deposit s Lc / (s Lc + Lf)) | Defensible (coarse arrests first). Converges as the step shrinks. | Produces finer horns and a coarse swash base; trap at Fc = 0.5 is mostly a plain sel_dep of 2. Strong imprint on the surf strip (F10). |
| mob, overpass (coarse share of an erosion m Fc / (m Fc + Ff)) | Form is standard availability weighting. overpass > 1 with mob = 1 makes coarse more mobile than fine, which the mixture relations in physics.md do not support (F6). | Sets the sign of dfc directly. |
| thr, chi | Sign right; but the bulk load is kept at capacity by mining fines, and on fines-poor beds coarse is still entrained (F4). Step change at the threshold. | Inert at thr = 0.05; at thr = 0.5, fc0 = 0.7 gives dfc -0.119 (finer horns; one seed, 500 cycles). |
| exch | A per-time exchange is defensible; a per-step fraction is not (F3). | Pure damping of sorting; half of it happens in the surf strip. |
| infil, lam_c | Sign and the (1 - Ff/lam_c)^2 form are defensible; calibration verified. | Inert below Fc of about 0.65; runaway on clean gravel (F9); the only route from grain size to morphology (F8). |
| smoothing transfer (donor mixture) | Necessary for conservation. | Moves 5.5 times the deposit volume; dt- and theta-dependent mixing (F7). |
| repose transfer (donor mixture) | Reasonable. | Book-keeping defect F2. |
| active layer and stack | Standard Hirano scheme; deposits mix through La before burial. | dfc independent of La; cross-shore contrast is not (F10). |

Composition does not change where no sediment moves, apart from exch (by design) and the smoothing re-grading
(F7). Landward of the reach of the swash the composition stays at fc0.

## 4. Comments on the three unpublished choices, as they bear on the extension

1. **Time step.** For the extension it turns exch into a resolution-dependent quantity (F3). The bulk model is not
   converged in it (F13).
2. **Relax smoothing, theta = 1.** It moves more sediment than the transport does and carries composition
   unselectively (F7), and exact re-grading is what exposes the round-off instability of F1.
3. **Downstream exchange (lag_steps = 1).** Composition look-ups follow the exchange cell, which is consistent for
   exchange; for infiltration it means water is lost according to the bed one step ahead. No measurable effect found.

## 5. Scripts (all in review/twofraction/)

| Script | Purpose | Run time |
|---|---|---|
| `rv_common.py` | invariants helper | - |
| `t1_bookkeeping.py` | 51 extreme settings, worst invariant over each run (`t1_bookkeeping.json`) | 1 min |
| `t1b_column.py` | origin of the bed/column mismatch (F2) | 1 min |
| `t1c_blowup.py`, `dbg_fc1.py`, `dbg_fc1b.py`, `dbg_fc1c.py` | pure-coarse divergence and its mechanism (F1) | 1-2 min |
| `t2_neutral.py` | neutral limit, passive-tracer checks, single-fraction limits | 1 min |
| `make_instr.py`, `instr.py` | instrumented copy of the kernel (process tallies); `instr.py` checks it is bit-identical to the shipped kernel | seconds |
| `t3_logic.py` | process volumes, threshold tallies, horn-bay coarse budget by process (F4, F7) | 20 s |
| `t4_sens.py La / rules / dt` | La, rule-by-rule and time-step sweeps, 4 seeds (`t4_*.json`) | 1.5, 3, 5.5 min |
| `t4b_frozen.py` | time-step test on a fixed bed (F3) | 1 min |
| `t5_infil.py` | long infiltration runs (F9) | 1 min |
| `t6_long.py` | 6000-cycle histories and composition spectra (F5) | 2.5 min |
| `t7_misc.py` | repository-test blind spot, infil calibration, take() guard, smoothing volume | 30 s |
| `make_fix.py`, `t8_fix.py` | repaired kernel copy and its comparison with the shipped kernel (F1, F2) | 1 min |

The instrumented and repaired kernels are copies inside the review folder; the shipped code is untouched and the
repository tests still pass (12 passed).
