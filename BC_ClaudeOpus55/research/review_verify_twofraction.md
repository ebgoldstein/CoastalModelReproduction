# Verification of the `twofraction` review (findings F1 to F5)

Verifier key: `verify_twofraction`. Date: 2026-10-09.
Scripts and raw outputs: `review/verify_twofraction/`. Nothing under `cuspmodel/`, `experiments/`, `tests/` or
`results/` was edited by me.

## 0. Which code these verdicts refer to

**The source tree was replaced by another process while this verification was running.** All files in `cuspmodel/`,
`experiments/` and `tests/` carry modification times of 20:46:42 to 20:47:25 on 9 October; `results/exp2f/` was removed
and `results/repro/` was being regenerated. The replaced tree is a revised model (16 tests instead of 12; new
`core.repose_enforce`, `core2f.repose_enforce_2f`, a clamped `take()`, `exch` converted to a rate in `model2f.py`, a
reworded `gp[5]` docstring, a new long-history experiment in `exp2f.py`).

- **Reviewed tree** = the files the `twofraction` reviewer read (modification times 18:28 to 19:05). Every verdict
  below was reached on this tree. All of those runs finished by 20:36 (output file times in
  `review/verify_twofraction/`).
- **Replaced tree** = the files present from 20:46:42. Runs on it are labelled `newtree_*` (plus `v1d`, `v1e`, `v1f`,
  which I started before noticing the replacement). They are reported only as "status now".
- My instrumented kernel copy (`_k2f_instr.py`, snapshot in `snapshot_original_core2f_instrumented.py.txt`) is a copy
  of the reviewed `core2f.py` and `core.repose_sweep`. It no longer compiles against the replaced `core.py`, so
  `v2b`, `v3`, `v4` cannot be re-run as they are (`vinstr.py` stops on an assertion rather than overwrite the copy).

## 1. Verdicts

| ID | Reviewer's severity | Verdict | My severity | One line |
|---|---|---|---|---|
| F1 | critical | **confirmed** | major, edge case | Exactly pure-coarse bed with `exch > 0` and the default smoothing diverges; every number reproduces. No shipped experiment was affected |
| F2 | major | **confirmed** | moderate | Repose transfer book-keeps at most 0.9 T; bed and column drift apart. Every number reproduces |
| F3 | major | **uncertain** | note | The fixed-bed effect reproduces, but `exch` per step is the documented definition and the shipped time-step test already rescales it with the rate form the reviewer proposes |
| F4 | major | **confirmed** | minor | Tallies reproduce exactly; the `gp[5]` docstring and the report's rule table overstate the rule. No effect at the shipped reference (0.0 % coarse) |
| F5 | major | **confirmed** | moderate | Numbers reproduce exactly. The sign reversal belongs to the reviewer's own rule set; in the report's setting the contrast holds to 3000 cycles and then falls by 60 % |

Status on the replaced tree: F1 and F2 no longer reproduce; F3 and F4 have been addressed in code and docstring; the
decline of F5 is stronger there (section 6).

## 2. F1. Pure-coarse bed with gross exchange diverges: confirmed

Code (reviewed tree): `core2f.take()` lines 75 to 82, the smoothing pool in `swash_cycle_2f` lines 201 to 207, and
`Lf0 = L_old - Lc0` / `Lf0 = load[p] - Lc0` at lines 211 and 242.

Own runs (`v1_purecoarse.py`, shipped package only):

| Case | First cycle with coarse budget error above 1e-7 m | Later state |
|---|---|---|
| Repository test configuration (`Params(seed=5, ny=150)`, fc0 1, sel_dep 3, mob 0.5, overpass 3, exch 0.2) | 108 | cycle 40: fine thickness min -3.40e-13 m; cycle 160: fc range [0.459, 13.28], error +10.8 m; cycle 400: +4.4e11 m |
| fc0 1, exch 0.2 (`nx=62, ny=150, x_swash=2.2, seed=3`) | 107 | cycle 400: +1.5e41 m, fc up to 8.4e15 |
| fc0 1, exch 0.05 | 107 | cycle 400: +1.1e41 m |
| fc0 1, exch 0.2, repose off | 151 | cycle 400: +5.5e17 m |
| Controls: fc0 1 without exch (600 cycles); fc0 0.999 with exch 0.2 (600); theta 0.3, plane, constant smoothing (400); fc0 0 (400) | none | errors 1e-12 to 1e-10 m |

- With infiltration the bed is corrupted: fc0 1, infil 0.3, exch 0.2 against exch 0: bed difference 3.1e-7 m at
  cycle 100, 2.62 cm at 150, 13.4 cm at 200, 35.4 cm at 300; water left 0.288 against 0.799 at cycle 200.
- The repository test cannot see it: at 300 cycles the bed is still bit-identical to the single-grain run while fc
  ranges from 0.995 to 9.3e7.
- Mechanism (`v1b_mechanism.py`). `take()` on a cell with af = -1e-8 m returns 1.0e-8 m of coarse sediment for a take
  of 1e-17 m (ratio 1e9); with af = +1e-8 it returns 1.0e-17 m. One cycle on a bed seeded with af = -1e-8 m, neutral
  rules: +1.097e-5 m of coarse sediment created with "relax" smoothing; 1e-12 m with constant or plane smoothing or
  with a positive seed. On an unseeded pure-coarse bed the sum of fine thickness after 40 cycles is +1e-14 m without
  exch and -2.4e-12 m with exch 0.2.
- Reviewer's scripts re-run: `t1c_blowup.py`, `t7_misc.py` (parts A, B), `dbg_fc1c.py` give the reported numbers
  (cycle 110, 2.0e41 m, fc to 7.3e15, relative error above 1e-10 at cycle 118, 1.0967e-5 m all in the smoothing block).
- Fix test re-run (`t8_fix.py`; the stored `core2f_fix.py` equals a fresh generation from the reviewed source): fc
  stays 1 for 1500 cycles, budget error -6.75e-10 m; exch changes the bed by 1.58e-14 m instead of 7.79e-2 m.

Limits on severity (`v1c_reach.py`, reviewed tree, seed 1, 29.2 m domain):

- The shipped "pure gravel" run of E3 is `fc0 = 1.0` with `fc_noise = 0.02`, a bed with about 1 % fines. It did not
  diverge in 3000 cycles (worst budget error 1.2e-9 m); the stored E3 result had a budget error of 8.4e-14.
- Exactly pure with the reference rules (exch 0.1, infil 0.3, thr 0.05, chi 0.3, overpass 3): no divergence in 800
  cycles. fc0 = 1 - 1e-12, fc0 = 1 - 1e-9, fc_noise 1e-6, and stripes of fc = 1 in a 0.65 bed: none in 1500 cycles.
- So the trigger is an exactly pure-coarse bed, and not every such run. "Critical" overstates the reach; no result in
  the report depended on it. The defect itself is real, and the repository's own single-fraction test configuration
  hits it.
- One job on the reviewed tree (fc0 1, exch 0.2, thr 0.3, seed 1, 600 cycles) had not returned after 10 minutes of
  CPU time (a normal run takes 8 s). I stopped it and could not diagnose it, because the tree was replaced in the
  meantime.

## 3. F2. Repose transfer leaves the column out of step with the bed: confirmed

Code (reviewed tree): `core.repose_sweep()` line 186, `eb = e if e < 0.9 * T else 0.9 * T`. The bed moves by `e`,
the active layers by `eb`, and nothing tops the donor up. The docstring mentions no cap; `take()` promises that
"the bed bookkeeping stays in step with the bed level"; the repository test asserts the invariant to 1e-9 at 60 cycles.

- Unit test of `repose_sweep(two=True)` (`v2_column.py`): a 7 cm step on a 4 mm active layer moves the donor bed by
  -11.50 mm and its active layer by -4.00 mm; a 20 cm step on a 20 mm layer leaves 113 mm not book-kept.
- Model runs, neutral rules, seed 3, default smoothing (`v2_column.py`, `v2b_repose_tally.py`):

| Configuration | Cycles | Cells off (of 18,104) | Largest mismatch | Capped transfers | Repose volume not book-kept |
|---|---|---|---|---|---|
| La 2 cm | 60 | 0 | 3e-14 m | | |
| La 2 cm | 300 | 4 | 1.44 mm | 2 of 6,326 | 0.02 % |
| La 2 cm | 2000 | 570 | 6.10 cm | 3,093 of 69,935 | 9.5 % |
| La 5 mm | 2000 | 1,542 | 8.56 cm | 15,181 | 35.6 % |
| La 2 mm | 2000 | 2,024 | 9.88 cm | 31,759 | 58.7 % |
| La 2 cm, repose check off | 2000 | 0 | 7e-13 m | | |

- The tallies come from my own instrumented copy of the kernel, which reproduces the shipped kernel bit for bit
  (`vinstr.py`, three configurations). Per-fraction budgets stay closed (1e-14 relative), stack loss and basement
  draw are zero, and the active layer is back at La after every cycle, so the mismatch is this cap and nothing else.
- Reviewer's `t1b_column.py` re-run: FIG1 preset 2,446 cells and 17.9 cm; FIG5 preset 1,224 cells and 11.2 cm;
  plane 38.9 cm; lag_steps 2 5.2 cm; deposit_at_mid 3.4 cm, as reported.
- Reach into the shipped experiments: reference setting, 600 cycles (the stratigraphy experiment E8), seeds 1 to 5:
  6, 82, 7, 53, 37 cells off by up to 1.1 mm, 2.9 cm, 1.6 mm, 1.5 cm, 1.5 cm. That is under 0.5 % of cells, so the
  E8 result is barely touched; the defect grows with run length and with thinner active layers.
- Fix test re-run: mismatch 6.06e-2 m to 4.5e-14 m, bed bit-identical, dfc 0.0721 in both, largest single-cell fc
  change 5.0e-3 (La 2 cm) and 2.6e-2 (La 5 mm).

## 4. F3. `exch` is a per-step fraction: uncertain (reproduces, but a documented choice)

The measured effect is real (`v3_exch_dt.py`: my own fixed bed from a 1000-cycle single-grain run with seed 7, held
fixed for 400 cycles, lag time held at dt0, two particle seeds):

| Rules | dfc at dt0 | dt0/2 | dt0/4 | Exchange volume / deposit volume |
|---|---|---|---|---|
| Reviewer's rules, exch 0.2 per step | 0.0664 | 0.0470 (-29 %) | 0.0321 (-52 %) | 5.8, 11.6, 23.0 |
| exch = 0.2 dt/dt0 | 0.0664 | 0.0637 | 0.0576 | 5.8, 5.8, 5.8 |
| exch = 1 - (1 - 0.2)^(dt/dt0) | 0.0664 | 0.0624 | 0.0559 | 5.8, 6.1, 6.2 |
| exch 0 | 0.1340 | 0.1189 (-11 %) | 0.1018 (-24 %) | 0 |
| Report's reference rules without infiltration, exch 0.1 per step | 0.0809 | 0.0701 (-13 %) | 0.0590 (-27 %) | 2.9, 5.8, 11.5 |
| the same with exch = 1 - (1 - 0.1)^(dt/dt0) | 0.0809 | 0.0735 (-9 %) | 0.0652 (-19 %) | 2.9, 3.0, 3.0 |

43 % of the exchanged volume is in the surf strip (reviewer: 46 % in a free run; `t3_logic.py` re-run gives 46 %).

Why this is not confirmed as a defect:

1. The definition is stated three times in the reviewed tree: `core2f.py` docstring ("fraction of the load exchanged
   with the bed each step"), `GrainParams.exch` ("per step"), and the report's rule table ("10% per step", basis
   "adaptation lengths of order 1 m").
2. The one shipped experiment that changes the time step, E9 in `experiments/exp2f.py`, rescales it:
   `exch = 1 - (1 - REF["exch"]) ** dtf`, commented "the same gross exchange per unit distance travelled". That is
   algebraically the reviewer's proposed `1 - exp(-dt / t_x)`. No shipped experiment changes dt or dx without it
   (the storm experiment changes the launch speed with dt held at 0.04 s).
3. The free-run numbers quoted for it (0.085, 0.027, 0.022) are the reviewer's `lag_steps = 1` rows, where the lag
   time changes too. In the reviewer's stored `t4_dt.json`, with the lag time held, exch per step gives 0.085, 0.054,
   0.018 and exch scaled with dt gives 0.085, 0.061, 0.001: the rescaling changes dfc by +0.007 at dt0/2 (seed s.d.
   0.012 to 0.022) and makes it lower at dt0/4, where the cusps themselves are lost (spacing 12.5 S). On evolving
   beds the time-step dependence is the bulk model's (the reviewer's F13), not exch. I did not re-run `t4_sens.py`.
4. A quarter to a half of the fixed-bed dependence remains with exch rescaled or absent (rows 2 to 4), so it is not
   specific to exch.

What is left is a fair design note: a rate is safer than a per-step fraction because the user need not remember to
rescale. The replaced tree now does the conversion inside `model2f.py`.

## 5. F4. Competence threshold on fines-poor beds: confirmed (as a mis-description and a limit of the rule)

Reviewed docstring for `gp[5]`: "no coarse sediment is entrained and the coarse load is dropped". Report rule table:
"Below a set flow energy no coarse grain is entrained".

- `take()` with m_eff = 0 (`v4_threshold.py` part a): at fc 0.9 (2 mm of fines in the layer) a 5 mm take is 60 %
  coarse and a 50 mm take 88 % coarse; at fc 0.98 a 5 mm take is 92 % coarse.
- Tallies from my own instrumented copy, threshold alone, 500 cycles, seed 0:

| fc0 | thr | Swash steps below competence | Coarse share of erosion while below | Forced drop returned as coarse | Forced-drop volume (deposit volume 11,206 m) |
|---|---|---|---|---|---|
| 0.5 | 0.05 | 7.4 % | 0.0 % | 0.0 % | 50 m |
| 0.5 | 0.3 | 40.1 % | 1.6 % | 2.2 % | 653 m |
| 0.7 | 0.5 | 64.1 % | 59.5 % | 85.0 % | 11,358 m |
| 0.9 | 0.3 | 40.1 % | 89.1 % | 94.5 % | 12,608 m |
| 0.98 | 0.3 | 40.1 % | 98.1 % | 99.1 % | 20,146 m |

  These equal the reviewer's figures to every printed digit, from an independently written instrument.
- Bed after 300 cycles with thr 0.3 and thr 0.9 at fc0 0.9: bit-identical to the single-grain run.
- thr 0.05 alone gives dfc +0.0053 (s.d. 0.0015, 4 seeds, 1500 cycles); overpass 3 alone +0.2358 (0.0203).

Qualifications:

- The fallback is documented one level down: `take()` says "0: fines only while any remain". That the threshold
  never changes the bulk transport is a stated design rule ("The total amount eroded or deposited at each step is the
  baseline's", report section 4). So half of the finding describes a deliberate choice; the defect is that the
  `gp[5]` docstring and the rule table say something stronger than the code does.
- At the shipped reference (fc0 0.7, thr 0.05, chi 0.3, 600 cycles) the rule behaves as described: below competence
  on 3.3 % of swash steps, 0.0 % of that erosion coarse, 0.0 % of the forced drop returned as coarse. With fc0 0.9
  the shares are 8.4 % and 15.7 %; on the "pure gravel" bed 82.6 % and 88.1 % (there is almost nothing else to take).
- The evidence that carries the finding uses thr 0.3 to 0.5, six to ten times the shipped value.

## 6. F5. Horn-bay contrast is not steady: confirmed, with the sign reversal limited to the reviewer's rule set

`v5_long.py`, reviewed tree, 4 seeds (0 to 3), 29.2 m domain, dfc over rows 0.2 to 0.9 S, mean (seed s.d.):

| Cycle | Reviewer's rules (fc0 0.5, overpass 3, trap 3, exch 0.2, thr 0.05) | r(elevation, fc) | Overpass 3 only | Report's reference setting | r | Reference without infiltration | Horns per seed (reference) | Relief (m) |
|---|---|---|---|---|---|---|---|---|
| 200 | +0.111 (0.010) | +0.78 | +0.216 | +0.155 (0.008) | +0.86 | +0.156 | 7, 9, 8, 8 | 0.19 |
| 500 | +0.114 (0.009) | +0.82 | +0.263 (0.018) | +0.163 (0.013) | +0.91 | +0.161 | 7, 8, 7, 8 | 0.22 |
| 600 | +0.108 (0.006) | +0.79 | +0.252 | +0.155 (0.010) | +0.88 | +0.150 | 7, 8, 7, 7 | 0.22 |
| 1500 | +0.085 (0.015) | +0.65 | +0.236 (0.020) | +0.133 (0.014) | +0.79 | +0.132 | 6, 7, 7, 6 | 0.25 |
| 3000 | +0.057 (0.022) | +0.38 | +0.192 (0.020) | +0.153 (0.012) | +0.77 | +0.113 | 6, 7, 6, 5 | 0.30 |
| 4500 | +0.002 (0.030) | -0.01 | +0.131 (0.038) | +0.084 (0.022) | +0.65 | +0.080 | 5, 5, 4, 4 | 0.40 |
| 6000 | -0.056 (0.031) | -0.43 | +0.096 (0.069) | +0.061 (0.039) | +0.45 | +0.078 | 4, 4, 4, 4 | 0.53 |

- The reviewer's columns reproduce to the third decimal (same seeds, my own script).
- "The suggested setting" is the reviewer's own rule set. No shipped file uses trap 3, exch 0.2 or fc0 0.5 as a
  reference; the report and `exp2f.py` use `REF` (fc0 0.7, noise 0.02, overpass 3, thr 0.05, chi 0.3, exch 0.1,
  infil 0.3).
- In the report's setting the contrast is 0.13 to 0.16 from cycle 200 to 3000, so the reported +0.14 at 600 cycles
  (my run: +0.147 over rows 0.5 to 1.0 S) is representative over five times its run length. It then falls to
  +0.061 at 6000 (per seed +0.027, +0.050, +0.128, +0.041: no reversal) as the pattern coarsens from 7 to 4 horns
  and relief more than doubles. Without infiltration the fall is steadier: +0.16, +0.13, +0.11, +0.08.
- So the general statement holds in all four settings (a 50 to 150 % loss of contrast by 6000 cycles), and a
  600-cycle value is not a steady state. The sign reversal does not apply to the report's setting. It is a caveat on
  the reported result and its run length, not a code defect; the report did state "600 cycles, 5 seeds".
- Status now: on the replaced tree the same script gives, for the reference setting, +0.166 (500), +0.119 (1500),
  +0.084 (3000), +0.034 (6000, one seed of four negative), and for the reviewer's rules +0.112, +0.075, +0.015,
  -0.009 (`newtree_v5_long.out`). The decline is stronger there and starts by cycle 1500.

## 7. Status on the replaced tree (not part of the verdicts)

- F1: `newtree_v1_purecoarse.out`: none of the pure-coarse cases diverges in 400 to 600 cycles (budget error at most
  7e-11 m, fc = 1 to 2e-12); exch changes the bed under infiltration by 1.8e-14 m at cycle 300.
- F2: `newtree_v2_column.out`: no cell off in any of the six configurations to 2000 cycles (largest mismatch 7e-13 m).
- F3: `GrainParams.exch` is now "per 0.04 s" and converted to the step in use.
- F4: the `gp[5]` docstring now states that coarse sediment is entrained where the layer has no fines left.
- `python3 -m pytest tests -q`: 12 passed on the reviewed tree at the start; 16 passed on the replaced tree.

## 8. Scripts (review/verify_twofraction/)

| Script | Purpose | Tree |
|---|---|---|
| `v1_purecoarse.py`, `v1b_mechanism.py` | F1 divergence, controls, bed corruption, mechanism | reviewed |
| `v1c_reach.py` | F1: how close to pure the trigger reaches (jobs 1 to 6 reviewed tree; jobs 7, 8 not completed) | reviewed |
| `v1d_hang.py`, `v1e_order.py`, `v1f_determinism.py` | written while chasing a result that differed between runs; the cause was the tree replacement. They show the replaced tree is deterministic and does not diverge | replaced |
| `v2_column.py`, `v2b_repose_tally.py` | F2 mismatch, unit test, capped-transfer tallies | reviewed |
| `vinstr.py`, `_k2f_instr.py` | my instrumented kernel copy and its bit-identity check | reviewed |
| `v3_exch_dt.py` | F3 fixed-bed time-step test | reviewed |
| `v4_threshold.py` | F4 tallies, `take()` test, bed identity, contrast from the threshold alone | reviewed |
| `v5_long.py` | F5 histories to 6000 cycles (`v5_long_reviewed_tree.out`, `newtree_v5_long.out`) | both |
| `rerun_*.out` | outputs of the reviewer's `t1c_blowup`, `t7_misc`, `dbg_fc1c`, `t1b_column`, `t3_logic`, `t8_fix` | reviewed |
| `newtree_*.out`, `newtree_v2_column.py` | F1, F2, F5 checks repeated on the replaced tree | replaced |

Not re-run: the reviewer's `t4_sens.py` (free-run sweeps; I read its stored JSON) and `t6_long.py` (my `v5_long.py`
covers the same seeds and gives the same numbers).
