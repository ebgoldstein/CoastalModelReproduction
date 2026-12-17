# Verification of the fidelity review (reviewer key: verify_fidelity)

Written 2026-10-09. Role: sceptical verifier of findings F1, F2, F3, F4 and F6 in `research/review_fidelity.md`. Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was changed. My scripts and their outputs are in `review/verify_fidelity/`. At most 6 processes were used.

## Verdicts

| Finding | Verdict | Severity I would assign | One-line reason |
|---|---|---|---|
| F1 downstream bed change | confirmed | major | Every number reproduces; the swash-zone gain reverses at cycle 280 to 440 in 18 of 18 runs |
| F2 re-grade every time step | confirmed, with two corrections | moderate | Cause and numbers reproduce; but JGR00 itself says "at each time step", and the late horn count still depends on the step under the new-cell rule |
| F3 angle of repose | confirmed | minor for the new part | Reproduces; the missing sensitivity is already listed as "Missed" in REPORT.md; the over-steep scarps are new and real |
| F4 strip capacity | uncertain | minor | Numbers reproduce exactly, but the choice is documented in three places and is the stable one; "undeclared" is overstated |
| F6 small excursions, footprint, spacing ratio | confirmed in part | moderate | Lower limit and 7 x 7 result reproduce; the "0.33 S" ratio does not; the drift of spacing/excursion is mostly a maturity effect |

## What I checked first

- **The reviewer's scripts give the reviewer's numbers.** I re-ran `check_plane_neutrality.py`, `check_longterm_profile.py`, `alt_cycle.py` and `check_repose2.py`; the outputs are identical to the saved `out_*.txt` files. I re-ran the `variants.py` groups `repose`, `scale`, `literal_long`, `lag_dt` and `fig5` through a driver that does not overwrite the reviewer's JSON (`rerun_variants.py`); all 129 runs match the stored JSON to 1e-12.
- **The published statements.** `~/Downloads/Werner_and_Fink_1993_OCR_articlepages.pdf` and `~/Downloads/Coco_et_al_2000_OCR.pdf` could not be opened (the operating system refuses the read). I read the copies of the same two articles in `CoastalModel_Benchmark/BeachCusp_Glimmer_v2/`, as the fidelity reviewer did, and viewed WF93 pp. 968-970 and JGR00 pp. 21992-21998 as page images. I opened nothing else in that folder.
- **`python3 -m pytest tests -q`**: 12 passed.

Statements I read myself and rely on below:

| Source | Statement (paraphrased; short quotes only) |
|---|---|
| WF93 p. 969 | Particles deposit slabs "in the cell they occupy" when slowing and erode when speeding up |
| WF93 p. 969 | A slab that over-steepens the bed moves down the steepest gradient until no surface angle exceeds the limit |
| WF93 p. 969 | Speed is constant until the particle reaches a specified beach elevation that marks the seaward edge of the swash zone; capacity varies linearly with elevation up to its maximum at the swash base; the same on the way out |
| WF93 Fig. 2 caption | On a plane beach a particle lays a 6 mm layer on the way up and removes a 6 mm layer on the way back; a 5 x 5 area is smoothed each time the particle moves over a new cell |
| WF93 Fig. 3 | Simulated points from about 1 m excursion (spacing about 2 m) to 7 m, best fit f = 1.7 |
| JGR00 p. 21993 | "At each time step", once the net erosion or deposition is known, the bed change is applied through the smoothing function, usually over a 5 x 5 matrix |
| JGR00 p. 21994 | The angle of repose does not change final spacing, only the shape and the rate; smoothing after exceedance slows the feedback |
| JGR00 p. 21994 | Smoothing-domain size does not influence spacing if much smaller than the wavelength; in all runs shown it is at most about 15% of the final wavelength |
| JGR00 p. 21995 | The 100-cycle profile result is "confirmed by simulations characterized by a larger number of cycles"; the swash zone (3 to 6 m) is accretionary |

## F1. Bed change one step downstream: confirmed

Script: `v_f1.py` (my own seeds and bookkeeping). Outputs: `out_f1_ab.txt`, `out_f1_cde.txt`.

**The code is as described.** `core.exchange_cell` adds `lag * u` to the new position when the particle is in the swash zone, and `Params.lag_steps = 1.0`.

**One cycle on the initial plane (Fig. 5 preset, 16 seeds, 101-116):**

| Rule | Swash-zone net per cycle (cm2 per m) | Largest row change / gross deposit per row (2.215 mm) |
|---|---|---|
| default, lag_steps = 1 | +1.981 ± 0.010 | 0.52 |
| lag_steps = 0.5 | +1.416 | 0.43 |
| lag_steps = 0 | +0.063 ± 0.006 | 0.26 |
| lag_steps = 2 | +4.013 | 0.77 |
| deposit_at_mid | -0.094 ± 0.007 | 0.12 |

The reviewer's +2.00, +0.08 and -0.10 are reproduced. The pumping grows in proportion to the lag, so it is the lag that produces it.

**The neutrality test does not test the default rule.** `test_plane_beach_is_nearly_neutral` sets `deposit_at_mid=True`. The same assertion with the default rule gives 0.1546 for the test's seed against the 0.15 limit. It fails for 3 of seeds 1-5 and for 13 of seeds 1-20 (range 0.146 to 0.161). With `deposit_at_mid=True` it gives 0.056 to 0.078. Note the test window (0.2 to 0.8 of the excursion) excludes the swash base, where the default rule's largest change sits.

**The swash-zone gain reverses.** Net volume change of the swash zone, m2 per m:

| Run | cycle 100 | 200 | 400 | 800 | 1200 | 2000 |
|---|---|---|---|---|---|---|
| Fig. 9 preset, default, 12 seeds | +0.019 | +0.017 | -0.004 | -0.029 | | -0.086 |
| Fig. 5 preset, default, 6 seeds | +0.017 | +0.011 | -0.011 | -0.058 | -0.093 | |
| Fig. 5 preset, 7 x 7 footprint (no cusps), 6 seeds | +0.029 | +0.060 | +0.117 | +0.214 | +0.302 | |
| Fig. 5 preset, lag_steps = 0, 6 seeds | -0.006 | -0.029 | -0.080 | -0.198 | -0.301 | |
| Fig. 5 preset, deposit_at_mid, 6 seeds | -0.009 | -0.032 | -0.090 | -0.210 | -0.237 | |

- The gain peaks at cycle 100 to 170 and first goes negative at cycle 280 to 440 in all 12 Fig. 9 runs, and at 250 to 330 in all 6 Fig. 5 runs. "About 300 cycles" is fair.
- At 2000 cycles (Fig. 9 preset, seeds 1-6) the mean bed is 2.0 to 4.9 cm lower across the swash zone and 16.3 cm higher in the seaward grid row.
- Without cusps the default rule gains steadily; with cusps and no lag the swash zone loses from the start. So the early accretion comes from the offset and the cusps work against it. Reproduced.

**The 100-cycle profile.** Default, Fig. 5 preset, 6 seeds: -2.87 cm at 3.05 m, -1.12 cm at 3.45 m, +3.66 cm at 4.65 m; the change turns positive between 3.65 and 3.75 m; the seaward 1.6 m of the strip gains 0.2 to 0.7 cm. Reproduced.

**One thing the reviewer did not say, from the project's own `results/repro/fig5.npz`.** REPORT.md compares "0.036 m2 per m" with the published 0.04 to 0.05. That 0.036 is the positive area over the whole profile: 0.027 in the swash zone plus 0.009 in the outer strip, where the published figure shows erosion. The net swash-zone gain is 0.016 m2 per m.

**Horns against lag (200 cycles, 9 seeds):** 7.1 (lag 0), 7.1 (0.5), 8.0 (1), 9.3 (1.5), a spacing/excursion ratio of 2.24, 2.24, 1.99, 1.71. The trend from 0 to 1.5 is real; the reviewer's separate value for 0.5 was three-seed noise.

**Caveats.**
- JGR00 does not say how many cycles "a larger number" is. At 200 cycles the model still has a gain, so the contradiction holds only if the authors meant 400 or more.
- "The effective offset is 1.5 steps, not one" is arithmetic about the reference point. The header says one step downstream of the particle, which is what the code does. I do not count this as a defect.
- The published +0.040 m2 per m is a second-hand digitisation. The figure in the paper is consistent with it (the dashed line crosses the solid one near 3.2 m).

## F2. Plane re-grade every time step: confirmed, with two corrections

Scripts: `v_f2.py` (my own harness, which calls the package kernels unchanged; with the switch off it reproduces the package bed bit for bit at two time steps) and `v_f2_long.py`. Outputs: `out_f2.txt`, `out_f2_long.txt`.

**Time step with the lag time held at 0.04 s, 6 seeds, Fig. 9 preset:**

| Rule | Step (s) | Cycles to relief 0.15 Hs (mean) | Relief at 200 cycles (m) | Re-grades per particle per cycle |
|---|---|---|---|---|
| package | 0.04 | 47 | 0.184 | 105 |
| package | 0.02 | 64 | 0.135 | 216 |
| package | 0.01 | 93 | 0.080 | 410 |
| re-grade on new exchange cell | 0.04 / 0.02 / 0.01 | 42 / 42 / 43 | 0.194 / 0.179 / 0.187 | 82 / 90 / 94 |
| re-grade on new particle cell | 0.04 / 0.02 / 0.01 | 42 / 42 / 42 | 0.201 / 0.191 / 0.190 | 82 / 90 / 94 |
| exchange only on entering a new cell | 0.04 / 0.02 / 0.01 | 41 / 44 / 44 | 0.196 / 0.185 / 0.184 | 79 / 83 / 86 |

**An independent test with the package alone.** If the re-grade is the cause, scaling `theta` with the step should undo it. It does: step 0.02 s with theta 0.5 gives 45 cycles and relief 0.204 m; step 0.01 s with theta 0.25 gives 44 cycles and 0.198 m (default: 47 cycles, 0.184 m).

**Also reproduced.** Step 0.02 s with `lag_steps=1` gives a swash-zone gain of +0.0097 m2 per m at 100 cycles against +0.0199. At S = 1.4 m the package decays to relief 0.010 m at 800 cycles; the new-cell rule reaches 0.29 m.

**Correction 1: JGR00 prescribes the cadence the code uses.** JGR00 p. 21993 applies the smoothing "at each time step"; `research/canonical_spec.md` A8.1 records the same from the thesis. The code contradicts the WF93 caption, not the stated build target. The two papers agree only if JGR00's time step was one cell.

**Correction 2: "the only reason the time step changes results" is not true.** Horns at 2000 cycles, 6 seeds:

| Rule | Step 0.04 s | Step 0.02 s |
|---|---|---|
| package | 7, 6, 6, 6, 6, 7 (mean 6.3) | 4, 6, 4, 5, 6, 5 (mean 5.0) |
| re-grade on new exchange cell | 7, 6, 6, 6, 6, 5 (mean 6.0) | 3, 5, 6, 5, 6, 4 (mean 4.8) |

The faster late coarsening at a smaller step is the same under both rules. So the new-cell cadence removes the step dependence of formation time and early relief, and leaves the dependence of the long-term horn count that REPORT.md already declares. The time step does not stop being a calibration.

**What remains of the finding.** The time step acts as a smoothing strength, and REPORT.md under-describes it: it mentions only horn counts beyond 400 cycles, while formation time rises by 36% and relief at 200 cycles falls by 27% when the step is halved. At the default step no figure changes.

## F3. Angle of repose: confirmed

Scripts: `v_f3.py`, `v_f3_edge.py`. Outputs: `out_f3.txt`, `out_f3_edge.txt`.

**No effect on rate or spacing (default smoothing, 6 seeds, Fig. 9 preset).** For 20, 25, 30, 35 degrees and with the rule off:
- cycles to relief 0.15 Hs are 50, 40, 45, 50, 50, 45 in every case;
- cycles to 0.30 Hs are 90, 100, 80, 105, 80, 90 in every case;
- horns at 200 cycles are the same within one;
- relief at 200 cycles is 0.171 to 0.174 m.

The beds with 30 degrees and with the rule off first differ at cycle 84, 69, 84, 86, 78, 76. Cusps reach 0.15 Hs at cycle 40 to 50, so the rule never fires while cusps form.

**The 30 degree limit is exceeded (default rules, 800 cycles, 12 seeds).**
- 41 to 553 cycles end with at least one adjacent pair over the limit (reviewer's seeds 1-6: 275, 486, 190, 397, 553, 531, identical to theirs).
- The steepest step is 11.2 cm in 0.1 m (48 degrees) in the reviewer's seeds and 12.3 cm (51 degrees) in mine.
- Of 91,631 cross-shore violations counted, 18 lie seaward of the plane-beach run-up limit; the rest are at or landward of it (faces at 4.1 to 4.7 m).

**Why (new).** `repose_sweep` only tests pairs whose higher cell is inside the box. Direct test: a 12 cm step whose high side is one row outside the box is left untouched (0 transfers); the same step with the high side inside is brought to 5.77 cm. A scarp above the reach of the exchange cells is therefore never repaired.

**A full-grid pass is cosmetic.** My own numpy pass after every cycle makes 1,199 to 38,429 transfers per run and leaves horn counts identical and relief equal to three decimals at 200, 400 and 800 cycles.

**Plane smoothing.** Relief at 200 cycles rises with the angle: 0.27, 0.33, 0.37, 0.40 m for 20 to 35 degrees (6 seeds; 0.29, 0.36, 0.38, 0.44 for the reviewer's three). The early formation time does not change with the angle in that mode either (cycles to 0.15 Hs are 25 to 30 in every case), so "acts in the published direction" applies to relief, not to the first appearance of cusps.

**Already disclosed.** REPORT.md lists the angle-of-repose sensitivity as "Missed" and repeats it under limitations. The reviewer's suggested fix for that part is already done. The over-steep scarps are not disclosed anywhere, and `test_angle_of_repose_is_enforced` covers only an isolated spike.

## F4. Strip capacity follows the initial plane: uncertain

Script: `v_f4.py`. Output: `out_f4.txt`.

**What is true.**
- core.py line 445: `cap = cref[p] * xn / x_sw`. That is linear in distance, which equals elevation only on the initial plane.
- WF93 p. 969 makes capacity linear in elevation and defines the swash edge by an elevation. Neither `surf_mode` 0 nor 1 has an elevation-defined edge.
- The numbers reproduce exactly for seeds 1-6, and hold for six more seeds (Fig. 9 preset, 12 seeds):

| Cycle | Horns, mode 0 (mean) | Horns, mode 1 (mean) | Relief 0 / 1 (m) | Swash net 0 / 1 (m2 per m) | Seaward grid row 0 / 1 (cm) |
|---|---|---|---|---|---|
| 200 | 8.1 | 9.2 | 0.18 / 0.16 | +0.017 / +0.010 | +3.3 / +6.8 |
| 400 | 7.6 | 8.5 | 0.21 / 0.20 | -0.002 / -0.011 | +6.6 / +14.6 |
| 800 | 7.2 | 7.3 | 0.23 / 0.27 | -0.031 / -0.104 | +10.6 / +30.0 |
| 2000 | 6.3 | 4.8 | 0.28 / 0.60 | -0.093 / -0.80 | +16.5 / +83.6 |

  Mode 1 reaches adjacent steps of 42.8 cm and cycles of 1855 steps; mode 0 reaches 18.5 cm and 215 steps.

**Why I do not confirm it as a defect.**
- **It is documented.** The `Params.surf_mode` comment says "0 initial plane, 1 evolving bed"; the `swash_cycle` docstring says mode 0 "follows the initial plane"; REPORT.md section 2 says "Same, linear across the initial plane; the strip bed evolves but does not steer flow". "Undeclared" is too strong. What is fair: the report labels the row "Same", and the header of model.py does not list it.
- **The default is the better-behaved option.** Up to 800 cycles the two modes differ by at most about one horn, and the default is closer to the published Fig. 9 counts (8, 7, 7 at 200, 400, 800). After about 1000 cycles mode 1 runs away. No published figure is shown to be worse with the default.
- **The comparison does not test WF93's rule**, because the edge stays at a fixed distance in both modes.
- JGR00 does not print a strip-capacity rule at all.

**Likely cause of the runaway (not isolated).** In mode 1 the bed at the junction falls steadily (lowest row mean in the lower swash: -3.5, -7.0, -13.0, -24.3 cm at 100, 400, 1200, 2000 cycles; mode 0 levels off near -6 cm). A lower junction makes the strip capacity at the junction smaller than the swash capacity, so each particle erodes the swash base on entry and deposits just seaward on exit, which lowers the junction further. The seaward grid row also rises faster because capacity no longer vanishes there.

**Action that is warranted.** Reword the REPORT.md row (it is the same only on the initial plane) and add it to the header's list. Severity minor.

## F6. Small excursions, footprint, spacing ratio: confirmed in part

Scripts: `v_f6.py`, `v_f6b.py`. Outputs: `out_f6.txt`, `out_f6b.txt`.

**Lower limit: reproduced, and already disclosed.** 10 degrees, 5 x 5 footprint, 800 cycles, 6 seeds:

| S (m) | Relief at 100 / 200 / 800 cycles (m) | Outcome |
|---|---|---|
| 1.0 | 0.006 / 0.005 / 0.004 | no pattern |
| 1.2 | 0.007 / 0.007 / 0.004 | no pattern |
| 1.4 | 0.051 / 0.045 / 0.010 | starts, then decays |
| 1.5 | 0.073 / 0.114 / 0.299 | cusps |
| 1.6 | 0.095 / 0.148 / 0.218 | cusps |
| 1.83 | 0.114 / 0.190 / 0.244 | cusps |

The limit lies between 1.4 and 1.5 m. REPORT.md already says "no cusps at 1.4 m or below" and lists it under limitations. WF93 Fig. 3 has a simulated point near 1 m, so the contradiction with WF93 is real, subject to the reviewer's own caveat about cell size.

**7 x 7 footprint: reproduced, and stronger than stated.** Relief at 800 cycles, 6 seeds:

| S (m) | Footprint | Footprint / S | Relief (m) | Relief / Hs |
|---|---|---|---|---|
| 1.83 | 7 x 7 | 0.38 | 0.003 | 0.01 |
| 2.4 | 7 x 7 | 0.29 | 0.004 | 0.01 |
| 3.0 | 7 x 7 | 0.23 | 0.027 | 0.05 |
| 1.83 | 3 x 3 | 0.16 | 0.755 | 2.4 |
| 1.2 | 3 x 3 | 0.25 | 0.745 | 3.6 |

- The reviewer's "no-cusp limit about 0.33 S" is not a footprint-to-excursion ratio: a 5 x 5 footprint forms cusps at 0.33 S (S = 1.5 m), a 7 x 7 footprint forms none at 0.29 S and almost none at 0.23 S.
- With 3 x 3 the relief runs to 2 to 4 times the swash height.
- So in this code only the 5 x 5 footprint gives bounded cusps over the 2 to 3 m range. At S = 3 m a 0.7 m footprint is about 10% of the wavelength, inside the range JGR00 describes as having no influence. This is a real disagreement with JGR00 p. 21994, though that sentence is about spacing, not existence.

**Spacing/excursion ratio: the numbers are right, the reading is too strong.**
- From `results/repro/thesis53.json`, S of 1.6 m and above: at 200 cycles the ratio runs from 2.05 to 1.33, through-origin fit 1.56 S with R2 0.87, free fit 1.24 S + 1.59 m; at 1500 cycles from 3.11 to 1.87, through-origin fit 2.11 S with R2 0.74, free fit 1.53 S + 2.98 m. Reproduced.
- But those runs are compared at equal cycle counts, and formation takes longer at large S (relief reaches 0.3 Hs at cycle 100 for S = 1.6 to 1.8 m and at 320 to 420 for S = 8 m). At 200 cycles the S = 8 m run has not yet formed cusps. The runs also mix 10, 8 and 6 degree slopes.
- My matched test (one slope, 10 degrees; horns counted at multiples of each run's own formation time n1; 3 seeds):

| S (m) | n1 (cycles) | Ratio at n1 | at 2 n1 | at 4 n1 | at 8 n1 |
|---|---|---|---|---|---|
| 1.83 | 80 to 100 | 1.71 | 2.02 | 2.09 | 2.41 |
| 3.0 | 80 to 120 | 1.50 | 1.95 | 2.41 | 2.19 |
| 5.0 | 130 to 140 | 1.52 | 1.73 | 1.85 | 2.00 |
| 8.0 | 360 to 510 | 1.20 | 1.30 | 1.67 | 2.03 (2 seeds) |

  At eight formation times the ratio is 2.0 to 2.4 for every excursion, which is within the plus or minus one horn scatter. At one to two formation times a trend remains (1.7 to 2.0 at 1.83 m against 1.2 to 1.3 at 8 m).
- What stands: the pattern coarsens continuously, so the ratio depends on when it is read, and REPORT.md's "2.1 x excursion at 1,500 cycles" hides a spread of 1.9 to 3.1. What does not stand: that the ratio falls with excursion as a property of the model.

## Scripts and outputs (all in `review/verify_fidelity/`)

| Script | What it checks | Output |
|---|---|---|
| `v_f1.py a b` | one cycle on a plane; the neutrality test with the default rule | `out_f1_ab.txt` |
| `v_f1.py c d e` | swash-zone budget to 2000 cycles; Fig. 5 preset variants; horns against lag | `out_f1_cde.txt` |
| `v_f2.py` | time step against re-grade cadence (own harness); theta scaled with the step; S = 1.4 m | `out_f2.txt` |
| `v_f2_long.py` | horn counts to 2000 cycles at two steps under both cadences | `out_f2_long.txt` |
| `v_f3.py` | repose sensitivity; end-of-cycle violations; own full-grid pass; plane smoothing | `out_f3.txt` |
| `v_f3_edge.py` | direct test of `repose_sweep` at the edge of its box | `out_f3_edge.txt` |
| `v_f4.py` | surf_mode 0 against 1, 12 seeds, 2000 cycles | `out_f4.txt` |
| `v_f6.py` | re-analysis of thesis53.json; small excursions; footprint sizes | `out_f6.txt` |
| `v_f6b.py` | spacing/excursion at matched maturity on one slope | `out_f6b.txt` |
| `rerun_variants.py` | the reviewer's variant groups, compared with their stored JSON | `rerun_variants.txt` |
| (reviewer's print-only scripts) | re-run unchanged | `rerun_*.txt` |

Run each from the project folder with `python3 review/verify_fidelity/<script>`.
