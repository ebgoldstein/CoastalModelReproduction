# Verification of the "numerics" review, finding N1

Verifier key: `verify_numerics`. Date: 2026-10-09.
Scripts and outputs: `review/verify_numerics/` (run from the project folder).
Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was modified. `python3 -m pytest tests -q`: 12 passed after my runs.

## Verdict

**N1 is confirmed.** Under the default smoothing the time step sets how often each patch is flattened, and with it the growth rate, the relief and whether cusps exist at all. I reproduced every headline number with different seeds, with the reviewer's own scripts, and with two controls of my own that isolate the cause.

Four parts of the finding need correcting; none changes the verdict. They are listed under "Corrections".

I could not open the two PDFs (the sandbox denies reads in `Downloads`). Statements about what the papers say are taken from `research/coco2000.md` and `research/coco2000_figures.md`.

## What I checked

### 1. The code does what the reviewer says

- `core.swash_cycle` lines 448-451 call `footprint_change` once per particle step whenever `amount != 0.0`.
- `core.footprint_change` lines 103-110, mode 3: `dz[k] = amount/n - theta * res[k]`. The flattening term does not contain `amount`.
- `v0_kernel_identity.py`: the flattening term is identical for amounts 1e-2, 1e-9, -1e-2 and 1e-300 (largest difference 2e-19 m). Mode 0 with amount 1e-9 moves 1e-9.
- Footprint calls per cycle scale as 1/dt: 5820, 11594, 23165, 46288 at dt 0.08, 0.04, 0.02, 0.01. The sediment exchanged per cycle does not: 46.2 to 46.9 m-cells.
- Volume moved by flattening in cycle 150: 112, 122, 154, 207 m-cells for the same four steps.

### 2. Time-step ensemble (`v1_dt_ensemble.py`)

24 seeds, 101 to 124 (the reviewer used 1 to 24), 62 x 292 cells, x_swash 2.2 m, lag held at 0.04 s, mean +/- standard error.

| dt (s) | horns at 200 | relief at 200 (m) | cycles to relief 0.3 Hs | growth rate (e-folds per cycle) | swash net at 200 (m2/m) |
|---|---|---|---|---|---|
| 0.08 | 8.46 +/- 0.15 | 0.259 +/- 0.009 | 64.8 +/- 1.3 | 0.057 | 0.0129 |
| 0.04 (default) | 8.25 +/- 0.15 | 0.182 +/- 0.004 | 87.1 +/- 2.0 | 0.045 | 0.0178 |
| 0.02 | 8.04 +/- 0.13 | 0.142 +/- 0.003 | 117.3 +/- 2.9 | 0.036 | 0.0233 |
| 0.01 | 8.29 +/- 0.15 | 0.084 +/- 0.003 | 255 +/- 17 (18 of 24; 6 never within 400) | 0.020 | 0.0383 |

Reviewer's values: horns 8.50 / 8.08 / 8.17 / 8.25; relief 0.259 / 0.187 / 0.142 / 0.087; cycles 66 / 85 / 115 / 237. All agree within the standard errors.

The growth rate is my own measure: the slope of ln(anomaly standard deviation) against cycle while that standard deviation is between 2 and 20 mm. It needs no threshold and falls by a factor 2.8 across the range. An independent relief measure (standard deviation along the mid-swash grid line) gives 0.101 / 0.063 / 0.048 / 0.028 m.

### 3. The cause is the number of flattenings per cycle

Cycles to relief 0.3 Hs, same 24 seeds. The default is 87.1 +/- 2.0.

| Control | dt 0.02 | dt 0.01 |
|---|---|---|
| None (theta 1 every step) | 117.3 +/- 2.9 | 255 +/- 17 |
| Reviewer's control: theta 0.5 / 0.25 | 82.7 +/- 2.1 | 80.8 +/- 2.1 |
| My control: theta 1, flatten only every 2nd / 4th step | 90.6 +/- 2.2 | 90.4 +/- 2.5 |
| Flatten once per exchange cell entered | 81.7 +/- 2.0 | 82.1 +/- 1.6 |
| Lag offset from the step mid-point held at 0.06 s (N3) | 116.2 +/- 3.4 | never (relief 0.034 m at 200) |
| `smoothing="plane"` | 52.9 +/- 1.3 | 51.7 +/- 0.8 (dt 0.04: 54.4 +/- 1.3) |

- My control changes only how often the flattening is applied. Motion, lag and capacity all run at the small step. Formation time returns to the default, with relief 0.180 and 0.178 m against 0.182 m and growth rate 0.044 and 0.045 against 0.045. This rules out the first-order kinematics (N4) and the lag (N3) as causes.
- Correcting the lag for the half-step offset does not remove the dependence; at dt 0.01 it makes it worse.
- The control uses a copy of `swash_cycle` in `review/verify_numerics/vkernel.py`. With the switch off it is bit-identical to the package kernel after 120 cycles in four configurations.

### 4. Existence of cusps (`v2_threshold.py`, `v4_threshold_controls.py`, `v5_small_dt_default_alpha.py`)

8 seeds, 201 to 208, 800 cycles, lag 0.04 s. Relief in metres; count of seeds reaching 0.15 Hs.

| alpha | dt 0.04 | dt 0.02 | dt 0.01 |
|---|---|---|---|
| 0.007 | 0.077, 8 of 8 | 0.004, 0 of 8 | 0.003, 0 of 8 |
| 0.010 | 0.201, 8 of 8 | 0.162, 8 of 8 | 0.004, 0 of 8 |
| 0.013 | 0.236, 8 of 8 | 0.203, 8 of 8 | 0.158, 8 of 8 |

- Reviewer's table: 0.068 (7 of 8) / 0.004 / 0.003; 0.203 / 0.152 / 0.004; 0.230 / 0.213 / 0.158. Reproduced.
- Flattening every 2nd / 4th step restores cusps: alpha 0.007 gives 0.155 and 0.150 m (6 of 6 seeds each); alpha 0.010 gives 0.184 and 0.197 m.
- Flattening once per cell gives the same answer at all three steps: alpha 0.007, relief 0.161 / 0.160 / 0.158 m, 130 cycles each.
- **At the default alpha 0.013 the cusps do not survive dt = 0.005 s.** Relief is 0.018, 0.009, 0.004 m at 200, 400, 800 cycles (4 seeds). With the once-per-cell rule the same step gives 0.162, 0.224, 0.268 m. This is the strongest form of "not converged": the limit of small time step under the package rule is a flat beach.

### 5. The reviewer's scripts, run unchanged

`out_reviewer_scripts.txt` holds the output of `t04_timestep.py`, `t04b_lag_and_relax.py`, `t04c_threshold_vs_dt.py` and `t08_comb_and_theta.py`. Every number quoted in N1 is printed by them. `t05_footprint.py` prints 0.12157 for all four amounts.

### 6. Related facts

- `results/repro/sensitivity.json`, `dt|0.5`: 130, 125, 115 cycles against 90, 100, 80. Read from the file; correct.
- Repose (`v3_long_and_misc.py`): seed 1 beds are bit-identical through cycle 83 and first differ at 84. Relief at 400 is 0.1982 against 0.1974 m. Five other seeds first differ between cycles 58 and 94. Stored formation times are 90 / 100 / 80 at 20, 25, 30, 35 degrees and with the rule off. Correct. The report already lists the angle-of-repose response as "Missed".
- Footprint: R = 3 gives relief 3.3, 3.0, 3.4 mm at 200, 300, 400 cycles; R = 4 gives 1.1, 1.2, 1.4 mm (4 seeds). Correct.
- Flattening volume against exchanged volume, measured during the cycle at the actual calls: per-call median 2.1 at 50 cycles and 3.4 at 200. The reviewer's 2.3 and 4.0 were measured on the bed at rest with a nominal plane-beach amount. Same order, slightly high.

## Corrections to the finding

1. **The suggested fix does nothing at the default.** `theta_step = 1 - (1 - theta) ** (step_length / dx)` equals 1 for theta = 1 at any step length. The once-per-cell rule does work: formation time 79, 82, 82 cycles at dt 0.04, 0.02, 0.01, and the alpha threshold no longer moves. Per `research/review_fidelity.md`, that is also the cadence Werner & Fink describe; I could not check the PDF.
2. **dt and theta are not one parameter.** Scaling theta with dt matches growth rate and relief but not the horn count. Horns at 200 cycles are 7.71 +/- 0.14 (dt 0.02, theta 0.5) and 7.33 +/- 0.18 (dt 0.01, theta 0.25) against 8.25 +/- 0.15. At 2000 cycles (8 seeds) the means are 6.1 (default), 4.6 (dt 0.02, theta 1) and 5.1 (dt 0.02, theta 0.5). At alpha 0.007 the scaled runs over-correct: relief 0.154 m against 0.077 m.
3. **Horn count is time-step robust only at 200 cycles.** The reviewer's own table has 6.9 +/- 0.2 horns at 400 cycles for dt 0.01 against 7.75. At 2000 cycles I get 4.6 against 6.1. The report already says this for long runs. Even the once-per-cell rule gives 5 to 6 horns at 800 cycles at dt 0.005 against 7 to 8 at dt 0.04, so a second, weaker time-step dependence acts on coarsening.
4. **The footprint result does not contradict the paper.** The notes record spacing as independent of footprint "provided it is much smaller than the cusp wavelength", and never above about 15 % of it. A 7 x 7 footprint is 19 % of a 3.65 m spacing. Losing cusps entirely between 14 % and 19 % shows how strong the re-grading is, but it is outside the published range.

Two smaller points:
- The 0.12157 figure is the same for every amount by construction, because the measure subtracts `amount/n`. The code fact it illustrates is right.
- Under `smoothing="plane"` formation time does not depend on dt, but later relief does: 0.41, 0.33, 0.33 m at 200 cycles.

## Is this a defect or a documented choice?

It is a real defect of description, and a numerical one. The two choices are each documented, but their interaction is not.

- `model.py` describes `dt` as a time step and `theta` as a fraction removed "per visit". Neither says the number of visits is proportional to 1/dt.
- `REPORT.md` credits the form of the smoothing alone for "no cusps when [alpha] is small". The threshold lies between 0.004 and 0.007 at dt 0.04 (lower bound from the report, upper from my runs), between 0.007 and 0.010 at dt 0.02, between 0.010 and 0.013 at dt 0.01, and above 0.013 at dt 0.005.
- The report discloses time-step dependence only for horn counts after about 400 cycles. Formation time, relief and existence are not mentioned.

No stored number is wrong. What changes is the standing of the Fig. 2 row: its "no cusps at 0.004 or below" boundary holds at dt = 0.04 s and moves up with every halving of the step. I tested that row directly. The Fig. 3 and particle-number rows are cycle counts, so they must shift with the growth rate, which changes by a factor 2.8 across the steps tested; I did not re-run those two rows at other steps.

## Files

| File | Purpose |
|---|---|
| `vkernel.py` | instrumented copy of `swash_cycle` with flatten-every-k and once-per-cell switches |
| `v0_kernel_identity.py`, `out_v0.txt` | copy is bit-identical; amount independence; calls per cycle |
| `v1_dt_ensemble.py`, `out_v1.txt`, `out_v1.json` | time-step ensemble and controls |
| `v2_threshold.py`, `out_v2.txt`, `out_v2.json` | alpha threshold against dt |
| `v3_long_and_misc.py`, `out_v3.txt`, `out_v3.json` | 2000-cycle horn counts, repose, footprint, in-situ ratio |
| `v4_threshold_controls.py`, `out_v4.txt`, `out_v4.json` | threshold with the two controls; suggested-fix check |
| `v5_small_dt_default_alpha.py`, `out_v5.txt` | default alpha at dt 0.005 |
| `out_reviewer_scripts.txt` | reviewer's four N1 scripts, run unchanged |
