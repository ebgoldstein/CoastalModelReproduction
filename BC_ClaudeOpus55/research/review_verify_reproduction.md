# Sceptical verification of the baseline-audit findings X1-X6 (reviewer key: verify_reproduction)

Written 2026-10-09. Role: try to refute findings X1-X6 of `research/review_baseline_audit.md` with my own runs (seeds 31-40, own measures) and by re-running the reviewer's scripts.

## Read this first

| Finding | Verdict | One-line reason |
|---|---|---|
| X1 Figs 10-11 (bar, bump) | **confirmed, narrower than stated** | The mound persists (85-100 % of its height at 200 cycles) and is visible in the map. The bar part is metric-dependent, and the "not disclosed" part is wrong for Fig. 11. |
| X2 Fig. 5 accretion reverses | **confirmed** | Reproduced on my seeds and on the builder's own stored beds; contradicts a sentence I read in the paper. |
| X3 Relief 3-6 times the thesis series | **uncertain** | Model numbers reproduce exactly. The published side is a thesis figure neither of us could view, and it is not in either supplied paper. |
| X4 Q_p does not track cusps | **confirmed, with two corrections** | Every quoted number reproduces. The headline is too broad, and the bin-width diagnosis and suggested fix are wrong. |
| X5 Horns do not migrate; obliquity only delays | **confirmed** | 0 of 16 runs show the published migration; steady 13-30 degree runs reach 37-45 cm relief by 1000 cycles. |
| X6 Randomness trend is a mean-speed effect | **confirmed** | With the mean speed fixed, randomness up to +-80 % changes nothing (26-29 cycles throughout). |

- **I read the two papers, which the earlier reviewer could not.** The copies the user supplied in `~/Downloads` still fail to open (EPERM for the file reader and the shell). Copies of the same two articles with a text layer exist at `../BeachCusp_Glimmer_v2/` (`Coco et al 2000.pdf`, `Werner and Fink 1993.pdf`). I extracted their text and rendered pages 5, 6, 9, 10 and 11 of Coco et al. I opened nothing else in that folder.
- The reviewer's scripts reproduce the reviewer's numbers. `x_fig1011b.py` re-run gives output identical to the stored `x_fig1011b.json`; `x_fig9_analysis.py` prints the values quoted in X2, X4 and X5.
- Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was edited. `python3 -m pytest tests -q`: 12 passed. Scripts and outputs are in `review/verify_reproduction/` (outputs in `out/`). At most 6 worker processes.

## What the papers say (read directly)

Coco, Huntley & O'Hare (2000):

- **Fig. 5 (p. 21995).** The 100-cycle result is "confirmed by simulations characterized by a larger number of cycles"; the cuspate morphology in the swash zone "has an accretionary nature", with erosion seaward. The conclusions repeat that cusp formation is "of a depositional nature within the swash zone".
- **Fig. 9 (p. 21998).** Between 800 and 1400 cycles "it is possible to notice a migration of the horns". The rendered panels (e) and (f) show every horn about half a spacing from its earlier position.
- **Fig. 6 (p. 21996).** Q_p is 0.05-0.1 and noisy for 30 cycles, about 0.2 by cycle 60 and 0.24 at cycle 100. At 6 degrees the cusps are not destroyed but show "very strong changes in the position and spacing". The conclusions state that cusps are destroyed for angles above about 6 degrees.
- **Figs 10-11 (p. 22000).** Bar and bump "are destroyed" "after a number of cycles (depending on the size and shape of the feature)" and "a regular cuspate shoreline appears" at the plane-beach spacing. The Fig. 10 caption says only "beach cusp formation after 200 cycles". Fig. 11(b) at 200 cycles shows seven evenly sized horns and no trace of the mound.
- **Fig. 3 (pp. 21992, 21994, 21995).** Velocities are drawn "from within a fixed range (the importance of the range width will be analyzed...)". Cusps do not develop for randomness "above 50% of the mean cross-shore velocity value". The axis label reads "Cross-shore randomness (% of the average velocity)". The default range is 2.48-2.50 m/s. The paper does not say whether the mean or the upper bound is held when the range widens.
- **Relief.** No horn height, relief or fixed-point bed-level series appears anywhere in the paper.

Werner & Fink (1993), p. 970: simulated cusps "develop only at small water particle angles incident on the beach (for example, less than 10 degrees on a beach with a 5 degree slope)". No relief is stated.

## X1. Figs 10 and 11: confirmed for the mound, not for the bar

Script: `v_x1.py`, `plot_x1.py` (seeds 31-35; heights 2, 5, 10 cm; the builder's feature shapes). Everything is differenced against the plane-beach run with the same seed.

**Mound (Fig. 11): persists. Confirmed.**

| Measure, 5 cm mound | 100 | 200 | 400 | 800 cycles |
|---|---|---|---|---|
| Mean elevation of the footprint minus the same band outside, / height (builder's measure) | 0.78 | 0.85 | 1.06 | 0.81 |
| Sediment volume inside its alongshore extent minus outside, / initial | 0.73 | 0.99 | noisy | noisy |

- The 2 cm and 10 cm mounds give 0.97 and 0.93 at 200 cycles, so the unpublished height is not the explanation the report offers.
- The volume measure is only usable to 200 cycles. Its noise on plane-beach runs (24 seeds, `v_seamcheck.py`) is 0.023 m2 at 200 cycles against a signal of 0.07 m2, and 0.045-0.067 m2 later.
- At 200 cycles the excess inside the mound's alongshore extent is still 5.0-5.6 cm at x = 2.45-3.05 m. It has spread landward to 4 m, and the strip in front has lost up to 4 cm.
- The map (`out/x1_maps.png`) shows two oversized horns at the mound's ends with a raised platform between them. Published Fig. 11(b) shows seven evenly sized horns.
- The reviewer's 0.71-0.76 comes from a filtered projection. My two measures give 0.85-1.0. The conclusion is the same.

**Bar (Fig. 10): the number reproduces, but it is not a clear miss.**

| Measure, 5 cm bar | 100 | 200 | 400 | 800 cycles |
|---|---|---|---|---|
| Crest excess over the plane-run mean profile / height | 0.52 | 0.44 | 0.42 | 0.39 |
| Share of bar volume still within 0.7 m of the crest (starts at 0.95) | 0.74 | 0.64 | 0.63 | 0.60 |
| Builder's curvature measure / height, bar run | 0.23 | 0.18 | 0.35 | 0.35 |
| Same measure on the plane run (no bar) | 0.05 | 0.07 | 0.28 | 0.29 |

- "The bar only halves" is right for crest height: 44-47 % at 200 cycles for all three heights, 35-41 % at 800. The reviewer has 0.41-0.43.
- The ridge shape is gone. The 5 cm bar becomes a 2.2-2.3 cm swell about 3 m wide; its steepest side slope falls from 8.7 to about 1-2 cm per metre. The contour map of the bar run looks like an ordinary cusped beach.
- The paper gives no number and no cycle count for the bar, only a 200-cycle map with regular cusps. A 2 cm swell would not show in such a map.
- The report's "13 to 19 % left" is still misleading. The builder's curvature measure reads 0.05-0.07 on a plane-beach run at 200 cycles and 0.28 at 400, so much of it is the mean-profile change, not the bar. It does not measure height or volume.

**Disclosure.** The finding says the result is in neither the claims nor the known misses. `REPORT.md` section 3 lists Fig. 11 as "Partly" and says "its mean elevation persists". Fig. 10 is listed as "Reproduced". Neither appears in section 8 (limitations).

## X2. Swash-zone accretion is transient: confirmed

Scripts: `v_x2.py`, `v_x2b.py`. Net swash-zone volume change (m2 per m alongshore), mean [min, max]:

| Cycle | Builder's stored beds, seeds 1-6 (FIG9) | My FIG9 runs, seeds 31-40 | My FIG5 runs, seeds 31-40 |
|---|---|---|---|
| 100 | - | +0.019 | +0.017 |
| 200 | +0.016 | +0.018 | +0.011 |
| 400 | -0.003 (4 of 6 negative) | -0.002 (7 of 10 negative) | -0.015 (10 of 10 negative) |
| 800 | -0.030 (all negative) | -0.033 (all negative) | -0.052 (all negative) |
| 1400 | -0.066 | -0.071 | - |
| 2000 | -0.093 | -0.108 [-0.134, -0.078] | - |

- The sign does not depend on where the boundary is drawn: moving it 0.3 m either way gives -0.120 and -0.095 at 2000 cycles.
- By 2000 cycles the mean profile is lowered 3-5.6 cm across the whole swash zone (x = 2.6-4.5 m).
- **Seaward-edge pile.** FIG5 at 400 cycles: largest mean accretion is in the seaward-most cell (+5.6 cm); seaward 0.8 m up 4.6 cm. FIG9: seaward 0.5 m up 2.6 cm at 200 cycles and 14.8 cm at 2000; first cell +17.4 cm; single cells to 44-53 cm. The paper's Fig. 5 shows no change in the seaward 0.9 m at 100 cycles; the model has +0.5 cm there already.
- **Local change** at 2000 cycles: +0.44 and -0.39 m in my seeds (the reviewer's seeds: +0.61 and -0.47 m).
- **Landward limit.** 4.25 m to 100 cycles, 5.09 m mean at 2000. Re-running the reviewer's seed 20 gives 6.05 m with 10.5 cm of change in the last-but-one row of a domain that ends at 6.15 m.
- **Larger excursion.** S = 3.6 m: change reaches 9.0-9.95 m at 1500 cycles against a nominal run-up limit of 5.8 m (three seeds).
- **Cause, tested with an existing switch.** With `cap_limit=True` (a particle cannot leave the swash zone carrying more than it brought in) the swash zone keeps accreting (+0.032 at 200, +0.063 at 800, +0.064 at 2000) and the edge pile does not form. Horn counts at 200 cycles are unchanged. So the loss is export by particles that enter over horns and leave faster through bays, as the reviewer suggested. `cap_limit` is not a ready fix: the first cell then erodes 13 cm by 2000 cycles.
- The report rates Fig. 5 "Partly" for other reasons and does not mention the reversal.

## X3. Relief and point mobility against the thesis series: uncertain

Script: `v_x3.py` (seeds 31-35; 23 degrees during cycles 100-200; every alongshore point of four rows, 1460 points per row).

| Row | Median range over 600 cycles | Quietest point | Points within the thesis value | First 100 cycles, median |
|---|---|---|---|---|
| Swash base | 11.5 cm | 4.7 cm | 0 % within 2 cm, 0 % within 4 cm | 3.5 cm |
| 0.25 S | 12.7 cm | 4.8 cm | 0 % within 4.5 cm | 4.5 cm |
| 0.5 S | 21.7 cm | 5.9 cm | 0 % within 4.5 cm | 4.1 cm |
| 0.75 S | 12.8 cm | 9.7 cm | 0 % within 4.5 cm | 3.8 cm |

- The reviewer's model numbers (11.6, 13.6, 22.3, 13.0 cm; 3.4-4.7 cm; jitter 0.25-0.32 cm) reproduce. Jitter here is 0.24-0.31 cm.
- Relief by three measures at 100 / 200 / 600 cycles: band 11.5 / 19.0 / 21.0 cm; single-line range 14.9 / 22.6 / 27.2 cm; mean crest minus trough 9.6 / 15.8 / 19.6 cm.
- Why not "confirmed":
  - The comparison values come from thesis Figs 6.5-6.6, read by the note-takers as one unlocated point each. Neither reviewer has seen them, and the thesis is not one of the two supplied papers.
  - Neither supplied paper states a relief or a fixed-point series (I searched both texts).
  - The notes' second argument, that tens of centimetres of relief is inconsistent with Fig. 5, does not hold: this model has an 11.5 cm relief and a 3.7 cm mean-profile peak at the same time.
  - The report already lists the excess relief as a known shortcoming (against natural cusps).
- If the thesis read-off is right, the miss is real: not one of 1460 points per row stays inside the published range.

## X4. Q_p: confirmed, with two corrections

Scripts: `v_x4.py`, `v_x4b.py`, `v_x4c.py`, part a of `v_x5.py`.

**What reproduces.**

| Quantity | Reviewer | Mine (seeds 31-40) | Published |
|---|---|---|---|
| Q_p, first 10 cycles | 0.07-0.10 | 0.085-0.098 | 0.05-0.1 |
| Q_p at 100 cycles | 0.13 | 0.129 | 0.24 |
| Q_p at 200 / 800 / 2000 | 0.14 / 0.19 / 0.13 | 0.147 / 0.200 / 0.173 | 0.225 at 200 |
| Records after cycle 100 at or above 0.2 / below 0.1 | 26 % / 15 % | 34 % / 8 % | - |
| Pooled correlation with relief | -0.12 | +0.01 | - |
| Oblique after cycle 100, Q_p at 200: 0 / 6 / 13 / 23 degrees | 0.141 / 0.139 / 0.121 / 0.058 | 0.147 / 0.144 / 0.129 / 0.055 | 0.225 / 0.13 / 0.045 / 0.06 |
| Randomness 1 / 20 / 40 / 60 / 80 % | 0.14 / 0.18 / 0.20 / 0.13 / 0.12 | 0.146 / 0.152 / 0.215 / 0.129 / 0.100 | 0.24 / 0.165 / 0.11 / 0.075 / 0.06 |
| Synthetic: 7-cusp sine, 8-cusp sine, white noise on 29.2 m, on 58.4 m | 0.479, 0.548, 0.068, 0.034 | identical | - |

- Q_p at cycle 200 is 1.7 times its value in the first 10 cycles (2.3 times at 400-800). The project's own test in `canonical_spec.md` C3 asks for at least 3.
- Only 2 of 10 seeds have any record at or above 0.2 between cycles 100 and 200. One seed never reaches 0.2 in 2000 cycles.
- The result does not depend on which row is used: 0.116-0.129 at cycle 100 for rows between 0.15 and 0.85 of the excursion.

**Correction 1: "does not separate cusps from no cusps" is too broad.** Probability that a cusped default record (cycles 180-200, relief 18 cm) scores above a cusp-free record:

| Cusp-free case | Relief | Q_p | Probability |
|---|---|---|---|
| Randomness 60 % | 1.3 cm | 0.129 | 0.60 |
| Randomness 80 % | 0.9 cm | 0.100 | 0.81 |
| alpha 0.004 | 0.3 cm | 0.070 | 0.96 |
| Steady 23 degrees | 2.6 cm | 0.054 | 1.00 |

It fails for the randomness sweep (78 % of the cusp-free 60 % records pass the thesis "above 0.1" rule) and works for the other two cases.

**Correction 2: the missing bin-width factor is not the cause, and the suggested fix does not help.**

- A real cusped bed tiled twice alongshore scores the same (0.182 and 0.182). The factor is a constant at fixed domain length.
- The implemented flat-bed value (0.085-0.098; white-noise floor 0.068) already matches the published flat-bed 0.05-0.1. Adding the factor would move it to about 2.
- A 5-bin smoothed estimate with the factor separates no better (probabilities 0.39 and 0.75 for the two randomness cases).
- The shortfall is in the beds: the developed mid-swash line is less pure than the published one.

**Fig. 8 is partly reproduced, not missed.** Q_p within 50 cycles of a horn-count change averages 0.139 against 0.186 elsewhere, and is lower in all 10 seeds. Late-time values are about 0.2. The report's "with dips" is fair. Fig. 6 (three of four curves) and thesis Fig. 5.11 are not reproduced.

## X5. Horn migration and oblique approach: confirmed

Script: `v_x5.py`, `plot_x5.py`.

**800 to 1400 cycles (16 runs: builder's stored seeds 1-6 and my seeds 31-40).**

- 7 runs keep their horn count; mean nearest-horn displacement 0.07-0.22 m, largest single horn 0.8 m.
- 9 runs lose one or two horns; the remaining horns stay within about 0.3 m.
- Correlation of the lower-swash pattern at the two times: median +0.71, minimum +0.54. The published half-spacing shift would give a value near -1.
- No run shows the migration the paper describes. "Frozen" is exact for 7 runs; the other 9 coarsen without migrating.
- The builder's own `fig789.json` already shows this (seed 4: 2.5, 7.2, 11.9, ... at 800 and 2.4, 7.2, 11.8, ... at 1400).

**6 degrees after cycle 100.** Relief 19.4 cm at cycle 200 against 18.2 cm for the control; horn counts the same; rigid drift 0.30 m in 100 cycles. The paper reports very strong changes in position and spacing.

**23 degrees after cycle 100.** Relief 2.6 cm at cycle 200, 4.1 cm at 300, 8.7 cm at 500 under unchanged forcing.

**Steady oblique approach from a plane beach (5 seeds).**

| Angle | Relief at 200 | 500 | 1000 cycles | Relief first at 0.3 Hs |
|---|---|---|---|---|
| 0 | 19.0 cm | 20.9 | 22.8 | cycle 70-110 |
| 10 | 14.4 | 27.4 | 31.5 | 120-195 |
| 13 | 3.0 | 8.9 | 38.3 | 460-575 |
| 15 | 2.8 | 9.5 | 38.0 | 445-575 |
| 23 | 2.7 | 8.0 | 45.4 | 515-595 |
| 30 | 2.7 | 5.6 | 37.1 | 555-705 |

- The 1000-cycle beds (`out/x5_oblique_maps.png`) show 4-7 large skewed embayments with relief above the swash height.
- Caveat: neither paper says how long its oblique plane-beach test ran. The report's "no cusps for strongly oblique swash: reproduced" holds to about 300 cycles only.

## X6. Randomness in launch speed: confirmed

Script: `v_x6.py`, `plot_x6.py` (10 seeds, 300 cycles, records every cycle). Median cycles to relief 0.1 Hs:

| Range parameter r | As coded, u0 [1-r, 1] | Symmetric, u0 [1-r, 1+r] | Width r about u0, u0 [1-r/2, 1+r/2] | No randomness, speed lowered to the rms of column 1 | Published |
|---|---|---|---|---|---|
| 0.8 % | 27.5 | - | - | - | 25 |
| 10 % | 34.5 | 27.5 | 29 | 33.5 | 35 |
| 20 % | 45.5 | 27 | 27.5 | 50.5 | 55 |
| 30 % | 66.5 | 27.5 | 26.5 | none | 85 |
| 40 % | 106.5 | 27 | 27 | none | 130 |
| 50 % | 3 of 10 seeds (233-297) | 26.5 | 27.5 | none | 180 |
| 60 % | none | 28 | 27.5 | none | none |
| 80 % | none | 26 | 27 | none | none |

- With the mean speed fixed, relief at 200 cycles is 17.7-19.4 cm at every range and cusps are well formed at +-80 % (`out/x6_maps.png`), with fewer horns (5-6) because the fastest particles run further.
- Lowering the speed with no randomness slows formation by the same amount at 10-20 %. At 2.14 m/s and below it stops cusps altogether, which is the model's known small-excursion limit.
- So the match to Fig. 3 exists only under the one-sided reading. The paper's wording ("range width", "% of the average velocity") does not settle which reading is right; the default 2.48-2.50 m/s fits the one-sided one.
- The rule is stated in a code comment in `Params`, but `REPORT.md` does not list it among the unpublished choices and rates Fig. 3 "Reproduced".
- Under the fixed-mean readings the model also misses Werner & Fink's "no cusps for very irregular swash".

## On the three unpublished choices

Only one is touched by this work. Choice 3 (bed change applied one step downstream) is described accurately, but its effect on Fig. 5 is temporary. It adds about 2.4e-4 m2 per m per cycle to the swash zone (+0.012 at 50 cycles). After about 150 cycles the export at the swash/strip junction outweighs it (X2). The junction rule (strip capacity tied to each particle's exit speed, `surf_mode` 0) is the choice that matters for the long run, and it is not in the report's list.

## Scripts

All in `review/verify_reproduction/`; run from the project folder as `python3 review/verify_reproduction/<script>`.

| Script | Tests | Output in `out/` |
|---|---|---|
| `vc.py` | helpers: runner, relief, horn count, launch-rule subclass | - |
| `v_x1.py`, `plot_x1.py`, `v_seamcheck.py` | X1 | `v_x1.txt`, `x1_maps.png` |
| `v_x2.py`, `v_x2b.py` | X2, including the `cap_limit` test | `v_x2.txt`, `v_x2b.txt`, `fig9_runs.npz` |
| `v_x3.py` | X3 | `v_x3.txt` |
| `v_x4.py`, `v_x4b.py`, `v_x4c.py` | X4 (run `v_x2.py` first) | `v_x4.txt`, `v_x4b.txt`, `v_x4c.txt` |
| `v_x5.py`, `plot_x5.py` | X5, and Q_p near reorganisations | `v_x5.txt`, `x5_oblique_maps.png` |
| `v_x6.py`, `plot_x6.py` | X6 | `v_x6.txt`, `x6_maps.png` |

## Limits

- The thesis was not available to me, so thesis-only targets (Figs 5.11, 6.5-6.6; "no cusps above about 10 degrees") rest on the note-takers' reading.
- X1, X3 and the steady-oblique runs used 5 seeds; the S = 3.6 m and `cap_limit` runs used 3 and 5.
- I did not test the two-fraction extension.
