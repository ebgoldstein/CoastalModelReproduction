# Adversarial audit of the baseline reproduction claims (reviewer key: baseline_audit)

Written 2026-10-09. Reviewer role: try to refute claims C1-C8 about the default single-grain model with independent runs (seeds 11-20) and independent diagnostics, and list published behaviours the claim list leaves out.

## Read this first

- **None of C1-C8 is contradicted outright.** C7 and C8 are supported. C1-C6 are supported only loosely; the reasons are in the table below.
- **The more serious problems are things the claim list does not mention.** Five published behaviours are missed and undisclosed (X1-X5), and one claimed agreement (C4, launch-speed randomness) depends on an unlisted implementation choice (X6).
- **I could not open the two PDFs** the user supplied (`/Users/ebgoldstein/Downloads/Werner_and_Fink_1993_OCR_articlepages.pdf`, `Coco_et_al_2000_OCR.pdf`): the operating system refused access (EPERM) for both the file reader and the shell, and `papers/` in the project is empty. Every "published" value below is therefore taken from `research/coco2000_figures.md`, not checked against the papers by me. The Werner & Fink pp. 969-971 gap noted in `canonical_spec.md` is still open.
- The builder's stored results are reproducible: re-running seeds 1-3 of the FIG9 configuration gave beds identical to `results/repro/fig789.npz` at 200 and 2000 cycles (max difference 0.0). `python3 -m pytest tests -q`: 12 passed. Sediment is conserved to 2e-13 m3 over 2000 cycles.
- Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was edited. All scripts and outputs are in `review/baseline_audit/` (outputs in `review/baseline_audit/out/`).

## How things were measured

Horn counts use three measures of my own (in `review/baseline_audit/aud.py`), none of which calls `diagnostics.horn_positions`:

- **contour**: seaward bulges of the bed contour that sits at x_swash + 0.25 S on the plane beach (minima of its cross-shore position after 0.2 m Gaussian smoothing, prominence at least 5 cm and 0.3 standard deviations).
- **zc**: zero up-crossings, with hysteresis, of the detrended bed elevation along the mid-swash grid line.
- **fft**: integer wavenumber of the periodogram peak of that line.

I also ran the builder's `horn_positions` on my beds. It agrees with my contour count within one horn in almost every case, so the builder's counting is not the weak point. I checked the counts by eye on contour maps (`out/c1_maps_*.png`, `out/c7_maps_200.png`).

"Relief" means the builder's measure (95th minus 5th percentile of the 0.2-0.9 S band-averaged anomaly) unless stated; "my relief" is the crest-to-trough range of the smoothed elevation along the line at x_swash + 0.3 S. Hs = 0.319 m.

## Claims C1-C8

| Claim | Verdict | My numbers (seeds 11-20) |
|---|---|---|
| C1 FIG9 horn counts | loosely supported | 50: 9-12; 200: 7-9; 400: 7-9 (claimed 7-8); 800: 6-7 (claimed 7-8); 1400: 5-7 (claimed 6-7); 2000: 4-7 by method, 5-6 with the builder's own diagnostic (claimed 6-7) |
| C2 FIG5 profile at 100 cycles | loosely supported | peak +3.49 to +3.91 cm at 4.65 m; erosion 3.03-3.24 cm at 2.85-2.95 m; volumes 0.0351-0.0374 m2/m; the lowest 0.68 m (not 0.5 m) of the swash zone erodes |
| C3 alpha | loosely supported | alpha <= 0.004: relief 0.22-0.39 cm at 800 cycles, never above 0.43 cm in 4000; exponent -2.0 (builder's relief), -2.2 (my relief) over 0.007-0.02 |
| C4 randomness | loosely supported | medians 28, 34, 46, 63.5, 107 cycles at 1, 10, 20, 30, 40 % (claimed 35, 38, 52, 72, 117); 50 %: 1 of 10 seeds reaches the threshold (cycle 228); 60 % and 80 %: none |
| C5 exponent | loosely supported | horns at 200 cycles: 10.6, 8.4, 7.8, 7.0 for exponents 2-5; exponent 1 moves nothing (by construction) |
| C6 horn-divergent flow | loosely supported | at 150 cycles 29 % of horn-entering particles leave opposite bays, 15 % opposite horns; at 400 cycles 10.5 % and 51 % |
| C7 FIG1 horn counts | supported | 9-11 (contour), 8-11 (zc and builder's diagnostic); gap CV 0.13-0.24 against about 0.14 published |
| C8 known misses | supported | all four confirmed; details below |

### C1. FIG9 horn counts through time

Counts for seeds 11-20 (sorted), by method:

| Cycle | contour | zc | builder's diagnostic on my beds | Claimed | Published |
|---|---|---|---|---|---|
| 50 | 10-12 | 9-12 | 9-12 | 9-12 | 8 |
| 200 | 7-9 (mean 8.4) | 7-9 | 7-9 | 7-9 | 8 |
| 400 | 7-9 (two seeds at 9) | 7-9 | 7-9 | 7-8 | 7 |
| 800 | 6-7 (one seed at 6, none at 8) | 6-7 | 6-7 | 7-8 | 7 |
| 1400 | 6-7 | 5-7 | 5-7 | 6-7 | 7 |
| 2000 | 5-7 (two seeds uncountable) | 4-6 | 5-6 | 6-7 | 5-6 |

- The claimed ranges are each about one horn too narrow at 400, 800, 1400 and 2000 cycles.
- At 2000 cycles my seeds sit closer to the published 5-6 than the claim does.
- The 200-cycle pattern is less regular than published Fig. 9c: gaps 2.3-6.0 m, coefficient of variation 0.09-0.21 (published 3.4-4.0 m, about 0.06). Only 2 of 10 seeds have every gap within 20 % of the mean.
- By 2000 cycles the bed is badly distorted (see X2); two seeds cannot be counted with the contour method at all.

### C2. FIG5 mean profile at 100 cycles

- All stated numbers hold on seeds 11-20 (table above). Seed-to-seed scatter is small.
- The stated mismatch is understated. Against the digitised published profile the model mean has rms difference 1.35 cm and correlation 0.73:
  - the erosion-to-accretion crossover is at 3.67-3.70 m (published 3.15-3.2 m), so the lowest 0.68 m of the swash zone erodes;
  - between 0.85 and 1.65 m the model **accretes** 0.46 cm on average where the published profile erodes 1.6 cm;
  - the seaward 0.8 m gains 0.55 cm (published: no change);
  - net swash-zone gain is 0.0165 m2/m (0.028 counting only the accreting part), against about 0.040 published.
- The pattern does not last: see X2.

### C3. Transport coefficient

- alpha 0.002, 0.004, 0.005: no cusps in any of 10 seeds at 800 cycles (relief at most 0.63 cm), and none in 4000 cycles for 0.004 and 0.005 (3 seeds each, relief never above 0.9 cm).
- The cut-off is sharp: 0.006 gives 0.9-1.8 cm, 0.007 gives 3.6-15 cm at 800 cycles. The smallest published value that forms cusps (0.007) sits right on the model's threshold.
- Cycles to relief 0.15 Hs, medians: 167, 63, 39, 31.5, 19 at alpha 0.007, 0.010, 0.013, 0.015, 0.020.
- Fitted exponent over 0.007-0.02: -2.01 (builder's relief), -2.17 (my relief). Over 0.010-0.02 only: -1.71.
- It is not a power law. The local exponent is -1.8 between 0.015 and 0.02 and -2.7 between 0.007 and 0.010 (slowing near the threshold). The published points curve the other way (-1.9 down to -1.6).
- Not stated in the claim: at the chosen 0.15 Hs criterion the model is 2.5 to 3.8 times faster than published (19, 31.5, 63, 167 against 70, 120, 240, 420). With 0.3 Hs it is 1.7 times faster at 0.010-0.020, and 8 of 10 seeds never get there at 0.007.
- Not listed as an unpublished choice: `Params.cs` converts alpha to a capacity coefficient with a factor a/(a-1), which is 1.5 for the cubic law. A factor 1.5 in alpha is roughly a factor 2.2 in formation time by the model's own scaling. The default alpha of 0.013 is also a tuned value.

### C4. Randomness in launch speed

- One-sided range as coded (`u0 * [1 - r, 1]`), cycles to relief 0.1 Hs, median [min, max] of 10 seeds, recorded every cycle:
  - 1 %: 28 [25, 33]; 10 %: 34 [31, 39]; 20 %: 46 [41, 52]; 30 %: 63.5 [60, 79]; 40 %: 107 [90, 133].
  - These are 10-20 % below the claimed values; about 2 cycles of that is the builder's 5-cycle recording cadence.
- 50 %: weak irregular features of 2.0-2.8 cm at 200 cycles that decay to 1.1-2.1 cm by 400. One seed crosses 0.1 Hs at cycle 228. With my line-based relief all 10 seeds cross 0.1 Hs, median 185 cycles (published: 180). 60 % and 80 %: nothing.
- The trend is not caused by randomness. See X6.

### C5. Transport exponent

- Horns at 200 cycles, mean of 10 seeds (contour / zc / builder's diagnostic): exponent 2: 10.6 / 9.9 / 10.3; 3: 8.4 / 8.1 / 8.3; 4: 7.8 / 7.4 / 7.4; 5: 7.0 / 6.5 / 6.8. Claimed 10, 8.3, 7.7, 7.3.
- Exponent 1 moves no sediment because `Params.cs` returns zero for exponents of 1 or less. Exponent 1.5 does move sediment (up to 9 cm locally) but forms no cusps.
- The fall with exponent is mostly a difference in development stage, not in selected spacing. Relief at 200 cycles runs from 7-10 cm (exponent 2) to 22-41 cm (exponent 5), and the model coarsens as relief grows. Counting horns when relief first reaches the same value:

| Relief reached | Exponent 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| 0.3 Hs | 9.1 | 9.5 | 8.8 | 8.6 |
| 0.4 Hs | 8.7 | 8.9 | 8.7 | 8.2 |
| 0.5 Hs | 7.1 | 8.4 | 8.0 | 7.7 |

  At matched relief the counts differ by 10 % or less, against the factor 1.6 in spacing of thesis Fig. 5.5.

### C6. Horn-divergent flow

Independent test: freeze the bed, launch 3000 test particles uniformly alongshore, track them with `core.move_particle` only, and classify entry and exit positions with my contour-based horn and bay zones (each about 35 % of the shore).

| Bed age | Horn to bay | Horn to horn | Bay to bay | Bay to horn | Share of all exits in bays / in horns |
|---|---|---|---|---|---|
| 50 cycles | 62 % | 8 % | 98.5 % | 0 % | 75 % / 3 % |
| 150 cycles | 29 % (21-42) | 15 % | 98 % | 0 % | 55 % / 5 % |
| 400 cycles | 10.5 % (5-19) | 51 % (35-68) | 96 % | 0 % | 46 % / 18 % |

- At 50 and 150 cycles the claim holds in every seed, and my 150-cycle numbers match the builder's (0.35, 0.064, 0.945, 0.0).
- The in-model accumulators agree: net onshore transport over horns and net offshore in bays, and upper-swash alongshore flow directed horn to bay (correlation 0.94-0.96). Lower-swash alongshore flow shows no such pattern (0.0 to -0.2).
- At 400 cycles the specific statement fails: particles entering opposite horns leave opposite horns five times more often than opposite bays. Net divergence remains, but it weakens steadily with cusp age.

### C7. FIG1 configuration

- Horns at 200 cycles: 9, 10, 9, 10, 10, 10, 9, 9, 11, 10 (contour); 8-11 by zc and by the builder's diagnostic.
- Gaps 2.8-6.8 m, CV 0.13-0.24; 67-90 % of gaps within 20 % of the mean (published: 90 %, CV about 0.14 including the short seam gap). "Less regular than published" is fair, and only slightly so.

### C8. Known misses

- **(a) Angle of repose.** Confirmed. Cycles to 0.15 Hs and 0.3 Hs are identical (39 and 79.5) for no limit, 20, 25, 30 and 35 degrees. The limiter does fire (beds differ by up to 2 cm at 100 cycles for 20-30 degrees) but changes nothing measurable. It is also inert on formation time under the literal "plane" smoothing (24 and 49.5 cycles at every angle), so switching smoothing rule would not recover thesis Fig. 5.7.
- **(b) Oblique approach.** Confirmed. 13 degrees: relief keeps growing (ratio of relief at 200 to relief at 100 cycles 1.55, range 1.35-1.98) and reaches 30 cm by cycle 500, more than the 21 cm of the normal-incidence control. 23 degrees: relief falls to 0.22 of its value (0.15-0.32). Additions are under X5.
- **(c) Small excursions.** Confirmed, and it is a resolution effect rather than a property of the rules. Default cells: no cusps at S = 1.0 and 1.2 m (relief at most 0.06 Hs), marginal at 1.4 m (6 of 10 seeds), all seeds at 1.5 m. With 0.05 m cells cusps form at 1.0, 1.2 and 1.4 m with spacing 2.25, 2.4 and 2.6 m, against 2.1, 2.4 and 2.6 m published. A 3 x 3 footprint with 0.1 m cells also forms them (1.87, 2.35, 2.75 m) but relief runs away to 3-4 Hs.
- **(d) Spacing over excursion.** Confirmed, but the ratio is not a constant. Fit through the origin at 200, 400, 800, 1500 cycles: 1.53, 1.56, 1.84, 2.02 (builder's diagnostic on my seeds); 1.73, 1.83, 2.11, 2.40 (my zc count). Per excursion at 1500 cycles the builder's diagnostic gives 2.43, 2.70, 2.98, 2.55, 1.91, 1.77 for S = 1.8, 2.4, 3.0, 3.6, 6.1, 8.0 m. The "about 2.1" is an average over a ratio that depends on S and is still rising with time.

## Published behaviours missing from the claim list

### X1. Figs 10 and 11: the bump is not destroyed and the bar only halves (serious)

Published: both features are gone after 200 cycles. Measured by differencing against the plane-beach run with the same seed (5 seeds, heights 2, 5, 10 cm), using zero-mean templates so that evenly spread sediment counts as gone:

| Feature | Left at 100 | 200 | 400 | 800 cycles |
|---|---|---|---|---|
| Bar (ridge at 3.0 m) | 0.56 | 0.41-0.43 | 0.40-0.41 | 0.44-0.63 |
| Bump (7.2 x 1.4 m) | 0.71 | 0.71-0.76 | 0.70-0.76 | 0.32-0.53 |

- The 5 cm bar becomes a 2.4 cm hump spread from about 1 to 4 m and stops decaying.
- Three quarters of the bump is still there at 200 and 400 cycles.
- Cusps do form over both at about the plane-beach count (7-9).
- The builder's own `results/repro/fig1011.json` shows the same (bump fraction left 0.96-1.16 at 200 cycles) but the result is in neither the claims nor the known misses.

### X2. The Fig. 5 pattern reverses with more cycles; sediment piles up at the seaward edge (serious)

Published text: runs with more cycles confirm swash-zone accretion; no mean change in the seaward 0.8 m.

- FIG9 configuration, net swash-zone volume change (m2 per m, mean of 10 seeds): +0.018 at 100 cycles, +0.016 at 200, 0.000 at 400, -0.043 at 800, -0.077 at 1400, -0.125 at 2000. Every seed is negative from 800 cycles.
- FIG5 configuration at 400 cycles: swash net -0.018 (range -0.031 to -0.003); the largest mean accretion is in the seaward-most cell (+5.6 cm); the seaward 0.8 m has gained 4.6 cm.
- The seaward 0.5 m of the FIG9 domain gains 2.6 cm by 200 cycles and 15 cm by 2000 on average, with single cells up to 61 cm.
- Local bed change at 2000 cycles reaches +0.61 m and -0.47 m, which is 1.9 and 1.5 times the swash height.
- The landward limit of change moves from 4.25 m (to 150 cycles; published about 4.7 m) to 5.17 m on average at 2000 cycles. In one seed it reaches 6.05 m in a domain that ends at 6.15 m, so that run is touching the landward boundary.
- For larger excursions the active zone roughly doubles in width over 1500 cycles (S = 3.6 m: change reaches 9.4 m against a nominal run-up limit of 5.8 m).

### X3. Relief and bed mobility are several times larger than the thesis time series (serious)

Published (thesis Figs 6.5, 6.6 as read by the note-takers): over 600 cycles including formation, forced destruction and re-formation, the bed at one grid point ranges over about 2 cm at the base of the swash zone and about 4.5 cm inside it, about 1 cm in the first 100 cycles; cycle-to-cycle jitter 0.1-0.3 cm.

- Same sequence in the model (23 degrees during cycles 100-200, 5 seeds), median over all alongshore points: 11.6 cm at the base of the swash zone, 13.6, 22.3 and 13.0 cm at 0.25, 0.5 and 0.75 S; 3.4-4.7 cm in the first 100 cycles. Even the least active point at the swash base moves 5.0 cm.
- Jitter is 0.25-0.32 cm, which matches. The per-cycle transport is about right; the cumulative growth is too large.
- Horn-to-bay relief is 12 cm at 100 cycles, 18.5 cm at 200 and 31 cm at 2000 (0.4 to 1.0 Hs). `coco2000_figures.md` says a re-implementation with 200-cycle horns tens of centimetres above the bays is inconsistent with Fig. 5 and those thesis figures.
- Caveat: the published values are single-point read-offs of figures I could not view.

### X4. Q_p as implemented does not track cusp development (serious for Figs 6 and 8 and thesis Fig. 5.11)

- FIG9, 10 seeds: Q_p is 0.07-0.10 in the first 10 cycles and averages 0.13 at 100 cycles (published 0.24), 0.14 at 200, 0.19 at 800, 0.13 at 2000. After cycle 100 only 26 % of records are at or above 0.2 and 15 % are below 0.1.
- Pooled correlation between Q_p and relief: -0.12.
- Runs with no cusps score the same as runs with cusps: 80 % randomness gives 0.124 (relief at most 1.2 cm) and the default gives 0.140. Thesis Fig. 5.11 falls monotonically from 0.24 to 0.06; the model gives 0.14, 0.18, 0.20, 0.13, 0.12 at 1, 20, 40, 60, 80 %.
- Oblique runs: 0.131 at cycle 100; at cycle 200 it is 0.141 (control), 0.139 (6 degrees), 0.121 (13 degrees), 0.058 (23 degrees). Published: 0.225, 0.13, 0.045, 0.06.
- `diagnostics.peakedness` sums k P^2 over periodogram bins without the bin-width factor, so the value carries units of 1/m and scales with the wavenumber of the peak. Checked on synthetic beds: a perfect 7-cusp sinusoid scores 0.48 and an 8-cusp one 0.55; white noise scores 2/L, which is 0.068 on the 29.2 m domain and 0.034 on one twice as long. Coarsening lowers it by construction.

### X5. Fig. 9 dynamics and the oblique cases beyond C8(b)

- **Frozen horns.** Between 800 and 1400 cycles the published horns all move about 2 m (half a spacing). In the model the mean displacement is 0.07-0.27 m in 8 of 10 seeds (largest single horn 0.6 m); the other two seeds lose or shift a horn. The "never a frozen pattern" criterion is not met.
- **6 degrees.** Published: Q_p decays from 0.24 to 0.13 while cusps shift and change spacing. Model: relief and Q_p track the control, the pattern drifts 0.3 m in 100 cycles, horn count unchanged.
- **23 degrees, later.** Relief falls to 2.6 cm at cycle 200 but grows back to 8.0 cm by cycle 500 under the same forcing.
- **Steady oblique approach from a plane beach** (thesis: no cusps above about 10 degrees). At 13, 15 and 23 degrees relief is 2-3 cm at 200 cycles but 37-43 cm at 1000 cycles with 5-7 horns, larger than at normal incidence (23 cm). Obliquity delays the pattern; it does not prevent it.
- **Coarsening time varies by seed** as in Fig. 7: the count settles at 7 or fewer between cycles 125 and 705. That part is reproduced.

### X6. The randomness result comes from the lower mean speed, not from randomness (serious for C4)

`CuspModel._launch` draws speeds from `u0 * [1 - r, 1]`, so 40 % randomness also lowers the mean of u squared to 0.65 of its nominal value and the mean excursion to about 1.2 m. I subclassed the model in my own script to draw `u0 * (1 +- r)` instead (same mean speed):

| Range | Cycles to 0.1 Hs (median) | Relief at 200 cycles | Horns at 200 |
|---|---|---|---|
| none | 28 | 18.6 cm | 8-9 |
| +-20 % | 26 | 17.8 cm | 8-9 |
| +-40 % | 30 | 16.8 cm | 7-9 |
| +-50 % | 29 | 17.2 cm | 6-9 |
| +-80 % | 27 | 18.6 cm | 6-7 |

- With the mean held fixed, randomness of any size has no effect on formation time. Maps: `out/c4_sym_maps.png`.
- The one-sided slowing is roughly what the model's own alpha scaling predicts for the reduced transport, plus the loss of cusps below 1.5 m excursion (C8c) at 50 %.
- Which range Coco used is not stated in the notes. The default (2.48-2.50 m/s) fits the one-sided reading; the axis label ("percentage of the average velocity") fits the symmetric one. Under the symmetric reading the model fails Fig. 3 completely.

### X7. Fig. 12 stability diagram (not in the claims; partly reproduced)

19 cells of the published table, 3 seeds, 300 cycles; persist means horn count unchanged and correlation with the imposed sinusoid above 0.7.

- With the builder's `diagnostics.cuspate_beach` (perturbation proportional to distance from the swash base): 14 of 19 agree. All five misses are published "equilibrium" cells that the model destroys: imposed spacing 3, 10 and 11 m at prominence 0.2; 7 m at 0.05; 5 m at 0.005. The stable tongue is too narrow.
- With eq. 8 read literally (x from the seaward edge, as `coco2000_figures.md` itself assumes in its relief arithmetic): 17 of 19 agree. The two misses persist where the paper has destruction (12 m at 0.2; 8 m at 0.05).

### X8. The angle-of-repose rule is not enforced (code defect, small effect on the baseline)

- FIG9 beds contain cell-to-cell steps above the 30 degree limit (5.77 cm) from about 400 cycles. In the four seeds I examined (11, 15, 17, 20): 0-42 pairs at 400 cycles, 30-119 at 800, 132-213 at 2000, with steps up to 16-26 cm (58-69 degrees). Across all ten seeds the steepest step at 2000 cycles is 11-26 cm. With a 20 degree limit the steepest step is already 5.2 cm (limit 3.6 cm) at 200 cycles.
- All offending pairs are seaward-facing scarps at the landward limit of run-up, with the higher cell an untouched cell of the original plane.
- Cause: `core.repose_sweep` only tests whether a cell inside its window stands too far above a neighbour. A neighbour just outside the window that stands too far above a window cell is never tested, so each sweep can leave an over-steep pair at the window's landward edge. One further call of the same function centred on such a pair removes it (105-201 transfers).

### X9. Things that do reproduce and were not claimed

- Constant and pyramidal kernels give no regular cusps, only a rough steep step with 32-40 cm relief (`out/x_kernels_200.png`). Note the builder's relief threshold alone would call this cusps.
- Cycles to 0.3 Hs rise linearly with particle spacing: 29, 54, 72, 121, 133 for spacings 1-5 (R squared 0.97; thesis Fig. 5.4 is linear too, with a steeper ratio).

## The three unpublished choices

1. **Time step (one cell per step at launch speed).** Described correctly. It is not a neutral numerical parameter: halving it (same lag time) slows formation from 39 to 54 cycles (0.15 Hs) and from 72 to 124 cycles (0.3 Hs) and lowers 200-cycle relief from 18 to 14 cm, because the patch re-grading in choice 2 then happens twice as often per unit of particle path. Horn count at 200 cycles is unchanged (8-9).
2. **Re-grading each visited patch to its best-fit plane.** Described correctly; mode 3 of `core.footprint_change` with theta = 1 sets the patch to its plane plus a uniform increment. I think it is defensible but too strong.
   - For it: the literal fill-lows / shave-highs rule gives a rough scarp rather than regular cusps, relief of 0.7-1.0 m, relief growth even at alpha 0.002, and a formation-time exponent of -1.2; relax gives -2.0 against -1.7 published.
   - Against it: the smoothing rate is set by particle visits, not by the amount of sediment moved. That produces the sharp alpha cut-off at 0.006, the inert angle of repose (C8a), no cusps at all with a 7 x 7 footprint or 0.2 m cells (relief 0.3-0.9 cm), no cusps below 1.5 m excursion (C8c), and the time-step dependence above. Weaker re-grading does not help: theta 0.25 gives 44 cm relief at 400 cycles.
3. **Bed change applied one step downstream (lag).** The description is accurate for the code, with one qualification: the change belongs to the path segment just travelled, so relative to that segment's mid-point the offset is 1.5 steps, not 1. More important, the lag manufactures the Fig. 5 signal directly. Net swash-zone change at 100 cycles in the FIG5 configuration:

| Lag (steps) | 0 | 0.5 | 1 | 1.5 | 2 | mid-point rule |
|---|---|---|---|---|---|---|
| Swash net (m2/m) | -0.006 | +0.009 | +0.017 | +0.026 | +0.036 | -0.009 |
| Peak accretion (cm) | none in swash | 1.6 | 3.7 | 6.0 | 8.7 | - |

   - Without the lag the swash zone loses sediment. The published volume (about 0.040) would need a lag of 2 steps, which overshoots the peak threefold.
   - No lag moves the crossover from 3.45-3.65 m to the published 3.15-3.2 m.
   - So "lag 1 reproduces Fig. 5" means one number (peak height) was matched with one free parameter.

## Scripts and outputs

All in `/Users/ebgoldstein/Documents/Evan/CoastalModel_Benchmark/BC_ClaudeOpus55/review/baseline_audit/`; run from the project folder as `python3 review/baseline_audit/<script>`. At most 6 worker processes were used.

| Script | What it tests | Output in `out/` |
|---|---|---|
| `aud.py` | helpers: independent horn counts, relief, runner, symmetric-randomness subclass | - |
| `c1_fig9.py`, `plot_c1.py`, `x_fig9_analysis.py` | C1; reproducibility of stored beds; Fig. 9 structure, Q_p histories, horn drift (X2, X4, X5) | `c1.json`, `c1.npz`, `c1_maps_*.png` |
| `c2_fig5.py` | C2 and the profile at 50-400 cycles | `c2.json`, `c2.npz` |
| `c3_alpha.py` | C3, including 4000-cycle runs at small alpha | `c3.json` |
| `c4_rand.py`, `c4b_sym.py`, `plot_sym.py` | C4 and X6 | `c4.json`, `c4b.json`, `c4_sym_maps.png` |
| `c5_expo.py`, `c5b_matched.py` | C5 and the matched-relief comparison | `c5.json`, `c5b.json` |
| `c6_flow.py` | C6 by frozen-bed particle tracking | `c6.json` |
| `c7_fig1.py` | C7 | `c7.json`, `c7_maps_200.png` |
| `c8abc.py`, `c8d_spacing.py`, `c8d_print.py` | C8 (a)-(d) | `c8a.json` ... `c8d.json` |
| `x_fig1011.py`, `x_fig1011b.py` | X1 | `x_fig1011.json`, `x_fig1011b.json` |
| `x_pointseries.py` | X3 | `x_pointseries.json` |
| `x_oblique_plane.py` | X5, conservation check | `x_oblique_plane.json` |
| `x_fig12.py` | X7 | `x_fig12.json` |
| `x_choices.py`, `plot_kernels.py` | lag, kernels, footprint, cell size, time step, particle spacing, alpha under "plane" | `x_lag.json`, `x_kernel.json`, `x_kernels_200.png` |

## Limits of this audit

- Published values come from the note-takers' reading of the figures, not from the papers (see top).
- The two largest excursions in C8(d) used 5 seeds; X1, X3, X5 (plane-beach oblique), X7 and the choice tests used 3-5 seeds.
- X3 compares a population of model grid points with single published points.
- I did not test the two-fraction extension, the edge-wave forcing figures of the thesis, or the pressure-gradient surrogate.
