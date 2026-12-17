> **Superseded in part (9 October 2026).** This note was written before Werner & Fink (1993) pp. 969-970 and the
> printed figures of Coco et al. (2000) had been read directly. Where it says a Werner & Fink rule or parameter is
> unknown, see `review_fidelity.md` section 1 and the header of `cuspmodel/model.py`, which record what the paper
> states and what the final code does. Thesis material quoted here is second-hand.

# Coco, Huntley & O'Hare (2000): figure-by-figure inventory, and answers on unpublished algorithm details

Research notes for the model builders. Compiled 2026-10-09. Companion to `coco2000.md` and `implementations.md` (same folder); nothing in those files is repeated here unless it is needed to read a figure.

## Read this first

- **The paper has 12 figures.** All 12 were viewed as rendered page images, and so were thesis Figs 5.1-5.24, Plate 5.1 and thesis Figs 6.5-6.6.
- **No figure in the paper or thesis states a contour interval, a time step, the default alpha, or a cusp height.** The contour lines in every bed map are finer than the scan resolution, so relief cannot be counted off the maps.
- Three results in this file are new relative to `coco2000.md` and matter for design:
  1. **Fig. 5 was digitised from the page pixels** (table in Fig. 5 below). Accretion grows landward across the whole swash zone and peaks just below the run-up limit; erosion peaks 0.5-0.7 m seaward of the swash/surf boundary and fades to nothing about 0.9 m from the seaward edge.
  2. **The swash/surf boundary is not at the same place in every run.** It is at 3 m in the Fig. 5 run (stated), about 3.3 m in Fig. 1 and about 2.2 m in Fig. 9 (both read off the side ticks).
  3. **The thesis has two model bed-elevation time series (Figs 6.5, 6.6)** that bound how much the bed moves at a fixed point: about 2 cm (base of swash) and about 4.5 cm (inside the swash) over 600 cycles.
- Tags used on every value:
  - **[S]** stated in the text or caption.
  - **[R]** read off the figure by eye. Approximate.
  - **[D]** digitised from the rendered page pixels (dark-pixel positions or mean grey level). Still approximate; method given where used.
  - **[I]** my inference or arithmetic, not the authors'.

## Sources and how they were read

| Tag | Source | Read |
|---|---|---|
| **JGR00** | Coco, Huntley & O'Hare (2000) JGR 105(C9), 21991-22002, doi:10.1029/2000JC900095 | All 12 pages, text layer plus every figure rendered from the PDF at high zoom |
| **THESIS** | Coco (1999) PhD thesis, Plymouth, ch. 5 (thesis pp. 83-114 = PDF pp. 101-132), parts of ch. 4 (pp. 78-79) and ch. 6 (pp. 124-134) | OCR text layer plus figures and equations 5.3-5.9 as page images |
| **JGR04** | Coco, Burnet, Werner & Elgar (2004) JGR 109, C04011, paragraphs 10-17 | HTML full text, model section only |
| **JGR03** | Coco, Burnet, Werner & Elgar (2003) JGR 108(C3), 3101, paragraphs 24-28 | HTML full text, model section only |

Access: both PDFs were fetched and rendered inside the built-in browser tab (pdf.js in page memory). Nothing was saved to disk.

Scan quality limits what can be read:
- JGR00 bed maps are embedded greyscale rasters: about 830 x 155 pixels per panel in Fig. 9 (about 28 pixels per metre), about 970 x 148 in Fig. 1 (about 22 pixels per metre), about 759 x 141 in Figs 10b and 11. Horn positions are good to about +/-0.3 m. Individual contour lines are not resolved.
- The thesis is mostly a black-and-white (1-bit) scan. In thesis Fig. 5.2 only the densest contour patches survive, which makes horn fronts easy to locate but loses everything else. Thesis Figs 5.15-5.16 are almost entirely black and add nothing.

---

## Geometry of the runs behind the figures

| Run | Slope | Excursion | Domain (stated) | Extent actually plotted | Swash/surf boundary | Nominal run-up limit [I] |
|---|---|---|---|---|---|---|
| Fig. 1 | 8 deg [S] | 2.4 m [S] | about 45 x 6.5 m [S] | 0-45 m x 0 to about 6.6 m [R] | side ticks at about 3.3 m [R] | about 5.7 m |
| Fig. 5 (and thesis 5.9) | 10 deg [D: fitted tan = 0.175] | 1.8 m [S, section 4 conditions] | not stated | profile drawn 0 to about 5.9 m | 3 m: the text places the swash zone from 3 to 6 m [S] | 4.8 m |
| Fig. 9, thesis 5.2 and 5.14 | 10 deg [S] | 1.8 m [S] | about 30 x 6 m [S] | 0 to 29.1-29.2 m x 0 to about 5.2 m [R] | side ticks at about 2.2-2.3 m [R] | about 4.0 m |
| Figs 7, 8 | not stated | about 1.8 m [S] | not stated | - | - | - |
| Figs 10, 11 | not stated | not stated | not stated | no axes; the panel rasters have the same aspect ratio as the Fig. 9 panels (5.35:1), so probably 29 x 5.2 m [I] | ticks at about 0.41 of panel height [R] (2.1-2.2 m if 5.2 m tall [I]) | - |

Points for the builders:
- The text says the Fig. 9 domain is about 6 m cross-shore, but the plotted axis ends near 5.2 m. Thesis Fig. 5.2(a) carries numbered axes (1.0 to 5.0 cross-shore, 1.0 to 29.0 alongshore) and confirms the plotted extent. [R]
- Thesis p. 101 says the 200-cycle state of Fig. 5.14 (= JGR Fig. 9c) differs from thesis Fig. 5.2(g) only in the random seed. So thesis Fig. 5.2 and JGR Fig. 9 are the same configuration. [S]
- Particle count per cycle at one particle per three grid points: about 150 for 45 m, about 97-100 for 29-30 m. [I]
- Swash height v0^2/2g = 0.319 m for 2.5 m/s. Along-slope run-up v0^2/(2 g sin beta) = 1.83 m at 10 deg and 2.29 m at 8 deg (stated 2.4 m). [I]

---

# PART A. Figure inventory (JGR00 Figs 1-12)

## Fig. 1. Formation of a cuspate beach (p. 21993)

**Caption (paraphrase).** (a) Initial topography; (b) topography after 200 cycles. Initial slope 8 deg; average swash excursion 2.4 m. [S]

**What is plotted.** Two stacked contour maps of bed elevation.
- Horizontal axis: alongshore distance, 0-45 m, ticks every 5 m. [R]
- Vertical axis: cross-shore distance, ticks 0-6 m, panel top at about 6.6 m. Seaward edge at the bottom; elevation rises upward. [R]
- Panel (a) carries the labels for the swash zone (upper part) and surf zone (lower part). Short ticks on the left and right frame mark the boundary at about 3.3 m. [R]
- Contour interval: **not stated, not resolvable.**

**Run parameters.**
- Stated: grid 0.1 m both ways; one particle at every third grid point on the starting grid line; cross-shore launch velocity random in 2.48-2.50 m/s; alongshore velocity random within +/-0.1 m/s (about +/-2 deg); slope 8 deg; excursion 2.4 m; 200 cycles; domain about 45 x 6.5 m. [S]
- Defaults that apply but are not restated for this run: exponent 3, 5 x 5 smoothing, 30 deg angle of repose. [S elsewhere]
- Not stated: alpha, time step, random seed.

**Quantitative content of panel (b).**
- **10 horns across 45 m**, mean spacing 4.5 m. The text also gives the spacing as about 4.5 m. [R, S]
- Horn fronts show as patches of very dense contours, each about 1.5-2 m long alongshore and 0.5-0.7 m wide cross-shore. [R]
  - Centres at about x = 1.2, 5.6, 10.5, 15.0, 19.6, 23.3, 28.0, 33.3, 38.4, 43.1 m (+/-0.4 m; eye estimates cross-checked against grey-level minima). [R, D]
  - Individual gaps about 3.8-5.3 m; the gap across the periodic seam is shorter, about 3.1 m. [R]
  - Cross-shore position: the alongshore-mean grey level is darkest at y = 3.6-3.9 m. **The horn fronts sit 0.2-0.6 m landward of the boundary tick.** [D]
- Bays show as arch-shaped bands of dense contours that bulge landward. [R]
  - Arch tops (bay heads) at y = 5.0-5.7 m, at about x = 3.3, 7.9, 12.7, 17.0, 21.2, 25.3, 30.6, 36.2, 40.7 and at the seam. [R, D]
  - Bay floors (between horn fronts, y = 3.3-5 m) have wide contour spacing, i.e. gentle slope. [R]
- Above each horn front, between y = 4 and 6 m, the contours form nested V shapes pointing seaward (a ridge). [R]
- A band of low gradient (widely spaced contours) runs along the whole beach at y = 5.9-6.3 m, strongest above the bay heads. The plane is undisturbed above about 6.4 m. [D]
- **Landward reach of the change: about 3.0 m landward of the tick, i.e. about 0.6 m beyond the nominal 2.4 m excursion.** [R, I]
- Planform depth of a cusp (horn-front line to bay head): about 1.5-2 m, i.e. 0.6-0.85 of the excursion. This is a plan dimension, not relief. [R, I]
- Seaward strip: below each horn front a narrow tongue of landward-bulging contours and dark streaks reaches down to y = 0.3-1.5 m. In front of bays the strip is smoother with broad, weak features. [R]

**Thesis counterpart.** None for the 8 deg run. Thesis Fig. 5.2 is the 10 deg analogue with a time sequence (see the section on thesis figures with no counterpart). The single point (2.4 m, about 4.9 m) in thesis Fig. 5.3 is probably this run [I].

**To count as reproduced.**
- 9-11 horns in a 45 m periodic domain after 200 cycles (4.1-5.0 m mean spacing).
- Horn fronts within about 0.5 m landward of the swash/surf boundary; bay heads near the run-up limit; a low-gradient band just beyond the nominal run-up limit.
- Visible, alongshore-alternating bed change in the seaward strip, with depressions opposite horns.
- Regular enough that all gaps lie within about +/-20% of the mean.

## Fig. 2. Sediment-transport constant versus cycles to quasi-equilibrium (p. 21994)

**Caption (paraphrase).** Relation between the sediment transport constant and the number of cycles needed to reach a quasi-equilibrium spacing. [S]

**What is plotted.** Horizontal: number of cycles, 0-450. Vertical: sediment transport constant, 0-0.025, no units on the JGR axis (thesis Fig. 5.6 labels it alpha in s^2/m). Four points and a fitted power law. [R]

**Run parameters.** Exponent 3 [S]. Thesis: 10 deg slope, 1.8 m excursion for all sensitivity runs [S]. Everything else default.

**Quantitative content.**

| alpha | Cycles to quasi-equilibrium [R] | Fit value at that N [I] |
|---|---|---|
| 0.020 | about 69-70 | 0.0203 |
| 0.015 | about 118-120 | 0.0148 |
| 0.010 | about 239-240 | 0.0099 |
| 0.007 | about 419-420 | 0.0071 |

- Printed fit: y = 0.2445 x^(-0.586), R^2 = 0.9987. [S on figure]
- Text: very small alpha gives no cusps; alpha above 0.02 gives unrealistic changes comparable to the beach slope gradient in one time step. Alpha changes the rate, not the spacing. [S]

**Thesis counterpart (Fig. 5.6).** Same four points and fit. Axes extend to 600 cycles and 0.03; the fitted curve is drawn from about 40 to about 570 cycles. Adds the unit s^2/m. [R]

**To count as reproduced.** Cycles-to-equilibrium rising as alpha falls, close to N proportional to alpha^(-1.7) (the inverse of the printed fit) [I]; final spacing unchanged across the four values; no cusps for alpha far below 0.007.

## Fig. 3. Randomness in swash excursion versus cusp existence (p. 21995)

**Caption (paraphrase).** Relation between randomness in the swash excursion and cusp existence. [S]

**What is plotted.** Horizontal axis (drawn at the top): number of cycles, 0-200. Vertical axis, increasing downward: cross-shore randomness as a percentage of the average velocity, 0-60. Six points and a smooth curve. [R]

**Run parameters.** Not restated. Randomness is applied to the cross-shore launch velocity. [S]

**Quantitative content.**

| Randomness (%) | Cycles [R] |
|---|---|
| 1 | about 25 |
| 10 | about 35 |
| 20 | about 55 |
| 30 | about 85 |
| 40 | about 130 |
| 50 | about 180 |

- Text: more randomness slows formation; above 50% no cusps; at about 20% cusps still form on reasonable timescales with spacing changes inside field variability. [S]
- **What the cycle count means is not defined.** See Part B, question 8.

**Thesis counterpart (Fig. 5.11) is a different plot of the same experiment.** Horizontal: randomness 0-80%. Vertical: Q_p after 200 cycles, 0-0.3. A dotted line at Q_p = 0.1 separates the region labelled as having cusps from the region labelled as having none. Points: (1%, 0.24), (20%, 0.165), (40%, 0.11), (60%, 0.075), (80%, 0.06). [R] The text adds that the trend is the same if the maximum Q_p over the run is used. [S]

**To count as reproduced.** Monotonic slowing with randomness (roughly 2x slower at 20%, 5x at 40%); Q_p at 200 cycles falling from about 0.24 to about 0.1 between 1% and 40%; no cusps well above 50%.

## Fig. 4. Flow patterns over a cuspate beach (p. 21995)

**Caption (paraphrase).** Flow patterns over a cuspate beach. Nothing else. [S]

**What is plotted.** A grid of arrows over a grey-shaded strip with a darker wavy band through the middle. **No axes, no scale arrow, no units, no cycle number.** [R]
- About 55-60 columns by 8 rows of arrows. [R]
- If the strip is the 29 m domain, that is one arrow per 0.5 m (every fifth cell) [I].
- The bottom five rows have long arrows of similar length; the top two or three rows have very short arrows; a blank band lies above them (no flow beyond the run-up limit). [R]

**Run parameters.** None given. Section 4 conditions (10 deg, 1.8 m) presumably apply [I].

**Quantitative content.**
- Arrows are mostly cross-shore. Columns alternate between net onshore and net offshore flow. [R]
- Onshore bands are narrow (1-3 columns); offshore bands are wider (3-5 columns). [R]
- About 8 main onshore bands across the strip, i.e. about 3.3-3.6 m apart if the strip is 29 m [R, I]. That matches the 8-horn state of the 10 deg run at about 100-200 cycles [I].
- In the lower rows, offshore-directed arrows next to an onshore band lean toward that band. In the top rows the short arrows above onshore bands fan outward and those above offshore bands point inward and down. [R]
- Reading: net onshore flow on horns, sideways transfer near the run-up limit, net offshore flow in bays. That is what the text calls horn divergent. [I]

**Thesis counterpart (Fig. 5.8).** Same vector field, crisper because it is a 1-bit scan; no background shading, only a faint speckled wavy line at mid-height. No extra information. [R]

**To count as reproduced.** Swash-averaged velocity on a coarse grid showing net onshore flow over horns, net offshore flow in bays, and alongshore components directed from horn to bay in the upper swash; flow vanishing above the run-up limit.

## Fig. 5. Alongshore-averaged cross-shore profile (p. 21996)

**Caption (paraphrase).** Average cross-shore profile at the start (planar slope) and after 100 cycles (developed cusps). [S]

**What is plotted.** Horizontal: cross-shore distance, 0-6 m. Vertical: elevation, 0-1.2 m (ticks at 0, 0.6, 1.2). Solid line: initial profile. Dotted line: 100 cycles. Vertical exaggeration about 2.8. [R]

**Run parameters.** Average over the whole alongshore domain [S]. Swash zone between 3 and 6 m [S]. Initial line fitted from the pixels has tan(beta) = 0.175, i.e. 10 deg [D]. It ends at about x = 5.9-6.0 m [R].

**Quantitative content (digitised).** Method: the page was rendered at 10x, the axes were calibrated on the tick marks (547 px per metre across, 1518 px per metre up), and in each 0.1 m bin the vertical extent of dark pixels was measured; the excess over the thickness of the solid line is the offset of the dotted line. Noise floor about 0.2 cm; overall uncertainty about +/-0.4 cm. [D]

| x (m) | Change (cm) | | x (m) | Change (cm) |
|---|---|---|---|---|
| 0.5-0.8 | 0 (below noise) | | 3.25 | +0.7 |
| 0.85 | -0.5 | | 3.35 | +1.1 |
| 0.95 | -0.7 | | 3.45 | +1.5 |
| 1.05 | -1.1 | | 3.55 | +1.8 |
| 1.15 | -1.3 | | 3.65 | +1.8 |
| 1.25 | -1.6 | | 3.75 | +2.1 |
| 1.35 | -1.9 | | 3.85 | +2.1 |
| 1.45 | -2.1 | | 3.95 | +2.2 |
| 1.55 | -2.3 | | 4.05 | +2.6 |
| 1.65 | -2.6 | | 4.15 | +2.8 |
| 1.75 | -2.8 | | 4.25 | +2.8 |
| 1.85 | -2.9 | | 4.35 | +2.9 |
| 1.95 | -3.0 | | 4.45 | +2.9 |
| 2.05 | -3.2 | | 4.55 | +3.1 |
| 2.15 | -3.4 | | 4.65 | +3.1 |
| 2.25 | -3.4 | | 4.75 | +3.1 |
| 2.35 | -3.5 | | 4.85 | +2.9 |
| 2.45 | -3.4 | | 4.95 | +2.6 |
| 2.55 | -3.4 | | 5.05 | +1.6 |
| 2.65 | -3.2 | | 5.15 | +0.7 |
| 2.75 | -3.0 | | 5.25 and above | 0 (below noise) |
| 2.85 | -2.8 | | | |
| 2.95 | -2.1 | | | |
| 3.05 | -1.3 | | | |
| 3.15 | -0.7 (crossover at about 3.15-3.2 m) | | | |

Values include the 0.2 cm noise floor; subtract it for a best estimate (peak erosion about 3.3 cm, peak accretion about 2.9 cm).

- Erosion: from about 0.85 m to about 3.15 m. Ramps up nearly linearly landward, peaks at x = 2.2-2.6 m (0.4-0.8 m seaward of the boundary), then falls to zero within 0.5 m. [D]
- Accretion: from about 3.2 m to about 5.2 m. Ramps up landward, peaks at x = 4.5-4.8 m (at or just below the nominal run-up limit of 4.8 m), then drops to zero by 5.2 m, leaving a convex shoulder at 4.8-5.1 m. [D]
- The mean profile steepens across the boundary: the change goes from -2.8 cm at 2.85 m to +0.7 cm at 3.25 m, adding about 0.09 to the local slope (0.176 to about 0.26). [D, I]
- Volumes per metre of beach: eroded about 0.051 m^2, accreted about 0.040 m^2. Balanced within the digitising error. [D, I]
- No detectable mean change in the seaward 0.8-0.9 m or landward of 5.2 m. [D]

**Thesis counterpart (Fig. 5.9).** Same plot, smaller vertical exaggeration, legend at the side. Shows the same pattern but is too small to digitise better. [R]

**To count as reproduced.** At 100 cycles: net accretion everywhere in the swash zone, increasing landward to a 2-4 cm maximum near the run-up limit; net erosion of similar volume in the seaward strip, largest just seaward of the boundary; sediment conserved; no change well landward of the run-up limit.

## Fig. 6. Peakedness Q_p for different angles of approach (p. 21996)

**Caption (paraphrase).** Variation of Q_p for different approach angles; the first 100 cycles were run with theta = +/-2 deg. [S]

**What is plotted.** Horizontal: number of cycles, 0-200. Vertical: Q_p, 0-0.3. One solid curve (theta = +/-2 deg throughout) and three broken curves that branch off at cycle 100 (6, 13 and 23 deg). [R]

**Run parameters.** Cross-shore velocity about 2.5 m/s, alongshore component random about +/-2 deg for the first 100 cycles; then the alongshore launch component is changed to give an oblique approach [S]. Q_p is computed from the wavenumber spectrum of bed elevation along one alongshore grid line near the centre of the swash zone [S].

**Quantitative content.** [R]

| Cycle | +/-2 deg | 6 deg | 13 deg | 23 deg |
|---|---|---|---|---|
| 1-2 | 0.04 | | | |
| 10-30 | 0.05-0.09, noisy (0.085 at 13, 0.095 at 19, 0.07 at 25) | | | |
| 35 | 0.10 | | | |
| 40 | 0.15 | | | |
| 47 | 0.18 | | | |
| 60-70 | 0.195-0.20 | | | |
| 85 | 0.22 | | | |
| 100 | 0.24 | 0.24 | 0.24 | 0.24 |
| 110 | 0.24 | 0.22 | 0.22 | 0.15 |
| 120 | 0.25 | 0.22 | 0.17 | 0.115 |
| 130 | 0.245 | 0.21 | 0.10 | 0.075 |
| 140 | 0.25 | 0.20 | 0.05 | 0.055 |
| 150 | 0.235 | 0.165 | 0.05 | 0.05 |
| 175 | 0.24 | 0.14 | 0.04 | 0.06 |
| 200 | 0.225 | 0.13 | 0.045 | 0.06 |

- The rise is not smooth: slow and noisy to cycle 30, then a fast climb from 0.09 to 0.18 between cycles 30 and 47. [R]
- Text: larger angles destroy cusps faster and return Q_p to flat-beach values; at about 6 deg the cusps survive but shift and change spacing. [S]

**Thesis counterpart (Fig. 5.10).** Identical data drawn with solid lines. The thesis adds, in text only, that starting from a plane beach no cusps form above about 10 deg. [S]

**To count as reproduced.** Flat-beach Q_p of 0.04-0.09; Q_p of 0.2 or more by cycle 60-100; collapse to 0.04-0.06 within about 40-50 cycles at 13 and 23 deg; partial decay to about 0.13 at 6 deg.

## Fig. 7. Spectra through time for two random seeds (p. 21997)

**Caption (paraphrase).** Contour spectra of an alongshore grid line inside the swash region during cusp formation and development (excursion about 1.8 m). The two runs differ only in the random seed. [S]

**What is plotted.** Two panels, (a) and (b). Horizontal: number of cycles, 0 to about 900 in (a) (ticks every 100) and 0-1200 in (b) (ticks every 200). Vertical: cusp spacing (wavelength), 0-10 m, linear. Unlabelled contours of spectral density. [R]

**Run parameters.** Same parameters, different seed for the launch positions and the two velocity components [S]. Grid line approximately at the centre of the swash zone [S]. Contour levels, window and normalisation not stated.

**Quantitative content.** [R]
- Run a:
  - A narrow, weak ridge at 3.0-3.5 m (centre about 3.2 m) from about cycle 20 to about cycle 400.
  - Between cycles 300 and 450 the ridge climbs to about 4 m.
  - From about cycle 450 a strong, steadily growing peak at 3.9-4.0 m (contours span 3.4-5.8 m).
  - Low-level contours reach 6-10 m between cycles 250 and 800.
  - A weak ridge near 2.1 m (the harmonic) appears after cycle 700.
  - Text: final spacing of 4 m reached after about 400 cycles. [S]
- Run b:
  - A ridge at about 3.5-3.6 m (contours 3.0-4.1 m) from about cycle 100 to about cycle 850; the outermost contour starts at cycle 40-50.
  - After about cycle 850-900 a broad peak appears at about 4.2 m (contours 3.8-6.5 m), while a narrow dense band persists at 3.3-3.6 m to cycle 1200.
  - Text: the same condition is reached only after more than 800 cycles. [S]
- The ridge positions match the discrete harmonics of a 29.1 m domain: 9 cusps = 3.23 m, 8 = 3.64 m, 7 = 4.16 m. Run a goes 9 to 7; run b goes 8 to 7. [I]

**Thesis counterpart (Fig. 5.12).** Identical.

**To count as reproduced.** Two seeds giving the same early spacing band (3.2-3.6 m) but coarsening to about 4 m at very different times (a few hundred versus about 800-900 cycles); a single dominant spectral ridge at any one time.

## Fig. 8. Q_p for the two runs of Fig. 7 (p. 21998)

**Caption (paraphrase).** Variation of Q_p for runs 7a and 7b. [S]

**What is plotted.** Horizontal: number of cycles, 0-900. Vertical: Q_p, 0.04-0.24. Thick line: run 7a. Thin line: run 7b. [R] (Thesis Fig. 5.13 is in colour and confirms which is which.)

**Quantitative content.** [R]

| Cycle | Run 7a | Run 7b |
|---|---|---|
| start | 0.04 | spike to about 0.12, then 0.065 at cycle 25 |
| 25-30 | 0.235 (first peak) | 0.065 |
| 50-110 | 0.19-0.20 | 0.08 to 0.10 |
| 150-180 | 0.21-0.215 | 0.13 to 0.16 |
| 215 | 0.16 | 0.19 (local peak) |
| 260 | 0.12 | 0.15 |
| 300-420 | 0.095-0.10 | 0.16 rising to 0.21 (360-375), 0.18 (400-420) |
| 500 | 0.14 | 0.22 |
| 570-620 | 0.16-0.18 | 0.20-0.21 |
| 670-680 | 0.19 | 0.235 (maximum) |
| 750 | 0.205 | 0.18 |
| 800 | 0.205 | 0.135 |
| 900 | 0.20 | 0.135 |

- Text: about 0.2 can be taken as a well-developed cuspate shoreline; 7a drops after about 200 cycles while it reorganises to a wider spacing; 7b does the same after about 700. [S]

**Thesis counterpart (Fig. 5.13).** Identical, colour.

**To count as reproduced.** One seed that reaches Q_p of about 0.2 within about 30 cycles and another that needs a few hundred; in each, a drop of roughly a factor of 2 while the spacing reorganises, lasting 150-250 cycles, followed by recovery.

## Fig. 9. Formation and long-term evolution (p. 21999)

**Caption (paraphrase).** (a) Initial topography; topography after (b) 50, (c) 200, (d) 400, (e) 800, (f) 1400 and (g) 2000 cycles. Side ticks separate swash and surf zone. Initial slope 10 deg; average excursion 1.8 m. [S]

**What is plotted.** Seven stacked contour maps. Alongshore 0 to about 29.2 m (ticks every 5 m); cross-shore 0 to about 5.2 m (ticks every 1 m); seaward at the bottom. Boundary ticks at about 2.2 m. Contour interval not stated and not resolvable. [R]

**Run parameters.** Grid 0.1 m; particle at every third grid point on the starting grid line; cross-shore velocity 2.48-2.50 m/s; alongshore +/-0.1 m/s; slope 10 deg; excursion about 1.8 m; domain about 30 x 6 m. [S] Alpha, time step and seed not stated.

**Quantitative content.** Horn positions are grey-level minima along the band y = 2.0-2.65 m, cross-checked by eye and against the cleaner thesis Fig. 5.14. [D, R] Assumes a 29.2 m periodic length.

| Panel | Cycles | Horns | Horn-front positions (m) | Mean spacing [I] | Notes [R] |
|---|---|---|---|---|---|
| b | 50 | 8 (three weak) | 1.1, 5.8, 8.4w, 11.4, 14.8, 19.3w, 22.1, 25.5w | 3.65 m | Gaps 2.6-4.7 m. Small features. Text: cusps present, spacing not regular. |
| c | 200 | 8 | 0.1, 3.6, 7.4, 11.1, 14.5, 18.0, 21.8, 25.3 | 3.65 m | Gaps 3.4-4.0 m. Text: regular, equally spaced (3.5 m). |
| d | 400 | 7 (one weak) | 0.9, 7.4, 11.3, 15.6, 20.1, 23.1w, 26.0 | 4.2 m | Gaps 6.5, 3.9, 4.3, 4.5, 3.0, 2.9, 4.1. The horn near 3.6 m has gone; the horns at 7.4 and 15.6 are much larger (about 2.5-2.8 m long). |
| e | 800 | 7 | 2.4, 6.8, 11.6, 15.8, 19.7, 23.4, 27.5 | 4.2 m | Gaps 3.7-4.8 m. Text: reorganised to about 4 m. |
| f | 1400 | 7 | 0.2, 4.6, 9.1, 13.8, 17.5, 21.4, 25.3 | 4.2 m | Every horn sits about 2 m (half a spacing) from its 800-cycle position; horns now stand where bay heads were. |
| g | 2000 | 5 clear + 1 merged | 2.2, 6.9, 11.5, 15.3, 19.6, then one dark mass from about 22 to 29 m | - | A diagonal dense-contour line runs from (21.6, 4.0) to (25.3, 3.3). Text: merging and separating, less clear, still identifiable. |

Cross-shore structure, all panels:
- **Horn fronts lie on the boundary line.** The alongshore-mean grey level is darkest at y = 2.2-2.5 m in every panel (tick at about 2.2 m). [D]
- The horn-front band darkens with time (mean grey 134 at 50 cycles, 109 at 200, 97 at 800, 86 at 2000 on a 0-255 scale), i.e. the fronts get steeper and larger. [D]
- A low-gradient (bright) band lies beyond the bay heads and moves landward: y = 4.4-4.6 m at 50-200 cycles, 4.3-4.5 m at 400-800, 4.5-4.7 m at 1400, 4.5-4.9 m at 2000. [D]
- **Landward limit of change: about 4.7 m at 50-400 cycles (0.7 m beyond the nominal 4.0 m run-up limit), about 4.8 m at 800, about 5.0-5.1 m at 1400-2000.** [D]
- Bay heads: arched dense-contour bands with tops at y = 3.9-4.3 m at 200 cycles. From 800 cycles each bay head carries a thin lens of closed contours at y = 3.9-4.2 m, about 1-1.5 m long. At 2000 cycles small closed contours also sit above horns at y = 4.1 m. [R]
- Seaward strip: under every horn front a tongue of nested, landward-bulging contours reaches the seaward edge (y = 0-1.7 m). Between horn fronts, at the boundary line, the bay floor shows wide, landward-bulging contours. Text: deposition in front of bays, erosion in front of horns, as a consequence of how the surf zone is modelled. [R, S]

**Thesis counterpart (Fig. 5.14).** Same seven panels in greyscale, no axis numbers, lower resolution but cleaner. Horn counts and positions agree with the table within 0.2 m. Thesis wording for panel (f) differs slightly: the horn displacement is attributed to merging and separation of features. [R, S]

**To count as reproduced.**
- 8 horns (3.4-4.0 m) at 200 cycles in a 29-30 m periodic domain; 7 horns (about 4.2 m) by 400-800 cycles, reached by loss or merger of one horn.
- Continued change after that: horn positions shifting by an appreciable fraction of a spacing between 800 and 1400 cycles; local merging around 2000 cycles; never a frozen pattern.
- Horn fronts on the boundary line throughout; bed change creeping landward of the nominal run-up limit over time; inverted pattern in the seaward strip.

## Fig. 10. Barred initial profile (p. 22000)

**Caption (paraphrase).** (a) Cross-shore profile of an initially barred topography; (b) beach cusp formation after 200 cycles. [S]

**What is plotted.**
- (a) An unscaled sketch: a vertical axis, a horizontal base line and a straight sloping line, high at the left, with a hatched bump on it. No numbers. [R]
- (b) A contour map with no axes or ticks. Its raster is 759 x 140 pixels, the same aspect ratio as the Fig. 9 panels. [R, I]

**Run parameters.** None stated beyond 200 cycles. Bar height, width and position are not given.

**Quantitative content.**
- Sketch: the bar occupies about 0.39-0.63 of the profile length measured from the seaward end, and its crest stands about 4-5% of the total relief above the plane. If the profile is 6 m long with 1.05 m relief that is a bar about 1.5 m wide centred near 3 m and about 5 cm high. [R, I; the sketch may not be to scale]
- Map: 7 horn fronts across the panel at about 0.03, 0.15, 0.26, 0.40, 0.53, 0.73 and 0.88 of the panel width; gaps uneven (0.12 to 0.20 of the width). About 4.2 m mean spacing if the panel is 29 m. Horn fronts at about mid-height. [R, I]
- Text: the bar is destroyed after a number of cycles that depends on its size and shape, and the spacing equals that on a plane beach. [S]

**Thesis counterpart (Fig. 5.15).** Same sketch; the map is almost entirely black in the scan. Nothing added.

**To count as reproduced.** Starting from a plane plus an alongshore-uniform bar near the base of the swash zone, cusps form within 200 cycles at the plane-beach spacing and no trace of the bar remains.

## Fig. 11. Initial bump (p. 22001)

**Caption (paraphrase).** (a) Topography initially characterised by a bump; (b) topography after 200 cycles. [S]

**What is plotted.** Two contour maps, no axes. Side ticks at about 0.41 of the panel height from the seaward edge and at the top edge. [R]

**Quantitative content.**
- (a) The bump is a long, flat-topped, roughly rectangular feature. It spans 0.39-0.64 of the panel width and 0.32-0.60 of the panel height. If the panel is 29.2 x 5.2 m that is about 7.2 m alongshore (11.3-18.5 m) by 1.4-1.5 m cross-shore (y = 1.7-3.1 m), straddling the boundary. Height not given. [R, I]
- (b) 7 horn fronts at 0.06, 0.23, 0.38, 0.49, 0.63, 0.78 and 0.92 of the panel width (1.9, 6.6, 11.0, 14.4, 18.4, 22.6, 26.7 m if 29.2 m; gaps 3.4-4.7 m, mean 4.2 m). Horn fronts sit at the tick line. The bump is gone. [R, I]
- Text: same conclusion as for the bar. [S]

**Thesis counterpart (Fig. 5.16).** Panel (a) shows only two thin white streaks on black; panel (b) is thresholded. Nothing added.

**To count as reproduced.** An isolated mound a few metres long placed across the boundary disappears within 200 cycles and regular cusps at the plane-beach spacing replace it, including across the former mound.

## Fig. 12. Self-organisation over an initially cuspate shoreline (p. 22001)

See Part B, question 9, for the full table of plotted points.

**Caption (paraphrase).** The self-organisation process over an initially cuspate shoreline. [S]

**What is plotted.** Horizontal: normalised initial spacing Lambda (eq. 10 = initial spacing divided by the plane-beach self-organised spacing), logarithmic, 0.1-10. Vertical: cusp prominence epsilon, 0-0.3, linear. Circles: cusp equilibrium. Triangles: cusp destruction. A dotted U-shaped curve separates the two. [R]

**Run parameters.** Topographic and hydrodynamic conditions as in section 4 (10 deg, 1.8 m) [S]. Initial bed h(x,y) = x tan(beta) [1 + epsilon sin(2 pi y / lambda)] [S]. Smallest epsilon 0.005 [S]. **Cycles per test: not stated.**

**Thesis counterpart (Fig. 5.17).** Same points and curve (legend order swapped). Nothing added.

**To count as reproduced.** A stability tongue centred slightly above Lambda = 1 that widens with prominence: only Lambda of about 1.0-1.2 survives at epsilon = 0.005; Lambda from about 0.7 to about 2.6 survives at epsilon of 0.2 or more; Lambda of 0.5 or less and 2.9 or more never survives.

---

## Thesis chapter 5 figures with no counterpart in the paper

| Thesis figure | What it shows | Quantitative content |
|---|---|---|
| **5.1** (p. 88) | Line sketch of the alongshore grid with points A', A, A'', B'', B, B' | Overlap strips outside A-B copy the bed just inside the opposite end; width set by the smoothing footprint [S] |
| **5.2** (p. 90) | Formation sequence on the 10 deg, 1.8 m, 29 m domain: (a) initial, (b) 10, (c) 30, (d) 50, (e) 100, (f) 150, (g) 200 cycles [S]. Numbered axes | See below |
| **5.3** (p. 91) | Cusp spacing (0-20 m) against swash excursion (0-8 m), 10 points, fit y = 2.2x, R^2 = 0.99 [S] | Points (excursion, spacing) [R, spacing +/-0.4 m]: (1.0, 2.1), (1.2, 2.4), (1.4, 2.6), (1.6, 2.9), (1.8, 3.9), (2.4, 4.9), (3.0, 6.9), (3.6, 8.4), (6.1, 14.1), (8.0, 18.1). Slope and velocity of each point not given |
| **5.4** (p. 93) | Spacing between particles (grid points, 0-6) against cycles to quasi-equilibrium (0-250); fit y = 0.019x + 0.8142, R^2 = 0.9828 [S] | (15, 1), (60, 2), (120, 3), (150, 4), (230, 5) [R] |
| **5.5** (p. 94) | Cusp spacing (2.5-5 m) against flux exponent (1-5) | (2, 2.9), (3, 3.6), (4, 4.1), (5, 4.7) [R]. No point at 1: no cusps [S] |
| **5.7** (p. 95) | Angle of repose (15-40 deg) against cycles (100-300) | (150, 35), (200, 30), (250, 25), (300, 20) [R] |
| **5.11** (p. 99) | Q_p after 200 cycles against randomness (see Fig. 3 above) | as listed under Fig. 3 |
| **Plate 5.1** (p. 102) | Field photograph of cusps with non-uniform spacing (smaller spacings about 4 m) | none |
| **5.18** (p. 109) | Bed under subharmonic edge-wave-like forcing, with the run-up envelope overlaid (not to scale) | 7 horns, at antinodes [R, S] |
| **5.19** (p. 109) | Bed under synchronous forcing with a wavelength near the self-organised one | Horns at run-up maxima; deposition just seaward of the swash zone opposite bays [S] |
| **5.20** (p. 110) | Subharmonic forcing with a wavelength less than half the self-organised one | Irregular cusps unrelated to nodes [S] |
| **5.21** (p. 111) | Synchronous forcing at its theoretical wavelength: (a) 50 cycles, (b) later | (a) horns at run-up maxima. (b) the text describes a halving of the spacing, with every other feature disappearing, toward the self-organised spacing [S]; cycle number of (b) not given |
| **5.22, 5.23** (pp. 111-112) | Random forcing restarted over the beds of 5.21(a) and 5.21(b) | (a) reorganises to the plane-beach spacing; (b) is too prominent to change [S] |
| **5.24** (p. 113) | Q_p (0-0.2) against cycles (0-200) for four inputs | See below |

Thesis Fig. 5.2 in detail. Only the densest contour patches survive the 1-bit scan. [R]
- Boundary ticks at about 2.2-2.3 m, as in JGR Fig. 9.
- 10 cycles: a line of specks exactly along the boundary tick line, across the whole beach, with no clear spacing. Text: rhythmic features already visible around the swash/surf transition. [R, S]
- 30 cycles: clusters along the same line at about 4.0, 6.7-8.3, 9.8-11.8, 13.7-15, 16.6-17.5, 19.8, 22.0, 25-26.6 and 28-29 m.
- 50 cycles: 10 small horn fronts at about 0.7, 3.9, 7.5, 11.0, 14.6, 17.3, 19.8, 22.6, 24.5, 27.0 m (gaps 1.9-3.6 m, mean 2.9 m). First bay-head marks at y = 4.1-4.4 m.
- 100 cycles: 8 horn fronts at about 1.0, 4.1, 7.5, 10.8, 14.6, a smeared pair between 16.9 and 19.8 (merging), 22.7, 26.8 m. Text: two horns merge. [R, S]
- 150 cycles: 1.3, 4.4 (fading), 7.5, 11.2, 14.7, 18.5, 22.7, 26.8 m. Dense-contour marks appear at the seaward edge (y = 0-0.4 m) directly in front of the strongest horns.
- 200 cycles: 7 horn fronts at about 1.4, 7.2, 11.2, 14.9, 18.8, 22.7, 26.7 m. Gaps 5.8, 4.0, 3.7, 3.9, 3.9, 4.1, 3.8 m. The text quotes a spacing of around 3.6 m and a ratio of about 2.0. Nested ridge contours above horns at y = 3.3-3.9 m; bay-head lenses at y = 4.1-4.3 m; mounds of dense contours at the seaward edge (y = 0-0.7 m) in front of the two strongest horns.
- Text: after 200 cycles particles sometimes overtop a horn and carry sediment across it. [S]

Thesis Fig. 5.24 in detail (colour). [R]
- Continuous edge-wave forcing: 0.14 within 5 cycles, 0.18 by 45, 0.19 at 70-100, 0.185 at 200.
- Edge-wave forcing for the first 10 cycles only: 0.14 at 5-10, 0.13 at 15-40, 0.165 at 85, 0.175 at 110-140, 0.17 at 200.
- For the first 2 cycles only: 0.085 at 10-40, 0.10 at 50, 0.095 to cycle 95, 0.13 by 125, 0.14 at 200.
- Random forcing: 0.07 at the start, a dip to 0.035 at cycles 3-5, 0.07 at 15-25, a jump to 0.13 at 28-35, 0.14 at 40-65, 0.155 at 80-120, 0.14 at 140-160, 0.155 at 200.
- Note: this random-forcing curve plateaus near 0.15, not near 0.24 as in Fig. 6. Whether it used the default velocity range or the 2.2-2.8 m/s range of the edge-wave runs is not stated.

Thesis chapter 6 model figures (outside ch. 5, but they are the only time series of the model bed):
- **Figs 6.5, 6.6** (p. 126): bed elevation with its time mean removed, and its cumulative sum, against swash cycle (0-600), at one grid point at the base of the swash zone and one inside the swash zone (the captions give no coordinates). The run: cusps appear by about cycle 100; a strong oblique approach is then imposed and has wiped them out by about cycle 200; normal approach from then on. [S, p. 125]
  - Bottom of swash zone: +0.3 cm at the start, -0.3 to -0.5 cm from cycle 60 to 470, then a rise to +1.2 cm by cycle 540-600. Cycle-to-cycle jitter about +/-0.2-0.3 cm. Total range about 2 cm. [R]
  - Inside the swash zone: -2.0 to -2.4 cm for cycles 0-60, -1.0 cm at 120-140, -1.5 cm at 180-210, a steady rise from 220 to 340 to +1.8 cm, peak +2.2 cm at 400, +1.2 to +1.8 cm to cycle 600. Jitter about +/-0.1-0.2 cm. Total range about 4.5 cm. [R]

## Behaviours reported in the paper's text with no figure

Each is an acceptance item even though nothing is plotted in JGR00.
- Spacing linear in excursion for excursions of 2-8 m (thesis Fig. 5.3 gives the plot and the 2.2 coefficient). [S]
- Linear relation, R^2 = 0.98, between particle number and cycles to quasi-equilibrium; spacing unaffected (thesis Fig. 5.4). [S]
- Exponent: the largest effect on spacing, under a factor of 2 (thesis Fig. 5.5). [S]
- Smoothing footprint size: no effect on spacing while much smaller than the wavelength. Constant or pyramidal redistribution: cusps inhibited. [S]
- Angle of repose: changes rate and shape, not spacing (thesis Fig. 5.7). [S]
- Pressure-gradient surrogate: spacing about 10% larger. [S]
- Bar or bump: destroyed; plane-beach spacing (Figs 10, 11). [S]
- Sediment-flux gradients within a cusp: long quiet periods broken by bursts (Part B, question 10). [S]
- Horn-divergent flow on both developing and developed cusps; no state of zero net sediment movement is ever reached. [S]

---

# PART B. Specific questions

## 1. Fig. 5 (alongshore-averaged profile)

- **Cycle:** 100 cycles only. Caption and text both say so. The text adds that runs with more cycles confirm the result, without showing them. [S]
- **Where the accretion is:** across the whole swash zone, not at its base. It starts about 0.15-0.2 m landward of the 3 m boundary, grows steadily landward, and is thickest at x = 4.5-4.8 m, i.e. at or just below the nominal run-up limit (4.8 m). It then drops to zero by about 5.2 m, 0.3-0.4 m beyond the nominal limit, leaving a convex shoulder. [D]
- **Where the erosion is:** in the seaward strip, from about x = 0.85 m to the boundary. It grows nearly linearly landward and is deepest at x = 2.2-2.6 m, 0.4-0.8 m seaward of the boundary; it falls to zero between 2.9 and 3.15 m. [D]
- **Does erosion reach the seaward edge?** No. The seaward 0.8-0.9 m shows no detectable change in the alongshore mean. [D] (Local change does reach the edge in the maps of Fig. 9 and thesis Fig. 5.2; opposite-signed changes in front of horns and bays would cancel in the mean [I].)
- **Peak magnitudes:** erosion about 3.3 cm (+/-0.4); accretion about 2.9 cm (+/-0.4). Both are about 10% of the 0.32 m swash height. [D, I]
- **Does the text explain why the swash zone accretes?** No. The paper only says the cusps are accretionary in the swash zone and that the seaward erosion follows from sediment continuity. The thesis gives the rules that make it possible but not an argument: in the swash zone the decelerating uprush deposits and the accelerating backwash erodes; in the seaward strip the capacity rises with elevation, so the uprush erodes there and the backwash deposits there. [S]
  - On a fixed bed and an identical up and down path those rules cancel exactly (the change is proportional to the height gained or lost). Any net change must come from the bed being updated between passes, from up and down paths differing, and from whatever happens to the capacity at the boundary. That is my reading, not the authors'. [I]

## 2. Fig. 4 (flow pattern)

- **How the swash-averaged flow is computed:** not stated. The only words are that the flows are averaged over a swash. No averaging rule, no statement on whether it is one cycle or many, no normalisation. [S]
- **How it is drawn:** arrows on a regular grid, about 55-60 columns by 8 rows, with no axes or scale, over a grey background (paper) or bare (thesis). [R]
- **Where it is horn divergent:** the figure shows narrow bands of net onshore flow alternating with wider bands of net offshore flow, with sideways and outward-fanning short arrows in the top rows near the run-up limit. Which bands are horns is not labelled; the background shading does not resolve it. The text states the flow diverges from horns toward embayments. [R, S]
- **At which cycles:** not stated in the caption or text, in either source. The text says the horn-divergent pattern holds as soon as the topography starts to evolve, and (section 5) at 50 cycles and on developed cusps. [S] The 8 onshore bands suggest a state like 100-200 cycles of the 10 deg run. [I]

## 3. Morphological smoothing

Every sentence I found, paraphrased, in order.

JGR00, model description (p. 21993):
1. At each time step, once the net erosion/deposition has been evaluated, the bed is changed through a smoothing function that works essentially as a diffusive term.
2. As a result sediment is eroded or deposited over a defined area, usually a 5 x 5 matrix around the location of interest, much smaller than the final cusp spacing.
3. The smoothing takes the pre-existing topography into account so that differences in local slope are limited.
4. For a given location it evaluates the plane that best fits the elevations of a certain number of surrounding locations, then distributes the sediment so as to minimise differences from that plane.
5. (Angle of repose, next sentences.) A 30 deg limit is applied between adjacent grid points; if exceeded, a smoothing function brings the difference back to the limit and distributes the excess.

JGR00, sensitivity (p. 21994):
6. The size of the smoothing domain does not influence spacing provided it is much smaller than the cusp wavelength; in every run shown it is no more than about 15% of the final wavelength.
7. The nature of the smoothing, however, has an important effect.
8. Smoothing functions that do not account for pre-existing topography, for example a constant or a pyramidal redistribution of the evaluated amount of local erosion/deposition, inhibit cusp formation.
9. That is not surprising, because the model depends on continuous local interaction and feedback between fluid and sediment and within the sediment.
10. Spreading sediment without regard to the local pre-existing topography would inhibit those processes.
11. (Angle of repose.) Smoothing after the angle of repose is exceeded opposes steep slopes and so slows the feedback.

THESIS:
12. p. 86: the bed change belongs to the single locations where a water particle is present, so it has to be spread over a wider area; for that, and for realism, two subroutines were written (the smoothing and the angle of repose).
13. pp. 86-87, section 5.2.2.1: the same four statements as items 1-4, nothing more.
14. p. 88: the width of the periodic overlap strip depends on the area the smoothing affects, because the smoothing can change the bed in the edge strip even when the particle is not inside it.
15. p. 92: the smoothing, as in other cellular automata, spreads a perturbation and connects it with those growing elsewhere, which helps a regular pattern to emerge.
16. p. 94: as items 6-10, except that the constant or pyramidal redistribution is said not to result in cusp formation (a stronger wording than the paper's).

Later paper:
17. JGR04, paragraph 11: local smoothing of the morphology is performed at the particle position and the surrounding 5 x 5 cells, to minimise local variation from a plane.

Answers:
- **Increment only, or re-grading of the existing bed?** Not settled by the text.
  - For increment only: items 2, 4 and 8 all speak of distributing the sediment, and item 8 defines the rejected alternatives as other ways of redistributing the evaluated amount of local erosion/deposition. Read literally, the default is a redistribution of the same amount with weights that depend on the existing bed.
  - For re-grading: item 1 calls it a diffusive term, and item 17 calls it smoothing of the morphology to minimise variation from a plane.
  - A formal way to see the two readings [I]: let r_k be the residuals of the 25 cells from their best-fit plane and V the amount to place. Minimising the squared residuals after placing V with no sign constraint gives a patch that is exactly planar (every cell moved to the plane plus V/25): that is re-grading. Adding the constraint that a deposit only raises cells and an erosion only lowers them gives a fill-the-lows (or shave-the-highs) rule: that is increment only. The text does not say which.
  - Weak evidence for increment only [I]: the 30 deg limiter is active enough to change growth rate and shape, and closed-contour features about one footprint across persist at bay heads in Fig. 9(e-g). Both are hard to square with every visited patch being flattened to a plane.
- **Every time step, every particle?** Item 1 says at each time step. The model description says the bed changes every time a particle moves. So yes for every particle move, as stated; no exception is described. [S]
- **Constant and pyramidal alternatives:** one sentence in each source (items 8 and 16). They were tried; cusps were inhibited (paper) or did not form (thesis). No figure, no description of what the bed did instead, no kernel sizes.
- Not stated anywhere: how many surrounding points define the plane (the text gives no number), the weights, and whether the footprint is centred on the cell left, the cell entered or the particle position (question 5).

## 4. The seaward "surf" strip

Every sentence I found, paraphrased.

JGR00:
1. p. 21992: seaward of the swash zone, in a region meant to resemble the surf zone, particles are treated more simply than in the swash zone: velocities are taken as independent of the local slopes, and the trajectory randomly assigned at the beginning or the end of the swash cycle is kept.
2. p. 21993: the division between swash and surf zone is marked by small ticks on the sides of the domain.
3. p. 21993: particles are positioned at every third grid point on the starting grid line. (Its cross-shore position is not given.)
4. p. 21995: the swash zone is the region between 3 and 6 m; cusps there are accretionary, and erosion is present seaward of the swash zone as a reflection of sediment continuity.
5. p. 21998: outside the swash zone, because of the way the surf zone is modelled, deposition appears in front of embayments and erosion in front of horns; natural beaches often show such a mirror image.
6. Fig. 9 caption: ticks on the sides separate the swash and surf zone.

THESIS:
7. p. 85: as item 1, but the velocities are said to be constant, and the trajectory kept is the one assigned at the start of the cycle or the one resulting from the motion inside the swash zone.
8. p. 86: the region seaward of the swash zone has a carrying capacity that was arbitrarily taken as linearly proportional to elevation, so that its maximum is at the bottom of the swash zone.
9. p. 86: outside the swash zone the run-up therefore erodes and the run-down deposits.
10. p. 89: Fig. 5.2(a) shows the domain and the swash/surf division; the cross-shore velocity at the seaward boundary of the swash zone is 2.5 m/s; after 10 cycles rhythmic features are visible around the swash/surf transition.
11. p. 91: as item 5.
12. p. 108: the edge-wave runs use the same parameterisation of hydrodynamics and sediment transport in the swash and surf zone.
13. p. 109: because the backwash is concentrated in embayments, deposition occurs immediately outside the swash zone there.

Answers:
- **Velocity rule:** constant velocity, independent of slope, straight-line path, both on the way in and on the way out. [S] The launch speed (2.48-2.50 m/s) is therefore the speed at the base of the swash zone, as item 10 says. [S, I]
- **Capacity rule:** linear in bed elevation, maximum at the bottom of the swash zone (thesis only). [S] The coefficient is not given.
- **Does it match the swash-zone capacity at the boundary?** Not stated. Nothing says the two capacities are equal there. [S]
- **Purpose:** not stated beyond saying the region is meant to resemble the surf zone. Its visible roles are to bring particles to the swash zone at a set speed, to supply and receive the sediment that balances swash-zone accretion, and to produce the inverted pattern seaward of the cusps. [I]
- **Where its landward boundary is:** 3 m in the Fig. 5 run [S]; about 3.3 m in Fig. 1 [R]; about 2.2-2.3 m in Fig. 9 and thesis Figs 5.2, 5.14 [R]; about 0.41 of panel height in Fig. 11 [R]. The boundary appears to be a fixed grid line; nothing suggests it moves with the bed.
- **Does the bed of the strip evolve in the figures?** Yes.
  - Fig. 5: mean lowering of up to about 3.3 cm between 0.85 m and the boundary. [D]
  - Figs 1 and 9, thesis Fig. 5.2: contour tongues under every horn front reaching the seaward edge, and dense-contour marks at the edge itself (y = 0-0.7 m) by 150-200 cycles. [R]
  - The horn fronts themselves straddle the boundary line. [D]
- Not stated: what happens at the seaward edge of the domain (to particles or to sediment), and whether the strip is smoothed and slope-limited like the swash zone (nothing says it is exempt).

## 5. Where the bed change is applied

- The net amount comes from two consecutive grid points on the particle's path: the grid point occupied at time t and the one moved to at t + dt (thesis eqs 5.7-5.9, checked on the page image: delta C_s = c_s (v_i^2 - v_(i+1)^2) = 2 c_s g (h_(i+1) - h_i)). [S]
- The paper says the sediment is spread over the 5 x 5 matrix surrounding the location concerned. [S] The thesis says the change belongs to the single locations where a water particle is present. [S] JGR04 says the smoothing is done at the position of water particles and the surrounding 5 x 5 cells. [S]
- **Which of the two grid points is the centre (the one left or the one entered) is not stated.** The wording points to the particle's own position at the time of the update. Whether that is the old or the new position, and whether the position is rounded to a cell, is not said.
- The flux form (eq. 6) is written between adjacent grid points i and i+1, also without saying where the difference is deposited. [S]

## 6. Time step, particle order, end of cycle, particles that do not return

- **Time step:** not stated, in any of the four sources. Indirect statements only:
  - alpha above 0.02 gives changes comparable to the beach slope gradient in a single time step [S];
  - the pressure-gradient surrogate acts at each time step and reverses a particle relative to the previous time step [S];
  - the bed changes every time a particle moves [S];
  - the erosion/deposition is written between consecutive grid points, which suggests moves of about one cell per step but does not say so [I];
  - JGR03 samples modelled swash position at 2 Hz for comparison with video, which only bounds the step from above [S].
- **Order in which particles are moved:** not stated for this model. The thesis says of Werner & Fink that the random order in which their algorithm moves particles is one source of the initial alongshore variability (p. 79). [S]
- **Start of a cycle:** all particles receive their velocity components and alongshore position at the beginning of the cycle, on the starting grid line. [S]
- **How a cycle ends:** not stated. Supporting facts: cycles do not interact; each uprush is unaffected by the preceding backwash; no landward boundary is needed because particles reverse by themselves; in the strip the outgoing particle keeps the trajectory it had on leaving the swash zone. [S] The natural reading is that a cycle runs until every particle has left through the seaward edge. [I]
- **A particle that does not return:** not addressed. The only related remarks are that particles sometimes overtop a horn and carry sediment across it (thesis p. 91), and that particles leaving one lateral side re-enter on the other. [S]
- **Sediment load at exit:** not addressed for this model. JGR04 has infiltrating particles drop their load, which implies a carried load in the later code. [S, I]
- **Maximum swash period:** about 3.2 s for the 2.2-2.8 m/s edge-wave runs on 10 deg (thesis p. 108). [S]

## 7. Cusp relief

- **No number is given.** Neither source states a horn height, a horn-to-bay relief, or a contour interval, at 200 cycles or in the long run.
- The contour maps cannot be counted: lines are finer than the scan.

What bounds it:
- Fig. 5: the alongshore-mean bed change at 100 cycles peaks at about 3 cm, i.e. about 0.1 of the swash height v0^2/2g = 0.32 m. [D, I]
- Thesis Figs 6.5-6.6: at one grid point the bed elevation ranges over about 2 cm (base of swash) and about 4.5 cm (inside the swash) in 600 cycles that include cusp formation, forced destruction and re-formation. The point inside the swash moved only about 1 cm during the first 100 cycles. [R]
- The 30 deg limiter is active (it changes rate and shape), so some adjacent cells do reach a 5.8 cm step. That is an upper bound per cell, not a relief. [S, I]
- Fig. 12: imposed cusps with epsilon = 0.005 are reshaped while those with 0.05 near the natural spacing persist. At mid-swash of the Fig. 9 domain (x about 3.1 m) the imposed relief 2 epsilon x tan(beta) is about 0.5 cm and about 5.5 cm respectively. That brackets the relief at which topography starts to control the flow, not the self-organised relief itself. [I]

My estimate, clearly an inference: at 100-200 cycles the horn-to-bay relief is a few centimetres, most likely 3-8 cm, i.e. roughly 0.1-0.25 of the swash height. A re-implementation whose 200-cycle horns stand tens of centimetres above the bays is inconsistent with Fig. 5 and thesis Figs 6.5-6.6.

Long run (Fig. 9): no number. The maps show relief still increasing: the horn-front band darkens steadily from 200 to 2000 cycles and the altered zone extends up to about 1 m beyond the nominal run-up limit. [D] The text suggests horns eventually become steep enough for the same flow to move sediment from horns to bays. [S]

## 8. How "quasi-equilibrium" and "cusp appearance" are judged

- **Quasi-equilibrium (Fig. 2; thesis Figs 5.4, 5.6, 5.7): not defined.** The wording is the number of cycles needed to reach what could be defined as a quasi-equilibrium, or a quasi-equilibrium spacing. No threshold, no statistic. The authors add that even developed cusps keep evolving slowly. [S]
- **Cusp appearance / existence (Fig. 3): not defined in the paper.** The axis is a cycle count; the caption speaks of cusp existence. [S]
- **Thesis Fig. 5.11 does give a criterion:** cusps exist if Q_p after 200 cycles exceeds 0.1 (the dotted line). The maximum Q_p over the run gives the same trend. [S, R]
- Elsewhere: a Q_p of about 0.2 is taken as a well-developed cuspate shoreline. [S]
- Internal cross-checks [I]:
  - The default case (1% randomness) appears at about 25 cycles in Fig. 3, but needs about 120 cycles in thesis Fig. 5.4 (particle spacing 3). So Fig. 3 uses an earlier criterion than quasi-equilibrium. In Fig. 6 the default run passes Q_p = 0.1 at about cycle 35, so a Q_p threshold near 0.1 is a plausible reading of cusp appearance.
  - Thesis Fig. 5.4 (default particle spacing: 120 cycles) and Fig. 5.6 (alpha = 0.015: 120 cycles) agree with each other, which suggests the default alpha of the sensitivity runs is about 0.015 s^2/m. But Fig. 5.7 gives 200 cycles for the default 30 deg, which the Fig. 5.6 fit would put at alpha of about 0.011. The three figures are not mutually consistent, so either the base cases differ or the criterion was judged by eye.
  - In Fig. 6 the default run's Q_p stops rising at about cycles 100-115, close to the 120 cycles of Fig. 5.4.
  - Fig. 3 has a point at 50% randomness (about 180 cycles), while thesis Fig. 5.11 puts 50% below its Q_p = 0.1 line at 200 cycles. The two versions do not use the same criterion.

## 9. Fig. 12 (pre-existing cusps)

- **Axes:** horizontal, normalised initial spacing Lambda, logarithmic 0.1-10; vertical, prominence epsilon, linear 0-0.3. [R]
- **Symbols:** circle = cusp equilibrium (the imposed cusps persist); triangle = cusp destruction. There is no third symbol. [R]
- **Lambda values tested:** twelve columns at about 0.24, 0.48, 0.71, 0.96, 1.19, 1.43, 1.67, 1.91, 2.16, 2.40, 2.65, 2.88. [R] These are multiples of 0.24, i.e. initial spacings of 1, 2, ... 12 m divided by a reference spacing of about 4.17 m (seven cusps in 29.2 m). [I]
- **Epsilon values tested:** 0.005 (plotted just above zero), 0.05, 0.10, 0.15, 0.20, 0.25, 0.30. [R, S]

Outcome by row (o = equilibrium, x = destruction, blank = not run). [R]

| epsilon | 0.24 | 0.48 | 0.72 | 0.96 | 1.20 | 1.44 | 1.68 | 1.92 | 2.16 | 2.40 | 2.64 | 2.88 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.30 | | x | o | o | o | o | o | o | o | o | o | x |
| 0.25 | | x | o | o | o | o | o | o | o | o | o | x |
| 0.20 | x | x | o | o | o | o | o | o | o | o | o | x |
| 0.15 | x | x | o | o | o | o | o | o | o | o | x | x |
| 0.10 | x | x | o | o | o | o | o | o | o | x | x | |
| 0.05 | x | x | x | o | o | o | o | x | x | x | | |
| 0.005 | | | x | o | o | x | x | | | | | |

- The dotted boundary runs from Lambda of about 0.59 at epsilon = 0.3 down to about 0.85-0.9 at epsilon = 0 on the left, and from about 2.75 at epsilon = 0.3 down to about 1.3 at epsilon = 0 on the right. [R]
- **Two coexisting spacings:** this is a statement in the text, not a plotted symbol. It is attached to the smallest prominence: even at epsilon = 0.005 the imposed bed matters, and two different spacings can coexist with the given hydrodynamics. In the figure that corresponds to the two circles at Lambda of about 0.96 and 1.20 in the bottom row (imposed spacings of about 4 and 5 m [I]). Whether coexistence also means two spacings side by side in one run is not said.
- Text summary: large-amplitude cusps are destroyed if their spacing differs by more than a factor of 2 from the plane-beach spacing; within a factor of 2, sufficiently developed cusps stay unchanged. [S] The figure is slightly more generous on the wide side (persisting up to Lambda of about 2.6) and stricter on the narrow side (destroyed at 0.48). [R]
- **Cycles per test: not stated**, in the paper or the thesis.
- How equilibrium and destruction were judged is not stated either.

## 10. The sediment-flux-gradient time series

- **Which figure:** none. The passage (JGR00 p. 21999, thesis p. 104) is text only. No figure in the paper or in thesis chapter 5 plots a flux gradient. [S]
- **What is described:** sediment flux gradients within a single cusp that vary on long timescales, with periods of relatively low and constant gradient broken by periods in which the gradient doubles and the cusp changes position and shape. [S]
- **Over what area:** the text says only that the gradients are those inside one cusp. No definition of the area, of how the gradient is summed or averaged, or of the sampling interval. [S]
- The thesis adds one sentence: the highly dynamic nature of the cusps needs checking in the field. [S]
- The nearest plotted quantities are Q_p through time (Figs 6 and 8) and the two bed-elevation series of thesis Figs 6.5-6.6 (single grid points, 600 cycles, with a forced oblique phase). Neither is a flux gradient.

---

## Things I could not determine

- Contour interval of any bed map; hence any direct measure of relief.
- Time step; default alpha; capacity coefficient; strip capacity coefficient.
- The cycle number and the averaging behind Fig. 4.
- Number of cycles in each Fig. 12 test; the criterion for equilibrium and for destruction.
- Bar and bump dimensions (Figs 10, 11); only proportions from unscaled panels.
- Which run produced Fig. 5 (domain with the boundary at 3 m; alongshore length not given).
- Why the seaward 0.8-0.9 m of the Fig. 5 profile is unchanged. The position of the starting grid line is not given, so I cannot tell whether particles are launched from the seaward edge or from farther in.
- Coco, Huntley & O'Hare (1999), Coastal Sediments '99, pp. 2190-2205 (the short version of thesis ch. 5): not opened.
