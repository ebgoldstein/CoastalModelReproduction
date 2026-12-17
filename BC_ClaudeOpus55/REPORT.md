# A two-grain-size cellular beach cusp model

9 October 2026. Local copy of the report at https://claude.ai/code/artifact/6bab4c73-feff-43bc-8f37-216780ab34bc

## Summary

A cellular swash-particle model after Werner & Fink (1993) and Coco, Huntley & O'Hare (2000) was rebuilt, checked figure by figure against both papers, and extended with a coarse and a fine sediment fraction.

- **Baseline: does not meet the criterion of reproducing every figure.** Of the 14 published figures that show model output, 3 are reproduced, 10 partly and 1 is missed. Of 29 figures and stated behaviours compared, 8 are reproduced, 14 partly, 6 are missed and 1 was not tested. Reproduced: cusps form from a plane beach at a spacing proportional to swash excursion, mean flow diverges from horns, cusps merge slowly at times that differ by seed, and no cusps form under smoothing that ignores the bed. Missed: destruction of an initial mound, the published effects of the angle of repose and of the pressure-gradient surrogate, suppression of cusps by oblique swash and on gentle slopes, and a steady state.
- **How it was built.** Both papers were read in full. Three rules they leave open were settled from statements in Werner & Fink. Two rules are in neither paper (where each bed change is applied, and a cap on carrying capacity); they were chosen so that the swash zone accretes as in Coco et al. Fig. 5. Four stated rules of Werner & Fink are not implemented.
- **Two-grain model.** With the size-dependent rules neutral, the new code reproduces the single-grain bed bit for bit. With them on, a 70% gravel, 30% sand beach develops coarse horns and fine bays (horn minus bay coarse fraction +0.15 ± 0.01 at 600 cycles), a coarse band at the run-up limit that lasts about 1,000 cycles, and a coarsening-upward package under horns.
- **What sets the sign.** Coarse horns appear only if gravel is the more mobile fraction at entrainment. If gravel is less mobile than sand on every bed, the model gives fine horns and the other sorting patterns reverse with it. That makes the relative mobility of gravel and sand in the swash the decisive field measurement.
- **Match to observed dynamics: not confirmed.** The model agrees with the observed sign of sorting only under that mobility assumption, which river-gravel transport relations do not support. The one time-dependent observation tested, storm and recovery, is matched only in part.
- **Model dynamics.** Sorting is established about five times faster than relief, then fades slowly as cusps merge. Horns nucleate on permeable coarse patches. Residual relief fixes horn positions far more strongly than residual texture does. Irregular oblique swash planes cusps and erases sorting; more energetic shore-normal swash merges cusps to a wider spacing instead.
- **Review.** Four independent reviews of the code and its claims, each checked by a second reviewer, and a five-way fact-check of this report drove the final version. Their notes are in the project folder.

## Background

Beach cusps are evenly spaced horns and bays at the landward edge of the swash zone. The self-organization model explains them as feedback between swash flow and bed level, with no standing waves needed.

**The model being reproduced.** [Werner & Fink (1993)](https://www.science.org/doi/10.1126/science.260.5110.968) represent the swash front as a row of water particles launched up a gridded beach built of thin sediment slabs. The particles slide without friction under gravity, deposit sediment in the cell they occupy as they slow and erode as they speed up. Carrying capacity goes as velocity squared, so sediment flux goes as velocity cubed. After each move the bed round the particle is smoothed toward a plane and the angle of repose is enforced. A low spot attracts return flow, erodes and becomes a bay; highs divert flow and become horns. Spacing scales with swash excursion.

[Coco, Huntley & O'Hare (2000)](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2000JC900095) rebuilt that model and tested its sensitivity. From their section 4 on, their runs use the slope, cell size and excursion of Werner & Fink's Fig. 2 (10 degrees, 0.1 m, 1.8 m); their first example uses 8 degrees and 2.4 m. They launch one particle per three grid points at about 2.5 m/s, smooth over 5 by 5 cells and use a 30 degree angle of repose. Neither paper carries grain size: the sediment is a single unspecified material. Both papers were read in full for this work.

**What field and laboratory studies report about grain size on cusps.** A separate adversarial review of the literature kept only claims that survive re-reading of the sources. Only the sign of sorting is established on mixed beaches; no study gives a measured horn and bay grain size on a gravel or mixed beach.

| Observation | Strength of evidence | Role in this report |
| --- | --- | --- |
| Fractions of nearly equal size show no horn-bay contrast (sand beaches, D50 ratio 1.00 to 1.11) | Strong, 7 sand sites with numbers | Null test |
| Swash diverges from horns and returns through bays; horns are steeper | Strong on sand, 6 or more sites; none measured on mixed beds | Must survive the extension |
| Coarsest sediment at the upper swash limit and at the step, finest in mid-swash | Good for sign and shape, 5 studies | Validation |
| With two well-separated sizes, coarse on horns and fine in bays in the upper swash | Good for sign, 5 to 6 sites, all categorical maps | Validation, sign only |
| Contrast grows with the size difference between fractions | Moderate, qualitative | Consistency test |
| Adding a coarse fraction does not lengthen cusp spacing | One composite site | Consistency test |
| Energetic forcing planes cusps and fines the surface; coarse sediment returns as cusps rebuild | Moderate, 2 mixed sites | Validation |
| Coarse grains travel far over a fine bed and are trapped on a coarse bed | One site, one tide of tracer cobbles | Motivates a model rule |

Key sources for the mixed-sediment rows are [Guest & Hay (2019)](https://doi.org/10.1016/j.margeo.2019.105984), [Guest & Hay (2021)](https://doi.org/10.3390/jmse9040413), [Pitman et al. (2024)](https://doi.org/10.1016/j.geomorph.2023.109026) and [Matsumoto et al. (2020)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2020EA001366). Three popular claims were set aside as untestable or confounded: that sorting leads relief, that mixed sediment speeds formation, and that cusps need both fractions.

## Baseline model

**The baseline implements the rules the two papers state, except four of Werner & Fink's, and makes seven choices where the papers are silent or differ.** The four left out are the sediment slabs, the particle-concentration force, deposition in the occupied cell and a swash edge set by bed elevation. Two of the seven choices are in neither paper. Each swash cycle launches a row of water particles from the seaward edge; the bed is updated after every particle step, so later particles feel earlier changes.

| Element | Published rule | This implementation |
| --- | --- | --- |
| Grid | 0.1 m square cells, periodic alongshore | Same |
| Initial beach | Plane, 8 or 10 degrees, no perturbation | Same |
| Forcing | One particle per 3 grid points; 2.48 to 2.50 m/s cross-shore; within 0.1 m/s alongshore; start positions random each cycle | Same number and speeds; positions drawn independently each cycle |
| Motion, swash zone | Frictionless; gravity on the bed slope, sin(slope) from centred differences | Same; a step that crosses the zone boundary is split at the crossing |
| Motion, seaward strip | Constant velocity, straight path | Same |
| Sediment, swash zone | Capacity as velocity squared; deposit when slowing, erode when speeding | Same, with a cap and a downstream shift (next table) |
| Sediment, seaward strip | Werner & Fink: the strip ends at a set bed elevation, and capacity rises linearly with elevation to its maximum there | Strip ends at a fixed distance; capacity linear in that distance |
| Smoothing | Bed round the particle rearranged to minimise departures from a plane, usually over 5 by 5 cells | 5 by 5 patch re-graded to its best-fit plane each time the particle's exchange point enters a new cell |
| Angle of repose | 30 degrees; sediment moved downslope until no slope exceeds it | Same between adjacent cells; each avalanche is followed until none is left |
| Cycles | No interaction between cycles | Each cycle runs until every particle has left |

**Choices where the papers are silent or differ.** "Swash height" is the 0.32 m rise of the 1.8 m excursion.

| Rule | Choice | Source | What it does |
| --- | --- | --- | --- |
| When the patch is smoothed | Once per new cell | Werner & Fink, Fig. 2 caption. Coco et al. say "at each time step", the same thing if a step is one cell | Formation time, relief and horn count stop depending on the time step up to one cell per step: relief reaches 15% of the swash height in 49, 50, 48 cycles at 0.01, 0.02, 0.04 s (smoothing every step: never, 78, 57). The swash-zone gain still differs by 10 to 20% |
| How the patch is smoothed | Re-graded to its best-fit plane | Werner & Fink: slabs rearranged "to minimize local variation from a plane". Coco et al. describe distributing only the eroded or deposited sediment; that rule is kept as an option | Gives no cusps at very small transport coefficient, as published. Coco et al.'s rule forms cusps even at 0.002 and relief of two swash heights |
| Transport coefficient | 0.0117 s²/m as a flux coefficient, which makes capacity 0.0176 times speed squared | Werner & Fink, Fig. 2 caption: each particle lays down a 6 mm layer on run-up. The factor 1.5 between flux and capacity coefficients is this implementation's | Not tuned. Comparing with Coco et al.'s coefficient axis assumes theirs is defined the same way |
| Launch positions | Independent random draws each cycle | Coco et al.: at every third grid point, start position random each cycle | With even spacing and a random offset cusps form 45% more slowly, at a spacing about 12% shorter |
| Seaward strip | Edge at a fixed distance; capacity linear in distance | Departs from Werner & Fink, who set the edge at a bed elevation | With Werner & Fink's rule the swash zone loses sediment in long runs (-0.02 m³ per m of beach at 800 cycles) |
| Capacity cap | Never above its value at the swash base | In neither paper | Without it the swash zone loses sediment in long runs: -0.02 m³ per m at 800 cycles instead of +0.06. Chosen so that the published accretion lasts |
| Where a bed change is applied | 0.06 s downstream at the particle's velocity: 1.5 cells at launch speed, none at the run-up limit; swash zone only | In neither paper. Werner & Fink say "in the cell they occupy". Fitted to Coco et al. Fig. 5 | Moves sediment from the strip into the swash zone on any beach, with or without cusps. Gives the published peak height but half the published volume at 100 cycles. With no shift the swash zone erodes and there are 15 to 25% fewer horns |

Not built: the 0.5 mm sediment slabs and the particle-concentration force of Werner & Fink, and their variants with energy dissipation or steepest-descent run-down. The pressure-gradient surrogate that Coco et al. tested is available as an option and is off by default, as in their paper.

## Baseline verification

**Of the 14 published figures that show model output, 3 are reproduced, 10 partly and 1 is missed.** Counting stated behaviours too, 29 results were compared: 8 reproduced, 14 partly, 6 missed and 1 not tested. Eleven further published statements were not tested and are listed under the table. Published values were read off the printed figures and carry about 0.4 m in position, 0.4 cm in bed level and 0.02 in peakedness. Model values are from 2 to 6 random seeds (2 per case for Fig. 12).

| Published result | Published value | This model | Verdict |
| --- | --- | --- | --- |
| **Coco et al. (2000)** |  |  |  |
| Fig. 1: 8 degree beach, 45 m, 200 cycles | 10 cusps, 4.5 m apart | 8 to 11 cusps by seed, mean 10.0; gaps less even (2.7 to 6.8 m) | Reproduced |
| Fig. 2: cycles to "quasi-equilibrium" against transport coefficient | 70, 120, 240, 420 cycles at 0.02, 0.015, 0.01, 0.007; time as coefficient to the power -1.7; rate only, final spacing unchanged; no cusps when very small | Cycles for relief to reach 15%, 30% and 50% of the swash height: 20, 33, 63, 120; 45, 68, 118, 290; 70, 115, 225, about 940. Powers -1.7, -1.7, -2.3. No cusps at 0.004 or below. Spacing at 800 cycles is 7.0 m at 0.02 against 3.4 m at 0.007 | Partly: power law and lower limit; cycle counts match for one of three measures; spacing at a fixed time is not unchanged |
| Fig. 3: randomness r in launch speed | 25, 35, 55, 85, 130, 180 cycles for 0 to 50% "of the average velocity"; no cusps above 50% | Cycles to 10% of the swash height. Speeds between u₀(1 - r) and u₀: 33, 40, 48, 70, 100, 173; 4 of 6 runs at 60%; none at 80%. Speeds u₀(1 ± r): 30 to 35 at every r | Partly: matches only if r is measured down from the top speed, which also lowers the mean energy |
| Fig. 4: swash-averaged flow | Diverges from horns toward bays | Mean alongshore flow runs from horns to bays at every age (correlation 0.93, 0.91, 0.80 at 50, 150, 400 cycles). Of water entering over horns, 55% leaves through bays at 50 cycles, 38% at 150 and 15% at 400, when 42% leaves over horns | Reproduced for the mean flow; individual paths stop diverging by 400 cycles |
| Fig. 5: mean profile after 100 cycles | Swash zone gains 3.1 cm at 4.5 to 4.8 m; strip loses 3.5 cm at 2.2 to 2.6 m; about 0.04 m³ per m; confirmed in longer runs; cusps described as accretionary | Gains 3.2 cm at 4.75 m; loses 2.5 cm at 2.75 m; 0.020 m³ per m at 100 cycles and 0.064 at 1,000. The gain comes from the fitted shift and is three to four times larger in runs where no cusps form | Partly: half the volume; lowest 0.6 m of the swash zone erodes; does not test whether cusps cause the accretion |
| Fig. 6: oblique approach imposed on 100-cycle cusps | Peakedness at cycle 200: 0.24 normal, 0.13 at 6 degrees, 0.05 at 13 and 23 | Peakedness 0.16, 0.16, 0.11, 0.05. Relief at 23 degrees falls to a fifth; at 13 it keeps growing and a third of the horns are lost; at 6 there is no effect | Partly: only the 23 degree case behaves as published |
| Fig. 7: spectra through time, two seeds | Spacing shifts to a wider value at about 400 cycles in one run and after 900 in the other | Stepwise shifts to wider spacing at times that differ by seed | Reproduced |
| Fig. 8: peakedness through time, two seeds | Reaches 0.2 after about 20 cycles in one run and about 400 in the other; wanders between 0.08 and 0.23 | First reaches 0.2 after 20 to 1,070 cycles by seed; wanders between 0.06 and 0.4; no consistent relation to relief (correlation -0.8 to +0.7 by seed) | Partly |
| Fig. 9: cusps at 50, 200, 400, 800, 1,400, 2,000 cycles | 8, 8, 7, 7, 7, about 6; horns migrate about 2 m between 800 and 1,400 cycles | Means of six seeds: 11.2, 8.3, 7.7, 7.0, 6.3, 6.0; most horns move 0.1 to 0.6 m | Partly: too many at 50 cycles; horns nearly fixed |
| Fig. 10: initial bar | Bar destroyed; cusps at the plane-beach spacing after 200 cycles | 8 to 9 cusps against 9 on a plane beach; about half of the ridge's shape is left at 200 to 800 cycles | Partly |
| Fig. 11: initial mound | Mound destroyed; regular cusps after 200 cycles | Cusps form, but 89% of a 5 cm mound's shape is left at 200 cycles and it shows in the map | Missed |
| Fig. 12: pre-existing cusps, 72 cases | Persist for imposed spacings of 3 to 11 m when prominent, narrowing to 4 to 5 m when faint (natural spacing about 4 m) | Same outcome in 60 of 72 cases at 300 cycles (56 at 600). Lower limit at 4 m instead of 3 m. The upper limit is absent: of 10 published destructions at 8 m or wider, 2 are matched | Partly |
| Text: spacing proportional to excursion | Linear for 2 to 8 m | Linear at equal development: 1.73 times excursion when relief first reaches half the swash height (R² = 0.98, 1.6 to 8 m), 1.36 at 30%. No steady spacing: in the standard run the ratio rises from 1.4 to 2.7 between 50 and 2,000 cycles | Reproduced at equal development |
| Text: number of particles | Changes only the rate, not the final result; cycles linear in particle number (R² = 0.98) | Cycles to 30% of the swash height: 35, 60, 95, 120, 155 for 1 to 5 grid points per particle. Linear in particle spacing (R² = 1.00), not in number (R² = 0.79). Spacing at 800 cycles runs from 7.6 m to 3.6 m | Partly: rate yes; linearity in number and unchanged spacing not shown |
| Text: transport-law exponent | Changes the quasi-equilibrium spacing, by less than a factor of 2 | 3.0, 3.5, 4.0, 4.4 m for exponents 2 to 5 at 200 cycles (factor 1.5); 3.1 to 6.3 m at 800 cycles (factor 2.0). No cusps at 1.5 | Reproduced at 200 cycles; at the published limit by 800 |
| Text: size of the smoothing patch | No effect on spacing if much smaller than the cusp wavelength (at most about 15% of it in the published runs) | 3 by 3 cells: same spacing at 200 cycles, 60 to 120% more relief. 7 by 7: no cusps at 1.8 m excursion; four to six times slower and 13 to 39% wider at 3 to 3.6 m | Partly |
| Text: smoothing that ignores the existing bed | Inhibits cusps | No regular cusps: 15 to 21 irregular highs in 29 m; peakedness at the flat-beach level | Reproduced |
| Text: angle of repose | Changes shape and rate, not spacing | No effect on rate or spacing between 20 and 35 degrees | Missed |
| Text: pressure-gradient surrogate | Spacing about 10% larger | Radius 0.03 to 0.05 m: slower growth, spacing 6 to 19% shorter at 200 and 400 cycles and within 3% at 800. Cusps suppressed at 0.1 m and above | Missed |
| **Werner & Fink (1993)** |  |  |  |
| Fig. 2B: bed change at 100 cycles | Deposition seaward of bays, erosion seaward of horns | Same in all six runs at 100 cycles (correlation -0.5 to -0.8); lost by 200 to 250 cycles and reversed by 400 | Reproduced at 100 cycles |
| Fig. 2C: cusps at 250 cycles on 40 m of beach | About 9 cusps, spacing 2.5 times excursion; paths bend from horns into bays | 10 to 12 cusps, spacing 1.8 to 2.2 times excursion; paths bend from horns into bays | Partly: spacing about 25% short |
| Fig. 3: steady-state spacing against excursion, 1 to 7 m | 1.7 times excursion (1 to 3 by algorithm) | Proportional, at 1.4 to 2.1 times excursion depending on the stage read (1.73 at half the swash height); no steady state. Below 1.5 m cusps need 0.05 m cells, which give 2.0 | Partly |
| Text: cycles to develop | 50 to 1,000 | 45 to 700 cycles to reach 30% of the swash height, for coefficients 0.006 to 0.02 and excursions 1.6 to 8 m | Reproduced |
| Text: oblique swash on a 5 degree beach | Cusps only below about 10 degrees | Relief at 200 cycles is 2 to 8 cm at 10 to 20 degrees against 15 to 17 cm at 0 to 5. By 1,000 cycles cusps at 10 to 20 degrees are as large as at normal incidence | Missed: delayed only |
| Text: gently sloping beach | No cusps below about 1.5 degrees "for the parameters used in Fig. 2" | Same 1.8 m excursion on every slope: the same cusps from 1 to 10 degrees. Same 2.5 m/s launch speed (12 m excursion at 1.5 degrees): cusps appear after 360 to 420 cycles at 1.5 degrees, against 60 to 80 at 5 degrees, and reach a third of the swash height by 1,000 | Missed: delayed only |
| Text: imposed cusps at another spacing | Re-form at the natural spacing within hundreds of cycles | Only where imposed cusps are narrower than the natural spacing or faint (31 of 84 cases at 300 cycles); wider imposed cusps persist to 600 cycles | Partly |
| Text: steady state | No net erosion or deposition anywhere on well-formed cusps. (Coco et al.: equilibrium is never reached) | None: relief grows from 18 cm at 200 cycles to 24 to 29 cm at 2,000 and cusps keep merging | Missed for Werner & Fink; as in Coco et al. |
| Text: robustness | Cusps form without particle interactions, with other transport laws, with energy dissipation and with steepest-descent run-down | The default has no interactions; exponents 2 to 5 form cusps, 1.5 does not. The other two variants were not built | Partly: two of four not tested |
| Text: random forces comparable to the pull toward incipient relief | Hinder cusp initiation | No random force in this model | Not tested |

**Published statements not tested.** Coco et al.: independence of grid spacing and domain length; unchanged final spacing at about 20% randomness; peakedness dips coinciding with a shift to wider spacing; intermittent sediment-flux gradients within a cusp; spacing variability well below field scatter; two spacings coexisting at the faintest imposed cusps; unrealistic single-step changes above a coefficient of 0.02. Werner & Fink: the 0.5 degree slope variation above which depressions deepen; lows eroding mainly on run-out and highs accreting mainly on run-up; cross-shore cusp size equal to the excursion; spacing varying by less than a factor of 3 across algorithm variants.

![Bed contour maps of the long-term run at six times](figures/repro_fig9_maps.png)

Long-term run in the configuration of Coco et al. Fig. 9. Bays cut into the swash zone and build tongues in the strip below them; cusps merge slowly.

![Bed contours before and after 200 cycles on the 8 degree beach](figures/repro_fig1_map.png)

![Bed change after 100 cycles and cusps with water-particle paths after 250 cycles](figures/repro_wf_fig2.png)

The run of Werner & Fink's Fig. 2. Deposition sits seaward of bays at 100 cycles; at 250 cycles water paths bend off the horns and meet in the bays.

![Change in alongshore-mean bed level after 100 and 400 cycles against the published profile, and the swash-zone gain through time](figures/repro_fig5_profile.png)

![Four panels: formation time against transport coefficient, randomness, exponent and particle spacing](figures/repro_rates.png)

![Spacing against swash excursion, model against Werner and Fink](figures/repro_spacing_vs_excursion.png)

![Peakedness and relief when an oblique approach is imposed after 100 cycles](figures/repro_fig6_oblique.png)

![Spectra of the mid-swash bed line through time for two seeds, and their peakedness](figures/repro_fig7_8_spectra.png)

![Stability of pre-existing cusps, model and published](figures/repro_fig12_stability.png)

![Initial ridge and initial mound, and the bed after 200 cycles](figures/repro_fig10_11_features.png)

![Swash-averaged flow vectors over a map of bed level](figures/repro_fig4_flow.png)

**Why the misses.**

- **Mound, and the widest imposed cusps.** The model is too tolerant of features wider than the natural spacing: flow diverges round a wide mound as it does round a horn, and no cusps grow on top of it.
- **Angle of repose.** Re-grading keeps slopes below the limit almost everywhere, so the limit rarely acts. It is enforced between adjacent cells: no step exceeds the 30 degree limit, though the full local gradient reaches about 35 degrees.
- **Gentle slopes and oblique swash.** The published model suppresses cusps in both cases; this one only delays them. At a fixed excursion its rules are nearly self-similar in slope, so slope alone cannot matter. Werner & Fink explain their limit by a cycle's erosion and deposition being spread over a longer distance; here that slows growth about sixfold but does not stop it. Their 0.5 mm slabs, absent here, may matter; that was not tested.
- **No steady state.** Relief and spacing never settle. This agrees with Coco et al. and not with Werner & Fink.
- **Peakedness.** It is computed as in Coco et al. eq. 7 from a raw spectrum; the estimator behind the published curves is not given. Here it measures how narrow the spectrum is, not how large the cusps are.

**Known shortcomings of the baseline.** Relief reaches 0.6 to 0.9 of the swash height (18 cm at 200 cycles, 24 to 29 cm at 2,000). That is about 5% of the spacing, against 1 to 2% for natural cusps. In the upper swash, bays are steeper than horns, the reverse of field measurements. Both carry over to the two-grain model.

## Two-grain-size extension

**The extension leaves the bulk rules untouched and adds four size-dependent rules on top.** With those rules set to neutral, the two-grain code reproduces the single-grain bed bit for bit and the two fractions behave as passive tracers.

**What is added to the state.** Each cell has a 2 cm active layer holding a coarse and a fine thickness, over a stack of 1 cm substrate layers that remembers the composition of buried sediment. Each water particle carries the coarse part of its load and a water fraction. Each fraction is conserved to round-off, and bed level and sediment column stay in step.

**The total amount eroded or deposited at each step follows the baseline's rule, scaled by the water the particle keeps.** The new rules decide only its composition, and how much water the particle keeps. Grain size therefore reaches the bed level only through infiltration.

| Rule | What it does | Reference value | Basis |
| --- | --- | --- | --- |
| Overpassing | Coarse grains are entrained more easily than fine ones wherever the bed holds sand: 2.3 times at 15% sand and 2.7 times at the reference 30%; equally only on sand-free gravel | Up to 3 times more mobile than sand | A hypothesis, not an established relation. Tracer cobbles travel far over sand ([Guest & Hay 2021](https://doi.org/10.3390/jmse9040413)). Gravel moves several times more easily as sand content rises ([Wilcock & Crowe 2003](https://sitesreservoirproject.riptideweb.com/references/REF21/_Ch07_FluvialGeomorphology/WilcockandCrowe_2003.pdf)), though in rivers it stays less mobile than the sand |
| Competence threshold | Below a set flow energy fines are entrained in preference to coarse grains, and coarse load is swapped for fine | 5% of launch kinetic energy; 0.3 of that on a sand-rich bed | Shields thresholds for 2 to 10 mm gravel at swash speeds. Acts only where the bed still holds fines |
| Gross exchange | A share of the load is swapped with the bed even when capacity is steady | 10% per 0.04 s | Adaptation lengths of order 1 m |
| Infiltration | Water is lost over permeable beds, which lowers carrying capacity; permeability vanishes once sand fills the gravel pores | 30% of water per swash on clean gravel; pores full at 35% sand | Mixture conductivity in [She, Horn & Canning (2007)](https://assets.publishing.service.gov.uk/media/602d08ccd3bf7f721c13a3b5/Influence_of_permeability_on_the_performance_of_shingle_and_mixed_beaches_technical_report.pdf); laboratory swash losses in [Kikkert et al. (2013)](https://aura.abdn.ac.uk/bitstreams/6e26e871-b415-41cf-9d80-d9a585e0992c/download) |

The share of an erosion that is coarse is

```latex
p_c = \frac{m\,F_c}{m\,F_c + F_f}, \qquad m = 1 + (\psi - 1)\,\frac{1 - e^{-F_f/F_0}}{1 - e^{-1/F_0}}
```

where F\_c and F\_f are the coarse and fine fractions of the local active layer, ψ = 3 is the overpassing factor and F\_0 = 0.15. The reference beach is 70% coarse and 30% sand, typical of mixed sand-gravel beaches. Two further rules were explored but left out of the reference setting: a plain mobility ratio between the fractions, and preferential deposition of the coarse load.

No grain diameter enters the model: the two fractions differ only through the strength of these rules.

## Comparison with observations

**The reference model reproduces the observed sign of horn and bay sorting, but only because gravel is assumed to be the more mobile fraction; a match to observed dynamics is not confirmed.** All runs: 29.2 m of beach, 10 degrees, swash excursion 1.83 m, 600 cycles, 5 seeds unless stated. "Contrast" is the surface coarse fraction on horns minus that in bays, in the upper swash.

| Observation | Model result | Verdict |
| --- | --- | --- |
| No contrast when fractions are alike | Contrast 0.000; bed identical to the single-grain run | Holds by construction (rules switched off) |
| Coarse horns, fine bays with two distinct sizes | Contrast +0.15 ± 0.01 (+0.16 in the lower swash); correlation of bed level with coarse fraction 0.88 | Matches in sign if gravel is the more mobile fraction |
| Contrast grows with size difference | Rises steadily from 0 to 0.24 as the size-dependent rules are scaled from 0 to twice the reference | Holds by construction (rule strength stands in for size difference) |
| Coarsest at the run-up limit, finest mid-swash, coarse again at the step | Coarse fraction 0.75 at the run-up limit against 0.71 mid-swash at 600 cycles; the band is back at the bulk value by 1,500 cycles. The finest zone is the lower swash and strip (0.66), not mid-swash | Run-up limit matches for the first 1,000 cycles; mid-swash minimum and step not reproduced |
| Spacing not lengthened by a coarse fraction | Spacing at 800 cycles 4.3 m up to 30% gravel, 4.1 m at 70%, 3.6 m at 90%, 3.4 m on pure gravel; no difference at 200 cycles | Matches (single-grain spacing by construction up to 65% gravel) |
| Horns drain faster than bays | Permeability factor 0.20 on horns against 0.004 in bays; water entering over horns loses 2.2% of its volume, against 0.1% over bays (330 cycles, 8 seeds) | Matches; follows from the assumed permeability law and the sorting |
| Coarsening-upward horn deposit over unsorted bed | Under horns the coarse fraction is 0.80 down to 9 cm, 0.74 at 13 cm and the bulk 0.70 below 19 cm. Bays carry a fine layer about 7 cm thick over bulk bed | Matches; follows from the sign of sorting |
| Accretion goes with coarsening (correlation 0.16 to 0.37 at one site without cusps; contested) | Cell-wise correlation +0.45; 61 to 67% of accreting cells coarsen and 70 to 74% of eroding cells fine (observed: 86% and 56%) | Matches in sign; asymmetry reversed; follows from the sign of sorting |
| Storms plane cusps and fine the surface; coarse returns | Irregular oblique swash: relief 19 to 7 cm, contrast 0.15 to 0.03, both back within 100 cycles. Upper-swash surface fines by 0.02 to 0.03 and coarse sediment is left above the calm-weather run-up limit | Partly: needs oblique swash; fining weak |
| Swash diverges from horns | Same as the single-grain run (correlation 0.85; 330 cycles, 8 seeds) | Matches |
| Horns steeper than bays | Bays steeper in the upper swash (0.19 against 0.11) | Not matched (baseline property) |
| Relief about 1 to 2% of spacing | 5.3% | Not matched (baseline property) |

![Maps of bed level and surface coarse fraction for the reference rules and for coarse grains made simply less mobile](figures/mix_maps.png)

**The sorting is not a steady state.** The contrast peaks at 0.15 after about 300 cycles, is still 0.14 at 1,000 cycles and falls to 0.08 ± 0.05 by 3,000 as cusps merge from 8 to 5 and relief grows. A reviewer's 6,000-cycle runs end at 0.03, with one seed of four reversed. The run-up band fades faster: 0.80 at 50 cycles, 0.75 at 600, 0.72 at 1,000 and the bulk value by 1,500. No observation exists to test either against.

![Horn minus bay contrast, relief and horn count over 3,000 cycles](figures/mix_longrun.png)

**Most of the matches are one result, not seven.** Horn sorting, the permeability contrast, the horn stratigraphy, the accretion-coarsening relation and the run-up band all follow the sign of the one mobility input. With gravel less mobile than sand on every bed the contrast reverses (-0.07), bed level and coarse fraction anti-correlate (-0.86) and the band disappears; a reviewer's run found the stratigraphy, the permeability contrast and the accretion-coarsening relation reverse too. The null and dose-response rows hold by construction. What the comparison supports is conditional: if gravel is the more mobile fraction in the swash, the observed sign of sorting follows.

## Experiments

Twelve experiments, all in the configuration of Coco et al. Fig. 9 with the reference rules unless stated, 5 to 10 seeds each.

**E1. Which rule does what.** Removing overpassing removes the contrast entirely (+0.001). Overpassing alone gives +0.16. Making gravel simply half as mobile as sand reverses the sign (-0.13). So does making gravel less mobile on every bed but less so on sand (-0.07). The threshold alone builds a weaker coarse band at the run-up limit (0.72, against 0.75 in the reference and 0.73 in the reference without the threshold) and no alongshore contrast. Depositing coarse first puts the coarse sediment at the swash base (0.79) and leaves the run-up limit fine (0.63), the reverse of what is observed. Infiltration alone moves no composition.

![Horn minus bay contrast for each rule removed or acting alone, and cross-shore profiles of surface coarse fraction](figures/mix_knockout.png)

**E2 and E3. Size difference and bulk composition.** Contrast rises steadily with the strength of the size-dependent rules. At 800 cycles it is largest at 50% gravel (0.17, against 0.13 at 70%) and vanishes toward pure sand and pure gravel. While sand fills the gravel pores (up to about 65% gravel here) the morphology is the single-grain one. On cleaner gravel, cusps take about 40% longer to form, the swash zone gains up to five times more sediment, and by 800 cycles there are more, closer horns (no difference at 200 cycles).

![Contrast against rule strength and bulk composition, and spacing against bulk composition](figures/mix_dose_bulk.png)

**E4. Infiltration.** With the same loss everywhere, losing 30% of the water per swash on the plane bed (16% once the bed has adjusted) leaves relief at 19 cm while adding horns and swash-zone accretion. At 60% (27% once adjusted) the cusps are gone and an alongshore-uniform berm grows instead (relief 0.8 cm; swash gain 0.58 m³ per m). With the loss tied to composition on a 10% sand bed, an initial loss of about 40% cuts relief by about 40%, and about 70% removes the cusps. [Coco et al. (2004)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154) reported the same suppression in their particle model. The berm's size is set by the width of the seaward strip, its only sediment source.

**E5. Timing.** From a plane, well-mixed bed the contrast reaches half its 400-cycle value in 19 ± 4 cycles; relief needs 97 ± 16.

![Growth of contrast and relief from a plane, mixed bed](figures/mix_timing.png)

**E6. Nucleation and memory.** Shore-normal stripes of 95% gravel, 1 m wide, on a plane 65% gravel bed (impermeable in the model) stand 2.6 cm proud after 50 cycles and 7.4 ± 2.1 cm after 200. Horns sit within 0.3 m of the stripes, against 0.9 m without stripes. Switching infiltration off removes the effect; switching overpassing off does not. After a reset, 10% of the old relief brings horns back to their old positions (correlation 0.94). Old texture alone gives 0.18 ± 0.15; with neither, none.

![Bed level on coarse stripes through time, and correlation of re-formed relief with the old relief](figures/mix_memory.png)

**E7. Storm and recovery.** Four 100-cycle storms were imposed on 400-cycle cusps, then calm restored.

| Storm swash | Relief after the storm | Horns in 29 m | Contrast after the storm |
| --- | --- | --- | --- |
| Before the storm | 19 cm | 8.0 | 0.15 |
| Irregular (launch speeds 1.4 to 3.5 m/s, mean size as calm), 19 to 44 degrees off normal | 7 cm | 7.0 | 0.03 |
| Irregular, shore-normal | 17 cm | 7.2 | 0.11 |
| Regular, calm size, 20 degrees off normal | 15 cm | 5.0 | 0.09 |
| Regular, twice the energy, shore-normal | 27 cm | 4.4 | 0.06 |

Only swash that is both oblique and irregular planes the cusps. Coarse sediment then accumulates above the calm-weather run-up limit, and when calm returns contrast and relief recover together: 70% and 63% of their pre-storm values after 20 cycles, and both within 10% after 100. More energetic shore-normal swash does not plane cusps: it merges them to a wider spacing with more relief, and the contrast recovers only to 0.10.

![Relief, upper-swash contrast and surface coarse fraction through a storm and recovery](figures/mix_storm.png)

**E8. Stratigraphy.** Horns gain 13 cm of sediment that coarsens upward. Bays lose about 1 cm net and carry a fine layer about 7 cm thick over bulk bed.

![Coarse fraction against depth under horns and bays, and relief against water lost per swash](figures/mix_strat_infiltration.png)

**E9. Numerical robustness.** The contrast stays between 0.13 and 0.16 across a 16-fold range of active-layer thickness, a 4-fold range of time step and a 2.5-fold range of particle number. The cross-shore pattern is less robust: the difference between the run-up limit and the swash base falls from 0.14 to 0.04 as the active layer thickens from 0.5 to 8 cm.

**E10 and E11. Flow, permeability and accretion.** Mixed-bed cusps keep the single-grain flow pattern. Water entering over horns loses 2.2% of its volume, against 0.1% over bays (330 cycles, 8 seeds). Over blocks of 50 cycles, bed-level change and change in coarse fraction correlate at +0.45.

**E12. Long runs.** The contrast peaks within about 300 cycles and fades as cusps merge (figure in the previous section).

## Field-testable predictions

Each prediction names the measurement that would test it and the result that would count against the model. Cycle counts convert to time with the local swash period.

| # | Prediction | Model number | Measurement | Counts against the model if |
| --- | --- | --- | --- | --- |
| 1 | The sign of sorting is set by which fraction is more mobile at entrainment | Coarse horns (+0.15) only when gravel is more mobile than sand; fine horns (-0.07 to -0.13) when gravel is less mobile on every bed | Tracer gravel and tracer sand on a cuspate mixed beach: per-swash travel in sandy bays and on gravelly horns | Coarse horns occur where tracer gravel is less mobile than sand everywhere |
| 2 | Sorting is established before relief | Contrast half-developed in about 20 swash cycles; relief in about 100 | Image-based grain size and lidar bed level at 1 Hz from the first swash on a smoothed beach | Relief reaches half its final value before texture does |
| 3 | Sand-rich mixtures sort more strongly than gravel-rich ones | Contrast at 30% gravel is 1.5 times that at 80% and 3 times that at 90% | Horn and bay gravel cover along beaches of varying gravel content | Gravel-rich mixtures sort more strongly than sand-rich ones |
| 4 | Horns nucleate on permeable coarse patches | A 1 m stripe of 95% gravel on a sand-filled gravel bed stands 2.6 cm proud after 50 cycles and holds a horn within 0.3 m | Place gravel stripes on a bulldozed mixed beach; repeat with sand-filled gravel | Horn positions ignore the stripes, or sand-filled stripes work as well |
| 5 | Relief, not texture, carries the memory of horn positions | 10% residual relief: correlation 0.94; texture alone: 0.2 | Bulldoze to different residual relief, with and without raking the surface | Raked and unraked plots re-form equally at old positions with no relief left |
| 6 | Horns carry a coarsening-upward package; bays a fine layer over unsorted bed | Package about two thirds of the relief thick; bay layer about 7 cm | Trench or core a horn and the adjacent bay | Horn deposit fines upward or is unsorted |
| 7 | Accreting points coarsen and eroding points fine | Correlation +0.45; 61 to 74% of cells | Paired bed-level and grain-size change over blocks of about 50 swashes | Correlation is negative on cusped mixed beaches |
| 8 | Clean gravel slows cusp formation; too much infiltration gives a berm | 40% longer to form on pure gravel than on sand; no cusps once more than about half the swash volume is lost per swash on a plane bed (cusps at 30%, berm at 60%) | Formation time on adjacent sand and gravel reaches; infiltration loss per swash | Cusps form faster on clean gravel, or persist where most of the swash infiltrates |
| 9 | Swash loses more water over horns than over bays | 2.2% of its volume against 0.1% | Infiltration or drainage time on horns and bays of a sorted mixed beach | No difference in infiltration between horns and bays |
| 10 | Cusps are planed by swash that is both oblique and irregular, not by larger shore-normal swash | Oblique irregular swash: relief to 36% and contrast to 21% in 100 cycles. Shore-normal swash of twice the energy: relief up 40%, horns halved | Surveys and grain-size maps through storms of differing swash obliquity | Shore-normal storms plane cusps as readily as oblique ones |
| 11 | Sorting fades as cusps age and merge | Contrast peaks within about 300 cycles and halves by 3,000 while spacing grows by half | Contrast against time since the cusps formed, on a long-lived cusp field | Contrast keeps growing with cusp age |

Predictions 6, 7 and 9 are not independent of prediction 1: reverse the mobility and they reverse too. Predictions 5 and 11 rest on baseline behaviours that depart from the published model (imposed relief is kept) or from natural cusps (merging never stops). Predictions 2, 4, 5, 10 and 11 concern questions the observational record leaves open, so they are forecasts rather than checks.

## Limitations and caveats

**The baseline does not meet the criterion of reproducing every published figure: 3 of 14 figures are reproduced in full and 10 in part.**

- **Published results not reproduced.** The mound of Coco et al. Fig. 11 is not destroyed. The angle of repose and the pressure-gradient surrogate do not have their published effects. Oblique swash and gentle slopes delay cusps but do not prevent them. There is no steady state. Fourteen further results are reproduced only in part, and eleven published statements were not tested.
- **Two rules from neither paper.** The downstream shift of bed change and the capacity cap were chosen so that the swash zone accretes and keeps accreting. Together they set the swash-zone sediment budget; the shift also changes horn counts by 15 to 25%.
- **Werner & Fink rules left out.** Sediment slabs, the particle-concentration force, deposition in the occupied cell and a swash edge set by bed elevation.
- **No steady spacing or relief.** Cusps keep merging and relief keeps growing, so spacing is 1.4 to 2.7 times excursion depending on when it is read.
- **Peakedness.** The published spectral estimator is unknown, so Figs 6 and 8 of Coco et al. can be compared only loosely.
- **Baseline shape.** Relief is about three times too large for its spacing. Bays are steeper than horns in the upper swash. With 0.1 m cells no cusps form at 1.2 m excursion or below, and at 1.4 m they form and fade.
- **One assumption sets the sign of sorting.** The model shows what follows if gravel is the more mobile fraction. It does not show that this holds on real cusps, and river-gravel transport relations do not support it. Most of the other sorting results follow from it.
- **Grain size is not a variable.** No diameter enters; the fractions differ only through rule strengths.
- **The sorting is transient.** Contrast is quoted at 600 cycles unless stated. It fades over thousands of cycles as cusps merge, and the run-up band is gone by 1,500.
- **The size of the contrast depends on mixing.** Removing gross exchange raises it from 0.15 to 0.18, and the plane re-grading also mixes sediment between cells.
- **Infiltration is nearly idle in the reference run.** Swash keeps 99% of its water, because 30% sand sits just under the 35% pore-filling limit. The stratigraphy numbers were not tested against active-layer thickness.
- **Sediment.** Two fractions only; no grain shape; no vertical sieving of sand into gravel; no tide or groundwater table. Infiltration is a simple loss of water, and grain size reaches the bed level only through it.
- **Seaward strip.** It is schematic and acts as a reservoir of sediment and of composition, so the model cannot address the coarse step at the base of the swash.
- **Time and scale.** Results are in swash cycles, on a 1.8 m excursion with 0.1 m cells. Applying the predictions to field cusps ten times larger assumes the dynamics scale with excursion.

## Reproducibility

Code, raw results and figures are in the project folder `BC_ClaudeOpus55`; `README.md` describes the layout and `REPORT.md` is a local copy of this report.

| Path | What it holds |
| --- | --- |
| `cuspmodel/` | The model: single-grain kernels and driver, two-grain kernel and driver, bed book-keeping, diagnostics |
| `tests/test_model.py` | 16 unit tests: ballistic checks, conservation, angle of repose, neutral and single-fraction limits |
| `experiments/repro_coco.py`, `plot_repro.py` | Reproduction of the published figures and stated behaviours |
| `experiments/exp2f.py`, `plot_exp2f.py` | Two-grain experiments E1 to E12 |
| `results/`, `figures/` | Raw output of every run behind this report, and the figures |
| `research/` | Literature notes, observational targets, and the eight review and verification notes (review\_\*.md) |

```
python3 -m pytest tests -q
python3 experiments/repro_coco.py && python3 experiments/plot_repro.py
python3 experiments/exp2f.py && python3 experiments/plot_exp2f.py
```

The two suites take about 8 and 12 minutes on 24 cores. The reviewers' own scripts are in review/.

## References

- [Coco, Huntley & O'Hare (2000)](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2000JC900095), Investigation of a self-organization model for beach cusp formation and development, J. Geophys. Res. 105(C9), 21991-22002. Read in full.
- [Coco (1999)](https://pearl.plymouth.ac.uk/bms-theses/417), Mechanisms for the formation of rhythmic topography in the nearshore region, PhD thesis, University of Plymouth. Chapters 4 to 7 read.
- [Coco, Burnet, Werner & Elgar (2003)](https://www.whoi.edu/science/AOPE/dept/Publications/082.pdf), Test of self-organization in beach cusp formation, J. Geophys. Res. 108(C3), 3101.
- [Coco, Burnet, Werner & Elgar (2004)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154), The role of tides in beach cusp development, J. Geophys. Res. 109, C04011.
- [Guest & Hay (2019)](https://doi.org/10.1016/j.margeo.2019.105984), Timescales of beach cusp evolution on a steep, megatidal, mixed sand-gravel beach, Marine Geology 416, 105984. Abstract and thesis chapter read.
- [Guest & Hay (2021)](https://doi.org/10.3390/jmse9040413), Small-scale morpho-sedimentary dynamics in the swash zone of a megatidal mixed sand-gravel beach, J. Mar. Sci. Eng. 9, 413.
- [Kikkert, Pokrajac, O'Donoghue & Steenhauer (2013)](https://aura.abdn.ac.uk/bitstreams/6e26e871-b415-41cf-9d80-d9a585e0992c/download), Coastal Engineering 79, 42-56.
- [Masselink & Pattiaratchi (1998)](https://www.vliz.be/imisdocs/publications/53449.pdf), Morphological evolution of beach cusps and associated swash circulation patterns, Marine Geology 146, 93-113.
- [Matsumoto, Young & Guza (2020)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2020EA001366), Earth and Space Science 7, e2020EA001366.
- [Pitman, Coco, Hart & Shulmeister (2024)](https://doi.org/10.1016/j.geomorph.2023.109026), Observations of beach cusp morphodynamics on a composite beach, Geomorphology 447, 109026.
- [She, Horn & Canning (2007)](https://assets.publishing.service.gov.uk/media/602d08ccd3bf7f721c13a3b5/Influence_of_permeability_on_the_performance_of_shingle_and_mixed_beaches_technical_report.pdf), Influence of permeability on the performance of shingle and mixed beaches, Defra/EA Technical Report FD1923/TR.
- [Werner & Fink (1993)](https://www.science.org/doi/10.1126/science.260.5110.968), Beach cusps as self-organized patterns, Science 260, 968-971. Read in full.
- [Wilcock & Crowe (2003)](https://sitesreservoirproject.riptideweb.com/references/REF21/_Ch07_FluvialGeomorphology/WilcockandCrowe_2003.pdf), Surface-based transport model for mixed-size sediment, J. Hydraul. Eng. 129(2), 120-128.

The `research/` folder lists every source opened, and what was and was not read in each.
