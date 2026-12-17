> **Superseded in part (9 October 2026).** This note was written before Werner & Fink (1993) pp. 969-970 and the
> printed figures of Coco et al. (2000) had been read directly. Where it says a Werner & Fink rule or parameter is
> unknown, see `review_fidelity.md` section 1 and the header of `cuspmodel/model.py`, which record what the paper
> states and what the final code does. Thesis material quoted here is second-hand.

# Canonical implementation specification: Werner & Fink (1993) / Coco, Huntley & O'Hare (2000) cellular beach-cusp model

Reconciler's notes, compiled 2026-10-09. Inputs: `wf1993.md`, `coco2000.md`, `implementations.md` (same folder), plus my own re-reading of the sources listed in section 0.

## Read this first

1. **"Identical to Werner & Fink (1993)" cannot be achieved from open sources.** Only p. 968 of the Science paper is readable (JSTOR preview). Pages 969-971 hold the rest of the algorithm and every number. No numerical parameter of the 1993 model is known to us.
2. **Coco et al. (2000) is the buildable target.** Its rules are documented in the JGR paper and, more fully, in Coco's thesis ch. 5. Even so, it has no parameter table. Time step, default sediment coefficient, smoothing weights, the repose redistribution rule, launch-line position and the cycle-end rule are not stated anywhere. Those are tagged `inferred` below, with a default and a reason.
3. **The two models differ in at least four documented ways** (section 3). The report must say the code is "Coco et al. (2000), after Werner & Fink (1993)", not "Werner & Fink".
4. Three remembered leads are wrong or mis-worded: capacity is proportional to velocity squared (flux to velocity cubed), not capacity to velocity cubed; the Coco model's spacing/excursion ratio is about 1.9-2.2, not 1.5-1.7 (that is the field regression); a smoothing rule is documented for Coco's code only.

Status tags: `verified_primary` (I read it in the paper/thesis that owns the rule), `verified_secondary` (I read it in another source describing that model), `inferred` (stated nowhere I could read; default and reason given), `contested` (sources disagree), `refuted`, `unknown`.

## 0. Sources I re-opened myself for this reconciliation

| Tag | Source | URL opened | What I checked |
|---|---|---|---|
| WF93-p968 | Werner & Fink (1993) Science 260:968-971, p. 968 only | https://www.jstor.org/stable/2885625 (preview scan, magnified) | kinematics-only statement, cubical particles, concentration force, slabs on square-cell grid, "periodic" cut-off, swash-excursion definition |
| AGU91 | Werner & Fink (1991) AGU abstract, Fink's archived page | http://web.archive.org/web/19970625182506/http://www.tcm.phy.cam.ac.uk:80/~tmf20/conf/agu91cusp/agu91cusp.html | full abstract |
| ONR93 | Werner, ONR final report, DTIC ADA263605 | https://archive.org/stream/DTIC_ADA263605/DTIC_ADA263605_djvu.txt | via page summariser |
| ONR98 | Werner, ONR final report, DTIC ADA349448 | https://archive.org/stream/DTIC_ADA349448/DTIC_ADA349448_djvu.txt | via page summariser |
| JGR00 | Coco, Huntley & O'Hare (2000) JGR 105(C9):21991-22002 | https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2000JC900095 (PDF text layer read in page memory, pp. 21992-21999) | whole model description, sensitivity, behaviour and long-term sections |
| THESIS | Coco (1999) PhD thesis, Univ. Plymouth | https://pearl.plymouth.ac.uk/bms-theses/417 (PDF text layer, thesis pp. 78-79, 85-95, 98-99) | eqs 5.3-5.9, surf-zone rule, smoothing, repose, boundaries, Figs 5.3-5.7 text, description of WF93 |
| JGR03 | Coco, Burnet, Werner & Elgar (2003) JGR 108(C3):3101 | https://www.whoi.edu/science/AOPE/dept/Publications/082.pdf (page images, pp. 1-8) | model description, scaling argument, eqs 1-2, Table 1 |
| JGR04 | Coco, Burnet, Werner & Elgar (2004) JGR 109:C04011 | Wiley PDF text layer, searched passages | alpha = 0.008, smoothing, infiltration, horn-overtopping remark |
| MP98 | Masselink & Pattiaratchi (1998) Mar. Geol. 146:93-113 | https://www.vliz.be/imisdocs/publications/53449.pdf (page images, pp. 97-100) | f = 1.7 statement, eqs 6-22, dt = 0.05 s, Fig. 4 |

Not re-opened by me (taken from colleagues' notes, so one hop further away): Coco et al. (1999, JCR), Allen et al. (1996), Dodd et al. (2008), Sriariyawat (2010), JGR00 pp. 22000-22002 (pre-existing topography experiments), all figure read-offs.

Searched again without success: an open copy of WF93 pp. 969-971 (Semantic Scholar API reports not open access; Fink's Cambridge page returns 403; no repository copy), any more detailed secondary description (Komar 1998, Burnet 1998 not online).

---

## 1. SPECIFICATION A: Coco, Huntley & O'Hare (2000) - the model to build

Coordinates: x cross-shore, positive landward; y alongshore; h(x,y) bed elevation; u, v velocity components.

### A1. Domain and grid
- **A1.1** Square cells, dx = dy = 0.1 m, "for all the simulations". `verified_primary` [JGR00 p. 21993, 21998; THESIS p. 89].
- **A1.2** Reference run R10 (most documented; use as the default): 10 degree slope, about 30 m alongshore by about 6 m cross-shore (300 x 60 cells). Reference run R8 (JGR00 Fig. 1): 8 degree slope, about 45 m by about 6.5 m. `verified_primary` [JGR00 pp. 21993, 21998].
- **A1.3** The domain has two cross-shore parts: a seaward strip "that should resemble the surf zone" and a landward swash zone. For the 10 degree runs the swash zone is the region between 3 and 6 m cross-shore. `verified_primary` [JGR00 p. 21995]. Default: boundary at x = 3.0 m (cell 30). For R8 the boundary position is only a tick on a figure (about 3 m, colleague's read-off): `inferred`.
- **A1.4** Alongshore length must exceed both the alongshore particle excursion and the expected spacing. `verified_primary` [THESIS p. 88]. Practical default: at least 6 expected wavelengths (Dodd et al. 2008 found 4 enough in a different model; `verified_secondary`, not re-opened).

### A2. Initial condition
- **A2.1** Planar beach, uniform slope over the whole domain (surf strip and swash zone): h = x tan(beta), beta = 10 degrees (R10) or 8 degrees (R8). `verified_primary` [JGR00 pp. 21993, 21998, Fig. 5 caption].
- **A2.2** No bed perturbation. The initial perturbation comes only from the random launch positions and velocities. `verified_primary` [JGR00 p. 21992; THESIS p. 92].
- **A2.3** Optional test surface (pre-existing cusps): h = x tan(beta) [1 + eps sin(2 pi y / lambda)], eps = (tan beta_horn - tan beta_bay)/(tan beta_horn + tan beta_bay). Same form printed independently in MP98 eqs 4-5, which I read. `verified_primary` for the formula [MP98 p. 97]; its use in JGR00 eqs 8-9 is from colleagues' reading.

### A3. Boundaries
- **A3.1** Alongshore periodic for particles and for sediment. `verified_primary` [JGR00 p. 21992; THESIS p. 87].
- **A3.2** Implementation in the original: ghost strips mirroring the opposite edge, as wide as the smoothing footprint. Any wrap-around indexing is equivalent. `verified_primary` [THESIS pp. 87-88].
- **A3.3** Landward: no boundary; particles reverse under gravity. `verified_primary` [THESIS p. 88]. Make the grid long enough that no particle reaches the landward edge (run-up 1.8 m above a boundary at 3 m ends at 4.8 m in a 6 m grid).
- **A3.4** Seaward boundary for sediment: not described. Sediment is conserved inside the domain (swash accretion balanced by erosion seaward). `verified_primary` for conservation [JGR00 p. 21995]; treatment `inferred`: no sediment leaves; smoothing/repose stencils are truncated (not wrapped) at the seaward and landward edges.
- **A3.5** No interaction between successive swash cycles. `verified_primary` [JGR00 p. 21992; THESIS p. 88].

### A4. Particle launch (once per swash cycle)
- **A4.1** One row of particles on a "starting grid line", all assigned at the start of the cycle. `verified_primary` [JGR00 pp. 21992-21993].
- **A4.2** Number: one particle at every third grid point (0.3 m apart; 100 particles on 30 m). Tested range 1 to 5 grid points. `verified_primary` [JGR00 pp. 21993, 21998; THESIS Fig. 5.4].
- **A4.3** Alongshore start position "randomly assigned for each cycle", with a fixed constant spacing as an option. `verified_primary` [JGR00 p. 21992]. Exact scheme is ambiguous. Default (`inferred`): regular comb at every third grid point with a random integer offset (0, 1 or 2 cells) redrawn each cycle. This satisfies both "every third grid point" and "randomly assigned", and matches the thesis edge-wave runs (colleague's reading of THESIS p. 108). Alternative to test: fully random positions.
- **A4.4** Cross-shore launch velocity random in 2.48-2.50 m/s; alongshore component random in -0.1 to +0.1 m/s (about +/-2 degrees). `verified_primary` [JGR00 pp. 21993, 21998]. Distribution shape not stated; default uniform, independent per particle per cycle (`inferred`).
- **A4.5** `contested` (minor): THESIS p. 89 says 2.5 m/s with random variations "of the order of 2%"; JGR00 says 2.48-2.50 (0.8%). Use the JGR00 range.
- **A4.6** Position of the starting line: not stated. THESIS p. 89 says the 2.5 m/s is the velocity "at the seaward boundary of the swash zone", and velocities are constant in the surf strip (A5.5), so the launch speed is the speed at the swash-zone boundary wherever the line is. Default (`inferred`): launch at the seaward edge of the grid (x = 0); the particle crosses the surf strip at constant velocity.
- **A4.7** Order of particle updates within a time step: not stated for Coco's code. Default (`inferred`): all particles advance one step in a fixed or shuffled order, each seeing the bed already modified by the particles moved before it (required by the "every time a particle moves, the topography changes" statement, JGR00 p. 21992, which is `verified_primary`).

### A5. Equation of motion (swash zone)
- **A5.1** du/dt = -g dh/dx, dv/dt = -g dh/dy, h = **bed** elevation. Friction, percolation and interaction between cycles neglected. No water depth, no free-surface term, no particle-particle interaction in the default model. `verified_primary` [JGR00 p. 21992; THESIS p. 85].
- **A5.2** Position update: x_t = x_(t-dt) + u_(t-dt) dt - 0.5 g sin(beta_x) dt^2; same in y. `verified_primary` [JGR00 eqs 3-4; THESIS eqs 5.3-5.4].
- **A5.3** Local slope by centred difference: sin(beta_x) at cell i = (h_(i+1) - h_(i-1)) / sqrt[(h_(i+1) - h_(i-1))^2 + (2 dx)^2]. `verified_primary` [JGR00 eq. 5, text layer; colleagues confirmed on the page image].
- **A5.4** Velocity update is not printed by Coco. Default: u_t = u_(t-dt) - g sin(beta_x) dt (and same for v), slope evaluated at the particle's previous position. `inferred`; the tan-form of exactly this update is printed for a kinematics-only model in MP98 eqs 12-15, which I read.
- **A5.5** `contested` (small): sin (Coco) versus tan (MP98) of the slope. With sin, v0^2/(2 g sin beta) is the distance along the slope; the horizontal run-up is that times cos beta, which equals the tan-form result. At 10 degrees the difference is 1.5%. Use sin for fidelity to Coco.
- **A5.6** Mapping of a particle to a grid cell: not stated. Default: nearest cell centre (`inferred`).
- **A5.7** Surf strip: velocity is constant (independent of local slope); the trajectory assigned at launch, or the one a particle has when it leaves the swash zone, is kept. `verified_primary` [JGR00 p. 21992; THESIS p. 85].
- **A5.8** Optional pressure-gradient surrogate (off by default): each step, if a particle's alongshore motion brings it within a fixed neighbourhood of another particle, its alongshore velocity changes sign. Neighbourhood size not given. Effect: about +10% spacing. `verified_primary` [JGR00 p. 21994; THESIS p. 95].

### A6. Time step and cycle end
- **A6.1** Time step: `unknown`. Not stated in JGR00, the thesis, JGR03 or JGR04. Default (`inferred`): dt = 0.02 s, chosen so a particle moves at most half a cell per step at 2.5 m/s (the sediment rule is written between adjacent grid points, so a particle must not skip cells; skipping starts at dt > dx/v0 = 0.04 s). Reference point: MP98 used 0.05 s for 5.5 m/s particles on a smooth analytic surface (`verified_primary` for MP98, a different code).
- **A6.2** Cycle end: `unknown`. Default (`inferred`): a particle is removed when it passes back through the seaward edge of the grid; the cycle ends when all particles are removed; the next cycle starts from a clean set. Matches the authors' own 1991 description of the original (all particles returned to the bottom of the beach; AGU91) and the no-interaction rule.
- **A6.3** Derived check values (my arithmetic): run-up above the swash boundary = v0^2/(2 g sin beta) = 1.83 m along slope (1.81 m horizontal) for 2.5 m/s at 10 degrees; stated "about 1.8 m". Swash-zone residence 2 v0/(g sin beta) = 2.94 s. For 8 degrees and 2.49 m/s the formula gives 2.27 m; the paper states 2.4 m. `contested`/unresolved 5% discrepancy: do not tune to hit 2.4; report ballistic excursion.

### A7. Sediment rule
- **A7.1** Flux-gradient rule between adjacent grid points i and i+1 on the particle path: delta_q = alpha (v_(i+1)^a - v_i^a), alpha dimensional, a the exponent (thesis: m). Described as "similar to" Werner & Fink's. `verified_primary` [JGR00 p. 21993 text; THESIS eq. 5.6].
- **A7.2** Exponent default 3 (flux proportional to speed cubed; capacity to speed squared). `verified_primary` [THESIS p. 85; JGR00 p. 21994; JGR03 par. 28; JGR04 eq. 1].
- **A7.3** Capacity form (thesis, cubic case): the net erosion/deposition changing the bed is the difference in carrying capacity between consecutive grid points, delta_C = c_s (v_i^2 - v_(i+1)^2) = 2 c_s g (h_(i+1) - h_i) for a gravity-only particle. Positive = deposition. `verified_primary` [THESIS eqs 5.7-5.9, p. 86]. Use the actual speeds v = sqrt(u^2 + v^2) at the two cells rather than the elevation shortcut, so the rule stays valid for other exponents and in the surf strip.
- **A7.4** Sign: in the swash zone run-up decelerates and deposits, run-down accelerates and erodes. On a plane beach the two cancel exactly. `verified_primary` [THESIS p. 86; JGR03 par. 6, 10].
- **A7.5** Load relaxation: none. The bed change equals the full capacity difference at every step; there is no stored load, no adaptation length, no initial load. `verified_primary` that nothing else is described [THESIS p. 86]; JGR04's "drop their sediment load" for infiltrating particles is consistent with load = capacity at all times.
- **A7.6** Value of alpha for the published 0.1 m runs: `unknown` as a stated number. Tested values 0.007, 0.01, 0.015, 0.02 s^2/m; above 0.02 gives bed changes "of the same order of magnitude as the beach slope gradient in a single time step"; very small gives no cusps. `verified_primary` [JGR00 p. 21994, Fig. 2; THESIS p. 94]. Later attribution: alpha = 0.008 s^2/m "[Coco et al., 2000, 2003]" for a 0.5 m grid. `verified_primary` for the statement [JGR04 par. 11], but it is not confirmed as the 2000 default, and the thesis says alpha was chosen according to grid size and slope.
  - Default (`inferred`): alpha = 0.012 s^2/m. Reason: the authors' own fit alpha = 0.2445 N^-0.586 (N = cycles to quasi-equilibrium, JGR00 Fig. 2) combined with the default-run growth times of about 115 cycles (THESIS Fig. 5.4 fit at particle spacing 3) and about 200 cycles (THESIS Fig. 5.7 at 30 degrees, colleague's read-off) gives alpha of about 0.015 and 0.011 (my arithmetic). The two estimates do not agree, so this is a calibration range (0.008-0.015), not a recovered value.
- **A7.7** Conversion from delta_q to bed change, and value of c_s: `unknown`. Default (`inferred`): bed-height change at the particle's cell, before spreading, delta_h = delta_q dt_cell / dx with dt_cell = dx / v the cell-crossing time. For a = 3 this gives delta_h of about 1.5 alpha (v_i^2 - v_(i+1)^2), i.e. c_s = 1.5 alpha, and delta_h = 3 alpha g times the bed-elevation step. Support: with alpha = 0.02 this is 0.59 of the cell-to-cell elevation difference, which matches the paper's "same order as the beach slope gradient in a single time step" remark; units of alpha (s^2/m) then make delta_h a length. Because the capacity form telescopes, total deposition along a path is independent of dt.
- **A7.8** Other exponents: how a enters the capacity form is not stated. Default (`inferred`): apply A7.1 with A7.7's conversion, i.e. delta_h = alpha (v_i^a - v_(i+1)^a) / v_mean.
- **A7.9** Surf strip: capacity "arbitrarily" taken as linearly proportional to bed elevation, with its maximum at the bottom of the swash zone, so run-up erodes and run-down deposits there. `verified_primary` [THESIS p. 86]. JGR00 omits the rule and only attributes the seaward pattern to "the way the surf zone has been modeled". Constant not given. Default (`inferred`): C_surf(x) = c_s v_p^2 (h(x) - h_edge)/(h_b - h_edge), with v_p the particle's (constant) speed, h_b the elevation at the swash boundary and h_edge at the seaward edge. This makes capacity continuous at the boundary and conserves sediment over a full cycle on a plane beach.

### A8. Applying the bed change: plane-fit smoothing
- **A8.1** At each time step the bed change is applied through a smoothing function acting as a diffusive term; sediment is eroded/deposited over an area around the particle, "usually a five by five matrix" (0.5 x 0.5 m). `verified_primary` [JGR00 p. 21993; THESIS p. 86; JGR04 par. 11].
- **A8.2** The smoothing uses existing topography: it finds the plane that best fits the elevations of surrounding points and distributes the sediment to minimise departures from that plane. `verified_primary` [same].
- **A8.3** Exact algorithm and weights: `unknown`. Default (`inferred`): least-squares plane through the 25 elevations; residual r_k = h_k - plane_k. Deposition of volume V: weights w_k proportional to (r_max - r_k) (most to cells furthest below the plane), normalised to sum 1; if all residuals are equal use uniform weights. Erosion: weights proportional to (r_k - r_min). Volume is conserved exactly. Record this rule in the report as an assumption.
- **A8.4** Kernels that ignore topography (constant or pyramidal) must be available as a switch: the papers report they do not produce cusps. `verified_primary` [JGR00 p. 21994: "inhibits"; THESIS p. 94: does "not result in" cusps].
- **A8.5** Footprint must be much smaller than the cusp wavelength; it was at most about 15% of the final wavelength in the published runs. `verified_primary` [JGR00 p. 21994].

### A9. Angle of repose
- **A9.1** Maximum angle 30 degrees between adjacent grid points (elevation difference above dx tan 30 = 0.0577 m); if exceeded, a second smoothing brings the difference to the limit and distributes the excess. `verified_primary` [JGR00 p. 21993; THESIS p. 87]. Tested 20-35 degrees: changes rate and shape, not spacing.
- **A9.2** Loop guard: before moving excess to a surrounding point, compute that point's hypothetical new elevation; transfer only if it stays below the over-steep point. `verified_primary` [THESIS p. 87].
- **A9.3** Which neighbours receive the excess, and whether the check is local to the cells just changed or a full-grid sweep: `unknown`. Default (`inferred`): after each bed update, check the modified 5 x 5 patch plus one ring; move half the excess from the higher to the lower cell of each violating 4-neighbour pair; iterate a bounded number of times.

### A10. Measurement definitions
- **A10.1** Swash excursion S: set by launch speed and slope, not measured from output; "average swash excursion" in figure captions; in the thesis it is the excursion above the swash-zone seaward boundary. `verified_primary` [JGR00 Figs 1, 9 captions; THESIS p. 89]. Horizontal versus along-slope is not stated (`unknown`; under 2% difference). Default: S = v0^2/(2 g sin beta), report also the horizontal value and the measured mean maximum run-up above the boundary.
- **A10.2** Werner & Fink's definition, for comparison: horizontal distance between the highest and lowest swash-front positions. `verified_primary` [WF93 p. 968].
- **A10.3** Cusp spacing: from bed contour plots and from the alongshore wavenumber spectrum of bed elevation on one alongshore grid line approximately at the centre of the swash zone. `verified_primary` [JGR00 pp. 21995, 21997]. Default: line at swash boundary + S/2; spacing = wavelength of the spectral peak; cross-check by counting horns.
- **A10.4** Regularity: peakedness Q_p = (2/m0^2) integral of k S(k)^2 dk (m0 zeroth spectral moment). A value around 0.2 indicates a well-developed cuspate shoreline. `verified_primary` [JGR00 eq. 7, p. 21997]. The spectral estimator (detrending, windowing, normalisation of k) is not specified, so the absolute value 0.2 is not portable: `inferred` that only the relative rise (roughly a factor of 4 over the flat-beach value) is testable.
- **A10.5** "Quasi-equilibrium" (used for growth times) is not defined quantitatively: `unknown`. Default: first cycle after which the spectral-peak wavelength stays within 10% for 50 cycles.
- **A10.6** Cusp height: not reported for the model. Field definition (Duck): maximum minus minimum elevation along a line spanning two horns, parallel to the mean swash front. `verified_primary` [JGR03 par. 23].

---

## 2. SPECIFICATION B: what is known of Werner & Fink (1993) itself

| # | Rule | Status | Source |
|---|---|---|---|
| B1 | Kinematics of swash in gravity only; no swash hydrodynamics | verified_primary | WF93 p. 968 |
| B2 | Flow = cubical water particles representing the swash front, obeying Newton's laws in gravity, constrained to the beach surface; parabolas on a plane beach | verified_primary | WF93 p. 968 |
| B3 | **Second force:** particles repelled from regions of high particle concentration, attracted to low, as a simplified stand-in for sea-surface pressure gradients | verified_primary | WF93 p. 968 (I read the sentence on the scan) |
| B4 | Form, range and strength of that force | unknown | pp. 969-971 not readable |
| B5 | Beach = thin square sediment slabs stacked on a rectangular grid of square cells, "with periodic" (page ends); alongshore periodicity | verified_primary (direction inferred) | WF93 p. 968 |
| B6 | Particles move on a continuous approximation to the discrete slab surface | verified_secondary (authors) | AGU91 |
| B7 | One row of particles per cycle, lined up at the bottom of the beach, shoreward velocities from a specified distribution; cycle ends when all have returned to the bottom | verified_secondary (authors) | AGU91 |
| B8 | Particles erode, carry and deposit slabs by a velocity-dependent carrying capacity | verified_secondary (authors) | AGU91; ONR93; ONR98 |
| B9 | Capacity proportional to speed squared, flux to speed cubed | verified_secondary | JGR03 par. 7, 28 (Werner co-author); JGR04 eq. 1 cites WF93 for the flux |
| B10 | Load relaxation, slab bookkeeping, per-step limits | unknown | - |
| B11 | Bed smoothing or angle-of-repose rule | unknown | no source attributes one to WF93; documented for Coco's code only |
| B12 | Noise sources: random initial speed and direction; cycle-to-cycle change in mean speed; small random direction changes during the cycle; discreteness of slab transport; random order of particle updates | verified_secondary | ONR93; AGU91; THESIS p. 79 |
| B13 | Starts from a plane beach; arbitrary initial morphology allowed | verified_primary / secondary | WF93 p. 968; AGU91 |
| B14 | All numerical parameters (cell size, slab thickness, slope, speeds, particle number, time step, coefficients) | unknown | - |
| B15 | No interaction between run-out of one cycle and run-up of the next | verified_secondary | THESIS p. 79 |

Resolution of the colleagues' disagreement on the pressure term: **WF93 does include it** (B3, primary). Werner's ONR report simply does not mention it. The later Werner-group field model (JGR03/JGR04) is described as gravity-only, with the sea surface assumed parallel to the bed (JGR04 par. 26, `verified_primary`), so the term was evidently not regarded as essential by the authors later.

## 3. Documented differences, WF93 versus Coco et al. (2000)

| Aspect | WF93 | Coco et al. (2000) default |
|---|---|---|
| Lateral pressure-like force | present (B3) | absent; crude surrogate changes spacing about +10% |
| Bed representation | integer slabs | continuous elevation on 0.1 m cells |
| Seed noise | slab discreteness, random update order, in-cycle direction noise, launch scatter | random launch position and velocity only |
| Smoothing / repose | not known | plane-fit over 5 x 5 cells; 30 degree repose |
| Seaward strip | grid extends seaward; inverted pattern offshore reported | explicit "surf zone" strip with constant velocity and capacity linear in elevation |
| Reported f = spacing/excursion | 1-3, mean 1.7 | about 1.9-2.2 |

## 4. Leads checked and rejected

- "Capacity proportional to velocity cubed": `refuted` as worded. Capacity goes as speed squared; flux as speed cubed [THESIS eq. 5.9; JGR03 par. 28; JGR04 eq. 1].
- "The model gives spacing about 1.5-1.7 times excursion": `refuted` for Coco's model (1.9-2.2). 1.6/1.63 is the field regression; 1.7 is the WF93 mean relayed by one secondary source.
- "WF93 proposed k = 1.5-1.7" (Pruszak et al. 2008): `refuted`; all other sources give 1-3.
- "WF93 is gravity only" (reading of ONR93): `refuted` by WF93 p. 968.
- "Coco's bed is seeded with random perturbations" (Al-Husban & Puleo 2026 wording): `refuted`; the bed starts planar.

---

## BENCHMARKS

Default configuration for tests unless stated: R10 (10 degrees, 30 x 6 m, 0.1 m cells, swash boundary at 3 m, every third grid point, 2.48-2.50 m/s, +/-0.1 m/s, a = 3, 5 x 5 plane-fit smoothing, 30 degree repose). "Figure read-off" means a colleague's eyeball value that I did not re-measure.

### Tier 1: kinematic and conservation unit tests (exact)
- **K1** Plane 10 degree beach, v0 = 2.5 m/s, no alongshore speed: maximum run-up above the swash boundary = 1.83 m along slope (1.81 m horizontal) within 2%; return speed at the boundary equals launch speed within 1%. `verified_primary` for the 1.8 m target [JGR00 p. 21998]; formula check mine.
- **K2** Plane beach, one particle, one cycle, smoothing off: net bed change is zero at every swash-zone cell (deposit on the way up equals erosion on the way down). `verified_primary` as a stated property [JGR03 par. 10; THESIS eq. 5.9].
- **K3** Total sediment volume in the domain is conserved to round-off over any number of cycles. `verified_primary` [JGR00 pp. 21992, 21995].
- **K4** Kinematics on the idealised cusp surface (A2.3) with bed frozen: divergence parameter DP (fraction of the cusp width whose up-rush crosses the bay centre line) rises steeply with eps (S/lambda)^2, flattens beyond about 0.05 and reaches 1 at about 0.15; example u0 = 5.5 m/s, lambda = 30 m, tan beta = 0.1, eps = 0.1 gives swash period 11 s, S = 15.4 m, DP = 0.74. `verified_primary` [MP98 pp. 98-100]. Note MP98 uses tan and dt = 0.05 s; expect agreement within a few percent.

### Tier 2: Coco et al. (2000) headline results
- **C1 Spacing/excursion ratio.** R10: spacing about 3.6 m at 200 cycles (ratio about 2.0). R8 (S stated 2.4 m): about 4.5 m at 200 cycles (ratio about 1.9). Regression over S from about 1 to 8 m (slope and launch speed both varied): spacing = 2.2 S, R^2 = 0.99. `verified_primary` [THESIS p. 91, Fig. 5.3; JGR00 p. 21993]. Automated test: for at least five excursions in 1-8 m, zero-intercept regression slope in 1.8-2.4 and R^2 > 0.95; any single-run ratio in 1.5-2.6. (Tolerance bands are mine.)
- **C2 Linearity.** Spacing is linearly proportional to swash excursion. `verified_primary` [JGR00 p. 21993].
- **C3 Formation time.** Rhythmic features visible near the swash/surf boundary by 10 cycles; horn/bay shapes by 30; well pronounced by 50; mergers through 100-150; regular, apparently stable by 200. `verified_primary` [THESIS pp. 89-91; JGR00 p. 21998]. Test: peakedness (or spectral-peak prominence) at cycle 200 at least 3 times its cycle-0 value; visible cusps by cycle 100.
- **C4 Peakedness.** Q_p rises to around 0.2 for a well-developed cuspate bed. `verified_primary` [JGR00 p. 21997]. Flat-beach value near 0.05 is a figure read-off. Absolute values depend on the unspecified spectral estimator (A10.4).
- **C5 Flow pattern.** Swash-averaged flow diverges from horns toward bays on developing and developed cusps. `verified_primary` [JGR00 pp. 21995, 21998]. Test: alongshore component of the cycle-mean particle velocity on the mid-swash line points away from horns, i.e. the mean alongshore velocity is negatively correlated with the alongshore bed slope dh/dy (flow runs downslope from horn to bay).
- **C6 Accretionary swash zone.** Alongshore-mean profile after 100 cycles is higher than initial in the swash zone (3-6 m) and lower seaward. `verified_primary` [JGR00 p. 21995, Fig. 5].
- **C7 Mirror pattern seaward.** Deposition seaward of bays, erosion seaward of horns. `verified_primary` [JGR00 p. 21998; also ONR93 for WF93]. Test: bed anomaly on a surf-strip line is anti-correlated with the anomaly on the mid-swash line.
- **C8 Long-term behaviour** (R10, 2000 cycles): regular at 200; irregular at about 400; reorganised to larger spacing (3.5 to about 4 m) by about 800; horn migration by 1400; cusps still identifiable at 2000; no static equilibrium, net erosion/deposition never vanishes. `verified_primary` [JGR00 pp. 21998-21999]. Test: spacing at 800-2000 cycles is greater than or equal to spacing at 200; number of horns never increases by more than one; bed change per cycle does not decay to zero.
- **C9 Seed dependence.** Same parameters, different seed: final 4 m spacing reached after about 400 cycles in one run and more than 800 in another; Q_p of about 0.2 reached almost at once versus after about 400 cycles. `verified_primary` [JGR00 pp. 21997-21998]. Test: across at least 5 seeds, time to reach the final spacing varies by more than a factor of 1.5 while final spacing varies by less than about 25%.

### Tier 3: sensitivity results (rate versus spacing)
- **S1 Particle number** changes rate, not spacing; cycles to quasi-equilibrium linear in particle spacing: fit (particle spacing in grid points) = 0.019 N + 0.814, R^2 = 0.98, i.e. roughly 10, 60, 115, 170, 220 cycles for spacings 1-5 (my arithmetic from the fit). `verified_primary` [THESIS Fig. 5.4; JGR00 p. 21993]. Test: growth time increases monotonically with particle spacing; spacing changes by less than 15%.
- **S2 Coefficient alpha** changes rate, not spacing: alpha = 0.2445 N^-0.586 (R^2 = 0.9987), i.e. about 72 cycles at 0.02, 117 at 0.015, 234 at 0.01, 430 at 0.007 (my arithmetic from the fit). Very small alpha: no cusps. Above 0.02: unrealistic. `verified_primary` [JGR00 p. 21994, Fig. 2]. Test: log-log slope of N against alpha between -1.4 and -2.0 (fit implies -1.71).
- **S3 Exponent** is the largest source of spacing variation, but less than a factor of 2 over the tested range. `verified_primary` [JGR00 p. 21994]. Values 2.9, 3.6, 4.1, 4.7 m for a = 2, 3, 4, 5 are figure read-offs (`verified_secondary` in effect). **a = 1 gives no cusps** (thesis only). `verified_primary` [THESIS p. 93]. Test: spacing increases monotonically with a; max/min < 2; no cusps at a = 1.
- **S4 Smoothing footprint size** does not affect spacing if much smaller than the wavelength. **Topography-blind kernels (constant, pyramidal) give no cusps.** `verified_primary` [JGR00 p. 21994; THESIS p. 94]. Caution: this result depends on the unknown exact plane-fit rule; if the re-implementation forms cusps with a uniform kernel, report it as a departure, do not hide it.
- **S5 Angle of repose** (20-35 degrees) changes shape and rate, not spacing; lower angle is slower. `verified_primary` [JGR00 p. 21994; THESIS p. 95]. Cycle counts (150/200/250/300 at 35/30/25/20 degrees) are figure read-offs.
- **S6 Pressure surrogate** increases final spacing by about 10%. `verified_primary` [JGR00 p. 21994].
- **S7 Cross-shore randomness** slows formation; above about 50% of the mean launch speed no cusps develop; at about 20% cusps still form on reasonable timescales. `verified_primary` [JGR00 p. 21994]. Thesis Fig. 5.11 puts the cusp/no-cusp line nearer 40% (figure read-off): threshold 40-50% is `contested` within the same author's work.
- **S8 Oblique approach.** Imposed on developed cusps after 100 cycles: large angles (13 and 23 degrees) return Q_p to flat-beach values, faster for the larger angle; about 6 degrees does not fully destroy cusps but strongly changes position and spacing. From a plane beach: small obliquity leaves spacing unchanged; above about 10 degrees no cusps form (thesis only). `verified_primary` [JGR00 p. 21996; THESIS p. 98].
- **S9 Slope** was varied only to change excursion; no independent slope effect reported. `verified_primary` [THESIS p. 92].
- **S10 Pre-existing topography** (not re-opened by me): a bar or bump is erased and spacing equals the plane-beach value; pre-existing cusps are destroyed if their spacing differs from the self-organised one by more than a factor of about 2. `verified_secondary` here (colleagues read JGR00 pp. 22000-22001; the abstract, which I read, states the qualitative result).
- **S11 Cusp height/relief of simulated cusps: not published.** `unknown`. Cannot be a benchmark; field reference 0.25-0.5 m at 22-35 m spacing at Duck [JGR03 par. 18, `verified_primary`], i.e. height/spacing about 0.01-0.02.

### Tier 4: Werner & Fink (1993) results (all second-hand except where noted)
- **W1** Spacing = f x swash excursion, f averaging 1.7 for simulated cusps, ranging 1-3 with algorithm details. `verified_secondary` [MP98 p. 97, which I read; range also in THESIS p. 79]. The mean 1.7 rests on MP98 (Allen et al. 1996 reported by a colleague as agreeing; not re-opened).
- **W2** Formation in 6 min to 3 h for 10 s waves (36-1080 cycles, arithmetic) depending on parameters. `verified_secondary` [JGR00 p. 21996 and THESIS p. 99, both relaying Komar 1998].
- **W3** Development from a plane beach shown at 50, 90 and 130 cycles; spacing grows by mergers of bays until it matches the lateral excursion of particles. `verified_secondary` (authors) [ONR93].
- **W4** Negative feedback: cusp curvature evolves until particles circulate at constant speed, so capacity is constant and flux gradients vanish. `verified_secondary` (authors) [ONR93; JGR03 par. 7].
- **W5** No cusps for: order-one variability in swash excursion; low beach slope or randomised flow response to slope; swash front at a significant angle (value not given). `verified_secondary` (authors) [ONR93].
- **W6** Subharmonic alongshore modulation of launch speed gives cusps at half that wavelength, which in some runs re-organise to the excursion-set spacing. `verified_secondary` (authors) [ONR93].
- **W7** Inverted cuspate pattern offshore (erosion opposite horns, deposition opposite bays). `verified_secondary` (authors) [ONR93].

### Context numbers that are NOT model benchmarks
- Field/lab regression: spacing = 1.63 x swash length, R^2 = 0.83, 51 points (Coco et al. 1999; colleague's reading); thesis plot y = 1.5953x, R^2 = 0.8128 (`verified_primary`, THESIS Fig. 4.12 text); JGR00 says "a factor around 1.6". Field scatter at fixed excursion: factor of 3 [JGR00 p. 21994].
- Swash time-lag signature for cusp tests: dT/<T> approximately H_bc/(2 H_s), H_s = v0^2/2g; fitted slopes 0.25-0.54 (field) and 0.26-0.44 (model). `verified_primary` [JGR03 eqs 1-2, Table 1].
- Infiltration extension: no cusps for hydraulic conductivity K >= 0.003 m/s (steep ridge instead); P = dt K / 0.10 m per step. `verified_primary` [JGR04 par. 17, 24]. Relevant to a coarse-fraction/permeability coupling.

## Unresolved

1. WF93 pp. 969-971: every parameter, the concentration-force rule, load handling, any smoothing.
2. Coco (2000): time step; default alpha; delta_q to bed-height conversion and c_s; smoothing weights; repose redistribution; launch-line position; comb versus random start positions; cycle end; surf-strip capacity constant.
3. Why JGR00 states S = 2.4 m for the 8 degree run when the ballistic value is 2.27-2.29 m.
4. Whether the "no cusps with topography-blind smoothing" result survives a different plane-fit implementation.
5. Portable definition of Q_p = 0.2 and of "quasi-equilibrium".
6. Simulated cusp height.
