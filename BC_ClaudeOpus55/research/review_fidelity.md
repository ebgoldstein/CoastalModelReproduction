# Fidelity review of the single-grain baseline (reviewer key: fidelity)

Reviewed 2026-10-09. Scope: `cuspmodel/core.py` and `cuspmodel/model.py` against Werner & Fink (1993, "WF93") and Coco, Huntley & O'Hare (2000, "JGR00"). Nothing under `cuspmodel/`, `experiments/`, `tests/` or `results/` was changed. Scripts and their outputs are in `review/fidelity/`.

## Read this first

1. **No coding error was found in the rules that both papers state unambiguously.** Grid, launch line, velocity ranges, the sin-form centred-difference equations of motion, constant velocity in the seaward strip, capacity proportional to speed squared, the 5 x 5 footprint, the periodic boundary, exact sediment conservation and the absence of interaction between cycles are implemented as published.
2. **I read WF93 pp. 969-970, which the earlier readers did not have.** Those pages state four rules that the code implements differently, and two of them are among the three choices the builders treated as unpublished:
   - where the bed change goes (WF93: the cell the particle occupies; code: one step downstream);
   - when the 5 x 5 patch is smoothed (WF93: when the particle enters a new cell; code: every time step);
   - how the angle of repose is enforced (WF93: until no angle exceeds it; code: a bounded local sweep);
   - what defines the seaward strip (WF93: a bed elevation, with capacity proportional to elevation; code: a fixed distance, with capacity proportional to distance).
3. **The swash-zone accretion of JGR00 Fig. 5 is produced by the downstream offset, not by the cusps, and it does not last.** On a plane beach with no cusps the default rule moves 2.0 cm2 of sediment per metre of beach per cycle into the swash zone. With cusps the swash zone gains 0.019 m2/m by cycle 100, is back to zero by cycle 400 and has lost 0.093 m2/m by cycle 2000. The paper says longer runs confirm the accretion.
4. **The time step matters only because the plane re-grade is done every step.** Formation time rises from 45 to 67 to 95 cycles as the step goes from 0.04 to 0.02 to 0.01 s. With the re-grade done once per new cell, as WF93 describes, it is 40, 42 and 43 cycles.
5. **The angle of repose does nothing to the rate or the spacing in this code**, and it is exceeded at bay-head scarps (up to 48 degrees). JGR00 says the angle changes the rate and shape of cusp formation.
6. The unit conversion in `Params.cs` is dimensionally sound, and WF93 supplies an independent check that the builders did not have: the default gives a 6.6 mm layer per particle per cell where WF93 states 6 mm for the same beach.

## Sources and access

- The two files named in the request (`~/Downloads/Werner_and_Fink_1993_OCR_articlepages.pdf`, `~/Downloads/Coco_et_al_2000_OCR.pdf`) could not be opened: the operating system refused every read ("Operation not permitted"), with and without the sandbox.
- I read copies of the same two articles instead: `CoastalModel_Benchmark/BeachCusp_Glimmer_v2/Werner and Fink 1993.pdf` (5 pages, JSTOR scan with text layer) and `.../Coco et al 2000.pdf` (12 pages). I opened only those two PDFs in that folder. WF93 pp. 969-970 were also viewed as page images, to read the launch-speed formula, the Fig. 2 caption and note 16.
- Coco's thesis was not available to me. Thesis statements below are taken from `research/coco2000.md` and are marked "(thesis, second hand)".

## 1. What WF93 pp. 969-970 add (all read by me; paraphrased)

`research/canonical_spec.md` says no numerical parameter of the 1993 model is known. That is no longer true.

| Item | WF93 statement | Where |
|---|---|---|
| Showcase run | 0.1 m square cells, slabs 0.5 mm thick, 10 degree slope, S = 1.8 m, f = 2.5; a simulation of 400 by 180 cells | Fig. 2 caption |
| Launch | a line of particles at the seaward edge, nearly uniform shoreward speed sqrt(2 g tan(beta) S), S the horizontal excursion | p. 969 |
| Strip | speed constant until the particle reaches a specified bed elevation that marks the seaward edge of the swash zone; capacity varies linearly with elevation up to its maximum at the bottom of the swash zone; the same again on the way out | p. 969 |
| Capacity | proportional to speed squared, so flux goes as speed cubed; C = alpha v^2; change between two points = -2 alpha g (elevation change) | p. 969, note 16 |
| Where sediment goes | particles "deposit sediment slabs in the cell they occupy" when slowing, and erode when speeding up | p. 969 |
| Magnitude | on a plane beach a particle lays down a 6 mm layer on the way up and removes a 6 mm layer on the way back | Fig. 2 caption |
| Repose | a slab that over-steepens the bed is moved down the steepest gradient until no surface angle exceeds the limit | p. 969 |
| Smoothing | the occupied cell and its surroundings are smoothed by rearranging slabs to minimise local variation from a plane; on average a 5 x 5 area, each time the particle moves over a new cell | p. 969, Fig. 2 caption |
| Noise | slightly different initial trajectories, or the random order in which particles are moved | p. 969 |
| Results | cusps in 50 to 1000 cycles; f = 1.7 best fit (Fig. 3, S from about 1 to 7 m), 1 to 3 depending on algorithm; deltas seaward of bays, depressions seaward of horns; no cusps above about 10 degrees incidence on a 5 degree beach, nor below about 1.5 degrees slope for the Fig. 2 parameters | pp. 969-970 |
| Robustness | cusps still form without particle interactions, with other transport laws, with energy dissipation | p. 969 |

Two consequences:
- JGR00's default run is WF93's Fig. 2 run. sqrt(2 g tan(10 deg) x 1.8 m) = 2.495 m/s, which is JGR00's 2.48-2.50 m/s.
- Reading the 6 mm as the layer left in each cell along the track gives C = alpha v^2 with alpha = 0.006 / (2 g tan(10 deg) x 0.1 m) = 0.0173 s2/m. The other reading (6 mm in total) would be less than one 0.5 mm slab per cell over 18 cells, which a slab model could not represent, so I take the per-cell reading.

## 2. Rule-by-rule status

"As published" means I compared the lines with the paper and, where a number exists, ran it.

| Rule | Published | Code | Status |
|---|---|---|---|
| Cell size | 0.1 m square (JGR00 p. 21993; WF93 Fig. 2) | `dx: float = 0.1` (model.py:31) | as published |
| Launch line | seaward edge (WF93 p. 969); a starting line on the grid (JGR00) | `xp = np.zeros(n)` (model.py:143) | as published |
| Particle number | every third grid point (JGR00 p. 21993) | `self.n_particles = max(int(round(p.ny / p.particle_spacing)), 1)` (model.py:126), `particle_spacing = 3` | as published |
| Launch positions | at every third grid point; start position randomly assigned each cycle, constant spacing optional (JGR00 p. 21992) | default `yp = self.rng.random(n) * Ly` (model.py:142): independent uniform positions, not on grid points; `launch="comb"` gives even spacing with a random offset (model.py:140) | implemented differently (paper ambiguous); finding F5 |
| Launch velocities | cross-shore 2.48-2.50 m/s, alongshore within +/-0.1 m/s (JGR00) | `up = p.u0 * (1.0 - p.u_rand * self.rng.random(n))`, `vp = p.v_mean + p.v_rand * (2.0 * self.rng.random(n) - 1.0)` (model.py:144-145), u0 = 2.5, u_rand = 0.008, v_rand = 0.1 | as published |
| Motion, swash zone | x_t = x + u dt - 0.5 g sin(beta_x) dt^2, sin from centred differences (JGR00 eqs 3-5) | `ddx = h[i + 1, j] - h[i - 1, j]`; `ax = g * ddx / np.sqrt(ddx * ddx + four_dx2)`; `x2 = xn + u * t_left - 0.5 * ax * t_left * t_left` (core.py:268-272), same in y | as published. Measured run-up 1.834 m against u0^2/(2 g sin beta) = 1.8345 m |
| Velocity update | not printed | `u -= ax * t_left` (core.py:304) | reasonable inference |
| Strip motion | constant velocity, trajectory kept (JGR00 p. 21992; WF93) | `xn = x + u * t_left` (core.py:249); exit velocity kept after the crossing | as published |
| Strip edge | a specified bed elevation (WF93) | fixed distance `x_swash` | implemented differently; F4 |
| Capacity | proportional to v^2; flux v^3 (WF93; JGR00 exponent a = 3) | `cap = cs * sp2 if expo == 3.0 else cs * sp2 ** pw` (core.py:435) | as published for a = 3 |
| General exponent | flux difference alpha (v_(i+1)^a - v_i^a) (JGR00 eq. 6) | capacity cs v^(a-1), cs = alpha a/(a-1) (model.py:90) | equivalent for small steps; a = 1 is special-cased to zero; F7 |
| Strip capacity | linear in bed elevation, maximum at the swash base (WF93 p. 969; thesis, second hand) | default `cap = cref[p] * xn / x_sw` (core.py:445): linear in distance, i.e. in the elevation of the initial plane only | implemented differently; F4 |
| Where the change is applied | the cell the particle occupies (WF93) | one step downstream in the swash zone: `xe += lag * u` (core.py:334), `lag_steps = 1` | implemented differently; F1 |
| Footprint | usually 5 x 5 (both papers) | `footprint_R: int = 2` | as published |
| Plane-fit smoothing | minimise departures from the best-fit plane (both); once per new cell (WF93) | re-grade to the plane at every step: `dz[k] = a - theta * res[k]` (core.py:109), called under `if amount != 0.0:` (core.py:448) | form consistent with WF93's wording; cadence differs; F2 |
| Angle of repose | 30 degrees between adjacent grid points (JGR00); until no angle exceeds it (WF93) | `repose_deg = 30.0`; local sweep, `for sweep in range(8):` (core.py:154), only around the exchange cell (core.py:453) | parameter as published; not enforced everywhere, and inert; F3 |
| Alongshore boundary | periodic for particles and sediment | wrap in `move_particle`, `footprint_change`, `repose_sweep`, `swash_cycle` | as published; total volume conserved to 1e-9 |
| Feedback each step | bed changes at once and affects later particles (JGR00 p. 21992) | bed updated inside `for p in range(n):` (core.py:404) | as published |
| Update order | random order named as a noise source (WF93) | fixed index order | missing; no material effect (section 6) |
| Cycles independent | yes (both) | new particles each `step_cycle`, `load = np.zeros(xp.size)` (model.py:166); cycle ends when all have left | as published. No particle was cut off in 8 default runs of 2000 cycles (longest cycle 202 steps; 117 on a plane beach) |
| Pressure-like force | concentration force (WF93); sign-flip surrogate, off by default (JGR00 p. 21994) | none | missing; section 6 |
| Slabs | 0.5 mm slabs (WF93) | continuous bed | missing; section 6 |

## 3. Defaults in `Params`

| Parameter | Default | Published | Comment |
|---|---|---|---|
| nx, ny | 65, 450 | 45 x 6.5 m is the 8 degree Fig. 1 run; the 10 degree runs are about 30 x 6 m | hybrid: Fig. 1 domain with the section 4 slope. No published run has it. The experiments use presets, so no result depends on it. Minor |
| slope_deg | 10 | 10 (sections 4-5), 8 (Fig. 1) | fine |
| x_swash | 3.0 | swash zone from 3 to 6 m for the Fig. 5 run | fine |
| u0, u_rand, v_rand | 2.5, 0.008, 0.1 | 2.48-2.50, +/-0.1 | fine |
| particle_spacing | 3 | 3 | fine |
| launch | "random" | see table above | F5 |
| alpha | 0.013 | not stated; 0.007-0.02 tested | see section 4 |
| exponent, footprint_R, repose_deg | 3, 2, 30 | 3, 5 x 5, 30 | fine |
| surf_mode | 0 | elevation-proportional | F4 |
| smoothing, theta, lag_steps, dt | relax, 1, 1, dx/u0 | not in JGR00 | F1, F2 |

Preset `FIG1` (experiments/presets.py) keeps u0 = 2.5 m/s on 8 degrees, which gives S = 2.29 m, not the stated 2.4 m. The paper's own numbers do not agree with each other here: 2.49 m/s gives 2.27 m (sin form) or 2.25 m (tan form); 2.4 m needs 2.56-2.57 m/s. The preset's cross-shore size is 8.0 m against the stated 6.5 m.

## 4. `Params.cs`: units and magnitude

- Dimensions. alpha in s2/m times v^3 gives m2/s, a volume flux per unit width. Multiplying a flux difference by the cell-crossing time dx/v and dividing by dx gives a length. So dh = alpha d(v^3)/v = 1.5 alpha d(v^2), and cs = 1.5 alpha has units s2/m, so cs v^2 is a thickness. The docstring is correct for a = 3. For other exponents alpha changes units, which the paper allows (it calls alpha a dimensional coefficient).
- What the number means. The change is a summed thickness: it is the thickness the cell under the particle would gain if nothing were spread. After spreading over 25 cells each cell gets 1/25 of it.
- Check against the paper's hint (alpha above 0.02 gives changes of the order of the bed step in one time step). On the frozen 10 degree plane (`check_kinematics_deposit.py`):

| alpha (s2/m) | cs | change per cell crossed (mm) | fraction of the 17.6 mm cell-to-cell step |
|---|---|---|---|
| 0.007 | 0.0105 | 3.58 | 0.20 |
| 0.010 | 0.0150 | 5.11 | 0.29 |
| 0.013 (default) | 0.0195 | 6.64 | 0.38 |
| 0.020 | 0.0300 | 10.22 | 0.58 |

  At launch speed one step is one cell, so alpha = 0.02 gives 0.58 of the elevation step in a single step. That fits the paper's wording (changes of the order of the slope step).
- Check against WF93. WF93's 6 mm layer corresponds to a capacity coefficient of 0.0173 s2/m. The default cs is 0.0195 s2/m, 12% higher (a 6.64 mm layer against 6 mm).
- Remaining ambiguity. WF93 writes the capacity itself as alpha v^2. If JGR00's alpha were that coefficient (cs = alpha, not 1.5 alpha), the paper's 0.007-0.02 would be 2.4-6.9 mm per cell and alpha = 0.02 would be 0.39 of the step, which also fits the hint. The alpha axis of Fig. 2 can therefore be compared only to within a factor of 1.5.

## 5. Findings

Severity: critical = a published rule is violated in a way that changes results; major = likely to change a published figure; minor = small or cosmetic; note = documented limitation.

### F1 (major). The bed change is applied one step downstream; WF93 says the occupied cell, and the plane beach is no longer neutral

- Where: `core.exchange_cell` (core.py:326-335), `Params.lag_steps = 1.0`.
- Published: WF93 p. 969 puts the exchange in the occupied cell, and the Fig. 2 caption says the up-rush deposit and back-wash erosion on a plane beach are equal. JGR00 only says that the change is spread over an area surrounding the place of interest.
- Measured, one cycle on the initial plane, mean of 8 seeds (`check_plane_neutrality.py`):

| Rule | Swash-zone net per cycle (cm2 per m) | Largest row change, as a share of the 2.21 mm gross deposit |
|---|---|---|
| default, lag_steps = 1 | +2.00 | 0.52 |
| lag_steps = 0 (occupied cell) | +0.08 | 0.27 |
| deposit_at_mid = True | -0.10 | 0.12 |

- `tests/test_model.py::test_plane_beach_is_nearly_neutral` sets `deposit_at_mid=True` (line 57). With the default rule the same assertion gives 0.148-0.157 against a limit of 0.15: it fails for the test's own seed (0.155) and for 3 of 5 seeds.
- The accretion comes from the offset, not from the cusps. Swash-zone net volume change, m2 per m (Fig. 5 preset, 3 seeds; digitised Fig. 5 is about +0.040 at 100 cycles):

| Run | cycle 100 | 200 | 400 | 800 | 1200 |
|---|---|---|---|---|---|
| default, 7 x 7 footprint (no cusps form) | +0.029 | +0.060 | +0.117 | +0.214 | +0.302 |
| default (cusps form) | +0.016 to +0.018 | +0.006 to +0.011 | -0.004 to -0.015 | -0.035 to -0.101 | -0.061 to -0.110 |
| lag_steps = 0 | -0.006 | -0.026 to -0.034 | -0.058 to -0.104 | -0.168 to -0.192 | -0.216 to -0.332 |
| deposit_at_mid | -0.009 | -0.029 to -0.038 | -0.073 to -0.109 | -0.173 to -0.253 | -0.213 to -0.250 |

- Fig. 9 preset, 6 seeds, default rules (`check_longterm_profile.py`): +0.019 (cycle 100), +0.016 (200), -0.003 (400), -0.030 (800), -0.072 (1500), -0.093 (2000). At 2000 cycles the mean bed is 2 to 4.9 cm lower across the swash zone and 16 cm higher at the seaward edge of the grid.
- JGR00 p. 21995 says the Fig. 5 result is confirmed by runs with more cycles. The code contradicts that after about 300 cycles.
- The 100-cycle profile matches Fig. 5 only in part (`variants.py fig5`, 3 seeds): peak accretion 3.6 cm at 4.65 m (published 2.9 cm at 4.5-4.8 m) is good; but the lower 0.7 m of the swash zone erodes (-2.8 cm at 3.05 m where the figure has -1.1; -1.1 cm at 3.45 m where it has +1.3), the zero crossing is at 3.7 m, not 3.15-3.2 m, and the seaward 1.6 m of the strip gains 0.2-0.7 cm where the figure shows 0 to -1.9. Root-mean-square misfit 1.5 cm on a 3 cm signal.
- The offset also sets the spacing. Horns in 29.2 m at 200 cycles (3 seeds): 7, 7, 7 at lag 0; 8, 7, 8 at 0.5; 9, 8, 8 at 1; 9, 9, 10 at 1.5 (results/repro/sensitivity.json, re-run here for 0, 0.5, 1). That is a spacing/excursion ratio of 2.28, 2.08, 1.91, 1.71.
- Description: the header of model.py says one step downstream "of the particle". The change belongs to the speed difference across the step, whose centre is the mid-point, so the effective offset is 1.5 steps (0.15 m at launch speed).
- Why major and not critical: JGR00, the stated build target, does not say where the change goes, and the occupied-cell rule matches JGR00's figures less well (7 horns at 200 cycles instead of 8, no accretion at all). Against WF93 alone it would be critical.
- Suggested fix: keep `lag_steps` as a declared calibration parameter, say plainly in the report that swash-zone accretion is imposed by it and reverses after about 300 cycles, test neutrality with the default rule, and show `lag_steps = 0` as the WF93-literal variant.

### F2 (major). The plane re-grade is done every time step; WF93 ties it to entering a new cell, and this is the only reason the time step matters

- Where: `core.swash_cycle`, core.py:448-451 (`if amount != 0.0:` then `footprint_change` with theta = 1).
- Published: WF93 Fig. 2 caption (the 5 x 5 area is smoothed whenever the particle moves over a new cell).
- Measured (`alt_cycle.py`; a copy of the kernel with one switch, bit-identical to the package when the switch is off; lag time held at 0.04 s; 3 seeds):

| Time step (s) | Package: cycles to relief 0.15 Hs | relief at 200 cycles (m) | re-grades per particle per cycle | New-cell rule: cycles to relief 0.15 Hs | relief at 200 cycles (m) |
|---|---|---|---|---|---|
| 0.04 | 50, 40, 45 | 0.184 | 106 | 45, 35, 40 | 0.195 |
| 0.02 | 70, 70, 60 | 0.133 | 214 | 50, 35, 40 | 0.178 |
| 0.01 | 100, 105, 80 | 0.074 | 408 | 50, 35, 45 | 0.185 |

  Hs is the swash height u0^2/2g = 0.32 m. Horn counts are the same within one under the new-cell rule.
- With the rule read literally as "one time step downstream" (dt = 0.02 s, lag_steps = 1), the swash-zone gain at 100 cycles halves (+0.0098 against +0.0196 m2/m), so the unpublished choices (1) and (3) are not independent.
- At the default step the two rules give nearly the same run (45 against 40 cycles), so no figure changes today. The issue is that the step is acting as a hidden smoothing strength, and that the published rule removes the dependence.
- The new-cell rule also lowers the smallest excursion that forms cusps (see F6): at S = 1.4 m relief reaches 0.28 m by 800 cycles, where the package rule decays to 0.009 m.
- Suggested fix: re-grade only when the exchange cell changes (spread the change evenly otherwise). Unpublished choice (1) then stops being a calibration.

### F3 (major). The angle of repose has no effect on rate or spacing, and is exceeded at bay heads

- Where: `core.repose_sweep` (core.py:137-195) and its call at core.py:453.
- Published: JGR00 p. 21994 says the angle changes the shape and the rate, and that the repose smoothing slows the feedback. Thesis Fig. 5.7 (second hand): about 150, 200, 250, 300 cycles at 35, 30, 25, 20 degrees.
- Measured (`variants.py repose`, 3 seeds, default smoothing): for 20, 25, 30, 35 degrees and with the rule switched off, cycles to relief 0.15 Hs are 50, 40, 45 in every case; cycles to 0.30 Hs are 90, 100, 80 in every case; horns at 200 cycles 9, 8, 8 in every case; relief at 200 cycles 0.180-0.184 m. With 30 degrees and with the rule off the beds are bit-identical until cycle 84.
- Cause: re-grading every visited patch to a plane keeps slopes far from the limit wherever particles go.
- Enforcement (`check_repose2.py`, 6 seeds, 800 cycles, default rules): 190 to 553 cycles end with at least one adjacent pair steeper than 30 degrees; the steepest step is 11.2 cm in 0.1 m (48 degrees). They are scarps at bay heads, at x = 4.0-4.9 m, landward of where particles go, so the local sweep never returns to them. Adding a full-grid pass after every cycle (`check_repose3.py`) makes 1,200 to 38,000 extra transfers per run and leaves horn counts and relief unchanged, so this part is cosmetic.
- For comparison, with `smoothing="plane"` the angle does act in the published direction (relief at 200 cycles 0.29, 0.36, 0.38, 0.44 m at 20, 25, 30, 35 degrees), but that mode leaves thousands of over-steep pairs and steps of 29 cm.
- Suggested fix: say in the report that the repose sensitivity of JGR00 cannot be reproduced with this smoothing; add an end-of-cycle full-grid check if the 30 degree limit is to be claimed.

### F4 (major). Strip capacity follows distance on the initial plane, not bed elevation; the elevation option runs away

- Where: core.py:444-445 (`surf_mode == 0`), `Params.surf_mode = 0`.
- Published: capacity linear in bed elevation with its maximum at the bottom of the swash zone, whose edge is a bed elevation (WF93 p. 969; thesis, second hand).
- The header of model.py lists three unpublished details. This is a fourth departure, and it is from a published rule.
- Measured (`variants.py literal_long`, 6 seeds, Fig. 9 preset):

| Cycle | Horns, default | Horns, surf_mode = 1 | Relief (m), default / mode 1 |
|---|---|---|---|
| 200 | 9, 8, 8, 8, 7, 8 | 9, 9, 9, 9, 9, 8 | 0.19 / 0.17 |
| 400 | 8, 7, 8, 7, 7, 8 | 9, 8, 9, 8, 9, 8 | 0.21 / 0.21 |
| 800 | 7, 7, 7, 7, 7, 8 | 7, 7, 8, 7, 7, 8 | 0.23 / 0.27 |
| 2000 | 7, 6, 6, 7, 6, 6 | 6, 3, 5, 4, 5, 4 | 0.28 / 0.60 |

  With mode 1 at 2000 cycles the swash zone has lost 0.76 m2/m (default 0.093), steps reach 43 cm, and particles stay on the beach for up to 1855 steps in a cycle (plane beach: 117). In one seed at 1500 cycles the bed is 56 cm higher at the seaward edge and 19 cm lower in the lower swash.
- Neither mode is WF93's rule, because the code keeps the edge at a fixed distance. I did not establish why mode 1 runs away; the sediment ends up at the seaward edge of the grid.
- Suggested fix: declare it as a departure; if time allows, implement the elevation-defined edge and test it.

### F5 (minor). Launch positions are fully random by default

- Where: `CuspModel._launch`, model.py:139-142.
- JGR00 can be read either way. With `launch="comb"` (6 seeds): cycles to relief 0.30 Hs are 90-120 (mean 111) against 75-100 (mean 85); horns at 200 cycles 9, 9, 8, 9, 10, 10 against 9, 8, 8, 8, 7, 8; the same by cycle 800 (7-8).
- It is not listed among the unpublished choices. Rate and early spacing shift by about the seed-to-seed scatter.

### F6 (major). No cusps below an excursion of about 1.4 m, and the spacing/excursion ratio is not constant

- Where: consequence of the re-grade smoothing (`footprint_change` mode 3 with theta = 1) at a fixed 0.5 m footprint.
- Published: WF93 Fig. 3 has simulated cusps from an excursion of about 1 m (spacing about 2 m) to about 7 m on one line, f = 1.7; thesis Fig. 5.3 (second hand) from about 1 to 8 m, spacing = 2.2 S, R2 = 0.99; JGR00 reports linearity over 2-8 m and says footprint size does not matter while it is much smaller than the wavelength.
- Measured (`variants.py scale`, 3 seeds, 10 degrees, 800 cycles): S = 1.0 and 1.2 m give relief 0.005 m and no pattern; S = 1.4 m reaches 0.05 m at cycle 100 and decays to 0.009 m; S = 1.6 m and above form cusps. A 7 x 7 footprint at S = 1.83 m gives no cusps (relief 0.003 m). The default (footprint 0.27 S) is therefore about 20% from the no-cusp limit (about 0.33 S).
- From the saved results/repro/thesis53.json: f at 200 cycles runs from 2.0 (S = 1.8-2.4 m) down to 1.33 (S = 8 m); at 1500 cycles from 3.0 (S = 2.4-3 m) down to 1.85 (S = 8 m). A line through the origin has R2 = 0.87 at 200 cycles and 0.75 at 1500 (S of 1.6 m and above); the free fits are spacing = 1.24 S + 1.6 m and 1.52 S + 2.9 m.
- I do not know that WF93's Fig. 3 used 0.1 m cells at its smallest excursion, so the small-S comparison is weaker for WF93 than for the thesis.

### F7 (minor). Exponent 1 moves no sediment by construction

- Where: `Params.cs`, model.py:90 (`... if a > 1.0 else 0.0`).
- The limit of the code's own conversion as a goes to 1 is alpha d(ln v), not zero. The thesis result that a = 1 gives no cusps is therefore reproduced by the special case (`test_transport_exponent_one_moves_no_sediment`), not by the dynamics. Just above 1 the formula is unusable (cs = 1.31 s2/m at a = 1.01, a capacity of 1.3 m of sediment).
- For a not equal to 3 with the default alpha the model blows up (relief 0.77 m at a = 4 and 2 x 10^5 m at a = 5 in results/repro/sensitivity.json). alpha has to be rescaled with a, as the experiment script does.

### F8 (minor). Topography-blind kernels do not give a flat beach

- JGR00 p. 21994 says constant or pyramidal redistribution inhibits cusp formation.
- Measured (`check_misc.py`, 3 seeds): relief at 100, 200, 400 cycles is 0.21, 0.44, 0.66 m (constant) and 0.23, 0.40, 0.63 m (pyramid), against 0.11, 0.18, 0.21 m for the default. The pattern is irregular (Q_p 0.05-0.06, 11-14 highs in 29.2 m), so the absence of regular cusps holds, but the bed is rougher than with plane-fit smoothing and relief is twice the swash height.

### F9 (minor). Q_p in `diagnostics.peakedness` is not dimensionless and depends on domain length

- It is 2 sum(k P^2) / (sum P)^2 with k in cycles per metre, without the wavenumber spacing that JGR00 eq. 7 implies.
- Measured: a white-noise line gives 20/ny (0.137, 0.069, 0.045, 0.022 for ny = 146, 292, 450, 900); a pure sinusoid gives 2/wavelength (0.55 for 3.65 m) whatever its amplitude. The match of the flat-beach value to the published 0.04-0.09 is a property of ny = 292 and dx = 0.1 m. Values are not comparable between the Fig. 1 (ny = 450) and Fig. 9 (ny = 292) presets.

### F10 (note). `research/canonical_spec.md` is out of date on WF93

Rows B4, B10, B11 and B14 ("unknown") and the statement that no parameter of the 1993 model is known can now be filled from section 1 above. Several inferred defaults are confirmed (launch at the seaward edge; no load carried between cycles). The header of model.py should name WF93 as the source for the smoothing wording.

## 6. Published features the code does not have

| Feature | Source | Plausibly matters for the published figures? |
|---|---|---|
| Pressure-gradient surrogate (alongshore velocity flips sign near another particle) | JGR00 p. 21994 | No figure uses it. The reported +10% in spacing cannot be tested |
| Concentration force between particles | WF93 p. 968 | WF93 says f depends on it and on smoothing (1 to 3) and that cusps form without it. It may explain part of the gap between WF93's f = 2.5 for this beach and the code's 1.9-2.3; not needed for JGR00 |
| Slab discreteness (0.5 mm; 6 mm = 12 slabs) | WF93 Fig. 2 | A noise source only. Unlikely to matter next to the random launch |
| Random update order | WF93 p. 969 | With random launch positions the fixed index order is already random in space. Measured drift of the dominant harmonic over 200 cycles (12 seeds): +0.04 m (random launch), -0.07 m (comb); negligible against a 3.65 m wavelength |
| Swash edge at a bed elevation | WF93 p. 969 | See F4 |
| Repose by steepest descent until satisfied | WF93 p. 969 | See F3; no effect on spacing or relief |
| Energy dissipation, straight-up / steepest-down variants | WF93 p. 969 | Robustness tests only |

Also noted, not a finding: the step that crosses the swash/strip boundary is not split for the sediment exchange (the last strip erosion on the way in is applied in the swash zone, the last swash erosion on the way out is merged with strip deposition). The effect is confined to one or two cells at the boundary.

## 7. Verdict on the three declared unpublished choices

1. **Time step = one cell per step at launch speed.** Reasonable, and consistent with WF93's cell-by-cell wording. But it is only a "choice" because the re-grade is done per step. With the published once-per-new-cell cadence the result does not depend on the step (F2). Unnecessary as a calibration.
2. **Re-grade of the 5 x 5 patch to its best-fit plane (theta = 1).** The form is supported by WF93's wording (rearranging existing sediment to minimise variation from a plane), better than the alternative that only places the new sediment. Its strength has side effects that the papers do not show: the angle of repose becomes inert (F3), cusps vanish for a 7 x 7 footprint or an excursion below about 1.4 m (F6), and its cadence should be per new cell (F2).
3. **Bed change one time step downstream in the swash zone.** Contradicts the one published statement on the point (WF93), breaks plane-beach neutrality, and reproduces Fig. 5 only for the first 200-300 cycles and only in the upper two thirds of the swash zone (F1). It is a calibration that sets both the cross-shore budget and the spacing, and should be reported as one.

## 8. Scripts and outputs (all in `review/fidelity/`)

| Script | What it checks | Output |
|---|---|---|
| `check_kinematics_deposit.py` | run-up, launch-speed formulas, bed change per cell, exponent limit | `out_kinematics_deposit.txt` |
| `variants.py <group>` (groups lag_dt, fig5, launch_surf, repose, scale, long, literal_long) | rule variants, 3-6 seeds each | `out_*.txt`, `out/*.json` |
| `check_plane_neutrality.py` | one cycle on a plane; swash-zone budget through time | `out_plane_neutrality.txt` |
| `check_longterm_profile.py` | mean profile change to 2000 cycles | `out_longterm_profile.txt` |
| `alt_cycle.py` | time-step dependence with and without the once-per-new-cell re-grade | `out_alt_cycle.txt` |
| `check_repose.py`, `check_repose2.py`, `check_repose3.py` | repose enforcement and effect | `out_repose*.txt` |
| `check_misc.py` | small excursions, blind kernels, alongshore drift | `out_misc.txt` |

Run each from the project folder with `python3 review/fidelity/<script>`; all use at most 6 processes. `python3 -m pytest tests -q` gives 12 passed.
