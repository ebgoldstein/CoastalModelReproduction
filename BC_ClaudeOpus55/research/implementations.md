# Independent descriptions and existing implementations of the Werner & Fink (1993) / Coco et al. (2000) cellular beach-cusp model

Research notes for the model builders. Compiled 2026-10-09. Topic: cross-checking the algorithm against (a) existing code, (b) secondary restatements, (c) published benchmark numbers.

## Read this first

1. **No public implementation of the Werner & Fink / Coco et al. particle model was found** on GitHub, Zenodo or MATLAB File Exchange (searches listed in section 1). The team's code will have nothing to diff against; the only cross-checks available are prose descriptions and published numbers.
2. **I could not open Werner & Fink (1993) itself** (Science paywall; CaltechAUTHORS record is metadata-only). Everything below about WF93 is second-hand and tagged as such. The closest thing to an independent primary description is Werner's own ONR final report (section 2.1).
3. **One fully specified, independent implementation of the particle kinematics exists in print**: Masselink & Pattiaratchi (1998) give the finite-difference update equations and the time step (0.05 s) for frictionless water particles on a cuspate surface. It has no sediment transport, but it is the only source that prints the velocity update. It uses tan(slope); Coco et al. (2000) use sin(slope). See section 3.1.
4. **The "ratio about 1.6-1.7" needs care.** 1.6/1.63 is a *field-data* regression (Coco et al. 1999). "f averages 1.7" is attributed to the *WF93 simulations* by one secondary source only. Coco's own model gives about 1.9-2.2. A process-based model (Dodd et al. 2008) gives 2.0-3.7. See section 4.1.
5. A teammate's file `research/coco2000.md` covers Coco et al. (2000), the Coco thesis, and Coco et al. (2003, 2004) item by item. I read the same four documents independently for this note; where I repeat them it is to cross-check, and section 5 lists the one or two places where my reading adds or differs.

Evidence tags used: **primary_read** (read in the paper itself), **secondary_read** (read in another source describing it), **memory_unverified** (not opened). Values marked *(my arithmetic)* are mine.

## Sources actually opened

| Tag | Source | URL opened | How read |
|---|---|---|---|
| [ONR93] | Winant, C.D. (Werner, B.T.), Final report for ONR N00014-91-J-1292, "Computer Simulation of Underwater Sediment Transport", DTIC ADA263605 (stamped April 1993) | https://archive.org/stream/DTIC_ADA263605/DTIC_ADA263605_djvu.txt (DTIC's own site was down for maintenance) | primary_read, full OCR text (about 9.5 k characters) |
| [ONR98] | Werner, B.T. (1998) Final report "Modeling nearshore processes as complex systems", ONR N00014-96-1-0078, DTIC ADA355851 | https://archive.org/stream/DTIC_ADA355851/DTIC_ADA355851_djvu.txt | primary_read, full OCR text |
| [MP98] | Masselink, G. & Pattiaratchi, C.B. (1998) Morphological evolution of beach cusps and associated swash circulation patterns. Marine Geology 146, 93-113 | https://www.vliz.be/imisdocs/publications/53449.pdf | primary_read, pp. 95-100 and 103-111 as page images |
| [D08] | Dodd, N., Stoker, A.M., Calvete, D. & Sriariyawat, A. (2008) On beach cusp formation. J. Fluid Mech. 597, 145-169 | https://upcommons.upc.edu/bitstreams/f021530d-ca34-46e1-8d3d-0006e605a53b/download (UPC open-access copy) | primary_read, pp. 145-156 and 159-163 as page images |
| [S10] | Sriariyawat, A. (2010) Formation and evolution of beach cusps. PhD thesis, University of Nottingham | https://repository.nottingham.ac.uk/handle/123456789/48794 (text bundle 523643.pdf.txt, first 100 k characters) | primary_read of ch. 1 and ch. 2 sections 2.2-2.3 (thesis pp. 3, 16-22) |
| [JGR00] | Coco, Huntley & O'Hare (2000) JGR 105(C9), 21991-22002 | https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2000JC900095 (PDF text layer) | primary_read, all text pages (OCR text; equations partly garbled) |
| [THESIS] | Coco, G. (1999) PhD thesis, University of Plymouth, doi:10.24382/4505 | https://pearl.plymouth.ac.uk/bms-theses/417 (PDF text layer) | primary_read, thesis pp. 23, 63-68, 76-114 (OCR text) |
| [JGR03] | Coco, Burnet, Werner & Elgar (2003) JGR 108(C3), 3101 | https://www.whoi.edu/science/AOPE/dept/Publications/082.pdf | primary_read, pp. 1-10 as page images |
| [JGR04] | Coco, Burnet, Werner & Elgar (2004) JGR 109, C04011 | https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154 (HTML; equations viewed as images) | primary_read, sections 2-5 |
| [P08] | Pruszak, Z., Rozynski, G. & Szmytkiewicz, P. (2008) Megascale rhythmic shoreline forms on a beach with multiple bars. Oceanologia 50(2), 183-203 | https://old.iopan.pl/oceanologia/502prusz.pdf | primary_read, pp. 183-187 as page images |
| [AP26] | Al-Husban, Z. & Puleo, J.A. (2026) Influence of swash dynamics and wave spectral structure on beach cusp geometry. J. Mar. Sci. Eng. 14, 999 | https://mdpi-res.com/d_attachment/jmse/jmse-14-00999/article_deploy/jmse-14-00999.pdf | primary_read, pp. 1-4 only (abstract, introduction, start of methods) |
| [CW] | Coco, G. (2022) Beach Cusps. Coastal Wiki | https://www.coastalwiki.org/wiki/Beach_Cusps | primary_read via page summariser |
| [WIKI] | Wikipedia, "Swash" | https://en.wikipedia.org/wiki/Swash | primary_read via page summariser |
| [VG11] | van Gaalen et al. (2011) Geomorphology 129, 131-140 | https://digitalcommons.usf.edu/geo_facpub/916 | abstract only |
| [DALY21] | Daly et al. (2021) Geomorphology, doi:10.1016/j.geomorph.2021.107798 | https://archimer.ifremer.fr/doc/00744/85632/ | abstract only (PDF too large for the fetch tool; HAL copy blocked by bot protection) |
| [MG01] | Coco, Huntley & O'Hare (2001) Marine Geology 178, 1-9 | https://repository.geologyscience.ru/handle/123456789/27125?show=full | abstract only |
| [WF93-abs] | Werner & Fink (1993) Science 260, 968-971 | https://www.science.org/doi/10.1126/science.260.5110.968 and https://authors.library.caltech.edu/52554 | abstract and reference list only; full text paywalled |

Access notes. Wiley, PEARL, Nottingham and archive.org refused the plain fetch tool, so I read them in the in-app browser, extracting PDF text layers in page memory. Nothing was saved to disk by me (the fetch tool itself caches PDFs it retrieves). digital.csic.es put its PDF behind a bot-detection challenge and I did not pursue it; the same paper was readable at Wiley.

---

## 1. Open-source implementations: search record (negative result)

| Where | Query | Result | Evidence |
|---|---|---|---|
| GitHub REST API, repositories | `beach cusp`; `beach cusps` | total_count 0 for both | primary_read of API response |
| GitHub web search, repositories (name/description/topics) | `"beach cusp"`; `beach cusps` | 0 repositories | primary_read |
| GitHub web search, repositories incl. README | `"beach cusps" in:readme`; `"beach cusp" in:readme` | 2 repositories, neither a model: `tbguest/dissertation` (TeX source of T. Guest's Dalhousie thesis on a megatidal mixed sand-gravel beach) and `gioa/santa-cruz-skiff` (a fishing game) | primary_read |
| GitHub web search, repositories incl. README | `"Werner and Fink" in:readme` | 0 | primary_read |
| GitHub web search | `cusp swash in:readme,description,name` | 10 hits, none relevant (word lists, games) apart from `tbguest/dissertation` again | primary_read |
| GitHub commits / issues / wikis | `"beach cusp"` | 5 commits (all game or graphics shorelines), 4 issues (none relevant), 1 wiki (Coastal Imaging Research Network Argus site list) | primary_read |
| Zenodo API, software records | `beach cusp` | 19 records visible, none a cusp model (hits are "cusp" bifurcations, ionospheric cusps, XBeach storm-erosion workflows, a beach-ridge model) | primary_read; the response was truncated, so not exhaustive |
| MATLAB File Exchange | `beach cusp` | 28 results, none about beach cusps | primary_read |
| CSDMS model repository | `"beach cusp"` | **could not check directly**: csdms.colorado.edu refused the connection from both tools. A web-search snippet shows only CSDMS *reference* entries (Daly et al. 2021, XBeach), not a model entry | search snippet only |
| GitLab, Bitbucket, Code Ocean, course repositories | - | **not searched** (no anonymous search endpoint reached) | - |

Conclusion: I found no downloadable code for the WF93 or Coco et al. particle model. This is a search result, not proof of absence.

### 1.1 Implementations known from the literature (none public)

| Implementation | Language / status | What it contains | Evidence |
|---|---|---|---|
| Werner & Fink original (about 1991-1993) | unknown; listed in [ONR93] as "A computer simulation model of beach cusp formation, in preparation" | water particles + sediment + morphology | [ONR93] primary_read |
| Coco, Huntley & O'Hare | Fortran 77 | re-implementation "on the basis of" WF93 | [THESIS p. 84] primary_read |
| Coco, Burnet, Werner & Elgar field version | "modifications of an existing numerical model (Coco et al. [2000] after Werner and Fink [1993])" | 0.5 m cells, measured morphology and swash forcing; 2004 adds diffusion and infiltration | [JGR03 p. 6], [JGR04 sec. 3] primary_read |
| Masselink & Pattiaratchi (1998) "water particle model" | unknown | **kinematics only** on a fixed idealised cusp surface; no sediment, no bed update | [MP98 pp. 97-100] primary_read |
| Jin, Yan-Fei (2007) "Simulating Beach Cusps with Cellular Automata", journal *Complex Systems and Complexity Science* | unknown | **not opened**: Semantic Scholar metadata only, no abstract, no DOI | metadata only |
| Wu, Chun-Liang (2009) "Numerical simulation of the beach cusp topography based on the self-organized theory" | unknown | **not opened**: title/author/year from a Semantic Scholar search listing only | metadata only |

### 1.2 Related open-source models that are *not* the cellular model

- **XBeach (non-hydrostatic)**, open source. Used for cusp formation by Daly et al. (2021) and Al-Husban & Puleo (2026). Daly et al. varied "median sediment size and sediment composition" and report that coarse sediment generally sits on cusp horns above the waterline, with the distribution elsewhere depending on cross-shore position and tide level; cusps are suppressed when sediment is too fine for the wave conditions. [DALY21 abstract, secondary_read level: abstract only] This is the only *multi-fraction cusp simulation* I came across; it is process-based, not cellular.
- **Dodd et al. (2008) OTT-2D-type solver** (nonlinear shallow water + Exner + Darcy infiltration). Not found as public code. It deliberately adopts the same cubic flux law as Coco et al. (section 2.3).

---

## 2. Secondary restatements of the algorithm

### 2.1 Werner's own summary of the original model [ONR93, primary_read of the report; it predates the Science paper]

What the report states (paraphrased; report stamped April 1993, i.e. between acceptance and publication of WF93):

- **Water particles**: "cubical" water particles move over the sand bed in the manner of a puck on a curved ice surface, i.e. frictionless sliding on the bed.
- **Sediment**: particles pick up, transport and deposit sediment "according to a specified function of velocity". The function is not given.
- **Swash cycle**: one cycle = a *row* of particles representing the swash front is propelled up the beach, then moves freely up and back down the sand surface under gravity.
- **Noise options actually implemented**: (i) random variations in the initial speed and direction of particles; (ii) cycle-to-cycle variations in mean initial speed; (iii) **small random changes in the direction of particle motion throughout the swash cycle**; (iv) a mean obliquity of the swash front.
- **Edge-wave test**: a standing subharmonic edge wave is imitated by a periodic alongshore variation of initial particle velocity.
- **How cusps start**: bays begin as cross-shore channels that attract seaward-moving particles, accelerating erosion and deepening/widening the channel.
- **Coarsening**: spacing between incipient cusps grows by *mergers between bays* through erosion of the horn between them.
- **Saturation (negative feedback)**: horn erosion continues until the curvature of the cusp surface matches the particle trajectory so that particle speed, and therefore carrying capacity, stays constant.
- **Seaward signature**: deflection of incoming particles from horns to bays gives erosion offshore opposite horns and deposition offshore opposite bays ("cuspate morphology is inverted offshore").
- **Scaling**: spacing "highly correlated with swash excursion", as in the Dean & Maurmeyer kinematic model. No coefficient is given.
- **Edge-wave outcome**: a subharmonic alongshore variation gives regular cusps at half its wavelength, but in some cases those evolve to the swash-excursion spacing.
- **When cusps fail**: order-one variations in swash excursion; weak coupling between bed slope and particle paths (low beach slope, or a random response of flow to slope); a swash front at a significant angle to shore-normal (angle said to depend on swash excursion).
- **Timing shown**: the report's figure shows development from a plane beach after 50, 90 and 130 swash cycles.

Not stated in [ONR93]: grid size, time step, any equation, any parameter value, smoothing rule, boundary conditions, water depth or pressure-gradient term.

[ONR98] adds nothing on the algorithm. It lists "Models for beach cusp formation based on self-organization" (Werner, in preparation for JGR) and Burnet's 1998 Duke thesis; I found neither.

### 2.2 Coco's description of WF93 [THESIS pp. 78-79, primary_read of the thesis; secondary for WF93]

- Flow is "cubical water particles" moving under **gravitational forces and pressure gradients**.
- The beach is made of **slabs of sediment** deposited or eroded by particle motion according to the beach slope.
- Initial alongshore variability comes from different initial particle trajectories **or the random order in which the algorithm moves water particles**.
- Deposition occurs preferentially on run-up over highs; erosion on lows during run-out.
- No interaction between the run-out of one cycle and the run-up of the next.
- Equilibrium spacing is proportional to swash excursion through a model parameter varying from **1 to 3**.
- Formation time in WF93 quoted as **6 min to 3 h for 10 s waves**, depending on parameters [THESIS p. 99; JGR00 p. 21996]. That is 36 to 1080 swash cycles *(my arithmetic)*.

### 2.3 Dodd et al. (2008) [D08 p. 146, primary_read]

Their one-paragraph restatement of "Werner & Fink 1993; Coco et al. 2000, 2003":

- Flow = discrete volumes (particles), each with a velocity and a sediment **carrying capacity related to velocity**.
- Particle motion from "ballistic theory on a slope".
- Sediment flux is a **cubic** function of local particle velocity.
- Particles **deposit as they decelerate, erode as they accelerate**.
- Individual changes in cell bed level are then smoothed "so as to distribute them to cells without water", the principle being to minimise local departure from a plane (they cite Coco et al. 2000 for this).
- Prediction: lambda_c = f S_e, with S_e the *horizontal* swash excursion (distance between run-up and run-down limits) and f "in the range 1-3 (Werner & Fink 1993)"; "Coco et al. (1999) found the average value of f to be 1.63".
- They call the approach "somewhat ad hoc" and "based on limited physics".

Cross-checks that their own set-up provides [D08 pp. 148-150, primary_read]:

- They chose q = A (u|u|^2, v|u|^2) partly "to retain consistency with Coco et al. (2000), who used the same relation", with A = 0.004 s^2/m, plus a downslope term q* = q - |q| grad(b)/tan(phi), phi = 32 degrees.
- They state their beach slope tan(beta) = 0.14 "is the same as that used by Coco et al. (2000)". tan(8 deg) = 0.1405 *(my arithmetic)*, which matches the 8 degree showcase run of [JGR00], not the 10 degree runs.
- Periodic lateral boundaries; an alongshore domain of at least 6 cusp wavelengths was used, and 4 was found sufficient not to suppress natural wavelengths.

### 2.4 Sriariyawat (2010) [S10 p. 20, primary_read]

- Swash front = water particles with an associated velocity and sediment carrying capacity; motion by ballistic theory on a slope; flux proportional to the cube of particle velocity; deposit when decelerating, erode when accelerating.
- A smoothing function avoids unrealistic deposits at individual cells; beach slope is limited to the angle of repose.
- Feedback acts every time step: each particle move changes the bed, which can at once affect particle motion (credited to Coco et al. 2000).
- f "in the range of 1-3 (Werner and Fink, 1993)"; "Masselink (1999) and Coco et al. (2000) found the value of f to be 1.57 and 1.63 respectively".
- Swash excursion defined as the horizontal distance between highest and lowest swash-front positions [S10 p. 18].

Note the attribution conflict: [D08] credits 1.63 to Coco et al. (1999), [S10] to Coco et al. (2000). The 1999 attribution is the right one: [JGR00] itself only says "a factor around 1.6" and cites the 1999 data paper.

### 2.5 Masselink & Pattiaratchi (1998) [MP98 p. 97, primary_read]

- WF93 "used computer simulations to demonstrate that the cusp spacing lambda is scaled by the swash excursion length S: lambda = f S, where **f averages 1.7 for the simulated cusps, but ranges between 1 and 3** depending on the details of the computer algorithm".
- Positive feedback enhances existing irregularities; negative feedback inhibits change on well-developed cusps; horn-divergent flow is characteristic.
- Takeda & Sunamura (1983) field and laboratory data give a wavelength/swash-length ratio of 1.5.

This is the only source I read that attaches the number 1.7 to the WF93 *simulations*.

### 2.6 Later statements by the Coco/Werner group [JGR03 pp. 2, 6-7; JGR04 sec. 3, primary_read]

- Particles are **frictionless, sediment-carrying, confined to the beach surface**; trajectories set by initial velocity, morphology and gravity. [JGR03 par. 24]
- "The carrying capacity of water particles is proportional to the square of their velocity, corresponding to a cubic dependence of sediment flux on the flow velocity." [JGR03 par. 28]
- Q(x,y,t) = alpha u^3(x,y,t), **alpha = 0.008 s^2/m**, attributed to "Coco et al., 2000, 2003". [JGR04 eq. 1, equation viewed as image]
- Local smoothing "at the position of water particles and the surrounding five cell by five cell area (corresponding to 2.5 x 2.5 m) to minimize local variation from a plane". [JGR04 par. 11]
- Grid 0.5 x 0.5 m; measured morphology **mirrored twice with periodic boundaries**; results from cusps at the lateral boundary are discarded because mirrored boundaries affect the flow. [JGR03 par. 25, 29]
- Launch speed v0 = sqrt(2 g dh) from the measured vertical swash excursion dh; launch angle from the alongshore lag of the bore; swash amplitude independent of alongshore position because particles are "energy-conserving, kinematical". [JGR03 par. 26-27]
- A scaling argument gives a linear spacing/excursion relation **if** flux varies as the cube of velocity. [JGR03 par. 7]
- Negative feedback stated as: bay curvature evolves until flow circulates at constant velocity, so flux gradients tend to zero. [JGR03 par. 7] This matches [ONR93].
- 2004 extensions: Q = alpha u^3 - gamma grad(h - h0) with gamma = 0.75 m^2/s and h0 the alongshore-averaged initial surface [eq. 2]; infiltration as particle removal with probability P = dt K / dh (dh = 0.10 m), the particle dropping its load; exfiltrated particles released with zero velocity and no sediment; V_s = K sin^2(beta)/n [eq. 3, viewed as image, so the sin-squared reading is confirmed].
- Sensitivity: no cusps for K >= 0.003 m/s (a steep ridge forms instead) or for gamma >= 5 m^2/s. [JGR04 par. 24]
- Known failure: model particles "rarely climbed over horns", unlike observed swash under oblique waves, attributed to the assumption that the water surface is parallel to the bed. [JGR04 par. 26]

### 2.7 Generic restatements (no algorithmic detail)

- [CW]: a "radical simplification" using a cellular approach; low areas attract and accelerate flow and erode; nonlinear transport makes lows diverge more sediment; feedback turns negative at a certain spacing-to-amplitude ratio; strong longshore flow removes cusps; spacing linear in swash excursion (no coefficient). primary_read.
- [WIKI]: lambda = f S with f about 1.5. primary_read of the Wikipedia page; no source given there for the value.
- [P08 p. 185]: "Werner & Fink (1993) proposed ... L_c = k l_S, where k can vary from 1.5 to 1.7". primary_read of [P08]. This contradicts the 1-3 range in section 2.2-2.5 and looks like the field coefficients being attributed to WF93.
- [AP26 p. 3]: original self-organization models parameterised swash "through simplified rules"; simulations over planar and non-planar planforms "seeded with random perturbations"; outcome depends on the perturbation field and number of swash cycles; infiltration was ignored. primary_read. (Note: "seeded with random perturbations" is loose. In [JGR00] the bed starts planar and the randomness is in the particle launch.)

---

## 3. What agrees and what does not, rule by rule

### 3.1 Equation of motion and which slope drives it

| Source | Stated rule | Evidence |
|---|---|---|
| [JGR00] eqs 1-5 | du/dt = -g dh/dx, dv/dt = -g dh/dy with h the **bed** elevation. Position update x_t = x_(t-dt) + u dt - 0.5 g **sin**(beta_x) dt^2, with sin(beta_x) = (h_(i+1) - h_(i-1)) / sqrt[(h_(i+1) - h_(i-1))^2 + 4 dx^2] (centred difference). Velocity update not printed. Time step not given. | primary_read (OCR of eq. 5 is garbled but recoverable; the teammate checked it against the page image) |
| [MP98] eqs 6-7, 12-15 | Same differential equations. x_t = x_(t-dt) + u_(t-dt) dt - 0.5 g **tan**(beta) dt^2; **u_t = u_(t-dt) - g tan(beta) dt**; same in y with the alongshore gradient tan(gamma). Gradients evaluated at the particle's previous position. **dt = 0.05 s.** Friction neglected. | primary_read (page image) |
| [JGR03] | Frictionless particles confined to the beach surface; gravity, morphology, initial velocity. | primary_read |
| [ONR93] | Frictionless sliding on the bed under gravity. | primary_read |
| [THESIS p. 78] on WF93 | Gravity **and pressure gradients**. | secondary_read |
| [WF93-abs] | "couples local flow acceleration and alongshore surface gradient" | primary_read of abstract only |
| [D08], [S10] | "ballistic theory on a slope" | primary_read of the restatement |

Points for the builders:

- **Consistent across all sources**: frictionless, gravity-driven particles on the bed; no interaction between successive cycles.
- **Disagreement 1 (small)**: sin vs tan of the local slope. With sin the swash length v0^2/(2 g sin beta) is the distance *along the slope*; with tan it is the horizontal distance. At 10 degrees the two differ by 1.5% *(my arithmetic)*. [MP98 p. 98] makes exactly this point. Either is defensible; for "identical to Coco et al. 2000" use the sin form.
- **Disagreement 2 (potentially important, unresolved)**: whether WF93 has a pressure-gradient / water-surface term. [THESIS] says yes; [ONR93], written by Werner, describes only gravity on the bed; the abstract's "alongshore surface gradient" does not say which surface. Coco's default has none, and his crude surrogate changed spacing by about +10% [JGR00 p. 21994]. [MP98 p. 103] and [JGR04 par. 26] both name the missing water-surface gradient as the main shortcoming of bed-slope-only particle models (it allows unrealistic crossing of bays and prevents horn overtopping). **Whoever reads WF93 should settle this.**
- **Useful consistency checks** *(my arithmetic unless noted)*: T_s = 2 u0/(g tan beta) and S = u0^2/(2 g tan beta) [MP98 eqs 10-11]. MP98 example: u0 = 5.5 m/s, tan beta = 0.1 gives T_s = 11 s and S = 15.4 m (their numbers; reproduced). Coco: 2.5 m/s on 10 degrees gives 1.83 m along slope (stated "about 1.8 m"); maximum swash period for 2.8 m/s is 3.29 s (stated "around 3.2 s", [THESIS p. 108]). For the 8 degree run the formula gives 2.27-2.29 m, not the stated 2.4 m; unexplained.

### 3.2 Particle launch

- Consistent: once per cycle a row of particles is launched up-beach with nearly shore-normal velocity; the randomness in launch is what seeds the instability in Coco's model. [ONR93; JGR00; THESIS]
- [JGR00] default: one particle every third grid point (0.3 m at 0.1 m cells); cross-shore speed uniform-random in 2.48-2.50 m/s; alongshore speed random within +/-0.1 m/s (about +/-2 degrees); alongshore start position random each cycle, or fixed spacing. primary_read.
- Extra noise in the *original* model not present in Coco's: small random changes of particle direction **during** the cycle, and cycle-to-cycle changes in mean speed [ONR93]; random **order** in which particles are moved [THESIS p. 79].
- Thresholds: Coco, cusps fail above about 50% randomness in cross-shore launch speed and still form at 20% [JGR00 p. 21994]; Werner, "order 1" variations in swash excursion suppress cusps [ONR93]. These agree in order of magnitude.
- Obliquity: Coco, developed cusps destroyed above about 6 degrees, none form above about 10 degrees [JGR00; THESIS p. 98]; Werner, a "significant angle", value not given [ONR93].
- Ambiguous everywhere: cross-shore position of the launch line; whether the default alongshore positions are a comb with a random offset or fully random; probability distribution of the random components.

### 3.3 Sediment law

- **Consistent across every source that gives one**: flux proportional to u^3, equivalently carrying capacity proportional to u^2 [JGR00 (default exponent 3); THESIS eqs 5.6-5.9; JGR03; JGR04 eq. 1; D08; S10]. [ONR93] says only "a specified function of velocity".
- Coefficient: alpha = 0.008 s^2/m at 0.5 m cells [JGR04]; the 0.1 m-cell runs explored 0.007-0.02 s^2/m with rate, not spacing, depending on it, and values above 0.02 unrealistic [JGR00 Fig. 2 and p. 21994]. Dodd's continuum model used A = 0.004 s^2/m [D08]. Same units and order of magnitude; the default for the published 0.1 m runs is **not stated anywhere I read**.
- Exponent sensitivity [THESIS p. 93, Fig. 5.5; JGR00 p. 21994]: spacing changes by less than a factor of 2 over exponents 2-5; **exponent 1 gives no cusps** (thesis only).
- For a gravity-only particle the capacity form reduces to bed change proportional to the elevation difference between consecutive cells along the path: delta C_s = c_s (v_i^2 - v_(i+1)^2) = 2 c_s g (h_(i+1) - h_i) [THESIS eqs 5.7-5.9, primary_read from OCR text]. So on the up-rush a particle deposits in proportion to the height it gains, and on the back-wash it erodes in proportion to the height it loses; on a plane beach the two cancel exactly.
- Seaward ("surf") strip: capacity taken as linearly proportional to elevation, maximum at the bottom of the swash zone, so the up-rush erodes and the back-wash deposits there [THESIS p. 86]. Not in [JGR00] beyond a remark. Both [ONR93] and [JGR00 p. 21998] report the same outcome: deposition seaward of bays, erosion seaward of horns.

### 3.4 Load relaxation

- **No source describes a relaxation length, time or fraction.** In Coco's model the bed change at each step equals the full change in capacity [THESIS p. 86]. [JGR04] has infiltrating particles "drop their sediment load", which implies a carried load equal to capacity at all times.
- Whether WF93 itself relaxes load toward capacity is **not stated in any secondary source I read**. Do not assume it; check WF93.

### 3.5 Smoothing / diffusion and slope limiting

- Consistent: the bed change is not applied to one cell but spread over a small neighbourhood (5 x 5 cells) by fitting a plane to surrounding elevations and distributing sediment to minimise departures from it [JGR00 p. 21993; JGR04 par. 11; D08 p. 146; S10 p. 20].
- Important sensitivity: smoothing kernels that ignore existing topography (constant or pyramidal) **prevent cusp formation** [JGR00 p. 21994; THESIS p. 94].
- Footprint must stay much smaller than the cusp wavelength (at most about 15%) [JGR00].
- [D08] adds "distribute them to cells without water". I did not find that phrase in [JGR00]; it may come from WF93 or be Dodd's gloss. Ambiguous.
- Angle of repose 30 degrees with a second redistribution step [JGR00]; values 20-35 degrees change rate and shape, not spacing [THESIS Fig. 5.7]. [ONR93] mentions neither smoothing nor an angle of repose.
- The exact weights are given nowhere.
- A *different* smoothing, linear diffusion of (h - h0) with gamma = 0.75 m^2/s, was added in 2004 for flow seaward of the swash front; it is an extension, not part of the 2000 model [JGR04].

### 3.6 Boundaries

- Alongshore periodic for particles and sediment [JGR00]; ghost strips as wide as the smoothing footprint [THESIS pp. 87-88]; the field version mirrors the measured bed twice and applies periodic boundaries [JGR03].
- Landward: none needed (particles reverse) [THESIS p. 88]. Seaward: not described.
- Domain must exceed both the alongshore particle excursion and the expected spacing [THESIS p. 88]. Dodd's independent experience: 4-6 wavelengths is enough [D08 p. 149].

### 3.7 Summary table

| Item | Consistently reported | Ambiguous or conflicting |
|---|---|---|
| Frictionless gravity-driven particles on the bed | yes (all) | pressure-gradient term in WF93 (section 3.1) |
| Slope term | - | sin [JGR00] vs tan [MP98]; 1-2% effect |
| Velocity update and time step | - | printed only in [MP98] (dt = 0.05 s); absent from [JGR00] |
| Flux proportional to u^3, capacity to u^2 | yes | default coefficient for 0.1 m runs; WF93's own function |
| Deposit on deceleration, erode on acceleration | yes | - |
| Load relaxation | none described | WF93 unknown |
| Plane-fit smoothing over about 5 x 5 cells | yes | weights; "cells without water" |
| Angle of repose | [JGR00], [S10] | redistribution rule; absent from [ONR93] |
| Periodic alongshore boundaries | yes | seaward boundary |
| Launch: row of particles, small random velocity scatter | yes | launch line position, comb vs random, distributions; in-cycle direction noise (WF93 only) |
| No cycle-to-cycle interaction | yes | - |
| Seaward strip rule | outcome agrees [ONR93; JGR00] | rule itself only in [THESIS] |
| Spacing proportional to swash excursion | yes | the coefficient (section 4.1) |

---

## 4. Benchmark numbers

### 4.1 Cusp spacing / swash excursion

| Value | What it is | Source and evidence |
|---|---|---|
| f between 1 and 3, depending on algorithm details | WF93 simulations | [THESIS p. 79], [MP98 p. 97], [D08 p. 146], [S10 p. 20]: all secondary_read for WF93, mutually consistent |
| f averages 1.7 | WF93 simulations | [MP98 p. 97] only; secondary_read |
| 1.5 to 1.7 | attributed to WF93 | [P08 p. 185]; secondary_read; probably a conflation with field values |
| about 1.5 | "self-organisation model" | [WIKI]; unsourced there |
| spacing = 2.2 x excursion, R^2 = 0.99 | Coco model, runs over a range of slopes and launch speeds | [THESIS Fig. 5.3, p. 91], primary_read (fit text in OCR layer) |
| about 2.0 (3.6 m at 1.8 m), about 1.9 (4.5 m at 2.4 m) | Coco model showcase runs after 200 cycles | [THESIS p. 91]; [JGR00 p. 21993]; ratio for the second is *my arithmetic* |
| 3.5 m then about 4 m at excursion 1.8 m (1.9 then 2.2) | Coco model long run, before and after reorganisation at 400-800 cycles | [JGR00 p. 21998], primary_read; ratios *my arithmetic* |
| 1.63 | **field and laboratory regression**, Coco et al. (1999) | [D08 p. 146], [S10 p. 20] secondary_read (the teammate's `coco2000.md`, which read the 1999 paper, adds R^2 = 0.83 and 51 points); thesis version of the plot reads y = 1.5953x, R^2 = 0.8128 [THESIS Fig. 4.12, primary_read] |
| "a factor around 1.6" | field | [JGR00 p. 21993], primary_read |
| 1.57 | field, Masselink (1999) | [S10 p. 20], secondary_read |
| 1.5 | field and laboratory, Takeda & Sunamura (1983) | [MP98 p. 97], secondary_read |
| lambda/S mostly 1 to 3, mode near 1.5-1.75 | Takeda & Sunamura data, histogram | [MP98 Fig. 11A and p. 109], secondary_read; mode *read off figure* |
| 1.9 and 3.2 | two California beaches, Dean & Maurmeyer (1980) | [MP98 p. 109], secondary_read |
| 1.5 | Dean & Maurmeyer analytical model with their mean site parameter | [THESIS p. 78], secondary_read |
| lambda = 2.8 + 0.54 L_max-swash (m) | Longuet-Higgins & Parkin (1962) empirical fit | [THESIS p. 78], secondary_read |
| factor of 3 scatter at fixed excursion | field | [JGR00 p. 21994], primary_read |
| f = 2.7 to 3.7 (permeable), 2.0 to 2.9 (impermeable) | Dodd et al. process-based model, T = 3-8 s, tan beta = 0.14 | [D08 Table 1], primary_read |
| about 2.5 (subharmonic) and 1.26 (synchronous) | what edge-wave theory implies for saturated swash | [THESIS p. 81], primary_read |

Reading: a faithful re-implementation of **Coco et al. (2000)** should give about 1.9-2.2, not 1.6. A value anywhere in 1-3 is within what WF93 is reported to have produced. Field data centre near 1.5-1.7 with scatter of a factor of about 3.

How it is measured, and why the definition matters:

- Model: excursion is the ballistic run-up set by launch speed and slope; spacing is read from bed contours and from the alongshore wavenumber spectrum of bed elevation on a grid line near mid-swash [JGR00 p. 21997].
- [D08]: horizontal distance between run-up and run-down limits.
- [MP98 p. 111]: maximum excursion, from the swash limit to where mean sea level meets the beach face; they warn that a significant or rms excursion gives smaller numbers, and suggest estimating S from about 100 swashes and lambda with a tape.
- [JGR03]: a swash cycle runs from a local minimum to the next minimum of the swash-height series, with rise greater than 1 standard deviation; v0 = sqrt(2 g dh).
- Field compilations use whatever each author reported (teammate's note, from Coco et al. 1999).

### 4.2 Time to formation

| Value | Source and evidence |
|---|---|
| WF93: 6 min to 3 h for 10 s waves (36-1080 cycles, *my arithmetic*) | [JGR00 p. 21996], [THESIS p. 99]; secondary_read |
| Werner's figure: cusps developing at 50, 90, 130 cycles | [ONR93], primary_read |
| Coco model: features visible at 10 cycles, horns/bays at 30, pronounced at 50, regular by 200 | [THESIS pp. 89-91]; [JGR00 p. 21998], primary_read |
| Coco model: same parameters, different seed: final 4 m spacing after about 400 vs more than 800 cycles | [JGR00 p. 21997], primary_read |
| Coco model: cycles to quasi-equilibrium scale with particle number, 1/alpha and angle of repose (about 15 to more than 400) | [JGR00 Fig. 2; THESIS Figs 5.4, 5.6, 5.7], primary_read |
| Coco model with 10 cycles of edge-wave-like template: final pattern fixed | [THESIS p. 112]; [MG01 abstract], primary_read / abstract |
| Dodd et al.: rhythmic pattern after 20 wave periods (permeable), horn-divergent flow after 80 periods (impermeable), T = 5 s | [D08 p. 150], primary_read |
| Field, Duck 1994: cusps began at high tide late 4 Sept; 0.25 m high, 35 m spacing by the morning of 5 Sept; after bulldozing at noon 17 Sept, 0.5 m high and 30 m spacing by that evening | [JGR03 par. 18], primary_read |
| Field, Myalup Beach: planar at 14:00, perceptible 20 m cusps by 16:00, formation stopped about 17:00 (rising tide, T > 10 s, narrow-banded swell) | [MP98 p. 106], primary_read |
| Field, Duck: cusps usually appear 2-4 days after a storm (Holland 1998) | [THESIS p. 65], secondary_read |
| Model caution: absolute growth rates should not be read from the model; the longer timescales correspond to hours | [JGR00 p. 21998], primary_read |

### 4.3 Relief and shape

| Value | Source and evidence |
|---|---|
| Coco model: **no cusp height or relief is reported** | [JGR00], [THESIS ch. 5], primary_read (agrees with teammate) |
| Prominence epsilon = (tan beta_horn - tan beta_bay)/(tan beta_horn + tan beta_bay); field range near 0 to 0.3 | [JGR00 eq. 9]; [MP98 eq. 5], primary_read |
| Idealised cusp surface h = x tan(beta) [1 + epsilon sin(2 pi y / lambda)] | [MP98 eq. 4]; [JGR00 eq. 8], primary_read |
| Edge-wave-based amplitude limits: H_c/(lambda tan beta) < 0.13, maximum 0.24 (Guza & Bowen 1981; Inman & Guza 1982) | [THESIS eq. 4.10, p. 77], secondary_read |
| Duck 1994: 0.25-0.5 m height at 22-35 m spacing, slope about 0.1, d50 about 0.45 mm; height = max minus min elevation along a line spanning two horns, parallel to the mean swash front, between the mean swash front and mean + 2 sd | [JGR03 par. 17-18, 23], primary_read |
| Duck: accretion/erosion between 3-4 h surveys up to about +0.5/-0.3 m; survey uncertainty 0.03-0.05 m | [JGR04 Figs 2-4 captions], primary_read |
| City Beach: tan beta_horn = 0.12, tan beta_emb = 0.09 (epsilon about 0.14, *my arithmetic*); horn swash excursion 10 m, embayment 15 m | [MP98 p. 95], primary_read |
| Cusp length = 2.2 x indentation length (Nolan et al. 1999) | [P08 eq. 1], secondary_read |

### 4.4 Flow and feedback diagnostics a re-implementation can test

- **Horn-divergent mean flow** once any relief exists [JGR00 p. 21995]; **accretion in the swash zone, erosion seaward** [JGR00 Fig. 5].
- **Mirror-image relief seaward**: deposition opposite bays, erosion opposite horns [ONR93; JGR00 p. 21998].
- **Coarsening by bay mergers**, then slow reorganisation; never a static equilibrium [ONR93; JGR00 sec. 5].
- **Divergence parameter** [MP98 eqs 16-22]: DP = (width of the zone whose up-rush crosses the bay centre line)/lambda. From 702 kinematic runs DP collapses onto epsilon (S/lambda)^2, with y/lambda about 16 epsilon (S/lambda)^2. Regimes: below 0.015 oscillatory flow and bay infilling; 0.015-0.15 horn-divergent flow and cusp maintenance (DP 0.5-0.95); above 0.15 horn overtopping, horn-convergent flow, horn erosion. Measured during accentuation: 0.034 rising to 0.051. Thresholds are described by the authors as tentative and tied to the maximum-excursion definition of S. primary_read. A particle model without a water-surface term should reproduce the DP curve; it is a clean unit test for the kinematics.
- **Bay-horn swash time lag** [JGR03 eqs 1-2]: dT/<T> is about H_bc/(2 H_s) for small relief, with H_bc the cusp height, H_s = v0^2/2g the vertical swash excursion and <T> the mean particle return time. Fitted slopes m [JGR03 Table 1]: field 0.26, 0.54, 0.25 and model 0.44, 0.41, 0.26 for experiments A, B, C. On the paper's Fig. 6 (dT/<T> against H_bc/H_s) the eq. 2 line has slope 0.5 and the data fall on or below it; the table caption writes the regressor as H_bc/2H_s, so whether theory corresponds to m = 0.5 or m = 1 is ambiguous in the paper; the figure supports 0.5. Both observed and modelled lags are smaller than the kinematic prediction, which the authors attribute to convex horn and concave bay profiles. Differential erosion peaks at dT/<T> of 0.10-0.15 and then falls. primary_read.
- **Pre-existing cusps**: destroyed if spacing differs from the self-organised one by more than a factor of 2 [JGR00 p. 22001].

### 4.5 Other spacing predictors quoted in the literature

- Edge waves: lambda = (g/pi) T^2 tan(beta) subharmonic; (g/2pi) T^2 tan(beta) synchronous [S10 eqs 2.3-2.4; WIKI], secondary_read.
- **Sunamura (2004)**: L_c = K phi T sqrt(g H), K = 1.35, phi = exp(-0.23 D^0.55), D in mm, T and H the shallow-water wave period and height; calibration data D = 0.2-14 mm, H = 0.3-1.88 m, T = 4-16 s, maximum L_c 66.6 m, most near 10 m [P08 eq. 2, p. 185]. **secondary_read only**: I could not open Sunamura (2004). This is the one predictor with an explicit grain-size term: spacing *decreases* as grain size increases at fixed waves (phi falls from 0.91 at 0.2 mm to 0.37 at 14 mm, *my arithmetic*).

---

## 5. Notes relative to the teammate's `coco2000.md`

I agree with that file on every point I checked independently (equations 1-5, 0.1 m cells, every third grid point, 2.48-2.50 m/s, +/-0.1 m/s, 8 and 10 degree runs, 5 x 5 plane-fit smoothing, 30 degree repose, periodic boundaries, 2.2 x regression, no time step, no relief). Additions from this note:

1. The velocity update and a time step **are** printed in an independent source: [MP98] eqs 12-15, dt = 0.05 s, with tan rather than sin.
2. Werner's own report [ONR93] describes gravity-only sliding and three noise sources, including in-cycle direction noise, and does not mention pressure gradients, while [THESIS] says WF93 used them.
3. "f averages 1.7" for WF93 comes from [MP98], not from any Coco paper.
4. Dodd et al. state they matched Coco's slope with tan beta = 0.14 (the 8 degree run) and Coco's cubic flux law.
5. My OCR text of thesis eq. 5.6 does not let me confirm the sign convention of the flux difference; the teammate read it from the page image, so defer to that. Thesis eqs 5.7-5.9 fix the physical sign anyway (deposit when climbing).

## 6. Grain size: what these sources say (brief; other team notes cover observations)

- The particle model has one unspecified sediment; none of the restatements adds a second fraction. [JGR00; D08; S10]
- Sorting is described as the most typical sedimentological feature of cusps: coarsest on horns, finest in bays, with exceptions and with horns more permeable than bays. [THESIS p. 65, secondary for the cited field studies]
- At Duck (d50 about 0.45 mm) horn-bay d50 differences were under one standard deviation in seven of nine samples. [JGR04 par. 8, primary_read]
- Melbourne Beach, Florida (fine sand): no significant correlation between grain size and horn/bay position; kurtosis changed as cusps evolved; a storm destroyed cusps and increased sorting. [VG11 abstract]
- Permeability route already tested in the particle model: raising hydraulic conductivity lowers cusp height and K >= 0.003 m/s stops cusps. [JGR04 par. 24, primary_read] Dodd et al. find the opposite sense for cusp *growth* in a process model: infiltration enhances horn deposition and cusps are accretional on permeable and erosional on impermeable beds. [D08 abstract and p. 162, primary_read] A two-fraction extension that links coarse content to permeability will inherit this disagreement.
- Sunamura's phi term (section 4.5) and Daly et al.'s XBeach result (section 1.2) are the two quantitative grain-size statements found here; both are second-hand in this note.

## 7. Could not find / could not open

- Werner & Fink (1993) full text.
- Any public source code for the model (section 1). CSDMS and GitLab not checked directly.
- Coco & Murray (2007) Geomorphology 91: ScienceDirect refused the request; no open copy found. Abstract-level only (search snippet).
- Werner (1999) Science 284 "Complexity in natural landform patterns": no open copy found.
- Sunamura (2004) Coastal Engineering 51: not opened; formula taken from [P08].
- Masselink & Puleo (2006) Continental Shelf Research 26: not opened.
- Brocchini & Baldock (2008) Reviews of Geophysics: Ifremer copy returned HTTP 403.
- Burnet (1998) Duke PhD thesis: no online copy found.
- Sherman et al. (1997) DTIC ADA634818 (gravel-beach test of edge-wave vs self-organization): DTIC down, not on archive.org.
- Werner's "Models for beach cusp formation based on self-organization" (listed as in preparation in 1998): apparently never published; not found.
- Jin (2007) and Wu (2009) Chinese-language re-implementations: metadata only.
- Coco et al. (2003) "Modelling beach cusp morphodynamics" (listed by Semantic Scholar): not located.
- van Gaalen et al. (2011) and Daly et al. (2021): abstracts only.
- A published cusp height or relief for the simulated cusps of either WF93 or Coco et al. (2000).
- The default sediment coefficient and time step of the published 0.1 m-cell runs.
