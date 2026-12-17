# Physics notes: minimal two-grain-size (coarse + fine) extension of a cellular swash-particle beach-cusp model

Compiled 2026-10-09. Scope: physically defensible, minimal ways to add a coarse and a fine sediment fraction to a
Werner & Fink (1993) / Coco et al. (2000) type model (ballistic water parcels + velocity-dependent carrying capacity),
plus prior models that did something similar.

## 0. How to read these notes

Evidence key used on every item:

- **[P]** primary_read: I opened the paper/report itself (full text unless marked "abstract only").
- **[S]** secondary_read: I opened another document (review, code, lecture notes, another paper) that states it.
- **[snip]** search-engine summary only; the page itself was NOT opened (blocked or not attempted). Treat as unverified.
- **[M]** memory_unverified: I believe it but opened no source.
- **[calc]** my own arithmetic from the cited formulas (script, not literature). Assumes rho = 1000 kg/m3, s = 2.65,
  nu = 1.0e-6 m2/s, g = 9.81 m/s2.
- **[infer]** my own reasoning/proposal, not a literature result.

Paywalls blocked the full text of: Masselink & Li (2001), Masselink & Hughes (1998), Hughes et al. (1997), Puleo & Holland
(2001), Raubenheimer et al. (2004), Horn (2002, 2006), Austin & Masselink (2006), Parker (1991), Hirano (1971),
Egiazaroff (1965), Murray & Thieler (2004) body, Coco et al. (2007), Reniers et al. (2013), McCall et al. (2014, 2015).
What is recorded for those is abstract-level or secondary, and is labelled so.

---

## 1. Facts about the baseline model that constrain the extension

These were read in passing; the baseline team should rely on their own notes for the full rule set.

| Item | Finding | Source / evidence |
|---|---|---|
| Parcel kinematics | Frictionless, sediment-carrying water particles confined to the beach surface; trajectories set by initial velocity, morphology and gravity. Initial speed v0 = sqrt(2 g dh) from vertical swash excursion dh. Field-initialised runs used a 0.5 m x 0.5 m grid. | Coco, Burnet, Werner & Elgar (2003) JGR 108(C3) 3101, sec. 6. https://www.whoi.edu/science/AOPE/dept/Publications/082.pdf **[P]** |
| Carrying capacity | Capacity of a water particle is proportional to the square of its velocity, "corresponding to a cubic dependence of sediment flux" on velocity. | Same, sec. 6 **[P]**; also Coco et al. (2004) para 11 **[P]** |
| Flux constant | alpha = 0.008 s2/m (attributed there to Coco et al. 2000, 2003). The flux equation itself is an image I could not capture; text implies q = alpha u^3. | Coco, Burnet, Werner & Elgar (2004) JGR 109, C04011, para 11. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154 **[P]** |
| Smoothing | Local smoothing at the particle position over the surrounding 5 x 5 cells (2.5 m x 2.5 m) "to minimize local variation from a plane". | Coco et al. (2004) para 11 **[P]** |
| How others summarise the model | Flow = discrete volumes with a velocity and a carrying capacity; ballistic motion on a slope; flux cubic in velocity; particles deposit when decelerating, erode when accelerating; bed changes smoothed. Predicts spacing lambda = f * S_e with f = 1-3 (W&F) and mean 1.63 (Coco et al. 1999). | Dodd, Stoker, Calvete & Sriariyawat (2008) JFM 597:145-169, p.146. https://upcommons.upc.edu/bitstreams/f021530d-ca34-46e1-8d3d-0006e605a53b/download **[P]** (their description = **[S]** for W&F/Coco 2000) |
| Beach slope used by Coco et al. (2000) | tan(beta) = 0.14 (stated by Dodd et al. as "the same as that used by Coco et al. (2000)"). | Dodd et al. (2008) p.149 **[S]** |

Consequences for a two-fraction extension **[infer]**:

1. Parcels have no water depth and no volume. Any process that needs depth (settling time h/ws, friction cf/h,
   infiltration K/h) needs an imposed representative swash depth h_s. Coco et al. (2004) used 0.10 m for exactly this.
2. Frictionless ballistic motion is energy-conserving, so at a given elevation uprush and backwash speeds are equal.
   Uprush/backwash competence asymmetry therefore does NOT exist in the baseline except through (a) lateral
   diversion of parcels from horns to bays (the cusp feedback itself), or (b) added water loss or friction.
3. The smoothing step moves sediment between cells; in a two-fraction model it must carry composition with it and
   conserve each fraction separately (see sec. 6).

---

## 2. Size-selective entrainment

### 2.1 Threshold of motion vs grain size (single size)

| Item | Formula / value | Source / evidence |
|---|---|---|
| Dimensionless grain size | D* = d [ (s-1) g / nu^2 ]^(1/3) | Open-source code citing Soulsby (1997): https://forge.uclouvain.be/asaintamand/cqc_styx_slim/-/raw/main/code/sediment_functions.py **[S]** |
| Critical Shields (Soulsby & Whitehouse 1997) | theta_cr = 0.30/(1 + 1.2 D*) + 0.055 [1 - exp(-0.020 D*)] | Same code **[S]**; XBeach manual states XBeach-G takes theta_cr "following Soulsby (1997)" https://xbeach.readthedocs.io/en/latest/xbeach_manual.html **[S]**. Soulsby's book not opened. |
| Shields definition | theta = tau / [ rho (s-1) g d ]; with quadratic drag tau = 0.5 rho f u^2 | Othman, Baldock & Callaghan (2014) Coastal Eng. 83:1-14, eq. 11 **[P]** https://research.utm.my/wp-content/uploads/sites/62/2017/12/Measurement-and-modelling-of-the-influence-of-grain-size-and-pressure-gradient-on-swash-uprush-sediment-transport.pdf |
| Grain roughness | z0 = d/12 (i.e. ks = 2.5 d), attributed to Soulsby (1997) | USGS OFR 2012-1234 App. 3 https://pubs.usgs.gov/of/2012/1234/appendix3.html **[S]**; "roughness equal to 2.5 d50" also used in Silva et al. (2012) ICCE **[P]** |

Computed values **[calc]** (Soulsby-Whitehouse):

| d (mm) | D* | theta_cr | tau_cr (Pa) |
|---|---|---|---|
| 0.3 | 7.6 | 0.037 | 0.18 |
| 0.5 | 12.6 | 0.031 | 0.25 |
| 1.0 | 25.3 | 0.031 | 0.51 |
| 2.0 | 50.6 | 0.040 | 1.29 |
| 5.0 | 126 | 0.053 | 4.26 |
| 10.0 | 253 | 0.056 | 9.0 |

Critical depth-averaged speed u_cr = sqrt(tau_cr / (rho c_f)) **[calc]**, with c_f either fixed at 0.01 or from the
log-law of sec. 5 (ks = 2.5 d, h = 0.05 m):

| d (mm) | u_cr, c_f = 0.01 (m/s) | u_cr, c_f(d, h=0.05 m) (m/s) |
|---|---|---|
| 0.3 | 0.13 | 0.22 |
| 2 | 0.36 | 0.43 |
| 5 | 0.65 | 0.63 |
| 10 | 0.95 | 0.75 |

So single-size thresholds are roughly 0.15-0.25 m/s for 0.3 mm sand and 0.35-0.95 m/s for 2-10 mm gravel. Against a
launch speed U0 = sqrt(2 g dh) = 2.4-4.8 m/s (dh = 0.3-1.15 m; the latter is the mean vertical swash excursion quoted
for Duck in Coco et al. 2004 **[P]**), the squared ratio Theta_k = (u_cr,k/U0)^2 is about 0.001-0.01 (fine) and
0.005-0.16 (coarse) **[calc]**.

### 2.2 Hiding / exposure in mixtures

| Item | Formula / value | Source / evidence |
|---|---|---|
| Egiazaroff (1965) | theta_ck / theta_c = [ log10(19) / log10(19 d_k/d_m) ]^2, d_m = mean bed size | W. Wu lecture notes "Fundamentals of Sediment Transport" (Clarkson Univ., 2014), slide 8 https://webspace.clarkson.edu/~wwu/Research%20Topics/Wu_Research%20Topic%201%20-Fundamentals%20of%20Sediment%20Transport.pdf **[S]** |
| Ashida & Michiue (1971) | Egiazaroff form for d_k/d_m >= 0.4; proportional to d_m/d_k for d_k/d_m < 0.4. The numerical prefactor was lost in text extraction of the slide; the usual value is 0.843 **[M]** (a search summary reported "0.85" **[snip]**). | Wu notes, slide 8 **[S]** |
| Parker et al. (1982) power form | Critical stress of fraction k scales as a power of d_k/d_50; Wu gives the empirical exponent m "between 0.5-1.0". m = 1 is equal mobility (all sizes move at the same dimensional stress). | Wu notes, slide 8 **[S]** |
| Wu et al. (2000) probabilistic form | exposed prob. p_ek = sum_j p_bj d_k/(d_k + d_j); hidden prob. p_hk = sum_j p_bj d_j/(d_k + d_j); theta_ck = theta_c (p_ek/p_hk)^(-m) with theta_c = 0.03, m = 0.6 | Wu notes, slides 9-10 **[S]**. Convenient for exactly two fractions (closed form). |
| Wilcock & Crowe (2003) transport function | W*_i = (s-1) g q_bi / (F_i u*^3) (eq. 2); W*_i = 0.002 phi^7.5 for phi < 1.35; W*_i = 14 (1 - 0.894/phi^0.5)^4.5 for phi >= 1.35; phi = tau/tau_ri (eq. 7). Reference transport W*_r = 0.002. | Wilcock & Crowe (2003) J. Hydraul. Eng. 129(2):120-128. https://sitesreservoirproject.riptideweb.com/references/REF21/_Ch07_FluvialGeomorphology/WilcockandCrowe_2003.pdf **[P]** |
| W&C hiding function | tau_ri / tau_rm = (D_i/D_sm)^b (eq. 3), b = 0.67 / [1 + exp(1.5 - D_i/D_sm)] (eq. 4). Two-segment fit: b = 0.12 for D_i/D_sm < 1 and b = 0.67 for D_i/D_sm > 1. D_sm = mean size of bed SURFACE. (Printed eq. 3 shows subscript "s50"; a 2024 erratum says it must be the surface mean, not median **[snip]**.) | W&C (2003) eqs 3-4, Fig. 4 **[P]** |
| W&C sand-content effect | tau*_rm = 0.021 + 0.015 exp(-20 F_s) (eq. 6); falls from 0.036 to 0.021 as surface sand fraction F_s rises; the drop occurs over BULK sand content of about 15-25%, "the transition from a framework-supported to a matrix-supported gravel bed". More sand lowers tau_ri of ALL sizes, i.e. raises gravel transport. | W&C (2003) eq. 6, Fig. 5, p.124 **[P]** |
| W&C availability weighting | Fractional rates are referenced to the proportion F_i of each size on the bed SURFACE (q_bi appears only as q_bi/F_i). This is the surface-fraction (availability) weighting. | W&C (2003) eq. 2 and abstract **[P]** |
| W&C experimental range | 48 runs, 5 sediments; gravel 2-64 mm, sand 0.5-2 mm; sand content 6.2-34.3%; flow depth 0.09-0.12 m. In sand-poor mixes (6-15% bulk) nearly all surface sand worked down into the subsurface (final surface sand 0.1% and 1.3%). | W&C (2003) pp.121-123, Fig. 2 **[P]** |

What hiding does to a 0.3 mm + gravel mixture **[calc]** from W&C eqs 3, 4, 6 (geometric-mean D_sm; note 0.3 mm is
finer than W&C's sand, so this is an extrapolation):

| pair | F_s | D_sm (mm) | tau_r fine (Pa) | tau_r coarse (Pa) | coarse/fine | single-size tau_cr fine / coarse (Pa) |
|---|---|---|---|---|---|---|
| 0.3 + 2 mm | 0.1 | 1.65 | 0.48 | 0.65 | 1.3 | 0.18 / 1.29 |
| 0.3 + 2 mm | 0.5 | 0.77 | 0.23 | 0.42 | 1.9 | |
| 0.3 + 2 mm | 0.9 | 0.36 | 0.12 | 0.38 | 3.2 | |
| 0.3 + 5 mm | 0.1 | 3.77 | 1.01 | 1.53 | 1.5 | 0.18 / 4.26 |
| 0.3 + 5 mm | 0.5 | 1.22 | 0.34 | 1.00 | 3.0 | |
| 0.3 + 5 mm | 0.9 | 0.40 | 0.13 | 0.74 | 5.8 | |
| 0.3 + 10 mm | 0.1 | 7.04 | 1.76 | 2.94 | 1.7 | 0.18 / 9.0 |
| 0.3 + 10 mm | 0.5 | 1.73 | 0.46 | 1.88 | 4.1 | |
| 0.3 + 10 mm | 0.9 | 0.43 | 0.13 | 1.20 | 8.9 | |

Reading **[infer]**: (i) in a mixture the coarse/fine threshold-stress ratio is 1.3-9, not the single-size 7-50;
(ii) gravel sitting on a sand-rich surface is far easier to move (0.4-1.2 Pa) than the same gravel in a gravel
framework (1.5-3 Pa) or as uniform gravel (1.3-9 Pa); (iii) sand in a gravel-rich surface is up to ~10x harder to
start than sand on a sand bed. Point (ii) is a "coarse grains are rejected by smooth sandy beds and retained by rough
gravelly beds" feedback and is the mixture effect most likely to matter for pattern sharpening (mechanism E, sec. 8).

### 2.3 How swash transport capacity scales with velocity and grain size

| Item | Finding | Source / evidence |
|---|---|---|
| Field u^3 law | Total-load sediment traps, 35 uprush events on a steep beach: immersed-weight transport strongly related to time-averaged velocity cubed, consistent with bedload and sheet-flow total-load equations. Each uprush moved 2-3 orders of magnitude more sediment than the net per-cycle change. Bagnold bedload model fitted with empirical coefficient k = 1.37 +/- 0.17. | Hughes, Masselink & Brander (1997) Mar. Geol. 138:91-103, abstract via Semantic Scholar record https://api.semanticscholar.org/graph/v1/paper/DOI:10.1016/S0025-3227(97)00014-5?fields=title,abstract **[P, abstract only]** |
| Form of that model | I_b = k u^3 T_u / (tan(phi) + tan(beta)) with I_b immersed weight per uprush, T_u uprush duration. | **[snip]** (library index record); not verified in the paper |
| Masselink & Hughes (1998) | Reported as finding time-averaged uprush friction coefficients larger than backwash ones. I could NOT obtain their transport-coefficient (k) values. | Silva et al. (2012) ICCE "Sand transport in the swash zone in low-energy wave conditions", p.2 https://icce-ojs-tamu.tdl.org/icce/article/download/6797/pdf/28701 **[S]** |
| MPM as used in swash | q_b / sqrt((s-1) g D^3) = C (theta - theta_cr) sqrt(theta), C = 12 (Nielsen 1992 form); theta from eq. 11 above. Combining them, the transport depends on D "only through the friction factor". | Othman et al. (2014) eqs 9-12 **[P]**; same form with coefficient 12 and theta_cr = 0.05 in Silva et al. (2012) eq. 5 **[P]** |
| Limit theta >> theta_cr | q_b -> C (f/2)^1.5 u^3 / ((s-1) g): explicitly independent of D except through f. | **[calc]** from the two equations above |
| Measured grain-size dependence in swash | Dam-break swash over mobile beds, D50 = 0.22, 0.5, 0.9, 2.65 mm, slopes 1/10-1/30, 60 cases. Writing q proportional to D^p, p is "narrowly ranged", between -0.5 and +0.5. For a given dam depth (given forcing) transport DEcreases with D; for a given integral of u^3 it INcreases with D. Best-fit MPM coefficient about 30 (22-42 by size; 37.9 +/- 3.9 fine sand, 23.9-32.5 coarser), far above the steady-flow value, and not due to pre-suspended sediment. | Othman et al. (2014) abstract, Table 7, sec. 5 **[P]** |
| Bagnold/Bailard energetics in swash | Bed-load term proportional to C_f u^3 eps_b/(tan(phi) - tan(beta)), suspended term proportional to C_f u^4 eps_s / w_s; eps_b = 0.135, eps_s = 0.015 (after Masselink et al. 2008), tan(phi) = 0.63, standard C_f = 0.003. Only the suspended term carries explicit grain size (through w_s). | Silva et al. (2012) eq. 4 and text **[P]** |
| Continuum cusp model flux | q = A (u\|u\|^2, v\|u\|^2), A = 0.004 s2/m, plus downslope term q* = q - (1/tan(phi)) \|q\| grad(b), phi = 32 deg. Chosen partly "to retain consistency with Coco et al. (2000), who used the same relation". | Dodd et al. (2008) eqs 2.7-2.8 **[P]** |
| Standard MPM | Phi = 8 (theta - theta_cr)^1.5, theta_cr = 0.047 | **[M]** |

Bottom line for the capacity law **[infer]**: a u^3 flux (capacity proportional to u^2) is well supported for swash and
is, to first order, NOT a function of grain size. Grain size enters through (1) the threshold, (2) the friction factor
(rougher bed gives more stress at the same speed), and (3) transport mode / response time. The measured exponent
|p| <= 0.5 over a 12-fold size range means the coarse/fine capacity-coefficient ratio is O(1): for size ratios of 7-33
(0.3 mm vs 2-10 mm) D^(+/-0.5) gives a factor of 2.6-5.8 either way, and the sign depends on what is held fixed. In a
ballistic model the launch velocity is prescribed, which corresponds to the "given u^3" case (weakly positive p),
whereas thresholds and hiding act in the opposite direction for gravel. A defensible default is equal coefficients
(ratio 1) with the ratio treated as an uncertain parameter spanning about 0.3-3.

---

## 3. Size-selective deposition and advection

### 3.1 Settling velocity

| Item | Formula / value | Source / evidence |
|---|---|---|
| Soulsby (1997) | w_s = (nu/d) [ sqrt(10.36^2 + 1.049 D*^3) - 10.36 ] | UCLouvain code (above), which writes sqrt(107.33 + 1.049 D*^3) - 10.36 **[S]** |
| Ferguson & Church (2004) | w = R g D^2 / [ C1 nu + sqrt(0.75 C2 R g D^3) ], R = submerged specific gravity (1.65 quartz), C1 = 18, C2 = 1 for natural sand | Z. Sylvester notebook reproducing the paper https://raw.githubusercontent.com/zsylvester/notebooks/master/grain_settling.ipynb **[S]**. (C2 = 0.4 for smooth spheres **[snip]/[M]**.) |
| F&C Table 2 measurements (as reproduced there) | D (mm): w (m/s) = 0.273: 0.0388; 0.386: 0.0551; 0.55: 0.0729; 0.77: 0.0930; 1.09: 0.141; 2.18: 0.209; 4.36: 0.307 | Same notebook **[S]** |

Computed **[calc]**: w_s (Soulsby / Ferguson-Church) = 0.045 / 0.040 m/s (0.3 mm); 0.18 / 0.20 (2 mm); 0.29 / 0.32 (5 mm);
0.41 / 0.46 (10 mm). So w_s,coarse / w_s,fine is about 5 (2 mm), 8 (5 mm), 11 (10 mm).

### 3.2 Settling lag / adaptation length in swash

| Item | Finding | Source / evidence |
|---|---|---|
| Non-equilibrium suspended load | dc/dt + u dc/dx = (m_e q_e - w_s c)/h; erosion rate q_e proportional to (\|tau\| - tau_e)^n above a threshold; equilibrium concentration c_eq = m_e q_e / w_s; response time t_r of order h/w_s. | Pritchard & Hogg (2005) Coastal Eng. 52:1-23, eqs 3-4 and sec. 2.1 https://people.maths.bris.ac.uk/~maajh/PDFPapers/CoastalSwash.pdf **[P]** |
| Governing dimensionless group | E = w_s / (tan(theta) sqrt(g A)): ratio of hydrodynamic to sediment-response time scale (A = swash vertical-excursion scale). For tan(theta) = 0.1, velocity scale 0.25-2 m/s and w_s = 1e-3 to 1e-2 m/s they consider E from about 0.005 to 0.4. | P&H (2005) eq. 9 and sec. 2.1.1 **[P]** |
| Effect of lag | Uprush/backwash asymmetry alone tends to EXPORT sediment; settling lag promotes a weak ONSHORE movement, maximised near E about 0.1, and never more than about 10% of the bore-supplied flux. Lag gives "weak sediment sorting across the swash zone". At large E lag cannot overcome export. | P&H (2005) abstract, sec. 4.4 **[P]** |
| Near-bed concentration | Effective settling velocity may be up to ~10x the still-water value in flows a few cm deep because concentration is bottom-weighted (mixing length 2-3 cm, citing Masselink et al. 2004); hindered settling acts the other way. | P&H (2005) sec. 2.1 **[P]** |
| Friction asymmetry | Backwash friction up to 50% lower than uprush (citing Conley & Griffin 2004) produces flux divergence in the swash but not net landward transport throughout. | P&H (2005) sec. 3.1 **[P]** |
| Swash concentrations | About 100 kg/m3 reached about 10 times in 4 min (citing Puleo et al. 2003). | P&H (2005) sec. 4.4.1 **[S]** |

Computed for the two fractions **[calc]** (h_s = 0.05 m; Ferguson-Church w_s):

| d (mm) | E (tan b = 0.1-0.14, U = 1-2 m/s) | adaptation length l = U h_s / w_s (m), U = 1-2 m/s | response time h_s/w_s (s) |
|---|---|---|---|
| 0.3 | 0.14-0.40 | 1.2-2.5 | 1.2 |
| 2 | 0.7-2.0 | 0.25-0.5 | 0.25 |
| 5 | 1.2-3.2 | 0.15-0.3 | 0.15 |
| 10 | 1.7-4.6 | 0.11-0.22 | 0.11 |

Reading **[infer]**: 0.3 mm sand sits in the E range where lag is strongest (0.1-0.4); 2-10 mm gravel has E of order 1 or
more, i.e. responds essentially instantly (bedload). With the near-bed correction the sand lag could be up to 10x
shorter, so the ratio l_fine/l_coarse is uncertain between about 1 and 10. On a 0.1-0.5 m grid the sand adaptation
length is several cells and the gravel one is about a cell or less.

### 3.3 Bedload vs suspended load in swash

- The distinction is blurred in swash; uprush transport measured in traps is "total load" and is consistent with sheet
  flow (Hughes et al. 1997 abstract **[P, abstract only]**; Othman et al. 2014 state it is impossible to separate the
  modes in such shallow transient flows **[P]**). Wilcock & Crowe likewise prefer "bed material load" for sand moving
  among gravel **[P]**.
- For 2-10 mm clasts the settling-based response time (0.1-0.25 s) is much shorter than a swash period, so a
  capacity (equilibrium) description is appropriate; for 0.3 mm sand a relaxation description is defensible **[infer]**.

---

## 4. Infiltration

### 4.1 Hydraulic conductivity vs grain size and sorting

| Item | Formula / value | Source / evidence |
|---|---|---|
| Kozeny-Carman (Bear 1972 form) | K = (rho g / mu) [ n^3 / (1-n)^2 ] (d^2/180), d = d50, n about 0.45; gives K of order 0.001 m/s for d50 = 0.24 mm | Butt, Russell & Turner (2001) Coastal Eng. 42:35-52, eq. 18 https://uol.de/f/5/inst/icbm/ag/mbgc/Publikation/Butt_etal_swash_infiltration_CoastEngin_2001.pdf **[S]** |
| Kozeny-Carman (table form) | K = (1/180) (rho_w g/mu) [ n^3/(1-n)^2 ] d10^2; for silts, sands, gravelly sands, d10 < 3 mm | MnDOT/NRRA permeability literature review (2020), Table of empirical equations https://www.dot.state.mn.us/mnroad/nrra/structure-teams/geotechnical/files/permeability-base-task-2-lit-review-final-2020-08-24.pdf **[S]** |
| Hazen | K = C d10^2 with d10 in cm and C about 100-150 per (cm s) (K then in cm/s); original form valid for 0.1 mm < d10 < 3 mm and uniformity coefficient < 5 | Same review table **[S]** (unit convention partly garbled in extraction; the cm-cm/s convention is the standard one **[M]**) |
| Krumbein & Monk (1942/43) | k [darcy] = 760 GM^2 exp(-1.31 sigma_phi), GM = geometric mean diameter in mm, sigma_phi = phi standard deviation. SI form: k [m2] = 7.5e-10 G^2 exp(-1.31 s). Poorer sorting lowers k exponentially. | MnDOT review table **[S]**; USGS Bemidji site page https://mn.water.usgs.gov/projects/bemidji/results/panel2.html **[S]** |
| K&M vs measurement on a beach | Krumbein & Monk estimates were an order of magnitude smaller than careful permeameter values at Canford Cliffs; Bear's (KC) formula was much closer. | Butt et al. (2001) sec. 8, citing Baird et al. (1998) **[S]** |
| Kozeny porosity dependence | K = C d^2 n^3 / (1-n)^2 | She, Horn & Canning (2007) Defra/EA R&D Technical Report FD1923/TR, sec. 3.7 https://assets.publishing.service.gov.uk/media/602d08ccd3bf7f721c13a3b5/Influence_of_permeability_on_the_performance_of_shingle_and_mixed_beaches_technical_report.pdf **[P]** |

Computed **[calc]** Kozeny-Carman (n = 0.40 / 0.45): 0.3 mm: 0.9e-3 / 1.5e-3 m/s; 0.5 mm: 2.4e-3 / 4.1e-3; 1 mm: 1.0e-2 /
1.6e-2; 2 mm: 3.9e-2 / 6.6e-2; 5 mm: 0.24 / 0.41; 10 mm: 1.0 / 1.6 m/s. The gravel values are laminar-flow
extrapolations and overestimate real (non-Darcy) gravel beach values; see field/lab values below.

Values actually used or measured for beach sediment:

| Material | K (m/s) | Source / evidence |
|---|---|---|
| 0.24 mm sand (Perranporth) | about 0.001 | Butt et al. (2001) **[P]** |
| 0.35 mm sand (Eliot & Clarke 1986 site) | about 0.0007 | quoted in Coco et al. (2004) para 15 **[S]** |
| 0.5 mm sand (Duck) | about 0.001 (n about 0.45) | Coco et al. (2004) paras 15, 17, citing Turner & Masselink (1998), Bear (1972) **[S]** |
| "coarse sand" | 0.01 | Dodd et al. (2008) eq. 2.6 text, citing Packwood & Peregrine (1980) **[S]** |
| threshold for infiltration to matter | > 0.01 (about d > 1.5 mm) | Masselink & Li (2001) abstract **[P, abstract only]** |
| 4 mm gravel (lab permeameter) | 0.075 (value annotated on their Fig. 3.6, with n_g = 0.45) | She et al. (2007) **[P]** |
| gravel barriers (Slapton, Loe Bar) | O(0.01), from tidal propagation; XBeach calibration at Slapton used 0.05 | **[snip]** |
| 1.3 mm sand vs 8.4 mm gravel (lab) | gravel "more permeable than the sand by an order of magnitude" (Forchheimer coefficients in Steenhauer et al. 2011) | Kikkert, Pokrajac, O'Donoghue & Steenhauer (2013) Coastal Eng. 79:42-56 https://aura.abdn.ac.uk/bitstreams/6e26e871-b415-41cf-9d80-d9a585e0992c/download **[P]** |

### 4.2 Conductivity of sand-gravel MIXTURES (the key nonlinearity)

Bimodal packing model of She, Horn & Canning (2007), validated there against their own constant-head permeameter tests
(4 mm gravel with fine, medium and coarse sand at 0-100% sand) and against Mason (1997) **[P]**. lambda = sand fraction
by weight; n_g, n_s = porosities of pure gravel and pure sand; k_g, k_s = their conductivities.

- Porosity, under-filled (sand only partly fills gravel pores): n = (n_g - lambda)/(1 - lambda)  (eq. 3.1)
- Porosity, over-filled (gravel floats in sand): n = lambda n_s / [1 - n_s (1 - lambda)]  (eq. 3.2)
- Critical sand fraction: lambda_c = n_g (1 - n_s) / (1 - n_g n_s); porosity there n_c = n_g n_s  (eqs 3.3-3.4)
- Conductivity, under-filled: k = k_g (1 - xi)^2 + k_s n_g xi, with xi = (1 - n_g) lambda / [n_g (1 - n_s)(1 - lambda)]  (eqs 3.6-3.7)
- Conductivity, over-filled: k = k_s lambda / [lambda + (1 - n_s)(1 - lambda)]  (eq. 3.8)
- At the critical point: k_c = n_g k_s (eq. 3.9), i.e. the minimum is BELOW pure sand.

(Their eq. 3.5 is misprinted in the report: it repeats the conductivity expressions under the porosity heading.)

Stated behaviour **[P]**: conductivity "reduces rapidly until the sand fraction reaches about 30~40%", beyond which it
stays close to but below that of pure sand; the minimum is about 55% below pure sand and lies at 30-40% sand (36% for
their medium sand; 20% compaction moves it from 36% to 30%). The same report attributes to Mason (1997) the
observation that the mixture reaches about the conductivity of sand at 30-40% sand, and to Roman-Blanco (2003) the
"under-filled / fully-filled / over-filled" terminology. It also notes that UK mixed beaches typically have 20-30% sand.

Evaluated **[calc]** with n_g = 0.45, n_s = 0.42, k_g = 0.075 m/s (lambda_c = 0.32):

| sand fraction | n | k (m/s), k_s = 1e-3 | k/k_g |
|---|---|---|---|
| 0 | 0.45 | 7.5e-2 | 1.00 |
| 0.05 | 0.42 | 5.9e-2 | 0.79 |
| 0.10 | 0.39 | 4.4e-2 | 0.59 |
| 0.15 | 0.35 | 3.0e-2 | 0.40 |
| 0.20 | 0.31 | 1.7e-2 | 0.23 |
| 0.25 | 0.27 | 7.0e-3 | 0.09 |
| 0.30 | 0.21 | 1.1e-3 | 0.015 |
| 0.32 (critical) | 0.19 | 4.5e-4 | 0.006 |
| 0.50 | 0.27 | 6.3e-4 | 0.008 |
| 1.00 | 0.42 | 1.0e-3 | 0.013 |

Corroboration **[snip]**: Koltermann & Gorelick (1995, WRR) fractional-packing Kozeny-Carman model: porosity minimum where
the fines volume fraction equals the coarse-phase porosity; orders-of-magnitude change in K over a few percent fines.
Independent corroboration **[P]**: Wilcock & Crowe's framework-to-matrix transition at 15-25% bulk sand (sec. 2.2).

### 4.3 Swash infiltration, backwash volume and beach slope

| Item | Finding | Source / evidence |
|---|---|---|
| Classical view | Infiltration effect on swash transport was long assumed to act mainly through percolation into the beach face and the resulting reduction of BACKWASH volume (they cite Grant 1946, 1948; Emery & Gale 1951; Duncan 1964; Waddell 1976); on fine-medium sand this is likely unimportant compared with coarse sand or shingle. | Butt et al. (2001) intro **[S]** |
| Grant / Duncan | During rising tide infiltration above the water table leads to net accretion; during falling tide exfiltration leads to net erosion (cited to Grant 1948; Duncan 1964). | Coco et al. (2004) para 14 **[S]** |
| Bagnold (1940) | Model experiments linking percolation, grain size and beach slope. Not opened. | **[M]** |
| "Why gravel beaches are steep" | Infiltration loss in the swash "is often given as the reason why gravel beaches are steeper than sand beaches"; but seepage-force and boundary-layer effects oppose each other and the analysis had not been extended to mixed sediment. Mixed beaches have reduced volumetric change, less onshore and more offshore transport than gravel beaches. | She et al. (2007) sec. 2.5 and exec. summary **[P]** |
| Numerical threshold | Process-based model: infiltration enhances onshore swash asymmetry and steepens the beachface only when total infiltration per wave cycle exceeds about 2% of the uprush volume, reached for K > 1 cm/s (about d > 1.5 mm). The slope-grain size correlation on SAND beaches is therefore not due to infiltration; on GRAVEL beaches infiltration is likely the dominant control. | Masselink & Li (2001) Mar. Geol. 176:139-156, abstract via https://repository.geologyscience.ru/handle/123456789/26452?show=full **[P, abstract only]** |
| Same, restated | "for beaches of grain size less than about 1 mm, swash infiltration is not an important effect" (citing Masselink & Li). | Pritchard & Hogg (2005) sec. 2.1 **[S]** |
| Lab volume loss | Dam-break swash on 1:10 fixed permeable beaches, initially drained: 33% (1.3 mm sand) and 52% (8.4 mm gravel) of the surface water infiltrated over one swash cycle (0.10 of 0.30 m3/m and 0.14 of 0.27 m3/m); 70% / 90% of it during uprush; infiltration rate highest just after bore arrival and near zero in backwash. Run-up cut from 4.5 to 4.3 m (sand) and 4.0 to 3.0 m (gravel). Backwash depth-averaged velocities significantly lower on the permeable beach. Groundwater recovery took 60 min (sand) and 6 min (gravel). | Kikkert et al. (2013) sec. 3.1 and conclusions **[P]** |
| Field vertical flow on sand | Cyclic infiltration-exfiltration with vertical velocities O(1e-3) m/s; net exchange over several swashes two orders of magnitude smaller. Modified-Shields simulation at a 0.5 mm site: uprush transport +up to 40% of peak, backwash -10%. | Turner & Masselink (1998) JGR 103, abstract via http://earthref.org/ERR/50724/ **[P, abstract only]** |
| Seepage vs boundary-layer effects | At a 0.24 mm site the net effect was a 10.5% DEcrease in uprush and 4.5% INcrease in backwash transport (offshore bias). Sensitivity tests suggest a crossover grain size of about 0.55 mm (0.45-0.58 mm depending on friction factor) above which infiltration-exfiltration favours onshore transport. Fluidisation requires w/K > about 3.2 and is unlikely. | Butt et al. (2001) abstract, secs 3, 7, 8 **[P]** |
| Infiltration law used in a cusp model | Green-Ampt type: w = n d(zeta)/dt = K (1 + d/zeta), d = surface water depth, zeta = wetting-front depth; no exfiltration, no suction head; water not conserved. Suction head for sand about 5 cm (Chow et al. 1988). | Dodd et al. (2008) eq. 2.6 and App. A **[P]** |
| XBeach groundwater | Darcy flow u = -K dH/dx; optional turbulent correction K(Re) = K_lam sqrt(Re_crit/Re) for Re > Re_crit with Re = \|U\| D50/(n nu); infiltration only where surface and ground water are disconnected, driven by pressure at the bed over the wetting-front thickness; XBeach-G reduces/increases bed friction with through-bed flow via c_f = c_f0 Phi/(e^Phi - 1). | XBeach manual https://xbeach.readthedocs.io/en/latest/xbeach_manual.html **[P]** (read through an automated page summariser; verify symbols before coding) |

Magnitude of per-swash volume loss: honest summary **[infer]**. The two quantitative anchors disagree by an order of
magnitude: a numerical study puts the morphologically relevant threshold at only about 2% of uprush volume (reached at
K about 0.01 m/s), while a large laboratory swash on a drained beach lost 33% at 1.3 mm and 52% at 8.4 mm. The
difference is plausibly the antecedent water table (the lab beach was fully drained before every event, a field beach
face is largely saturated below the exit point) and event size. A naive unit-gradient estimate, loss = 1 - exp(-K T/h)
with T = 3-5 s and h = 0.05-0.10 m **[calc]**, gives 0.5% (K = 1e-4), 5-6% (1e-3), 14-17% (3e-3), 39-45% (1e-2) and
> 90% (5e-2 m/s). Note also that the lab loss rose only from 33% to 52% for a tenfold rise in permeability, i.e. the
loss fraction saturates. For modelling, treat the per-swash loss fraction on clean gravel as a free parameter in the
range roughly 0.05-0.5 and on sand or sand-filled gravel as 0-0.05.

---

## 5. Bed friction vs grain size in swash

| Item | Formula / value | Source / evidence |
|---|---|---|
| Log-law (White-Colebrook) | c_f = g / C^2 with C = 18 log10(12 h/ks); grain-size variant ks = 3 D90 of the top bed layer (default for XBeach-G). Other options: Chezy c_f = g/C^2 (C about 55), Manning c_f = g n^2/h^(1/3) (n about 0.02). | XBeach manual, bed-friction table **[P]** (the summariser rendered the White-Colebrook entry with a spurious square root; the standard form above is what I recommend **[M]**) |
| Wave friction factor (Nielsen 1992) | f_2.5 = exp[ 5.5 (2.5 D50/A)^0.2 - 6.3 ], A = orbital amplitude | Othman et al. (2014) eq. 12 **[P]** |
| Swash sheet-flow friction (Hughes 1995, after Wilson) | f depends on the Shields parameter through a logarithm of h/(theta d) (iterative). Exact constants garbled in my text extraction of Butt et al. eq. 29; do not code from these notes. | Butt et al. (2001) eq. 29 **[S, partly illegible]** |
| Grain roughness alternatives | k about 6 d50 (attributed to Van Rijn 1982) | Butt et al. (2001) eq. 22 **[S]** |
| Quadratic law on rough permeable slopes | tau_0 = c_f rho <u>^2 / 2; c_f depends not only on Reynolds number and relative roughness but on boundary-layer development and acceleration; higher than steady-flow values in early uprush; higher again on permeable beds (infiltration thins the boundary layer). | Kikkert et al. (2013) eq. 5 and conclusions **[P]** |
| Field values, sand | Best-fit ballistic-model friction factors at Duck (D50 = 0.22 mm): uprush 0.01, backwash 0.04 (Puleo & Holland 2001, as reported by Erikson et al. 2005). Hughes (1995) inferred about 0.1 for uprush. | **[snip]** |
| Field values, surf/swash | 0.02-0.06 in the swash interior, similar on uprush and downrush (Raubenheimer et al. 2004). | **[snip]** |
| Uprush vs backwash | Masselink & Hughes (1998), Cox et al. (2000), Conley & Griffin (2004): uprush coefficients larger than backwash. Barnes et al. (2009) shear plate: uprush leading-edge stress 2-4x backwash stress at the same speed. Puleo et al. (2012): little difference. Example values used: C_f,up = 0.015, C_f,down = 0.009. | Silva et al. (2012) ICCE p.2 and sec. on transport **[S]** |
| Fixed values used in models | f_w = 0.05 (Dodd et al. 2008 cusp model) **[P]**; f = 0.01 constant (Turner & Masselink 1998, as reported by Butt et al.) **[S]** |

Computed **[calc]** c_f = g/[18 log10(12 h/ks)]^2 with ks = 2.5 d:

| d (mm) | h = 0.02 m | h = 0.05 m | h = 0.10 m |
|---|---|---|---|
| 0.3 | 0.0048 | 0.0036 | 0.0029 |
| 2 | 0.0107 | 0.0070 | 0.0053 |
| 5 | 0.0184 | 0.0107 | 0.0077 |
| 10 | 0.0314 | 0.0159 | 0.0107 |

So c_f,coarse / c_f,fine is about 2 (2 mm), 3-4 (5 mm), 4-6.5 (10 mm). (These c_f use tau = rho c_f u^2; f = 2 c_f.) The
log-law is being pushed outside its range when ks/h > about 0.3.

---

## 6. Bed bookkeeping for mixtures

| Item | Finding | Source / evidence |
|---|---|---|
| Active-layer concept (Hirano 1971) | Bed split into a well-mixed surface "active" (exchange) layer of finite thickness that alone exchanges with the flow, over a substrate that exchanges with the active layer only when the bed aggrades or degrades; size classes conserved separately. | **[snip]** (Stecca et al.; Parker generalised-Exner descriptions). Hirano's paper not opened. |
| Active-layer thickness in rivers | L_a = n_a D_s90 with n_a an order-one constant (Parker e-book gravel-mixture calculators). | **[snip]** (CSDMS model-help page; the CSDMS server refused my connection) |
| Interface composition | Degradation: material entering the active layer has the substrate composition. Aggradation: material passed to the substrate is a weighted mix of surface and bedload compositions, biased toward bedload (Hoey & Ferguson 1994; Toro-Escobar et al. 1996). | **[snip]** |
| Known weakness | The active-layer model can become mathematically ill-posed (Chavarrias et al. 2019); continuous alternatives exist (Parker, Paola & Leclair 2000). | **[snip]** |
| XBeach multi-fraction bed | Three layer classes: a constant-thickness TOP layer (the only one that exchanges with the water column), one variable-thickness "breathing" layer, and constant-thickness bottom layers that shift with the bed. Erosion refills the top layer from below; accretion thickens the breathing layer, which splits/merges to keep the layer count fixed. Thicknesses set by dzg1, dzg2, dzg3. Each cell has its own distribution; transport is computed per fraction. Too-thin layers cause numerical mixing; too-thick layers give uniform behaviour. | XBeach manual, bed-composition section **[P]** (via page summariser) |
| Surface-referenced transport | Transport must be referenced to the bed SURFACE composition, which makes the model explicit and able to predict transients (armouring, scour, aggradation). | Wilcock & Crowe (2003) abstract, conclusions **[P]** |
| Vertical winnowing | In sand-poor gravel, surface sand drops into the subsurface so the surface is sand-depleted relative to bulk. | Wilcock & Crowe (2003) p.123 **[P]** |

Depth of disturbance / mixing depth on beaches (to size the active layer):

| Item | Finding | Source / evidence |
|---|---|---|
| Steep reflective beaches | Average sand-mixing depth Z_m = 0.27 H_b (H_b significant breaker height 0.34-0.80 m, T 5.1-7.0 s, sand 0.26 and 0.38 mm, tan(beta) = 0.10-0.14, plunging breakers on the beach face). About ten times the earlier relation for gentle dissipative beaches. Related to wave period; not a function of mean grain size. | Ciavola, Taborda, Ferreira & Dias (1997) Mar. Geol., abstract via https://sfera.unife.it/handle/11392/1200645 **[P, abstract only]** |
| Other relations | Z_m = 0.027 H_b (Sunamura & Kraus 1985, dissipative); 0.23 H_bs and 1.86 H_bs tan(beta) (Ferreira et al. 2000, steep); about 4% of wave height (King 1951); up to 40% for small plunging breakers on steep slopes (Williams 1971; Otvos 1965); 25% vs 4% for plunging vs spilling parts of one beach (Anfuso & Ruiz 2004). Results vary by up to an order of magnitude with technique. | **[snip]** |
| Per-swash bed-level change | Ultrasonic bed-level sensors (accuracy 1 mm): at the berm, change per swash < 0.005 m on sand (Truc Vert) and < 0.01 m on gravel (Slapton); erosive and accretive events nearly balance; berms accreted about 0.07 m in one tide. | Russell, Masselink, Blenkinsopp & Turner (2009) J. Coastal Res. SI56:1791-1795, abstract via https://researchportal.bath.ac.uk/en/publications/a-comparison-of-berm-accretion-in-the-swash-zone-on-sand-and-grav/ **[P, abstract only]** |
| Large single events | Individual swashes can change the bed by 1-2 cm; over 2 h the net change was dominated by a few large events. | Masselink, Turner, Russell & Blenkinsopp (2008) ICCE, abstract via https://researchportal.bath.ac.uk/en/publications/bed-level-change-over-individual-swash-cycles-on-sand-and-gravel-/ **[P, abstract only]** |
| Per-swash fluxes | Net flux per swash roughly normally distributed, mostly within +/-50 kg/m, mean O(+/-1 kg/m); rare events move hundreds of kg/m (Blenkinsopp et al. 2011). | **[snip]** |
| Preserved swash stratigraphy | Duck, NC: vibracores show the lower beach reworked into coarse and fine layers and patches; a 60-80 cm thick layer of about 2 mm sediment at the deepest swash sites; upper beach finer (about 0.3 mm) and more uniform. | Gallagher, Wadman, McNinch, Reniers & Koktas (2016) JMSE 4(2):38, abstract via https://repository.tudelft.nl/record/uuid:df13ed15-6581-469b-87a6-84e66393c6e6 **[P, abstract only]** |

Recommendation for the active layer **[infer]**: per-swash reworking is millimetres to about 1 cm; tide-integrated mixing on
steep beaches is 0.2-0.27 H_b (5-10 cm for H_b = 0.25-0.4 m); the fluvial rule gives 1-2 D90 (0.5-2 cm for 5-10 mm
gravel). A constant active-layer thickness L_a of about 1-2 cm (at least 2 coarse-grain diameters and at least the
largest bed change a single parcel visit can cause) is defensible. L_a sets the memory of the surface composition:
thin L_a gives fast, sharp sorting and armouring; thick L_a damps it. It should be varied in experiments (for example
0.5, 2, 8 cm).

Minimal bookkeeping that conserves each fraction **[infer]**:

1. Each cell stores bed elevation z, active-layer fine fraction F_f (F_c = 1 - F_f), and a substrate stack of thin
   layers (thickness dz_s of order L_a) each with its own fine fraction; one common bulk porosity for simplicity.
2. Erosion of fraction k by a parcel is limited to the volume of k present in the active layer. After erosion the
   active layer is topped up to L_a from the uppermost substrate layer(s), taking their composition.
3. Deposition adds to the active layer; the excess over L_a is transferred to a new/top substrate layer with the
   composition of the (post-mixing) active layer. (The fluvial refinement, a bedload-biased interface mix, is optional.)
4. The baseline's smoothing step and any diffusion term must move sediment with the composition of the DONOR cell's
   active layer and then apply steps 2-3 at both ends.
5. Invariants to assert every swash cycle: for each fraction, (sum over cells of active + substrate volume) + (sum of
   parcel loads) + (cumulative boundary flux) is constant to round-off; 0 <= F_f <= 1 everywhere.

---

## 7. Prior models

### 7.1 Swash / beachface / cusp models with infiltration or several grain sizes

**Coco, Burnet, Werner & Elgar (2004), "The role of tides in beach cusp development", JGR 109, C04011** **[P, full text]**
https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154
The only W&F-type particle model with infiltration that I found.

- Infiltration rule: a water particle above the groundwater table is ELIMINATED with probability P per time step, and
  drops its whole sediment load. P = dt K / dh with an assumed constant swash depth dh = 0.10 m ("the time required for
  such a layer of water to infiltrate is dh/K"). K about 0.001 m/s (0.5 mm sand, n about 0.45).
- Water table assumed 1 m above the lower swash limit during rising tide; infiltrated particles are stored, spread
  evenly alongshore, and released (zero velocity, no sediment) when the water table is above the mean swash front.
- Added morphological diffusion relative to a reference surface, gamma = 0.75 m2/s.
- Results: infiltration and the resulting deposition concentrate in BAYS (flow convergence). Its role in tidal
  modulation is minor. Sensitivity: raising K lowers cusp height because eliminated particles weaken the diversion
  feedback; for K >= 0.003 m/s cusps do not form and a steep ridge grows where infiltration is focused. Diffusivity
  gamma >= 5 m2/s also prevents cusps.
- On grain size: they note that grain size is often larger on horns than in bays (citing Kuenen 1948; Russell &
  McIntire 1965; Williams 1973; Chafetz & Kocurek 1981; Antia 1987; Masselink et al. 1997) and that sorting has been
  reported to give larger permeability and infiltration on horns (citing Longuet-Higgins & Parkin 1962; Antia 1987),
  but at Duck (d50 about 0.45 mm) horn-bay d50 differences were within one standard deviation in 7 of 9 samples, so
  they used uniform K. They did NOT model grain size.

**Dodd, Stoker, Calvete & Sriariyawat (2008), "On beach cusp formation", JFM 597:145-169** **[P]**
https://upcommons.upc.edu/bitstreams/f021530d-ca34-46e1-8d3d-0006e605a53b/download

- Nonlinear shallow-water equations + Exner + Darcy/Green-Ampt infiltration (eq. 2.6, K = 0.01 m/s), q = A u|u|^2,
  A = 0.004 s2/m, f_w = 0.05, tan(beta) = 0.14, T = 5 s, H0 = 0.25 m, 0.1 m cells, single grain size.
- Cusps form on both permeable and impermeable beaches; accretional on the permeable beach, erosional on the
  impermeable one. Table 1 at T = 5 s: linear growth rate 0.048 vs 0.021 per s; spacing 8.3 vs 6.3 m; spacing/excursion
  ratio 3.4 vs 2.2. Conclusion: permeability "clearly favours cusp development" by enhancing the feedback (less
  backwash, hence less offshore transport, at horns).
- NOTE the contrast with Coco et al. (2004), where more infiltration SUPPRESSED cusps in the particle model. The
  effect of infiltration on cusp growth is therefore model-dependent and should be tested, not assumed **[infer]**.

**XBeach-G (McCall et al. 2014, 2015)** **[snip]** for the papers, **[P]** for the manual. Gravel-beach version of XBeach with
non-hydrostatic swash, a groundwater model (infiltration/exfiltration), gravel bedload (default Van Rijn 2007 without
silt terms, calibration factor gamma = 0.5; alternatives include Nielsen 2006, Wilcock-Crowe, MPM), and flow-inertia
(acceleration) terms. Reported: infiltration is a key driver of berm building; acceleration terms matter on coarse
beaches; varying K within published ranges is of secondary importance for storm response. Single grain size as far
as I could tell.

**XBeach multi-fraction; Reniers et al. (2013) JGR Oceans 118:577-591** **[snip]** (described second-hand by Gallagher et
al. 2016). Multi-fraction XBeach on a steep (1:7.5) Monterey beach reproduced a coarse patch at the base of the swash:
shore-break turbulence and intermittent strong currents winnow fine sediment and move it up and down the beach,
leaving coarse material. Bed initialised with equal amounts of every size in every layer. Not a cusp model.

**Karambas (2003, Coastal Eng. 45:63-82); Bakhtyar et al. (2009 review, 2011)** **[snip]**: Boussinesq / RANS-VOF surf-swash
models coupled to porous flow with modified Shields parameters for infiltration-exfiltration. Not opened.

**Beach-profile energetics models with infiltration** (She et al. 2007 review, sec. on modelling) **[P]**: profile models
with Bagnold energetics and a groundwater module found swash infiltration important for short-term gravel-profile
evolution; none had been validated for mixed sand-gravel.

I found NO published cusp model, cellular or continuum, that carries more than one grain size **[search result:
negative]**.

### 7.2 Self-organised SORTING pattern models (conceptual analogues)

| Model | What it does | Source / evidence |
|---|---|---|
| Murray & Thieler (2004), sorted bedforms ("rippled scour depressions") | Exploratory model tracking a coarse and a fine fraction, with transport made a function of local BED COMPOSITION (a proxy for large wave ripples on coarse patches). Feedback: coarse bed gives large ripples and strong near-bed turbulence, so fines are entrained and cannot settle there; currents advect fines to finer areas where they deposit. Coarse stays coarse, fine accumulates between; patterns migrate, merge and coarsen in scale. | Cont. Shelf Res. 24:295-315, abstract via https://pubs.usgs.gov/publication/70027059 **[P, abstract only]** |
| Coco, Murray & Green (2007), sorted bedforms 1 & 2 | Rebuilt the Murray-Thieler model with better-tested hydrodynamic and transport parameterisations; confirms self-organisation from the coupling between bed composition and sediment flux; behaviour sensitive to the fine/coarse size ratio and to the proportion of each size. | JGR 112, F03015 **[snip]** |
| Werner & Hallet (1993), stone stripes; Kessler & Werner (2003), sorted patterned ground | Rule-based sorting: stones move toward stone-rich domains and soil toward soil-rich domains ("like attracts like"), plus transport along elongate domains; different balances give circles, polygons, stripes. | **[snip]** for Kessler & Werner; the 1993 Nature paper was not found by my searches **[M]** |
| Seminara and co-workers, bedload sheets / sorting waves | Not searched successfully. | not found |

Transferable idea **[infer]**: every one of these sorting patterns needs a transport rule in which the mobility of one
fraction depends on the local bed composition. Pure availability weighting (each fraction moved in proportion to its
surface abundance) does not create pattern; a composition-dependent mobility does. In the cusp problem the candidates
for that dependence are hiding/exposure (sec. 2.2), permeability (sec. 4.2) and roughness (sec. 5).

---

## 8. PROPOSAL: candidate mechanisms for the two-fraction extension (all of this section is [infer] unless tagged)

### 8.1 Notation and one common exchange rule

Parcel state: position, velocity (speed U), loads L_f and L_c (sediment volume), optional water weight w (starts at 1).
Cell state: elevation, active-layer fractions F_f + F_c = 1, substrate stack (sec. 6).

Single-fraction baseline (as I understand it): load relaxes to capacity alpha U^2.

Two-fraction generalisation, one line per fraction k in {f, c}, applied wherever the baseline applies its rule:

    potential capacity   K_k = alpha * mu_k * max(w * U^2 - U_k^2, 0)      (w = 1 unless mechanism C is on)
    exchange             dL_k = r_k * (F_k * K_k - L_k)
    bed change (cell)    volume of k added to the bed = -dL_k (erosion capped by what the active layer holds)

- F_k multiplying K_k is the availability (surface-fraction) weighting of Wilcock & Crowe **[P]** and of XBeach.
- mu_k is a capacity multiplier (mu_f = 1 by definition; mu_c = mu).
- U_k is a threshold speed (may depend on composition; mechanism E).
- r_k in (0, 1] is the fraction of the disequilibrium removed per step: r_k = 1 - exp(-U dt / l_k) with adaptation
  length l_k (mechanism B). With r_k = 1 this is the instantaneous-capacity rule; with r_k < 1 it has the same form as the
  entrainment/deposition model of Pritchard & Hogg (entrainment r_k F_k K_k, deposition r_k L_k), in which deposition
  does not depend on what the local bed is made of.
- w (parcel water weight, mechanism C) multiplies U^2 inside the bracket, so water loss both forces deposition and
  lowers the parcel's competence for the thresholded coarse fraction.

Required degenerate behaviour (use as unit tests):

- T1 "identical twins": mu = 1, U_f = U_c, r_f = r_c, no C/D/E. The two fractions are then dynamically
  indistinguishable: F_f must stay at its initial value everywhere (to round-off if initially uniform) and the
  morphology must equal the single-fraction baseline run with the same random seed.
- T2 single-fraction limits F_f = 1 and F_f = 0 reproduce the baseline with (alpha) and (alpha mu, U_c) respectively.
- T3 per-fraction mass conservation (sec. 6, item 5).

### 8.2 Principles that decide the SIGN of the sorting (derived here from the rule in 8.1; not literature results)

These follow from the exchange rule plus frictionless ballistic kinematics, and they matter because the naive
expectation ("give gravel a threshold and horns will turn coarse") is probably wrong.

- **P0 No free sorting.** With instantaneous capacity (r_k = 1), uniform composition and both fractions above
  threshold, the sediment a parcel deposits or erodes between two cells has composition proportional to F_k mu_k,
  independent of the thresholds: dL_k = F_k mu_k alpha (U_in^2 - U_out^2). Thresholds only act where U < U_c. With
  ballistic motion that is the top Theta_c of each parcel's run-up height (a few cm vertically), so threshold-only
  sorting is confined to a narrow band near the swash limit and near parcel-path apexes.
- **P1 Selective entrainment makes erosional places coarse, not depositional ones.** If the coarse fraction is the less
  mobile one (mu < 1, or below threshold), the load is fine-enriched; places of net deposition (growing horns) receive
  fine-enriched sediment and places of net erosion (bays) keep a coarse lag. That is the classic armouring pattern and
  it is the OPPOSITE of the commonly reported coarse-horn / fine-bay pattern. Wilcock & Crowe's relations imply
  exactly this kind of mobility for a 0.3 mm + gravel surface at swash-range stresses: per unit surface fraction the
  coarse/fine transport ratio is about 0-0.5 at 2 Pa, 0.1-0.7 at 5 Pa and 0.45-0.85 at 20 Pa (range spans 2, 5 and 10 mm
  gravel at F_s = 0.1-0.9) **[calc from W&C eqs 3, 4, 6, 7]**.
- **P2 A competence ratchet needs uprush/backwash asymmetry at a point.** Coarse horns and coarse swash-limit deposits
  are classically explained by an uprush able to carry coarse grains up and a weakened backwash unable to return
  them. The frictionless baseline has no such asymmetry (same speed up and down at a given elevation). It appears
  only if water loss lowers the competence of the returning parcel (mechanism C, with the threshold applied to
  w U^2) or if friction makes backwash slower than uprush (mechanism D).
- **P3 Lag shifts the slow-responding fraction downstream along the parcel circulation.** With adaptation lengths
  l_f > l_c, deposition and erosion of fines are displaced by about (l_f - l_c) along the path (seaward horn face,
  then horn apex, then down into the bay). Where deceleration steepens (the seaward face of a horn) the deposit is
  coarse-enriched; around and just past the path apex (swash limit, upper bay flanks) it is fine-enriched; where
  acceleration begins the coarse fraction is stripped first. The effect is second order, of relative size
  (l_f - l_c)/(horn half-width).
- **P4 Pattern sharpening needs composition-dependent mobility.** As in sorted bedforms and sorted patterned ground
  (sec. 7.2), a rule in which a fraction's mobility depends on the local bed composition (E), or in which the bed
  composition changes the water/flow (C, D), is what turns weak fractionation into persistent patches.
- **Side effect of availability weighting.** With r_k = 1 a parcel's load composition is reset to the local bed
  composition in every cell, which exchanges coarse for fine along the path without net capacity change. This is a
  strong along-path mixing of composition that smooths texture patterns. r_k < 1 reduces it.

### 8.3 Ranked mechanisms

**A. Size-selective capacity with availability weighting and a coarse threshold. ESSENTIAL (it is the framework), but by
itself it is expected to give weak sorting of possibly the wrong sign; treat A-only as the control experiment.**

- Parameters: (1) Theta_c = (U_c/U0)^2, the coarse threshold as a fraction of launch kinetic energy; (2) mu = capacity
  ratio coarse/fine. (Theta_f is small and may be set to 0.)
- Ranges for 0.3 mm sand + 2-10 mm gravel: Theta_c about 0.005-0.16 (central 0.02-0.06) from U_c = 0.35-0.95 m/s and
  U0 = 2.4-4.8 m/s (sec. 2.1 **[calc]**); Theta_f about 0.001-0.01. mu about 0.3-3: Othman et al. give |p| <= 0.5 with the
  sign depending on what is held fixed **[P]**; the Wilcock-Crowe relations give an effective 0.1-0.85 at 5-20 Pa **[calc]**;
  a friction-factor argument (capacity proportional to c_f^1.5 u^3, c_f rising with D) gives > 1. Default 1.
- Expected pattern (P0, P1): with mu = 1, sorting only in the slow band: fines-only deposition on the tops of
  accreting horns and at the swash limit (fine cap), fines-only erosion in the upper part of eroding bays (coarse
  lag). With mu < 1 the same sign everywhere: finer horns, coarser bays. With mu > 1 the reverse: coarser horns.
  So the sign of the A-only horn-bay contrast is a direct readout of which fraction is effectively more mobile.

**B. Fraction-specific relaxation (settling lag / adaptation length). ESSENTIAL-TO-RECOMMENDED: cheap, independent of the
uncertain sign of mu, reduces artificial mixing, and acts at deposition.**

- Parameters: lambda_f = l_f / S and lambda_c = l_c / S, adaptation length over swash excursion S (equivalently the
  Pritchard-Hogg numbers E_k = w_s,k / (tan(beta) U)).
- Ranges: l_f about 1.2-2.5 m from h_s U / w_s, possibly as short as 0.1-0.3 m with the near-bed correction; l_c about
  0.1-0.5 m (settling) or tens of grain diameters (saltation **[M]**). With S = 10-20 m: lambda_f about 0.01-0.25
  (central 0.1), lambda_c about 0.005-0.05 (central 0.02). E_f = 0.14-0.40; E_c = 0.7-4.6 **[calc]**. Ratio l_f/l_c
  between about 1 and 10, default 5.
- Expected pattern (P3): coarse-enriched seaward faces/tips of horns, fine-enriched swash limit, horn backs and upper
  bay flanks; a fining-upward trend across the swash on a plane beach. Modest amplitude (Pritchard & Hogg: lag-driven
  fluxes at most about 10% of advected fluxes **[P]**), growing with (l_f - l_c)/(cusp spacing).
- Side effect to watch: lag smears fine deposition over several cells, which acts like extra smoothing and may change
  cusp growth rate or spacing; check against the baseline with F_f = 1.

**E. Composition-dependent mobility (hiding/exposure and the sand-content effect; "coarse grains overpass sand and are
trapped by gravel"). RECOMMENDED first optional switch; the analogue of the feedback that organises sorted
bedforms and stone stripes (P4).**

- Minimal form: U_c^2(F_f) = U_c0^2 * [ chi + (1 - chi) * exp(-F_f / F_0) ], where U_c0 is the threshold on a pure
  gravel surface and chi < 1 the relative threshold on a sand-rich surface. A capacity version (mu_c rising with F_f)
  acts over the whole swash instead of only the slow band and is the stronger option. Optionally raise the fine
  threshold on gravel-rich surfaces, U_f^2(F_c) = U_f0^2 * (1 + (eta - 1) F_c).
- Ranges: chi about 0.1-0.6 and F_0 about 0.05-0.15 from the Wilcock & Crowe relations (tau*_rm falls from 0.036 to
  0.021 with an e-folding surface sand fraction of 1/20; coarse reference stress on a sand-rich surface is 0.13-0.3 of
  the uniform-gravel threshold and 0.4-0.6 of its value at F_s = 0.1) **[P for the relations, calc for the ratios]**. In the
  capacity version, for 0.3 + 5 mm the Wilcock-Crowe coarse transport rate per unit surface fraction is about 3 times
  higher on a sand-rich (F_s = 0.9) than on a gravel-rich (F_s = 0.1) surface at 5 Pa, about 1.5 times at 20 Pa, and
  tens of times near threshold (2 Pa) **[calc]**. eta about 3-10 **[calc]**, usually unimportant because swash stresses
  (5-20 Pa at 1-2 m/s with c_f = 0.005) far exceed sand thresholds.
- Closed-form alternatives for two fractions: Wu et al. (2000) exposure probabilities; Egiazaroff / Ashida-Michiue
  (sec. 2.2) **[S]**.
- Expected pattern: coarse grains keep moving over sandy surfaces and stop on gravelly ones, so coarse patches grow and
  sharpen. Prediction: bimodal surface composition (cells either gravel-armoured or sandy), texture boundaries
  sharper than relief boundaries, hysteresis (a coarse patch outlives the forcing that made it), strongest at
  intermediate bulk sand content. WHERE the patches sit (horn or bay) is not set by E; it is inherited from whatever
  weak fractionation A/B/C/D provide. Risk: runaway armouring of the upper beach that freezes the morphology.

**C. Composition-dependent infiltration (water loss from parcels). OPTIONAL, but the most beach-specific mechanism, the
classical explanation for coarse, steep, accreting patches, and the source of the clearest field tests.**

- Rule: above the groundwater exit elevation, dw/dt = -w K(F_f)/h_s (deterministic), or eliminate the parcel with
  probability dt K(F_f)/h_s as in Coco et al. (2004) **[P]** (stochastic). Apply the water weight inside the competence
  term, K_k = alpha mu_k max(w U^2 - U_k^2, 0), so that a parcel that has lost water is less able to carry coarse
  grains (P2). K(F_f) from the She et al. (2007) bimodal law (sec. 4.2) **[P]**, or simply K_c for F_f < lambda_c dropping
  steeply to K_f at lambda_c.
- Parameters: per-swash water-loss fraction on clean gravel phi_c = 1 - exp(-I_c), with I_c = K_c T_s / h_s (T_s = time
  spent above the exit point); critical fines fraction lambda_c. (I_f for sand is about 0.005-0.06; set to 0.)
- Ranges: phi_c about 0.05-0.5. Anchors: 2% of uprush volume is the modelled onset of morphological significance at K
  about 0.01 m/s **[P, abstract]**; 33% (1.3 mm) and 52% (8.4 mm) in a large lab swash on a drained beach **[P]**;
  unit-gradient estimate 40% at K = 0.01 m/s **[calc]**. lambda_c = n_g (1 - n_s)/(1 - n_g n_s) about 0.3-0.4 **[P]**.
- Expected pattern: on clean-gravel surfaces uprush water is lost, so returning parcels are fewer/weaker and less
  competent: coarse grains carried up are stranded while fines can still leave. Coarse, permeable patches accrete,
  steepen and stay clean: a positive feedback between texture, permeability and relief, located where parcels spend
  longest above the exit point (upper swash, horns). Because K collapses once fines exceed about 30%, the feedback is
  thresholded. Predictions: (1) relief and steepness of coarse patches increase with their permeability only while
  their fines content stays below lambda_c; (2) horn-bay permeability contrast of one to two orders of magnitude for a
  modest textural contrast when bulk sand content is 20-35%; (3) beaches with bulk sand above about 35-40% behave like
  sand beaches whatever the gravel size.
- Caveats: (i) in the same particle framework, uniform K >= 0.003 m/s suppressed cusps and built a ridge, and
  infiltration concentrated in BAYS (Coco et al. 2004 **[P]**), whereas a shallow-water model found permeability favours
  cusps (Dodd et al. 2008 **[P]**). Run a uniform-K sweep first. (ii) Without the competence coupling (w inside the
  threshold term) water loss just dumps the mixed load; fines then clog the patch (F_f passes lambda_c, K collapses), a
  built-in negative feedback. Real open-framework gravel lets sand fall into the subsurface (Wilcock & Crowe **[P]**); a
  rule sending fines deposited on an under-filled surface partly into the substrate would mimic this at the cost of a
  parameter. (iii) Needs a water-table/exit-point elevation; without tides use a fixed elevation and vary it.

**D. Composition-dependent bed friction. OPTIONAL, last (it alters the baseline).**

- Rule: drag term dU/dt = ... - c_f(F) U |U| / h_s, with c_f from the log-law using ks = 2.5-3 times the surface size
  (sec. 5), or c_f = F_f c_ff + F_c c_fc.
- Parameters: friction number Phi_f = c_ff S / h_s and ratio R_cf = c_fc / c_ff.
- Ranges: c_ff about 0.003-0.005 and c_fc about 0.005-0.03 for h_s = 0.02-0.10 m **[calc]**; R_cf about 2-6; Phi_f about
  0.3-1.5 for S = 10-15 m, h_s = 0.05-0.10 m. Field swash values of 0.01-0.06 are larger than grain-roughness estimates
  **[snip]**.
- Expected pattern: friction makes backwash slower than uprush at a given elevation, which creates the competence
  ratchet of P2 for a thresholded coarse fraction (coarse stranded toward the landward part of the zone where uprush
  is competent). With composition-dependent roughness this is self-reinforcing on coarse patches. But higher friction
  also raises stress at a given speed, which works the other way. Net effect uncertain; exploratory.
- Why last: the baseline is frictionless, so drag changes run-up and cusp spacing before any sorting question is
  asked. If used, re-establish the uniform-friction single-fraction baseline first.

### 8.4 Summary table

| Mech. | Status | Dimensionless parameters | Plausible range (0.3 mm + 2-10 mm) | Expected sorting signature (hypotheses) |
|---|---|---|---|---|
| A threshold + availability | essential framework; control case | Theta_c = (U_c/U0)^2; mu = alpha_c/alpha_f | 0.005-0.16 (central 0.02-0.06); 0.3-3 (default 1) | weak; sign follows mu: mu <= 1 gives fine caps on accreting horns and coarse lag in eroding bays (opposite to the usual field pattern); mu > 1 gives coarse horns |
| B relaxation / lag | essential-to-recommended | lambda_f = l_f/S, lambda_c = l_c/S (or E_f, E_c) | 0.01-0.25 and 0.005-0.05; l_f/l_c 1-10 (E_f 0.14-0.4, E_c 0.7-4.6) | coarse on seaward horn faces, fines at swash limit and upper bay flanks; modest |
| E composition-dependent mobility | recommended option | chi (coarse threshold on sand relative to gravel); F_0 | 0.1-0.6; 0.05-0.15 | sharpening, bimodal texture, persistence; location inherited |
| C composition-dependent infiltration (with competence coupling) | optional; main candidate for coarse horns | phi_c (per-swash water loss on clean gravel); lambda_c | 0.05-0.5; 0.3-0.4 | coarse permeable patches accrete and steepen; thresholded near 30% fines; too much uniform loss may suppress cusps |
| D composition-dependent friction | optional, last | Phi_f = c_ff S/h_s; R_cf | 0.3-1.5; 2-6 | competence ratchet toward upper swash; net sign uncertain |
| bookkeeping | essential | L_a/(max bed change per swash); L_a/D_c | 1-5; 2-4 (L_a about 1-2 cm) | sets speed and sharpness of sorting |
| bulk composition | control variable | initial F_f | test 0.1, 0.3, 0.5, 0.7, 0.9 | |

### 8.5 Suggested experiment ladder

1. T1-T3 unit tests (sec. 8.1).
2. A only (r_k = 1): sweep Theta_c (0, 0.01, 0.03, 0.1) and mu (0.5, 1, 2) at bulk F_f = 0.5. Record horn-minus-bay
   coarse fraction, cross-shore profile of F_c, and cusp spacing/relief relative to the single-fraction baseline. Check
   the P1 sign prediction.
3. A + B: sweep l_f/l_c (1, 3, 10) at fixed l_c; also equal lags (l_f = l_c > 0) to separate "less mixing" from
   "differential lag".
4. A + B + E: sweep chi (1, 0.6, 0.3); look for bimodality and hysteresis (switch forcing off/on).
5. Uniform-K sweep with no composition dependence (does the re-implementation reproduce the Coco et al. 2004
   suppression at K >= 0.003 m/s?), then A + B + C with K(F_f), with and without the competence coupling; sweep
   phi_c (0, 0.1, 0.3) and bulk F_f across lambda_c.
6. Bulk-composition and active-layer-thickness sweeps with the preferred set.
7. D only if time permits.

### 8.6 Caveats on the predictions

- Everything in 8.2-8.4 about pattern and sign is my reasoning from the model rules, not a result from the literature,
  and has not been simulated. Treat each as a hypothesis to be confirmed or refuted by the runs.
- The statement that horns are commonly coarser than bays is taken here from the citations in Coco et al. (2004) **[S]**;
  the detailed observational record, and its exceptions, should come from the team member covering observations.
- If the model can only reproduce coarse horns with a particular ingredient (for example the water-loss competence
  coupling, or mu > 1), that is itself a finding worth reporting, and it points to a field test (measure
  uprush/backwash competence or infiltration on horns versus bays).
- Vertical sorting processes (kinetic sieving, sand infiltration into gravel, shear-induced segregation in sheet
  flow) are outside this minimal scheme.

---

## 9. Could not find / could not verify

- Full text of Masselink & Hughes (1998): the uprush and backwash transport-coefficient values.
- Full text of Masselink & Li (2001), Horn (2002, 2006), Austin & Masselink (2006): modelled or measured infiltration
  volumes per swash on sand vs gravel in the field. No field number for per-swash volume loss on gravel was found.
- Original Egiazaroff (1965), Hirano (1971), Parker (1991), Parker & Klingeman (1982), Krumbein & Monk (1942/43),
  Hazen, Soulsby (1997), Ferguson & Church (2004) texts (formulas are secondary).
- Puleo & Holland (2001) and Raubenheimer et al. (2004) friction values at source (search summaries only).
- Any friction-factor measurement over a mixed sand-gravel swash bed.
- Any published beach-cusp model with more than one grain size.
- Werner & Hallet (1993) abstract; Seminara et al. on bedload sheets; Coco et al. (2007) full text.
- The exact equations (images) in Coco et al. (2004) for the flux, the diffusion term and the exit-point velocity.
- Bagnold (1940), Grant (1948), Duncan (1964) originals.
- Any measurement of sand-gravel mixture conductivity on a real cusp (horn vs bay).

## 10. Source list (URLs actually opened)

1. Wilcock & Crowe (2003) J. Hydraul. Eng. 129:120-128. https://sitesreservoirproject.riptideweb.com/references/REF21/_Ch07_FluvialGeomorphology/WilcockandCrowe_2003.pdf
2. Dodd, Stoker, Calvete & Sriariyawat (2008) JFM 597:145-169. https://upcommons.upc.edu/bitstreams/f021530d-ca34-46e1-8d3d-0006e605a53b/download (record: https://upcommons.upc.edu/entities/publication/a8fe65a1-ccc9-4b3e-99f3-b37fffad828a)
3. Coco, Burnet, Werner & Elgar (2004) JGR 109 C04011. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154
4. Coco, Burnet, Werner & Elgar (2003) JGR 108(C3) 3101. https://www.whoi.edu/science/AOPE/dept/Publications/082.pdf
5. Butt, Russell & Turner (2001) Coastal Eng. 42:35-52. https://uol.de/f/5/inst/icbm/ag/mbgc/Publikation/Butt_etal_swash_infiltration_CoastEngin_2001.pdf
6. She, Horn & Canning (2007) Defra/EA R&D Technical Report FD1923/TR. https://assets.publishing.service.gov.uk/media/602d08ccd3bf7f721c13a3b5/Influence_of_permeability_on_the_performance_of_shingle_and_mixed_beaches_technical_report.pdf
7. Pritchard & Hogg (2005) Coastal Eng. 52:1-23. https://people.maths.bris.ac.uk/~maajh/PDFPapers/CoastalSwash.pdf
8. Kikkert, Pokrajac, O'Donoghue & Steenhauer (2013) Coastal Eng. 79:42-56. https://aura.abdn.ac.uk/bitstreams/6e26e871-b415-41cf-9d80-d9a585e0992c/download
9. Othman, Baldock & Callaghan (2014) Coastal Eng. 83:1-14. https://research.utm.my/wp-content/uploads/sites/62/2017/12/Measurement-and-modelling-of-the-influence-of-grain-size-and-pressure-gradient-on-swash-uprush-sediment-transport.pdf
10. Silva et al. (2012) ICCE, "Sand transport in the swash zone in low-energy wave conditions". https://icce-ojs-tamu.tdl.org/icce/article/download/6797/pdf/28701
11. Masselink & Li (2001) abstract. https://repository.geologyscience.ru/handle/123456789/26452?show=full
12. Turner & Masselink (1998) abstract. http://earthref.org/ERR/50724/
13. Hughes, Masselink & Brander (1997) abstract. https://api.semanticscholar.org/graph/v1/paper/DOI:10.1016/S0025-3227(97)00014-5?fields=title,abstract,year,venue
14. Murray & Thieler (2004) abstract. https://pubs.usgs.gov/publication/70027059
15. Ciavola et al. (1997) abstract. https://sfera.unife.it/handle/11392/1200645
16. Russell et al. (2009) abstract. https://researchportal.bath.ac.uk/en/publications/a-comparison-of-berm-accretion-in-the-swash-zone-on-sand-and-grav/
17. Masselink et al. (2008) abstract. https://researchportal.bath.ac.uk/en/publications/bed-level-change-over-individual-swash-cycles-on-sand-and-gravel-/
18. Gallagher et al. (2016) abstract. https://repository.tudelft.nl/record/uuid:df13ed15-6581-469b-87a6-84e66393c6e6
19. XBeach manual. https://xbeach.readthedocs.io/en/latest/xbeach_manual.html
20. W. Wu lecture notes (hiding/exposure formulas). https://webspace.clarkson.edu/~wwu/Research%20Topics/Wu_Research%20Topic%201%20-Fundamentals%20of%20Sediment%20Transport.pdf
21. Soulsby formulas in code. https://forge.uclouvain.be/asaintamand/cqc_styx_slim/-/raw/main/code/sediment_functions.py
22. Ferguson & Church formula and data in notebook. https://raw.githubusercontent.com/zsylvester/notebooks/master/grain_settling.ipynb
23. MnDOT/NRRA permeability literature review (2020). https://www.dot.state.mn.us/mnroad/nrra/structure-teams/geotechnical/files/permeability-base-task-2-lit-review-final-2020-08-24.pdf
24. USGS Bemidji page (Krumbein & Monk SI form). https://mn.water.usgs.gov/projects/bemidji/results/panel2.html
25. USGS OFR 2012-1234 Appendix 3 (Soulsby threshold use, z0 = d/12). https://pubs.usgs.gov/of/2012/1234/appendix3.html
26. Coco et al. (2004) abstract record. http://earthref.org/ERR/81343/
