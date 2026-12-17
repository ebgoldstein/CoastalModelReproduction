# Modern (2000-2026) quantitative observations of beach cusps on gravel, mixed sand-gravel (MSG) and coarse-sand beaches

Notes for the model-building team. Topic: co-evolution of grain size and cusp morphology; observational targets for a two-fraction (coarse + fine) extension of the Werner & Fink (1993) / Coco et al. (2000) cellular cusp model.

Compiled 2026-10-09.

## 0. How to read these notes

Evidence levels used throughout:

- **primary_read** = I opened the paper (or thesis) itself and read the passage. Where the text was reached through the WebFetch tool's summariser rather than page images, this is flagged "(via text extraction)"; numbers from those passages were re-queried once for confirmation but could still carry extraction error.
- **secondary_read** = I read another source describing the result (the describing source is named).
- **abstract_only** = only the abstract was reachable (counted as primary_read for what the abstract says, nothing more).
- **memory_unverified** = I believe it but could not open a source. Use with caution; do not cite as fact.

Figure-reading caveat: values marked "(read off figure)" are my visual estimates from published plots, not numbers printed by the authors.

Sources that I tried and could NOT open in full are listed in Section 4; open questions the literature does not answer are in Section 3. Nothing in these notes was invented to fill those gaps.

---

## 1. Source-by-source extraction (sources actually opened)

### 1.1 Guest & Hay (2019) Marine Geology 416:105984 + Guest (2020) PhD thesis, Dalhousie (Chapter 5 = the 2019 paper)

- Citation: Guest, T.B., Hay, A.E. (2019) "Timescales of beach cusp evolution on a steep, megatidal, mixed sand-gravel beach", Mar. Geol. 416, 105984, doi:10.1016/j.margeo.2019.105984. Thesis: Guest, T. (2020) "Morpho-sedimentary dynamics of a megatidal, mixed sand-gravel beach", PhD, Dalhousie Univ., http://hdl.handle.net/10222/78924.
- URLs opened: Semantic Scholar API record for the DOI (abstract); thesis record https://dal.scholaris.ca/handle/10222/78924 (abstract, read in browser); thesis full text via the repository's own extracted-text bitstream https://dal.scholaris.ca/server/api/core/bitstreams/0293950c-e9ff-42e9-aadf-a6547da3b056/content (read through WebFetch text extraction, offsets 0-295000 of 347422 chars). The journal article page itself (ScienceDirect) was blocked.
- Evidence: abstract = primary_read; thesis chapter details = primary_read (via text extraction; key numbers re-queried and confirmed).

Site: Advocate Beach, Nova Scotia, head of Bay of Fundy. Megatidal (8-12 m range). Beach-face slope ~1:10 (0.12 on the upper third where cusps occur). Sediment: medium sand to cobbles/boulders > 20 cm, poorly sorted, generally well mixed across-shore and at depth. Hydraulic conductivity (from Guest & Hay 2017, cited in thesis): ~12e-4 m/s in the upper 5 cm, < 8e-4 m/s in the underlying 45 cm. Maximum rate of tidal water-level change 3 m/h = ~0.007 m/s (~0.4-0.5 m/min) of across-shore shoreline translation.

Method: tower video (2 Hz, ~6 h per daylight tide), 21 Sep - 8 Oct 2015. Shorelines from 3-min image averages (each spans 30-45 swash cycles; swash period 4-6 s). Cusp wavelength = mean alongshore horn spacing; amplitude Ay = half the mean horn-bay cross-shore offset of the shoreline contour (a HORIZONTAL amplitude, not vertical relief). Timescale = e-folding time of exponential fit to amplitude growth / relict decay.

Results:

| Event (yearday, tide) | wavelength (m, mean +/- sd) | horizontal amplitude Ay (m) |
|---|---|---|
| 273B | 3.88 +/- 1.10 | 0.32 |
| 274B | 3.13 +/- 0.54 | 0.20 |
| 275B | 2.75 +/- 0.63 | 0.13 |
| 276B | 6.29 +/- 0.39 | 0.61 |
| 281A | 3.79 +/- 0.53 | 0.46 |

- Nine cusp events in ~2 weeks; five in daylight (table above). Abstract: mean wavelengths 3-6 m.
- Forcing during cusp events: offshore Hs of order 0.1 m (e.g. 0.07-0.16 m), wind-band Tp 4-6.5 s; swash-zone width 3-5 m. Thesis Ch.3: "fairweather" conditions with maximum runup under ~4 m favour cusps; Hs >~ 0.5 m gives an energetic shorebreak and a featureless, sandy-surfaced beach.
- Cusps confined to the upper third of the beach face, near the high-water line. They form at high tide and through early ebb; they are destroyed or reworked at the next high tide. No well-formed cusps at mid-tide (shoreline moving too fast) and none at the low-tide shoreline.
- Timescales: e-folding growth and decay times 10-20 min in 3 of 4 fitted cases (abstract: 10-30 min). Relict-field to new-field transition ~1 h (event 281A: 5 m/0.5 m relict -> 4 m wavelength; amplitude dipped to 0.2 m then recovered to 0.5 m) and ~50 min (event 276B: relict 4 m/0.5 m -> new 6 m/0.8 m; relict planed nearly flat in ~10 min). Minimum formation timescale O(10) min = O(100) swash cycles (deduced from absence of mid-tide cusps: 3-5 m swash width / 0.007 m/s). The author states this is about an order of magnitude faster than typically reported for sand.
- Sorting: pronounced; gravel/cobble on horns, sand in bays, as bands extending up to ~20 m seaward of the high-tide line. NO numerical horn/bay grain sizes are given (qualitative only).
- Grain-size sensitivity (event 275B): at high tide the surface was sand-covered and no cusps formed; cusps formed on the ebb only once the shoreline reached the mixed sand-gravel surface. Author's conclusion: availability of coarse grains appears to shorten the timescale; segregation seems intrinsic to MSG cusp evolution, but whether sorting is cause or effect is explicitly left unresolved.
- Volume: in event 281A horns gained and bays lost sediment with near-zero net change (< 1 m3 in the control region): horn accretion and bay erosion both matter.
- Hypothesised feedback (thesis Ch.5; also paraphrased by Pitman et al. 2024): (1) on uprush the coarse tail drops first at incipient highs; (2) coarse accumulations protrude, are rough, slow and divert flow; (3) diverted flow strengthens backwash in incipient bays; (4) capacity falls on horns and rises in bays, so coarse grains mobilised in bays end up on horns; (5) fines stay suspended / go into pore space / to the landward bay edge; (6) armouring and interlocking stabilise horns while coarse grains lying on the sandy bay floor stay mobile (overpassing); (7) infiltration through coarse horns reduces backwash there.
- Not given: lambda/S ratio (but wavelength 2.75-6.29 m vs swash width 3-5 m gives lambda/S of roughly 0.6-2, my arithmetic, not the authors'); vertical relief; comparison with W&F/Coco predicted number of swash cycles.

### 1.2 Guest (2020) thesis Chapter 6: tide-to-tide bed level vs surface mean grain size (Advocate Beach, Oct 2018)

- URL/evidence: same text bitstream as 1.1; primary_read (via text extraction; correlations re-queried and confirmed). Not published as a journal paper as far as I could find.
- Method: RTK GPS (+/-0.02 m) + downward photos processed with wavelet digital grain sizing (Buscombe), ~2500 points over 14 consecutive low tides (tides 14-27); two alongshore transects (LT1 mid-intertidal, most seaward; LT2 near the mean berm position), one cross-shore transect and a dense grid. Only MEAN grain size (MGS) was validated. No well-defined cusps formed during this 2018 experiment (so these are beach-face, not cusp-specific, statistics).
- Sign: bed-level change dz and change in mean grain size dMGS between consecutive tides are POSITIVELY correlated (accretion <-> coarsening; erosion <-> fining).
  - LT1: r = 0.37 (95% CI 0.27-0.47) [figure caption says 0.38]. LT2: r = 0.16 (0.05-0.26).
  - Correlation increases seaward; transects landward of the nominal high-water line: not significant.
  - LT1 by forcing: r = 0.39 (0.25-0.52) for steep waves (H0/L0 > 0.01) and 0.36 (0.22-0.49) for low steepness, i.e. no forcing dependence. LT2: 0.30 (0.15-0.44) steep, 0.06 (-0.08-0.21) low (n.s.).
  - Classes on LT1 (threshold +/-0.02 m): accretion (N=57): 86% coarsened; erosion (N=90): 56% fined. So accretion -> coarsening is strong; erosion -> fining is only slightly better than a coin toss.
  - Mean grain size by class (LT1): accreting points 25.7 +/- 6.7 mm; no-change 20.7 +/- 7.5 mm (N=165); eroding 19.6 +/- 7.5 mm.
- "Smoothing" signature: dz is negatively correlated with the previous tide's dz (centroid about -0.5) and with the previous tide's MGS (about -0.2): ephemeral coarse/fine patches (relief <= ~5 cm) built on the ebb are erased on the next flood. Patches persisted several tides only within ~10 m of the high-water line.
- Forcing vs texture: alongshore-mean MGS on LT1 strongly NEGATIVELY correlated with wave energy and steepness (r = -0.79 with 4*sigma_p wave height; r = -0.84 with H0/L0); LT2 r = -0.24 (n.s.). Energetic forcing -> surface fining (sand veneer) across the intertidal; fairweather -> coarsening.
- Stated caveat: grain-size estimates saturate above ~20 mm, which may bias some relationships.

### 1.3 Guest & Hay (2021) J. Mar. Sci. Eng. 9(4):413 (open access)

- Citation: Guest, T.B., Hay, A.E. (2021) "Small-scale morpho-sedimentary dynamics in the swash zone of a megatidal mixed sand-gravel beach", JMSE 9, 413, doi:10.3390/jmse9040413.
- URL opened: https://mdpi-res.com/d_attachment/jmse/jmse-09-00413/article_deploy/jmse-09-00413.pdf (full PDF read, pages 1-21). Evidence: primary_read.
- Site as 1.1. Experiment 14-27 Oct 2018 (27 tides). Four collocated ultrasonic range sensor + camera pairs, 0.9 m apart alongshore (2.7 m span), 0.75 m above bed; range at 6 Hz, images at 0.2 Hz; image footprint 1.42 x 0.85 m; wavelet digital grain sizing, mean grain size only (RMSE vs sieve 3.35 mm). Deployed on five high tides, all with Hs < ~0.5 m and runup distance < ~4 m; tides 19 and 27 analysed. Painted tracer cobbles 22.4-63 mm (only 45-63 mm class tracked).
- Sign: "increases in bed level corresponded to increases in mean grain size" (headline conclusion). No correlation coefficient is given; the co-variation is established by visual inspection of ~1-1.5 h time series.
- Lead/lag (tide 19): the upward trend in mean grain size as the swash edge first reached the sensors (11:10-11:20) PRECEDED the onset of the upward bed-level trend. Under one sensor, later fining also preceded a similar, lagged bed-level trend. Discussion: shoreward-migrating coarse bands at the swash leading edge "appeared to precede any substantial changes in bed elevation" in both tides. So at swash-zone scale, texture change leads relief change by order minutes to ~10 min.
- A coarse mound under one sensor "initially resembled a developing cusp horn", then widened alongshore over tens of minutes into an alongshore-uniform berm (max bed rise ~0.2 m). MGS range in the series ~20-40 mm (read off figure).
- Cross-shore texture structure within the swash: coarsest at the leading (landward) edge of the swash on both flood and ebb; finest in the mid-swash; coarsening again expected at the step.
- Swash-event statistics: bed-level change between successive swashes is mostly near zero, roughly +/-30 mm extremes (read off figure), quasi-Gaussian but peaked (kurtosis 5.1 and 5.4); largest changes near the swash leading edge; UNcorrelated with swash height. Net change is the sum of many small +/- events.
- Cobble tracers (tide 19): net transport shoreward where the bed was coarse berm material (stations 1-2), near zero net but highly variable on the fine bed (stations 3-4). Cumulative (gross) transport per cobble increased from ~0.2 m on the coarse bed to ~2 m on the sandy bed (read off figure). Cobbles diverge from mid-swash (up above, down below). Interpretation by authors: coarse grains overpass a fine bed (low pivot angle, high exposure) and are trapped on a coarse bed (high pivot angle, plus weaker backwash from infiltration and roughness).

### 1.4 Pitman, Coco, Hart & Shulmeister (2024) Geomorphology 447:109026 (open access, CC BY)

- Citation: Pitman, S.J., Coco, G., Hart, D.E., Shulmeister, J. (2024) "Observations of beach cusp morphodynamics on a composite beach", Geomorphology 447, 109026, doi:10.1016/j.geomorph.2023.109026.
- URL opened: Newcastle University ePrints record https://apps-eprint4-l.ncl.ac.uk/295528 and its full-text PDF (all 17 pages read). Evidence: primary_read.
- Site: Amberley Beach, Pegasus Bay, NZ; 27 Jun - 16 Jul 2021. Composite beach: gravel upper foreshore D50 = 5.5 mm; sandy lower beach face 0.5 < D50 < 2 mm; native beach ~30% sand. Hs mean 2 m; tidal range ~2 m. Usual cusp spacing 20-35 m.
- Method: daily low-tide UAV SfM DEMs (350 x 40 m), two 25 Hz 2D lidar profilers (one on a horn, one on the adjacent bay; 30-min profiles), cameras. Surface texture mapped only qualitatively (sand vs gravel) from orthophotos and from "darkest-pixel" time-lapse images in which gravel (high infiltration) appears dark and sand (low infiltration, saturated) light. No grain-size numbers for horns vs bays; the authors say they could not tell whether there was sorting within the gravel.
- Cusp detection: alongshore power spectrum of elevation contours; well-developed cusps spacing ~30 m (k ~ 0.03 1/m).
- Event 1 (storm, Hs to 4 m, Tz to 19 s): destruction. Lower-beach horns cut by 0.5 m with little change in bays; upper-beach bays infilled ~0.3 m. Lidar: all upper-beach horn erosion happened on three successive RISING tides (horn face cut back 3 m and ~0.5 m vertically per tide, bay infill ~0.25 m). Horn removal coincided with overall surface FINING (gravel stripped from mid-beach, left as a narrow band above the 2.5 m contour) exposing the relatively impermeable sand.
- Re-emergence on the first falling tide after the storm peak (Hs still ~2-2.5 m): 0.25 m horn accretion + comparable bay erosion -> cusp amplitude 0.4 m, mostly within 2.5 h of high water. Imagery: an initially incoherent sand/gravel patchwork organised into alongshore-rhythmic high-infiltration (gravel, horn) and low-infiltration (sand, bay) zones in 1-2 h (< 3 h). Authors infer lateral segregation of gravel to horns and sand to bays is the primary mechanism of re-emergence. These first horns were irregularly spaced and tied to remnant upper-beach relief; they were planed again by Hs ~2 m waves a day later.
- Event 2 (Hs < 1.5 m falling to < 0.6 m, 1-6 Jul): slow return over ~5 days. Gravel initially covered the whole beach face and was NOT immediately worked into cusps; an isolated horn sat on a coarser gravel patch. Regular cusps emerged only as gravel consolidated onto the upper beach and sand became dominant lower down (3-6 Jul). Largest horns sit on coarse deposits; sand-dominated stretches had damped cusps. Growth mechanism switched from horn accretion (first days) to bay erosion (last days) as wave energy fell.
- Spacing adjustment was non-uniform alongshore and went both ways at once: in one section spacing ~halved (new horns appeared between old ones, 100 m -> 45 m signal), in the other spacing ~doubled (alternate horns removed, 23 m -> 45 m), while estimated runup rose from 0.6 to > 1.2 m.
- Event 3 (Hs 2 m -> 0.5 m, 12-15 Jul): 0.5 m of horn accretion in one day gave 34 m spacing; next day new horns (0.5 m accretion) appeared between them -> 26 m spacing, while runup DEcreased. Then 0.2-0.5 m of bay erosion sharpened the pattern. Gravel cover expanded ~10 m seaward; clear spatial match between emergent horns and coarse surface sediment.
- Tide: lower beach accretes on flood, erodes on ebb. The developing horn grew mostly on ebb tides (0.25 m) but also on floods (0.1 m); the bay eroded mainly on FLOOD tides (0.25 m).
- Formation timescales at this site: ~2.5-6 h (energetic, falling tide, gravel available over sand) to 12-24 h for a regular field, to ~5 days (low energy, sediment not yet arranged). Authors' explanation of why Advocate (MSG; tens of minutes) is faster than Amberley (composite): at an MSG beach sand and gravel are co-located everywhere; on a composite beach gravel must first be moved cross-shore onto the sandy lower face before alongshore sorting can act.
- Other facts quoted there (secondary_read): Masselink & Li (2001) D ~1.5 mm as the size above which infiltration significantly steepens the beach face; O'Dea & Brodie (2019) well-developed sand cusps between consecutive low tides (~12 h), ~0.3 m amplitude and 4 m cusp depth; Holland (1998) planar -> well-developed cusps typically takes a number of days at Duck; Longuet-Higgins & Parkin (1962) gravel overlying sand is highly mobile and is readily reworked into horns; Daly et al. (2021, XBeach, sand beach with several fractions) fines go offshore, coarse armours the swash zone, and lateral coarse/fine segregation into horns/bays is more pronounced on the falling tide.

### 1.5 Matsumoto, Young & Guza (2020) Earth and Space Science 7:e2020EA001366 (open access)

- URL opened: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2020EA001366 (full text read in browser). Evidence: primary_read.
- Site: Torrey Pines State Beach, California, ~2 km; bimodal: sand D50 = 0.23 mm and gravel/cobble D50 = 52.7 mm (long axis). 41 roughly weekly truck-lidar surveys, Nov 2018 - Sep 2019; lidar-based sand vs gravel/cobble classification (binary, no grain sizes).
- Pure sand cusps: wavelength ~25 m, horizontal amplitude 2-4 m, alongshore uniform, ~50 in a row.
- Composite cusps (gravel/cobble horns, sandy bays): "long" 20-25 m (horizontal amplitude 2-3 m) and "short" 10-15 m (~1 m). Composite cusps had wavelengths similar to, but often SHORTER than, the sand cusps, and were MORE alongshore-variable in amplitude and wavelength. Short (11-20 m) cusps were essentially always composite and essentially only in winter when the beach was eroded and gravel exposed (cover > 75% in winter, < 25% in summer). 21-40 m cusps occurred all year, composite or all-sand, regardless of erosion/accretion state.
- Mean horizontal amplitudes 1.1-4.4 m; mean VERTICAL amplitudes 0.07-0.21 m (half peak-trough).
- Composite mega-cusps 200-400 m (horizontal amplitude 2-10 m) in winter; small composite cusps clustered in the gravel-rich mega-cusp bays and were absent from the sandy mega-cusp horns (i.e. cusp occurrence tracks where the coarse fraction is exposed).
- Also cites Pitman et al. (2019, Cont. Shelf Res.): composite cusps with gravel horns and sandy bays, wavelength ~20-30 m (secondary_read).
- No timescale shorter than a week, no swash measurements.

### 1.6 Nuyts, Li, Hickey & Murphy (2021) Geosciences 11(4):148 (open access)

- URL opened: https://mdpi-res.com/d_attachment/geosciences/geosciences-11-00148/article_deploy/geosciences-11-00148.pdf (pages 1-10, 12-24 read). Evidence: primary_read.
- Site: Long Strand, Co. Cork, Ireland. Coarse SAND, D50 = 0.673 mm, well sorted; beach-face slope tan(beta) = 0.11; mesotidal. 23 UAV surveys, Mar-Sep 2019. Swash excursion S was NOT measured: it was computed from the Stockdon et al. (2006) parameterisation.
- Three tiers of cusps:

| Tier (elevation) | spacing mean (range) m | CV of spacing | amplitude (vertical horn-bay) m | cusp depth (cross-shore) m | behaviour |
|---|---|---|---|---|---|
| Lower (1-2.5 m) | 11.09 (6.5-16.7) | 0.26 | 0.17 | 6.52 | reform every tide; present only when Iribarren number < 1.55 |
| Mid (2.5-3.5 m) | 18.17 (11.1-38.5) | 0.30 | 0.39 | 10.72 | change every few days to weeks |
| Upper (~6 m) | 40.26 (37.7-40.9) | 0.02 | 0.84 | 15.38 | relict for 6 months; last active when S = 32.5 m |

- Spacing vs (estimated) horizontal swash excursion, lower-tier cusps: lambda = f*S with f = 1.6 gives RMSE 4.71 m, r2 = 0.64; best-fit f = 1.16 (RMSE 2.03 m). Edge-wave formula r2 = 0.09. Sunamura (2004) formula overpredicts with A = 1.35; fits with A = 0.70.
- Other scalings (all vs estimated S): vertical amplitude = 0.023*S (R = 0.70), cusp elevation = 0.171*S, cusp depth = 0.636*S. Amplitude vs spacing r2 = 0.47 (Nolan et al. 1999 multi-site r2 = 0.23; O'Dea & Brodie 2019 r2 = 0.94, both quoted there). Amplitude/spacing ~0.015-0.021 (my arithmetic from tier means).
- Persistence/hysteresis: once a spacing is incised high on the beach it persists until waves large enough to reach it recur; regularity (low CV) is highest for the oldest, highest cusps.
- No horn/bay grain-size data.

### 1.7 Adusei, Stark, Hubler & Hsu (2026) JGR Earth Surface 131:e2025JF008877 (open access)

- URL opened: University of Delaware repository https://udspace.udel.edu/items/84ebaa8f-917f-4262-bfcd-f52e77be79b4 and its PDF (pages 1-19 read). Evidence: primary_read.
- Site: Duck (FRF), North Carolina; sand, d50 ~0.3 mm; beach gradient ~5.4 deg; tidal range ~1 m. Two days (7-8 Nov 2023), Hs 0.6-0.8 m, Tp ~10 s. Cusp spacing 29-30 m; horn-bay elevation difference along the alongshore profile ~0.4-0.5 m (read off figure). Cusps were still evolving: horns gained ~10-23 cm, one bay lost ~15 cm, features shifted 2-3 m alongshore in a day.
- NULL RESULT for grain size: horns d50 = 0.34 +/- 0.01 mm, bays 0.34 +/- 0.03 mm (range 0.29-0.38).
- But strong horn/bay contrast in other bed properties: gravimetric moisture horns 4-6% vs bays 9-23%; relative density horns 7-23% (very loose) vs bays 38-83%; penetrometer strength horns 14-22 kPa vs bays 44-82 kPa; friction angle 32-33 deg vs 36-43 deg. Horn properties resembled the cusp-free beach. Interpretation: horns are freshly deposited, loose, dry; bays are repeatedly swash-worked, wetter and denser (less erodible).
- Horn-divergent swash was observed visually (not measured).
- Literature statements made there (secondary_read): coarser horns/finer bays reported by Antia (1987), Longuet-Higgins & Parkin (1962), Nolan et al. (1999), Williams (1973) on MSG or coarse-sand beaches; NOT evident on fine/medium sand (Coco et al. 2003; Duong & Fairweather 2011; Emery 1960; van Gaalen et al. 2011). Longuet-Higgins & Parkin (1962) and Williams (1973): a fixed volume of water drained within a few seconds on horns but took many seconds to minutes in bays (higher permeability on horns).

### 1.8 Coco, Burnet, Werner & Elgar (2003) JGR 108(C3), doi:10.1029/2002JC001496

- URL opened: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2002JC001496 (full text read in browser). Evidence: primary_read.
- Site: Duck, NC. Mean sediment diameter ~0.45 mm; foreshore slope ~0.1 after calm periods (0.07-0.085 after storms).
- Formation episodes:
  - A (after a storm planed 25 m / 0.25 m cusps): new cusps started at high tide as the storm waned; 0.25 m max height and 35 m spacing by next morning (~12 h); 0.5 m height and 22 m spacing three days later (Hs ~0.5 m). Note spacing DEcreased 35 -> 22 m as waves dropped.
  - B (bulldozed from 0.75 m to < 0.2 m): re-formed to 0.35 m height at 30 m spacing within ~1 day (Hs 0.6 m).
  - C (bulldozed from 0.5 m to < 0.1 m at noon): re-formed to 0.5 m height, 30 m spacing by that evening (~6-8 h, i.e. roughly half a tidal cycle; Hs 0.6 m). Same spacing as before bulldozing.
  - Storms (surf-zone Hs > 1 m, alongshore current > 0.6 m/s) planed the cusps and cut a scarp at former horn positions.
- Swash-flow signatures: (1) bay swash lags horn swash; the lag grows with cusp height and with horn-bay slope difference (R2 0.62-0.86 across experiments). (2) Rate of cusp-height growth (horn-bay differential erosion) first increases with lag, peaks at a normalised lag of ~0.10-0.15, then declines toward zero (negative feedback, saturation). Model (Coco et al. 2000 code initialised with surveys) reproduced these within scatter except parts of experiment A (infragravity modulation).
- No grain-size data. Model there used carrying capacity proportional to velocity squared (flux ~ u^3).

### 1.9 Coco, Burnet, Werner & Elgar (2004) JGR 109, doi:10.1029/2003JC002154

- URL opened: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154 (body paragraphs read in browser). Evidence: primary_read.
- Same three Duck experiments (Sept 1994; sediment ~0.45 mm; slope ~0.1; 1 m tide; surveys every 3-4 h).
- NULL RESULT for sorting at Duck: horn vs bay d50 differences were smaller than one standard deviation (0.25 mm) in seven of nine samples (data of Burnet 1998), so the authors treat alongshore differences in infiltration from grain size as probably insignificant at that site. The same paragraph lists papers that DO report coarser horns (Kuenen 1948; Russell & McIntire 1965; Williams 1973; Chafetz & Kocurek 1981; Antia 1987; Masselink et al. 1997) - secondary_read for those.
- Tidal modulation of relief: cusps WANE on the rising tide (bays accrete more than horns; cross-shore extent shrinks) and WAX on the falling tide (bays erode more than horns; extent grows); near high tide horns accrete near the 2 m contour while bays erode near 1 m. Exceptions: on two rising/high tides horns eroded while bays accreted (one with short oblique wind waves). Maximum early growth in height occurs near the upper swash limit.
- Spacing adjustments observed: 30 -> 25 m within ~4 h (exp. A; horns migrated +5 m and -10 m); 25 -> 30 m by merger of two horns within ~5 h (exp. B). Horn orientation swung between about +7 and -12 degrees from shore-normal within a day. Storm destroyed cusps; they did not re-form in the following calmer (accreting) day (exp. C).
- Model findings that matter for a two-fraction extension (these are MODEL results in that paper, not observations): with infiltration represented as a per-step loss probability P = dt*K/dh (dh = 0.10 m), cusp height falls as hydraulic conductivity K rises and cusps do NOT form for K >= 0.003 m/s (a steep alongshore-uniform ridge forms instead); with morphodynamic diffusivity >= 5 m2/s cusps do not form. Typical K for 0.5 mm sand ~0.001 m/s. Smoothing seaward of the swash front explained most of the tidal modulation; infiltration was minor at Duck. Model failed on horn re-orientation/migration and gave erosion/deposition magnitudes off by a factor ~2.
  - Tension to note: gravel has K far above 0.003 m/s, yet gravel and MSG beaches plainly have cusps (Sections 1.1, 1.4, 1.5). A two-fraction model that makes infiltration scale with the coarse fraction everywhere will need horns to survive high K (in the field coarse horns coexist with high permeability), so infiltration cannot simply be "lost water + dumped load" at field values of K for gravel.

### 1.10 O'Dea & Brodie (2024) JGR Earth Surface, doi:10.1029/2023JF007472

- URL opened: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JF007472 (body read in browser). Evidence: primary_read.
- Site: Duck FRF; sand ~0.3 mm; foreshore ~1:12.5 (low-tide intertidal slopes 0.04-0.14); 1 m tide. Hourly 3D lidar over 400 m alongshore, ~15 months of data (Oct 2015 - Jun 2017); swash excursion MEASURED by lidar linescans (5%-exceedance rundown to 5%-exceedance runup, horizontal).
- 88 "active" cusp events (cusps meeting a spectral regularity/prominence threshold just above the low-tide waterline). Mean wavelengths 20.6-41.6 m (80% between 22.7 and 33.7 m); within-field wavelength standard deviation 2.3-16.8 m (mean ~5.9 m, i.e. CV roughly 0.2); mean amplitude (vertical horn-bay difference on a contour) 0.13 m (at 25.7 m wavelength) to 0.51 m (at 41.6 m); 9-20 horns per 400 m.
- Persistence: 22 of 88 active events lasted a single tidal cycle; the longest run of active cusps at every low tide was 4 days (8 tides). Upper-beach cusps persisted weeks to months (one field 7 weeks until a storm with Hs > 2.8 m).
- Conditions: active events had mean Hs 0.70 m, Tp 11.7 s, frequency bandwidth 0.029 Hz, |direction| 9.6 deg, surf-scaling parameter 1.31; all-hours means were 0.87 m, 9.0 s, 0.041 Hz, 13.8 deg, 3.95. Directional spread made no difference. 21% of events had |direction| >= 15 deg. Storms are not a prerequisite: only 14 of 88 events were within 48 h of a storm (mean lag 7.2 days).
- Formation speed and spacing vs swash excursion (pairs printed in the paper; ratios are my arithmetic):
  - smooth beach -> 21.1 m cusps within one tidal cycle (~12 h) with horizontal swash excursion 15.4 m (Hs 0.81 m, Tp 9.7 s): lambda/S = 1.37.
  - one tidal cycle later 28.1 m cusps with S = 22.3 m (Hs 1.60 m, Tp 12.4 s): lambda/S = 1.26. (Spacing INCREASED within one tide as swash grew.)
  - "divergence" event: new lower-beach field of 22.2 m (old one 28.2 m) with S = 14.2 m (Hs 0.75 m, Tp 9.7 s): lambda/S = 1.56. (Spacing DEcreased within one tide; nearly all horns shifted position to make a new regular field.)
- Template effect ("morphological coupling"): the high-tide waterline reached active upper-beach cusps 25 times in 7 weeks: 16 -> a single unified field (2 by downward extension, 14 maintenance); 7 -> lower-beach cusps destroyed (5 by erosion, 2 by bay accretion); 1 -> a separate lower field with a different, shorter wavelength; 1 -> no change. Unification happened even from upper-beach relief of only 0.14-0.18 m, but only under cusp-favourable waves (Hs < 0.8 m, Tp > 9.2 s, bandwidth < 0.04 Hz).
- Destruction: large waves (Hs > 2.8 m), steep waves (Hs > 1.2 m with Tp < 6.8 s) or highly oblique waves (> 35 deg).
- A single cusp's relief (0.51 m) equalled ~37% of the 20-month beach-profile envelope at that location.
- No grain-size data. The authors declined to test spacing theories because the upper-beach template contaminates spacing.

### 1.11 Masselink, Russell, Coco & Huntley (2004) JGR 109, doi:10.1029/2004JC002339

- URL opened: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2004JC002339 (body paragraphs read in browser). Evidence: primary_read.
- Site: Sennen Beach, Cornwall. COARSE SAND, median 0.55 mm (fining offshore); steep upper beach tan(beta) = 0.08; mean spring range 5.3 m. Typical cusp spacing there ~12 m.
- Sequence over nine tides: planar after tide 1; cusps of 19 m spacing formed during tide 2 (the upper beach saw swash/inner-surf action for only ~150 min around high tide); relief increased in tides 3-4; cusps migrated onshore and lost relief in tides 5-7; destroyed in tides 8-9 by energetic wind waves with offshore transport.
- Horn height 0.2-0.3 m. Prominence parameter of Dean & Maurmeyer (built from horn and embayment gradients) was 0.2 after tide 2 and 0.3 after tides 3-4.
- Formation was ACCRETIONARY and mainly on the rising tide: horns steepened from 0.08 to 0.12 by ~0.15 m accretion on the upper face and ~0.15 m erosion low on the face; embayments changed little. Formation coincided with net onshore transport; destruction with offshore transport.
- Swash excursion during formation ESTIMATED at 10 m -> lambda/S = 1.9 (my arithmetic). The authors note that self-organisation (lambda = 1.6*S) predicts 16 m and the subharmonic edge-wave formula 28 m (or 20 m using significant instead of peak period); both "close enough".
- Masselink & Pattiaratchi (1998) swash-circulation parameter (prominence)*(S/lambda)^2 = 0.055 here, described as indicating a well-developed horn-divergent pattern, as seen visually.
- No energetic subharmonic edge waves during initiation (subharmonic energy < 10% of total; pressure and cross-shore velocity in phase on either side of the growing horn).
- Quoted there (secondary_read): Holland (1998), 57 smooth-to-cuspate transitions in 9 years at Duck: spacing only weakly correlated with (estimated) swash length (29% of variance) and barely with edge wavelength (9%). Masselink et al. (1997): more subharmonic/infragravity energy in embayments than on horns, attributed to swash interactions under horn-divergent flow. Sunamura & Aoki (2000): large perturbations (boulders) can trigger cusps.
- No horn/bay grain-size data in this paper.

### 1.12 Abstract-level and secondary items

Each line gives what was actually read.

- Ciriano, Coco, Bryan & Elgar (2005) JGR Oceans, doi:10.1029/2004JC002485 (opened in browser; abstract + site paragraphs; primary_read): Duck, storm-smoothed beach developed 0.25 m high cusps at 32 m spacing which evolved to 25 m spacing and 0.5 m height. Low-mode edge-wave-like energy in the swash INCREASED as cusps grew and its direction flipped as horns rotated: morphology appears to drive the edge waves, not the reverse.
- Masselink, Hegge & Pattiaratchi (1997) ESPL 22:1139-1155 (abstract read on Wiley; primary_read of abstract only): steep, low-energy, microtidal beach, Perth. Cusps planed off when surf-similarity parameter < 1.2 and enhanced when > 1.2. After a small storm destroyed the lower-beach cusps but left a subtle upper-beach remnant, cusps re-formed at the SAME locations with the SAME dimensions: antecedent morphology, not hydrodynamics, set the re-formed pattern; large relief is not needed to seed the feedback.
- Masselink & Pattiaratchi (1998) J. Coastal Res. 14(2) "Morphodynamic impact of sea breeze activity on a beach with beach cusp morphology" (abstract read at https://journals.flvc.org/jcr/article/view/80610; primary_read of abstract only): daily cycle with no net sediment gain/loss. During the sea breeze (higher, shorter waves) cusps were subdued by embayment ACCRETION and lesser horn erosion; afterwards horns accreted and embayments eroded slightly. Mechanism stated: runup is diverted from horn into embayment, so backwash volume is reduced on the horn (it builds) and increased in the embayment (it scours and suppresses the next uprush); the infragravity share of runup energy is larger in the embayment than on the horn.
- Sunamura & Aoki (2000) ESPL 25:329-333 (abstract read on Wiley; primary_read of abstract only): manually flattened patch of a coarse clastic, microtidal pocket beach (Pacific coast of Japan); overhead video. Boulders on the beach face appeared to trigger cusps which then propagated alongshore one after another; in 2.5 h two well-defined cusps with spacings 2.2 and 2.5 m had formed.
- Poate, Masselink, McCall, Russell & Davidson (2014) J. Coastal Res. SI70:645-650 (abstract read on BioOne; primary_read of abstract only): Loe Bar, Cornwall; fine gravel D50 = 3 mm; tan(beta) = 0.118. Under Hs 2-3 m bed-level change of ~1 m occurred mainly by horn growth and decay; under Hs 5.8 m the lower profile eroded > 1.5 m in one tide; recovery was very rapid with defined cusps within 12 h on the falling limb of the storm. Spacing not in abstract (Guest's thesis quotes 25 m for this study: secondary_read).
- van Gaalen, Kruse, Coco, Collins & Doering (2011) Geomorphology 129:131-140 (abstract read at USF Digital Commons; primary_read of abstract only): Melbourne Beach, Florida; fine sand, moderate slope; terrestrial lidar over ~500 m and surface sampling over 5 days. NULL: no significant correlation between grain size and horn/embayment position; but grain-size KURTOSIS varied as cusps evolved; a storm destroyed the cusps and left the sediment better sorted. Whether a cusp eroded or accreted depended on its position in the larger-scale beach morphology. (Guest's thesis gives the grain-size range there as 0.17-0.35 mm: secondary_read.)
- Almar, Coco, Bryan, Huntley, Short & Senechal (2008) Mar. Geol. 254:216-223 (abstract as relayed by the search tool and by Pitman 2024 / Nuyts 2021; secondary_read): Tairua, NZ; 3 years of video; 24 episodes planar -> cuspate -> planar. ~70% of formations began under mildly accretionary conditions. Two destruction routes: storm erosion, and continued accretion that infills the bays and leaves a continuous berm. Spacing changes occur by merging; when a horn disappears the neighbours re-space. Lower cusps can be forced by upper ones.
- Vousdoukas (2012) Geomorphology 141-142:34-46 (as described by Nuyts 2021 and O'Dea & Brodie 2024; secondary_read): Faro Beach, Portugal (steep, mesotidal); 5 months of daily video; 29 formation events; spacings 8-67 m; two tiers with the upper (~3 m MSL) spaced wider than the lower (~1 m); lower tier changed constantly and tended to merge with the upper when Hs > 1.5 m; cusps formed under near-normal, narrow-banded waves but mostly INTERMEDIATE rather than reflective conditions.
- Holland (1998) Cont. Shelf Res. 18:1081-1098 (as described by O'Dea & Brodie 2024, Masselink 2004, Pitman 2024, Adusei 2026; secondary_read): Duck; ~9 years of daily video; 57 formation events from a visibly smooth beach; mean spacings 12.4-38.8 m; planar -> well-developed typically takes a number of days; events tended to follow storms (O'Dea & Brodie argue this is a selection effect).
- Daly, Floc'h, Almeida, Almar & Jaud (2021) Geomorphology 389:107798 (abstract read on the Ifremer Archimer and IRD records; primary_read of abstract only; plus Pitman's description): XBeach simulations seeded by a cusp field observed at Nha Trang, Vietnam (sand). Wave period mainly sets alongshore scale, wave height the cross-shore scale. Cusps weak/absent if waves too small for onshore transport, too oblique or too spread, or if sediment too FINE for the waves. With multiple fractions: coarse sediment tends to sit on horns above the waterline, but otherwise the pattern varies with cross-shore position and tide level. This is a MODEL result.
- Dodd, Stoker, Calvete & Sriariyawat (2008) J. Fluid Mech. 597:145-169 (abstract read at UPCommons; primary_read of abstract only): shallow-water + bed-evolution model. Cusps form on both permeable and impermeable beaches; on the PERMEABLE beach they are accretional, on the impermeable beach erosional; reduced backwash on positive bed perturbations is the positive feedback; flow is horn-divergent in both; spacings near those of a synchronous edge wave. MODEL result. (Compare Coco et al. 2004 where more infiltration suppresses cusps: the two models disagree on the sign of the infiltration effect on cusp growth.)
- Buscombe (2008) PhD thesis, Univ. Plymouth, "Morphodynamics, sedimentation and sediment dynamics of a gravel beach" (abstract read at the Plymouth research portal; primary_read of abstract only): Slapton Sands, pure gravel (D50 roughly 2-8 mm, tan(beta) 0.15-0.25; values from an OCR'd record). Sampling at 5-10 min for 6-9 h, on 24-26 consecutive tides, and fortnightly for a year, with image-based grain sizing. NULL/COUNTER-EXAMPLE: no aspect of morphological change showed a statistically significant association with sedimentological change (an association appeared only after dimensionality reduction; the author blames stochastic noise). Surface grain-size moments were judged unsuitable descriptors beyond one tidal cycle. Step and berm are accretionary, tidally modulated features.
- Austin & Buscombe (2008) Mar. Geol. 249:167-183 (as described in Guest & Hay 2021; secondary_read): gravel beach (Slapton); coarsening accompanied accretion at the berm and step crest, FINING accompanied accretion seaward of the step, and distinct phases of morphological change were generally not reflected in the grain-size signal.
- Horn & Walton (2007) Sediment. Geol. 202:509-528 (as described in Guest & Hay 2021; secondary_read): MSG beach; post-and-ruler bed levels every 10-25 s for 3 h: bed rose on the rising tide and fell on the falling tide; swash-to-swash fluctuations nearly as large as the net change.
- Hay, Zedel & Stark (2014) Earth Surf. Dynam. 2:443-453 (abstract read at Copernicus; primary_read of abstract only): Advocate Beach; surficial median grain size over the lower two-thirds of the intertidal zone DEcreased under more energetic waves, attributed to ~20 cm high, metre-scale ripples that form on the flood and are planed off by swash/shorebreak on the ebb.
- Nolan, Kirk & Shulmeister (1999) Mar. Geol. 157:185-198 (abstract as relayed by search tool, and Nuyts 2021; secondary_read): NZ sand and MSG beaches; cusp spacing, elevation, depth and spacing variance co-vary regularly; AMPLITUDE is the exception and appears controlled by grain size and beach slope (spacing-amplitude r2 = 0.23 as quoted by Nuyts); on MSG beaches wider-spaced cusps sit higher on the beach face.
- Pitman, Hart & Katurji (2019) Cont. Shelf Res. 184:44-53 (abstract read at NZ Coastal Restoration Trust record; plus Matsumoto 2020's description; abstract-level): repeat UAV surveys of 600 m of the same composite beach; cusp morphology linked to surface texture; gravel horns and sandy bays with spacing ~20-30 m (the last from Matsumoto: secondary_read).
- Bujan et al. (2019) Marine Geology, "From fine sand to boulders: examining the relationship between beach-face slope and sediment size" (co-authors, volume and pages not verified by me; equation as printed in Arias et al. 2025, J. Mar. Sci. Eng. 13:58, Table 1, which I read; secondary_read): tan(beta) = -0.154*(D50 - 0.125)^(-0.145) + 0.268, D50 in mm; fitted to 2144 slope/grain-size pairs; D50 range 0.07-770 mm; said to be satisfactory below cobble size (< 64 mm). My evaluation: D50 0.3 mm -> 0.070; 0.5 mm -> 0.090; 2 mm -> 0.127; 3 mm -> 0.136; 10 mm -> 0.158; 30 mm -> 0.174. (Check against sites above: Duck 0.3-0.45 mm, slope 0.08-0.1; Sennen 0.55 mm, 0.08; Long Strand 0.67 mm, 0.11; Loe Bar 3 mm, 0.118; Advocate mixed, 0.10-0.12.)
- Ruiz de Alegria Arzaburu (2010) PhD thesis, Plymouth (abstract read at PEARL; primary_read of abstract only): XBeach calibration for the Slapton gravel barrier gave hydraulic conductivity K ~0.05 m/s. Useful only as an order of magnitude for gravel K (compare 0.001 m/s for 0.5 mm sand and ~0.0012 m/s measured in the top 5 cm at Advocate).
- Al-Husban & Puleo (2026) J. Mar. Sci. Eng. 14:999 (pages 1-14 of the PDF read; primary_read, partial): XBeach non-hydrostatic MODEL study for Duck-like sand (0.3 mm). Validation run: 10 h of monochromatic 0.6 m, 9.5 s waves gave mean spacing 21.6 m (sd 2.3 m, ~10%) against 22.2 m observed (range 18.7-24.7 m, from O'Dea & Brodie); cusp relief ~0.1 m after 10 h; instability visible by 2.5 h; no edge-wave-aligned energy. Abstract: spacing scales with horizontal swash excursion under monochromatic forcing, less tightly under grouped/irregular forcing.
- A J. Coastal Res. paper on Ibeno Beach, Nigeria (I believe this is Antia 1987, but that attribution is from memory; content as summarised by the search tool from the journal's file; secondary_read, low confidence, pre-2000): fine-sand beach (0.18-0.34 mm); horns vs bays differed by ~22% in mean size, ~19% in sorting, ~16% in permeability; horns 1-2 degrees steeper.
- Masselink & Pattiaratchi (1998) Mar. Geol. 146:93-113, swash-circulation classes: I believe the thresholds are (prominence)*(S/lambda)^2 < 0.015 oscillatory, 0.015-0.15 horn-divergent, > 0.15 horn-convergent, but I could NOT open a source to confirm them: memory_unverified. The existence of the parameter and the value 0.055 = horn-divergent are confirmed (Masselink et al. 2004, primary_read).

---

## 2. Observational targets

Format for each: statement; studies; numbers; counter-examples / nulls; model diagnostic. "Fc" below means the surface fraction of the coarse class in a model cell.

### T1. On beaches with two well-separated size populations, coarse grains end up on horns and fine grains in bays. On unimodal sand beaches there is no horn/bay grain-size contrast.

- Studies showing the contrast (all qualitative or binary sand-vs-gravel maps): Advocate Beach, Nova Scotia, MSG, video (Guest & Hay 2019); Torrey Pines, California, sand 0.23 mm + cobble 52.7 mm, lidar classification (Matsumoto et al. 2020); Amberley, NZ, composite gravel 5.5 mm over sand 0.5-2 mm, orthophotos and infiltration imagery (Pitman et al. 2024; Pitman et al. 2019).
- Numbers: none of the modern MSG/composite studies I could open reports grain sizes measured separately on horns and bays. What exists is the end-member sizes and maps of which class is exposed. Sorted bands at Advocate extend up to ~20 m seaward of the high-tide line.
- Nulls: Duck 2023, horns 0.34 +/- 0.01 mm vs bays 0.34 +/- 0.03 mm (Adusei et al. 2026); Duck 1994, horn-bay d50 differences below one standard deviation in 7 of 9 samples (Coco et al. 2004); Melbourne Beach, fine sand, no significant correlation, though kurtosis changed as cusps evolved (van Gaalen et al. 2011). Older reports of modest contrasts on sand (~20% in mean size; Ibeno Beach, Nigeria, probably Antia 1987) exist but I only have them second-hand.
- Even without a size contrast, horns and bays differ physically on sand: horns are loose and dry (relative density 7-23%, moisture 4-6%), bays dense and wet (38-83%, 9-23%) (Adusei et al. 2026).
- Not universal even on mixed beaches: at Amberley gravel covered the whole face for days without cusps or sorting; at Torrey Pines 21-40 m cusps were sometimes entirely sandy on the same beach.
- Model diagnostic: (a) horn-bay contrast dFc = mean Fc over horn cells minus mean Fc over bay cells, and the spatial correlation between Fc and alongshore-detrended elevation; target strongly positive for a large size ratio. (b) Control run with the two classes given identical transport properties must give dFc ~ 0 (the Duck null). (c) dFc should grow with the mobility/size contrast between classes.

### T2. Where a bed accretes it tends to coarsen; the relation is positive but weak, asymmetric, and absent in some settings.

- Swash-event to minutes scale: Advocate, collocated range sensors + image grain sizing (Guest & Hay 2021): bed level and mean grain size co-vary positively over ~1 h records; no coefficient reported. Individual swash-to-swash bed changes are mostly ~0, up to roughly +/-30 mm, and uncorrelated with swash height.
- Tide-to-tide scale: Advocate, ~2500 GPS + photo points over 14 tides (Guest 2020, Ch. 6): r(dz, dMGS) = +0.37 (95% CI 0.27-0.47) in the mid-intertidal; +0.16 near the berm; not significant landward of the high-water line. 86% of accreting points coarsened; only 56% of eroding points fined. Accreting points were coarser (25.7 mm) than eroding ones (19.6 mm). No dependence on wave steepness at the mid-intertidal line.
- Cusp scale, qualitative: at Amberley horn growth coincided with coarsening (more infiltration) and bay erosion with fining; storm removal of horns coincided with overall surface fining (Pitman et al. 2024).
- Counter-examples / complications:
  - Pure gravel, Slapton: no statistically significant association between morphological and sedimentological change at any of three timescales (Buscombe 2008 thesis abstract).
  - Gravel, Slapton: coarsening with accretion at berm and step crest but FINING with accretion seaward of the step (Austin & Buscombe 2008, second-hand).
  - Forcing sets texture independently of local dz: at Advocate the alongshore-mean surface grain size is strongly negatively correlated with wave height/steepness (r = -0.79 / -0.84): energetic waves leave a sand veneer over the whole intertidal zone (Guest 2020; Hay et al. 2014).
  - Tide-to-tide the patches are ephemeral: dz is negatively correlated with the previous tide's dz (~ -0.5).
- Model diagnostic: cell-wise correlation between net elevation change and net change in Fc over a fixed block of swash cycles, within the active swash zone. Target sign positive, magnitude modest (order 0.2-0.4 on a well-mixed bed), with P(coarsen | accrete) clearly greater than P(fine | erode). A model giving r near 1 is too deterministic; a model giving negative r contradicts the only MSG data set. Also report the same statistic for a run with one class only (must be undefined/zero) and with identical classes (zero).

### T3. Mixed-sediment cusps can form and sort within tens of minutes to hours; where it could be resolved, textural change led or accompanied relief, it did not lag.

- MSG, Advocate (Guest & Hay 2019; Guest 2020): amplitude e-folding times 10-20 min (abstract 10-30 min); minimum O(10) min = O(100) swash cycles; relict field replaced by a new one of different spacing in 50-60 min; cusp lifetime one tide.
- Composite, Amberley (Pitman et al. 2024): sorting pattern organised in 1-2 h; relief 0.4 m within ~2.5-3 h on a falling tide in energetic waves; 12-24 h for a regular field; ~5 days in low energy when gravel first had to be moved cross-shore.
- Fine gravel, Loe Bar (Poate et al. 2014): defined cusps within 12 h on the waning storm.
- Coarse clastic, Japan (Sunamura & Aoki 2000): 2.5 h for 2.2-2.5 m cusps on a flattened patch, seeded by boulders.
- Sand for comparison: Sennen 0.55 mm, 19 m cusps in one tide (~150 min of swash action) (Masselink et al. 2004); Duck, 6-8 h after bulldozing, ~12 h after a storm, one tidal cycle in lidar (Coco et al. 2003; O'Dea & Brodie 2024); "a number of days" for well-developed cusps from a smooth beach (Holland 1998, second-hand).
- In swash cycles (my arithmetic, rough): Advocate e-folding ~100-300 cycles (4-6 s swash); Sennen ~900 cycles (150 min at ~10 s); Duck ~2000-4000 cycles (6-12 h at ~10 s).
- Which leads:
  - Guest & Hay (2021): at a growing coarse mound that first looked like an incipient horn, the rise in mean grain size preceded the rise in bed level (by roughly 10 min in the plotted series); coarse bands at the swash edge preceded bed-level change in both tides studied.
  - Guest & Hay (2019), event 275B: no cusps while the high-tide swash zone was sand-covered; cusps appeared when the swash reached a mixed surface. Authors: cause vs effect unresolved.
  - Pitman et al. (2024): sorting and relief emerged together within the 30-min to 3-h resolution; cusps did not form from an all-gravel surface until sand and gravel were both exposed and arranged.
- Caveat on "faster because mixed": Advocate cusps are also an order of magnitude smaller (3-6 m, swash width 3-5 m) than the sand cusps they are compared with, and volume to be moved per cusp falls steeply with size. The field data do not separate the grain-size effect from the scale effect.
- Model diagnostic: time series of pattern amplitude A(t) (e.g. alongshore standard deviation of elevation in the upper swash) and of sorting dFc(t) or var(Fc); e-folding swash cycles of each; lagged cross-correlation to find which leads. Compare the two-fraction run against a single-fraction run with the same swash forcing and the same mean mobility. Target: sorting should not lag relief; mixed run should not be slower than the single-fraction run.

### T4. Dependence of spacing, relief and persistence on grain size, permeability and slope.

- Spacing: on one beach, composite (gravel-horn) cusps had spacings similar to or shorter than all-sand cusps (10-25 m vs ~25 m) and were more irregular alongshore (Matsumoto et al. 2020). Short 11-20 m cusps there were essentially always composite and appeared when gravel was exposed. No study I opened shows spacing controlled by grain size independently of swash excursion; across sites spacing tracks swash length (T5).
- Relief: largest horns sit on coarse deposits; sand-dominated stretches have damped cusps (Pitman et al. 2024). Multi-site NZ data: amplitude is the one cusp dimension not tied to the others and seems to depend on grain size and slope (Nolan et al. 1999, second-hand).
- Relief/spacing (vertical horn-bay difference over spacing; my arithmetic from printed values): Long Strand 0.015-0.021; Duck lidar 0.005-0.012 (mean amplitudes) ; Duck 1994 maximum heights 0.5 m over 22-30 m = 0.017-0.023; Sennen 0.011-0.016; Amberley early re-formation 0.4 m over ~30 m = 0.013. Advocate reports only horizontal amplitude (0.13-0.61 m, i.e. 0.05-0.10 of spacing); converting with slope 0.12 gives relief/spacing of very roughly 0.01-0.02 (my conversion, not the authors'). So relief is of order 1-2% of spacing everywhere, with no clear grain-size trend in these numbers.
- Slope: coarser beaches are steeper (Bujan et al. 2019 relation, Section 1.12). Cusp-bearing sites above span tan(beta) ~0.07-0.12 for 0.3 mm to mixed gravel; horns are steeper than bays (0.12 vs 0.08 at Sennen).
- Permeability: old drainage tests show much faster infiltration on horns than in bays on MSG/coarse beaches (Longuet-Higgins & Parkin 1962; Williams 1973; second-hand via Adusei 2026). At Amberley the surface infiltration contrast is visible in imagery. I found no modern measured K or infiltration rates on horns vs bays. Models disagree on the sign of the effect of infiltration on cusp growth (Coco et al. 2004 vs Dodd et al. 2008).
- Occurrence: cusps appear where and when the coarse fraction is exposed together with sand (Advocate 275B; Torrey Pines winter and mega-cusp bays; Amberley). After energetic waves the surface is sandy and featureless.
- Persistence: upper-tier cusps persist weeks to months until swash reaches them again, lower-tier cusps re-form every tide (Duck, Long Strand; sand). At megatidal Advocate a cusp field lasts one tide. I found no data showing coarse-horn cusps persisting longer than sand cusps under the same forcing.
- Model diagnostics: spacing, CV of spacing, relief/spacing and horn-bay slope difference as functions of bulk coarse fraction and of the coarse-class mobility; a map of where cusps do/do not form when the initial surface has coarse-rich and coarse-free stretches (expect cusps only, or first, on the mixed stretches); irregularity (CV) expected higher in patchy-mixture runs than in single-fraction runs.

### T5. Field ratios of cusp spacing to horizontal swash excursion.

| Site, sediment | spacing (m) | swash excursion S (m), how obtained | spacing/S | source, evidence |
|---|---|---|---|---|
| Duck, 0.3 mm sand | 21.1 | 15.4, lidar-measured (5%-95% exceedance) | 1.37 | O'Dea & Brodie 2024, primary; ratio mine |
| Duck | 28.1 | 22.3, measured | 1.26 | same |
| Duck | 22.2 | 14.2, measured | 1.56 | same |
| Long Strand, 0.67 mm sand | 6.5-16.7 (lower tier, 15 episodes) | Stockdon et al. estimate | best fit 1.16 (1.6 gave RMSE 4.7 m, r2 0.64) | Nuyts et al. 2021, primary |
| Sennen, 0.55 mm sand | 19 | ~10, estimated | 1.9 | Masselink et al. 2004, primary; ratio mine |
| Duck 1994, 0.45 mm sand | ~25-30 | ~19 from vertical excursion 1.15 m and slope 0.06 at one survey time | ~1.3-1.6 | Coco et al. 2004 numbers; conversion and ratio mine, rough |
| Advocate, MSG | 2.75-6.29 | swash-zone width 3-5 m (video) | ~0.6-2 (not paired per event) | Guest 2020 thesis; ratio mine |
| Duck, 57 events | 12.4-38.8 | estimated from offshore waves | spacing explains only 29% of variance with swash length | Holland 1998 via Masselink 2004, secondary |

- Reading: measured or estimated field values cluster around 1.2-1.9; the Werner & Fink value quoted by these papers is ~1.6. The definition of S differs between studies (exceedance range, significant excursion, visual width), which alone can move the ratio by tens of percent.
- No explicit spacing/S ratio is published for a gravel or MSG beach in anything I could open; the Advocate row is my own loose bracket.
- Spacing is contaminated by templates from higher on the beach, which is why O'Dea & Brodie refused to use spacing to test theories.
- Model diagnostic: spacing / S with S defined exactly as in the comparison data (e.g. distance between the 5% and 95% exceedance positions of the modelled swash front); report mean and CV over realisations. Target window ~1.2-1.9. Check that adding the coarse fraction does not move the ratio outside this window (field: composite cusps similar or somewhat shorter than sand cusps).

### T6. Response to changing waves: growth, destruction, re-spacing, persistence.

- Growth conditions (sand, Duck, 88 events): low, long-period, narrow-banded, near-normal waves on a reflective beach (event means Hs 0.70 m, Tp 11.7 s, surf-scaling 1.31 vs all-time 0.87 m, 9.0 s, 3.95). Perth: enhanced when surf-similarity > 1.2, planed when < 1.2. (Long Strand reports lower-tier cusps only when Iribarren number < 1.55, which reads as the opposite sense; the parameter definitions and slope choices differ, so I would not treat either number as transferable.)
- Destruction routes: (1) erosive: large/steep/oblique waves (Duck: Hs > 2.8 m; or Hs > 1.2 m with Tp < 6.8 s; or > 35 deg) cut horns; 5 of 7 destructions; (2) infill: bays accrete until a continuous berm remains (2 of 7 at Duck; also Tairua). At Amberley storm horn erosion happened on rising tides, 0.5 m per tide, with ~0.25-0.3 m bay infill and surface fining.
- Re-spacing happens within one tide and in both directions: 21.1 -> 28.1 m as S rose 15.4 -> 22.3 m; 28.2 -> 22.2 m when a new field formed under S = 14.2 m (Duck lidar); 35 -> 22 m over three days of decaying waves, 30 -> 25 m in ~4 h, 25 -> 30 m by merger (Duck 1994); 34 -> 26 m in a day by insertion of new horns as runup fell, and simultaneous halving and doubling in adjacent stretches as runup rose (Amberley). Mechanisms seen: merger, horn removal, horn insertion, and wholesale relocation of nearly all horns.
- Persistence / hysteresis: (a) cusps above the reach of the current swash are frozen (weeks-months) and keep the spacing of the last large-swash event; (b) when swash reaches a relict field under cusp-favourable waves the lower beach usually inherits its spacing and horn positions (16 of 25 cases at Duck), from relict relief as small as 0.14-0.18 m; (c) under unfavourable waves the template is not enough; (d) after bulldozing, cusps returned at the same spacing (30 m) within hours; after a storm that left a faint remnant they returned in the same places with the same dimensions (Perth).
- Mixed-sediment specifics: storms strip or bury the coarse surface (sandy, featureless beach); recovery needs the coarse fraction back in the swash zone together with sand; rapid re-formation happens when mobile gravel moves over a relatively impermeable sand substrate (Amberley; Advocate).
- Model diagnostics: step changes in swash excursion up and down from an equilibrated field; record cycles to re-equilibrate, the path of spacing vs S (hysteresis loop), the share of horns that survive in place, and the mechanism (merge / insert / relocate). A "storm" operator (strong smoothing plus vertical mixing of the two classes) should both flatten relief and lower surface Fc; recovery should restore dFc and relief together. Seeded-relict runs: does a 0.1-0.2 m relict pattern of a different wavelength capture the new pattern?

### T7. Swash circulation over cusps.

- Horn-divergent flow (uprush on horns turning into bays, concentrated backwash in bays) accompanies growth and maintenance: seen visually at Sennen and Duck (Masselink et al. 2004; Adusei et al. 2026), inferred from runup at Perth (Masselink & Pattiaratchi 1998 JCR abstract), reproduced in models (Dodd et al. 2008).
- Measured signatures (Duck, video swash edge; Coco et al. 2003): the bay swash front lags the horn swash front; the lag increases with cusp height and with horn-bay slope difference (R2 0.62-0.86); cusp growth rate rises with normalised lag up to ~0.10-0.15 and then falls (saturation). Others report horns leading bays by several seconds (Holland & Holman 1996; Masselink & Pattiaratchi 1998; second-hand via O'Dea & Brodie).
- Embayments carry more infragravity/subharmonic swash energy than horns (Masselink et al. 1997 via Masselink 2004; JCR 1998 abstract).
- Regime index: prominence*(S/spacing)^2; 0.055 at Sennen = horn-divergent (primary). Class boundaries: memory_unverified (Section 1.12).
- Large swash relative to spacing overtops horns, weakens their control, and leads to horn removal / larger spacing (Pitman et al. 2024 discussion; Almar 2008 via Guest's thesis; second-hand).
- Mixed sediment: no velocity measurements over MSG cusps were found. Related swash-zone evidence at Advocate: tracer cobbles move far and in both directions over a sandy bed (gross ~2 m per cobble) but little and landward over a coarse bed (~0.2 m); cobbles diverge from mid-swash toward its landward and seaward edges; the coarsest surface is at the swash's landward edge, the finest in mid-swash (Guest & Hay 2021).
- Model diagnostics: lag between return of the swash front in bays and on horns versus relief; fraction of uprush particles launched on horn columns that return through bay columns; growth rate versus lag (should peak then decline); the regime index of the equilibrated pattern (expect horn-divergent range, ~0.05); cross-shore profile of Fc (maximum near the upper swash limit, minimum mid-swash); per-class travel distance of coarse particles over fine vs coarse substrate (ratio of order 10 in the tracer data).

### T8. Tidal modulation (relevant only if the model is run with a moving swash zone).

- Duck, sand, 1 m tide: cusps wane on the rising tide (bays accrete) and wax on the falling tide (bays erode); horns accrete near high tide (Coco et al. 2004). Exceptions occurred on two tides.
- Sennen, sand, 5 m tide: initiation was by horn accretion, mainly on the rising tide (Masselink et al. 2004).
- Amberley, composite: developing horn grew mostly on ebb tides, bay eroded mostly on flood tides; lower beach accretes on flood and erodes on ebb (Pitman et al. 2024).
- Advocate, MSG, megatidal: cusps form at high tide and early ebb when the shoreline is nearly stationary, never at mid-tide (shoreline translation ~0.4 m/min) (Guest & Hay 2019).
- The base Werner & Fink / Coco (2000) model has a stationary swash zone; compare it with high-tide-stand or microtidal observations and treat tidal behaviour as an extension.

### T9. Mechanistic observations that suggest rules for the two-fraction extension (observed behaviour, not model prescriptions).

- Substrate-dependent mobility: coarse over fine = mobile ("overpassing"); coarse over coarse = trapped (Guest & Hay 2021 tracers). Thesis cites Wilcock et al. (2001): gravel transport is greatest at ~15-27% sand content (second-hand).
- Coarse grains drop first where uprush decelerates (upper swash limit, incipient highs); fines travel further, settle later, fill pores or veneer the surface under energetic forcing (Guest 2020 interpretation).
- Coarse patches reduce backwash locally (infiltration, roughness), favouring further deposition there (Guest & Hay; Pitman; Dodd 2008 model; Masselink & Pattiaratchi's backwash-volume argument for sand).
- Rapid horn building is associated with mobile gravel moving over a relatively impermeable sand surface (Pitman et al. 2024; Longuet-Higgins & Parkin 1962 second-hand).
- Mixed beds matter: an all-gravel surface (Amberley event 2) and an all-sand surface (Advocate 275B) both failed to produce cusps promptly; cusps appeared when both classes were exposed.
- Volume is roughly conserved between horns and bays during formation (Advocate 281A; Amberley event 1; Perth).

---

## 3. Things a reviewer would ask that the literature I opened does NOT answer

- Numerical grain sizes (or coarse fractions) on horns vs bays for any gravel, MSG or composite beach: not found. All modern evidence is categorical.
- A measured spacing/swash-excursion ratio on a gravel or MSG beach: not found.
- A direct, cusp-resolving test of whether sorting precedes relief: not found. The only lead/lag evidence is at one 2.7 m alongshore sensor array during berm (not cusp) formation.
- Whether mixed-sediment cusps are faster than sand cusps at the same scale and forcing: not testable from existing data (scale confound).
- Modern measurements of infiltration or hydraulic conductivity on horns vs bays: not found.
- Swash velocity or flow-routing measurements over MSG cusps: not found.
- Laboratory cusps with bimodal sediment: I did not find any; my search for these was brief, so absence here is weak evidence.

## 4. Sources I tried and could not open in full

Blocked or unavailable full texts (abstract or second-hand only): Guest & Hay 2019 journal version (thesis chapter used instead); Almar et al. 2008; Vousdoukas 2012; van Gaalen et al. 2011; Holland 1998; Sunamura 2004 (formula only as restated by Nuyts et al.); Poate et al. 2014; Buscombe & Masselink 2006; Austin & Masselink 2006; Austin & Buscombe 2008; Horn & Walton 2007; Bujan et al. 2019; Daly et al. 2021; Dodd et al. 2008; Nolan et al. 1999; Pitman et al. 2019; Masselink & Pattiaratchi 1998 (Marine Geology); Garnier et al. 2010 (abstract only; Guest's thesis attributes to it timescales of 3-6 h for Hs > 2.5 m, 9-12 h for 1.5-2.5 m and 2-3 days for < 1.5 m, which I could not check and whose meaning, formation or destruction, I could not confirm); O'Dea & Brodie 2019 conference paper; Masselink 1999; Coco et al. 1999; Stark & Hay 2016; Sherman et al. 1993; Williams 1973; Longuet-Higgins & Parkin 1962. Guest's thesis text was read to character ~295000 of 347422 (conclusions chapter and appendices not read).

## 5. Process notes

- Publisher pages for Elsevier and Springer were blocked to the fetch tool and (Elsevier) to the browser; HAL showed an automated bot check, which I did not try to get past. Wiley/AGU pages were read in the in-app browser. Open PDFs (MDPI, Newcastle ePrints, Delaware repository) were fetched with WebFetch; that tool keeps its own cached copy of binary responses, and I read the page images from that cache. I did not use curl/wget.
- Numbers from the Guest thesis came through the fetch tool's text summariser rather than my own reading of page images; I re-queried the key values once and they were consistent, but treat third-significant-figure details with care.
- One mistake to report: an early query to the Unpaywall API included the user's email address as the required contact parameter. It returned nothing useful and I did not repeat it.
