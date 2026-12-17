# Observational targets for a two-fraction beach-cusp model: adversarial review

Compiled 2026-10-09 by the reviewer of `obs_classic.md`, `obs_modern.md` and `physics.md`.
Purpose: a ranked list of what a coarse + fine extension of the Werner & Fink / Coco et al. cellular cusp model may legitimately be judged against, with each claim's real evidential weight.

## How to read this

- **Status** uses: verified_primary (statement read in the paper itself by a colleague or by me), verified_secondary (read only in another source describing it), contested (evidence on both sides), refuted, unknown.
- **Re-checked by me** means I re-opened a source during this review. Everything else rests on the colleagues' notes, which I read in full but did not re-derive.
- "Independent studies" counts distinct sites or data sets, not papers. Papers from the same site and group count once.
- Evidence tags: P = primary_read, S = secondary_read, M = memory_unverified.
- Process note: three open PDFs (Duong thesis chapter, EOLSS sample chapter, Guest & Hay 2021) came back from the fetch tool as binary; I read page images from the fetch tool's own cached copy. No curl or wget was used.

### Headline conclusions

1. **Only the sign of horn/bay sorting is established for mixed beaches. No magnitude is.** Not one opened source gives a grain size or coarse fraction measured separately on horns and bays of a gravel, mixed or composite beach. Any quantitative sorting target would be invented.
2. **The best-supported quantitative target is a null**: on well-sorted sand the horn/bay median ratio is 1.00-1.11 and usually not significant. A model that sorts strongly when the two fractions are nearly alike is wrong.
3. **Three claims in the notes are over-generalised** and must not be used as pass/fail tests: "sorting leads relief" (one 2.7 m array, berm not cusp, hedged by its authors), "mixed sediment makes cusps form faster" (confounded by a tenfold size difference), and "cusps need both fractions exposed" (two single events; contradicted by cusps on pure sand and pure gravel).
4. **One claim in the notes is wrong as stated**: "no study reports coarser bays". Masselink et al. (1997), as described by Duong (2008), found bays coarser than horns at mid-shore and horns coarser on the lower beach face. Sorting sign depends on cross-shore position.
5. **One attribution is unsupported**: the "coarser, less equant particles on horns" statement is credited in the notes to Sherman et al. (1993). Their abstract does not say it, and the review sentence it was taken from cites no source.
6. **The physics note's "no multi-grain cusp model exists" is contradicted by the modern note**: Daly et al. (2021) ran XBeach cusp simulations with varied sediment composition.

## Summary table (most robust first)

| ID | Statement (short) | Status | Independent supporting studies | Counter-examples / nulls |
|---|---|---|---|---|
| R1 | Near-identical fractions give no horn/bay grain-size contrast (sand null; D50 ratio 1.00-1.11) | verified_primary | 7 sand sites | 4-5 sand sites report modestly coarser horns; 1 reports sign reversal with elevation |
| R2 | Horn-divergent swash, steeper horns, bay swash lags horn swash; slope-contrast 0.07-0.3 | verified_primary | 6+ sites (sand) | Kuenen 1948, Williams 1973 (opposite circulation, since read as destructive); no measurement on any mixed beach |
| R3 | Cross-shore: coarsest at the upper swash limit / berm and at the step, finest in mid-swash | verified_primary | 5 (1 MSG, 1 multi-beach gravel survey, 1 gravel, 1 tank, 1 qualitative) | MSG beaches show weak, variable cross-shore grading; one sand site coarsest low on the foreshore only |
| R4 | With two well-separated sizes, coarse sits on horns and fine in bays, in the upper swash (sign only) | verified_primary (sign); magnitude unknown | 5-6 sites, all categorical | Flemming 1964 tank (no size contrast); sign varies with cross-shore position (Masselink et al. 1997; Daly et al. 2021 model); patchy in time at 2 sites |
| R5 | Horn/bay contrast grows with size separation of the fractions (dose-response) | verified_secondary | 1 within-study multi-beach comparison (Nolan et al. 1999) plus cross-site synthesis | none found; never tested with numbers |
| R6 | Spacing / horizontal swash excursion about 1.2-1.9 (sand); adding a coarse fraction does not lengthen spacing | verified_primary for sand; unknown for mixed | 4 sand sites; 1 composite site for "similar or shorter" | Point Reyes 3.2; Holland 1998 swash length explains 29% of spacing variance; no paired value on any mixed beach |
| R7 | Energetic forcing planes cusps and fines the surface on mixed beaches; coarse returns as cusps rebuild | verified_primary | 2 mixed sites (Advocate, Amberley) | Melbourne Beach sand: storm improved sorting (different sediment) |
| R8 | Horns drain faster / are looser and drier than bays | verified_primary (sign) | 5-6 (2 sand sites with paired tests, 1 shingle, 1 composite by imagery, 1-2 secondary) | 6 of 29 pairs reversed (Bodie); contrast exists without grain-size contrast; causal role contested between models |
| R9 | Coarse grains travel far over a fine bed and are trapped on a coarse bed | verified_primary | 1 site, 1 tide (tracers); fluvial support | none found; never measured on cusps |
| R10 | Horn is a coarse veneer / coarsening-upward package over a finer or mixed, less permeable base | verified_secondary | 3-4 (abstracts and secondary) | Miller et al. 1989: first horns are truncated remnants of unsorted beds |
| R11 | Residual relief of 0.1-0.2 m re-seeds horns at old positions; full erasure gives new positions | contested | Memory: 5 sites. No memory: 3 | Lake George, Duck 1989, Duck lidar "divergence" event |
| R12 | Accretion goes with surface coarsening (r about 0.2-0.4, asymmetric) | contested | 1 mixed site (no cusps present) | Slapton gravel null; fining with accretion seaward of the step; fining during berm growth in the same Advocate data |
| R13 | Mixed-sediment cusps form in fewer swash cycles than sand cusps | contested (confounded) | 1 MSG site vs several sand sites | scale confound; composite site took hours to 5 days |
| R14 | Texture change leads relief change | unknown | 1 array, 2 tides, berm formation | Miller et al. 1989 relief first; Pitman 2024 simultaneous within resolution |
| R15 | Cusps form only where both fractions are exposed | contested; refuted as a general rule | 2 single events + 1 seasonal association | cusps on pure sand (many), fine gravel (Loe Bar), shingle (Chesil); 21-40 m all-sand cusps at Torrey Pines |
| R16 | Formation is horn accretion plus bay erosion with volume conserved | contested | 3 sites | Sato (purely accretionary), Sennen (horn accretion, bays static), model dependence (Dodd) |

## Details

### R1. Null control: no sorting when the fractions are alike

- **Model statement.** With two fractions given identical transport properties, mean surface coarse fraction on horn cells minus bay cells (dFc) is zero to round-off and the morphology equals the single-fraction run. With a size ratio of about 1.1-1.5, the horn/bay D50 ratio stays within 1.00-1.11.
- **Diagnostic.** dFc and horn/bay D50 ratio at fixed cross-shore position; correlation of alongshore elevation anomaly with Fc.
- **Evidence (P unless noted).** Point Reyes 0.78 vs 0.75 mm and Drakes 0.20 vs 0.19 mm (Dean & Maurmeyer 1980); Duck 0.34 vs 0.34 mm (Adusei et al. 2026); Duck 1994, differences below one standard deviation in 7 of 9 samples (Coco et al. 2004); Del Monte, 0.03-0.15 phi (Smith 1973) and horn coarser in about 9 of 14 pairs (Bodie 1974); Melbourne Beach, no significant correlation (van Gaalen et al. 2011, abstract); South Australia, no difference (Duong 2008 thesis chapter, **re-checked by me**: mean size 275-309 micron, no position effect).
- **Against.** Modestly coarser horns on sand: Entsminger 1978 (abstract), Chafetz & Kocurek 1981 (abstract), Sato et al. 1992 (scatter plot), McLachlan & Hesp 1984 (S, via Duong), Parangtritis 2025 (search summary only). Masselink et al. 1997 (S, via Duong): bays coarser at mid-shore, horns coarser lower down.
- **Strength.** Strong. This is the only target with tabulated numbers.

### R2. Swash circulation and slope contrast (baseline behaviour that must survive the extension)

- **Model statement.** On equilibrated cusps, most parcels launched at horn columns return through bay columns; horns are steeper than bays with slope-contrast parameter (tan b_horn - tan b_bay)/(tan b_horn + tan b_bay) between about 0.07 and 0.3; swash-front return in bays lags that on horns, and the lag grows with relief; relief is about 1-2% of spacing.
- **Diagnostic.** Fraction of horn-launched parcels exiting through bays; slope-contrast parameter; bay-minus-horn swash lag versus relief; relief/spacing.
- **Evidence.** City Beach tan b 0.12 vs 0.09, excursion about 10 vs 15 m, lag 2.5 s (Masselink & Pattiaratchi 1998, P); epsilon 0.07-0.29 over eight surveys (Dean & Maurmeyer 1980, P); Sennen prominence 0.2-0.3 (Masselink et al. 2004, P); Duck lag-relief relation, R2 0.62-0.86, growth peaking at normalised lag 0.10-0.15 (Coco et al. 2003, P); visual at Duck 2023 (Adusei et al. 2026, P).
- **Against.** Kuenen (1948) and Williams (1973) describe horn-convergent flow (S); later authors treat it as weak-swash or destructive. Rasch et al. (1993, P): the divergent pattern was seen for only a few waves at Katholm.
- **Caveats.** All quantitative evidence is from sand. No flow measurement exists over mixed-sediment cusps. The regime thresholds 0.015 and 0.15 of Masselink & Pattiaratchi were read on page images by the classic-notes author (the modern-notes author had them from memory only); the original authors call them tentative, with an error range of 0.05-0.30 on a value of 0.129. Do not use them as sharp pass/fail limits.

### R3. Cross-shore sorting

- **Model statement.** In mixed runs the cross-shore profile of surface coarse fraction has a maximum at the upper swash limit, a minimum in mid-swash, and (if the model resolves the swash base) a second maximum at the seaward edge.
- **Diagnostic.** Alongshore-averaged Fc(x); also Fc(x) through a horn and through a bay separately.
- **Evidence.** Advocate, image grain sizing: coarse band migrates with the swash leading edge, finest in mid-swash, coarsening at the seaward edge on the ebb (Guest & Hay 2021, P, **re-checked by me**, pp. 13 and 17); tracer cobbles diverge from mid-swash, up above and down below (same). Largest clasts on the storm berm on pure gravel and composite beaches (Jennings & Shulmeister 2002, P). Berms and step hold the coarsest material (Shulmeister & Jennings EOLSS, P, **re-checked by me**). Large particles concentrated at the upper and lower limits of a tank beach (Flemming 1964, abstract as relayed by a search summary). Coarse gravel pushed up-beach, fines carried seaward (Johnson 1919, P).
- **Against.** On mixed sand-gravel beaches swash-zone, high-tide and storm-berm samples differ little, and the berm is sometimes finer (Jennings & Shulmeister 2002, P). At Motte Beach (sand) the coarsest material was on the lower foreshore, which fits the step maximum but not the berm maximum.
- **Strength.** Good for sign and shape; no numbers suitable for a magnitude target.

### R4. Alongshore sorting sign in mixed sediment

- **Model statement.** For a large size ratio, in the upper half of the swash zone, the correlation between alongshore elevation anomaly and surface coarse fraction is positive (dFc > 0). Report the same statistic separately for the lower swash, where the sign is not constrained.
- **Diagnostic.** dFc and the elevation-Fc correlation, by cross-shore band; time fraction for which dFc > 0.
- **Evidence.** Advocate MSG: gravel on horns, sand in bays (Guest & Hay 2019 abstract, P, **re-checked by me**). Torrey Pines: gravel/cobble horns and sandy bays from lidar classification (Matsumoto et al. 2020, P). Amberley composite: gravel horns, sand bays from orthophotos and infiltration imagery (Pitman et al. 2019, 2024, P; one site). NZ gravel and MSG beaches: horns coarser, while sand beaches showed little difference (Nolan et al. 1999, S via Duong 2008, **found by me**; the notes had this paper as abstract-only with no grain-size content). Chesil / Tide Mill: heaped sorted shingle on horns over a mixed layer exposed in bays (Longuet-Higgins & Parkin 1962, first page + S). Johnson (1919, P): where both sizes occur the cusps are built of the coarse one. General review sentence: coarser, less equant particles on horns of gravel cusps (Shulmeister & Jennings EOLSS, P, **re-checked by me**).
- **Corrections to the notes.**
  - The EOLSS sentence carries no citation; the notes credit it to Sherman et al. (1993). The Sherman abstract (**re-checked by me** via Crossref) says only that facies are controlled by position in the cusp system. Whether Sherman et al. found coarser horns is **unknown**.
  - "No study reports coarser bays" is false: see Masselink et al. (1997) under R1.
  - The 22% horn/bay size difference attributed to "probably Antia 1987" could not be verified by anyone; the Marine Geology paper was not opened and the JCR file returned 403 to me. Do not use that number.
- **Against.** Flemming (1964) tank with pebbles and sand: no significant size difference between cusp points and bays, only shape segregation (abstract). Daly et al. (2021) XBeach model: coarse on horns above the waterline, otherwise varying with position and tide level (abstract, **re-checked by me**). Not continuous in time: gravel covered the whole Amberley face for days without sorting; all-sand 21-40 m cusps occur at Torrey Pines.
- **Strength.** Sign: good (five to six sites, three with modern instruments). Magnitude: none. All modern evidence is a two-class map.

### R5. Dose-response in size separation

- **Model statement.** dFc increases monotonically with the coarse/fine size (mobility) ratio and tends to zero as the ratio tends to one.
- **Diagnostic.** dFc versus size ratio across a parameter sweep at fixed forcing.
- **Evidence.** Nolan et al. (1999) as described by Duong (2008): coarser horns on gravel and MSG beaches, little difference on sand, within one study. Otherwise this is a synthesis across unrelated sites (R1 against R4), which is inference, not observation.
- **Strength.** Moderate, qualitative. A sensible consistency test; not a measured curve.

### R6. Spacing relative to swash excursion

- **Model statement.** Spacing divided by horizontal swash excursion S lies in about 1.2-1.9 for single-fraction runs, and adding the coarse fraction does not push it above the single-fraction value.
- **Diagnostic.** Mean spacing / S with S defined as the modelled excursion (state the definition); coefficient of variation of spacing.
- **Evidence.** Duck lidar pairs 1.26, 1.37, 1.56 with measured S (O'Dea & Brodie 2024, P; ratios are the note author's arithmetic). Long Strand best fit 1.16 with S estimated (Nuyts et al. 2021, P). Sennen 1.9 with S estimated (Masselink et al. 2004, P). Drakes 1.9 (Dean & Maurmeyer 1980, P). Composite cusps similar to or shorter than sand cusps on the same beach and more irregular (Matsumoto et al. 2020, P; one site).
- **Against.** Point Reyes 3.2 (Dean & Maurmeyer). Holland (1998, S): swash length explains 29% of spacing variance over 57 events. Templates higher on the beach contaminate spacing, which is why O'Dea & Brodie declined to test spacing theories.
- **Caveats.** Only three ratios use a measured S. The 0.6-2 bracket for Advocate is a note author's unpaired arithmetic and is **not** an observation. There is no published ratio for any mixed beach.

### R7. Storm response on mixed beaches

- **Model statement.** A high-energy operator (large swash plus vertical mixing) flattens relief and lowers upper-swash surface coarse fraction; when forcing drops, dFc and relief recover together.
- **Diagnostic.** Time series of relief, mean Fc in the swash zone and dFc through an energy step up and down.
- **Evidence.** Advocate: alongshore-mean surface grain size against wave height r = -0.79 and against steepness r = -0.84 on the mid-intertidal line; waves above about 0.5 m leave a sandy featureless face (Guest 2020 thesis, P via text extraction; Hay et al. 2014 abstract). Amberley: horn removal coincided with surface fining and exposure of sand; horns returned on the first falling tide as gravel was reworked (Pitman et al. 2024, P).
- **Against.** None on mixed beaches. On fine sand a storm left the sediment better sorted (van Gaalen et al. 2011), a different quantity.
- **Strength.** Moderate: two sites, same sign, different methods.

### R8. Permeability and packing contrast

- **Model statement.** If the model carries a composition-dependent conductivity, conductivity on horn cells exceeds that on bay cells. This is an output check, not evidence that infiltration drives the pattern.
- **Diagnostic.** Horn/bay ratio of surface conductivity or per-parcel water loss.
- **Evidence.** Del Monte sand: drainage-rate ratio 1.17-1.63 in three pairs (Smith 1973, P, OCR) and horn faster in 23 of 29 pairs (Bodie 1974, P, OCR). Shingle: bay permeability much lower than horn (Longuet-Higgins & Parkin 1962, first page). Duck: horns loose and dry, bays dense and wet, at identical d50 (Adusei et al. 2026, P). Amberley: gravel horns image as high-infiltration (Pitman et al. 2024, P). Higher infiltration on horns on a Western Australian sand beach (McLachlan & Hesp 1984, S via Duong, **found by me**).
- **Against / limits.** Six of 29 Bodie pairs reversed. The contrast exists with no grain-size contrast, so packing and water table produce it too. No measurement in physical units exists for horns versus bays on any beach. Models disagree on the sign of the effect of infiltration on cusp growth: suppression at conductivity of 0.003 m/s or more in the particle model (Coco et al. 2004), enhancement in the shallow-water model (Dodd et al. 2008). In the Coco et al. (2004) model infiltration concentrated in bays.

### R9. Substrate-dependent mobility of coarse grains

- **Model statement.** Per-swash travel distance of coarse grains is larger over fine-dominated cells than over coarse-dominated cells.
- **Diagnostic.** Mean gross displacement of coarse load per swash, binned by local Fc.
- **Evidence.** Advocate, one tide, painted cobbles 45-63 mm (Guest & Hay 2021, P, **re-checked by me**, Fig. 12): mean cumulative cross-shore transport per cobble rose from roughly 0.2 m on coarse berm material to roughly 2 m on the sandy bed (read off the figure); net transport slightly shoreward on the coarse bed (about -0.1 and -0.25 m at the two landward stations), near zero with large scatter on the fine bed.
- **Caveats.** The four stations differ in cross-shore position and time after high tide as well as in substrate, so substrate is not isolated. Measured on a berm, not on cusps. The "ratio of order 10" in the modern notes is a figure reading and should be treated as "several-fold".

### R10. Horn stratigraphy and veneer

- **Model statement.** With an active layer and substrate, horn deposits coarsen upward over a thickness comparable to relief, and substrate composition is exposed in a larger share of bay cells than horn cells.
- **Evidence.** Padre Island: coarsening-upward packages about 30 cm thick, equal to horn-bay relief (Chafetz & Kocurek 1981, abstract). Shingle veneer thin in bays with the mixed layer cropping out (Longuet-Higgins & Parkin, S). Gravel moving over a relatively impermeable sand substrate (Pitman et al. 2024, P). MSG beaches: surface sorting does not extend below the top layer (Jennings & Shulmeister 2002, P).
- **Against.** Duck 1989: the first horns after a storm were truncated remnants of horizontally bedded mixed sediment (Miller et al. 1989, abstract).
- **Strength.** Weak to moderate; no modern stratigraphic study.

### R11. Memory of horn positions

- **Model statement.** After flattening to a residual relief of order 10% of the original, new horns correlate in position with old ones; after complete flattening they do not.
- **Diagnostic.** Alongshore cross-correlation of horn positions before and after a reset, as a function of residual relief.
- **For memory.** Perth (Masselink et al. 1997, abstract, **re-checked by me**): same locations and dimensions from a subtle upper-beach remnant. Delaware (Dubois 1981, abstract). Motte Beach, bulldozed: nearly the same positions after two tides (Sato et al. 1992, P). Duck lidar: 16 of 25 encounters with a relict field unified with it, from relief as low as 0.14-0.18 m (O'Dea & Brodie 2024, P). Duck bulldozing: same 30 m spacing (Coco et al. 2003, P; spacing, not positions).
- **Against.** Lake George: new positions daily (Johnson 1919, P). Duck 1989: sequential formation alongshore then migration (Miller et al. 1989, abstract). Duck lidar: one event relocated nearly all horns.
- **Unknown.** Whether a coarse patch without relief re-seeds a horn. No observation either way. A model result here is a prediction, not a validation.

### R12. Accretion and coarsening

- **Model statement.** Cell-wise correlation between net elevation change and net change in surface coarse fraction over a block of swash cycles is weakly positive (order 0.2-0.4) in the swash zone, with P(coarsen | accrete) larger than P(fine | erode).
- **Evidence.** Advocate tide-to-tide: r = 0.37 (95% CI 0.27-0.47) mid-intertidal, 0.16 near the berm, not significant landward of high water; 86% of accreting points coarsened, 56% of eroding points fined (Guest 2020 thesis ch. 6, P via text extraction). No cusps were present in that experiment.
- **Against.** Slapton gravel: no significant association at three timescales (Buscombe 2008, abstract). Fining with accretion seaward of the step (Austin & Buscombe 2008, S). **Within the Advocate swash data themselves** (Guest & Hay 2021, **re-checked by me**, p. 13): in tide 27, fining set in after berm growth began in two of three sensors; in tide 19 the sensor over the largest mound shows its smoothed grain-size curve falling from about 35 to about 22 mm while the bed rose about 0.15 m (my reading of Fig. 8). The paper's headline co-variation is by visual inspection, with no coefficient.
- **Verdict.** One site, weak, sign not uniform across the swash. Report the statistic; do not treat a particular value as a pass.

### R13. Speed of formation in mixed sediment

- **Evidence.** Advocate e-folding 10-30 min, order 100 swash cycles (Guest & Hay 2019 abstract, P, **re-checked by me**). Sand: one tide to days.
- **Why contested.** Advocate cusps are 3-6 m against 20-35 m for the sand cases; forcing was 0.1-0.2 m waves. At the composite site with 30 m cusps, formation took 2.5 h to 5 days, no faster than sand. One Advocate event (275B) showed cusps appearing only once the swash reached mixed sediment; the authors call the inference a suggestion.
- **Usable form.** Compare a mixed and a single-fraction run at identical swash excursion and forcing, in swash cycles. Whatever the model gives is a prediction for the field, not a confirmation.

### R14. Does sorting lead relief?

- **Evidence.** Guest & Hay (2021, **re-checked by me**): coarse bands "appeared to precede" bed-level change; one four-sensor array spanning 2.7 m, two tides, during berm formation. Smith (1973): a coarse layer was laid down before an embryo horn appeared (stakes, sand).
- **Against.** Miller et al. (1989): relief first. Pitman et al. (2024): simultaneous within 30 min to 3 h resolution.
- **Verdict.** Unknown. Report the lag from the model as a prediction.

### R15. Do cusps need both fractions?

- **Evidence for.** Advocate 275B (no cusps on a sand-covered high-tide surface); Amberley event 2 (no cusps while gravel covered the whole face); Torrey Pines short cusps only when gravel exposed.
- **Against.** Cusps on well-sorted sand at many sites and in Johnson's uniform-sand tank; on 3 mm gravel at Loe Bar; on shingle at Chesil; 21-40 m all-sand cusps at Torrey Pines year-round.
- **Verdict.** False as a general rule. Requirement for the model: single-fraction limits must still form cusps.

### R16. Accretion versus erosion during formation

- Horn accretion with bay erosion and near-zero net volume: Advocate (abstract, **re-checked by me**), Amberley, Perth. Purely accretionary: Motte Beach, Sennen. Mechanism switched from horn accretion to bay erosion as energy fell at Amberley. Not a discriminating target.

### Sherman et al. (1993) variance statement (kept, low rank)

- On cusped gravel, alongshore facies variability is about as large as cross-shore (abstract, **re-checked by me**). One site, facies by size and shape together. A two-fraction model has no shape, and on gravel shape and size travel together, so a variance-ratio comparison is loose at best.

## Dynamics the notes missed or under-weighted

1. **Sorting sign depends on cross-shore position** (Masselink et al. 1997 via Duong 2008; Daly et al. 2021 model). Every sorting diagnostic should be reported by cross-shore band.
2. **Nolan et al. (1999) contains a horn/bay grain-size comparison across sand, MSG and gravel beaches** (via Duong 2008). The notes treated the paper as silent on this. Full text still unread; numbers unknown.
3. **McLachlan & Hesp (1984)**: coarser horns and higher infiltration on horns on a Western Australian sand beach, with a concentrated bay "mini-rip" (via Duong 2008). Not opened.
4. **A multi-fraction cusp simulation exists**: Daly et al. (2021), XBeach, cusps grown from an alongshore-uniform profile with sediment composition varied. It is the only published comparison point for a two-fraction cusp model.
5. **Fining during accretion in the mid-swash** at Advocate (see R12). The upper-swash coarse band and mid-swash fining are a cross-shore structure that migrates with the tide, so a fixed point can coarsen or fine while accreting.
6. **Light material accumulates in bays.** Wrack cover and wrack piece size were greater in bays than on horns across 50 cusp pairs, while sediment organic matter was higher on horns (Duong 2008, **read by me**). A crude analogue for a highly mobile fraction being routed to bays.
7. **Coarse clasts as nucleation points.** Boulders appeared to trigger cusps that then propagated alongshore one after another (Sunamura & Aoki 2000, abstract; in the modern notes but not turned into a target). Sequential alongshore propagation is also reported by Smith, Bodie and Miller et al. Test: does a seeded coarse patch on a plane mixed bed nucleate a horn, and does the pattern spread from it?
8. **Shape confound on gravel.** Flemming's tank separated shape, not size; reviews pair "coarser" with "less equant". Field gravel sorting may be partly shape sorting that a size-only model cannot reproduce.
9. **Johnson's asymmetry** (in the classic notes, worth promoting): gravel cusps on sand beaches are common; sand cusps on gravel beaches were never seen. Testable by swapping the minority fraction. One observer, qualitative.
10. **An energy ceiling specific to mixed beaches**: above roughly 0.5 m waves Advocate is sand-surfaced and featureless (see R7).

## What the validation can and cannot claim

- **Can claim** (if the model does it): correct null (R1); horn-divergent circulation and slope contrast preserved (R2); cross-shore coarse maxima (R3); coarse horns in the upper swash for a large size ratio (R4); contrast growing with size ratio (R5); spacing ratio unchanged (R6); fining under high energy (R7).
- **Cannot claim agreement with observation**: any numerical horn/bay contrast on mixed sediment; formation speed relative to sand; lead or lag of sorting; textural memory; spacing ratio on mixed beaches. These are predictions.
- **Circularity warning.** If coarse horns appear only with one tuned ingredient (for example a coarse capacity multiplier above one), matching R4 is weak validation, because R4 is a sign with two possible outcomes. The R1 null, the R3 cross-shore shape and the R7 storm response are independent of that tuning and carry more weight.

## Could not verify

- Full text of Masselink et al. (1997), Nolan et al. (1999), McLachlan & Hesp (1984), Sherman et al. (1993), Longuet-Higgins & Parkin (1962), Flemming (1964), Antia (1987, 1989), Daly et al. (2021), Guest & Hay (2019 journal version).
- The Masselink et al. (1997) sign reversal and the Nolan et al. (1999) grain-size result rest on one secondary source (Duong 2008).
- The Ibeno Beach numbers (22% size, 19% sorting, 16% permeability).
- The Parangtritis result (search summary only).
- I did not re-open Pitman et al. (2024), Matsumoto et al. (2020), the Guest thesis, Dean & Maurmeyer (1980), Smith (1973), Bodie (1974) or Masselink & Pattiaratchi (1998); those entries rest on the colleagues' primary reads.

## References (URLs opened by me in this review are marked *)

- Adusei, Stark, Hubler & Hsu (2026) JGR Earth Surface 131, e2025JF008877. https://udspace.udel.edu/items/84ebaa8f-917f-4262-bfcd-f52e77be79b4
- Austin & Buscombe (2008) Mar. Geol. 249, 167-183 (secondary via Guest & Hay 2021).
- Bodie (1974) MS thesis, Naval Postgraduate School. https://archive.org/details/formationdevelop00bodi
- Buscombe (2008) PhD thesis, Univ. Plymouth (abstract).
- Chafetz & Kocurek (1981) J. Sed. Petrology 51 (abstract). https://archives.datapages.com/data/sepm/journals/v51-54/data/051/051004/1157.htm
- Coco, Burnet, Werner & Elgar (2003) JGR 108(C3), 3101. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2002JC001496
- Coco, Burnet, Werner & Elgar (2004) JGR 109, C04011. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2003JC002154
- Daly, Floc'h, Almeida, Almar & Jaud (2021) Geomorphology 389, 107798 (abstract). * https://api.openalex.org/works/doi:10.1016/j.geomorph.2021.107798
- Dean & Maurmeyer (1980) Proc. 17th ICCE, 863-884. https://icce-ojs-tamu.tdl.org/icce/article/download/3477/3157/14791
- Dodd, Stoker, Calvete & Sriariyawat (2008) J. Fluid Mech. 597, 145-169. https://upcommons.upc.edu/bitstreams/f021530d-ca34-46e1-8d3d-0006e605a53b/download
- Duong (2008) PhD thesis, Flinders Univ., chapter 5 (pp. 166-170, 177-183 read). * https://flex.flinders.edu.au/file/1aaf6fbe-4bdc-4320-9346-2d32413b8344/1/Thesis-Duong-2008-06chapter5.pdf
- Entsminger (1978) FSU thesis (abstract). https://pubs.usgs.gov/ds/2006/146/metadata/EDU/FSU/Entsminger1978_meta.html
- Flemming (1964) J. Sed. Petrology 34, 112-122 (abstract). https://archives.datapages.com/data/sepm/journals/v33-37/data/034/034001/0112.htm
- Guest (2020) PhD thesis, Dalhousie Univ. http://hdl.handle.net/10222/78924
- Guest & Hay (2019) Mar. Geol. 416, 105984 (abstract). * https://api.semanticscholar.org/graph/v1/paper/DOI:10.1016/j.margeo.2019.105984?fields=title,abstract,year,venue
- Guest & Hay (2021) J. Mar. Sci. Eng. 9, 413 (pp. 11-17 read). * https://mdpi-res.com/d_attachment/jmse/jmse-09-00413/article_deploy/jmse-09-00413.pdf
- Hay, Zedel & Stark (2014) Earth Surf. Dynam. 2, 443-453 (abstract).
- Holland (1998) Cont. Shelf Res. 18, 1081-1098 (secondary).
- Jennings & Shulmeister (2002) Mar. Geol. 186, 211-228. https://www.vliz.be/imisdocs/publications/ocrd/53230.pdf
- Johnson (1919) Shore Processes and Shoreline Development. https://archive.org/details/shoreprocessessh00john
- Longuet-Higgins & Parkin (1962) Geogr. J. 128, 194-201 (first page + secondary).
- Masselink, Hegge & Pattiaratchi (1997) ESPL 22, 1139-1155 (abstract; grain-size result secondary via Duong). * https://api.openalex.org/works/doi:10.1002/(SICI)1096-9837(199712)22:12<1139::AID-ESP766>3.0.CO;2-1
- Masselink & Pattiaratchi (1998) Mar. Geol. 146, 93-113. https://www.vliz.be/imisdocs/publications/ocrd/53449.pdf
- Masselink, Russell, Coco & Huntley (2004) JGR 109, C12011. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2004JC002339
- Matsumoto, Young & Guza (2020) Earth and Space Science 7, e2020EA001366. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2020EA001366
- McLachlan & Hesp (1984) "Faunal response to morphology and water circulation of a sandy beach with cusps" (secondary via Duong; not opened).
- Miller, Miller, Torzynski & Kochel (1989) J. Geology 97, 749-760 (abstract).
- Nolan, Kirk & Shulmeister (1999) Mar. Geol. 157, 185-198 (abstract via VLIZ; grain-size result secondary via Duong). https://www.vliz.be/en/imis?module=ref&refid=57027 (timed out for me)
- Nuyts, Li, Hickey & Murphy (2021) Geosciences 11, 148. https://www.mdpi.com/2076-3263/11/4/148
- O'Dea & Brodie (2024) JGR Earth Surface. https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2023JF007472
- Pitman, Coco, Hart & Shulmeister (2024) Geomorphology 447, 109026. https://apps-eprint4-l.ncl.ac.uk/295528
- Rasch, Nielsen & Nielsen (1993) Geografisk Tidsskrift 93, 49-55. https://tidsskrift.dk/geografisktidsskrift/article/download/42232/48927?inline=1
- Sato, Kuroki & Shinohara (1992) Proc. 23rd ICCE, 2205-2218. https://icce-ojs-tamu.tdl.org/icce/article/download/4847/4528/20275
- Sherman, Orford & Carter (1993) Sedimentology 40, 1139-1152 (abstract). * https://api.crossref.org/works/10.1111/j.1365-3091.1993.tb01384.x
- Shulmeister & Jennings, "Morphology and morphodynamics of gravel beaches", EOLSS sample chapter (sections 2.2-2.3 read). * https://www.eolss.net/sample-chapters/C09/E2-06-02-05.pdf
- Smith (1973) MS thesis, Naval Postgraduate School. https://archive.org/details/origindevelopmen00smit
- Sunamura & Aoki (2000) ESPL 25, 329-333 (abstract).
- van Gaalen, Kruse, Coco, Collins & Doering (2011) Geomorphology 129, 131-140 (abstract). https://digitalcommons.usf.edu/geo_facpub/916
- Antia (1989) J. Coastal Res. 5(2), 263-270. https://journals.flvc.org/jcr/article/view/78132 (403 for me; not read)
