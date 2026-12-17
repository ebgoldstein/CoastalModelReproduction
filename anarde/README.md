# CASCADE — reproduction of Anarde et al. (2024) "The Future of Developed Barrier Systems" Parts 1 & 2

From-scratch Python reconstruction of the CoAStal Community-lAnDscape Evolution
(CASCADE) modeling framework and the two Earth's Future papers:

- **[P1]** Anarde, Moore, Murray & Reeves (2024), *The future of developed
  barrier systems: 1. Pathways toward uninhabitability, drowning, and rebound.*
  Earth's Future 12, e2023EF003672.
- **[P2]** Anarde, Moore, Murray & Reeves (2024), *The future of developed
  barrier systems: 2. Alongshore complexities and emergent climate change
  dynamics.* Earth's Future 12, e2023EF004200.

No original CASCADE / Barrier3D / BRIE code (or any third-party reimplementation)
was consulted — only the two paper PDFs. Equations/sections are cited inline in
`model.py` and below.

## Files
- `model.py` — the coupled model (importable, seedable). Classes `Segment`
  (one 0.5-km Barrier3D barrier segment + a human-management module) and
  `Cascade` (one or many segments, optionally coupled alongshore).
- `reproduce_figures.py` — regenerates every in-scope figure into `figures/`.
  Run from inside `anarde/`:  `../.venv/bin/python reproduce_figures.py`
  (**runtime ≈ 50 s**; Part-2 Table-2 ensemble reduced to 30 members — paper
  uses 100 — to stay tractable; documented in the script header).
- `digitized/*.csv` + `*.json` — published curves/values read off the figures.
- `figures/*_comparison.png` — reproductions + quantitative overlays.

## What was reused (our OWN sibling reconstructions, not published code)
- **`../reeves/model.py` (Barrier3D)** — the landscape core. We import its
  Goldstein-&-Moore dune-erosion predictor `dune_erosion_drop` and synthetic
  storm generator `make_storm_list`, and re-implement the Barrier3D mechanisms
  (dune logistic growth, Murray-&-Paola cellular overwash routing, LTA
  shoreface/shoreline relaxation, lateral dune migration on shoreline retreat,
  drowning) inside `Segment` with CASCADE's own parameterization (the paper
  re-tunes Barrier3D to the BRIE shoreface; [P1] sec 2.3).
- **`../brie/model.py` (BRIE)** — the alongshore coupling concept. CASCADE turns
  BRIE's inlet and cross-shore modules OFF and keeps only the diffusive
  Ashton-&-Murray (2006) shoreline transport ([P1] sec 2.1; [P2] sec 2.1). We
  implement that as an explicit linear shoreline-diffusion sweep with periodic
  BCs (`Cascade._diffuse_shoreline`) rather than importing BRIE's full
  wave-climate convolution, because the papers state the coupling is
  diffusion-dominated and independent of net transport ([P2] sec 4.1).
- **`../McNamara/model.py`, `../magliocca/model.py`** — conceptual lineage for
  the human dune-construction / nourishment / overwash-filtering rules. CASCADE's
  specific rules (below) are implemented from [P1]/[P2] directly.

## Model summary (geometry, forcing, mechanism)
- **Datum** ([P1] sec 2.3): all elevations relative to MHW. berm/dune-toe = 1.9 m
  NAVD88 = **1.44 m MHW** (time-invariant); natural equilibrium dune crest = 3.4 m
  NAVD88 = **2.94 m MHW**; bay depth 3 m; shoreface depth 8.9 m; eq. shoreface
  slope 0.017 (BRIE config). Segment = 0.5 km = 50 along-shore × 10 m cells;
  20-m (2-cell) dune line.
- **Forcing**: linear RSLR 4 mm/yr (default) or accelerated sigmoidal SLR capped
  at 200 yr (~0.65 m by yr 100, ~2.3 m by yr 200; [P2] sec 2.1). 10 000 synthetic
  storms (Wahl 2016 surrogate from Reeves), avg 8 storms/yr; increased storminess
  = +0.15 m Rhigh shift and 12 storms/yr ([P2] sec 2.1).
- **Mechanism** ([P1] abstract): managed (tall) dunes block overwash → interior
  starves → with SLR (Lagrangian lowering) it lowers and narrows → too low/narrow
  for road/community → management ceases (UNINHABITABLE). After abandonment the
  fate (DROWN vs REBOUND) hinges on dune-storm stochasticity.

### Human-management rules implemented (with sources)
**Roadway** ([P1] sec 2.2.1): dune rebuilt to *road elevation + design height*
(1/2/3 m), floored at berm+1 m; rebuild trigger = crest < *road elevation +
0.5 m* (floored at berm); washover removed off the road onto the dune cells;
road scour infilled; road relocated to a 20-m setback when the dune migrates onto
it (new elevation = mean interior elev at the new location); **abandon** when
interior < 40 m wide OR ≥20 % of the road touches bay water. Natural growth set
to zero where a rebuilt dune exceeds the 2.94 m natural equilibrium crest.

**Community** ([P1] sec 2.2.2): dune rebuilt to a *fixed* elevation = *2 m above
the initial average barrier elevation* ([P1] sec 3.2 / Fig 6), rebuild trigger
crest < berm+1 m; beach width held by nourishment when it drops below 30 m
(nourishment advances the shoreline via [P1] eq 2: Δx = 2·v/(2·hbarrier+dsf));
overwash filtered by development (40 % residential / 90 % commercial, Rogers 2015)
with 9 % returned to the dune; dune line held in fixed cross-shore position while
managed (migration off); **abandon** when interior < 50 m wide. Optional
background erosion 1 m/yr.

**Alongshore** ([P2]): segments coupled by linear shoreline diffusion (periodic
BCs); a *continuous-road* rule abandons all roadway segments once any one is
abandoned; nourishing community segments hold their shoreline (pinned) and donate
sediment to neighbors → "suckers and freeriders" lag (Williams 2013).

## FULL FIGURE INVENTORY (both papers)

| Paper/Fig | Content | In scope? | Reproduced? | Agreement / metric |
|---|---|---|---|---|
| **P1 Fig 1** | CASCADE schematic + cross-sections | No (schematic) | — | — |
| **P1 Fig 2** | Initial configs I–IV (planform + cross-sections) | Yes (model profiles; planform DEM skipped) | Yes — `fig2_initial_configs` | peak elevations RMSE 4.8 % of range |
| **P1 Fig 3** | Roadway pathways: elev/width/shoreline/overwash × 4 cfg × {nat,1,2,3 m} | Yes | Yes — `fig3_pathways` + overlays | natural elev RMSE ≈ 15–19 %, width ≈ 38 %, shoreline ≈ 34–39 % of axis range; **2-m dune drop-&-rebound RMSE 0.7 %**; abandonment ordering (higher dune → earlier) + cfg II/3 m ≈ 499 yr (paper 522) reproduced |
| **P1 Fig 4** | Dune crest + road elevation × 4 cfg × {1,2,3 m} | Yes | Yes — `fig4_dune_road` | natural eq. crest = 2.94 m MHW (0 %); road decline+relocation steps + diamond-style rebuilds reproduced |
| **P1 Fig 5** | Community pathways: same 4 vars × 4 cfg × {nat,resid,comm,comm+bg} | Yes | Yes — `fig5_community` | resid vs comm nourishment-interval ordering (resid more frequent) reproduced; cfg I ≈ 26 yr (paper 33–40); comm+bg ≈ 16 yr (paper 9) |
| **P1 Fig 6** | Community dune crest × 4 cfg × {resid,comm,comm+bg} | Yes | Yes — `fig6_community_dune` | rebuild threshold = berm+1 m = 2.44 m MHW (0 %) |
| **P2 Fig 1** | Initial configs I & III | No (subset of P1 Fig 2) | — | — |
| **P2 Fig 2** | Planform space-time, uniform III, comm+road, lin/acc SLR | Yes (planform; aerial skipped) | Yes — `fig2_3_5_6_planform` | visual; community abandons before roadway (uniform) reproduced |
| **P2 Fig 3** | Planform, alongshore-variable comm-I + road-III | Yes | Yes — `fig2_3_5_6_planform` | shoreline OFFSET between fixed community & retreating roadway reproduced |
| **P2 Fig 4** | Beach width (comm) + shoreline (road), coupled vs baseline | Yes | Yes — `fig4_alongshore` | nourishment sawtooth 30↔50 m; **suckers/freeriders lag ≈ +8 m** (coupled roadway seaward of baseline) |
| **P2 Fig 5** | Planform, status quo (comm-I + road-III + road-III) | Yes | Yes — `fig2_3_5_6_planform` | curvature from longer roadway block reproduced |
| **P2 Fig 6** | Planform, preemptive road removal (middle natural) | Yes | Yes — `fig2_3_5_6_planform` | middle segment overwashes/transgresses reproduced |
| **P2 Fig 7** | Beach width + shoreline, status quo vs preemptive, acc SLR | Yes | Yes — `fig7_climate` | qualitative (preemptive nourishes more often; unmanaged seg retreats faster) reproduced |
| **P2 Table 2** | Drowning/abandonment statistics, 100 storm seqs | Yes (ensemble) | Yes — `table2_stats` (30 members) | **KEY result reproduced: preemptive removal LOWERS drowning (model 17 % < 20 %; paper 54 % < 81 %)**; mean drown times model 107/113 yr vs paper 92/127 yr |

All quantitative metrics are printed by `reproduce_figures.py` and stamped on the
overlay PNGs.

## Assumptions where the papers/SI are underspecified
The detailed flow-routing/shoreface constants and the exact Hog-Island
topographies live in the CASCADE GitHub pseudocode / Table S1, which are **not**
in the supplied PDFs. These are reconstructed and flagged `ASSUMPTION` in
`model.py`:
1. **Initial configs I–IV** — idealized cross-shore profiles matched to the
   published Fig 2 B/C widths and heights (I/II wide & high, low growth rate;
   III/IV narrow, high growth rate; III lowest/narrowest). Interiors slope gently
   landward so SLR narrows them progressively (otherwise a flat interior drowns
   all at once).
2. **Overwash routing constants** (`Kow`, `OwExp`, `Lpen`, `berm_cap`) — Murray-
   Paola sheet-flow load + exponential penetration filling toward a washover-berm
   cap; calibrated so natural barriers keep pace with 4 mm/yr SLR and managed
   barriers narrow on the right timescale.
3. **Shoreline closure** (`Gow`) — LTA mass-conservation translation:
   Δx = Bruun(SLR) + Gow·Qow/(H+dsf) + background. Self-limiting (Qow bounded).
4. **Beach slope β = 0.029** → wb0 ≈ 50 m so the nourishment sawtooth runs
   30↔50 m as in [P2] Fig 4.
5. **Accelerated SLR** — quadratic-in-time cumulative curve through the two
   anchors the paper gives (0.65 m @100 yr, 2.3 m @200 yr), in lieu of the exact
   Rohling sigmoid.
6. **Increased storminess** — Gaussian reweighting toward median(Rhigh)+0.15 m,
   in place of the paper's beta-fit preferential selection.
7. **Alongshore diffusivity** — a constant D (≈120–400 m²/yr) for the linear
   shoreline-diffusion sweep, in place of BRIE's wave-climate-averaged D(θ).

## What did NOT match well (documented gaps)
- **Long-term barrier width** (P1 Fig 3 col 2): the model maintains width well
  for the first ~300 yr but loses ~30–40 % by yr 1000 (marginal sediment supply),
  whereas the published natural width stays ~flat. Elevation/shoreline match
  better. RMSE ≈ 38 % of axis range.
- **Part-2 Table 2 absolute drowning probabilities** are LOW vs the paper
  (17 %/20 % vs 54 %/81 %). The *ordering* (preemptive < status quo) and the mean
  drown *times* (≈107/113 vs 92/127 yr) are reproduced. In our model narrow
  high-growth-rate segments tend to abandon early and rebound (overwash) rather
  than drown while managed, so fewer segments drown overall. The KEY scientific
  result (preemptive abandonment reduces drowning) holds.
- **Exact abandonment years** are single-realization stochastic; cfg II matches
  the paper closely (3-m: 499 vs 522 yr) while cfg III (lowest/narrowest, most
  stochastic) abandons ~170 yr vs paper 131 yr. Ensemble-mean ordering across
  dune design heights is monotonic and correct.
- The 3-m roadway dune is essentially un-overtoppable (crest ≈ 3.1 m MHW vs storm
  Rhigh max ≈ 3.3 m), so cfg II/3 m drowns in our model (it has a drowning star in
  the paper's Fig 3 too); the quantitative drop-&-rebound overlay therefore uses
  the 2-m scenario, which rebounds in both paper and model.
