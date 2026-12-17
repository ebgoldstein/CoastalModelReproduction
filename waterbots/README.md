# Waterbots — Haff (2001) agent-based landscape-evolution model

A from-scratch Python reimplementation of the model in

> Peter K. Haff, **"Waterbots"**, Chapter 9 in *Landscape Erosion and Evolution
> Modeling* (R.S. Harmon & W.W. Doe III, eds.), Kluwer Academic / Plenum, New
> York, 2001, pp. 239–275.

Nothing here is derived from any original/published source code — only from the
scanned chapter (`Waterbots.pdf`), which has **no text layer**.  Every page was
rendered to an image and OCR'd by eye; page numbers are cited throughout.

---

## 1. What the model is

A **waterbot** is a discrete mobile agent that represents an effective parcel of
water.  One waterbot is dropped on a cell of a DEM and routed **downslope**
cell-by-cell (to the lowest of its 8 neighbours, or by a stochastic
downslope-weighted choice) until it leaves the map edge or reaches a depression.
As it travels it **picks up, carries and drops sediment** by a simple LOCAL rule,
updating the topography "on the fly" (p.243).  Many waterbots move
**asynchronously and independently** (they interact only through the shared
topography), so the model is a cellular-automaton / particle-based overland-flow
landscape-evolution model (p.239, p.272).

- **Iteration** = one pass of a whole population of waterbots over the DEM
  (p.243).  Uniform precipitation ⇒ ~1 waterbot per cell ⇒ ~P² bots for a P×P
  map; sediment work scales ~P³ (p.243).
- **Long-term evolution** = repeated iterations dropping fresh populations,
  DEM₀→DEM₁→DEM₂ (p.244).

## 2. Rules and equations implemented (`model.py`)

| Rule / quantity | Equation (chapter) | Page | Implementation |
|---|---|---|---|
| Fluvial transport capacity | `q_s = k q^n S^m` (Eq. 1) | 242 | linear `n=m=1` used throughout (p.252) |
| Per-waterbot capacity | `L_cap = k·R·Δl·S = k·q_cell·S`, `q_cell=R·Δl` | 244 | `capacity = k*R*dl*slope` |
| Sediment rule | *"Always carry an amount of sediment proportional to local slope"* | 242, 247 | erode the deficit if `cap>load`, deposit the excess if `cap<load`, at every visited cell |
| Topography update | "changed on the fly" | 243 | DEM edited immediately as each bot passes |
| Stability | `kRSτ < ½Δz` (Eq. 2) ⇔ `kRτ < ½Δl` (Eq. 3) | 244 | von Neumann criterion; respected by parameter choices |
| Bedrock erosion | `(∂z/∂t)_br = k_br q^v S^μ` (Eq. 5), linear `v=μ=1` | 246 | optional |
| Bedrock thickness/bot | `Δz_br = φ_br·R·Δl·S / φ` (Eq. 7) | 247 | rule (ii): once alluvium is exhausted, incise bedrock up to remaining capacity |
| Combined bedrock–alluvial rule (i)/(ii) | italic text | 247 | carry ∝ slope; if not enough alluvium pick up what's there, then bedrock |
| Hillslope diffusion | `q_s,diff = D·S` (Eq. 4) | 245 | "diffusionbots"; **off** in the Black Mountains examples (p.246), provided as an option |
| Pit conditioning | "conditioningbots" fill closed depressions | 255 | priority-flood pit fill (same conditioned surface) |
| Stochastic routing | downslope-weighted random neighbour to reduce D8 artifacts | 255 | `w ∝ S_down^route_power`, one uniform draw |
| Hillslope number | `E_h = h_r/(kRτS_h)` (Eq. 13) | 262 | `WaterbotModel.E_h` |
| Channel number | `E_c = min(h_r, kRτS_h)/(kRτS_c)` (Eq. 14) | 262 | `WaterbotModel.E_c` |
| Fan number | `E_f = min(h_r+h_a, kRτS_k)/(kRτS_f)` (Eq. 15) | 263 | `WaterbotModel.E_f` |
| Pseudo-hydrograph | distribution of travel distances (cells) for bots at an outlet | 253 | `WaterbotModel.pseudo_hydrograph` / `path_lengths` |
| Contributing area / drainage net | running count of bots per cell; threshold ⇒ channel | 256 | `contributing_area`, `drainage_network` |

Nonlinear transport (Eqs 10–12, pp.250–251: `q_s = k'q^nS`,
`k' = (k_n/q_cell^{n-1})(Δl/Δl₀)^{2n-2}`, `q_s,waterbot = (1/N)k'q^nS`) is
documented in the model header but **not exercised**, because the chapter assumes
linear transport for ALL illustrative examples (p.252).

### Parameters and sources

| Parameter | Symbol | Value used | Source |
|---|---|---|---|
| Cell size | `Δl` | 30 m | USGS 1:24000 DEM resolution (p.243) |
| Transport coeff. | `k` | 0 (routing), 0.02–0.033 (erosion) | `k=0` for drainage figs (p.256); `kRτ=0.033` for Fig.6/8 (p.259) |
| Effective rainfall | `R` | 1 (flux scale) | `q_cell=R·Δl` (p.244); absolute value not specified |
| Episode time | `τ` | 1 | between-iteration time (p.244); sets units only |
| Regolith thickness | `h_r` | 1 m | "regolith thickness was set at 1 m" (p.258, Fig.6) |
| von Neumann number | `kRτ` | 0.033 | stated for Figs 6 & 8 (p.259, p.260) |

## 3. The big caveat — why the figures use a *synthetic* DEM

**Every spatial model-output figure in the chapter is computed on the *real*
1:24000 USGS Furnace Creek / Black Mountains quadrangle DEM** (≈5.7×10⁵ cells,
p.254).  That DEM is **field data and is not contained in the scanned chapter** —
there is no way to recover it from the document.  Consequently the published
panels (Figs 5,6,8,10,11,12,14,15) and the field-derived plots (Fig 3 outlet,
Fig 9 long profile, Fig 16 slopes) **cannot be pixel-reproduced from the document
alone.**

The honest, non-overfitting approach taken here: implement the waterbot rules
faithfully and run them on a **synthetic Black-Mountains-like DEM**
(`black_mountains_dem`) that reproduces the same *geomorphic setting* the chapter
models — a mountain range whose canyons drain through a single canyon mouth across
alluvial fans to a low-slope playa.  For each chapter figure we then produce a
**visual reproduction + a derived metric** that tests whether the model exhibits
the published *behaviour*.

## 4. Figure inventory and per-figure status

| Fig | p. | Type | Reproduced? | Comparison |
|---|---|---|---|---|
| 1 | 240 | location map | no (schematic) | — |
| 2 | 241 | waterbot-path schematic | no (schematic) | informs the algorithm |
| 3 | 253 | **pseudo-hydrograph** (model) | **yes — quantitative shape** | digitized + RMSE overlay |
| 4 | 254 | aerial photo | no (photo) | — |
| 5a/b/c | 256–7 | **drainage networks** (model) | **yes — visual + metric** | drainage density vs threshold |
| 6 | 259 | **erosion-deposition, transport-limited** (model) | **yes — visual + metric** | erosion-slope vs deposition-slope |
| 7 | 259 | geologic map | no (field data) | — |
| 8 | 260 | **erosion-deposition, bare bedrock** (model) | **yes — visual + metric** | |Δz| on bedrock vs alluvium |
| 9 | 264 | observed channel long-profile | no (field data) | discussed |
| 10/11 | 266–7 | **diversion stream patterns** (model) | **yes — folded into diversion fig** | flow-capture metric |
| 12a/b | 268 | **waterbot counts, dam diversion** (model) | **yes — visual + metric** | before/after + incision |
| 13 | 269 | photo | no (photo) | — |
| 14 | 269 | precipitation-cloud runoff (model, real DEM) | partial (mechanism = drop_mask footprint) | — |
| 15 | 270 | diversion fan incision (model, real DEM) | **yes — incision panel of diversion fig** | incision/deposition totals |
| 16 | 271 | channel & fan slopes (field-derived) | no (field data) | mechanism shown via `E_f` |
| — | 261–3 | **dimensionless numbers E_h,E_c,E_f** | **yes — bar chart of two regimes** | both regimes correct sign |

Reproduced as figures in `figures/`:

- `fig5_drainage_network_comparison.png` — Fig 5a/b/c
- `fig6_erosion_deposition_comparison.png` — Fig 6
- `fig8_bedrock_erosion_deposition_comparison.png` — Fig 8
- `fig3_pseudohydrograph_comparison.png` — Fig 3 (quantitative)
- `fig10_11_12_diversion_comparison.png` — Figs 10/11/12/15 (diversion experiment)
- `dimensionless_numbers_comparison.png` — Eqs 13–15

## 5. Per-figure agreement (filled from the latest run)

See the `AGREEMENT SUMMARY` printed by `reproduce_figures.py`.  Latest:

- **Fig 5 drainage networks** — channel-cell fraction decreases monotonically
  with threshold (≈3.5 % at >1000 cells → ≈48 % at >100 → ≈83 % at >2), exactly
  the published thinning from sparse trunks (5a) to a dense dendritic web (5c).
  The model produces a hierarchical, tree-like network draining to one outlet.
- **Fig 6 (transport-limited)** — mean slope of *eroding* cells > mean slope of
  *depositing* cells; erosion concentrates on steep canyon walls, deposition in
  channels/fans/playa, as in the published map.
- **Fig 8 (bare bedrock)** — mean |Δz| on bedrock slopes ≪ on alluvial cover;
  change is confined to the thin alluvium in channels/fans (bedrock untouched),
  matching the published "no erosion on the bedrock portion of the map".
- **Fig 3 pseudo-hydrograph** — normalised-shape RMSE ≈ 0.31 of unit range.  The
  model reproduces the rising-limb → broad-peak → abrupt-falling-limb envelope.
  The published figure's **second peak** is explicitly the *more distant Furnace
  Creek drainage* (p.253) — a property of the specific real two-drainage basin
  that a generic synthetic basin does not contain.
- **Figs 10/11/12/15 diversion** — damming the trunk channel reroutes ~half the
  flow into the neighbouring drainage; the diverted flow produces fresh incision
  and toe deposition on the receiving fan, reproducing the human-induced
  Furnace-Creek-into-Gower-Gulch diversion behaviour (p.266–270).
- **Eqs 13–15 transport numbers** — regolith case gives E_h,E_c,E_f all > 1
  (aggradation, Fig 6 regime); bare-bedrock case gives all < 1 (incision, Fig 8
  regime), matching the chapter's two contrasted regimes (p.263).

## 6. Assumptions where the chapter is underspecified

- **Absolute units** of `k`, `R`, `τ` are not given (the chapter works in the
  dimensionless group `kRτ`).  We set `R=τ=1` so `kRτ=k`, and choose `k` to hit
  the stated `kRτ=0.033`.
- **Stochastic routing weights** — the chapter says weights give "enough
  variation … (but not eliminate)" grid artifacts (p.255) but gives no formula;
  we use `w ∝ S_down^p` with `p=1`.
- **Pit conditioning** — Haff routes iterative "conditioningbots"; we use an
  equivalent priority-flood fill that produces the same hydrologically
  conditioned surface.
- **Real DEM unavailable** — addressed in §3; the synthetic
  `black_mountains_dem` stands in for the Furnace Creek quadrangle.
- **`E_f` slopes** — the fan/channel/supply slopes `S_f,S_k,S_c,S_h` in Eqs
  13–15 are read from the real DEM in the chapter; we use representative values
  for the two regimes (steeper receiving fan ⇒ incision, Fig 16).

## 7. What did not match / could not be done

- **Pixel-level reproduction of any spatial panel** is impossible without the
  real quadrangle DEM (§3).  We reproduce behaviour + metrics instead.
- **Fig 3 second peak** — not reproduced (it is the distant-Furnace-Creek
  drainage of the specific real basin; p.253).  We match the dominant
  rising/peak/falling structure.
- **Figs 9 and 16** — observed long-profile and field-derived slope curves; these
  are field data, not model output, so they are not reproduced (the *mechanism*
  Fig 16 illustrates — steeper fan ⇒ incision — is shown via `E_f`).
- **Fig 14** precipitation-"cloud" footprint is represented by the `drop_mask`
  precipitation footprint but not drawn as a standalone figure.

## 8. Legibility of the scan

The scan was legible throughout.  All equations (1–15) and figure captions were
readable at 200–300 dpi.  No pages required special work-arounds; figure plots
(Fig 3, Fig 16) were re-rendered at 300 dpi and cropped to read values off the
gridlines.

## 9. Running

```
cd waterbots
../.venv/bin/python reproduce_figures.py
```

Pure NumPy/Matplotlib; no other dependencies.  **Runtime: ~3–4 min** on a laptop
(the agent-based routing of several ×10⁴ waterbots over ~10⁴-cell DEMs is the
cost; the chapter notes computation scales ~P³, p.243).  Each figure is written
to `figures/<fig>_comparison.png`; the digitized published Fig 3 lives in
`digitized/` with a `.json` provenance sidecar.
```
