# Digitization notes — Goldstein & Moore (2016)

PDF: `../Goldstein and Moore 2016.pdf`. Pages rendered with
`tools.digitize.render_pdf_page(pdf, page_idx, dpi=300)` and read off against the
gridded MATLAB axes. Pixel→data calibration was established from the axis frame
and tick/label pixel positions detected on the rendered PNGs.

## Figure 1 (page 3) — storm-erosion curve ΔD/D vs R/D
- `fig1_optimized.csv` — solid curve, optimized GP fit (eq. 2, C1=8.8, C2=4.6).
- `fig1_upper.csv` — upper dashed envelope (C1=6, C2=4), max erosion.
- `fig1_lower.csv` — lower dashed envelope (C1=32, C2=7), min erosion.
- Calibration (300 dpi): x-axis px 853→R/D=0, px 1718→R/D=5; y-axis px 1071→0,
  px 390→ΔD/D=1.5. Curves sampled at 0.25–0.5 R/D intervals. Field-data scatter
  intentionally NOT digitized (per brief: reproduce the fitted curve only).

## Figure 3 (page 6) — basic-model bifurcation diagrams & stability diagram
Axes for panels b–d: S* linear 0–20, D* 0–1. Branches read off the published
solid (stable) and dashed (unstable separatrix) curves.
- `fig3b_R0.1_upper.csv`, `fig3b_R0.1_unstable.csv` — R*=0.1.
- `fig3c_R0.3_upper.csv`, `fig3c_R0.3_unstable.csv` — R*=0.3.
- `fig3d_R0.8_upper.csv`, `fig3d_R0.8_unstable.csv` — R*=0.8.

Panel 3a (stability diagram). NOTE its S* axis runs 0–~30 (not 20): calibration
px 1037→S*=0, 22.8 px per S* unit (ticks 5/10/15/20 at px 1150/1267/1381/1493);
R* px 905→0, px 448→1. The grey/white region boundaries were extracted
automatically by scanning each pixel row for grey→white→grey transitions:
- `fig3a_bistable_left.csv` — onset of bistability (single-resistant → bistable).
- `fig3a_bistable_right.csv` — fold where the resistant dune disappears
  (bistable → single-overwash).

## Figure 2 (page 3) — observed vs predicted dune erosion (a/b/c)
Field-data scatter (testing subset of Long et al. [2014]) plotted against the
GP-equation predictions for the upper/optimized/lower coefficient sets, each with
a 1:1 reference line. The only model element is the y=x line (perfect prediction);
the scatter is field data that depends on the unavailable raw Long et al. dataset.
We therefore do NOT digitize Fig 2 and reproduce only the 1:1 reference line
analytically inside `figure2_one_to_one()` (drawn, not compared point-by-point).

## Figure 4 (page 7) — stability diagrams for the three coefficient sets
Three S*-R* stability diagrams: (a) upper envelope C1=6,C2=4; (b) optimized
C1=8.8,C2=4.6 (identical to Fig 3a); (c) lower envelope C1=32,C2=7. Grey = single
attracting state, white = bistable. Panel frames (300 dpi, page 7): top y=428
(R*=1), bottom y=742 (R*=0); panel A x=1001→1314, B x=1441→1753, C x=1880→2191,
each spanning S*=0→20. The white(bistable)/grey boundary was extracted
automatically by scanning each pixel row inside the frame for the left-most and
right-most white column:
- `fig4_upper_left.csv` / `fig4_upper_right.csv` — onset / fold boundary (a).
- `fig4_optimized_left.csv` / `fig4_optimized_right.csv` — (b).
- `fig4_lower_left.csv` / `fig4_lower_right.csv` — (c). The lower-envelope fold
  runs off the right edge (S*>20) at high R*, so its right boundary is only
  meaningful at low R*.
Stored as (R*, S*) pairs (R* in column 1).

## Figure 5 b–d (page 8) — threshold-model bifurcation diagrams
Threshold (Heaviside) bifurcation diagrams at R*=0.1/0.3/0.8. Resistant branch is
pinned at D*=1 and the overwash-flat branch sits near D*≈0; the dashed separatrix
is the curve in between and asymptotes to R* as S* grows. Panel frames (300 dpi,
page 8): 5b x=1712→2179 y=448→919; 5c x=1038→1508 y=1120→1580; 5d x=1712→2179
y=1120→1580; S*=0→20, D*=0→1. The dashed separatrix was extracted by collecting
mid-range dark pixels per column and taking the per-S*-bin median (which averages
over the dash gaps), excluding the panel-letter glyph in the top-right corner:
- `fig5b_R0.1_separatrix.csv`, `fig5c_R0.3_separatrix.csv`,
  `fig5d_R0.8_separatrix.csv`.
The 5d separatrix rises very steeply over S*≲2 with sparse dashes, so its
low-S* points are approximate; its plateau (→0.8) and the 5b/5c curves are clean.

## Figures 5a, 6, 7 — model output checked against stated landmarks
Figs 5a (threshold stability), 6 (R*=0.2, S*=3 time series), and 7 (R*=0.4
bottleneck time series) are themselves model output; they are reproduced
directly from our model and checked against the paper's stated quantitative
landmarks (separatrix D*=0.13; threshold onset at R*=0.4 ≈ S*=0.68;
"almost-entirely-bistable" threshold diagram) rather than point digitization.
