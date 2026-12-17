# Digitized data provenance

All curves/values read off the rendered figure PNGs of the two Anarde et al.
(2024) Earth's Future PDFs in this directory (rendered at 170-340 dpi, viewed,
DATA coordinates read against gridlines). MHW datum, time in years.

- `fig3_natural_{I,II}_{elevation,width,shoreline}.csv` — [P1] Fig 3 (page 10),
  NATURAL baseline (dark-blue) curve, configurations I and II.
- `fig3_road2m_II_elevation.csv` — [P1] Fig 3 (page 10), config II, 2-m roadway
  dune design (drop-and-rebound elevation trajectory).
- `p1_abandonment_reference.json` — [P1] sec 3.1 text + Figs 3/4: roadway
  abandonment years, relocation/rebuild counts (config II).
- `p1_community_reference.json` — [P1] sec 3.2 text + Figs 5/6: community
  nourishment intervals and abandonment years.
- `p2_table2_reference.json` — [P2] Table 2 (page 12): 100-storm-sequence
  drowning %/time and abandonment statistics (accelerated SLR).

Cross-section initial-profile peaks for [P1] Fig 2 are encoded directly in the
`fig2_initial_configs` reproduction (no CSV).
