# Cellular beach-cusp model with two grain sizes

A Python re-implementation of the self-organization beach-cusp model of Werner & Fink (1993) and
Coco, Huntley & O'Hare (2000), extended with a coarse and a fine sediment fraction.
The full write-up is in [REPORT.md](REPORT.md). The baseline reproduces 3 of the 14 published figures
in full and 10 in part; REPORT.md section "Baseline verification" lists every comparison.

## Layout

| Path | What it holds |
| --- | --- |
| `cuspmodel/core.py` | Single-grain kernels: particle motion, plane-fit smoothing, angle of repose, one swash cycle |
| `cuspmodel/model.py` | `Params` and `CuspModel` (single-grain driver); its header lists every rule the papers leave open and the choice made |
| `cuspmodel/core2f.py` | Two-fraction swash-cycle kernel |
| `cuspmodel/strat.py` | Active layer and substrate book-keeping for two fractions |
| `cuspmodel/model2f.py` | `GrainParams` and `CuspModel2F` (two-fraction driver) |
| `cuspmodel/diagnostics.py` | Cusp spacing, relief, horn positions, spectra, sorting and flow diagnostics |
| `tests/test_model.py` | 16 unit tests (physics checks, conservation, angle of repose, neutral and single-fraction limits) |
| `experiments/repro_coco.py`, `plot_repro.py` | Reproduction of the published figures and stated behaviours of both papers, and their plots |
| `experiments/exp2f.py`, `plot_exp2f.py` | Two-grain experiments E1-E12, and their plots |
| `results/` | Raw outputs (JSON, NPZ) of every run behind the report |
| `figures/` | Figures used in the report |
| `research/` | Literature notes, observational targets, and the review and verification notes (`review_*.md`) |
| `review/` | The reviewers' and fact-checkers' own scripts and outputs, kept as a record; all but `review/final_check/` were written against the pre-review code |
| `papers/` | Empty; the two source papers were read from copies elsewhere on this machine |

## Requirements

Python 3.10+, `numpy`, `numba`, `matplotlib`, `pytest`.

## Run

```bash
python3 -m pytest tests -q                 # unit tests, a few seconds
python3 experiments/repro_coco.py          # reproduce the published figures (about 8 minutes on 24 cores)
python3 experiments/plot_repro.py
python3 experiments/exp2f.py               # two-grain experiments (about 12 minutes)
python3 experiments/plot_exp2f.py
```

A minimal run:

```python
from cuspmodel.model import CuspModel, Params
from cuspmodel.model2f import CuspModel2F, GrainParams

m = CuspModel(Params(nx=62, ny=292, x_swash=2.2, seed=1))     # single grain, 29.2 m of beach
m.run(200)
print(m.metrics())

mix = CuspModel2F(Params(nx=62, ny=292, x_swash=2.2, seed=1),
                  GrainParams(fc0=0.7, overpass=3.0, thr=0.05, chi=0.3, exch=0.1, infil=0.3))
mix.run(200)
print(mix.metrics()["dfc_horn_bay"])                          # horn minus bay surface coarse fraction
```

Note on numba: kernels are compiled with `cache=True`. After editing `cuspmodel/core.py`, delete
`cuspmodel/__pycache__` so that `core2f.py` is recompiled against the new helpers.

Notes in `research/` written before 9 October 2026 20:00 (`canonical_spec.md`, `wf1993.md`, `coco2000*.md`) predate the
direct reading of both papers; where they say a Werner & Fink rule is unknown, `research/review_fidelity.md` section 1
and the header of `cuspmodel/model.py` supersede them.
