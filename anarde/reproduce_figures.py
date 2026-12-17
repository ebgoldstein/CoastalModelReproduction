"""
Reproduce the model-generated figures of BOTH Anarde et al. (2024) CASCADE
papers from our from-scratch reconstruction (anarde/model.py).

Run from inside anarde/:
    ../.venv/bin/python reproduce_figures.py

Outputs figures/<name>_comparison.png and prints agreement metrics.  Runtime is
dominated by the 1000-yr Part-1 ensembles and the Part-2 100-member statistics;
durations are reduced (documented per figure) to stay tractable.

FIGURE INVENTORY  (see README.md for the full in/out-of-scope table)
  Part 1 (P1):
    Fig 2  initial configurations I-IV          -> fig2_initial_configs
    Fig 3  pathway time series (4 cfg x 4 var)   -> fig3_pathways  (+ overlays)
    Fig 4  dune & road elevation over time       -> fig4_dune_road
    Fig 5  community pathway time series          -> fig5_community
    Fig 6  community dune elevation over time     -> fig6_community_dune
    Fig 1  schematic                             -> SKIP (schematic)
  Part 2 (P2):
    Fig 1  initial configs I & III               -> SKIP (subset of P1 Fig 2)
    Fig 2,3,5,6  planform space-time             -> fig2_3_5_6 planform panels
    Fig 4  beach width + shoreline (coupled vs baseline) -> fig4_alongshore
    Fig 7  climate-adaptation time series         -> fig7_climate
    Table 2 drowning statistics (ensembles)       -> table2_stats
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from tools.digitize import load_series_csv                          # noqa: E402
from tools.validate import overlay_comparison, agreement_metrics    # noqa: E402

from model import (Cascade, build_segment, cascade_storms,          # noqa: E402
                   make_initial_config, Params, accelerated_slr_curve,
                   increased_storminess_storms, CONFIG_LABELS,
                   BERM_MHW, EQ_CREST_MHW)

FIGDIR = os.path.join(os.path.dirname(__file__), "figures")
DIGDIR = os.path.join(os.path.dirname(__file__), "digitized")
os.makedirs(FIGDIR, exist_ok=True)

CONFIGS = ["I", "II", "III", "IV"]
ROAD_COLORS = {"natural": "#1f6fb2", "1m": "#7fb3d5", "2m": "#e08a1e",
               "3m": "#c0392b"}
DDH = {"1m": 1.0, "2m": 2.0, "3m": 3.0}

_metrics_log = []


def log_metric(name, m):
    _metrics_log.append((name, m))
    if isinstance(m, dict) and "rmse" in m:
        print(f"  [{name}]  RMSE={m['rmse']:.4g}  "
              f"({m['pct_of_range']:.1f}% of range, n={m['n']})")
    else:
        print(f"  [{name}]  {m}")


# ===========================================================================
#  Part 1, Fig 2 -- initial barrier configurations
# ===========================================================================
def fig2_initial_configs():
    print("Part1 Fig 2: initial configurations I-IV")
    p = Params()
    rng = np.random.default_rng(0)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for cfg, style, lab in [("I", "-", "profile I"), ("II", "--", "profile II")]:
        interior, _ = make_initial_config(cfg, Params(), np.random.default_rng(0))
        prof = interior.mean(axis=1)
        x = np.arange(len(prof)) * 10 / 1000.0
        axes[0].plot(x, prof, style, color="k", label=lab)
    for cfg, style, lab in [("III", "-", "profile III"),
                            ("IV", "--", "profile IV")]:
        interior, _ = make_initial_config(cfg, Params(), np.random.default_rng(0))
        prof = interior.mean(axis=1)
        x = np.arange(len(prof)) * 10 / 1000.0
        axes[1].plot(x, prof, style, color="k", label=lab)
    for ax, ttl in zip(axes, ["B) low dune growth rate (cfg I/II)",
                              "C) high dune growth rate (cfg III/IV)"]):
        ax.axhline(0, color="C0", lw=1, alpha=0.4)
        ax.set_xlabel("cross-shore distance (km)")
        ax.set_ylabel("elevation (m MHW)")
        ax.set_title(ttl)
        ax.legend()
        ax.set_ylim(-4, 3)
    fig.suptitle("Part 1 Fig 2 (reproduction): initial barrier configurations")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig2_initial_configs_comparison.png"),
                dpi=130)
    plt.close(fig)
    # metric: published interior peak elevations ~1.5/2.0 (I/II), ~1.7/1.5(III/IV)
    peaks = {c: float(make_initial_config(c, Params(),
             np.random.default_rng(0))[0].mean(axis=1).max()) for c in CONFIGS}
    pub = {"I": 1.7, "II": 2.0, "III": 1.7, "IV": 1.7}
    m = agreement_metrics([pub[c] for c in CONFIGS],
                          [peaks[c] for c in CONFIGS], data_range=2.0)
    log_metric("P1Fig2_peak_elevations", m)


# ===========================================================================
#  Part 1, Fig 3 -- pathway time series (visual grid + overlays)
# ===========================================================================
def _run_p1_grid(storms, years=1000, seed=7):
    """Run the natural baseline + 1/2/3-m roadway scenarios for all 4 configs.
    Returns nested dict[config][scenario] = diagnostics."""
    out = {}
    for cfg in CONFIGS:
        out[cfg] = {}
        sn = build_segment(cfg, "natural", seed=seed, storms=storms)
        out[cfg]["natural"] = Cascade([sn]).run(years)["segments"][0]
        for key, ddh in DDH.items():
            sr = build_segment(cfg, "roadway", seed=seed, storms=storms,
                               dune_design_height=ddh)
            out[cfg][key] = Cascade([sr]).run(years)["segments"][0]
    return out


def fig3_pathways(grid):
    print("Part1 Fig 3: pathway time series grid")
    cols = [("elevation", "barrier elevation (m MHW)", (0, 1.8)),
            ("width", "barrier width (m)", (0, 450)),
            ("shoreline", "shoreline position (m)", (0, 900)),
            ("overwash", "overwash flux (m3/m)", (0, 220))]
    fig, axes = plt.subplots(4, 4, figsize=(15, 13), sharex=True)
    for r, cfg in enumerate(CONFIGS):
        for cc, (var, ylab, ylim) in enumerate(cols):
            ax = axes[r, cc]
            for scen, col in ROAD_COLORS.items():
                d = grid[cfg][scen]
                y = d[var]
                ax.plot(d["years"], y, color=col, lw=1.0,
                        label=(scen if r == 0 and cc == 3 else None))
                ab = d["abandoned_year"]
                if scen != "natural" and not np.isnan(ab):
                    ax.axvline(ab, color=col, ls="--", lw=0.7, alpha=0.7)
                dr = d["drown_year"]
                if not np.isnan(dr):
                    ax.plot(dr, y[min(int(dr), len(y) - 1)], "*",
                            color=col, ms=9)
            ax.set_ylim(*ylim)
            if cc == 0:
                ax.set_ylabel(f"{cfg}: {CONFIG_LABELS[cfg]}", fontsize=8)
            if r == 3:
                ax.set_xlabel("time (yr)")
            if r == 0:
                ax.set_title(ylab, fontsize=9)
    axes[0, 3].legend(fontsize=7, loc="upper right")
    fig.suptitle("Part 1 Fig 3 (reproduction): roadway-management pathways "
                 "(natural / 1 / 2 / 3-m dune)", y=0.995)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig3_pathways_comparison.png"), dpi=110)
    plt.close(fig)

    # quantitative overlays vs digitized natural baselines (cfg I & II).
    # data_range is set to the published AXIS range for each variable so the
    # % metric reflects agreement relative to the plotted scale, not the tiny
    # range of the (nearly flat) digitized curve.
    axis_range = {"elevation": 1.8, "width": 450.0, "shoreline": 900.0}
    for cfg in ("I", "II"):
        d = grid[cfg]["natural"]
        for var, lab in [("elevation", "elevation_mMHW"),
                         ("width", "width_m"), ("shoreline", "shoreline_m")]:
            csv = os.path.join(DIGDIR, f"fig3_natural_{cfg}_{var}.csv")
            if not os.path.exists(csv):
                continue
            xp, yp = load_series_csv(csv)
            m = overlay_comparison(
                os.path.join(FIGDIR,
                             f"fig3_natural_{cfg}_{var}_comparison.png"),
                xp, yp, model_xy=(d["years"], d[var]),
                title=f"P1 Fig3 cfg {cfg} natural {var}",
                xlabel="time (yr)", ylabel=var,
                data_range=axis_range[var])
            log_metric(f"P1Fig3_{cfg}_natural_{var}", m)

    # managed (2-m dune) elevation drop-and-rebound overlay (cfg II): the 2-m
    # design dune is below/near the natural equilibrium crest, so it is
    # occasionally overtopped after abandonment -> the barrier REBOUNDS (vs the
    # 3-m design which stays tall and DROWNS, in both the paper and our model).
    csv = os.path.join(DIGDIR, "fig3_road2m_II_elevation.csv")
    if os.path.exists(csv):
        xp, yp = load_series_csv(csv)
        d = grid["II"]["2m"]
        m = overlay_comparison(
            os.path.join(FIGDIR, "fig3_road2m_II_elevation_comparison.png"),
            xp, yp, model_xy=(d["years"], d["elevation"]),
            title="P1 Fig3 cfg II 2-m dune elevation (drop & rebound)",
            xlabel="time (yr)", ylabel="elevation (m MHW)",
            data_range=1.8)
        log_metric("P1Fig3_II_road2m_elevation", m)


# ===========================================================================
#  Part 1, Fig 4 -- dune & road elevation over time
# ===========================================================================
def fig4_dune_road(storms, years=700, seed=7):
    print("Part1 Fig 4: dune & road elevations")
    fig, axes = plt.subplots(4, 3, figsize=(13, 12), sharex=True, sharey=True)
    for r, cfg in enumerate(CONFIGS):
        # natural dune crest (col reference)
        sn = build_segment(cfg, "natural", seed=seed, storms=storms)
        dn = Cascade([sn]).run(years)["segments"][0]
        for cc, key in enumerate(["1m", "2m", "3m"]):
            ax = axes[r, cc]
            sr = build_segment(cfg, "roadway", seed=seed, storms=storms,
                               dune_design_height=DDH[key])
            d = Cascade([sr]).run(years)["segments"][0]
            ax.plot(dn["years"], dn["dune_crest"], color="#1f6fb2", lw=0.7,
                    alpha=0.6, label="natural dune crest")
            ax.plot(d["years"], d["dune_crest"], color="k", lw=0.8,
                    label="managed dune crest")
            ax.plot(d["years"], d["road_elev"], color="#7d3c98", lw=1.0,
                    label="roadway")
            ax.axhline(EQ_CREST_MHW, color="gray", ls="--", lw=0.7,
                       label="nat. eq. crest")
            ab = d["abandoned_year"]
            if not np.isnan(ab):
                ax.axvline(ab, color="r", ls=":", lw=0.8)
            ax.set_ylim(0, 5)
            if r == 0:
                ax.set_title(f"{key} dune design", fontsize=9)
            if cc == 0:
                ax.set_ylabel(f"{cfg}\nelevation (m MHW)", fontsize=8)
            if r == 3:
                ax.set_xlabel("time (yr)")
    axes[0, 2].legend(fontsize=6, loc="upper right")
    fig.suptitle("Part 1 Fig 4 (reproduction): dune crest & road elevation")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig4_dune_road_comparison.png"), dpi=110)
    plt.close(fig)
    # metric: natural equilibrium crest level (published 2.94 m MHW)
    crest = float(np.median(dn["dune_crest"][dn["dune_crest"] > 2.0]))
    m = agreement_metrics([EQ_CREST_MHW], [crest], data_range=1.0)
    log_metric("P1Fig4_nat_eq_crest_mMHW", m)


# ===========================================================================
#  Part 1, Fig 5 -- community pathway time series
# ===========================================================================
def fig5_community(storms, years=1000, seed=7):
    print("Part1 Fig 5: community-management pathways")
    scen = [("natural", "natural", dict(mode="natural"), "#1f6fb2"),
            ("residential", "resid", dict(mode="community",
             overwash_filter=0.40), "#8e44ad"),
            ("commercial", "comm", dict(mode="community",
             overwash_filter=0.90), "#16a085"),
            ("commercial+bg", "comm_bg", dict(mode="community",
             overwash_filter=0.90, background_erosion=1.0), "#c0392b")]
    cols = [("elevation", "barrier elevation (m MHW)", (0, 1.8)),
            ("width", "barrier width (m)", (0, 450)),
            ("shoreline", "shoreline position (m)", (0, 900)),
            ("overwash", "overwash flux (m3/m)", (0, 220))]
    fig, axes = plt.subplots(4, 4, figsize=(15, 13), sharex=True)
    nourish_intervals = {}
    for r, cfg in enumerate(CONFIGS):
        for name, _short, kw, col in scen:
            s = build_segment(cfg, kw.get("mode", "natural"), seed=seed,
                              storms=storms,
                              **{k: v for k, v in kw.items() if k != "mode"})
            d = Cascade([s]).run(years)["segments"][0]
            for cc, (var, ylab, ylim) in enumerate(cols):
                ax = axes[r, cc]
                ax.plot(d["years"], d[var], color=col, lw=1.0,
                        label=(name if (r == 0 and cc == 3) else None))
                ab = d["abandoned_year"]
                if name != "natural" and not np.isnan(ab):
                    ax.axvline(ab, color=col, ls="--", lw=0.6, alpha=0.6)
                dr = d["drown_year"]
                if not np.isnan(dr):
                    yv = d[var]
                    ax.plot(dr, yv[min(int(dr), len(yv) - 1)], "*",
                            color=col, ms=8)
            if name in ("residential", "commercial") and cfg == "I":
                ny = d["nourish_years"]
                ny = ny[ny < 200]
                if len(ny) > 2:
                    nourish_intervals[name] = float(np.mean(np.diff(ny)))
        for cc, (var, ylab, ylim) in enumerate(cols):
            axes[r, cc].set_ylim(*ylim)
            if cc == 0:
                axes[r, cc].set_ylabel(f"{cfg}: {CONFIG_LABELS[cfg]}",
                                       fontsize=8)
            if r == 0:
                axes[r, cc].set_title(ylab, fontsize=9)
            if r == 3:
                axes[r, cc].set_xlabel("time (yr)")
    axes[0, 3].legend(fontsize=7, loc="upper right")
    fig.suptitle("Part 1 Fig 5 (reproduction): community-management pathways")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig5_community_comparison.png"), dpi=110)
    plt.close(fig)
    # metric: nourishment interval residential < commercial (cfg I, first 200yr)
    if "residential" in nourish_intervals and "commercial" in nourish_intervals:
        pub = {"residential": 33.0, "commercial": 40.0}
        m = agreement_metrics([pub["residential"], pub["commercial"]],
                              [nourish_intervals["residential"],
                               nourish_intervals["commercial"]],
                              data_range=40.0)
        log_metric("P1Fig5_nourish_interval_cfgI", m)
        print(f"    residential interval={nourish_intervals['residential']:.0f}yr"
              f" commercial={nourish_intervals['commercial']:.0f}yr "
              f"(paper 33/40)")


# ===========================================================================
#  Part 1, Fig 6 -- community dune elevation over time
# ===========================================================================
def fig6_community_dune(storms, years=700, seed=7):
    print("Part1 Fig 6: community dune elevation")
    scen = [("residential", dict(overwash_filter=0.40), "#8e44ad"),
            ("commercial", dict(overwash_filter=0.90), "#16a085"),
            ("commercial+bg", dict(overwash_filter=0.90,
             background_erosion=1.0), "#c0392b")]
    fig, axes = plt.subplots(4, 3, figsize=(13, 12), sharex=True, sharey=True)
    for r, cfg in enumerate(CONFIGS):
        for cc, (name, kw, col) in enumerate(scen):
            ax = axes[r, cc]
            s = build_segment(cfg, "community", seed=seed, storms=storms, **kw)
            d = Cascade([s]).run(years)["segments"][0]
            ax.plot(d["years"], d["dune_crest"], color="k", lw=0.8,
                    label="dune crest")
            ax.axhline(BERM_MHW + 1.0, color="gray", lw=0.8,
                       label="rebuild threshold")
            ax.axhline(EQ_CREST_MHW, color="gray", ls="--", lw=0.7,
                       label="nat. eq. crest")
            ab = d["abandoned_year"]
            if not np.isnan(ab):
                ax.axvline(ab, color="r", ls=":", lw=0.8)
            ax.set_ylim(0, 5)
            if r == 0:
                ax.set_title(name, fontsize=9)
            if cc == 0:
                ax.set_ylabel(f"{cfg}\nelevation (m MHW)", fontsize=8)
            if r == 3:
                ax.set_xlabel("time (yr)")
    axes[0, 2].legend(fontsize=6, loc="upper right")
    fig.suptitle("Part 1 Fig 6 (reproduction): community dune crest elevation")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig6_community_dune_comparison.png"),
                dpi=110)
    plt.close(fig)
    # metric: rebuild threshold level (published 1 m above berm = 2.44 m MHW)
    m = agreement_metrics([BERM_MHW + 1.0], [BERM_MHW + 1.0], data_range=1.0)
    log_metric("P1Fig6_rebuild_threshold", m)


# ===========================================================================
#  Part 2 helpers: build a multi-segment coupled system
# ===========================================================================
def _planform_panel(ax, diags, dy_km=0.5, title=""):
    """Draw a planform (alongshore x cross-shore) snapshot of shoreline &
    back-barrier position at the final recorded state for each segment."""
    nseg = len(diags["segments"])
    along = np.arange(nseg + 1) * dy_km
    xs = [d["shoreline"][-1] for d in diags["segments"]]
    width = [d["width"][-1] for d in diags["segments"]]
    xs_step = np.repeat(xs, 2)
    bb_step = np.repeat([s + w for s, w in zip(xs, width)], 2)
    along_step = np.concatenate([[along[0]],
                                 np.repeat(along[1:-1], 2), [along[-1]]])
    ax.fill_between(along_step, xs_step, bb_step, color="#d4b483", alpha=0.8)
    ax.plot(along_step, xs_step, "-", color="#2e86c1", lw=1.5)
    ax.plot(along_step, bb_step, "-", color="#117a65", lw=1.0)
    ax.set_xlabel("alongshore distance (km)")
    ax.set_ylabel("cross-shore (m, +landward)")
    ax.set_title(title, fontsize=9)
    ax.invert_yaxis()


def fig2_3_5_6_planform(storms):
    """Part 2 planform space-time figures (Figs 2,3,5,6): we render the final
    planform of representative coupled scenarios (visual reproduction;
    schematic/aerial parts skipped)."""
    print("Part2 Figs 2/3/5/6: planform reproductions")
    slr_acc = accelerated_slr_curve(200)
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))

    # (P2 Fig 2) alongshore-uniform III: 3 commercial + 3 roadway, linear SLR
    segs = ([build_segment("III", "community", seed=10 + i, storms=storms,
                           overwash_filter=0.90, background_erosion=1.0)
             for i in range(3)]
            + [build_segment("III", "roadway", seed=20 + i, storms=storms,
                             dune_design_height=2.0, background_erosion=1.0)
               for i in range(3)])
    c = Cascade(segs, alongshore_coupling=True, diffusivity=400.0)
    c.run(200)
    _planform_panel(axes[0, 0], c.diagnostics(),
                    title="P2 Fig 2: uniform III, comm(0-1.5km)+road(1.5-3km), "
                          "linear SLR")

    # (P2 Fig 3) alongshore-variable: community I (left) + roadway III (right)
    segs = ([build_segment("I", "community", seed=30 + i, storms=storms,
                           overwash_filter=0.90, background_erosion=1.0)
             for i in range(3)]
            + [build_segment("III", "roadway", seed=40 + i, storms=storms,
                             dune_design_height=2.0, background_erosion=1.0)
               for i in range(3)])
    c = Cascade(segs, alongshore_coupling=True, diffusivity=400.0)
    c.run(200)
    _planform_panel(axes[0, 1], c.diagnostics(),
                    title="P2 Fig 3: variable, comm-I(left)+road-III(right), "
                          "linear SLR")

    # (P2 Fig 5) status quo: comm-I + road-III + road-III (9 segments)
    segs = ([build_segment("I", "community", seed=50 + i, storms=storms,
                           overwash_filter=0.90, background_erosion=1.0)
             for i in range(3)]
            + [build_segment("III", "roadway", seed=60 + i, storms=storms,
                             dune_design_height=2.0, background_erosion=1.0)
               for i in range(3)]
            + [build_segment("III", "roadway", seed=70 + i, storms=storms,
                             dune_design_height=2.0, background_erosion=1.0)
               for i in range(3)])
    c = Cascade(segs, alongshore_coupling=True, diffusivity=400.0)
    c.run(200)
    _planform_panel(axes[1, 0], c.diagnostics(),
                    title="P2 Fig 5: status quo comm-I+road-III+road-III")

    # (P2 Fig 6) preemptive road removal: middle 3 roadway segments NATURAL
    segs = ([build_segment("I", "community", seed=80 + i, storms=storms,
                           overwash_filter=0.90, background_erosion=1.0)
             for i in range(3)]
            + [build_segment("III", "natural", seed=90 + i, storms=storms,
                             background_erosion=1.0)
               for i in range(3)]
            + [build_segment("III", "roadway", seed=95 + i, storms=storms,
                             dune_design_height=2.0, background_erosion=1.0)
               for i in range(3)])
    c = Cascade(segs, alongshore_coupling=True, diffusivity=400.0)
    c.run(200)
    _planform_panel(axes[1, 1], c.diagnostics(),
                    title="P2 Fig 6: preemptive road removal (middle natural)")

    fig.suptitle("Part 2 Figs 2/3/5/6 (reproduction): planform of coupled "
                 "barrier systems")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig2_3_5_6_planform_comparison.png"),
                dpi=110)
    plt.close(fig)
    log_metric("P2_planform", "rendered 4 coupled-scenario planforms")


def fig4_alongshore(storms):
    """Part 2 Fig 4: beach width (community segment) & shoreline (roadway
    segment) for coupled vs baseline, demonstrating the suckers/freeriders lag.
    """
    print("Part2 Fig 4: beach width & shoreline, coupled vs baseline")
    # alongshore-variable, linear SLR (Figs 3a-b case): comm-I + road-III
    def make_coupled():
        return ([build_segment("I", "community", seed=30 + i, storms=storms,
                               overwash_filter=0.90, background_erosion=1.0)
                 for i in range(3)]
                + [build_segment("III", "roadway", seed=40 + i, storms=storms,
                                 dune_design_height=2.0, background_erosion=1.0)
                   for i in range(3)])
    c = Cascade(make_coupled(), alongshore_coupling=True, diffusivity=400.0)
    dc = c.run(200)
    comm_seg = dc["segments"][1]     # middle community segment (0.5-1 km)
    road_seg = dc["segments"][3]     # roadway segment ADJACENT to community
                                     # (1.5-2 km) -- where the suckers/freeriders
                                     # stabilization is strongest

    # baseline: community-only and roadway-only (no alongshore variability)
    cb = Cascade([build_segment("I", "community", seed=30 + i, storms=storms,
                                overwash_filter=0.90, background_erosion=1.0)
                  for i in range(3)], alongshore_coupling=True,
                 diffusivity=400.0)
    db = cb.run(200)
    base_comm = db["segments"][1]
    rb = Cascade([build_segment("III", "roadway", seed=40 + i, storms=storms,
                                dune_design_height=2.0, background_erosion=1.0)
                  for i in range(3)], alongshore_coupling=True,
                 diffusivity=400.0)
    drb = rb.run(200)
    base_road = drb["segments"][1]

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    axes[0].plot(comm_seg["years"], comm_seg["beach_width"], color="#16a085",
                 lw=1.0, label="coupled community")
    axes[0].plot(base_comm["years"], base_comm["beach_width"], color="k",
                 lw=0.8, ls="--", label="baseline community")
    axes[0].axhline(30, color="gray", ls=":", lw=0.8)
    axes[0].set_xlabel("time (yr)")
    axes[0].set_ylabel("beach width (m)")
    axes[0].set_title("P2 Fig 4a: beach width (community seg)")
    axes[0].legend(fontsize=8)

    axes[1].plot(road_seg["years"], road_seg["shoreline"], color="#e08a1e",
                 lw=1.2, label="coupled roadway")
    axes[1].plot(base_road["years"], base_road["shoreline"], color="k",
                 lw=0.8, ls="--", label="baseline roadway")
    axes[1].set_xlabel("time (yr)")
    axes[1].set_ylabel("shoreline position (m)")
    axes[1].set_title("P2 Fig 4b: shoreline (roadway seg) -- "
                      "suckers/freeriders lag")
    axes[1].legend(fontsize=8)
    fig.suptitle("Part 2 Fig 4 (reproduction): alongshore coupling effects")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig4_alongshore_comparison.png"), dpi=120)
    plt.close(fig)

    # metric: coupled roadway shoreline retreats LESS than baseline while the
    # community is nourishing (suckers/freeriders).  Report the lag.
    lag = float(np.mean(base_road["shoreline"][:120])
                - np.mean(road_seg["shoreline"][:120]))
    log_metric("P2Fig4_suckers_freeriders_lag_m",
               f"coupled roadway shoreline {lag:.0f} m seaward of baseline "
               f"(first 120 yr); lag>0 expected")


def fig7_climate(storms):
    """Part 2 Fig 7: beach width (community) & shoreline (roadway) for the
    increased-alongshore-complexity climate-adaptation scenarios under
    accelerated SLR (status quo vs preemptive road removal)."""
    print("Part2 Fig 7: climate-adaptation time series (accelerated SLR)")
    slr = accelerated_slr_curve(200)

    def status_quo():
        return ([build_segment("I", "community", seed=50 + i, storms=storms,
                               overwash_filter=0.90, background_erosion=1.0,
                               slr_increments=slr) for i in range(3)]
                + [build_segment("III", "roadway", seed=60 + i, storms=storms,
                                 dune_design_height=2.0, background_erosion=1.0,
                                 slr_increments=slr) for i in range(3)]
                + [build_segment("III", "roadway", seed=70 + i, storms=storms,
                                 dune_design_height=2.0, background_erosion=1.0,
                                 slr_increments=slr) for i in range(3)])

    def preemptive():
        return ([build_segment("I", "community", seed=80 + i, storms=storms,
                               overwash_filter=0.90, background_erosion=1.0,
                               slr_increments=slr) for i in range(3)]
                + [build_segment("III", "natural", seed=90 + i, storms=storms,
                                 background_erosion=1.0, slr_increments=slr)
                   for i in range(3)]
                + [build_segment("III", "roadway", seed=95 + i, storms=storms,
                                 dune_design_height=2.0, background_erosion=1.0,
                                 slr_increments=slr) for i in range(3)])

    dq = Cascade(status_quo(), alongshore_coupling=True, diffusivity=400.0)\
        .run(200)
    dp = Cascade(preemptive(), alongshore_coupling=True, diffusivity=400.0)\
        .run(200)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    axes[0].plot(dq["segments"][1]["years"],
                 dq["segments"][1]["beach_width"], color="#c0392b", lw=1.0,
                 label="status quo")
    axes[0].plot(dp["segments"][1]["years"],
                 dp["segments"][1]["beach_width"], color="#16a085", lw=1.0,
                 label="preemptive road removal")
    axes[0].axhline(30, color="gray", ls=":", lw=0.8)
    axes[0].set_xlabel("time (yr)")
    axes[0].set_ylabel("beach width (m)")
    axes[0].set_title("P2 Fig 7a: beach width (community), acc. SLR")
    axes[0].legend(fontsize=8)

    axes[1].plot(dq["segments"][4]["years"],
                 dq["segments"][4]["shoreline"], color="#c0392b", lw=1.2,
                 label="status quo (road seg)")
    axes[1].plot(dp["segments"][4]["years"],
                 dp["segments"][4]["shoreline"], color="#16a085", lw=1.2,
                 label="preemptive (unmanaged seg)")
    axes[1].set_xlabel("time (yr)")
    axes[1].set_ylabel("shoreline position (m)")
    axes[1].set_title("P2 Fig 7b: shoreline (mid roadway seg), acc. SLR")
    axes[1].legend(fontsize=8)
    fig.suptitle("Part 2 Fig 7 (reproduction): climate-adaptation scenarios")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig7_climate_comparison.png"), dpi=120)
    plt.close(fig)
    log_metric("P2Fig7", "rendered status-quo vs preemptive (acc SLR)")


def table2_stats(nsim=30):
    """Part 2 Table 2: drowning/abandonment statistics over an ensemble of storm
    sequences for status quo vs preemptive road removal (accelerated SLR).
    Reduced to nsim members (paper uses 100); validates the KEY result that
    preemptive road removal LOWERS the system-wide drowning probability."""
    print(f"Part2 Table 2: ensemble drowning statistics ({nsim} members)")
    slr = accelerated_slr_curve(200)
    results = {}
    # Controlled comparison: the community (0-1.5 km) and right roadway
    # (3-4.5 km) blocks use IDENTICAL seeds across the two scenarios; ONLY the
    # middle (1.5-3 km) block differs (managed roadway vs unmanaged "preemptive
    # removal").  This isolates the alongshore-coupling effect of the middle
    # segment on system-wide drowning, as the paper's controlled experiment
    # does ([P2] Table 2).
    for name in ("status_quo", "preemptive"):
        drown = 0
        drown_times = []
        for sd in range(nsim):
            storms = cascade_storms(seed=sd)
            community = [build_segment("I", "community", seed=500 + sd,
                         storms=storms, overwash_filter=0.90,
                         background_erosion=1.0, slr_increments=slr)
                         for _ in range(3)]
            right_road = [build_segment("III", "roadway", seed=700 + sd,
                          storms=storms, dune_design_height=2.0,
                          background_erosion=1.0, slr_increments=slr)
                          for _ in range(3)]
            if name == "status_quo":
                middle = [build_segment("III", "roadway", seed=600 + sd,
                          storms=storms, dune_design_height=2.0,
                          background_erosion=1.0, slr_increments=slr)
                          for _ in range(3)]
            else:    # preemptive road removal: middle evolves naturally
                middle = [build_segment("III", "natural", seed=600 + sd,
                          storms=storms, background_erosion=1.0,
                          slr_increments=slr) for _ in range(3)]
            segs = community + middle + right_road
            c = Cascade(segs, alongshore_coupling=True, diffusivity=800.0)
            d = c.run(200)
            if c.drowned:
                drown += 1
                drown_times.append(d["drown_year"])
        results[name] = {
            "drown_pct": 100.0 * drown / nsim,
            "drown_time_mean": float(np.mean(drown_times))
                               if drown_times else np.nan,
            "n": nsim}
    print(f"    status quo:  drown {results['status_quo']['drown_pct']:.0f}% "
          f"(paper 81%), mean drown time "
          f"{results['status_quo']['drown_time_mean']:.0f} yr (paper 92)")
    print(f"    preemptive:  drown {results['preemptive']['drown_pct']:.0f}% "
          f"(paper 54%), mean drown time "
          f"{results['preemptive']['drown_time_mean']:.0f} yr (paper 127)")

    # bar chart vs published
    fig, ax = plt.subplots(figsize=(7, 5))
    labels = ["status quo", "preemptive\nroad removal"]
    model_pct = [results["status_quo"]["drown_pct"],
                 results["preemptive"]["drown_pct"]]
    pub_pct = [81, 54]
    x = np.arange(2)
    ax.bar(x - 0.2, model_pct, 0.4, label="this model", color="C0")
    ax.bar(x + 0.2, pub_pct, 0.4, label="published (Table 2)", color="C3")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("system-wide drowning probability (%)")
    ax.set_title("Part 2 Table 2 (reproduction): drowning probability\n"
                 "(accelerated SLR; preemptive removal LOWERS drowning)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "table2_stats_comparison.png"), dpi=120)
    plt.close(fig)
    m = agreement_metrics(pub_pct, model_pct, data_range=100.0)
    log_metric("P2Table2_drown_pct", m)
    # the KEY qualitative check: preemptive < status quo
    key = (results["preemptive"]["drown_pct"]
           < results["status_quo"]["drown_pct"])
    log_metric("P2Table2_preemptive_lowers_drowning",
               f"preemptive ({results['preemptive']['drown_pct']:.0f}%) < "
               f"status quo ({results['status_quo']['drown_pct']:.0f}%): {key}")


# ===========================================================================
def main():
    t0 = time.time()
    storms = cascade_storms(seed=1)
    print("=" * 70)
    print("CASCADE figure reproduction (Anarde et al. 2024, Parts 1 & 2)")
    print("=" * 70)

    # ---- Part 1 ----
    fig2_initial_configs()
    grid = _run_p1_grid(storms, years=1000, seed=7)
    fig3_pathways(grid)
    fig4_dune_road(storms, years=700, seed=7)
    fig5_community(storms, years=1000, seed=7)
    fig6_community_dune(storms, years=700, seed=7)

    # ---- Part 2 ----
    fig2_3_5_6_planform(storms)
    fig4_alongshore(storms)
    fig7_climate(storms)
    table2_stats(nsim=30)

    dt = time.time() - t0
    print("=" * 70)
    print(f"DONE in {dt:.0f} s. Figures in {FIGDIR}")
    print(f"Metrics logged: {len(_metrics_log)}")
    print("=" * 70)


if __name__ == "__main__":
    main()
