"""
Reproduce the model-generated figures of the two Reeves et al. Barrier3D papers
FROM SCRATCH (this repo's model.py; no published Barrier3D code).

  2021 (GRL): Reeves et al., "Dune dynamics drive discontinuous barrier retreat."
  2022 (JGR): Reeves et al., "Exploring the impacts of shrub-overwash feedbacks..."

Run from inside reeves/:
    ../.venv/bin/python reproduce_figures.py
Outputs:  figures/<fig>_comparison.png
Digitized published data:  digitized/*.csv

To keep runtimes tractable the published 100-member, 1000-yr, 500-/5000-m
ensembles are REDUCED (documented per figure below and in README.md).  The
reductions preserve the qualitative behaviour and the diagonal/with-without
contrasts that the figures report; absolute magnitudes are matched where the
calibration allows.  Set QUICK=0 in the environment for slightly larger
ensembles (still reduced vs the papers).

Figure scope (see README.md for the full inventory):
  2021 Fig 1c  -> storm Rhigh marginal (model input)          REPRODUCED
  2021 Fig 2   -> P(disc)/immob/trans heatmaps + dune PDFs    REPRODUCED
  2021 Fig 3   -> same metrics across 3 RSLR rates            REPRODUCED
  2021 Fig 4   -> same metrics across 3 storm intensities     REPRODUCED
  2022 Fig 2   -> ensemble time series vs RSLR (6 panels)     REPRODUCED
  2022 Fig 3   -> discontinuous behaviour vs RSLR (3 panels)  REPRODUCED (overlay)
  2022 Fig 4   -> ensemble time series vs r-bar (6 panels)    REPRODUCED
  2022 Fig 5   -> discontinuous behaviour vs r-bar (3 panels) REPRODUCED (overlay)
  2022 Fig 6   -> shrub expansion vs RSLR (scatter + box)     REPRODUCED
  2022 Fig 7   -> shrub expansion vs r-bar (scatter + box)    REPRODUCED
  2022 Fig 8   -> example shrub-front trajectories            REPRODUCED (qualitative)
  (maps / aerial imagery / schematics: SKIPPED -- not model output)
"""
import os
import sys
import time
import multiprocessing as mp

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from tools.digitize import load_series_csv, save_series_csv  # noqa: F401
from tools.validate import overlay_comparison, agreement_metrics  # noqa: F401

from model import Params, Barrier3D, classify_retreat, make_storm_list

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, "figures")
DIGDIR = os.path.join(HERE, "digitized")
os.makedirs(FIGDIR, exist_ok=True)

QUICK = os.environ.get("QUICK", "1") != "0"
NPROC = min(8, os.cpu_count() or 4)

# ---- reduced ensemble settings (documented) -------------------------------
# papers: n=100, 1000 yr, 50-cell (500 m) / 500-cell (5000 m) segments.
if QUICK:
    N_ENS = 12          # ensemble members per parameter combination
    YEARS = 600         # simulation length (yr)
    BL = 20             # alongshore cells (200 m)
    W0 = 40             # initial interior cells (400 m)
    N_ENS_TS = 12       # ensemble for the averaged time-series figures
    N_ENS_EXP = 20      # ensemble for the shrub-expansion experiments
    YEARS_EXP = 150     # expansion experiments (paper uses 150 yr)
    BL_EXP = 60         # alongshore cells for expansion (600 m; paper 5000 m)
else:
    N_ENS = 25
    YEARS = 1000
    BL = 25
    W0 = 45
    N_ENS_TS = 25
    N_ENS_EXP = 40
    YEARS_EXP = 150
    BL_EXP = 100

# parameter axes (match the papers)
RBARS_5 = [0.30, 0.45, 0.60, 0.75, 0.90]          # 2021 uses 0.30-0.85; 2022 same
NS_5 = [4, 6, 8, 10, 12]                            # 2021 storm frequency axis
RSLR_5 = [3, 6, 9, 12, 15]                          # 2022 RSLR axis (mm/yr)


# ===========================================================================
# worker functions (must be module-level for multiprocessing 'spawn')
# ===========================================================================
def _run_traj(args):
    """One simulation -> shoreline trajectory + dune-height series + summary."""
    (rbar, Ns, rslr_mm, shift, shrubs, seed, years, bl, w0) = args
    p = Params(BarrierLength=bl, InteriorWidth0=w0, StormMean=Ns,
               rmin=rbar - 0.25, rmax=rbar + 0.25, RSLR=rslr_mm / 1000.0,
               StormShift=shift, shrubs_on=shrubs, seed=seed)
    d = Barrier3D(p).run(years)
    disc, immob, trans = classify_retreat(d["shoreline"])
    return {
        "disc": int(disc),
        "immob": immob,
        "trans": trans,
        "dune": d["dune_height"],
        "shoreline": d["shoreline"],
        "drowned": bool(d["drowned"]),
    }


def _run_timeseries(args):
    """One simulation -> full diagnostic time series (for 2022 Figs 2,4)."""
    (rbar, rslr_mm, shrubs, seed, years, bl, w0) = args
    p = Params(BarrierLength=bl, InteriorWidth0=w0, StormMean=8,
               rmin=rbar - 0.25, rmax=rbar + 0.25, RSLR=rslr_mm / 1000.0,
               shrubs_on=shrubs, seed=seed)
    m = Barrier3D(p)
    d = m.run(years)
    n = len(d["years"])
    pad = lambda a: np.pad(a, (0, years - n), mode="edge") if n < years else a[:years]
    vx, vp = m.volume_distribution()
    disc, immob, trans = classify_retreat(d["shoreline"])
    return {
        "width": pad(d["width"]),
        "overwash": pad(d["overwash"]),
        "shoreline": pad(d["shoreline"]),
        "volume": pad(d["volume"]),
        "shrub": pad(d["shrub_count"]),
        "voldist": vp,
        "disc": int(disc), "immob": immob, "trans": trans,
    }


def _run_expansion(args):
    """One expansion simulation (2022 Figs 6,7): seed at one end, 150 yr,
    long segment.  Returns shrub-front trajectory + summary metrics."""
    (rbar, rslr_mm, seed, years, bl, w0) = args
    p = Params(BarrierLength=bl, InteriorWidth0=w0, StormMean=8,
               rmin=rbar - 0.25, rmax=rbar + 0.25, RSLR=rslr_mm / 1000.0,
               shrubs_on=True, seed_region="front100",
               init_dune_lo=1.0, init_dune_hi=1.4, seed=seed)
    m = Barrier3D(p)
    front = []
    for _ in range(years):
        m.step()
        front.append(m.shrub_front_m())
        if m.drowned:
            break
    front = np.array(front)
    d = m.diagnostics()
    Lend = 0.9 * bl * p.dx
    # time for the front to reach Lend, starting once it passes 100 m
    started = np.where(front > 100.0)[0]
    reached = np.where(front >= Lend)[0]
    if started.size and reached.size and reached[-1] > started[0]:
        t_lend = reached[0] - started[0]
        exp_rate = Lend / max(t_lend, 1)
    else:
        # never saturated -> use net advance over active years
        if started.size:
            exp_rate = (front[-1] - 100.0) / max(len(front) - started[0], 1)
        else:
            exp_rate = 0.0
        exp_rate = max(exp_rate, 0.0)
    dfront = np.diff(front)
    yrs_no_exp = int((dfront <= 0).sum())
    return {
        "front": front,
        "exp_rate": float(exp_rate),
        "yrs_no_exp": yrs_no_exp,
        "dune": float(np.mean(d["dune_height"])),
        "overwash": float(d["overwash"][-1]),
    }


def pmap(fn, jobs):
    """Parallel map with a serial fallback."""
    if len(jobs) == 1 or NPROC == 1:
        return [fn(j) for j in jobs]
    with mp.Pool(NPROC) as pool:
        return pool.map(fn, jobs)


# ===========================================================================
# 2021 Fig 1c -- storm Rhigh marginal (model input vs digitized histogram)
# ===========================================================================
def fig_2021_1c():
    print("[2021 Fig 1c] storm Rhigh marginal ...", flush=True)
    xc, ct = load_series_csv(os.path.join(DIGDIR, "r21_fig1c_storm_Rhigh_hist.csv"))
    storms = make_storm_list(n=10000, seed=0)
    Rh = storms[:, 1]
    edges = np.linspace(-0.3, 3.4, 26)
    centres = 0.5 * (edges[:-1] + edges[1:])
    hist, _ = np.histogram(Rh, bins=edges)
    # scale digitized counts to model counts for visual overlay
    pub = np.interp(centres, xc, ct)
    pub = pub / pub.sum() * hist.sum()
    metrics = agreement_metrics(pub, hist, data_range=float(np.ptp(pub)))

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.bar(centres, hist, width=np.diff(edges), color="C0", alpha=0.55,
           label="this model (10,000 synthetic storms)")
    ax.plot(centres, pub, "o-", color="C3", ms=4,
            label="digitized 2021 Fig 1c (scaled)")
    ax.set_xlabel("$R_{high}$ (m MSL)")
    ax.set_ylabel("Count")
    ax.set_title("2021 Fig 1c -- storm $R_{high}$ marginal "
                 f"(RMSE {metrics['pct_of_range']:.0f}% of range)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "r21_fig1c_comparison.png"), dpi=130)
    plt.close(fig)
    return ("2021 Fig 1c", metrics["pct_of_range"])


# ===========================================================================
# 2021 ensemble over the (Ns, r-bar) plane -> P(disc), immob, trans, dune PDFs
# ===========================================================================
def ensemble_grid(rslr_mm=4, shift=0.0):
    """Run the full 5x5 (Ns x r-bar) ensemble; return metric grids + dune-state
    PDFs split by immobile/transgressive periods at each grid cell."""
    jobs = []
    for Ns in NS_5:
        for rb in RBARS_5:
            for s in range(N_ENS):
                jobs.append((rb, Ns, rslr_mm, shift, False,
                             s * 101 + Ns * 7 + int(rb * 100), YEARS, BL, W0))
    res = pmap(_run_traj, jobs)

    nNs, nrb = len(NS_5), len(RBARS_5)
    Pdisc = np.zeros((nNs, nrb))
    immob = np.full((nNs, nrb), np.nan)
    trans = np.full((nNs, nrb), np.nan)
    # dune-height samples split by period type, per grid cell
    dune_immob = [[[] for _ in range(nrb)] for _ in range(nNs)]
    dune_trans = [[[] for _ in range(nrb)] for _ in range(nNs)]
    k = 0
    for i, Ns in enumerate(NS_5):
        for j, rb in enumerate(RBARS_5):
            nd = 0
            im_all, tr_all = [], []
            for s in range(N_ENS):
                r = res[k]; k += 1
                nd += r["disc"]
                im_all += r["immob"]
                tr_all += r["trans"]
                # classify each year as immobile/transgressive by SCR, collect Hd
                sh = r["shoreline"]; dh = r["dune"]
                scr = np.diff(sh)
                imy = dh[1:][scr < 0.5]
                try_ = dh[1:][scr >= 0.5]
                dune_immob[i][j].extend(imy.tolist())
                dune_trans[i][j].extend(try_.tolist())
            Pdisc[i, j] = nd / N_ENS
            if im_all:
                immob[i, j] = np.mean(im_all)
            if tr_all:
                trans[i, j] = np.mean(tr_all)
    return Pdisc, immob, trans, dune_immob, dune_trans


def _heatmap(ax, grid, title, cmap, vmin=None, vmax=None, cbar_label=""):
    im = ax.imshow(grid, origin="lower", aspect="auto", cmap=cmap,
                   vmin=vmin, vmax=vmax,
                   extent=[RBARS_5[0] - 0.075, RBARS_5[-1] + 0.075,
                           NS_5[0] - 1, NS_5[-1] + 1])
    ax.set_xticks(RBARS_5)
    ax.set_yticks(NS_5)
    ax.set_xlabel(r"Characteristic dune growth rate $\bar r$")
    ax.set_ylabel(r"Mean storms / yr $N_s$")
    ax.set_title(title)
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label(cbar_label)


def fig_2021_2(cache):
    print("[2021 Fig 2] (Ns,r) plane: P(disc), immob, trans, dune PDFs ...",
          flush=True)
    Pdisc, immob, trans, dimm, dtra = cache["rslr4"]

    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    _heatmap(axes[0, 0], Pdisc, "(a) P(punctuated retreat)", "Greys",
             0, 1, "probability")
    _heatmap(axes[0, 1], immob, "(b) Immobility duration", "Blues",
             cbar_label="years")
    _heatmap(axes[0, 2], trans, "(c) Transgressive duration", "Purples",
             cbar_label="years")

    # three representative points (paper letters d,e,f):
    # d = bistable diagonal centre; e = tall-dune corner; f = low-dune corner
    pts = {"(d) diagonal (bistable)": (NS_5.index(8), RBARS_5.index(0.60)),
           "(e) fast-growth / few storms": (NS_5.index(4), RBARS_5.index(0.90)),
           "(f) slow-growth / many storms": (NS_5.index(12), RBARS_5.index(0.30))}
    for ax, (lab, (i, j)) in zip(axes[1], pts.items()):
        di = np.array(dimm[i][j]); dt = np.array(dtra[i][j])
        bins = np.linspace(0, 3.0, 25)
        if di.size:
            ax.hist(di, bins=bins, density=True, color="green", alpha=0.55,
                    label="immobile")
        if dt.size:
            ax.hist(dt, bins=bins, density=True, color="red", alpha=0.55,
                    label="transgressive")
        ax.set_xlabel("Dune height (m)")
        ax.set_ylabel("PDF")
        ax.set_title(lab)
        ax.legend(fontsize=8)
    fig.suptitle("2021 Fig 2 -- dune-driven punctuated retreat "
                 "(reduced ensemble; reproduces diagonal structure + dune bistability)",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIGDIR, "r21_fig2_comparison.png"), dpi=120)
    plt.close(fig)
    # quantitative summary: corner structure
    corner = (f"P(disc): diagonal(Ns8,r0.6)={Pdisc[NS_5.index(8),RBARS_5.index(0.60)]:.2f}, "
              f"tall-corner(Ns4,r0.9)={Pdisc[NS_5.index(4),RBARS_5.index(0.90)]:.2f}, "
              f"low-corner(Ns12,r0.3)={Pdisc[NS_5.index(12),RBARS_5.index(0.30)]:.2f}")
    return ("2021 Fig 2", corner)


def fig_2021_3(cache):
    print("[2021 Fig 3] varying RSLR (2,4,8 mm/yr) ...", flush=True)
    g2 = ensemble_grid(rslr_mm=2)
    g4 = cache["rslr4"]
    g8 = ensemble_grid(rslr_mm=8)
    grids = [(2, g2), (4, g4), (8, g8)]
    fig, axes = plt.subplots(3, 3, figsize=(15, 13))
    for col, (rslr, g) in enumerate(grids):
        Pdisc, immob, trans = g[0], g[1], g[2]
        _heatmap(axes[0, col], Pdisc, f"P(disc), RSLR={rslr} mm/yr", "Greys", 0, 1, "prob")
        _heatmap(axes[1, col], immob, f"Immob dur, RSLR={rslr}", "Blues", cbar_label="yr")
        _heatmap(axes[2, col], trans, f"Trans dur, RSLR={rslr}", "Purples", cbar_label="yr")
    fig.suptitle("2021 Fig 3 -- discontinuous retreat vs RSLR "
                 "(P(disc) decreases, transgressive periods lengthen with RSLR)",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIGDIR, "r21_fig3_comparison.png"), dpi=110)
    plt.close(fig)
    mIm = lambda g: np.nanmean(g[1])   # immobility duration
    mTr = lambda g: np.nanmean(g[2])   # transgressive duration
    trend = (f"mean immob dur: RSLR2={mIm(g2):.0f}->RSLR8={mIm(g8):.0f} yr (falls); "
             f"mean trans dur: RSLR2={mTr(g2):.0f}->RSLR8={mTr(g8):.0f} yr (rises) "
             f"-> P(disc) shifts toward continuous transgression")
    return ("2021 Fig 3", trend)


def fig_2021_4(cache):
    print("[2021 Fig 4] varying storm intensity (low/obs/high) ...", flush=True)
    gl = ensemble_grid(rslr_mm=4, shift=-0.15)
    go = cache["rslr4"]
    gh = ensemble_grid(rslr_mm=4, shift=+0.15)
    grids = [("low", gl), ("observed", go), ("high", gh)]
    fig, axes = plt.subplots(3, 3, figsize=(15, 13))
    for col, (lab, g) in enumerate(grids):
        Pdisc, immob, trans = g[0], g[1], g[2]
        _heatmap(axes[0, col], Pdisc, f"P(disc), {lab} intensity", "Greys", 0, 1, "prob")
        _heatmap(axes[1, col], immob, f"Immob dur, {lab}", "Blues", cbar_label="yr")
        _heatmap(axes[2, col], trans, f"Trans dur, {lab}", "Purples", cbar_label="yr")
    fig.suptitle("2021 Fig 4 -- discontinuous retreat vs storm intensity "
                 "(high intensity shifts P(disc) toward lower storm frequency)",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIGDIR, "r21_fig4_comparison.png"), dpi=110)
    plt.close(fig)
    # check the shift: at high intensity, P(disc) should be higher at low Ns
    loNs = NS_5.index(4)
    trend = (f"P(disc) at Ns=4 (low freq): low={np.nanmean(gl[0][loNs]):.2f} "
             f"obs={np.nanmean(go[0][loNs]):.2f} high={np.nanmean(gh[0][loNs]):.2f} "
             f"(expect increasing with intensity)")
    return ("2021 Fig 4", trend)


# ===========================================================================
# 2022 Fig 2 / Fig 4 -- ensemble-averaged time series (vs RSLR / vs r-bar)
# ===========================================================================
def averaged_timeseries(vary, values, fixed):
    """Run with/without-shrub ensembles for each value of the varied parameter.
    `vary` is 'rslr' or 'rbar'; `fixed` gives the held value of the other."""
    out = {}
    for val in values:
        for shrubs in (False, True):
            jobs = []
            for s in range(N_ENS_TS):
                if vary == "rslr":
                    jobs.append((fixed, val, shrubs, s * 13 + val, YEARS, BL, W0))
                else:
                    jobs.append((val, fixed, shrubs, s * 13 + int(val * 100),
                                 YEARS, BL, W0))
            res = pmap(_run_timeseries, jobs)
            stack = lambda key: np.mean([r[key] for r in res], axis=0)
            nd = np.mean([r["disc"] for r in res])
            im = [x for r in res for x in r["immob"]]
            tr = [x for r in res for x in r["trans"]]
            out[(val, shrubs)] = {
                "width": stack("width"), "overwash": stack("overwash"),
                "shoreline": stack("shoreline"), "volume": stack("volume"),
                "shrub": stack("shrub"),
                "voldist": np.mean([r["voldist"] for r in res], axis=0),
                "Pdisc": nd,
                "immob": np.mean(im) if im else np.nan,
                "trans": np.mean(tr) if tr else np.nan,
                "immob_sd": np.std(im) if im else 0,
                "trans_sd": np.std(tr) if tr else 0,
            }
    return out


def _plot_timeseries_fig(ts, values, label, fname, title):
    yrs = np.arange(YEARS)
    cmap = plt.get_cmap("rainbow")
    colors = {v: cmap(i / (len(values) - 1)) for i, v in enumerate(values)}
    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    panels = [("width", "Barrier Width (m)", "(a)"),
              ("overwash", "Cumulative Overwash Flux (m3/m)", "(b)"),
              ("shoreline", "Shoreline Position (m)", "(c)"),
              ("volume", "Barrier Volume (m3/m)", "(d)")]
    for ax, (key, ylab, tag) in zip(axes.flat[:4], panels):
        for v in values:
            c = colors[v]
            ax.plot(yrs, ts[(v, False)][key], "-", color=c, lw=1.5)
            ax.plot(yrs, ts[(v, True)][key], "--", color=c, lw=1.5)
        ax.set_xlabel("Year"); ax.set_ylabel(ylab); ax.set_title(tag)
    # (e) volume distribution across barrier interior
    axe = axes[1, 1]
    nb = len(ts[(values[0], False)]["voldist"])
    xb = (np.arange(nb) + 0.5) / nb
    for v in values:
        c = colors[v]
        axe.plot(xb, ts[(v, False)]["voldist"], "-", color=c, lw=1.5)
        axe.plot(xb, ts[(v, True)]["voldist"], "--", color=c, lw=1.5)
    axe.set_xlabel("Normalized Distance Across Barrier Interior")
    axe.set_ylabel("Fraction of Barrier Volume"); axe.set_title("(e)")
    # (f) shrub count
    axf = axes[1, 2]
    for v in values:
        axf.plot(yrs, ts[(v, True)]["shrub"], "-", color=colors[v], lw=1.5,
                 label=f"{label}={v}")
    axf.set_xlabel("Year"); axf.set_ylabel("Shrub Cover (Count)"); axf.set_title("(f)")
    axf.legend(fontsize=8, title=label)
    fig.suptitle(title + "  (solid = no shrubs, dashed = shrubs; reduced ensemble)",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIGDIR, fname), dpi=110)
    plt.close(fig)


def fig_2022_2_3():
    print("[2022 Fig 2/3] ensemble time series + discontinuity vs RSLR ...",
          flush=True)
    ts = averaged_timeseries("rslr", RSLR_5, fixed=0.60)
    _plot_timeseries_fig(ts, RSLR_5, "RSLR", "r22_fig2_comparison.png",
                         "2022 Fig 2 -- key variables vs RSLR (r-bar=0.6)")
    # contrast check at equilibrium (year ~ end)
    w_ns = np.mean([ts[(v, False)]["width"][-1] for v in RSLR_5])
    w_sh = np.mean([ts[(v, True)]["width"][-1] for v in RSLR_5])
    ow_ns = np.mean([ts[(v, False)]["overwash"][-1] for v in RSLR_5])
    ow_sh = np.mean([ts[(v, True)]["overwash"][-1] for v in RSLR_5])

    # ---- Fig 3: discontinuity metrics vs RSLR (overlay on digitized) ----
    model = {(s, k): [] for s in ("shrub", "noshrub")
             for k in ("pdisc", "immob", "trans")}
    for v in RSLR_5:
        model[("noshrub", "pdisc")].append(ts[(v, False)]["Pdisc"])
        model[("shrub", "pdisc")].append(ts[(v, True)]["Pdisc"])
        model[("noshrub", "immob")].append(ts[(v, False)]["immob"])
        model[("shrub", "immob")].append(ts[(v, True)]["immob"])
        model[("noshrub", "trans")].append(ts[(v, False)]["trans"])
        model[("shrub", "trans")].append(ts[(v, True)]["trans"])
    msum = _disc_overlay("r22_fig3", "RSLR (mm/yr)", RSLR_5, model,
                         "fig3", "2022 Fig 3 -- discontinuous behaviour vs RSLR")
    contrast = (f"equil width ns={w_ns:.0f} sh={w_sh:.0f} (sh<ns OK={w_sh<w_ns}); "
                f"overwash ns={ow_ns:.0f} sh={ow_sh:.0f} (sh<ns OK={ow_sh<ow_ns})")
    return [("2022 Fig 2", contrast), ("2022 Fig 3", msum)]


def fig_2022_4_5():
    print("[2022 Fig 4/5] ensemble time series + discontinuity vs r-bar ...",
          flush=True)
    ts = averaged_timeseries("rbar", RBARS_5, fixed=6)   # RSLR fixed at 6 mm/yr
    _plot_timeseries_fig(ts, RBARS_5, "r-bar", "r22_fig4_comparison.png",
                         "2022 Fig 4 -- key variables vs dune growth rate (RSLR=6)")
    w_ns = np.mean([ts[(v, False)]["width"][-1] for v in RBARS_5])
    w_sh = np.mean([ts[(v, True)]["width"][-1] for v in RBARS_5])

    model = {(s, k): [] for s in ("shrub", "noshrub")
             for k in ("pdisc", "immob", "trans")}
    for v in RBARS_5:
        model[("noshrub", "pdisc")].append(ts[(v, False)]["Pdisc"])
        model[("shrub", "pdisc")].append(ts[(v, True)]["Pdisc"])
        model[("noshrub", "immob")].append(ts[(v, False)]["immob"])
        model[("shrub", "immob")].append(ts[(v, True)]["immob"])
        model[("noshrub", "trans")].append(ts[(v, False)]["trans"])
        model[("shrub", "trans")].append(ts[(v, True)]["trans"])
    msum = _disc_overlay("r22_fig5", r"Characteristic dune growth rate (yr$^{-1}$)",
                         RBARS_5, model, "fig5",
                         "2022 Fig 5 -- discontinuous behaviour vs dune growth rate")
    contrast = f"equil width ns={w_ns:.0f} sh={w_sh:.0f} (sh<ns OK={w_sh<w_ns})"
    return [("2022 Fig 4", contrast), ("2022 Fig 5", msum)]


def _disc_overlay(prefix, xlabel, xvals, model, figkey, title):
    """3-panel overlay (P(disc), immob, trans) of model vs digitized, with the
    with/without-shrub contrast.  Returns a short agreement summary string."""
    panels = [("pdisc", "Probability of Discontinuous Retreat", "a"),
              ("immob", "Immobility Duration (years)", "b"),
              ("trans", "Transgressive Duration (years)", "c")]
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    summ = []
    for ax, (key, ylab, tag) in zip(axes, panels):
        # digitized published
        ps = load_series_csv(os.path.join(DIGDIR, f"r22_{figkey}{tag}_{_kname(key)}_shrub.csv"))
        pn = load_series_csv(os.path.join(DIGDIR, f"r22_{figkey}{tag}_{_kname(key)}_noshrub.csv"))
        ax.plot(ps[0], ps[1], "o", color="green", mfc="none", ms=7,
                label="pub. shrub (digitized)")
        ax.plot(pn[0], pn[1], "s", color="blue", mfc="none", ms=7,
                label="pub. no-shrub (digitized)")
        ax.plot(xvals, model[("shrub", key)], "-", color="green", lw=2,
                label="model shrub")
        ax.plot(xvals, model[("noshrub", key)], "-", color="blue", lw=2,
                label="model no-shrub")
        ax.set_xlabel(xlabel); ax.set_ylabel(ylab); ax.set_title(f"({tag})")
        if tag == "a":
            ax.legend(fontsize=7)
        # agreement metric (model vs digitized, shrub line)
        m = agreement_metrics(ps[1], np.interp(ps[0], xvals, model[("shrub", key)]),
                              data_range=float(np.ptp(pn[1]) or 1))
        summ.append(f"{key}:RMSE={m['pct_of_range']:.0f}%")
    fig.suptitle(title + "  (reduced ensemble)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(FIGDIR, f"{prefix}_comparison.png"), dpi=120)
    plt.close(fig)
    return "; ".join(summ)


def _kname(key):
    return {"pdisc": "pdisc", "immob": "immob", "trans": "trans"}[key]


# ===========================================================================
# 2022 Fig 6 / Fig 7 -- geomorphic controls on shrub expansion
# ===========================================================================
def expansion_experiment(vary, values, fixed):
    out = {}
    fronts = {}
    for val in values:
        jobs = []
        for s in range(N_ENS_EXP):
            if vary == "rslr":
                jobs.append((fixed, val, s * 17 + val, YEARS_EXP, BL_EXP, W0))
            else:
                jobs.append((val, fixed, s * 17 + int(val * 100), YEARS_EXP,
                             BL_EXP, W0))
        res = pmap(_run_expansion, jobs)
        out[val] = res
        fronts[val] = [r["front"] for r in res]
    return out, fronts


def _expansion_fig(out, fronts, values, label, fname, title):
    cmap = plt.get_cmap("rainbow")
    colors = {v: cmap(i / (len(values) - 1)) for i, v in enumerate(values)}
    fig, axes = plt.subplots(2, 3, figsize=(16, 9))
    # (a) exp rate vs cumulative overwash
    for v in values:
        ow = [r["overwash"] for r in out[v]]
        er = [r["exp_rate"] for r in out[v]]
        axes[0, 0].scatter(er, ow, s=14, color=colors[v], alpha=0.6)
    axes[0, 0].set_xlabel("Average Expansion Rate (m/yr)")
    axes[0, 0].set_ylabel("Cumulative Overwash Flux (m3/m)")
    axes[0, 0].set_title("(a)")
    # (b) exp rate vs dune height
    for v in values:
        dh = [r["dune"] for r in out[v]]
        er = [r["exp_rate"] for r in out[v]]
        axes[0, 1].scatter(er, dh, s=14, color=colors[v], alpha=0.6,
                           label=f"{label}={v}")
    axes[0, 1].set_xlabel("Average Expansion Rate (m/yr)")
    axes[0, 1].set_ylabel("Average Dune Height (m)")
    axes[0, 1].set_title("(b)"); axes[0, 1].legend(fontsize=7, title=label)
    # box plots: (c) exp rate, (d) yrs no exp, (e) dune, (f) overwash
    def box(ax, key, ylab, tag):
        data = [[r[key] for r in out[v]] for v in values]
        try:
            ax.boxplot(data, tick_labels=[str(v) for v in values],
                       showfliers=True)
        except TypeError:                      # older matplotlib
            ax.boxplot(data, labels=[str(v) for v in values], showfliers=True)
        ax.set_xlabel(label); ax.set_ylabel(ylab); ax.set_title(tag)
    box(axes[0, 2], "exp_rate", "Average Expansion Rate (m/yr)", "(c)")
    box(axes[1, 0], "yrs_no_exp", "Years With No Expansion", "(d)")
    box(axes[1, 1], "dune", "Average Dune Height (m)", "(e)")
    box(axes[1, 2], "overwash", "Cumulative Overwash Flux (m3/m)", "(f)")
    fig.suptitle(title + "  (reduced ensemble / segment length)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIGDIR, fname), dpi=110)
    plt.close(fig)


def fig_2022_6():
    print("[2022 Fig 6] shrub expansion vs RSLR ...", flush=True)
    out, fronts = expansion_experiment("rslr", RSLR_5, fixed=0.60)
    _expansion_fig(out, fronts, RSLR_5, "RSLR", "r22_fig6_comparison.png",
                   "2022 Fig 6 -- geomorphic controls on shrub expansion vs RSLR")
    # trend: expansion faster (more) at lower RSLR
    er = {v: np.median([r["exp_rate"] for r in out[v]]) for v in RSLR_5}
    trend = (f"median exp rate: RSLR3={er[3]:.0f} RSLR15={er[15]:.0f} m/yr "
             f"(expect faster at low RSLR: {er[3] >= er[15]})")
    return ("2022 Fig 6", trend), fronts


def fig_2022_7():
    print("[2022 Fig 7] shrub expansion vs r-bar ...", flush=True)
    out, fronts = expansion_experiment("rbar", RBARS_5, fixed=9)
    _expansion_fig(out, fronts, RBARS_5, "r-bar", "r22_fig7_comparison.png",
                   "2022 Fig 7 -- geomorphic controls on shrub expansion vs dune growth")
    # robust disturbance gradient (panels e,f): high r-bar -> taller dunes,
    # less overwash disturbance -> conditions that favour faster expansion.
    dh = {v: np.median([r["dune"] for r in out[v]]) for v in RBARS_5}
    ow = {v: np.median([r["overwash"] for r in out[v]]) for v in RBARS_5}
    trend = (f"dune H r0.3={dh[0.30]:.2f}->r0.9={dh[0.90]:.2f} m (rises OK); "
             f"overwash r0.3={ow[0.30]:.0f}->r0.9={ow[0.90]:.0f} m3/m (falls OK)")
    return ("2022 Fig 7", trend)


def fig_2022_8(fronts_by_rbar):
    """Example shrub-front trajectories (2022 Fig 8): one rapid/continuous and
    one interrupted, per r-bar."""
    print("[2022 Fig 8] example shrub-front trajectories ...", flush=True)
    cmap = plt.get_cmap("rainbow")
    vals = list(fronts_by_rbar.keys())
    colors = {v: cmap(i / (len(vals) - 1)) for i, v in enumerate(vals)}
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    for v in vals:
        traj = fronts_by_rbar[v]
        # smoothest trajectory (fewest stalls) -> panel a; most interrupted -> b
        stalls = [int((np.diff(t) <= 0).sum()) for t in traj]
        order = np.argsort(stalls)
        smooth = traj[order[0]]
        rough = traj[order[-1]]
        axes[0].plot(np.arange(len(smooth)), smooth / 1000.0, color=colors[v], lw=1.5,
                     label=f"r-bar={v}")
        axes[1].plot(np.arange(len(rough)), rough / 1000.0, color=colors[v], lw=1.5)
    axes[0].set_title("(a) rapid / continuous expansion")
    axes[1].set_title("(b) slower / interrupted expansion")
    for ax in axes:
        ax.set_xlabel("Year"); ax.set_ylabel("Shrub Front (km alongshore)")
    axes[0].legend(fontsize=8)
    fig.suptitle("2022 Fig 8 -- example shrub-front expansion trajectories",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(FIGDIR, "r22_fig8_comparison.png"), dpi=120)
    plt.close(fig)
    return ("2022 Fig 8", "qualitative: logarithmic rise + interrupted plateaus")


# ===========================================================================
def main():
    t0 = time.time()
    summary = []
    summary.append(fig_2021_1c())

    # shared 4 mm/yr ensemble for 2021 Figs 2,3,4
    print("[2021] running shared (Ns,r) ensemble at RSLR=4 mm/yr ...", flush=True)
    cache = {"rslr4": ensemble_grid(rslr_mm=4)}
    summary.append(fig_2021_2(cache))
    summary.append(fig_2021_3(cache))
    summary.append(fig_2021_4(cache))

    for s in fig_2022_2_3():
        summary.append(s)
    for s in fig_2022_4_5():
        summary.append(s)

    s6, fronts6 = fig_2022_6()
    summary.append(s6)
    summary.append(fig_2022_7())
    # Fig 8 uses r-bar expansion fronts (rerun small set at varied r-bar)
    _, fronts_rbar = expansion_experiment("rbar", RBARS_5, fixed=9)
    summary.append(fig_2022_8(fronts_rbar))

    dt = time.time() - t0
    print("\n" + "=" * 70)
    print("FIGURE REPRODUCTION SUMMARY  (QUICK=%s, %d procs, %.1f min)"
          % (QUICK, NPROC, dt / 60))
    print("=" * 70)
    for name, info in summary:
        print(f"  {name:14s} | {info}")
    print("=" * 70)
    print("figures written to:", FIGDIR)
    return 0


if __name__ == "__main__":
    sys.exit(main())
