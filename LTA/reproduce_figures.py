"""
Reproduce the model-generated figures of Lorenzo-Trueba & Ashton (2014) and
compare against data digitized from the paper.

Run from inside LTA/:
    ../.venv/bin/python reproduce_figures.py

Outputs LTA/figures/<fig>_comparison.png and prints an agreement table.
"""
import sys
import os
import dataclasses

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics, model_on_published_x

from model import (Params, run, diagnostics, dynamic_equilibrium, classify,
                   regime_map, initial_state, MODES, MODE_CODE,
                   avg_sediment_exchange, drowning_time)

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, "figures")
DIGDIR = os.path.join(HERE, "digitized")
os.makedirs(FIGDIR, exist_ok=True)

# Table 3 parameter sets ----------------------------------------------------
P_DYN = Params(K=10000, Qow_max=40, Vd_max=300, alpha_e=0.02, beta=0.001,
               We=300, He=2, DT=10, zdot=0.002)               # Fig 5a / 6
P_HGT = Params(K=10000, Qow_max=5, Vd_max=100, alpha_e=0.02, beta=0.001,
               We=300, He=1, DT=10, zdot=0.007)               # Fig 5b / 7
# Fig 5c / 8 width drowning.  Table 3 lists He=2 for this row, but the published
# H panel of Fig 8 (and Fig 5c) starts at H=1 and the ~90-yr width-drowning time
# only reproduces with He=1 (He=2 gives ~130 yr and H starting at 2); we take
# He=1 -- consistent with the neighbouring Fig 7 row -- as a Table 3 typo.
P_WID = Params(K=1000, Qow_max=80, Vd_max=100, alpha_e=0.02, beta=0.001,
               We=300, He=1, DT=10, zdot=0.007)               # Fig 5c / 8
P_PER = Params(K=10000, Qow_max=100, Vd_max=100, alpha_e=0.015, beta=0.001,
               We=300, He=2, DT=10, zdot=0.003)               # Fig 5d / 9

# regime-diagram base (Fig 10/11/12): Vd_max=100, the rest from Table 3 row 10
P_REGIME = Params(Vd_max=100, alpha_e=0.02, beta=0.001, We=300, He=2,
                  DT=10, zdot=0.002)

# Fig 14 bases (Table 3 rows 14a/14b): K fixed, Qow_max varies
P_F14A = Params(K=2000, Vd_max=100, alpha_e=0.02, beta=0.001, We=300, He=2,
                DT=10, zdot=0.002)                            # vary zdot
P_F14B = Params(K=4000, Vd_max=100, alpha_e=0.02, beta=0.001, We=300, He=2,
                DT=10, zdot=0.002)                            # vary beta

# Fig 15 base (Table 3 row 15): drowning time vs Qow_max for several K
P_F15 = Params(Vd_max=200, alpha_e=0.015, beta=0.001, We=300, He=1,
               DT=15, zdot=0.003)

RESULTS = []   # (figure, variable, metrics dict)


def _safe_load(name):
    path = os.path.join(DIGDIR, name)
    return load_series_csv(path)


# ---------------------------------------------------------------------------
# Figure 6 : dynamic-equilibrium time series
# ---------------------------------------------------------------------------
def figure6():
    t, Y, d = run(P_DYN, t_max=1000, dt=0.02, stop_on_drowning=False)
    de = dynamic_equilibrium(P_DYN)

    panels = [
        ("fig6_xs.csv",   d["t"], d["xS"],     "xs (m)",          "fig6_xs"),
        ("fig6_xsdot.csv", d["t"], d["xS_dot"], "xs_dot (m/yr)",  "fig6_xsdot"),
        ("fig6_width.csv", d["t"], d["W"],      "W (m)",           "fig6_width"),
        ("fig6_alpha.csv", d["t"], d["alpha"],  "alpha (-)",       "fig6_alpha"),
        ("fig6_qow.csv",   d["t"], d["QOW"],    "QOW (m2/yr)",     "fig6_qow"),
        ("fig6_qsf.csv",   d["t"], d["QSF"],    "QSF (m2/yr)",     "fig6_qsf"),
    ]
    for csv, mx, my, ylabel, tag in panels:
        try:
            px, py = _safe_load(csv)
        except Exception as e:
            print(f"  [skip {csv}: {e}]")
            continue
        m = overlay_comparison(os.path.join(FIGDIR, f"{tag}_comparison.png"),
                               px, py, (mx, my),
                               title=f"Fig 6 dynamic equilibrium: {ylabel}",
                               xlabel="time (yr)", ylabel=ylabel)
        RESULTS.append((f"Fig6 {ylabel}", m))
    # print analytic dyn-eq for the record
    print("  Fig6 analytic dyn-eq:",
          {k: round(float(v), 4) for k, v in de.items()})


# ---------------------------------------------------------------------------
# Figures 7 & 8 : drowning time series (monotone) -- generic 6-panel builder
# ---------------------------------------------------------------------------
def _drowning_timeseries(fig_tag, title, p, tmax, dt, panel_specs):
    """Run one drowning case and build a 6-panel comparison figure.

    panel_specs: list of (csv, diag_key, ylabel).  A combined figure plus
    per-panel metrics are produced.  Returns nothing; appends to RESULTS.
    """
    t, Y, d = run(p, t_max=tmax, dt=dt, stop_on_drowning=True)
    de = dynamic_equilibrium(p)
    fig, axs = plt.subplots(3, 2, figsize=(11, 11))
    for ax, (csv, key, ylabel) in zip(axs.ravel(), panel_specs):
        mx, my = d["t"], d[key]
        ax.plot(mx, my, "-", color="C0", lw=2, label="this model")
        try:
            px, py = _safe_load(csv)
            ax.plot(px, py, "o", color="C3", mfc="none", mew=1.4, ms=5,
                    label="published (digitized)")
            m_on_p = model_on_published_x(px, mx, my)
            met = agreement_metrics(py, m_on_p)
            RESULTS.append((f"{fig_tag} {ylabel}", met))
            ax.text(0.03, 0.04,
                    f"RMSE={met['rmse']:.3g} ({met['pct_of_range']:.1f}% range)",
                    transform=ax.transAxes, fontsize=8, va="bottom",
                    bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
        except Exception as e:
            print(f"  [skip {csv}: {e}]")
        ax.set_xlabel("time (yr)")
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=8)
    fig.suptitle(title, fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(os.path.join(FIGDIR, f"{fig_tag}_comparison.png"), dpi=140)
    plt.close(fig)
    print(f"  {fig_tag}: drowns at t={t[-1]:.0f} yr  "
          f"(Hend={d['H'][-1]:.3f}, Wend={d['W'][-1]:.1f})")


def figure7():
    """Height-drowning time series (6 panels): xs, H, W, alpha, QOW, QSF."""
    specs = [
        ("fig7_xs.csv",    "xS",    "xs (m)"),
        ("fig7_H.csv",     "H",     "H (m)"),
        ("fig7_W.csv",     "W",     "W (m)"),
        ("fig7_alpha.csv", "alpha", "alpha (-)"),
        ("fig7_qow.csv",   "QOW",   "QOW (m2/yr)"),
        ("fig7_qsf.csv",   "QSF",   "QSF (m2/yr)"),
    ]
    _drowning_timeseries("fig7", "Figure 7: height drowning (model vs paper)",
                         P_HGT, tmax=400, dt=0.02, panel_specs=specs)


def figure8():
    """Width-drowning time series (6 panels): xs, H, W, alpha, QOW, QSF."""
    specs = [
        ("fig8_xs.csv",    "xS",    "xs (m)"),
        ("fig8_H.csv",     "H",     "H (m)"),
        ("fig8_W.csv",     "W",     "W (m)"),
        ("fig8_alpha.csv", "alpha", "alpha (-)"),
        ("fig8_qow.csv",   "QOW",   "QOW (m2/yr)"),
        ("fig8_qsf.csv",   "QSF",   "QSF (m2/yr)"),
    ]
    _drowning_timeseries("fig8", "Figure 8: width drowning (model vs paper)",
                         P_WID, tmax=200, dt=0.01, panel_specs=specs)


# ---------------------------------------------------------------------------
# Figure 9 : periodic-retreat time series
# ---------------------------------------------------------------------------
def _period(t, w):
    """Dominant period of an oscillating series via successive maxima."""
    dw = np.diff(w)
    s = np.sign(dw)
    s[s == 0] = 1
    turn = np.where(np.diff(s) != 0)[0] + 1
    maxima = [i for i in turn if w[i] > w[i - 1]]
    if len(maxima) < 2:
        return np.nan
    return float(np.mean(np.diff(t[maxima])))


def _envelope(a):
    return float(np.nanmin(a)), float(np.nanmax(a))


def figure9():
    t, Y, d = run(P_PER, t_max=1000, dt=0.01, stop_on_drowning=False)

    # --- existing pointwise overlays for the two panels with point series ---
    panels = [
        ("fig9_width.csv", d["t"], d["W"],   "W (m)",       "fig9_width"),
        ("fig9_qow.csv",   d["t"], d["QOW"], "QOW (m2/yr)", "fig9_qow"),
    ]
    for csv, mx, my, ylabel, tag in panels:
        try:
            px, py = _safe_load(csv)
        except Exception as e:
            print(f"  [skip {csv}: {e}]")
            continue
        m = overlay_comparison(os.path.join(FIGDIR, f"{tag}_comparison.png"),
                               px, py, (mx, my),
                               title=f"Fig 9 periodic retreat: {ylabel}",
                               xlabel="time (yr)", ylabel=ylabel)
        RESULTS.append((f"Fig9 {ylabel}", m))

    # --- full 8-panel summary figure (model) with published envelope bands ---
    # For a periodic signal pointwise RMSE is phase sensitive; the meaningful
    # comparison is the oscillation envelope (min/max) and period, so for the
    # six "extra" panels we overlay the digitized published envelope as a band.
    specs = [
        ("xS",    "xs (m)",      None),
        ("H",     "H (m)",       "fig9_H_env.csv"),
        ("W",     "W (m)",       None),
        ("alpha", "alpha (-)",   "fig9_alpha_env.csv"),
        ("QOW",   "QOW (m2/yr)", None),
        ("QSF",   "QSF (m2/yr)", "fig9_qsf_env.csv"),
        ("DB",    "DB (m)",      "fig9_DB_env.csv"),
        ("qT",    "qt (m2/yr)",  "fig9_qt_env.csv"),
    ]
    fig, axs = plt.subplots(4, 2, figsize=(11, 13))
    for ax, (key, ylabel, env_csv) in zip(axs.ravel(), specs):
        ax.plot(d["t"], d[key], "-", color="C0", lw=1.4, label="this model")
        if env_csv is not None:
            try:
                _, ev = _safe_load(env_csv)
                lo, hi = float(np.min(ev)), float(np.max(ev))
                ax.axhspan(lo, hi, color="C3", alpha=0.15,
                           label="published envelope")
                ax.axhline(lo, color="C3", ls=":", lw=1)
                ax.axhline(hi, color="C3", ls=":", lw=1)
                mlo, mhi = _envelope(d[key])
                RESULTS.append((f"Fig9 {ylabel} env lo",
                                {"n": 1, "rmse": abs(mlo - lo),
                                 "max_abs": abs(mlo - lo),
                                 "pct_of_range": 100 * abs(mlo - lo) / (hi - lo)}))
                RESULTS.append((f"Fig9 {ylabel} env hi",
                                {"n": 1, "rmse": abs(mhi - hi),
                                 "max_abs": abs(mhi - hi),
                                 "pct_of_range": 100 * abs(mhi - hi) / (hi - lo)}))
            except Exception as e:
                print(f"  [skip {env_csv}: {e}]")
        ax.set_xlabel("time (yr)")
        ax.set_ylabel(ylabel)
        ax.legend(fontsize=7)
    fig.suptitle("Figure 9: periodic retreat -- all variables (model) vs "
                 "published envelopes", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(os.path.join(FIGDIR, "fig9_allpanels_comparison.png"), dpi=130)
    plt.close(fig)

    # envelope + period summary line
    px, py = _safe_load("fig9_width.csv")
    print(f"  Fig9 W envelope  model=[{d['W'].min():.0f},{d['W'].max():.0f}] m  "
          f"published~[{py.min():.0f},{py.max():.0f}] m   "
          f"period model={_period(d['t'], d['W']):.0f} yr "
          f"published~{_period(px, py):.0f} yr")
    for key, lbl in [("H", "H"), ("alpha", "alpha"), ("DB", "DB"),
                     ("qT", "qt"), ("QSF", "QSF")]:
        lo, hi = _envelope(d[key])
        print(f"    Fig9 {lbl:5s} model envelope=[{lo:.4g},{hi:.4g}]")


# ---------------------------------------------------------------------------
# Figure 10b : barrier width over time for P1-P4
# ---------------------------------------------------------------------------
def figure10b():
    pts = {
        "P1": dataclasses.replace(P_REGIME, Qow_max=40, K=2000),
        "P2": dataclasses.replace(P_REGIME, Qow_max=40, K=10000),
        "P3": dataclasses.replace(P_REGIME, Qow_max=100, K=10000),
        "P4": dataclasses.replace(P_REGIME, Qow_max=100, K=2000),
    }
    fig, ax = plt.subplots(figsize=(7, 5))
    colors = {"P1": "C0", "P2": "C3", "P3": "C2", "P4": "C1"}
    for nm, p in pts.items():
        t, Y, d = run(p, t_max=1000, dt=0.01, stop_on_drowning=False)
        ax.plot(d["t"], d["W"], "-", color=colors[nm], lw=1.8,
                label=f"{nm} model")
        try:
            px, py = _safe_load(f"fig10b_{nm}.csv")
            ax.plot(px, py, "o", color=colors[nm], mfc="none", mew=1.4, ms=5,
                    label=f"{nm} digitized")
            m_on_p = model_on_published_x(px, d["t"], d["W"])
            m = agreement_metrics(py, m_on_p)
            RESULTS.append((f"Fig10b {nm} W", m))
        except Exception as e:
            print(f"  [skip fig10b_{nm}: {e}]")
    ax.set_xlabel("time (yr)")
    ax.set_ylabel("Barrier width W (m)")
    ax.set_title("Fig 10b: barrier width over time (periodic-retreat points)")
    ax.legend(ncol=3, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig10b_comparison.png"), dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 10a : regime diagram with digitized published boundaries
# ---------------------------------------------------------------------------
# colours roughly matching the paper legend lightness ordering
REGIME_COLORS = ["black", "0.35", "0.6", "0.85", "white"]  # height,width,mixed,dyn,periodic


def _regime_panel(ax, base, K, Q, title, dt=0.1):
    M = regime_map(K, Q, base, t_max=1000, dt=dt)
    cmap = ListedColormap(REGIME_COLORS)
    norm = BoundaryNorm(np.arange(-0.5, len(MODES) + 0.5), cmap.N)
    extent = [Q[0], Q[-1], K[0], K[-1]]
    ax.imshow(M, origin="lower", extent=extent, aspect="auto",
              cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_xlabel("Qow,max (m3/m/yr)")
    ax.set_ylabel("K (m3/m/yr)")
    ax.set_title(title, fontsize=10)
    return M


def figure10a():
    K = np.linspace(100, 10000, 40)
    Q = np.linspace(1, 100, 40)
    fig, ax = plt.subplots(figsize=(7.5, 6))
    M = _regime_panel(ax, P_REGIME, K, Q,
                      "Fig 10a regime diagram (z=2 mm/yr, beta=0.001)", dt=0.15)

    # overlay digitized published boundaries
    try:
        qb, kb = _safe_load("fig10a_widthdrown_boundary.csv")
        ax.plot(qb, kb, "r-", lw=2.2, label="width-drowning top (digitized)")
    except Exception as e:
        print(f"  [skip widthdrown boundary: {e}]")
    try:
        kk, qb2 = _safe_load("fig10a_periodic_boundary.csv")
        ax.plot(qb2, kk, "b--", lw=2.2, label="periodic left edge (digitized)")
    except Exception as e:
        print(f"  [skip periodic boundary: {e}]")

    # mark P1..P4
    for nm, (Qp, Kp) in {"P1": (40, 2000), "P2": (40, 10000),
                         "P3": (100, 10000), "P4": (100, 2000)}.items():
        ax.plot(Qp, Kp, "P", color="orange", ms=9, mec="k")
        ax.annotate(nm, (Qp, Kp), textcoords="offset points",
                    xytext=(6, 6), color="orange", fontweight="bold")

    # legend proxies for the regions
    from matplotlib.patches import Patch
    proxies = [Patch(facecolor=REGIME_COLORS[MODE_CODE[m]], edgecolor="k",
                     label=m.replace("_", " ")) for m in MODES]
    leg1 = ax.legend(handles=proxies, loc="upper left", fontsize=7,
                     framealpha=0.9, title="model regions")
    ax.add_artist(leg1)
    ax.legend(loc="lower right", fontsize=8)
    ax.set_xlim(Q[0], Q[-1])
    ax.set_ylim(K[0], K[-1])
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig10a_comparison.png"), dpi=150)
    plt.close(fig)

    # quantitative: does the model's width-drowning top match the digitized one?
    try:
        qb, kb = _safe_load("fig10a_widthdrown_boundary.csv")
        model_top = _width_drown_top(M, K, Q)
        m_on_p = np.interp(qb, Q, model_top)
        met = agreement_metrics(kb, m_on_p, data_range=float(np.ptp(kb)))
        RESULTS.append(("Fig10a width-drown boundary K(Q)", met))
    except Exception as e:
        print(f"  [boundary metric skipped: {e}]")


def _width_drown_top(M, K, Q):
    """For each Q column, return K at the top of the contiguous width-drowning
    band (code 1) starting from K=0."""
    wcode = MODE_CODE["width_drowning"]
    top = np.zeros(len(Q))
    for j in range(len(Q)):
        col = M[:, j]
        k_top = 0.0
        for i in range(len(K)):
            if col[i] == wcode:
                k_top = K[i]
            else:
                # stop at first non-width row above the band
                if k_top > 0:
                    break
        top[j] = k_top
    return top


# ---------------------------------------------------------------------------
# Figure 5 : barrier profile snapshots for the four modes
# ---------------------------------------------------------------------------
def _profile_points(p, t, Y, idx):
    """Return (x, z) polyline of the barrier profile at sample index idx.

    Profile (sea-ward -> land-ward): shoreface toe, shoreline, barrier crest
    (back-barrier seaward edge), back-barrier face foot.
    """
    xT, xS, xB, H = Y[:, idx]
    Z = p.DT + p.zdot * t[idx]
    # points: toe (xT, Z-DT), shoreline (xS, Z), crest seaward (xS, Z+H),
    # crest landward (xB, Z+H), back-barrier foot (xB, Z+H-(H+DB)=Z-DB)
    DB = Z - p.beta * xB
    x = [xT, xS, xS, xB, xB]
    z = [Z - p.DT, Z, Z + H, Z + H, Z - DB]
    return np.array(x), np.array(z)


def figure5():
    cases = [("a dynamic equilibrium", P_DYN, 3000, 1000),
             ("b height drowning", P_HGT, 900, 1000),
             ("c width drowning", P_WID, 2000, 1000),
             ("d periodic retreat", P_PER, 2500, 1000)]
    fig, axs = plt.subplots(2, 2, figsize=(11, 7))
    for ax, (label, p, xmax, tmax) in zip(axs.ravel(), cases):
        t, Y, d = run(p, t_max=tmax, dt=0.05, stop_on_drowning=True)
        n = Y.shape[1]
        # snapshots at ~8 evenly spaced times
        idxs = np.linspace(0, n - 1, 8).astype(int)
        for k, ii in enumerate(idxs):
            x, z = _profile_points(p, t, Y, ii)
            ax.plot(x, z, "-" if k == 0 or k == len(idxs) - 1 else "--",
                    color="k", lw=1.0 if k else 1.6, alpha=0.4 + 0.6 * k / len(idxs))
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 16)
        ax.set_xlabel("Distance (m)")
        ax.set_ylabel("Elevation (m)")
        ax.set_title(f"Fig 5{label}", fontsize=10)
    fig.suptitle("Figure 5: profile evolution (model)", fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig5_profiles_comparison.png"), dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 11 : regime diagrams for several SLR rates
# ---------------------------------------------------------------------------
def figure11():
    # SLR rates exactly as in the paper's Figure 11 panels: 1,2,3,4,5,8 mm/yr.
    zlist = [0.001, 0.002, 0.003, 0.004, 0.005, 0.008]
    K = np.linspace(100, 10000, 28)
    Q = np.linspace(1, 100, 28)
    fig, axs = plt.subplots(2, 3, figsize=(13, 8))
    for ax, z in zip(axs.ravel(), zlist):
        base = dataclasses.replace(P_REGIME, zdot=z)
        _regime_panel(ax, base, K, Q, f"z = {z*1000:.0f} mm/yr", dt=0.2)
    from matplotlib.patches import Patch
    proxies = [Patch(facecolor=REGIME_COLORS[MODE_CODE[m]], edgecolor="k",
                     label=m.replace("_", " ")) for m in MODES]
    fig.legend(handles=proxies, loc="lower center", ncol=5, fontsize=8)
    fig.suptitle("Figure 11: regime diagrams vs SLR rate (beta=0.001)")
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    fig.savefig(os.path.join(FIGDIR, "fig11_comparison.png"), dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 12 : regime diagrams for several back-barrier slopes
# ---------------------------------------------------------------------------
def figure12():
    # back-barrier slopes exactly as in the paper's Figure 12 panels.
    betalist = [0.005, 0.003, 0.001, 0.0005, 0.0002, 0.00001]
    K = np.linspace(100, 10000, 28)
    Q = np.linspace(1, 100, 28)
    fig, axs = plt.subplots(2, 3, figsize=(13, 8))
    for ax, b in zip(axs.ravel(), betalist):
        base = dataclasses.replace(P_REGIME, beta=b, zdot=0.002)
        _regime_panel(ax, base, K, Q, f"beta = {b:g}", dt=0.2)
    from matplotlib.patches import Patch
    proxies = [Patch(facecolor=REGIME_COLORS[MODE_CODE[m]], edgecolor="k",
                     label=m.replace("_", " ")) for m in MODES]
    fig.legend(handles=proxies, loc="lower center", ncol=5, fontsize=8)
    fig.suptitle("Figure 12: regime diagrams vs back-barrier slope (z=2 mm/yr)")
    fig.tight_layout(rect=[0, 0.04, 1, 1])
    fig.savefig(os.path.join(FIGDIR, "fig12_comparison.png"), dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 14 : average barrier-shelf sediment exchange vs Qow_max
# ---------------------------------------------------------------------------
def _sediment_curve(base, vary_key, vary_val, Q_vals, dt=0.05):
    """q_bar_T as a function of Qow_max for a fixed (zdot or beta)."""
    out = np.empty(len(Q_vals))
    for i, Q in enumerate(Q_vals):
        kw = {"Qow_max": float(Q), vary_key: vary_val}
        p = dataclasses.replace(base, **kw)
        out[i] = avg_sediment_exchange(p, t_max=1000, dt=dt)
    return out


def figure14():
    Q = np.linspace(1, 100, 50)
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))

    # --- (a) three SLR rates, K = 2000 ---
    a_cases = [(0.004, "z4", "z=4 mm/yr", "C0"),
               (0.005, "z5", "z=5 mm/yr", "C1"),
               (0.008, "z8", "z=8 mm/yr", "C2")]
    ax = axs[0]
    for z, tag, lab, col in a_cases:
        mc = _sediment_curve(P_F14A, "zdot", z, Q)
        ax.plot(Q, mc, "-", color=col, lw=2, label=f"{lab} (model)")
        try:
            px, py = _safe_load(f"fig14a_{tag}.csv")
            ax.plot(px, py, "o", color=col, mfc="none", mew=1.3, ms=5,
                    label=f"{lab} (digitized)")
            m_on_p = model_on_published_x(px, Q, mc)
            met = agreement_metrics(py, m_on_p)
            RESULTS.append((f"Fig14a {lab}", met))
        except Exception as e:
            print(f"  [skip fig14a_{tag}: {e}]")
    ax.set_xlabel("Qow,max (m3/m/yr)")
    ax.set_ylabel("avg sediment exchange  qt (m3/m/yr)")
    ax.set_title("Fig 14a: K=2000, beta=0.001 (vary SLR rate)", fontsize=10)
    ax.axhline(0, color="k", lw=0.6)
    ax.legend(fontsize=7)

    # --- (b) three back-barrier slopes, K = 4000 ---
    b_cases = [(0.001, "b1e-3", "beta=0.001", "C0"),
               (0.0005, "b5e-4", "beta=0.0005", "C1"),
               (0.00001, "b1e-5", "beta=0.00001", "C2")]
    ax = axs[1]
    for b, tag, lab, col in b_cases:
        mc = _sediment_curve(P_F14B, "beta", b, Q)
        ax.plot(Q, mc, "-", color=col, lw=2, label=f"{lab} (model)")
        try:
            px, py = _safe_load(f"fig14b_{tag}.csv")
            ax.plot(px, py, "o", color=col, mfc="none", mew=1.3, ms=5,
                    label=f"{lab} (digitized)")
            m_on_p = model_on_published_x(px, Q, mc)
            met = agreement_metrics(py, m_on_p)
            RESULTS.append((f"Fig14b {lab}", met))
        except Exception as e:
            print(f"  [skip fig14b_{tag}: {e}]")
    ax.set_xlabel("Qow,max (m3/m/yr)")
    ax.set_ylabel("avg sediment exchange  qt (m3/m/yr)")
    ax.set_title("Fig 14b: K=4000, z=2 mm/yr (vary back-barrier slope)",
                 fontsize=10)
    ax.axhline(0, color="k", lw=0.6)
    ax.legend(fontsize=7)

    fig.suptitle("Figure 14: average barrier-shelf sediment exchange (eq 30)")
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIGDIR, "fig14_comparison.png"), dpi=140)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 15 : time of drowning vs Qow_max for several K
# ---------------------------------------------------------------------------
def figure15():
    Q = np.linspace(1, 100, 60)
    Kcases = [(10000, "K10000", "C3", "-."),
              (3500,  "K3500",  "C0", "-"),
              (3100,  "K3100",  "C1", "--"),
              (3000,  "K3000",  "C2", ":"),
              (2000,  "K2000",  "C4", (0, (6, 4)))]
    fig, ax = plt.subplots(figsize=(8.5, 6))
    for K, tag, col, ls in Kcases:
        td = np.empty(len(Q))
        for i, q in enumerate(Q):
            p = dataclasses.replace(P_F15, K=float(K), Qow_max=float(q))
            td[i] = drowning_time(p, t_max=2000, dt=0.05)
        ax.plot(Q, td, color=col, lw=2, ls=ls, label=f"K={K} (model)")
        try:
            px, py = _safe_load(f"fig15_{tag}.csv")
            ax.plot(px, py, "o", color=col, mfc="none", mew=1.2, ms=4,
                    label=f"K={K} (digitized)")
            # compare only where both the model drowns and we have a digitized pt
            m_on_p = model_on_published_x(px, Q, td)
            met = agreement_metrics(py, m_on_p, data_range=1000.0)
            RESULTS.append((f"Fig15 K={K}", met))
        except Exception as e:
            print(f"  [skip fig15_{tag}: {e}]")
    ax.set_xlabel("Qow,max (m3/m/yr)")
    ax.set_ylabel("drowning time (yr)")
    ax.set_ylim(0, 1050)
    ax.set_xlim(0, 100)
    ax.set_title("Figure 15: time of drowning vs Qow,max (several K)")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig15_comparison.png"), dpi=140)
    plt.close(fig)


def main():
    print("Figure 5  (profiles) ...")
    figure5()
    print("Figure 6  (dynamic equilibrium time series) ...")
    figure6()
    print("Figure 7  (height drowning time series) ...")
    figure7()
    print("Figure 8  (width drowning time series) ...")
    figure8()
    print("Figure 9  (periodic retreat time series, 8 panels) ...")
    figure9()
    print("Figure 10b (width over time, P1-P4) ...")
    figure10b()
    print("Figure 10a (regime diagram + boundaries) ...")
    figure10a()
    print("Figure 11 (regime vs SLR rate) ...")
    figure11()
    print("Figure 12 (regime vs back-barrier slope) ...")
    figure12()
    print("Figure 14 (avg sediment exchange vs Qow_max) ...")
    figure14()
    print("Figure 15 (drowning time vs Qow_max for several K) ...")
    figure15()

    print("\n=== Agreement table (RMSE as % of digitized data range) ===")
    print(f"{'figure / variable':40s} {'n':>3s} {'RMSE':>10s} {'max|d|':>10s} {'%range':>8s}")
    for name, m in RESULTS:
        print(f"{name:40s} {m['n']:3d} {m['rmse']:10.4g} "
              f"{m['max_abs']:10.4g} {m['pct_of_range']:8.2f}")
    print("\nWrote figures to", FIGDIR)


if __name__ == "__main__":
    main()
