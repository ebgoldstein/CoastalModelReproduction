"""
Regenerate the published figures of Goldstein & Moore (2016) from our from-scratch
model and overlay them on the digitized published curves/boundaries.

Run from inside 1d_dunes/:
    ../.venv/bin/python reproduce_figures.py

Outputs:  figures/<fig>_comparison.png   (+ a printed agreement table)
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics, model_on_published_x

import model as M

HERE = os.path.dirname(__file__)
FIGDIR = os.path.join(HERE, "figures")
DIGDIR = os.path.join(HERE, "digitized")
os.makedirs(FIGDIR, exist_ok=True)

RESULTS = {}   # figure -> metrics


# ----------------------------------------------------------------------------
# Figure 1 -- storm-erosion curve dD/D vs R/D (optimized + upper/lower envelopes)
# ----------------------------------------------------------------------------
def figure1():
    cases = [("optimized", 8.8, 4.6, "fig1_optimized"),
             ("upper", 6.0, 4.0, "fig1_upper"),
             ("lower", 32.0, 7.0, "fig1_lower")]
    for name, C1, C2, csv in cases:
        xp, yp = load_series_csv(os.path.join(DIGDIR, csv + ".csv"))
        xm = np.linspace(0, 5, 400)
        ym = M.erosion_fraction(xm, C1, C2)
        metrics = overlay_comparison(
            os.path.join(FIGDIR, f"{csv}_comparison.png"),
            xp, yp, model_xy=(xm, ym),
            title=f"Fig 1 storm erosion ({name}: C1={C1}, C2={C2})",
            xlabel="R/D", ylabel="ΔD/D",
            data_range=1.0)
        RESULTS[f"Fig1 {name}"] = metrics
        print(f"Fig1 {name:9s}: RMSE={metrics['rmse']:.4f} "
              f"({metrics['pct_of_range']:.2f}% of range, n={metrics['n']})")


# ----------------------------------------------------------------------------
# Figure 3 b-d -- bifurcation diagrams (basic model) at R*=0.1, 0.3, 0.8
# ----------------------------------------------------------------------------
def _bifurcation_panel(Rstar, Smax, prefix, threshold=False):
    Svals = np.linspace(0.05, Smax, 600)
    br = M.bifurcation_branches(Svals, Rstar, coeffs="optimized", threshold=threshold)

    fig, ax = plt.subplots(figsize=(6.5, 5))
    # model branches
    if br["stable"].size:
        ax.plot(br["stable"][:, 0], br["stable"][:, 1], ".", ms=3,
                color="C0", label="this model: stable", zorder=2)
    if br["separatrix"].size:
        ax.plot(br["separatrix"][:, 0], br["separatrix"][:, 1], ".", ms=3,
                color="C1", label="this model: separatrix", zorder=2)

    # digitized published branches (upper stable + separatrix)
    metrics_all = {}
    for tag, lbl, col in [("upper", "published upper (stable)", "C3"),
                          ("unstable", "published separatrix", "C4")]:
        path = os.path.join(DIGDIR, f"{prefix}_{tag}.csv")
        if not os.path.exists(path):
            continue
        Sp, Dp = load_series_csv(path)
        ax.plot(Sp, Dp, "o", ms=5, mfc="none", mew=1.4, color=col, label=lbl, zorder=3)
        # compare to model: pick the matching model branch
        if tag == "upper":
            # upper stable branch = the larger-D* stable points
            ms = br["stable"]
            sel = ms[ms[:, 1] > 0.4]
        else:
            sel = br["separatrix"]
        if sel.size:
            order = np.argsort(sel[:, 0])
            md = np.interp(Sp, sel[order, 0], sel[order, 1],
                           left=np.nan, right=np.nan)
            metrics_all[tag] = agreement_metrics(Dp, md, data_range=1.0)

    ax.set_xlabel("S*"); ax.set_ylabel("D*")
    ax.set_ylim(0, 1); ax.set_xlim(0, Smax)
    mode = "threshold" if threshold else "basic"
    ax.set_title(f"Bifurcation ({mode}), R*={Rstar}")
    ax.legend(fontsize=8, loc="center right")
    # annotate metrics
    txt = []
    for tag, mt in metrics_all.items():
        txt.append(f"{tag}: RMSE={mt['rmse']:.3f} ({mt['pct_of_range']:.1f}%)")
    if txt:
        ax.text(0.02, 0.02, "\n".join(txt), transform=ax.transAxes, fontsize=8,
                va="bottom", bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    fig.tight_layout()
    out = os.path.join(FIGDIR, f"{prefix}_comparison.png")
    fig.savefig(out, dpi=150); plt.close(fig)
    return metrics_all


def figure3_bifurcations():
    for R, Smax, prefix in [(0.1, 20, "fig3b_R0.1"),
                            (0.3, 20, "fig3c_R0.3"),
                            (0.8, 20, "fig3d_R0.8")]:
        m = _bifurcation_panel(R, Smax, prefix)
        for tag, mt in m.items():
            RESULTS[f"Fig3 R*={R} {tag}"] = mt
            print(f"Fig3 R*={R} {tag:9s}: RMSE={mt['rmse']:.4f} "
                  f"({mt['pct_of_range']:.2f}%, n={mt['n']})")


# ----------------------------------------------------------------------------
# Figure 3a -- stability diagram (computed region) + digitized bistable boundary
# ----------------------------------------------------------------------------
def figure3a_stability():
    Svals = np.linspace(0.1, 30, 160)
    Rvals = np.linspace(0.02, 1.0, 100)
    nstates = M.stability_diagram(Svals, Rvals, coeffs="optimized", n_grid=1001)

    fig, ax = plt.subplots(figsize=(7, 5))
    # shade: grey where 1 state, white where 2 (bistable) -- match the paper
    cmap = matplotlib.colors.ListedColormap(["0.62", "white"])
    ax.pcolormesh(Svals, Rvals, (nstates == 2).astype(int),
                  cmap=cmap, shading="auto")

    metrics_all = {}
    for tag, lbl, col in [("left", "published onset (left)", "C3"),
                          ("right", "published fold (right)", "C0")]:
        path = os.path.join(DIGDIR, f"fig3a_bistable_{tag}.csv")
        Sp, Rp = load_series_csv(path)
        ax.plot(Sp, Rp, "o", ms=3, color=col, label=lbl, zorder=3)
        # compute our boundary: for each published R*, find boundary S*
        my_S = _our_boundary_S(Rp, Svals, Rvals, nstates, side=tag)
        metrics_all[tag] = agreement_metrics(Sp, my_S, data_range=float(np.ptp(Sp)))

    ax.set_xlabel("S*"); ax.set_ylabel("R*")
    ax.set_xlim(0, 30); ax.set_ylim(0, 1)
    ax.set_title("Fig 3a stability diagram (grey=1 state, white=bistable)")
    ax.legend(fontsize=8, loc="upper right")
    txt = "\n".join(f"{t}: RMSE={m['rmse']:.3f} S* ({m['pct_of_range']:.1f}%)"
                    for t, m in metrics_all.items())
    ax.text(0.5, 0.02, txt, transform=ax.transAxes, fontsize=8, va="bottom",
            bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig3a_stability_comparison.png"), dpi=150)
    plt.close(fig)
    for t, m in metrics_all.items():
        RESULTS[f"Fig3a boundary {t}"] = m
        print(f"Fig3a {t:5s} boundary: RMSE={m['rmse']:.3f} S* "
              f"({m['pct_of_range']:.2f}% of range, n={m['n']})")


def _our_boundary_S(Rp, Svals, Rvals, nstates, side):
    """Our bistable boundary S* at each requested R* value."""
    out = []
    for R in Rp:
        i = int(np.clip(np.searchsorted(Rvals, R), 0, len(Rvals) - 1))
        row = nstates[i]
        bist = np.where(row == 2)[0]
        if bist.size == 0:
            out.append(np.nan)
        elif side == "left":
            out.append(Svals[bist[0]])
        else:
            out.append(Svals[bist[-1]])
    return np.asarray(out)


# ----------------------------------------------------------------------------
# Figure 6 -- time series at R*=0.2, S*=3 (basic & threshold), many ICs
# ----------------------------------------------------------------------------
def figure6():
    Rstar, Sstar = 0.2, 3.0
    ics = np.linspace(0.001, 1.0, 7)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, thr, title in [(axes[0], False, "Fig 6a basic model"),
                           (axes[1], True, "Fig 6b threshold model")]:
        m = M.DuneModel(Rstar=Rstar, Sstar=Sstar, coeffs="optimized", threshold=thr)
        for D0 in ics:
            t, D = M.time_series(m, D0, n_storms=15, n_sub=80)
            ax.plot(t, D, "-", lw=0.9, color="C0")
        # separatrix line (paper: D*=0.13 for basic)
        for fp, d, s in M.fixed_points(m):
            if not s:
                ax.axhline(fp, ls=":", color="C3", lw=1)
        ax.set_xlim(0, 5); ax.set_ylim(0, 1)
        ax.set_xlabel("t*"); ax.set_title(title)
    axes[0].set_ylabel("D*")
    fig.suptitle(f"Time series, R*={Rstar}, S*={Sstar} (separatrix dotted)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig6_timeseries_comparison.png"), dpi=150)
    plt.close(fig)
    # quantitative check: report basic-model separatrix vs paper (0.13)
    m = M.DuneModel(Rstar=Rstar, Sstar=Sstar, coeffs="optimized")
    sep = [fp for fp, d, s in M.fixed_points(m) if not s and fp > 1e-3][0]
    print(f"Fig6 basic separatrix D*={sep:.3f}  (paper states 0.13)")
    RESULTS["Fig6 separatrix"] = {"model": sep, "paper": 0.13,
                                  "abs_err": abs(sep - 0.13)}


# ----------------------------------------------------------------------------
# Figure 5a -- threshold-model stability diagram (topology check)
# ----------------------------------------------------------------------------
def figure5a_threshold():
    Svals = np.linspace(0.1, 20, 160)
    Rvals = np.linspace(0.02, 1.0, 100)
    nstates = M.stability_diagram(Svals, Rvals, coeffs="optimized",
                                  threshold=True, n_grid=1001)
    fig, ax = plt.subplots(figsize=(6.5, 5))
    cmap = matplotlib.colors.ListedColormap(["0.62", "white"])
    ax.pcolormesh(Svals, Rvals, (nstates == 2).astype(int), cmap=cmap, shading="auto")
    ax.set_xlabel("S*"); ax.set_ylabel("R*")
    ax.set_title("Fig 5a threshold model (grey=single resistant, white=bistable)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig5a_threshold_comparison.png"), dpi=150)
    plt.close(fig)
    # quantitative: fraction bistable should be very large (paper: thin grey sliver)
    frac = float(np.mean(nstates == 2))
    print(f"Fig5a threshold: bistable fraction of S*-R* space = {frac:.2%} "
          f"(paper: almost entire space)")
    RESULTS["Fig5a bistable frac"] = {"frac_bistable": frac}


# ----------------------------------------------------------------------------
# Figure 7 -- threshold time series, R*=0.4, varying S* (bottleneck / ghost)
# ----------------------------------------------------------------------------
def figure7():
    Rstar = 0.4
    Svals = [0.1, 0.3, 0.6, 0.66, 2.0]
    D0 = 0.2
    fig, ax = plt.subplots(figsize=(7, 5))
    for S in Svals:
        m = M.DuneModel(Rstar=Rstar, Sstar=S, coeffs="optimized", threshold=True)
        # x-axis is "# of storms"
        n_storms = 80
        D = D0
        xs = [0]; ys = [D0]
        for k in range(n_storms):
            t, Dseg = M.time_series(m, D, 1, n_sub=40)
            # append sub-storm samples but x in storm units
            frac = np.linspace(k, k + 1, len(Dseg))
            xs.extend(frac); ys.extend(Dseg)
            D = Dseg[-1]
        ax.plot(xs, ys, "-", lw=1.0, label=f"S*={S}")
    ax.set_xlim(0, 40); ax.set_ylim(0, 1)
    ax.set_xlabel("# of storms"); ax.set_ylabel("D*")
    ax.set_title("Fig 7 threshold time series, R*=0.4 (bottleneck near S*≈0.68)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig7_bottleneck_comparison.png"), dpi=150)
    plt.close(fig)
    # bifurcation onset for threshold at R*=0.4 should be ~0.68
    onset = None
    for S in np.linspace(0.5, 1.0, 101):
        m = M.DuneModel(Rstar=Rstar, Sstar=S, coeffs="optimized", threshold=True)
        if M.n_stable_states(m) == 2:
            onset = S; break
    print(f"Fig7 threshold bistability onset at R*=0.4: S*={onset:.3f} (paper ≈ 0.68)")
    RESULTS["Fig7 onset"] = {"model": onset, "paper": 0.68}


# ----------------------------------------------------------------------------
# Figure 2 -- observed vs predicted dune erosion (a,b,c).
# Field-data scatter; the only model element is the 1:1 (perfect prediction)
# line, which we draw analytically.  We do not have the Long et al. testing data,
# so no point-by-point comparison is possible (documented in README).
# ----------------------------------------------------------------------------
def figure2_one_to_one():
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharex=True, sharey=True)
    labels = [("a", "upper envelope (C1=6, C2=4)"),
              ("b", "optimized (C1=8.8, C2=4.6)"),
              ("c", "lower envelope (C1=32, C2=7)")]
    xy = np.linspace(0, 1.5, 50)
    for ax, (pan, lbl) in zip(axes, labels):
        ax.plot(xy, xy, "-", color="C0", lw=2, label="model 1:1 line")
        ax.set_xlim(0, 1.5); ax.set_ylim(0, 1.5)
        ax.set_aspect("equal")
        ax.set_xlabel("observed ΔD/D")
        ax.set_title(f"Fig 2{pan}: {lbl}")
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_ylabel("predicted ΔD/D")
    fig.suptitle("Fig 2 model relationship (1:1 perfect-prediction line; "
                 "field scatter not available)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig2_one_to_one_comparison.png"), dpi=150)
    plt.close(fig)
    print("Fig2: drew 1:1 perfect-prediction line for a/b/c "
          "(field scatter requires unavailable Long et al. data)")
    RESULTS["Fig2 1:1 line"] = {"note": "model relationship = y=x; "
                                "no field data to compare"}


# ----------------------------------------------------------------------------
# Figure 4 -- stability diagrams for the three coefficient sets
# (a) upper envelope, (b) optimized (== Fig 3a), (c) lower envelope.
# ----------------------------------------------------------------------------
def _stability_panel(ax, coeffs, Svals, Rvals, title, dig_prefix):
    floor = (coeffs == "upper")
    nstates = M.stability_diagram(Svals, Rvals, coeffs=coeffs, floor=floor,
                                  n_grid=1001)
    cmap = matplotlib.colors.ListedColormap(["0.62", "white"])
    ax.pcolormesh(Svals, Rvals, (nstates == 2).astype(int), cmap=cmap,
                  shading="auto")
    metrics_all = {}
    for tag, col, lbl in [("left", "C3", "pub. onset"),
                          ("right", "C0", "pub. fold")]:
        path = os.path.join(DIGDIR, f"{dig_prefix}_{tag}.csv")
        if not os.path.exists(path):
            continue
        # digitized stored as (R*, S*)
        Rp, Sp = load_series_csv(path)
        ax.plot(Sp, Rp, "o", ms=2.5, color=col, label=lbl, zorder=3)
        my_S = _our_boundary_S(Rp, Svals, Rvals, nstates, side=tag)
        # only compare where the published boundary is on-panel (S* < ~19.5) and
        # away from the degenerate top/bottom frame rows (R* in [0.05, 0.97])
        good = (Sp < 19.5) & (Rp > 0.05) & (Rp < 0.97)
        if good.sum() >= 3:
            # report RMSE relative to the full S* axis (20) so the near-vertical
            # onset boundary is not penalized by its own tiny S* span
            metrics_all[tag] = agreement_metrics(
                Sp[good], my_S[good], data_range=20.0)
    ax.set_xlim(0, 20); ax.set_ylim(0, 1)
    ax.set_xlabel("S*"); ax.set_title(title)
    return metrics_all


def figure4_stability():
    Svals = np.linspace(0.1, 20, 160)
    Rvals = np.linspace(0.02, 1.0, 100)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), sharey=True)
    cases = [("upper", "Fig 4a upper envelope", "fig4_upper"),
             ("optimized", "Fig 4b optimized", "fig4_optimized"),
             ("lower", "Fig 4c lower envelope", "fig4_lower")]
    for ax, (coeffs, title, prefix) in zip(axes, cases):
        m = _stability_panel(ax, coeffs, Svals, Rvals, title, prefix)
        ax.legend(fontsize=7, loc="upper right")
        for tag, mt in m.items():
            RESULTS[f"Fig4 {coeffs} {tag}"] = mt
            print(f"Fig4 {coeffs:9s} {tag:5s} boundary: RMSE={mt['rmse']:.3f} S* "
                  f"({mt['pct_of_range']:.1f}% of range, n={mt['n']})")
    axes[0].set_ylabel("R*")
    fig.suptitle("Fig 4 stability diagrams (grey=single state, white=bistable)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGDIR, "fig4_stability_comparison.png"), dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------
# Figure 5 b-d -- threshold-model bifurcation diagrams at R*=0.1, 0.3, 0.8.
# Resistant branch pinned at D*=1; separatrix -> R* as S* grows.
# ----------------------------------------------------------------------------
def figure5_bifurcations():
    for R, prefix in [(0.1, "fig5b_R0.1"), (0.3, "fig5c_R0.3"),
                      (0.8, "fig5d_R0.8")]:
        Svals = np.linspace(0.05, 20, 600)
        br = M.bifurcation_branches(Svals, R, coeffs="optimized", threshold=True)
        fig, ax = plt.subplots(figsize=(6.5, 5))
        if br["stable"].size:
            ax.plot(br["stable"][:, 0], br["stable"][:, 1], ".", ms=3,
                    color="C0", label="this model: stable", zorder=2)
        if br["separatrix"].size:
            ax.plot(br["separatrix"][:, 0], br["separatrix"][:, 1], ".", ms=3,
                    color="C1", label="this model: separatrix", zorder=2)
        metrics = {}
        path = os.path.join(DIGDIR, f"{prefix}_separatrix.csv")
        if os.path.exists(path):
            Sp, Dp = load_series_csv(path)
            ax.plot(Sp, Dp, "o", ms=4, mfc="none", mew=1.3, color="C4",
                    label="published separatrix", zorder=3)
            sep = br["separatrix"]
            if sep.size:
                order = np.argsort(sep[:, 0])
                md = np.interp(Sp, sep[order, 0], sep[order, 1],
                               left=np.nan, right=np.nan)
                metrics = agreement_metrics(Dp, md, data_range=1.0)
        ax.set_xlabel("S*"); ax.set_ylabel("D*")
        ax.set_xlim(0, 20); ax.set_ylim(0, 1)
        ax.set_title(f"Fig 5 bifurcation (threshold), R*={R}")
        ax.legend(fontsize=8, loc="center right")
        if metrics:
            ax.text(0.02, 0.02,
                    f"separatrix: RMSE={metrics['rmse']:.3f} "
                    f"({metrics['pct_of_range']:.1f}%)",
                    transform=ax.transAxes, fontsize=8, va="bottom",
                    bbox=dict(boxstyle="round", fc="white", ec="0.7"))
            RESULTS[f"Fig5 R*={R} separatrix"] = metrics
            print(f"Fig5 R*={R} separatrix: RMSE={metrics['rmse']:.4f} "
                  f"({metrics['pct_of_range']:.2f}%, n={metrics['n']})")
        fig.tight_layout()
        fig.savefig(os.path.join(FIGDIR, f"{prefix}_comparison.png"), dpi=150)
        plt.close(fig)


if __name__ == "__main__":
    import time
    t0 = time.time()
    print("=" * 70)
    print("Reproducing Goldstein & Moore (2016) figures")
    print("=" * 70)
    figure1()
    print("-" * 70)
    figure2_one_to_one()
    print("-" * 70)
    figure3_bifurcations()
    print("-" * 70)
    figure3a_stability()
    print("-" * 70)
    figure4_stability()
    print("-" * 70)
    figure6()
    print("-" * 70)
    figure5a_threshold()
    print("-" * 70)
    figure5_bifurcations()
    print("-" * 70)
    figure7()
    print("=" * 70)
    print(f"Figures written to {FIGDIR}  (runtime {time.time()-t0:.1f}s)")
