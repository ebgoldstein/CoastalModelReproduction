"""
Reproduce ALL model-output figures of Lazarus & Armstrong (2015, Geology) and its GSA
Data Repository supplement (item 2015130, Figs DR1-DR7), from the from-scratch
reconstruction in model.py.

Run from inside OverwashModel/:
    ../.venv/bin/python reproduce_figures.py

Scope: only MODEL-OUTPUT figures/panels are reproduced. Flume-experiment photographs and
planforms (Fig 2A-E, Fig 3A-E, DR2, DR3A/C) and Cape Hatteras field data (Fig 1, DR1)
are external data and are out of scope (see the inventory table in README.md).

This model is STOCHASTIC and is expressed in ARBITRARY units (the paper states it was not
tuned to replicate the experiment). The reproduction target is therefore the PATTERN
(quasi-periodic washover lobes) and the DOMINANT ALONGSHORE WAVELENGTH / spectral-peak
behaviour, validated on ENSEMBLES -- not bit-exact heights or spacings.

Outputs (OverwashModel/figures/), each a <fig>_comparison.png with overlay + metrics
where a published curve exists:
  fig2_model_planforms.png            -- Fig 2 F-J  : washover-lobe planform evolution
  fig3_spectrum_comparison.png        -- Fig 3 J    : t=25 spectrum vs digitized published
  fig3_model_spectra_panels.png       -- Fig 3 F-J  : per-time spectra panels
  drI_DR3_model_cwt.png               -- DR3 B/D    : model CWT + transform-variance heatmaps
  drII_DR4_ensemble_spectra.png       -- DR4 A      : ensemble spectra, mean+median, ~100 mm
  drIII_DR4_sensitivity_comparison.png-- DR4 B      : parameter sensitivity vs digitized bars
  drIV_DR5_timing.png                 -- DR5 A-E    : unimodal vs bimodal + incision timing
  drV_DR6_wavelength_vs_height_comparison.png -- DR6 : dominant wl vs barrier height + published
  drVI_DR7_templates.png              -- DR7 A-H    : initial-template exploration
"""
import sys
import os
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, linregress
from scipy.signal import find_peaks

from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics

from model import (OverwashModel, Params, power_spectrum, dominant_wavelength,
                   cwt_matrix)

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figures")
DIG = os.path.join(HERE, "digitized")
os.makedirs(FIGS, exist_ok=True)

TIMES = [5, 10, 15, 20, 25]            # Fig 2/3 F-J time steps
PAPER_DOM_WL = 100.0                    # mm; paper's reported dominant washover wavelength
SCALES = 20.0 * 2.0 ** np.linspace(0, np.log2(280.0 / 20.0), 40)   # Fig 3: 20-280 mm base 2


# ======================================================================================
#  Fig. 2 F-J : numerical-model washover-lobe planform evolution
# ======================================================================================
def figure2_model(seed=2):
    """Back-barrier shoreline (cross-shore position vs alongshore position) at successive
    times, drawn in the published style: the current time step bold, all previous steps as
    fine nested lines (lobes growing and new lobes filling gaps)."""
    P = Params()
    m = OverwashModel(P, seed=seed)
    x = m.alongshore_mm()
    history = {0: m.back_barrier_shoreline().copy()}
    while m.t < max(TIMES):
        m.step()
        history[m.t] = m.back_barrier_shoreline().copy()

    fig, axs = plt.subplots(len(TIMES), 1, figsize=(8.5, 9), sharex=True)
    for ax, t in zip(axs, TIMES):
        for tau in range(1, t):                       # prior steps as fine nested lines
            if tau in history:
                ax.plot(x, history[tau], color="0.6", lw=0.6)
        ax.plot(x, history[t], color="k", lw=1.8)     # current step bold
        ax.fill_between(x, history[t], color="0.85", zorder=0)
        ax.set_ylabel("cross-shore\n(mm)")
        ax.set_ylim(0, max(80, history[max(TIMES)].max() * 1.1))
        ax.text(0.985, 0.78, f"t = {t}", transform=ax.transAxes, ha="right",
                fontsize=12, fontweight="bold")
    axs[0].annotate("", xy=(20, 0.85 * axs[0].get_ylim()[1]),
                    xytext=(20, 0.15 * axs[0].get_ylim()[1]),
                    arrowprops=dict(arrowstyle="->", lw=1.5))
    axs[0].set_title("This model: back-barrier washover-lobe planform evolution\n"
                     "(cf. Lazarus & Armstrong 2015, Fig. 2 F-J)")
    axs[-1].set_xlabel("Alongshore position (mm)")
    fig.tight_layout()
    out = os.path.join(FIGS, "fig2_model_planforms.png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("wrote", out)
    return m


# ======================================================================================
#  Fig. 3 F-J : per-time power-spectra panels + t=25 overlay vs digitized published
# ======================================================================================
def figure3_panels_and_overlay(seed=2, n_ensemble=60):
    # ---- ensemble at t=25 for the robust dominant wavelength
    P = Params()
    specs, dom = [], []
    for s in range(n_ensemble):
        m = OverwashModel(P, seed=s)
        m.run(max(TIMES))
        sc, pw = power_spectrum(m.back_barrier_shoreline(), cell_mm=P.cell_mm, scales_mm=SCALES)
        specs.append(pw); dom.append(dominant_wavelength(sc, pw))
    specs = np.array(specs)
    ens_med = np.median(specs, axis=0)
    ens_mean = np.mean(specs, axis=0)
    our_dom_med = sc[int(np.argmax(ens_med))]
    our_dom_mean = sc[int(np.argmax(ens_mean))]

    # ---- per-time spectra panels (cf. Fig 3 F-J): current bold w/ markers, prior fine
    m = OverwashModel(P, seed=seed)
    hist_spec = {}
    while m.t < max(TIMES):
        m.step()
        sc, pw = power_spectrum(m.back_barrier_shoreline(), cell_mm=P.cell_mm, scales_mm=SCALES)
        hist_spec[m.t] = pw
    fig, axs = plt.subplots(len(TIMES), 1, figsize=(5.2, 10), sharex=True)
    letters = ["F", "G", "H", "I", "J"]
    for ax, t, L in zip(axs, TIMES, letters):
        for tau in [tt for tt in hist_spec if tt < t]:
            ax.loglog(sc, hist_spec[tau], color="0.6", lw=0.6)
        ax.loglog(sc, hist_spec[t], "o-", color="k", ms=4, lw=1.2)
        ax.axvline(PAPER_DOM_WL, color="C3", ls="--", lw=1)
        ax.text(0.04, 0.86, L, transform=ax.transAxes, fontweight="bold")
        ax.text(0.96, 0.10, f"t = {t}", transform=ax.transAxes, ha="right", fontsize=9)
        ax.set_ylabel("power")
    axs[0].set_title("Model power-spectra panels (cf. Fig. 3 F-J)\n"
                     "current bold + markers; prior steps fine; dashed = paper ~100 mm")
    axs[-1].set_xlabel("Alongshore scale (mm)")
    fig.tight_layout()
    out_p = os.path.join(FIGS, "fig3_model_spectra_panels.png")
    fig.savefig(out_p, dpi=140); plt.close(fig)
    print("wrote", out_p)

    # ---- t=25 overlay vs digitized published Fig 3J
    px, py = load_series_csv(os.path.join(DIG, "fig3_model_spectrum_t25.csv"))
    paper_dom = px[int(np.argmax(py))]
    ens_med_n = ens_med / ens_med.max()
    py_n = py / py.max()
    metrics = overlay_comparison(
        os.path.join(FIGS, "fig3_spectrum_comparison.png"),
        px, py_n, model_xy=(sc, ens_med_n),
        title=("Alongshore power spectrum (model, t=25)\n"
               f"dominant wavelength: ours ~{our_dom_med:.0f} mm  vs  paper ~{PAPER_DOM_WL:.0f} mm"),
        xlabel="Alongshore scale (mm)", ylabel="Spectral power (peak-normalised)",
        xlog=True, ylog=True,
        published_label="published (digitized, Fig. 3J)",
        model_label="this model (ensemble-median)")
    print("wrote", os.path.join(FIGS, "fig3_spectrum_comparison.png"))
    print(f"  paper digitized peak wavelength : {paper_dom:.1f} mm (paper reports ~{PAPER_DOM_WL:.0f})")
    print(f"  our ensemble-MEDIAN peak        : {our_dom_med:.1f} mm")
    print(f"  our ensemble-MEAN   peak        : {our_dom_mean:.1f} mm")
    print(f"  our per-trial dominant wl       : median {np.median(dom):.1f}, "
          f"mean {np.mean(dom):.1f} +/- {np.std(dom):.1f} mm")
    print(f"  spectrum-shape RMSE (peak-norm) : {metrics['rmse']:.3g} ({metrics['pct_of_range']:.1f}% of range)")
    return {"our_dom_med": our_dom_med, "our_dom_mean": our_dom_mean,
            "metrics": metrics, "ens_med": ens_med, "ens_mean": ens_mean,
            "scales": sc, "specs": specs}


# ======================================================================================
#  Fig. DR3 B/D : model continuous-wavelet-transform + transform-variance heatmaps
# ======================================================================================
def figureDR3_model_cwt(seed=2):
    """CWT (DR3B) and transform variance (DR3D) of the model's Fig-2J back-barrier
    planform. Mean of the variance over alongshore = the Fig 3J power spectrum."""
    P = Params()
    m = OverwashModel(P, seed=seed); m.run(max(TIMES))
    sh = m.back_barrier_shoreline()
    sc, al, W, V = cwt_matrix(sh, cell_mm=P.cell_mm, scales_mm=SCALES)

    fig, axs = plt.subplots(3, 1, figsize=(7.5, 8.5),
                            gridspec_kw={"height_ratios": [1, 2, 2]})
    axs[0].plot(al, sh - np.polyval(np.polyfit(np.arange(sh.size), sh, 1),
                                    np.arange(sh.size)), "k", lw=1.2)
    axs[0].set_ylabel("detrended\nshoreline (mm)")
    axs[0].set_title("Model back-barrier planform (Fig 2J) and its wavelet transform\n"
                     "(cf. Lazarus & Armstrong 2015, Fig. DR3 B & D)")
    ext = [al.min(), al.max(), sc.min(), sc.max()]
    im1 = axs[1].imshow(W, aspect="auto", origin="lower", extent=ext, cmap="RdBu_r")
    axs[1].set_yscale("log"); axs[1].set_ylabel("wavelet scale (mm)")
    axs[1].text(0.01, 0.9, "DR3B: transform W", transform=axs[1].transAxes, fontsize=9,
                bbox=dict(fc="white", alpha=0.7))
    fig.colorbar(im1, ax=axs[1], label="W")
    im2 = axs[2].imshow(V, aspect="auto", origin="lower", extent=ext, cmap="inferno")
    axs[2].set_yscale("log"); axs[2].set_ylabel("wavelet scale (mm)")
    axs[2].set_xlabel("Alongshore position (mm)")
    axs[2].text(0.01, 0.9, "DR3D: variance W$^2$", transform=axs[2].transAxes, fontsize=9,
                bbox=dict(fc="white", alpha=0.7))
    fig.colorbar(im2, ax=axs[2], label="variance")
    fig.tight_layout()
    out = os.path.join(FIGS, "drI_DR3_model_cwt.png")
    fig.savefig(out, dpi=140); plt.close(fig)

    # cross-check: mean variance over alongshore reproduces the power spectrum
    mean_var = V.mean(axis=1)
    _, pw = power_spectrum(sh, cell_mm=P.cell_mm, scales_mm=SCALES)
    rel = np.max(np.abs(mean_var - pw) / (pw.max()))
    print("wrote", out, f"  (mean-variance == power-spectrum check: max rel diff {rel:.2e})")
    return out


# ======================================================================================
#  Fig. DR4 A : ensemble of t=25 spectra over a parameter grid, with mean + median
#  Fig. DR4 B : normalized-SD parameter sensitivity vs digitized published bars
# ======================================================================================
def figureDR4(n_per_param=18):
    """Sample the DR4 parameter intervals (a subset for tractability -- the paper used
    9600 combinations), plot the ensemble spectra at t=25 with mean (red) and median
    (green), and report the ensemble dominant wavelength (paper: ~100 mm). Also compute
    normalized SD per parameter (DR4B) and overlay the published bar values."""
    base = dict(I=114, J=114, K=0.35, c=0.23, R_mm=20, qwmin=0.0295, a=0.0295, b=0.1)
    grids = {                                   # DR4 caption intervals
        "K":     np.arange(0.0, 0.91, 0.1),
        "c":     np.arange(0.1, 0.41, 0.1),
        "R":     np.arange(10.0, 51.0, 10.0),
        "qwmin": np.arange(0.0, 0.051, 0.01),
        "a":     np.arange(0.01, 0.081, 0.01),
    }
    rng = np.random.default_rng(0)
    all_specs = []
    per_param_specs = {k: [] for k in grids}
    for k, vals in grids.items():
        for v in vals:
            for rep in range(n_per_param):
                kw = dict(base)
                if k == "K": kw["K"] = float(v)
                elif k == "c": kw["c"] = float(v)
                elif k == "R": kw["R_mm"] = float(v)
                elif k == "qwmin": kw["qwmin"] = float(v)
                elif k == "a": kw["a"] = float(v)
                P = Params(**kw)
                m = OverwashModel(P, seed=int(rng.integers(0, 1 << 31)))
                m.run(25)
                _, pw = power_spectrum(m.back_barrier_shoreline(), cell_mm=P.cell_mm,
                                       scales_mm=SCALES)
                all_specs.append(pw)
                per_param_specs[k].append(pw)
    all_specs = np.array(all_specs)
    ens_mean = all_specs.mean(axis=0)
    ens_med = np.median(all_specs, axis=0)
    dom_mean = SCALES[int(np.argmax(ens_mean))]
    dom_med = SCALES[int(np.argmax(ens_med))]

    # ---- DR4A
    fig, ax = plt.subplots(figsize=(6.8, 5.2))
    for pw in all_specs:
        ax.loglog(SCALES, pw, color="0.6", lw=0.3, alpha=0.25)
    ax.loglog(SCALES, ens_mean, "r", lw=2.2, label=f"mean (peak {dom_mean:.0f} mm)")
    ax.loglog(SCALES, ens_med, "g", lw=2.2, label=f"median (peak {dom_med:.0f} mm)")
    ax.axvline(PAPER_DOM_WL, color="k", ls="--", lw=1, label="paper ~100 mm")
    ax.set_xlabel("Alongshore scale (mm)")
    ax.set_ylabel("Spectral power (mean wavelet-transform variance)")
    ax.set_title(f"Ensemble of {len(all_specs)} model spectra at t=25 (cf. Fig. DR4A)\n"
                 f"ensemble-median dominant wavelength ~{dom_med:.0f} mm")
    ax.legend(fontsize=9)
    fig.tight_layout()
    outA = os.path.join(FIGS, "drII_DR4_ensemble_spectra.png")
    fig.savefig(outA, dpi=140); plt.close(fig)
    print("wrote", outA, f"  (ensemble dominant: median {dom_med:.0f} mm, mean {dom_mean:.0f} mm)")

    # ---- DR4B: normalized SD per parameter (variability of the spectra from varying it)
    # measure = mean over scales of the std (across that parameter's runs) of peak-normed
    # spectra; then normalize so the most-sensitive parameter = 1.0 (as the paper does).
    sens = {}
    for k, sp in per_param_specs.items():
        sp = np.array(sp)
        spn = sp / sp.max(axis=1, keepdims=True)
        sens[k] = float(np.mean(np.std(spn, axis=0)))
    mx = max(sens.values())
    sens_norm = {k: v / mx for k, v in sens.items()}

    px, py = load_series_csv(os.path.join(DIG, "dr4b_param_sensitivity.csv"))
    pub_order = ["K", "c", "R", "qwmin", "a"]
    pub = dict(zip(pub_order, py))
    ours = [sens_norm[k] for k in pub_order]
    pubv = [pub[k] for k in pub_order]
    metrics = agreement_metrics(pubv, ours, data_range=1.0)
    # rank agreement (the paper's qualitative claim: K most, R least sensitive)
    rho, _ = spearmanr(pubv, ours)

    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    xidx = np.arange(len(pub_order)); w = 0.38
    ax.bar(xidx - w / 2, pubv, w, color="0.3", label="published (DR4B)")
    ax.bar(xidx + w / 2, ours, w, color="C0", label="this model")
    ax.set_xticks(xidx); ax.set_xticklabels(["K", "c", "R", "q$_{wmin}$", r"$\alpha$"])
    ax.set_ylabel("Normalized SD (sensitivity)")
    ax.set_title("Parameter sensitivity of the spectrum (cf. Fig. DR4B)\n"
                 f"rank corr (Spearman) = {rho:.2f}; RMSE = {metrics['rmse']:.2f}")
    ax.legend()
    fig.tight_layout()
    outB = os.path.join(FIGS, "drIII_DR4_sensitivity_comparison.png")
    fig.savefig(outB, dpi=140); plt.close(fig)
    print("wrote", outB,
          f"  (sensitivity rank: ours {sorted(sens_norm, key=sens_norm.get, reverse=True)}, "
          f"published K>...>R; Spearman {rho:.2f})")
    return {"dom_med": dom_med, "dom_mean": dom_mean, "sens_norm": sens_norm,
            "sens_rho": rho, "sens_metrics": metrics}


# ======================================================================================
#  Fig. DR5 : relative timing -> unimodal vs bimodal spectra + cumulative incision count
# ======================================================================================
def _n_modes(pw):
    pks, _ = find_peaks(pw, prominence=0.15 * pw.max())
    return len(pks)


def figureDR5(seed_uni=8, seed_bi=5):
    """Two trials with identical parameters (Fig 2 settings) but different stochastic
    sequences: one yields a unimodal spectrum, the other bimodal; their cumulative
    incision counts over time differ (DR5E)."""
    P = Params()
    out = {}
    runs = {}
    for tag, seed in [("A", seed_uni), ("B", seed_bi)]:
        m = OverwashModel(P, seed=seed); m.run(max(TIMES))
        sh = m.back_barrier_shoreline()
        sc, pw = power_spectrum(sh, cell_mm=P.cell_mm, scales_mm=SCALES)
        runs[tag] = dict(m=m, sh=sh, sc=sc, pw=pw, modes=_n_modes(pw),
                         dom=dominant_wavelength(sc, pw))

    fig = plt.figure(figsize=(11, 6))
    gs = fig.add_gridspec(2, 3)
    x = runs["A"]["m"].alongshore_mm()
    for r, tag in enumerate(["A", "B"]):
        m = runs[tag]["m"]
        # planform panels A,B: rebuild the nested history
        mm = OverwashModel(P, seed=(seed_uni if tag == "A" else seed_bi))
        hist = {0: mm.back_barrier_shoreline().copy()}
        while mm.t < max(TIMES):
            mm.step(); hist[mm.t] = mm.back_barrier_shoreline().copy()
        axp = fig.add_subplot(gs[r, 0])
        for tau in range(1, max(TIMES)):
            if tau in hist:
                axp.plot(x, hist[tau], color="0.6", lw=0.5)
        axp.plot(x, hist[max(TIMES)], "k", lw=1.6)
        axp.set_ylabel("cross-shore (mm)")
        axp.set_title(f"({tag}) planform, t=25")
        if r == 1:
            axp.set_xlabel("Alongshore position (mm)")
        # spectra panels C,D
        axs = fig.add_subplot(gs[r, 1])
        axs.loglog(runs[tag]["sc"], runs[tag]["pw"], "o-", color="k", ms=4)
        axs.axvline(PAPER_DOM_WL, color="C3", ls="--", lw=1)
        label = "unimodal" if runs[tag]["modes"] <= 1 else "bimodal"
        axs.set_title(f"({'C' if r == 0 else 'D'}) spectrum: {label} "
                      f"({runs[tag]['modes']} mode(s))")
        axs.set_ylabel("power")
        if r == 1:
            axs.set_xlabel("Alongshore scale (mm)")
    # E: cumulative incisions over time
    axe = fig.add_subplot(gs[:, 2])
    for tag, color in [("A", "0.55"), ("B", "k")]:
        h = np.array(runs[tag]["m"].incision_history)
        axe.step(h[:, 0], h[:, 1], where="post", color=color, lw=1.8,
                 label=f"sequence {tag} ({'unimodal' if runs[tag]['modes'] <= 1 else 'bimodal'})")
    axe.set_xlabel("Time step"); axe.set_ylabel("Cumulative no. incisions")
    axe.set_title("(E) incision timing")
    axe.legend(fontsize=9)
    fig.suptitle("Timing of washover emplacement -> unimodal vs bimodal spectra "
                 "(cf. Lazarus & Armstrong 2015, Fig. DR5)")
    fig.tight_layout()
    out_png = os.path.join(FIGS, "drIV_DR5_timing.png")
    fig.savefig(out_png, dpi=140); plt.close(fig)
    print("wrote", out_png,
          f"  (A: {runs['A']['modes']} mode(s) dom {runs['A']['dom']:.0f} mm; "
          f"B: {runs['B']['modes']} mode(s) dom {runs['B']['dom']:.0f} mm)")
    return {tag: dict(modes=runs[tag]["modes"], dom=runs[tag]["dom"]) for tag in runs}


# ======================================================================================
#  Fig. DR6 : dominant washover wavelength increases with barrier (berm) height
# ======================================================================================
def figureDR6(n_trials=18):
    """Ensemble-mean dominant wavelength vs barrier height Zb (DR6 params), with +/-1SD
    envelope, overlaid on the digitized published curve. Reproduction target is the
    monotonic-increasing TREND (arbitrary units), reported via Spearman rho and slope."""
    heights = np.arange(0.25, 3.01, 0.25)
    sc_grid = np.geomspace(20.0, 300.0, 44)
    means, sds = [], []
    for Zb in heights:
        doms = []
        for seed in range(n_trials):
            P = Params(I=140, J=140, K=0.3, c=0.25, R_mm=20, R_site_mm=60,
                       qwmin=0.02, a=0.02, b=0.2, T=1.0, Zb=float(Zb))
            m = OverwashModel(P, seed=seed); m.run(25)
            sc, pw = power_spectrum(m.back_barrier_shoreline(), cell_mm=P.cell_mm,
                                    scales_mm=sc_grid)
            doms.append(dominant_wavelength(sc, pw))
        means.append(np.mean(doms)); sds.append(np.std(doms))
    means = np.array(means); sds = np.array(sds)
    rho, pval = spearmanr(heights, means)
    slope, intercept, r, p, se = linregress(heights, means)

    pz, pw_ = load_series_csv(os.path.join(DIG, "dr6_wavelength_vs_berm_height.csv"))
    pub_slope = linregress(pz, pw_).slope
    pub_rho, _ = spearmanr(pz, pw_)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.fill_between(heights, means - sds, means + sds, color="C0", alpha=0.2,
                    label="this model +/-1 SD")
    ax.plot(heights, means, "o-", color="C0", lw=1.8, label="this model (ensemble mean)")
    ax.plot(pz, pw_, "s--", color="C3", mfc="none", mew=1.5,
            label="published (digitized, DR6)")
    ax.set_xlabel("Barrier (berm) height Z$_b$ (mm)")
    ax.set_ylabel("Dominant washover wavelength (mm)")
    ax.set_title("Dominant wavelength increases with barrier height (cf. Fig. DR6)\n"
                 f"model trend: Spearman rho={rho:.2f} (p={pval:.1e}), slope={slope:.0f} mm/mm; "
                 f"published slope={pub_slope:.0f}")
    ax.legend(fontsize=9)
    fig.tight_layout()
    out = os.path.join(FIGS, "drV_DR6_wavelength_vs_height_comparison.png")
    fig.savefig(out, dpi=140); plt.close(fig)
    print("wrote", out)
    print(f"  model trend  : Spearman rho={rho:.3f} (p={pval:.2e}), slope={slope:.1f} mm/mm")
    print(f"  published    : Spearman rho={pub_rho:.3f}, slope={pub_slope:.1f} mm/mm "
          f"(both monotonically increasing)")
    return {"rho": rho, "pval": pval, "slope": slope, "pub_slope": pub_slope}


# ======================================================================================
#  Fig. DR7 A-H : initial-condition templates -> self-organized dominant wavelength
# ======================================================================================
def figureDR7():
    """Eight initial-condition templates (per the DR7 caption); each panel shows the t=30
    back-barrier planform and the spectrum evolution (t=1 green -> t=30 red). Demonstrates
    that the barrier adjusts to a self-organized dominant wavelength regardless of (most)
    templates, except the single large incision (runaway single lobe, DR7E)."""
    DR7P = dict(I=140, J=140, K=0.3, c=0.25, R_mm=20, R_site_mm=60,
                qwmin=0.02, a=0.02, b=0.2, T=1.0, Zb=1.0)
    cell = 5.0
    sc_grid = np.geomspace(20.0, 320.0, 44)
    panels = [
        ("A", "equidistant 6 cells (~30 mm)", {"mode": "equidistant", "spacing_cells": 6}),
        ("B", "equidistant 10 cells (~50 mm)", {"mode": "equidistant", "spacing_cells": 10}),
        ("C", "equidistant 17 cells (~85 mm)", {"mode": "equidistant", "spacing_cells": 17}),
        ("D", "15 random, equal depth", {"mode": "random", "n": 15}),
        ("E", "single large incision (8 cells, 80%)",
         {"mode": "single", "width_cells": 8, "depth_frac": 0.8}),
        ("F", "every 7 cells, random depth 0-60%",
         {"mode": "random_depth", "n": 140 // 7, "depth_frac": (0.0, 0.6)}),
        ("G", "20 random, random depth 0-60% (seq 1)",
         {"mode": "random_depth", "n": 20, "depth_frac": (0.0, 0.6)}),
        ("H", "20 random, random depth 0-60% (seq 2)",
         {"mode": "random_depth", "n": 20, "depth_frac": (0.0, 0.6)}),
    ]
    seeds = dict(A=1, B=1, C=1, D=1, E=1, F=1, G=7, H=23)
    TMAX = 30
    spec_times = [1, 5, 10, 15, 20, 25, 30]

    fig, axs = plt.subplots(4, 4, figsize=(13, 12))
    summary = {}
    for k, (L, desc, tmpl) in enumerate(panels):
        m = OverwashModel(Params(**DR7P), seed=seeds[L], init_template=tmpl)
        spec_hist = {}
        x = m.alongshore_mm()
        while m.t < TMAX:
            if m.t in spec_times:
                sc, pw = power_spectrum(m.back_barrier_shoreline(), cell_mm=cell,
                                        scales_mm=sc_grid)
                spec_hist[m.t] = pw
            m.step()
        sc, pw_final = power_spectrum(m.back_barrier_shoreline(), cell_mm=cell, scales_mm=sc_grid)
        spec_hist[TMAX] = pw_final
        dom = dominant_wavelength(sc, pw_final)
        summary[L] = dom

        row = k // 2
        col = (k % 2) * 2
        # planform (gray box, white shoreline) -- flow bottom-to-top per DR7 caption
        axp = axs[row, col]
        axp.set_facecolor("0.55")
        axp.plot(x, m.back_barrier_shoreline(), color="white", lw=1.4)
        axp.set_title(f"({L}) {desc}", fontsize=8)
        axp.set_xticks([]); axp.set_yticks([])
        # spectra evolution: t=1 green -> t=30 red
        axs_ = axs[row, col + 1]
        tt = sorted(spec_hist)
        for ti in tt:
            if ti == 1:
                color = "g"; lw = 1.6
            elif ti == TMAX:
                color = "r"; lw = 1.6
            else:
                color = "0.5"; lw = 0.7
            axs_.loglog(sc, spec_hist[ti], color=color, lw=lw)
        axs_.axvline(PAPER_DOM_WL, color="C0", ls=":", lw=0.8)
        axs_.set_title(f"dom {dom:.0f} mm", fontsize=8)
        axs_.tick_params(labelsize=6)
    fig.suptitle("DR7: initial-condition templates -> self-organized washover spectra "
                 "(green t=1 -> red t=30).  cf. Lazarus & Armstrong 2015 Fig. DR7",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    out = os.path.join(FIGS, "drVI_DR7_templates.png")
    fig.savefig(out, dpi=130); plt.close(fig)
    print("wrote", out, "  (final dominant wavelengths:",
          ", ".join(f"{L}={d:.0f}" for L, d in summary.items()), "mm)")
    return summary


# ======================================================================================
if __name__ == "__main__":
    t0 = time.time()
    print("=== Lazarus & Armstrong (2015) overwash model -- full figure reproduction ===")
    print("\n-- Fig 2 F-J (planforms) --")
    figure2_model(seed=2)
    print("\n-- Fig 3 F-J (spectra) --")
    f3 = figure3_panels_and_overlay()
    print("\n-- Fig DR3 B/D (model CWT) --")
    figureDR3_model_cwt()
    print("\n-- Fig DR4 A/B (ensemble + sensitivity) --")
    dr4 = figureDR4()
    print("\n-- Fig DR5 A-E (timing) --")
    dr5 = figureDR5()
    print("\n-- Fig DR6 (wavelength vs barrier height) --")
    dr6 = figureDR6()
    print("\n-- Fig DR7 A-H (templates) --")
    dr7 = figureDR7()

    print("\n=== SUMMARY ===")
    print(f"Fig 3 / DR4 dominant washover wavelength -- paper ~{PAPER_DOM_WL:.0f} mm; "
          f"this model ensemble-median {f3['our_dom_med']:.0f} mm (Fig3), "
          f"{dr4['dom_med']:.0f} mm (DR4 grid).")
    print(f"DR6 barrier-height control reproduced: Spearman rho={dr6['rho']:.2f} "
          f"(p={dr6['pval']:.1e}).")
    print(f"DR4B sensitivity rank corr (Spearman) vs published: {dr4['sens_rho']:.2f}.")
    print(f"Total runtime: {time.time() - t0:.1f} s")
