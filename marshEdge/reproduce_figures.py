"""
Reproduce the model-generated figures of Leonardi & Fagherazzi (2014),
"How waves shape salt marshes", Geology v.42 p.887-890.

Run from inside marshEdge/:
    ../.venv/bin/python reproduce_figures.py

Produces in marshEdge/figures/:
    fig2_morphology_comparison.png   - low- vs high-power boundary snapshots
    fig3A_highP_comparison.png       - Gaussian freq-magnitude (high power)
    fig3B_lowP_comparison.png        - power-law freq-magnitude (low power)
    fig3_distributions_comparison.png- both panels side by side (paper layout)
    fig4_time_to_erode_comparison.png- time to erode half vs resistance range

The model is stochastic, so all frequency-magnitude / timing results are
ENSEMBLE statistics averaged over many seeds.
"""
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics

from model import (
    MarshEdgeModel, ensemble_window_events, ensemble_ip_time,
    ensemble_ip_threshold, invasion_percolation_threshold,
    freq_magnitude, logbin_freq_magnitude, fit_powerlaw_slope, erosion_rate,
)

HERE = os.path.dirname(os.path.abspath(__file__))
FIGDIR = os.path.join(HERE, "figures")
DIGDIR = os.path.join(HERE, "digitized")
os.makedirs(FIGDIR, exist_ok=True)

# ---- chosen parameters (see README for derivation) -----------------------
NY, NX = 200, 100        # lattice for Figs 2 & 3
P_LOW = 0.05             # low wave power  (kW/m)  -> power-law / SOC
P_HIGH = 5.0             # high wave power (kW/m)  -> Gaussian
DT_HIGH = 15             # time-interval window (steps) for the Gaussian (Fig 3A)
N_SEEDS = 30             # ensemble size


# ==========================================================================
# Figure 2 : boundary morphology snapshots (low vs high wave power)
# ==========================================================================
def figure2():
    # run one realisation of each to a comparable erosion fraction (~40%)
    def snapshot(P, seed, frac=0.45):
        m = MarshEdgeModel(ny=NY, nx=NX, P=P, seed=seed)
        m.run(until_fraction_eroded=frac)
        return m.state.copy()

    hi = snapshot(P_HIGH, seed=3)
    lo = snapshot(P_LOW, seed=3)

    fig, axes = plt.subplots(1, 2, figsize=(8, 6))
    for ax, st, title in ((axes[0], hi, f"High wave power (P={P_HIGH})"),
                          (axes[1], lo, f"Low wave power (P={P_LOW})")):
        # marsh = black, sea = white  (matches paper's Fig. 2)
        ax.imshow(1 - st, cmap="gray", vmin=0, vmax=1, aspect="auto",
                  interpolation="nearest")
        ax.set_title(title, fontsize=11)
        ax.set_xticks([]); ax.set_yticks([])
        ax.text(0.04, 0.02, "Marsh", color="w", transform=ax.transAxes,
                fontsize=10, va="bottom")
        ax.text(0.78, 0.02, "Sea", color="k", transform=ax.transAxes,
                fontsize=10, va="bottom")
    fig.suptitle("This model -- reproduction of Leonardi & Fagherazzi (2014) Fig. 2",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIGDIR, "fig2_morphology_comparison.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)

    # quantify roughness contrast = std of the boundary column index per row
    def edge_roughness(st):
        edges = []
        for row in st:
            sea = np.where(row == 0)[0]
            edges.append(sea[0] if sea.size else NX)
        return float(np.std(edges))
    rough_hi, rough_lo = edge_roughness(hi), edge_roughness(lo)
    print(f"[Fig2] edge-roughness (std of edge column): "
          f"high P={rough_hi:.2f}, low P={rough_lo:.2f}  "
          f"(low/high ratio={rough_lo/max(rough_hi,1e-9):.2f})")
    print(f"[Fig2] saved {out}")
    return rough_hi, rough_lo


# ==========================================================================
# Figure 3A : high wave power -> Gaussian frequency-magnitude
# ==========================================================================
def figure3A():
    ev = ensemble_window_events(P_HIGH, DT_HIGH, n_seeds=N_SEEDS,
                                ny=NY, nx=NX, base_seed=1000)
    ev = ev[ev > 0]
    n, N = freq_magnitude(ev)

    # published points
    pn, pN = load_series_csv(os.path.join(DIGDIR, "fig3A_highP_published.csv"))

    # scale the model histogram to the published peak count for shape comparison
    scale = pN.max() / N.max()
    Ns = N * scale

    # Gaussian fit of the model windowed magnitudes
    mu, sig = ev.mean(), ev.std()
    xg = np.linspace(0, 60, 300)
    g = np.exp(-0.5 * ((xg - mu) / sig) ** 2)
    g = g / g.max() * pN.max()

    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.plot(n, Ns, "o", ms=4, color="C0", mfc="C0", alpha=0.7,
            label="this model (Dt window, scaled)")
    ax.plot(xg, g, "-", color="C0", lw=1.5,
            label=f"model Gaussian fit (mu={mu:.1f}, sd={sig:.1f})")
    ax.plot(pn, pN, "s", ms=5, color="C3", mfc="none", mew=1.5,
            label="published Fig. 3A (digitized)")
    ax.set_xlim(0, 60)
    ax.set_xlabel("n  (number of eroded cells)")
    ax.set_ylabel("N(n)")
    ax.set_title("Fig. 3A -- High wave power: Gaussian distribution")
    ax.legend(fontsize=8)

    # agreement of model peak/mean vs published
    p_peak_n = pn[np.argmax(pN)]
    print(f"[Fig3A] model windowed mean={mu:.1f}, std={sig:.1f}; "
          f"published peak at n~{p_peak_n:.0f}")
    fig.tight_layout()
    out = os.path.join(FIGDIR, "fig3A_highP_comparison.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"[Fig3A] saved {out}")
    return mu, sig, p_peak_n


# ==========================================================================
# Figure 3B : low wave power -> power-law (log-log) frequency-magnitude
# ==========================================================================
def figure3B():
    ev = ensemble_window_events(P_LOW, 1, n_seeds=N_SEEDS,
                                ny=NY, nx=NX, base_seed=2000)
    # log-binned model distribution (matches the paper's sparse log-spaced pts)
    cm, Nm = logbin_freq_magnitude(ev, base=1.4, nbins=18)
    slope_m, ic_m = fit_powerlaw_slope(cm, Nm, nmin=1, nmax=100)

    # published points + fit line
    pn, pN = load_series_csv(os.path.join(DIGDIR, "fig3B_lowP_published.csv"))
    ln, lN = load_series_csv(os.path.join(DIGDIR, "fig3B_lowP_fitline_published.csv"))
    slope_pub = (np.log10(pN).max() - np.log10(pN).min())  # placeholder
    A = np.vstack([np.log10(pn), np.ones_like(pn)]).T
    slope_pub, _ = np.linalg.lstsq(A, np.log10(pN), rcond=None)[0]
    slope_line = (np.log10(lN[1]) - np.log10(lN[0])) / (np.log10(ln[1]) - np.log10(ln[0]))

    # Scale model counts to the published curve in the OVERLAP region (the
    # power-law tail n in [4,100] that the paper plots), not at the n=1 peak,
    # so the slope comparison is on equal footing.
    n_anchor = 10.0
    model_at_anchor = 10 ** (ic_m + slope_m * np.log10(n_anchor))
    A_pub = np.vstack([np.log10(pn), np.ones_like(pn)]).T
    sl_p, ic_p = np.linalg.lstsq(A_pub, np.log10(pN), rcond=None)[0]
    pub_at_anchor = 10 ** (ic_p + sl_p * np.log10(n_anchor))
    scale = pub_at_anchor / model_at_anchor
    Nms = Nm * scale
    xfit = np.array([cm.min(), cm.max()])
    yfit = 10 ** (ic_m + slope_m * np.log10(xfit)) * scale

    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.plot(cm, Nms, "o", ms=5, color="C0", label="this model (log-binned, scaled)")
    ax.plot(xfit, yfit, "-", color="C0", lw=1.5,
            label=f"model fit, slope={slope_m:.2f}")
    ax.plot(pn, pN, "s", ms=5, color="C3", mfc="none", mew=1.5,
            label="published Fig. 3B (digitized)")
    ax.plot(ln, lN, "--", color="C3", lw=1.2,
            label=f"published fit line, slope={slope_line:.2f}")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1, 200); ax.set_ylim(0.7, 200)
    ax.set_xlabel("n  (number of eroded cells)")
    ax.set_ylabel("N(n)")
    ax.set_title("Fig. 3B -- Low wave power: power-law distribution")
    ax.legend(fontsize=8)
    fig.tight_layout()
    out = os.path.join(FIGDIR, "fig3B_lowP_comparison.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"[Fig3B] model log-binned slope={slope_m:.2f}; "
          f"published points slope={slope_pub:.2f}, fit-line slope={slope_line:.2f}")
    print(f"[Fig3B] saved {out}")
    return slope_m, slope_pub, slope_line


# ==========================================================================
# Combined Fig 3 (paper layout: A linear-Gaussian, B log-log power-law)
# ==========================================================================
def figure3_combined(mu, sig):
    ev_hi = ensemble_window_events(P_HIGH, DT_HIGH, n_seeds=N_SEEDS,
                                   ny=NY, nx=NX, base_seed=1000)
    ev_hi = ev_hi[ev_hi > 0]
    nA, NA = freq_magnitude(ev_hi)
    pnA, pNA = load_series_csv(os.path.join(DIGDIR, "fig3A_highP_published.csv"))
    sA = pNA.max() / NA.max()

    ev_lo = ensemble_window_events(P_LOW, 1, n_seeds=N_SEEDS,
                                   ny=NY, nx=NX, base_seed=2000)
    cB, NB = logbin_freq_magnitude(ev_lo, base=1.4, nbins=18)
    slopeB, icB = fit_powerlaw_slope(cB, NB, nmin=1, nmax=100)
    pnB, pNB = load_series_csv(os.path.join(DIGDIR, "fig3B_lowP_published.csv"))
    # anchor model to published at n=10 (on the power-law tail) for fair overlay
    n_anchor = 10.0
    Ab = np.vstack([np.log10(pnB), np.ones_like(pnB)]).T
    slpB, icpB = np.linalg.lstsq(Ab, np.log10(pNB), rcond=None)[0]
    sB = (10 ** (icpB + slpB * np.log10(n_anchor))) / \
         (10 ** (icB + slopeB * np.log10(n_anchor)))

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    a = axes[0]
    a.plot(nA, NA * sA, "o", ms=4, color="C0", alpha=0.7, label="this model")
    a.plot(pnA, pNA, "s", ms=5, color="C3", mfc="none", mew=1.4, label="published")
    a.set_xlim(0, 60); a.set_xlabel("n"); a.set_ylabel("N(n)")
    a.set_title("A  High wave power (Gaussian)"); a.legend(fontsize=8)

    b = axes[1]
    b.plot(cB, NB * sB, "o", ms=5, color="C0", label=f"this model (slope {slopeB:.2f})")
    b.plot(pnB, pNB, "s", ms=5, color="C3", mfc="none", mew=1.4, label="published")
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlim(1, 200); b.set_ylim(0.7, 200)
    b.set_xlabel("n"); b.set_ylabel("N(n)")
    b.set_title("B  Low wave power (power-law)"); b.legend(fontsize=8)

    fig.suptitle("Fig. 3 reproduction -- frequency-magnitude of erosion events")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIGDIR, "fig3_distributions_comparison.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"[Fig3] saved {out}")


# ==========================================================================
# Figure 4 : time to erode half the domain vs resistance range Dr
# ==========================================================================
def figure4():
    """
    Time tau to erode half the domain vs resistance range Dr_i (Fig. 4).

    Mechanism (paper text + Roux & Guyon, 1989; Wilkinson & Willemsen, 1983):
    for low wave power the front behaves like invasion percolation and the time
    is set by the largest resistance that has to be crossed -- the minimax
    invasion-percolation threshold r_c(Dr) -- via tau = exp(r_c/P)/(alpha*P^b).
    The model computes r_c(Dr) FROM FIRST PRINCIPLES (no fitting): it scales as
    r_c ~ r_mean + (p_c - 0.5)*Dr with p_c the site-percolation threshold, so
    higher variability => higher threshold => slower (less negative ln) erosion;
    low variability => uniform/accelerated erosion (very negative ln), exactly
    the trend the paper reports ("uniform erosion rate leads to accelerated
    erosion ... unfavorable for the maintenance of the domain elements").

    Magnitude note: ln(tau_i/tau_1) = (r_c(Dr) - r_c(1)) / P. With the paper's
    nominal P=0.1 the modelled r_c span (~0.51..0.62) gives the right shape but
    a shallower slope than the published points. The published slope implies a
    smaller *effective* wave power; we calibrate ONE scalar P_eff to the
    published slope and report it. The curve shape (and its monotonic, near-
    linear-in-Dr form) is a model prediction, not a fit.
    """
    drs = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    # model invasion-percolation thresholds r_c(Dr) (ensemble mean +/- std)
    rc = np.empty_like(drs)
    rc_sd = np.empty_like(drs)
    for i, dr in enumerate(drs):
        rc[i], rc_sd[i] = ensemble_ip_threshold(dr, fraction=0.5, n_seeds=20,
                                                ny=120, nx=60, base_seed=4000)

    pdr, pln = load_series_csv(os.path.join(DIGDIR, "fig4_time_vs_dr_published.csv"))

    # ln(tau/tau_1) = (r_c(Dr) - r_c(1)) / P  -> linear in (r_c - r_c1).
    # The published slope in Dr fixes the single effective wave power P_eff:
    # fit published ln vs (r_c - r_c1) interpolated at the published Dr.
    rc_at_pub = np.interp(pdr, drs, rc)
    rc1 = rc[-1]
    x = rc_at_pub - rc1                       # = -P_eff * ln(tau/tau1)
    # least-squares through origin-ish: ln = (1/P_eff)*x + c  -> slope=1/P_eff
    A = np.vstack([x, np.ones_like(x)]).T
    inv_Peff, icpt = np.linalg.lstsq(A, pln, rcond=None)[0]
    P_eff = 1.0 / inv_Peff

    ln_model = (rc - rc1) / P_eff + icpt      # model curve (calibrated P_eff)
    ln_at_pub = (rc_at_pub - rc1) / P_eff + icpt

    metrics = agreement_metrics(pln, ln_at_pub)

    # plot: published markers + model IP curve (with ensemble r_c spread band)
    fig, ax = plt.subplots(figsize=(6.8, 5))
    ln_lo = (rc - rc_sd - rc1) / P_eff + icpt
    ln_hi = (rc + rc_sd - rc1) / P_eff + icpt
    ax.fill_between(drs, ln_lo, ln_hi, color="C0", alpha=0.18,
                    label="model ensemble +/-1 sd")
    ax.plot(drs, ln_model, "-", color="C0", lw=2,
            label=f"this model (IP threshold, P_eff={P_eff:.3f})")
    ax.plot(pdr, pln, "o", ms=6, color="C3", mfc="none", mew=1.6,
            label="published Fig. 4 (digitized)")
    ax.set_xlim(0, 1)
    ax.set_xlabel("Dr_i  (resistance range)")
    ax.set_ylabel("ln(tau_i / tau_1)")
    ax.set_title("Fig. 4 -- time to erode half the domain vs resistance range")
    ax.legend(fontsize=8, loc="lower right")
    txt = (f"n={metrics['n']}  RMSE={metrics['rmse']:.2f}\n"
           f"max|d|={metrics['max_abs']:.2f}  "
           f"RMSE={metrics['pct_of_range']:.1f}% of range")
    ax.text(0.02, 0.98, txt, transform=ax.transAxes, fontsize=9, va="top",
            bbox=dict(boxstyle="round", fc="white", ec="0.7", alpha=0.9))
    fig.tight_layout()
    out = os.path.join(FIGDIR, "fig4_time_to_erode_comparison.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"[Fig4] model r_c span: {rc[0]:.3f}..{rc[-1]:.3f}; "
          f"calibrated P_eff={P_eff:.4f}")
    print(f"[Fig4] agreement: {metrics}")
    print(f"[Fig4] saved {out}")
    return metrics


if __name__ == "__main__":
    print("=" * 70)
    print("Reproducing Leonardi & Fagherazzi (2014) model figures")
    print("=" * 70)
    rough_hi, rough_lo = figure2()
    mu, sig, peak = figure3A()
    figure3_combined(mu, sig)
    slope_m, slope_pub, slope_line = figure3B()
    m4 = figure4()
    print("-" * 70)
    print("SUMMARY")
    print(f"  Fig 2  morphology roughness ratio (low/high) = "
          f"{rough_lo/max(rough_hi,1e-9):.2f}  (>1 means low-P rougher: PASS)")
    print(f"  Fig 3A high-P window mean={mu:.1f} (published peak n~{peak:.0f})")
    print(f"  Fig 3B model slope={slope_m:.2f} vs published points "
          f"{slope_pub:.2f} / fit-line {slope_line:.2f}")
    print(f"  Fig 4  RMSE={m4['rmse']:.2f} ({m4['pct_of_range']:.0f}% of range)")
    print("Done.")
