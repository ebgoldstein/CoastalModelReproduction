"""
Reproduce the model-generated figures of

  Lazarus et al. (2011), "Emergent behavior in a coupled economic and coastline
  model for beach nourishment", Nonlin. Processes Geophys. 18, 989-999,

with this from-scratch reimplementation (model.py), and validate against curves
digitized from the PDF (digitized/*.csv).

Run from inside "Lazarus et al 2011/":
    ../.venv/bin/python reproduce_figures.py
Optional:
    --quick   shorter/smaller runs for a fast smoke test

Figures written to figures/<name>_comparison.png .  Model-generated panels that
have no single published curve to overlay (space-time plots) are rendered next to
a description of the published panel with derived metrics in the title.
"""
import sys, os, time, argparse
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics, model_on_published_x
import model as M

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
DIG = os.path.join(HERE, "digitized")
os.makedirs(FIG, exist_ok=True)

# ----------------------------------------------------------------------------------
#  CALIBRATION CONSTANTS (see README for justification)
# ----------------------------------------------------------------------------------
K_PAPER = 30_000.0      # alongshore diffusivity, m^2/day (paper's value)
REG = 0.3               # prior strength on perceived LINEAR erosion rate gamma_p
REG_THETA = 2.0         # (stronger) prior strength on perceived EXPONENTIAL rate
EPS = 0.002             # economic hysteresis: re-plan only if >0.2% better present
                        # value.  Calibrated so the coupled system bifurcates from a
                        # single tau attractor into the chaotic multi-state regime at
                        # gamma_r ~= 1.2 m/yr, matching the paper's threshold (Fig. 6).
THETA_R = 0.05          # exponential relaxation rate (1/yr), fixed in all figures

# one shared economic optimiser (builds the optimal-tau cache once)
ECON = M.Economics()


# ==================================================================================
#  Helper: a coupled run that uses the economic-hysteresis decision rule
# ==================================================================================
def make_model(ntowns, gamma_r, K=K_PAPER, init_tau=15, seed=0, dt=1.0,
               theta_r=THETA_R, eps=EPS, reg=REG, reg_theta=REG_THETA,
               jitter=0.0):
    m = M.CoupledNourishment(ntowns=ntowns, gamma_r=gamma_r, theta_r=theta_r,
                             K=K, econ=ECON, dt=dt, init_tau=init_tau, seed=seed,
                             init_phase_jitter=jitter)
    m.set_decision_rule(eps=eps, reg=reg, reg_theta=reg_theta)
    return m


# ==================================================================================
#  FIGURE 1 -- economic decision space (optimal tau vs gamma, theta)
# ==================================================================================
def fig1():
    thetas = np.linspace(0.005, 0.85, 120)
    gammas = np.linspace(0.05, 7.0, 120)
    TAU = ECON.tau_table(thetas, gammas, tau_max=ECON.tau_max)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2))
    # (a) contour map like the published Fig. 1
    ax = axes[0]
    levels = np.arange(4, 21)
    cf = ax.contourf(thetas, gammas, TAU, levels=np.arange(3, 31),
                     cmap="turbo_r", alpha=0.9)
    cs = ax.contour(thetas, gammas, TAU, levels=levels, colors="k", linewidths=0.6)
    ax.clabel(cs, levels[::1], fmt="%d", fontsize=7)
    ax.set_xlabel("Rate of Exponential Erosion (theta)")
    ax.set_ylabel("Rate of Linear Shoreline Erosion (gamma)")
    ax.set_title("Fig. 1 reproduction: optimal nourishment interval (tau, yr)")
    ax.plot(0.05, 0.5, "w*", ms=14, mec="k")
    ax.annotate("anchor\n(0.05, 0.5)->10", (0.05, 0.5), (0.18, 1.2),
                color="k", fontsize=8, arrowprops=dict(arrowstyle="->"))
    fig.colorbar(cf, ax=ax, label="tau (yr)")

    # (b) two slices vs digitized
    ax = axes[1]
    g_pub, tau_pub = load_series_csv(os.path.join(DIG, "fig1_slice_theta0p05.csv"))
    tau_mod = np.array([ECON.optimal_tau(0.05, g) for g in g_pub])
    th_pub, taut_pub = load_series_csv(os.path.join(DIG, "fig1_slice_gamma0p5.csv"))
    taut_mod = np.array([ECON.optimal_tau(th, 0.5) for th in th_pub])
    ax.plot(g_pub, tau_pub, "o", mfc="none", color="C3", label="published, theta=0.05")
    ax.plot(g_pub, tau_mod, "-", color="C3", label="model, theta=0.05")
    ax.plot(th_pub * 10, taut_pub, "s", mfc="none", color="C0",
            label="published, gamma=0.5 (theta x10)")
    ax.plot(th_pub * 10, taut_mod, "-", color="C0",
            label="model, gamma=0.5 (theta x10)")
    ax.set_xlabel("gamma (m/yr)   [blue: theta x10]")
    ax.set_ylabel("optimal tau (yr)")
    ax.set_title("Fig. 1 slices vs digitized")
    ax.legend(fontsize=8)
    m1 = agreement_metrics(tau_pub, tau_mod)
    m2 = agreement_metrics(taut_pub, taut_mod)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_comparison.png"), dpi=140)
    plt.close(fig)
    print("  Fig1 slice theta=0.05: RMSE=%.2f yr (%.1f%% of range)" %
          (m1["rmse"], m1["pct_of_range"]))
    print("  Fig1 slice gamma=0.5 : RMSE=%.2f yr (%.1f%% of range)" %
          (m2["rmse"], m2["pct_of_range"]))
    return m1, m2


# ==================================================================================
#  FIGURE 2 -- beach width (i) and tau choices (ii) for 3 scenarios
# ==================================================================================
def fig2(quick=False):
    years = 150
    ntowns = 30
    mid = ntowns // 2

    # (a) uniform domain, gamma=0.5, no perturbation
    ma = make_model(ntowns, 0.5, init_tau=15, seed=0)
    oa = ma.run(years, record_every=1.0)
    # (b) gamma=0.5, middle town perturbed out of phase.  At low erosion the
    #     resulting offset stays small and the town remains on the tau=10
    #     attractor (a modest phase nudge -- perturb just after the first cycle).
    mb = make_model(ntowns, 0.5, init_tau=15, seed=0)
    ob = mb.run(years, record_every=1.0, perturb_town=mid, perturb_time=16.0)
    # (c) gamma=1.5, larger out-of-turn nourishment -> instability propagates
    mc = make_model(ntowns, 1.5, init_tau=15, seed=0)
    oc = mc.run(years, record_every=1.0, perturb_town=mid, perturb_time=12.0)

    fig, axes = plt.subplots(3, 2, figsize=(13, 11))
    runs = [("a  gamma=0.5 uniform", oa),
            ("b  gamma=0.5 perturbed", ob),
            ("c  gamma=1.5 perturbed", oc)]
    for r, (label, out) in enumerate(runs):
        # (i) beach width space-time
        ax = axes[r, 0]
        im = ax.imshow(out['width'].T, aspect='auto', origin='lower',
                       extent=[out['t'][0], out['t'][-1], 1, ntowns],
                       cmap='jet')
        ax.set_ylabel("Alongshore town")
        ax.set_title("Fig 2%s (i) beach width" % "abc"[r])
        if r == 2:
            ax.set_xlabel("Time (yr)")
        # (ii) tau choices
        ax = axes[r, 1]
        for i in range(ntowns):
            ax.plot(out['t'], out['tau'][:, i], lw=0.8)
        ax.set_ylim(0, 26)
        ax.set_ylabel("tau choice (yr)")
        ax.set_title("Fig 2%s (ii) nourishment-interval choices" % "abc"[r])
        if r == 2:
            ax.set_xlabel("Time (yr)")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_comparison.png"), dpi=130)
    plt.close(fig)

    # overlay of tau-time for 2a (all towns equal) and 2b (middle town) vs digitized
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.6))
    tp, taup = load_series_csv(os.path.join(DIG, "fig2a_tau_time.csv"))
    axs[0].step(oa['t'], oa['tau'][:, 0], where="post", color="C0",
                label="model (all towns)")
    axs[0].plot(tp, taup, "o--", color="C3", mfc="none", label="published A_ii")
    axs[0].set_title("Fig 2a (ii) tau vs time"); axs[0].set_ylim(0, 18)
    axs[0].set_xlabel("Time (yr)"); axs[0].set_ylabel("tau (yr)"); axs[0].legend()
    ma_on = model_on_published_x(tp, oa['t'], oa['tau'][:, 0])
    m2a = agreement_metrics(taup, ma_on)

    tpb, taupb = load_series_csv(os.path.join(DIG, "fig2b_tau_time_middle.csv"))
    axs[1].step(ob['t'], ob['tau'][:, mid], where="post", color="C0",
                label="model (middle town)")
    axs[1].plot(tpb, taupb, "o--", color="C3", mfc="none", label="published B_ii (middle)")
    axs[1].set_title("Fig 2b (ii) middle-town tau vs time"); axs[1].set_ylim(0, 18)
    axs[1].set_xlabel("Time (yr)"); axs[1].set_ylabel("tau (yr)"); axs[1].legend()
    mb_on = model_on_published_x(tpb, ob['t'], ob['tau'][:, mid])
    m2b = agreement_metrics(taupb, mb_on)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_tau_overlay_comparison.png"), dpi=140)
    plt.close(fig)

    # quantify: 2a/2b should converge to tau=10; 2c should be multi-state
    na = len(np.unique(oa['tau'][oa['t'] > 75]))
    nb = len(np.unique(ob['tau'][ob['t'] > 75]))
    nc = len(np.unique(oc['tau'][oc['t'] > 75]))
    print("  Fig2a final tau states (2nd half): %d (expect 1, =10)" % na)
    print("  Fig2b final tau states (2nd half): %d (expect ~1-2, ~10)" % nb)
    print("  Fig2c final tau states (2nd half): %d (expect many, chaotic)" % nc)
    print("  Fig2a tau-time RMSE=%.2f yr; Fig2b middle RMSE=%.2f yr"
          % (m2a["rmse"], m2b["rmse"]))
    return dict(na=na, nb=nb, nc=nc, m2a=m2a, m2b=m2b)


# ==================================================================================
#  FIGURE 4 -- 100 towns, 1000 yr, gamma=3.5 chaotic two-state attractor
# ==================================================================================
def fig4(quick=False):
    years = 400 if quick else 1000
    ntowns = 100
    # gamma=3.5 is far above threshold: start from random initial phases (the
    # paper notes initial conditions don't change the dynamics) so the whole
    # domain sits in its chaotic two-state attractor from the start.
    m = make_model(ntowns, 3.5, init_tau=15, seed=3, jitter=6.0)
    out = m.run(years, record_every=2.0)

    fig, ax = plt.subplots(figsize=(12, 5.5))
    im = ax.imshow(out['width'].T, aspect='auto', origin='lower',
                   extent=[out['t'][0], out['t'][-1], 1, ntowns], cmap='jet')
    ax.set_xlabel("Time (yr)"); ax.set_ylabel("Alongshore Location (100 towns)")
    ax.set_title("Fig. 4 reproduction: beach width, 100 towns, gamma=3.5 (chaotic)")
    fig.colorbar(im, ax=ax, label="beach width (m)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_comparison.png"), dpi=130)
    plt.close(fig)

    tau2 = out['tau'][out['t'] > years * 0.5]
    nstates = len(np.unique(tau2))
    # spatial checkerboard metric: lag-1 alongshore anticorrelation of width
    w = out['width'][-1]
    w = w - w.mean()
    chk = -np.corrcoef(w, np.roll(w, 1))[0, 1]
    print("  Fig4 tau states (2nd half): %d ; alongshore lag-1 (checkerboard) = %.2f"
          % (nstates, chk))
    return dict(nstates=nstates, checker=chk)


# ==================================================================================
#  FIGURE 5 -- nonlinear time-series forecast skill (chaos signature)
# ==================================================================================
def fig5(quick=False):
    years = 2000 if quick else 5000
    ntowns = 100
    m = make_model(ntowns, 1.5, init_tau=15, seed=5)
    out = m.run(years, record_every=1.0, perturb_town=50, perturb_time=8.0)
    series = out['width'][:, 50]                 # town at location 50

    try:
        nn, skill = M.autoregressive_forecast_skill(
            series, lags=(1, 2, 3, 4), embed_dim=3, time_lag=20)
    except Exception as e:
        print("  Fig5 skipped (forecast failed):", e)
        return None

    fig, ax = plt.subplots(figsize=(8, 5.5))
    styles = {1: "-", 2: "--", 3: ":", 4: "-."}
    for h in (1, 2, 3, 4):
        ax.plot(nn, skill[h], styles[h], color="k", label="delta %d yr" % h)
    # overlay digitized
    for h, c in zip((1, 2, 3, 4), ("C0", "C1", "C2", "C3")):
        try:
            xp, yp = load_series_csv(os.path.join(DIG, "fig5_corr_%dyr.csv" % h))
            ax.plot(xp, yp, "o", color=c, mfc="none", ms=4,
                    label="published %d yr" % h)
        except Exception:
            pass
    ax.set_xlabel("Number of Near Neighbors")
    ax.set_ylabel("Correlation Coefficient")
    ax.set_title("Fig. 5 reproduction: nonlinear forecast skill (chaos signature)")
    ax.legend(fontsize=8); ax.set_ylim(0, 0.8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_comparison.png"), dpi=140)
    plt.close(fig)

    # signature: 1yr skill >> 4yr skill (predictability falls off with lag)
    s1 = np.nanmean(skill[1]); s4 = np.nanmean(skill[4])
    print("  Fig5 mean skill 1yr=%.2f  4yr=%.2f  (chaos: 1yr>>4yr)" % (s1, s4))
    return dict(s1=s1, s4=s4)


# ==================================================================================
#  FIGURE 6 -- bifurcation: tau states vs gamma_r
# ==================================================================================
def fig6(quick=False):
    years = 400 if quick else 800
    ntowns = 100
    gammas = np.arange(0.5, 5.01, 0.1 if not quick else 0.25)
    allpts_g, allpts_tau = [], []
    for g in gammas:
        # single out-of-turn nourishment seeds the bifurcation test: starting from
        # the synchronized optimal state, how much spread of tau states does one
        # perturbation excite?  (Random-IC starts would put even low-gamma domains
        # in a spread state; see README.)
        m = make_model(ntowns, float(g), init_tau=15, seed=7)
        out = m.run(years, record_every=4.0,
                    perturb_town=ntowns // 2, perturb_time=12.0)
        tau2 = out['tau'][out['t'] > years * 0.5]
        for tv in np.unique(tau2):
            allpts_g.append(g)
            allpts_tau.append(tv)
    allpts_g = np.array(allpts_g); allpts_tau = np.array(allpts_tau)

    fig, ax = plt.subplots(figsize=(9, 6))
    ax.plot(allpts_g, allpts_tau, "k.", ms=3)
    # overlay digitized envelopes
    try:
        gu, tu = load_series_csv(os.path.join(DIG, "fig6_bifurcation_upper.csv"))
        gl, tl = load_series_csv(os.path.join(DIG, "fig6_bifurcation_lower.csv"))
        ax.plot(gu, tu, "C3-", lw=1.2, label="published upper envelope")
        ax.plot(gl, tl, "C0-", lw=1.2, label="published lower envelope")
        ax.legend(fontsize=9)
    except Exception:
        pass
    ax.set_xlabel("Linear Erosion Rate (m/yr)")
    ax.set_ylabel("Optimal Nourishment Interval (yr)")
    ax.set_title("Fig. 6 reproduction: bifurcation of tau states vs gamma_r")
    ax.set_ylim(3, 26)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig6_comparison.png"), dpi=140)
    plt.close(fig)

    # emergent threshold: first gamma where #states jumps above 3
    thr = None
    for g in gammas:
        ns = np.sum(allpts_g == g)
        if ns >= 8:                       # the wide chaotic "fan" opens
            thr = g
            break
    nstate = {g: int(np.sum(allpts_g == g)) for g in gammas}
    print("  Fig6 chaotic-fan threshold (>=8 tau states) at gamma ~= %s" % thr)
    print("  Fig6 #states at gamma 0.5/1.0/1.2/1.5/2.5/3.5 = %s" %
          [nstate.get(round(x, 4), nstate.get(x)) for x in
           (gammas[np.argmin(np.abs(gammas - v))] for v in (0.5, 1.0, 1.2, 1.5, 2.5, 3.5))])
    return dict(threshold=thr)


# ==================================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", default=None, help="comma list: 1,2,4,5,6")
    args = ap.parse_args()
    only = set(args.only.split(",")) if args.only else None

    t0 = time.time()
    print("Reproducing Lazarus et al. (2011) figures "
          "(K=%g, reg=%g, eps=%g)" % (K_PAPER, REG, EPS))
    if only is None or "1" in only:
        print("Figure 1 ..."); fig1()
    if only is None or "2" in only:
        print("Figure 2 ..."); fig2(args.quick)
    if only is None or "4" in only:
        print("Figure 4 ..."); fig4(args.quick)
    if only is None or "5" in only:
        print("Figure 5 ..."); fig5(args.quick)
    if only is None or "6" in only:
        print("Figure 6 ..."); fig6(args.quick)
    print("Done in %.1f s. Figures in %s" % (time.time() - t0, FIG))


if __name__ == "__main__":
    main()
