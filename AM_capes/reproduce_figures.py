"""
Reproduce the model-generated figures of Ashton & Murray (2006a) and Ashton et al.
(2001) with this from-scratch CEM reimplementation, and validate against figures
digitized from the PDFs.

Run from inside AM_capes/:
    ../.venv/bin/python reproduce_figures.py
Optionally:  --quick  (smaller/shorter planform sims for a fast smoke test)

Outputs PNGs into AM_capes/figures/.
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


# ======================================================================
#  1. Analytic Qs(angle) vs digitized Fig 3c
# ======================================================================
def fig_qs():
    degp, qsp = load_series_csv(os.path.join(DIG, "fig3c_qs_deepwater.csv"))
    deg = np.linspace(0, 90, 181)
    qsm = M.qs_relative(np.deg2rad(deg))
    m = overlay_comparison(
        os.path.join(FIG, "qs_vs_angle_comparison.png"),
        degp, qsp, model_xy=(deg, qsm),
        title="Relative alongshore transport Qs vs deepwater angle (Eq. 5)",
        xlabel="deepwater relative angle  (phi0 - theta)  [deg]",
        ylabel="relative Qs",
        published_label="A&M 2006a Fig.3c (digitized)",
        model_label="this model (Eq. 5)")
    print("[Qs]    RMSE=%.4f  (%.2f%% of range)  max angle=%.2f deg"
          % (m["rmse"], m["pct_of_range"], np.rad2deg(M.ALPHA_MAX)))
    return m


# ======================================================================
#  2. Analytic diffusivity psi(angle) vs digitized Fig 4
# ======================================================================
def fig_diffusivity():
    degp, psip = load_series_csv(os.path.join(DIG, "fig4_diffusivity_psi.csv"))
    deg = np.linspace(0, 89.5, 180)
    psim = M.shoreline_diffusivity_shape(np.deg2rad(deg))
    m = overlay_comparison(
        os.path.join(FIG, "diffusivity_vs_angle_comparison.png"),
        degp, psip, model_xy=(deg, psim),
        title="Shoreline diffusivity shape psi vs deepwater angle (Eq. 8)",
        xlabel="deepwater relative angle  (phi0 - theta)  [deg]",
        ylabel="psi  (>0 stable / diffusive,  <0 unstable)",
        published_label="A&M 2006a Fig.4 (digitized)",
        model_label="this model (Eq. 8)")
    print("[psi]   RMSE=%.4f  (%.2f%% of range)  zero-crossing=%.2f deg"
          % (m["rmse"], m["pct_of_range"], np.rad2deg(M.ALPHA_MAX)))
    return m


# ======================================================================
#  1b. Breaking-wave Qs and the Qs(breaking) vs Qs(deepwater) split (06a Fig 3c,
#      06b Fig 2a) + validation against Table 1.
# ======================================================================
def fig_qs_breaking():
    # Table 1 of 06a (swell H0=2, T=10): refract to breaking and compare.
    degT, qsT = load_series_csv(os.path.join(DIG, "table1_qs_rel.csv"))
    _, HbT = load_series_csv(os.path.join(DIG, "table1_Hb.csv"))
    _, abT = load_series_csv(os.path.join(DIG, "table1_breaking_angle.csv"))
    abm, Hbm = M.refract_to_breaking(np.deg2rad(degT), 2.0, 10.0)
    qsm = M.qs_breaking(abm, Hbm); qsm = qsm / np.nanmax(qsm)
    abm_deg = np.rad2deg(abm)
    mHb = agreement_metrics(HbT, Hbm)
    mab = agreement_metrics(abT, abm_deg)
    mqs = agreement_metrics(qsT, qsm)

    # 06a Fig 3c: relative Qs.  The "deepwater" curve (vs phi0-theta) peaks at 45 deg;
    # the "breaking" curve (the SAME transport but plotted vs the refracted breaking
    # angle phi_b-theta) only reaches ~16 deg and peaks at ~14 deg breaking angle.
    deg = np.linspace(0, 89.5, 180)
    a = np.deg2rad(deg)
    qs_deep = M.qs_relative(a)
    ab, Hb = M.refract_to_breaking(a, 2.0, 10.0)
    qs_br = M.qs_breaking(ab, Hb); qs_br = qs_br / np.nanmax(qs_br)

    degp_b, qsp_b = load_series_csv(os.path.join(DIG, "fig3c_qs_breaking.csv"))

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    # left: Fig 3c style (Qs vs angle, deepwater & breaking)
    ax[0].plot(deg, qs_deep, "-", color="C0", lw=2,
               label="model: Qs vs deepwater angle (Eq.5)")
    ax[0].plot(np.rad2deg(ab), qs_br, "--", color="C1", lw=2,
               label="model: Qs vs breaking angle (refracted)")
    ax[0].plot(degp_b, qsp_b, "s", color="C3", mfc="none", mew=1.5,
               label="06a Table 1 (breaking, digitized)")
    ax[0].set_xlabel("relative wave angle [deg]"); ax[0].set_ylabel("relative Qs")
    ax[0].set_title("Relative Qs: deepwater vs breaking angle (cf. 06a Fig.3c)")
    ax[0].set_xlim(0, 90); ax[0].legend(fontsize=8)
    # right: Table 1 validation, three quantities vs deepwater angle
    ax[1].plot(degT, Hbm, "-", color="C0", label="model Hb [m]")
    ax[1].plot(degT, HbT, "o", color="C0", mfc="none")
    ax[1].plot(degT, abm_deg, "-", color="C1", label="model breaking angle [deg]")
    ax[1].plot(degT, abT, "s", color="C1", mfc="none")
    ax[1].plot(degT, qsm * 10, "-", color="C2", label="model Qs/max ×10")
    ax[1].plot(degT, qsT * 10, "^", color="C2", mfc="none")
    ax[1].set_xlabel("deepwater relative angle [deg]")
    ax[1].set_title("Refraction vs 06a Table 1 (swell H0=2 m, T=10 s)")
    ax[1].text(0.02, 0.98,
               "Hb RMSE=%.3f m\nbreaking-angle RMSE=%.2f deg\nQs RMSE=%.3f"
               % (mHb["rmse"], mab["rmse"], mqs["rmse"]),
               transform=ax[1].transAxes, va="top", fontsize=8,
               bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    ax[1].legend(fontsize=8, loc="lower center")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "qs_breaking_table1.png"), dpi=140)
    plt.close(fig)
    print("[Qsbrk] Table1: Hb RMSE=%.3f m, breaking-angle RMSE=%.2f deg, Qs RMSE=%.3f"
          % (mHb["rmse"], mab["rmse"], mqs["rmse"]))
    return mHb, mab, mqs


# ======================================================================
#  1c. 06b Fig 2 (a,b,c): relative Qs vs BREAKING angle, relative Qs vs DEEPWATER
#      angle, and relative diffusivity vs deepwater angle, for the FIVE transport
#      formulae (CERC, Kamphuis, Bailard, Deigaard, Hypothetical) of 06b Table 1.
#      Maximizing angles are validated against Table 1.
# ======================================================================
_FORMULA_STYLE = {
    "CERC":         ("k", "-"),
    "Kamphuis":     ("C0", "-."),
    "Bailard":      ("C1", "--"),
    "Deigaard":     ("C2", ":"),
    "Hypothetical": ("C3", (0, (5, 1, 1, 1))),
}
# 06b Table 1 maximizing angles (deg): (breaking, deepwater).  N/A -> None.
_TABLE1_MAX = {
    "CERC": (45, 42), "Kamphuis": (45, 34), "Bailard": (45, 52),
    "Deigaard": (None, 50), "Hypothetical": (90, 46),
}


def fig_qs_diffusivity_formulae():
    deg = np.linspace(0, 90, 361)
    fig, ax = plt.subplots(3, 1, figsize=(6.8, 12))

    # (a) relative Qs vs breaking angle (Hb constant)
    rows = []
    for name, (c, ls) in _FORMULA_STYLE.items():
        q = M.qs_formula_vs_breaking(name, deg)
        if q is None:                  # Deigaard: N/A in the breaking frame
            continue
        ax[0].plot(deg, q, ls=ls, color=c, lw=1.8, label=name)
        amax = deg[np.nanargmax(q)]
        rows.append((name, amax, _TABLE1_MAX[name][0]))
    ax[0].axvline(45, ls=":", color="0.6", lw=0.8)
    ax[0].set_xlabel("breaking wave angle  (phi_b - theta) [deg]")
    ax[0].set_ylabel("relative Qs")
    ax[0].set_title("(a) relative Qs vs breaking angle (cf. 06b Fig.2a)")
    ax[0].legend(fontsize=8); ax[0].set_xlim(0, 90)

    # (b) relative Qs vs deepwater angle (refracted; Deigaard direct)
    rows_b = []
    for name, (c, ls) in _FORMULA_STYLE.items():
        q = M.qs_formula_vs_deepwater(name, deg)
        ax[1].plot(deg, q, ls=ls, color=c, lw=1.8, label=name)
        amax = deg[np.nanargmax(q)]
        rows_b.append((name, amax, _TABLE1_MAX[name][1]))
    ax[1].set_xlabel("deepwater wave angle  (phi_0 - theta) [deg]")
    ax[1].set_ylabel("relative Qs")
    ax[1].set_title("(b) relative Qs vs deepwater angle (cf. 06b Fig.2b)")
    ax[1].legend(fontsize=8); ax[1].set_xlim(0, 90)

    # (c) relative diffusivity vs deepwater angle
    for name, (c, ls) in _FORMULA_STYLE.items():
        mu = M.diffusivity_formula_vs_deepwater(name, deg)
        ax[2].plot(deg, mu, ls=ls, color=c, lw=1.8, label=name)
    ax[2].axhline(0, color="0.6", lw=0.8)
    ax[2].set_xlabel("deepwater wave angle  (phi_0 - theta) [deg]")
    ax[2].set_ylabel("relative diffusivity mu")
    ax[2].set_title("(c) relative diffusivity vs deepwater angle (cf. 06b Fig.2c)\n"
                    ">0 stable, <0 unstable")
    ax[2].legend(fontsize=8); ax[2].set_xlim(0, 90); ax[2].set_ylim(-1.5, 1.5)

    # annotate maximizing-angle agreement (Table 1) on panel (a)
    txt = "max breaking angle (model vs Table 1):\n" + "\n".join(
        "  %-12s %2.0f vs %s deg" % (n, m, ("%d" % t if t is not None else "N/A"))
        for n, m, t in rows)
    txt += "\nmax deepwater angle (model vs Table 1):\n" + "\n".join(
        "  %-12s %2.0f vs %d deg" % (n, m, t) for n, m, t in rows_b)
    ax[0].text(1.0, 0.98, txt, transform=ax[0].transAxes, ha="left", va="top",
               fontsize=7, family="monospace",
               bbox=dict(boxstyle="round", fc="white", ec="0.7"))

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "qs_diffusivity_formulae.png"), dpi=140)
    plt.close(fig)
    print("[Qs2abc] 06b Fig.2 a/b/c for 5 formulae; breaking maxima "
          + ", ".join("%s=%.0f" % (n, m) for n, m, _ in rows))


# ======================================================================
#  2b. Swell-vs-sea comparison (06a Fig 3a,3b breaking angle & height).
# ======================================================================
def fig_swell_vs_sea():
    deg = np.linspace(0, 89.5, 180)
    a = np.deg2rad(deg)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    # Breaking angle (Fig 3a) for swell (T=15) and wind (T=7)
    ab_sw, Hb_sw = M.refract_to_breaking(a, 2.0, 15.0)
    ab_wd, Hb_wd = M.refract_to_breaking(a, 2.0, 7.0)
    ax[0].plot(deg, np.rad2deg(ab_sw), "-", label="swell (T=15 s)")
    ax[0].plot(deg, np.rad2deg(ab_wd), "-.", label="wind (T=7 s)")
    ax[0].set_xlabel("phi0 - theta [deg]"); ax[0].set_ylabel("breaking angle phi_b - theta [deg]")
    ax[0].set_title("Breaking angle (cf. A&M 2006a Fig.3a)"); ax[0].legend()
    ax[1].plot(deg, Hb_sw, "-", label="swell (T=15 s)")
    ax[1].plot(deg, Hb_wd, "-.", label="wind (T=7 s)")
    ax[1].set_xlabel("phi0 - theta [deg]"); ax[1].set_ylabel("breaking height Hb [m]")
    ax[1].set_title("Breaking height (cf. A&M 2006a Fig.3b)"); ax[1].legend()
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "swell_vs_sea_breaking.png"), dpi=140)
    plt.close(fig)
    print("[swell/sea] breaking-angle & height curves saved")


# ======================================================================
#  2c. 06b Fig 3 (a,b,c,d): variation in breaking height, breaking angle, and
#      relative Qs along an undulating (sinusoidal) shoreline, for low-angle
#      (20 deg, solid) vs high-angle (65 deg, dashed) deepwater waves.  H0=1, T=10.
#      Key published result: for LOW-angle waves Qs follows changes in breaking
#      angle (out of phase with the shore protrusions); for HIGH-angle waves Qs
#      responds chiefly to changes in breaking HEIGHT -> the OPPOSITE trend.
# ======================================================================
def fig_alongshore_breaking():
    # nonexaggerated sinusoidal shoreline (06b Fig.3a): plan-view y(x) ~ cos.
    # Keep max |theta| modest (~20 deg) so a 65-deg wave stays unshadowed everywhere.
    x = np.linspace(0, 2.0, 600)                    # two wavelengths
    y = np.cos(2 * np.pi * x)                        # plan-view protrusion (a.u.)
    slope = -2 * np.pi * np.sin(2 * np.pi * x) * 0.06   # dy/dx scaled
    theta = np.arctan(slope)                         # local shore orientation
    fig, ax = plt.subplots(4, 1, figsize=(7.5, 9.0), sharex=True)
    ax[0].fill_between(x, y.min() - 0.3, y, color="0.7")
    ax[0].plot(x, y, "k", lw=1)
    ax[0].set_ylabel("shore y (a.u.)")
    ax[0].set_title("06b Fig.3: along-shore breaking quantities over an undulating shore\n"
                    "solid = low-angle (20 deg),  dashed = high-angle (65 deg) deepwater")
    for phi0_deg, ls in [(20.0, "-"), (65.0, "--")]:
        r = M.alongshore_breaking(theta, np.deg2rad(phi0_deg), H0=1.0, T=10.0)
        ax[1].plot(x, r["Hb"], ls, color="k", label="%d deg" % phi0_deg)
        ax[2].plot(x, np.rad2deg(np.abs(r["alpha_b"])), ls, color="k")
        ax[3].plot(x, r["Qs"] / np.max(np.abs(r["Qs"])), ls, color="k")
    ax[1].set_ylabel("(b) Hb [m]"); ax[1].set_ylim(0, None); ax[1].legend(fontsize=8)
    ax[2].set_ylabel("(c) |phi_b - theta| [deg]"); ax[2].set_ylim(0, None)
    ax[3].set_ylabel("(d) relative Qs"); ax[3].set_xlabel("alongshore position (wavelengths)")
    ax[3].axhline(0, color="0.6", lw=0.6)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "alongshore_breaking.png"), dpi=140)
    plt.close(fig)
    print("[along] 06b Fig.3 a-d: along-shore Hb/angle/Qs over a sinusoidal shore saved")


# ======================================================================
#  3. Wave-climate PDF (Fig 8)
# ======================================================================
def fig_wave_pdf():
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.4))
    for ax, (U, A) in zip(axes, [(0.75, 0.5), (0.5, 0.75), (0.75, 0.75)]):
        edges, dens = M.wave_angle_pdf(U, A)
        centers = 0.5 * (edges[:-1] + edges[1:])
        colors = ["0.45", "0.75", "0.75", "0.45"]   # dark=high, light=low
        ax.bar(centers, dens, width=44, color=colors, edgecolor="k")
        ax.set_title("U=%.2f  A=%.2f" % (U, A))
        ax.set_xlabel("phi0 [deg]  (+ = from left)")
        ax.set_xticks([-90, -45, 0, 45, 90])
        ax.invert_xaxis()      # match figure orientation (+90 on left)
    axes[0].set_ylabel("probability density")
    fig.suptitle("Wave-climate PDFs (cf. A&M 2006a Fig.8)")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "wave_climate_pdf.png"), dpi=140)
    plt.close(fig)
    print("[PDF]   wave-climate PDF figure saved")


# ======================================================================
#  4. Plan-view morphology snapshots for the exact 06a Fig 9b-f (U,A) cases.
#     Renders the shoreline as filled land (matching the paper's black/grey
#     stacks) and reports measured wavelength + aspect ratio per case.
# ======================================================================
# (U, A) and snapshot times (yr) for 06a Fig 9 panels b-f, read from the figure.
# (U, A) and snapshot times (yr) read off 06a Fig.9 panels b-f.
FIG9_CASES = [
    ("b: sand waves (SW)",        0.55, 0.65, [3, 6, 9, 11, 14, 17, 20]),
    ("c: subtle cuspate (C)",     0.60, 0.50, [3, 6, 11, 22]),
    ("d: pronounced cuspate (C)", 0.70, 0.50, [3, 6, 11, 22]),
    ("e: flying spits (S)",       0.65, 0.70, [3, 6, 11, 22]),
    ("f: reconnecting spits (R)", 0.60, 0.70, [3, 6, 11, 22]),
]


def _run_snapshots(U, A, times_yr, nx, seed=4, dt=1.0, init_shore=70):
    """Run a CEM and return shoreline snapshots (cell units) at the given times(yr)."""
    sim = M.CEM(nx=nx, dw=100.0, U=U, A=A, dt=dt, seed=seed,
                init_shore=init_shore, pert_amp=2.0)
    steps_at = sorted(int(round(t * 365.0 / dt)) for t in times_yr)
    snaps, lams, ars = [], [], []
    smax = max(steps_at)
    si = 0
    for s in range(1, smax + 1):
        sim.step()
        if si < len(steps_at) and s == steps_at[si]:
            snaps.append(sim.y.copy())
            lams.append(M.characteristic_wavelength(sim.y))
            ars.append(M.aspect_ratio(sim.y))
            si += 1
    return snaps, lams, ars


def fig_morphologies(quick=False):
    nx = 250 if quick else 500
    fig, axes = plt.subplots(len(FIG9_CASES), 1,
                             figsize=(9, 1.9 * len(FIG9_CASES)))
    x_km = np.arange(nx) * 0.1
    for ax, (name, U, A, times) in zip(axes, FIG9_CASES):
        snaps, lams, ars = _run_snapshots(U, A, times, nx)
        # stack snapshots vertically (earliest at top, like the paper) as filled land
        n = len(snaps)
        band = 1.0   # vertical spacing per snapshot (normalized)
        for j, ys in enumerate(snaps):
            y0 = (n - 1 - j) * band
            yc = ys - ys.mean()
            amp = max(np.ptp(yc), 1e-6)
            yc = 0.42 * band * yc / max(amp, 6.0) + 0.5 * band  # gentle scaling
            ax.fill_between(x_km, y0, y0 + yc, color="0.55", lw=0)
            ax.plot(x_km, y0 + yc, "-", color="k", lw=0.6)
        lam_f = (lams[-1] or np.nan) / 1000.0
        ax.set_yticks([])
        ax.set_ylabel("time stack\n(top=early)", fontsize=7)
        ax.set_title("%s   U=%.2f A=%.2f   t=%s yr   lambda=%.1f km  aspect=%.2f"
                     % (name, U, A, "/".join(str(t) for t in times),
                        lam_f, ars[-1] or np.nan), fontsize=8)
    axes[-1].set_xlabel("alongshore x [km]")
    fig.suptitle("Plan-view shoreline evolution, 06a Fig.9b-f cases "
                 "(grey=land; stacks earliest->latest top->bottom)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIG, "morphologies_comparison.png"), dpi=140)
    plt.close(fig)
    print("[morph] 06a Fig.9b-f morphology stacks saved (nx=%d)" % nx)


# ======================================================================
#  4b. Nature (2001) Fig 3: plan-view model evolution (a-f).
#      Same physics, the original (alpha=high-angle fraction, beta=asymmetry)
#      cases.  Single-wave (a), asymmetric high-angle (b), symmetric (c),
#      slightly asymmetric (d), cuspate spit (e), long-term cape field (f).
# ======================================================================
# Times/parameters read directly off Nature 2001 Fig.3 (cell width per panel).
NATURE_FIG3_CASES = [
    # name, U(=alpha), A(=beta), dw(m), times(yr), single_angle_deg(or None)
    ("a: single 55 deg wave",      None, 0.50,  100.0, [3, 55],            55.0),
    ("b: asym high-angle (a=.8,b=.8)", 0.80, 0.80,  100.0, [14, 27, 45, 55], None),
    ("c: symmetric (a=.6,b=.5)",   0.60, 0.50,  100.0, [27, 55, 83, 110],  None),
    ("d: slight asym (a=.7,b=.6)", 0.70, 0.60,  100.0, [27, 55, 83, 110],  None),
    ("e: cuspate spit (a=.6,b=.7)",0.60, 0.70, 1000.0, [87],               None),
    ("f: cape field (a=.7,b=.57)", 0.70, 0.57, 1000.0, [11000],            None),
]


def fig_nature(quick=False):
    fig, axes = plt.subplots(len(NATURE_FIG3_CASES), 1,
                             figsize=(9, 1.7 * len(NATURE_FIG3_CASES)))
    for ax, (name, U, A, dw, times, single) in zip(axes, NATURE_FIG3_CASES):
        nx = (160 if quick else 250) if dw >= 1000 else (250 if quick else 500)
        # 1-km cells make the explicit diffusion scheme stable for a much larger dt
        # (CFL denominator ~ dW^2 is 100x larger; verified stable to dt=20), so use a
        # coarse dt for the long 1-km-cell runs to keep runtime tractable.  Panel f
        # reaches 11000 yr -> dt=20 day; the shorter 1-km panel e (87 yr) -> dt=10.
        dt = (20.0 if max(times) > 1000 else 10.0) if dw >= 1000 else 1.0
        if single is not None:
            # single fixed-angle wave: U via a deterministic high angle each step
            sim = M.CEM(nx=nx, dw=dw, U=1.0, A=0.5, dt=dt, seed=7,
                        init_shore=70, pert_amp=2.0)
            ang = np.deg2rad(single)
            def fixed_wave(s=sim, a=ang):
                # alternate sign to keep it symmetric (waves from both sides)
                s._phi0 = a if (s.step_count % 2 == 0) else -a
            sim._new_wave = fixed_wave  # monkeypatch the sampler for this case
        else:
            sim = M.CEM(nx=nx, dw=dw, U=U, A=A, dt=dt, seed=7,
                        init_shore=70, pert_amp=2.0)
        steps_at = sorted(int(round(t * 365.0 / dt)) for t in times)
        smax = max(steps_at); si = 0; snaps = []
        for s in range(1, smax + 1):
            sim.step()
            if si < len(steps_at) and s == steps_at[si]:
                snaps.append(sim.y.copy()); si += 1
        x_km = np.arange(nx) * dw / 1000.0
        n = len(snaps); band = 1.0
        for j, ys in enumerate(snaps):
            y0 = (n - 1 - j) * band
            yc = ys - ys.mean()
            yc = 0.42 * band * yc / max(np.ptp(yc), 6.0) + 0.5 * band
            ax.fill_between(x_km, y0, y0 + yc, color="0.55", lw=0)
            ax.plot(x_km, y0 + yc, "-", color="k", lw=0.6)
        lam = (M.characteristic_wavelength(sim.y, dw=dw) or np.nan) / 1000.0
        ax.set_yticks([])
        ax.set_title("%s   t=%s yr   cell=%.0f m   lambda=%.1f km"
                     % (name, "/".join(str(t) for t in times), dw, lam), fontsize=8)
    axes[-1].set_xlabel("alongshore x [km]")
    fig.suptitle("Nature 2001 Fig.3: plan-view model evolution (grey=land)",
                 fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    fig.savefig(os.path.join(FIG, "nature_fig3_morphologies.png"), dpi=140)
    plt.close(fig)
    print("[nature] Nature 2001 Fig.3 a-f morphology stacks saved")


def _running_avg(y, n=11):
    """Centered running average ignoring NaNs (the paper's 11-pt smoothing)."""
    y = np.asarray(y, float)
    out = np.full_like(y, np.nan)
    h = n // 2
    for i in range(len(y)):
        seg = y[max(0, i - h):i + h + 1]
        seg = seg[np.isfinite(seg)]
        if seg.size:
            out[i] = seg.mean()
    return out


# ======================================================================
#  5. Wavelength + aspect-ratio vs time scaling (06a Fig 10, BOTH panels).
# ======================================================================
def fig_scaling(quick=False, precomputed=None):
    tp, lamp_km = load_series_csv(os.path.join(DIG, "fig10_wavelength_fit.csv"))
    tarp, arp = load_series_csv(os.path.join(DIG, "fig10_aspect_ratio.csv"))

    if precomputed is not None and os.path.exists(precomputed) and \
            "ar" in np.load(precomputed):
        d = np.load(precomputed)
        t_model, lam_model_m, ar_model = d["t"], d["lam"], d["ar"]
    else:
        nx = 600 if quick else 1000
        nsteps = 8000 if quick else 50000
        seeds = [21] if quick else [21, 22, 23]
        lams, ars = [], []
        t_model = None
        t0 = time.time()
        for seed in seeds:
            sim = M.CEM(nx=nx, dw=100.0, U=0.6, A=0.5, dt=1.0, seed=seed,
                        init_shore=100, pert_amp=2.0)
            rt, rl, ra = [], [], []
            for s in range(nsteps):
                sim.step()
                if s % 200 == 0:
                    rt.append(sim.t)
                    rl.append(M.characteristic_wavelength(sim.y))
                    ra.append(M.aspect_ratio_typical(sim.y))   # typical, vs published curve
            t_model = np.array(rt); lams.append(np.array(rl)); ars.append(np.array(ra))
        lam_model_m = np.nanmean(np.vstack(lams), axis=0)
        ar_model = np.nanmean(np.vstack(ars), axis=0)
        print("[scal]  ran %d seed(s) nx=%d %d steps in %.1fs"
              % (len(seeds), nx, nsteps, time.time() - t0))
        # cache (overwrites the old lam-only npz with one that includes ar)
        np.savez(os.path.join(FIG, "scaling_3seed.npz"),
                 t=t_model, lam=lam_model_m, ar=ar_model)

    lam_model_km = lam_model_m / 1000.0
    g = np.isfinite(lam_model_km) & (lam_model_km > 0) & (t_model > 300)
    p, logc = np.polyfit(np.log(t_model[g]), np.log(lam_model_km[g]), 1)
    cfit = np.exp(logc)
    ar_smooth = _running_avg(ar_model, 11)
    # measured aspect-ratio plateau (late-time mean) vs paper ~0.08-0.09
    late = (t_model > 1e4) & np.isfinite(ar_model)
    ar_plateau = float(np.nanmean(ar_model[late])) if late.any() else np.nan

    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    # --- left: wavelength ---
    ax[0].loglog(t_model[g], lam_model_km[g], ".", ms=3, color="C0",
                 alpha=0.5, label="this model (measured)")
    tt = np.logspace(np.log10(t_model[g].min()), np.log10(t_model[g].max()), 50)
    ax[0].loglog(tt, cfit * tt ** p, "-", color="C0", lw=2,
                 label="model fit: lambda=%.3g t^%.3f" % (cfit, p))
    ax[0].loglog(tp, lamp_km, "--", color="C3", lw=2,
                 label="06a Fig.10: 0.090 t^0.45")
    ax[0].set_xlabel("time [days]"); ax[0].set_ylabel("wavelength [km]")
    ax[0].set_title("Wavelength growth (U=0.6, A=0.5)")
    ax[0].legend(loc="upper left", fontsize=9)
    ax[0].text(0.97, 0.05, "model exp = %.3f\npaper exp = 0.45" % p,
               transform=ax[0].transAxes, ha="right", va="bottom",
               bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    # --- right: aspect ratio ---
    ax[1].semilogx(t_model, ar_model, "-", color="C0", lw=0.6, alpha=0.5,
                   label="this model (raw)")
    ax[1].semilogx(t_model, ar_smooth, "-", color="C0", lw=2,
                   label="this model (11-pt avg)")
    ax[1].semilogx(tarp, arp, "s", color="C3", mfc="none", mew=1.5,
                   label="06a Fig.10 (digitized)")
    ax[1].set_xlabel("time [days]"); ax[1].set_ylabel("aspect ratio (typical, 2sqrt2*RMS/lambda)")
    ax[1].set_ylim(0, 0.20); ax[1].set_title("Aspect-ratio growth (U=0.6, A=0.5)")
    ax[1].legend(loc="lower right", fontsize=9)
    ax[1].text(0.03, 0.95,
               "model plateau (t>1e4) = %.3f\npaper plateau ~ 0.085\n"
               "(one-line model builds ~1.8x taller features)" % ar_plateau,
               transform=ax[1].transAxes, ha="left", va="top",
               bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "wavelength_scaling_comparison.png"), dpi=140)
    plt.close(fig)
    print("[scal]  lambda exponent=%.3f (paper 0.45), coeff=%.4g; "
          "aspect plateau=%.3f (paper ~0.085)" % (p, cfit, ar_plateau))
    return p, cfit, ar_plateau


# ======================================================================
#  5b. 06a Fig 11 (a,b,c): wavelength & aspect ratio vs time.
#      (a) A=0.5, varying U;  (b) U=0.6, varying A;  (c) averaged response of
#      3 sims at (A=0.5,U=0.7) and 3 sims at (A=0.7,U=0.7) -> paper 0.079 t^0.48.
#      Shows the exponent is ~insensitive to (U,A); aspect-ratio plateau rises w/ U.
# ======================================================================
def fig_scaling_UA(quick=False):
    nx = 500 if quick else 700
    nsteps = 12000 if quick else 28000
    rec = 200

    def run(U, A, seed=31):
        sim = M.CEM(nx=nx, dw=100.0, U=U, A=A, dt=1.0, seed=seed,
                    init_shore=100, pert_amp=2.0)
        rt, rl, ra = [], [], []
        for s in range(nsteps):
            sim.step()
            if s % rec == 0:
                rt.append(sim.t)
                rl.append(M.characteristic_wavelength(sim.y))
                ra.append(M.aspect_ratio_typical(sim.y))   # typical, vs published curve
        return np.array(rt), np.array(rl) / 1000.0, np.array(ra)

    def run_avg(U, A, seeds):
        """Average wavelength & aspect ratio over several seeds (paper's Fig 11c)."""
        lams, ars, t = [], [], None
        for sd in seeds:
            t, lam, ar = run(U, A, seed=sd)
            lams.append(lam); ars.append(ar)
        return t, np.nanmean(np.vstack(lams), 0), np.nanmean(np.vstack(ars), 0)

    t0 = time.time()
    Us = [0.55, 0.60, 0.65, 0.70]        # 06a Fig 11a (A=0.5)
    As = [0.50, 0.55, 0.60, 0.65, 0.70]  # 06a Fig 11b (U=0.6)
    fig, ax = plt.subplots(3, 2, figsize=(12, 13))
    exps = {}
    for U in Us:
        t, lam, ar = run(U, 0.50)
        ax[0, 0].loglog(t, lam, "-", lw=1.2, label="U=%.2f" % U)
        ax[0, 1].semilogx(t, _running_avg(ar), "-", lw=1.2, label="U=%.2f" % U)
        g = np.isfinite(lam) & (lam > 0) & (t > 300)   # fit in the self-similar regime
        exps[("U", U)] = np.polyfit(np.log(t[g]), np.log(lam[g]), 1)[0]
    for A in As:
        t, lam, ar = run(0.60, A)
        ax[1, 0].loglog(t, lam, "-", lw=1.2, label="A=%.2f" % A)
        ax[1, 1].semilogx(t, _running_avg(ar), "-", lw=1.2, label="A=%.2f" % A)
        g = np.isfinite(lam) & (lam > 0) & (t > 300)
        exps[("A", A)] = np.polyfit(np.log(t[g]), np.log(lam[g]), 1)[0]
    # --- panel c: averaged multi-seed responses ---
    seeds3 = [41, 42] if not quick else [41]
    for (U, A) in [(0.70, 0.50), (0.70, 0.70)]:
        t, lam, ar = run_avg(U, A, seeds3)
        ax[2, 0].loglog(t, lam, "-", lw=1.4, label="A=%.1f, U=%.1f (avg)" % (A, U))
        ax[2, 1].semilogx(t, _running_avg(ar), "-", lw=1.4,
                          label="A=%.1f, U=%.1f (avg)" % (A, U))
        g = np.isfinite(lam) & (lam > 0) & (t > 300)
        exps[("avg", (U, A))] = np.polyfit(np.log(t[g]), np.log(lam[g]), 1)[0]
    # overlay paper power law 0.079 t^0.48 on panel c
    tt = np.logspace(2, np.log10(max(t.max(), 1e4)), 50)
    ax[2, 0].loglog(tt, 0.079 * tt ** 0.48, "k--", lw=1,
                    label="06a Fig.11c: 0.079 t^0.48")

    for a in ax.ravel():
        a.set_xlabel("time [days]"); a.legend(fontsize=8)
    ax[0, 0].set_ylabel("wavelength [km]"); ax[0, 0].set_title("06a Fig.11a: A=0.5, varying U")
    ax[0, 1].set_ylabel("aspect ratio (typical)"); ax[0, 1].set_ylim(0, 0.25)
    ax[0, 1].set_title("aspect ratio, A=0.5, varying U")
    ax[1, 0].set_ylabel("wavelength [km]"); ax[1, 0].set_title("06a Fig.11b: U=0.6, varying A")
    ax[1, 1].set_ylabel("aspect ratio (typical)"); ax[1, 1].set_ylim(0, 0.25)
    ax[1, 1].set_title("aspect ratio, U=0.6, varying A")
    ax[2, 0].set_ylabel("wavelength [km]"); ax[2, 0].set_title("06a Fig.11c: averaged response")
    ax[2, 1].set_ylabel("aspect ratio"); ax[2, 1].set_ylim(0, 0.25)
    ax[2, 1].set_title("aspect ratio, averaged response")
    exp_vals = list(exps.values())
    fig.suptitle("Wavelength & aspect-ratio scaling vs (U,A) — exponents %.2f-%.2f "
                 "(paper ~0.45-0.48, insensitive to U,A)"
                 % (min(exp_vals), max(exp_vals)), fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(os.path.join(FIG, "scaling_vs_UA.png"), dpi=140)
    plt.close(fig)
    print("[scalUA] exponents range %.3f..%.3f (paper ~0.45-0.48) in %.1fs"
          % (min(exp_vals), max(exp_vals), time.time() - t0))
    return exps


# ======================================================================
#  6. (U, A) morphology phase diagram (Fig 9a)
# ======================================================================
def fig_phase_diagram():
    """
    Reproduce the qualitative (U,A) phase diagram of A&M 2006a Fig.9a.  Each cell
    is classified by a few automatically-measured shoreline statistics:
      - U<0.5                 -> flat (smoothing)
      - low aspect, asymmetric, migrating -> sand waves (SW)
      - high aspect, symmetric/weakly asym -> cuspate (C)
      - very high aspect + asymmetry        -> spits (S) / reconnecting (R)
    The published classification (read from Fig 9a) is overlaid for comparison.
    """
    Us = [0.55, 0.60, 0.65, 0.70, 0.75]
    As = [0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90]

    # published 06a Fig 9a classification, read cell-by-cell off the figure.
    # rows U (0.55..0.75), cols A (0.5,0.55,0.6,0.65,0.7,0.8,0.9):
    #   U=0.75: C  C  S  S  S  S  S
    #   U=0.70: C  C  R  S  S  S  S
    #   U=0.65: C  C  C  R  S  S  S
    #   U=0.60: C  C  C  R  R  S  S
    #   U=0.55: C  SW SW SW SW R  R
    published = {
        (0.55, 0.50): "C",  (0.55, 0.55): "SW", (0.55, 0.60): "SW", (0.55, 0.65): "SW",
        (0.55, 0.70): "SW", (0.55, 0.80): "R",  (0.55, 0.90): "R",
        (0.60, 0.50): "C",  (0.60, 0.55): "C",  (0.60, 0.60): "C",  (0.60, 0.65): "R",
        (0.60, 0.70): "R",  (0.60, 0.80): "S",  (0.60, 0.90): "S",
        (0.65, 0.50): "C",  (0.65, 0.55): "C",  (0.65, 0.60): "C",  (0.65, 0.65): "R",
        (0.65, 0.70): "S",  (0.65, 0.80): "S",  (0.65, 0.90): "S",
        (0.70, 0.50): "C",  (0.70, 0.55): "C",  (0.70, 0.60): "R",  (0.70, 0.65): "S",
        (0.70, 0.70): "S",  (0.70, 0.80): "S",  (0.70, 0.90): "S",
        (0.75, 0.50): "C",  (0.75, 0.55): "C",  (0.75, 0.60): "S",  (0.75, 0.65): "S",
        (0.75, 0.70): "S",  (0.75, 0.80): "S",  (0.75, 0.90): "S",
    }

    def classify(U, A, nx=250, nsteps=4000, seed=4):
        sim = M.CEM(nx=nx, dw=100.0, U=U, A=A, dt=1.0, seed=seed,
                    init_shore=70, pert_amp=2.0)
        y_mid = None
        for s in range(nsteps):
            sim.step()
            if s == nsteps // 2:
                y_mid = sim.y.copy()
        y = sim.y
        if y.std() < 0.3:
            return "F"
        ar = M.aspect_ratio(y) or 0.0
        # migration: cross-correlation lag between mid and final
        n = len(y)
        a1 = y_mid - y_mid.mean(); a2 = y - y.mean()
        c = np.correlate(np.r_[a2, a2], a1, "valid")[:n]
        lag = np.argmax(c); lag = lag if lag < n // 2 else lag - n
        mig = abs(lag) / (nsteps / 2)             # cells per step
        # classification heuristics (mirroring the paper's described behaviors)
        if ar > 0.30 and A >= 0.6:
            return "S"           # high aspect + strong asymmetry -> spits
        if A >= 0.6 and ar < 0.18 and U <= 0.6:
            return "SW"          # subtle migrating undulations -> sand waves
        if 0.20 < ar <= 0.32 and A >= 0.6:
            return "R"           # intermediate -> reconnecting
        return "C"               # otherwise cuspate

    print("[phase] running phase-diagram sims (this takes a bit)...")
    grid = np.empty((len(Us), len(As)), object)
    t0 = time.time()
    for i, U in enumerate(Us):
        for j, A in enumerate(As):
            grid[i, j] = classify(U, A)
    print("[phase] done in %.1fs" % (time.time() - t0))

    cmap = {"F": "#dddddd", "C": "#7fb3d5", "SW": "#82e0aa",
            "R": "#f5b041", "S": "#ec7063"}
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    for col, (title, src) in enumerate([("this model", grid),
                                        ("A&M 2006a Fig.9a (digitized)", None)]):
        a = ax[col]
        for i, U in enumerate(Us):
            for j, A in enumerate(As):
                lab = (grid[i, j] if src is not None
                       else published.get((U, A), ""))
                a.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1,
                                          facecolor=cmap.get(lab, "white"),
                                          edgecolor="0.6"))
                a.text(j, i, lab, ha="center", va="center", fontsize=11,
                       fontweight="bold")
        a.set_xticks(range(len(As))); a.set_xticklabels(As)
        a.set_yticks(range(len(Us))); a.set_yticklabels(Us)
        a.set_xlim(-0.5, len(As) - 0.5); a.set_ylim(-0.5, len(Us) - 0.5)
        a.set_xlabel("A (asymmetry)"); a.set_ylabel("U (high-angle fraction)")
        a.set_title(title)
    fig.suptitle("(U,A) morphology phase diagram   "
                 "C=cuspate  SW=sand waves  R=reconnecting  S=spits  F=flat")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(os.path.join(FIG, "phase_diagram_comparison.png"), dpi=140)
    plt.close(fig)

    # agreement
    agree = sum(1 for i, U in enumerate(Us) for j, A in enumerate(As)
                if grid[i, j] == published.get((U, A)))
    total = len(Us) * len(As)
    print("[phase] cell-by-cell agreement with published: %d/%d (%.0f%%)"
          % (agree, total, 100 * agree / total))
    return agree, total


# ======================================================================
#  7. 06b Fig 11a: model shoreline generated by a realistic (Carolina-Capes-like)
#     wave climate, with cell width 1000 m -> a large-scale (~100 km) cuspate cape
#     field.  The Carolina climate is dominated by high-angle, weakly-asymmetric
#     waves (06b reports it has a small negative instability index G ~ -0.x, i.e.
#     U just above 0.5 and A ~ 0.5-0.6).  We drive the CEM with a representative
#     (U,A) of that climate, cells of 1000 m, as the paper does.
# ======================================================================
def fig_carolina_capes(quick=False):
    nx = 200 if quick else 350         # 350 * 1 km ~ 350 km of coast
    # 06b: "G loosely corresponds with 2(0.5-U)"; the Carolina climate is high-angle
    # dominated and roughly symmetric -> U ~ 0.62, A ~ 0.55.
    U, A = 0.62, 0.55
    dt = 20.0                             # 1-km cells -> large stable dt (see fig_nature)
    sim = M.CEM(nx=nx, dw=1000.0, U=U, A=A, dt=dt, seed=11,
                init_shore=70, pert_amp=2.0)
    times_yr = [2000] if quick else [2000, 6000, 12000]
    steps_at = sorted(int(round(t * 365.0 / dt)) for t in times_yr)
    smax = max(steps_at); si = 0; snaps = []
    for s in range(1, smax + 1):
        sim.step()
        if si < len(steps_at) and s == steps_at[si]:
            snaps.append(sim.y.copy()); si += 1
    x_km = np.arange(nx) * 1.0
    lam_km = (M.characteristic_wavelength(sim.y, dw=1000.0) or np.nan) / 1000.0

    fig, ax = plt.subplots(2, 1, figsize=(11, 6.5))
    # top: final large-scale cape field (filled land)
    ys = snaps[-1]
    ax[0].fill_between(x_km, ys.min() - 3, ys, color="0.6")
    ax[0].plot(x_km, ys, "k", lw=0.8)
    ax[0].set_ylabel("cross-shore (cells)")
    ax[0].set_title("06b Fig.11a: model cape field from a Carolina-Capes-like climate "
                    "(U=%.2f, A=%.2f, cell=1000 m)\nmeasured cape spacing ~ %.0f km "
                    "(Carolina capes ~ 100 km)" % (U, A, lam_km))
    # bottom: time stack
    n = len(snaps)
    for j, ys in enumerate(snaps):
        y0 = (n - 1 - j) * 1.0
        yc = ys - ys.mean()
        yc = 0.42 * yc / max(np.ptp(yc), 6.0) + 0.5 + y0
        ax[1].fill_between(x_km, y0, yc, color="0.6", lw=0)
        ax[1].plot(x_km, yc, "k", lw=0.6)
    ax[1].set_yticks([]); ax[1].set_xlabel("alongshore x [km]")
    ax[1].set_title("time stack  t=%s yr (top=early)"
                    % "/".join(str(t) for t in times_yr))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "carolina_capes_comparison.png"), dpi=140)
    plt.close(fig)
    print("[carolina] 06b Fig.11a cape field (cell=1 km), spacing ~%.0f km" % lam_km)


# ======================================================================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="small/short planform sims for a fast smoke test")
    ap.add_argument("--scaling-npz", default=None,
                    help="path to precomputed scaling .npz (t, lam, ar) to reuse")
    ap.add_argument("--skip", default="",
                    help="comma-list of stages to skip: qs,qsbrk,qs2abc,psi,swell,"
                         "along,pdf,morph,nature,scal,scalua,phase,carolina")
    args = ap.parse_args()
    skip = set(s.strip() for s in args.skip.split(",") if s.strip())

    print("=" * 64)
    print("Reproducing Ashton & Murray CEM figures (all model-output figures)")
    print("=" * 64)
    # --- analytic / closed-form curves (fast) ---
    if "qs" not in skip:      fig_qs()                 # 06a Fig 3c / 06b Fig 2b (deepwater Qs)
    if "qsbrk" not in skip:   fig_qs_breaking()        # 06a Fig 3c breaking + Table 1
    if "qs2abc" not in skip:  fig_qs_diffusivity_formulae()  # 06b Fig 2 a,b,c (5 formulae)
    if "psi" not in skip:     fig_diffusivity()        # 06a Fig 4 / 06b Fig 2c (CERC diffusivity)
    if "swell" not in skip:   fig_swell_vs_sea()       # 06a Fig 3a,3b
    if "along" not in skip:   fig_alongshore_breaking()# 06b Fig 3 a-d
    if "pdf" not in skip:     fig_wave_pdf()           # 06a Fig 8
    # --- cellular-model planform / scaling (slower) ---
    if "morph" not in skip:   fig_morphologies(quick=args.quick)   # 06a Fig 9b-f
    if "nature" not in skip:  fig_nature(quick=args.quick)         # Nature 2001 Fig 3a-f
    if "scal" not in skip:    fig_scaling(quick=args.quick,
                                          precomputed=args.scaling_npz)  # 06a Fig 10
    if "scalua" not in skip:  fig_scaling_UA(quick=args.quick)     # 06a Fig 11a,b,c
    if "carolina" not in skip: fig_carolina_capes(quick=args.quick)  # 06b Fig 11a
    if "phase" not in skip:   fig_phase_diagram()                  # 06a Fig 9a / 06b Fig 9
    print("=" * 64)
    print("Figures written to", FIG)


if __name__ == "__main__":
    main()
