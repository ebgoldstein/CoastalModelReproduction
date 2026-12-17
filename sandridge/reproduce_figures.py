"""
Reproduce ALL model-generated figures of Calvete et al. (2001), JGR-Oceans 106(C5),
9311-9325, and compare against data/panels digitized from the paper.

Run from inside sandridge/:
    ../.venv/bin/python reproduce_figures.py

FIGURE INVENTORY (the paper has 8 numbered figures + Fig B1):
    Fig 1  -- observational North Sea bathymetry map .................. SKIP (not model)
    Fig 2  -- schematic of geometry / coordinate system .............. SKIP (schematic)
    Fig 3  -- contour of largest growth Omega_r(k, alpha), STORM b=1 .. fig3_*.png
    Fig 4  -- dispersion Omega_r(k) and migration c(k), 5 alphas, b=1 . fig4_*.png
    Fig 5  -- preferred-mode 2-D bed patterns + velocity, STORM (a,b,c) fig5_*.png
    Fig 6  -- contour of max growth Omega_r(k, alpha), FAIR WX b=0 .... fig6_*.png
    Fig 7  -- preferred-mode 2-D patterns + velocity, FAIR WX (a,b,c,d) fig7_*.png
    Fig 8  -- contour of max growth Omega_r(k, beta), Dutch a=-0.44 ... fig8_*.png
    Fig B1 -- schematic of trapped-ridge physical mechanism ........... SKIP (schematic)

Each model figure is written to figures/<fig>_comparison.png with the published panel or
digitized curve overlaid/adjacent, plus a quantitative metric (RMSE for the Omega_r(k)/
c(k) curves and the digitized contour loci; preferred-wavelength / growth / migration for
the eigenmode pattern panels).

Resolution: the contour sweeps use Nx=61, Nt=8, matching the paper's stated "60
collocation points and 3 Fourier modes" (p.9316) -- this is both faithful and fast.
Dispersion/pattern work uses a finer Nx=121, Nt=12. Total runtime ~2-3 min (printed).
"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

from tools.digitize import load_series_csv
from tools.validate import agreement_metrics, model_on_published_x

import model
from model import (Params, dispersion, preferred_mode, preferred_k,
                   mode_fields, wavelength_km, efolding_years, migration_m_per_yr)

HERE = os.path.dirname(__file__)
FIGDIR = os.path.join(HERE, "figures")
DIGDIR = os.path.join(HERE, "digitized")
os.makedirs(FIGDIR, exist_ok=True)

# alpha line styles roughly matching the paper's Fig 4 legend
ALPHA_STYLE = {-0.8: ("C0", "-"),
               -0.4: ("C1", ":"),
                0.0: ("C2", (0, (6, 3))),
                0.4: ("C3", "-."),
                0.8: ("C4", (0, (3, 1, 1, 1, 1, 1)))}

# resolution: fine for dispersion/patterns, coarse-but-faithful for the 2-D sweeps
NX, NT = 121, 12
NX_SWEEP, NT_SWEEP = 61, 8


def _log(msg):
    print(msg, flush=True)


def _imshow_published(ax, png_name, title):
    """Show a digitized published figure panel-block image on an axes (no axes ticks)."""
    path = os.path.join(DIGDIR, png_name)
    if os.path.exists(path):
        ax.imshow(mpimg.imread(path))
        ax.set_title(title, fontsize=9)
    else:
        ax.text(0.5, 0.5, f"(missing {png_name})", ha="center", va="center")
    ax.axis("off")


# ==================================================================================
# Fig 4 -- dispersion Omega_r(k) and migration c(k) for 5 alphas (storm)
# ==================================================================================
def fig4_dispersion():
    t0 = time.time()
    ks = np.linspace(0.5, 20, 70)
    results = {}
    fig, (axg, axc) = plt.subplots(1, 2, figsize=(12, 5))
    for al, (color, ls) in ALPHA_STYLE.items():
        p = Params(beta=1.0, alpha=al, a=1.0, Nx=NX, Nt=NT)
        g, c = dispersion(p, ks)
        axg.plot(ks, g, color=color, ls=ls, lw=1.8, label=f"model  α={al}")
        axc.plot(ks, c, color=color, ls=ls, lw=1.8, label=f"model  α={al}")
        gf = os.path.join(DIGDIR, f"fig4_growth_alpha{al}.csv")
        cf = os.path.join(DIGDIR, f"fig4_migration_alpha{al}.csv")
        if os.path.exists(gf):
            kp, gp = load_series_csv(gf)
            axg.plot(kp, gp, "o", color=color, mfc="none", mew=1.3, ms=5)
            gm = model_on_published_x(kp, ks, g)
            results[("growth", al)] = agreement_metrics(gp, gm, data_range=0.12)
        if os.path.exists(cf):
            kp, cp = load_series_csv(cf)
            axc.plot(kp, cp, "o", color=color, mfc="none", mew=1.3, ms=5)
            cm = model_on_published_x(kp, ks, c)
            results[("mig", al)] = agreement_metrics(cp, cm, data_range=2.0)
    axg.set_xlabel("alongshore wavenumber  k"); axg.set_ylabel(r"growth rate  $\Omega_r$")
    axg.set_title("Fig 4 (left): growth rate, storm (β=1)")
    axg.set_ylim(0, 0.12); axg.set_xlim(0, 20); axg.legend(fontsize=8)
    axc.set_xlabel("alongshore wavenumber  k"); axc.set_ylabel("migration speed  c")
    axc.set_title("Fig 4 (right): migration speed, storm (β=1)")
    axc.set_ylim(-1.0, 1.0); axc.set_xlim(0, 20); axc.legend(fontsize=8)
    axc.axhline(0, color="0.7", lw=0.6)
    fig.suptitle("Calvete et al. (2001) Fig 4 — lines: this model;  open circles: digitized",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIGDIR, "fig4_dispersion_comparison.png")
    fig.savefig(out, dpi=140); plt.close(fig)
    _log(f"  [Fig4] wrote {os.path.basename(out)}   ({time.time()-t0:.0f}s)")
    return results


# ==================================================================================
# Fig 3 / 6 / 8 -- max-growth contour maps  (with locus computed from same grid)
# ==================================================================================
def _sweep_field(param_fn, axis_vals, ks):
    """Growth field F[i,:]=Omega_r(ks) for each axis value, plus per-row preferred-k.
    The locus is read off the SAME grid (parabolic peak refine) -- no redundant sweep."""
    F = np.empty((len(axis_vals), len(ks)))
    kstar = np.empty(len(axis_vals))
    for i, v in enumerate(axis_vals):
        p = param_fn(v)
        g, _ = dispersion(p, ks)
        F[i, :] = g
        j = int(np.argmax(g))
        kk = ks[j]
        if 0 < j < len(ks) - 1:
            y0, y1, y2 = g[j - 1], g[j], g[j + 1]
            d = (y0 - 2 * y1 + y2)
            if abs(d) > 1e-30:
                kk = ks[j] + 0.5 * (ks[j] - ks[j - 1]) * (y0 - y2) / d
        kstar[i] = kk
    # mask the locus where the row is essentially stable (k* ill-defined in the
    # zero-growth band) -- threshold at 8% of the whole-field positive maximum.
    thr = 0.08 * max(F.max(), 1e-12)
    kstar[F.max(axis=1) < thr] = np.nan
    return F, kstar


def _contour_compare(out, F, kstar, ks, axis_vals, axis_name, levels, pub_png,
                     locus_csv, dutch_line, title, locus_label):
    """Two-panel: published block (left) + model contour with locus overlay (right)."""
    fig, (axp, ax) = plt.subplots(1, 2, figsize=(13.5, 5.6),
                                  gridspec_kw=dict(width_ratios=[1, 1.15]))
    _imshow_published(axp, pub_png, "Calvete et al. (2001) — published")

    Fc = np.clip(F, 0, None)
    cs = ax.contour(ks, axis_vals, Fc, levels=levels, colors="k", linewidths=0.8)
    ax.clabel(cs, fmt="%.3f", fontsize=7)
    pc = ax.pcolormesh(ks, axis_vals, Fc, shading="auto", cmap="viridis")
    fig.colorbar(pc, ax=ax, label=r"max growth rate  $\Omega_r$")
    ax.plot(kstar, axis_vals, "w.-", lw=1.3, ms=4, label="locus of max growth (model)")

    metric_txt = ""
    if locus_csv and os.path.exists(os.path.join(DIGDIR, locus_csv)):
        ad, kd = load_series_csv(os.path.join(DIGDIR, locus_csv))
        ax.plot(kd, ad, "ro", mfc="none", mew=1.5, ms=6, label=locus_label)
        km = model_on_published_x(ad, axis_vals, kstar)
        good = np.isfinite(km) & np.isfinite(kd)
        if good.sum():
            m = agreement_metrics(kd[good], km[good], data_range=float(np.ptp(kd[good]) or 1))
            metric_txt = f"locus RMSE(k*) = {m['rmse']:.2f}  ({m['pct_of_range']:.0f}% of range)"
    if dutch_line is not None:
        ax.axhline(dutch_line, color="orange", lw=0.9, ls=":")
    ax.set_xlabel("k"); ax.set_ylabel(axis_name)
    ax.set_xlim(0, 20); ax.set_ylim(axis_vals[0], axis_vals[-1])
    ax.set_title(title + (("\n" + metric_txt) if metric_txt else ""), fontsize=9)
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(out, dpi=140); plt.close(fig)
    return metric_txt


def fig3_kalpha():
    t0 = time.time()
    ks = np.linspace(0.5, 20, 34)
    alphas = np.linspace(-1.0, 1.0, 33)
    F, kstar = _sweep_field(
        lambda al: Params(beta=1.0, alpha=al, a=1.0, Nx=NX_SWEEP, Nt=NT_SWEEP), alphas, ks)
    out = os.path.join(FIGDIR, "fig3_kalpha_comparison.png")
    mt = _contour_compare(out, F, kstar, ks, alphas, "α",
                          [0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12],
                          "fig3_published.png", "fig3_locus_kpref_vs_alpha.csv",
                          -0.44, "Fig 3: max growth (k, α), storm (β=1)",
                          "preferred k (paper Fig4/text)")
    _log(f"  [Fig3] wrote {os.path.basename(out)}   {mt}   ({time.time()-t0:.0f}s)")


def fig6_kalpha_fair():
    t0 = time.time()
    ks = np.linspace(0.5, 20, 34)
    alphas = np.linspace(-1.0, 1.0, 33)
    F, kstar = _sweep_field(
        lambda al: Params(beta=0.0, alpha=al, a=1.0, Nx=NX_SWEEP, Nt=NT_SWEEP), alphas, ks)
    # paper normalizes fair-weather growth so alpha=0 <-> 1 (e-folding 750 yr); our raw
    # Omega_r is on the same morphological scale (eps folded in), so we compare STRUCTURE
    # (symmetry about alpha=0, low-k preference) + locus, not absolute contour labels.
    fmax = max(F.max(), 1e-9)
    levels = list(np.round(np.linspace(0.12, 0.95, 6) * fmax, 4))
    out = os.path.join(FIGDIR, "fig6_kalpha_fair_comparison.png")
    mt = _contour_compare(out, F, kstar, ks, alphas, "α", levels,
                          "fig6_published.png", "fig6_locus_kpref_vs_alpha.csv",
                          None, "Fig 6: max growth (k, α), fair weather (β=0)\n"
                          "structure compared (paper rescales α=0→1); ~symmetric about α=0",
                          "regime k (paper text)")
    _log(f"  [Fig6] wrote {os.path.basename(out)}   {mt}   ({time.time()-t0:.0f}s)")


def fig8_kbeta():
    t0 = time.time()
    ks = np.linspace(0.5, 20, 34)
    betas = np.linspace(0.0, 1.0, 26)
    F, kstar = _sweep_field(
        lambda b: Params(beta=b, alpha=-0.44, a=1.0, Nx=NX_SWEEP, Nt=NT_SWEEP), betas, ks)
    out = os.path.join(FIGDIR, "fig8_kbeta_comparison.png")
    mt = _contour_compare(out, F, kstar, ks, betas, "β (storm fraction)",
                          [0.0, 0.02, 0.04, 0.06, 0.08],
                          "fig8_published.png", "fig8_locus_kpref_vs_beta.csv",
                          None, "Fig 8: max growth (k, β), Dutch shelf (α=-0.44)",
                          "preferred k (paper)")
    _log(f"  [Fig8] wrote {os.path.basename(out)}   {mt}   ({time.time()-t0:.0f}s)")


# ==================================================================================
# Fig 5 / 7 -- preferred-mode 2-D bed patterns (+ tidally averaged velocity vectors)
# ==================================================================================
def _plot_pattern(ax, m, k, xmax, title, n_periods=2, n_y=22, quiv=True):
    """Bed crests (solid) / pools (dashed) as Re[h(x) exp(i k y)] with the perturbed
    tidally-averaged velocity (ubar,vbar) as arrows. Cross-shore=x, alongshore=y."""
    x, h, ubar, vbar = m["x"], m["h"], m["ubar"], m["vbar"]
    mask = x <= xmax
    xc, hc, uc, vc = x[mask], h[mask], ubar[mask], vbar[mask]
    ip = int(np.argmax(np.abs(hc)))
    ph = np.exp(-1j * np.angle(hc[ip]))
    hc, uc, vc = hc * ph, uc * ph, vc * ph
    Ly = n_periods * 2 * np.pi / k
    y = np.linspace(0, Ly, 220)
    X, Y = np.meshgrid(xc, y, indexing="ij")
    bed = np.real(hc[:, None] * np.exp(1j * k * Y))
    bmax = np.max(np.abs(bed)) or 1.0
    lv = np.linspace(-bmax, bmax, 13)
    ax.contour(X, Y, bed, levels=lv[lv > 0], colors="k", linewidths=0.7)
    ax.contour(X, Y, bed, levels=lv[lv < 0], colors="k", linewidths=0.7, linestyles="dashed")
    if quiv:
        yq = np.linspace(0, Ly, n_y)
        xq = xc[::max(1, len(xc) // 14)]
        Xq, Yq = np.meshgrid(xq, yq, indexing="ij")
        uq = np.interp(xq, xc, uc.real) + 1j * np.interp(xq, xc, uc.imag)
        vq = np.interp(xq, xc, vc.real) + 1j * np.interp(xq, xc, vc.imag)
        ph_y = np.exp(1j * k * Yq)
        U = np.real(uq[:, None] * ph_y)
        Vv = np.real(vq[:, None] * ph_y)
        ax.quiver(Xq, Yq, U, Vv, color="0.35", scale_units="xy", width=0.004, pivot="mid")
    ax.set_xlabel("cross-shore  x"); ax.set_ylabel("alongshore  y")
    ax.set_title(title, fontsize=9)
    ax.set_xlim(0, xmax)


def fig5_patterns():
    """Fig 5: storm (β=1) preferred-mode bed patterns at the paper's stated (α,k):
    (a) α=-0.4 k=4.8 (SFCR); (b) α=0 k=2.6; (c) α=0.4 k=1.6."""
    t0 = time.time()
    cases = [(-0.4, 4.8, 1.6, "(a) β=1  α=-0.4  k=4.8  (SFCR)"),
             (0.0, 2.6, 1.6, "(b) β=1  α=0  k=2.6"),
             (0.4, 1.6, 1.6, "(c) β=1  α=0.4  k=1.6")]
    fig = plt.figure(figsize=(15, 5.6))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.25, 1, 1, 1])
    axp = fig.add_subplot(gs[0, 0])
    _imshow_published(axp, "fig5_published_all.png",
                      "Calvete (2001) Fig 5 — published (a,b,c)")
    info = []
    for j, (al, k, xmax, ttl) in enumerate(cases):
        ax = fig.add_subplot(gs[0, j + 1])
        p = Params(beta=1.0, alpha=al, a=1.0, Nx=NX, Nt=NT)
        m = mode_fields(p, k)
        _plot_pattern(ax, m, k, xmax,
                      ttl + f"\nΩ_r={m['growth']:.4f}  c={m['migration']:.3f}")
        info.append((al, k, m["growth"], m["migration"]))
    fig.suptitle("Calvete et al. (2001) Fig 5 — storm preferred-mode patterns "
                 "(solid=bars, dashed=pools, arrows=perturbed tidal-mean velocity)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIGDIR, "fig5_patterns_comparison.png")
    fig.savefig(out, dpi=140); plt.close(fig)
    _log(f"  [Fig5] wrote {os.path.basename(out)}   ({time.time()-t0:.0f}s)")
    return info


def _offshore_mode(p, k, n_ranks=8):
    """Among the n_ranks fastest modes at (p,k), pick the one most concentrated on the
    OUTER shelf (x>1) -- the offshore tidal-bank / friction-bar branch (Fig 7c,d)."""
    best = None
    for r in range(n_ranks):
        m = mode_fields(p, k, mode_select=r)
        amp = np.abs(m["h"]); x = m["x"]
        outer = amp[x > 1.0].sum() / (amp.sum() + 1e-30)
        if best is None or outer > best[0]:
            best = (outer, m, x[int(np.argmax(amp))])
    _, m, xpk = best
    m = dict(m); m["xmax"] = min(p.Lx, max(2.0, xpk + 3.0))
    return m


def fig7_patterns():
    """Fig 7: fair weather (β=0) preferred-mode patterns:
    (a) α=-0.8 k=2.8 (Coriolis bar); (b) α=0 k=10 (trapped tidal ridge);
    (c) α=0 k=10 (offshore tidal sand bank); (d) α=-0.4 k=7.6 (friction-induced bar)."""
    t0 = time.time()
    fig = plt.figure(figsize=(15, 9))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.2, 1, 1])
    axp = fig.add_subplot(gs[:, 0])
    _imshow_published(axp, "fig7_published_all.png",
                      "Calvete (2001) Fig 7 — published (a,b,c,d)")
    info = []
    p = Params(beta=0.0, alpha=-0.8, a=1.0, Nx=NX, Nt=NT)
    m = mode_fields(p, 2.8)
    ax = fig.add_subplot(gs[0, 1])
    _plot_pattern(ax, m, 2.8, 5.0, f"(a) β=0 α=-0.8 k=2.8 (Coriolis bar)\nΩ_r={m['growth']:.4f}")
    info.append(("a", -0.8, 2.8, m["growth"]))

    p = Params(beta=0.0, alpha=0.0, a=1.0, Nx=NX, Nt=NT)
    m = mode_fields(p, 10.0)
    ax = fig.add_subplot(gs[0, 2])
    _plot_pattern(ax, m, 10.0, 1.4, f"(b) β=0 α=0 k=10 (trapped tidal ridge)\nΩ_r={m['growth']:.4f}")
    info.append(("b", 0.0, 10.0, m["growth"]))

    p = Params(beta=0.0, alpha=0.0, a=1.0, Nx=NX, Nt=NT, Lx=7.0)
    mc = _offshore_mode(p, 10.0)
    ax = fig.add_subplot(gs[1, 1])
    _plot_pattern(ax, mc, 10.0, mc["xmax"],
                  f"(c) β=0 α=0 k=10 (offshore tidal bank)\nΩ_r={mc['growth']:.4f}")
    info.append(("c", 0.0, 10.0, mc["growth"]))

    p = Params(beta=0.0, alpha=-0.4, a=1.0, Nx=NX, Nt=NT, Lx=10.0)
    md = _offshore_mode(p, 7.6)
    ax = fig.add_subplot(gs[1, 2])
    _plot_pattern(ax, md, 7.6, md["xmax"],
                  f"(d) β=0 α=-0.4 k=7.6 (friction-induced bar)\nΩ_r={md['growth']:.4f}")
    info.append(("d", -0.4, 7.6, md["growth"]))

    fig.suptitle("Calvete et al. (2001) Fig 7 — fair-weather preferred-mode patterns "
                 "(solid=bars, dashed=pools, arrows=perturbed tidal-mean velocity)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIGDIR, "fig7_patterns_comparison.png")
    fig.savefig(out, dpi=140); plt.close(fig)
    _log(f"  [Fig7] wrote {os.path.basename(out)}   ({time.time()-t0:.0f}s)")
    return info


# ==================================================================================
def main():
    T0 = time.time()
    _log("=" * 78)
    _log("Calvete et al. (2001) -- reproducing all model figures (Fig 3-8).")
    _log("Convergence self-check (Dutch shelf, storm, k=8.5):")
    model.convergence_check(Params(beta=1.0), k=8.5)

    _log("\nGenerating model figures:")
    rdisp = fig4_dispersion()
    f5 = fig5_patterns()
    fig3_kalpha()
    fig6_kalpha_fair()
    fig8_kbeta()
    f7 = fig7_patterns()

    _log("\n" + "=" * 78)
    _log("QUANTITATIVE SUMMARY")
    p = Params(beta=1.0, alpha=-0.44, a=1.0, Nx=NX, Nt=NT)
    res = preferred_mode(p, k_lo=3, k_hi=14, nk=34)
    _log("  Dutch-shelf preferred mode (storm, α=-0.44):")
    _log(f"    preferred wavenumber k*   = {res['k']:.2f}      (paper: 8.5)")
    _log(f"    preferred wavelength      = {wavelength_km(res['k'], p):.1f} km   (paper: ~9 km)")
    _log(f"    max growth rate Ω_r       = {res['growth']:.4f}    (paper: ~0.05)")
    _log(f"    e-folding time            = {efolding_years(res['growth'], p):.0f} yr   (paper: ~1400 yr)")
    _log(f"    migration speed (nondim)  = {res['migration']:.3f}   (paper: ~-0.5, ≈α)")
    _log(f"    migration speed           = {migration_m_per_yr(res['migration'], p):.0f} m/yr (paper: ~80 m/yr)")

    _log("\n  Per-α dispersion peak (storm), vs paper Fig 4:")
    ks = np.linspace(0.5, 20, 70)
    paper_peak = {-0.8: (7.5, 0.089), -0.4: (7.5, 0.035), 0.0: (2.6, 0.009),
                  0.4: (1.6, 0.083), 0.8: (1.5, 0.107)}
    for al in ALPHA_STYLE:
        kk, gg = preferred_k(Params(beta=1.0, alpha=al, a=1.0, Nx=NX, Nt=NT), ks)
        pk, pg = paper_peak[al]
        _log(f"    α={al:+.1f}:  model k*={kk:5.2f} Ω={gg:.4f}   |  paper k*≈{pk} Ω≈{pg}")

    _log("\n  Fig 4 growth agreement vs digitized (range 0.12):")
    for al in ALPHA_STYLE:
        m = rdisp.get(("growth", al))
        if m:
            _log(f"    α={al:+.1f}: RMSE={m['rmse']:.4f} ({m['pct_of_range']:.1f}%)")
    _log("  Fig 4 migration agreement vs digitized (range 2.0):")
    for al in ALPHA_STYLE:
        m = rdisp.get(("mig", al))
        if m:
            _log(f"    α={al:+.1f}: RMSE={m['rmse']:.4f}")

    _log("\n  Fig 5 storm patterns (Ω_r, c):")
    for al, k, g, c in f5:
        _log(f"    α={al:+.1f} k={k}:  Ω_r={g:.4f}  c={c:.3f}")
    _log("  Fig 7 fair-weather patterns (Ω_r):")
    for tag, al, k, g in f7:
        _log(f"    ({tag}) α={al:+.1f} k={k}:  Ω_r={g:.4f}")
    _log("=" * 78)
    _log(f"TOTAL RUNTIME: {time.time()-T0:.0f} s")


if __name__ == "__main__":
    main()
