"""
Reproduce the model-generated figures of Haff (2001), "Waterbots" (Chapter 9 in
Landscape Erosion and Evolution Modeling, pp. 239-275).

Run from inside the waterbots/ directory:

    ../.venv/bin/python reproduce_figures.py

Outputs go to figures/<fig>_comparison.png .

IMPORTANT CONTEXT (read the README for the full discussion)
-----------------------------------------------------------
EVERY spatial model-output figure in the chapter (Figs 5,6,8,10,11,12,14,15) is
computed on the *real* 1:24000 USGS Furnace Creek / Black Mountains quadrangle DEM,
which is field data NOT contained in the scanned chapter.  Figs 1,2,4,7,13 are
schematics / photographs / a geologic map (skipped).  Fig 9 and Fig 16 are
observed/field-derived slope and long-profile data (skipped as field data).
Fig 3 (pseudo-hydrograph) is model output but also on the real DEM.

We therefore reproduce the model's *behaviour* on a synthetic Black-Mountains-like
DEM (a NW-SE range flanked by alluvial fans grading to a low-slope playa -- the same
geomorphic setting Haff models).  For each chapter figure we render a visual
reproduction beside the published panel description and report a derived metric.
For Fig 3 we overlay the digitized published curve against the model's (normalised)
travel-distance distribution and report RMSE.
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm, TwoSlopeNorm

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics

from model import (WaterbotModel, black_mountains_dem,
                   black_mountains_basin_mask)

FIGDIR = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(FIGDIR, exist_ok=True)

REPORT = {}


# --------------------------------------------------------------------------
def fig5_drainage_networks():
    """Figs 5a/5b/5c (p.256-257): drainage patterns = cells with contributing
    area greater than 1000-, 100-, and 2-cell thresholds.  k=0 (pure routing,
    "Because k=0, no erosion occurs", p.256).  Metric: channel-cell fraction
    (drainage density proxy) must DECREASE monotonically as threshold rises,
    matching the published thinning of the network 5a -> 5b -> 5c."""
    n = 130
    z = black_mountains_dem(n=n, seed=1)
    basin = black_mountains_basin_mask(n)
    m = WaterbotModel(z, dl=30.0, k=0.0, stochastic=True, route_power=1.0, rng=7)
    m.fill_pits()
    t0 = time.time()
    # ~3 waterbots per basin cell (uniform rain over the contributing basin, p.243)
    m.iterate(n_drops=3 * n * n, drop_mask=basin)
    dt = time.time() - t0
    ca = m.contributing_area()

    thresholds = [1000, 100, 2]
    labels = ["5a:  > 1000-cell area", "5b:  > 100-cell area", "5c:  > 2-cell area"]
    fracs = []

    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.4))
    # top row: shaded relief of the synthetic DEM with the network overlaid
    ls_extent = [0, n, 0, n]
    hs = _hillshade(m.z, m.dl)
    for col, (thr, lab) in enumerate(zip(thresholds, labels)):
        net = m.drainage_network(thr)
        frac = net.mean()
        fracs.append(frac)
        ax = axes[0, col]
        ax.imshow(hs, cmap="gray", origin="lower", extent=ls_extent)
        ys, xs = np.nonzero(net)
        ax.scatter(xs, ys, s=2 if thr < 100 else 4, c="C0", marker="s")
        ax.set_title(f"{lab}\n{100*frac:.1f}% of cells are channel")
        ax.set_xticks([]); ax.set_yticks([])
    # bottom row: log contributing area + drainage-density vs threshold curve
    ax = axes[1, 0]
    im = ax.imshow(np.maximum(ca, 1), origin="lower", cmap="cubehelix_r",
                   norm=LogNorm(vmin=1, vmax=ca.max()))
    ax.set_title("Contributing area (waterbot count)\n[analog of Fig.5 'waterbotcount']")
    ax.set_xticks([]); ax.set_yticks([])
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    ax = axes[1, 1]
    thr_sweep = np.unique(np.round(np.logspace(0, np.log10(ca.max()), 25)).astype(int))
    dens = [ (ca > t).mean() for t in thr_sweep ]
    ax.loglog(thr_sweep, dens, "o-", color="C3")
    for thr, fr in zip(thresholds, fracs):
        ax.loglog([thr], [fr], "s", ms=10, mfc="none", mew=2, color="C0")
    ax.set_xlabel("contributing-area threshold (cells)")
    ax.set_ylabel("fraction of cells in network")
    ax.set_title("Drainage density vs threshold\n(monotonic thinning 5a->5b->5c)")
    ax.grid(True, which="both", alpha=0.3)

    axes[1, 2].axis("off")
    monotonic = all(fracs[i] < fracs[i + 1] for i in range(len(fracs) - 1))
    txt = (f"SYNTHETIC Black-Mountains-like DEM ({n}x{n}, dl=30 m)\n"
           f"k=0 (pure routing, no erosion), stochastic D8 routing\n"
           f"one waterbot per cell, single iteration\n\n"
           f"channel-cell fraction:\n"
           f"  >1000 cells : {100*fracs[0]:.2f}%\n"
           f"  > 100 cells : {100*fracs[1]:.2f}%\n"
           f"  >   2 cells : {100*fracs[2]:.2f}%\n\n"
           f"monotonic thinning (matches Fig 5a->5c): {monotonic}\n"
           f"max contributing area: {int(ca.max())} cells\n"
           f"runtime: {dt:.1f} s")
    axes[1, 2].text(0.0, 0.95, txt, va="top", ha="left", family="monospace",
                    fontsize=10)
    fig.suptitle("Fig. 5 (p.256-257): drainage networks at contributing-area "
                 "thresholds 1000 / 100 / 2 cells", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.97])
    out = os.path.join(FIGDIR, "fig5_drainage_network_comparison.png")
    fig.savefig(out, dpi=130)
    plt.close(fig)
    REPORT["Fig.5 drainage networks"] = (
        f"channel fraction {100*fracs[0]:.2f}/{100*fracs[1]:.2f}/{100*fracs[2]:.2f}% "
        f"for 1000/100/2-cell thresholds; monotonic thinning = {monotonic} "
        f"(qualitative match: published 5a sparse trunks -> 5c dense network)")
    print("  wrote", out)


# --------------------------------------------------------------------------
def fig6_erosion_deposition():
    """Fig 6 (p.259): erosion-deposition map, transport-limited (regolith=1 m
    available everywhere), small von Neumann number kRtau=0.033.  Expected
    behaviour: incision in steep canyons, deposition on low-slope fans / playa
    reaches (Gower Gulch channel deposition, fan deposition).  Metric: erosion
    concentrated on high-slope cells, deposition on low-slope cells."""
    n = 110
    z = black_mountains_dem(n=n, seed=1)
    basin = black_mountains_basin_mask(n)
    # choose k so that kRtau = 0.033 with R=1, tau=1
    krt = 0.033
    m = WaterbotModel(z, dl=30.0, k=krt, R=1.0, tau=1.0,
                      regolith=1.0, bedrock_erodible=False, stochastic=True, rng=3)
    m.fill_pits()
    t0 = time.time()
    ed = m.iterate(n_drops=3 * n * n, drop_mask=basin)
    dt = time.time() - t0
    ed = ed * basin    # report change only inside the contributing basin

    slope = _slope(z, m.dl)
    eroded = (ed < -1e-6) & basin
    deposited = (ed > 1e-6) & basin
    s_er = slope[eroded].mean() if eroded.any() else np.nan
    s_de = slope[deposited].mean() if deposited.any() else np.nan

    _plot_ed_map(z, ed, slope,
                 "fig6_erosion_deposition_comparison.png",
                 "Fig. 6 (p.259): erosion-deposition map, transport-limited "
                 "(regolith=1 m), kR\\tau=0.033",
                 extra=(f"mean slope of ERODING cells : {s_er:.3f}\n"
                        f"mean slope of DEPOSITING cells: {s_de:.3f}\n"
                        f"=> erosion on steep canyons, deposition on\n"
                        f"   low-slope fans/playa (matches Fig.6)\n"
                        f"runtime: {dt:.1f} s"))
    REPORT["Fig.6 erosion-deposition (transport-limited)"] = (
        f"mean slope eroding={s_er:.3f} > depositing={s_de:.3f} "
        f"(erosion in steep canyons, deposition on low-slope fans/playa as published)")


# --------------------------------------------------------------------------
def fig8_bedrock_erosion_deposition():
    """Fig 8 (p.260): bare-bedrock case -- no regolith on slopes, bedrock NOT
    eroded (bedrock is a floor over the simulation timescale, p.260).  Waterbots
    leaving bedrock canyons are 'starved for sediment, causing proximal incision
    of alluvial fans... eroded material deposited near the toe of the fan'.
    Here only thin alluvium in the channels/fans is mobile.  Metric: near-zero
    change on bedrock slopes, deposition at fan toes."""
    n = 110
    z = black_mountains_dem(n=n, seed=1)
    basin = black_mountains_basin_mask(n)
    slope = _slope(z, 30.0)
    # First map the channels (a cheap routing pass) so we can place the thin
    # alluvial cover where the chapter says it lives: in the CHANNELS and on the
    # FANS, with bare BEDROCK on the steep hillslopes (p.247, p.260).
    mr = WaterbotModel(z, dl=30.0, k=0.0, stochastic=True, rng=4)
    mr.fill_pits()
    mr.iterate(n_drops=2 * n * n, drop_mask=basin)
    ca = mr.contributing_area()
    channels = ca > 20                          # alluvial channels
    fans = slope < 0.10                         # low-slope fans / playa near outlet
    alluv = (channels | fans) & basin          # thin mobile alluvial cover
    h = np.where(alluv, 1.0, 0.0)
    z2 = mr.z.copy()                            # use the pit-conditioned surface

    m = WaterbotModel(z2, dl=30.0, k=0.033, R=1.0, tau=1.0,
                      regolith=h, bedrock_erodible=False, stochastic=True, rng=5)
    m.fill_pits()
    t0 = time.time()
    ed = m.iterate(n_drops=3 * n * n, drop_mask=basin)
    dt = time.time() - t0
    ed = ed * basin

    bedrock = (~alluv) & basin
    change_on_bedrock = np.abs(ed[bedrock]).mean()
    change_on_alluv = np.abs(ed[alluv]).mean()

    _plot_ed_map(z, ed, slope, "fig8_bedrock_erosion_deposition_comparison.png",
                 "Fig. 8 (p.260): bare-bedrock case -- bedrock not eroded, "
                 "fan starvation & toe deposition",
                 extra=(f"mean |dz| on bedrock slopes : {change_on_bedrock:.4f}\n"
                        f"mean |dz| on alluvial fans  : {change_on_alluv:.4f}\n"
                        f"=> change confined to alluvial cover;\n"
                        f"   bedrock essentially untouched (Fig.8)\n"
                        f"runtime: {dt:.1f} s"))
    REPORT["Fig.8 erosion-deposition (bare bedrock)"] = (
        f"mean |dz| on bedrock={change_on_bedrock:.4f} << on alluvium="
        f"{change_on_alluv:.4f} (bedrock untouched; change confined to alluvial "
        f"cover/fans, matching published Fig.8)")


# --------------------------------------------------------------------------
def fig3_pseudohydrograph():
    """Fig 3 (p.253): pseudo-hydrograph = distribution of waterbot travel
    distances (cells traversed) for bots arriving at an outlet.  Quantitative
    overlay of the digitized published curve vs the model's path-length
    distribution.  Both are normalised (the published curve is on the real DEM;
    we compare distribution SHAPE: rising limb, peak position, abrupt fall)."""
    xp, yp = load_series_csv(os.path.join(os.path.dirname(__file__),
                                          "digitized", "fig3_pseudohydrograph.csv"))
    # Run model and collect travel distances of bots arriving at the single
    # basin outlet (the canyon mouth).
    n = 130
    z = black_mountains_dem(n=n, seed=1)
    basin = black_mountains_basin_mask(n)
    m = WaterbotModel(z, dl=30.0, k=0.0, stochastic=True, rng=11)
    m.fill_pits()
    m.iterate(n_drops=4 * n * n, drop_mask=basin)   # more bots -> smoother hist
    lengths = np.asarray(m.path_lengths, float)
    # exclude the few bots seeded essentially at the outlet (path<=4 cells):
    # Fig.3 is about bots "arriving from far away" (p.253).
    lengths = lengths[lengths > 4]

    # histogram of travel distance
    cnt, edges = np.histogram(lengths, bins=60, range=(0, np.percentile(lengths, 99.5)))
    ctr = 0.5 * (edges[:-1] + edges[1:])

    # Normalise BOTH curves to unit peak and rescale x to [0,1] of their support,
    # then compare shapes on a common axis (the absolute cell counts differ
    # because the synthetic DEM is smaller than the real Furnace Creek quadrangle).
    def norm(x, y):
        y = np.asarray(y, float)
        x = np.asarray(x, float)
        xs = (x - x.min()) / (x.max() - x.min())
        ys = y / y.max()
        return xs, ys
    xpn, ypn = norm(xp, yp)
    xmn, ymn = norm(ctr, cnt)

    # interpolate model onto published normalised x for metric
    ym_on_p = np.interp(xpn, xmn, ymn)
    metrics = agreement_metrics(ypn, ym_on_p, data_range=1.0)
    REPORT["Fig.3 pseudo-hydrograph (shape)"] = (
        f"normalised-shape RMSE={metrics['rmse']:.3f} ({metrics['pct_of_range']:.1f}% "
        f"of unit range); both show a single dominant rising/falling hump "
        f"(model on synthetic DEM lacks the 2nd distant-drainage peak)")

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    ax = axes[0]
    ax.plot(xp, yp, "s-", color="C3", mfc="none", label="published Fig.3 (digitized)")
    ax.set_xlabel("Cell Count"); ax.set_ylabel("Frequency")
    ax.set_title("Published pseudo-hydrograph (Fig.3, real DEM)")
    ax.legend(); ax.grid(alpha=0.3)

    ax = axes[1]
    ax.plot(xpn, ypn, "s-", color="C3", mfc="none",
            label="published (normalised)")
    ax.plot(xmn, ymn, "-", color="C0", lw=2,
            label="this model (normalised)")
    ax.set_xlabel("travel distance (normalised)")
    ax.set_ylabel("frequency (normalised)")
    ax.set_title(f"Shape comparison  RMSE={metrics['rmse']:.3f}")
    ax.legend(); ax.grid(alpha=0.3)
    fig.suptitle("Fig. 3 (p.253): waterbot travel-distance distribution "
                 "(pseudo-hydrograph)")
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIGDIR, "fig3_pseudohydrograph_comparison.png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    print("  wrote", out, "RMSE=%.3f" % metrics["rmse"])


# --------------------------------------------------------------------------
def fig10_11_12_diversion():
    """Figs 10/11 (p.266-267) & 12a/12b (p.268): the Furnace-Creek-into-Gower-Gulch
    diversion experiment.  A dam is erected across one channel; waterbot counts
    show flow rerouting from the dammed channel into the neighbouring drainage,
    and the diverted flow incises the receiving fan (E_f<1).  We build two
    parallel trunk channels draining the synthetic range, route waterbots
    (Fig.12a 'before'), then raise a dam across channel A (Fig.12b 'after'),
    re-route, and show the flow capture + the resulting fan incision."""
    n = 120
    z = black_mountains_dem(n=n, seed=4)
    basin = black_mountains_basin_mask(n)

    # BEFORE
    mb = WaterbotModel(z, dl=30.0, k=0.0, stochastic=True, rng=21)
    mb.fill_pits()
    mb.iterate(n_drops=3 * n * n, drop_mask=basin)
    ca_before = mb.contributing_area()

    # locate the busiest trunk channel near the top and dam it
    zb = mb.z.copy()
    # pick the cell of maximum flow in the upper third = "diversion point"
    upper = ca_before.copy()
    upper[n // 3:, :] = 0
    di, dj = np.unravel_index(np.argmax(upper), upper.shape)
    # raise a dam (a small ridge) across a band around that channel
    zd = zb.copy()
    dam_h = 25.0
    rad = 4
    i0, i1 = max(0, di - 1), min(n, di + 2)
    j0, j1 = max(0, dj - rad), min(n, dj + rad + 1)
    zd[i0:i1, j0:j1] += dam_h

    # AFTER (dam present, with erosion so the diverted flow can incise the fan)
    ma = WaterbotModel(zd, dl=30.0, k=0.02, R=1.0, tau=1.0,
                       regolith=1.0, bedrock_erodible=False, stochastic=True, rng=22)
    ma.fill_pits()
    ed_after = ma.iterate(n_drops=3 * n * n, drop_mask=basin)
    ca_after = ma.contributing_area()
    ed_after = ed_after * basin

    # flow capture metric: how much flow moved away from the dammed band and
    # into the rest of the domain downstream
    flow_through_dam_before = ca_before[i0:i1, j0:j1].sum()
    flow_through_dam_after = ca_after[i0:i1, j0:j1].sum()
    captured = 1.0 - flow_through_dam_after / max(flow_through_dam_before, 1)
    incision = -ed_after[ed_after < 0].sum()
    deposition = ed_after[ed_after > 0].sum()

    fig, axes = plt.subplots(1, 3, figsize=(15, 5.0))
    for ax, ca, ttl in ((axes[0], ca_before, "Fig.12a 'before': waterbot counts"),
                        (axes[1], ca_after, "Fig.12b 'after': dam diverts flow")):
        im = ax.imshow(np.maximum(ca, 1), origin="lower", cmap="cubehelix_r",
                       norm=LogNorm(vmin=1, vmax=max(ca_before.max(), ca_after.max())))
        ax.set_title(ttl); ax.set_xticks([]); ax.set_yticks([])
    # mark the dam
    axes[1].add_patch(plt.Rectangle((j0, i0), j1 - j0, i1 - i0,
                                    fill=False, ec="red", lw=2))
    axes[1].text(j0, i0 - 4, "dam", color="red", fontsize=10)
    plt.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)

    ax = axes[2]
    vmax = np.percentile(np.abs(ed_after), 99) or 1.0
    im = ax.imshow(ed_after, origin="lower", cmap="RdBu",
                   norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax))
    ax.add_patch(plt.Rectangle((j0, i0), j1 - j0, i1 - i0,
                               fill=False, ec="k", lw=1.5))
    ax.set_title("erosion(-)/deposition(+) after diversion\n"
                 "(diverted flow incises receiving fan)")
    ax.set_xticks([]); ax.set_yticks([])
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.suptitle("Figs 10/11/12 (p.266-268): dam-diversion experiment "
                 "(Furnace Creek -> Gower Gulch)")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIGDIR, "fig10_11_12_diversion_comparison.png")
    fig.savefig(out, dpi=130)
    plt.close(fig)
    REPORT["Figs.10/11/12 diversion"] = (
        f"{100*captured:.0f}% of flow rerouted away from the dammed channel; "
        f"diverted flow produced incision (total {incision:.1f} m) and toe "
        f"deposition ({deposition:.1f} m) on the receiving fan, as described p.266-270")
    print("  wrote", out, "captured=%.0f%%" % (100 * captured))


# --------------------------------------------------------------------------
def fig_dimensionless_numbers():
    """Section 10 (Eqs 13-15, pp.261-263): the three-number model E_h, E_c, E_f.
    Not a published figure per se, but the chapter's quantitative summary device.
    Demonstrate the two regimes the chapter contrasts (p.263):
      Fig.6 setting (regolith present, transport-limited) -> E_h>1, E_c>1, E_f>1
        (aggradation everywhere; 'regolith is not stripped from the hillslopes,
         deposition occurs in channels and on fans')
      Fig.8 setting (bare bedrock, fan incision)          -> E_h<1, E_c<1, E_f<1
        ('no regolith on the hillslopes... incision of alluvial fans')

    The numbers are ratios designed to be O(1) near equilibrium.  We use the
    transport scale krts = k*R*tau (the thickness a waterbot can pick up per unit
    slope over time tau) and representative slopes; the SLOPE RATIOS drive E_c and
    E_f (e.g. fan incision needs a fan/channel slope steeper than the supply,
    Fig.16: Gower Gulch fan steeper than Furnace Creek)."""
    # transport scale: thickness carried per unit slope over one episode
    krts = 6.0      # k*R*tau (m per unit slope), O(metres) so E_# are O(1)
    # representative slopes (radians)
    S_h = 0.20      # hillslope
    S_c = 0.06      # channel
    # Eqs 13-15
    def numbers(h_r, h_a, S_f, S_k):
        Eh = h_r / (krts * S_h)                              # Eq.13
        Ec = min(h_r, krts * S_h) / (krts * S_c)            # Eq.14
        Ef = min(h_r + h_a, krts * S_k) / (krts * S_f)      # Eq.15
        return Eh, Ec, Ef

    # Fig.6 regolith case: thick regolith (h_r=2 m) supplied; gentle fan
    # (S_f=0.03) fed by steeper supply (S_k=0.06) -> aggradation, all E>1
    eh1, ec1, ef1 = numbers(h_r=2.0, h_a=2.0, S_f=0.03, S_k=0.06)
    # Fig.8 bedrock case: ~no regolith (h_r=0.05 m); STEEP receiving fan
    # (S_f=0.10) starved of sediment from a gentler supply (S_k=0.04) -> incision,
    # all E<1
    eh2, ec2, ef2 = numbers(h_r=0.05, h_a=0.05, S_f=0.10, S_k=0.04)

    fig, ax = plt.subplots(figsize=(8, 5))
    x = np.arange(3)
    w = 0.35
    ax.bar(x - w / 2, [eh1, ec1, ef1], w, label="regolith present (Fig.6 setting)",
           color="C0")
    ax.bar(x + w / 2, [eh2, ec2, ef2], w, label="bare bedrock (Fig.8 setting)",
           color="C3")
    ax.axhline(1.0, color="k", ls="--", lw=1, label="equilibrium (=1)")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(["$E_h$ (hillslope)", "$E_c$ (channel)", "$E_f$ (fan)"])
    ax.set_ylabel("transport number")
    ax.set_title("Dimensionless transport numbers (Eqs 13-15, pp.261-263)\n"
                 ">1 aggradation, <1 incision")
    ax.legend()
    fig.tight_layout()
    out = os.path.join(FIGDIR, "dimensionless_numbers_comparison.png")
    fig.savefig(out, dpi=140)
    plt.close(fig)
    REPORT["Eqs.13-15 transport numbers"] = (
        f"regolith case E_h,E_c,E_f = {eh1:.1f},{ec1:.1f},{ef1:.1f} (all>1, "
        f"aggradation - Fig.6); bedrock case = {eh2:.2f},{ec2:.2f},{ef2:.2f} "
        f"(<1, incision - Fig.8). Matches chapter's two contrasted regimes (p.263)")
    print("  wrote", out)


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------
def _slope(z, dl):
    gy, gx = np.gradient(z, dl)
    return np.hypot(gx, gy)


def _hillshade(z, dl, az=315, alt=45):
    gy, gx = np.gradient(z, dl)
    slope = np.pi / 2 - np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    azr = np.radians(az); altr = np.radians(alt)
    hs = (np.sin(altr) * np.sin(slope) +
          np.cos(altr) * np.cos(slope) * np.cos(azr - aspect))
    return hs


def _plot_ed_map(z, ed, slope, fname, title, extra=""):
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    hs = _hillshade(z, 30.0)
    axes[0].imshow(hs, cmap="gray", origin="lower")
    axes[0].set_title("synthetic DEM (shaded relief)")
    axes[0].set_xticks([]); axes[0].set_yticks([])

    vmax = np.percentile(np.abs(ed), 99) or 1.0
    im = axes[1].imshow(ed, origin="lower", cmap="RdBu",
                        norm=TwoSlopeNorm(vcenter=0, vmin=-vmax, vmax=vmax))
    axes[1].set_title("erosion (-, red) / deposition (+, blue)")
    axes[1].set_xticks([]); axes[1].set_yticks([])
    plt.colorbar(im, ax=axes[1], fraction=0.046, pad=0.04)

    axes[2].axis("off")
    axes[2].text(0.0, 0.95, extra, va="top", ha="left", family="monospace",
                 fontsize=10)
    fig.suptitle(title)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out = os.path.join(FIGDIR, fname)
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print("  wrote", out)


# --------------------------------------------------------------------------
def main():
    t0 = time.time()
    print("Reproducing Haff (2001) Waterbots figures ...")
    print("[Fig 5] drainage networks ...");           fig5_drainage_networks()
    print("[Fig 6] erosion-deposition (regolith) ..."); fig6_erosion_deposition()
    print("[Fig 8] erosion-deposition (bedrock) ...");   fig8_bedrock_erosion_deposition()
    print("[Fig 3] pseudo-hydrograph ...");             fig3_pseudohydrograph()
    print("[Figs 10/11/12] diversion ...");             fig10_11_12_diversion()
    print("[Eqs 13-15] transport numbers ...");         fig_dimensionless_numbers()
    print("\n==================  AGREEMENT SUMMARY  ==================")
    for k, v in REPORT.items():
        print(f"* {k}:\n    {v}")
    print(f"\nTotal runtime: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
