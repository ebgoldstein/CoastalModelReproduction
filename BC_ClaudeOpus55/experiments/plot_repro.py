"""Figures comparing this re-implementation with Coco, Huntley & O'Hare (2000) and
Werner & Fink (1993). Published curves were read off the printed figures by eye and
are approximate (stated on each plot)."""
import collections
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RESULTS, FIGURES  # noqa: E402
from figstyle import plt, BLUE, ORANGE, AQUA, YELLOW, INK, INK2, MUTED, DIVERGE, bare  # noqa: E402

R = os.path.join(RESULTS, "repro")
os.makedirs(FIGURES, exist_ok=True)
L = lambda f: json.load(open(os.path.join(R, f + ".json")))  # noqa: E731
HS = 2.5 ** 2 / (2 * 9.81)
S0 = 1.834


def smooth(q, n):
    """Running mean over n points with the ends held (no droop at the edges)."""
    pad = n // 2
    return np.convolve(np.concatenate([np.full(pad, q[0]), q, np.full(pad, q[-1])]), np.ones(n) / n, mode="valid")


def med(v):
    v = [q for q in v if q is not None]
    return float(np.median(v)) if v else np.nan


def contour_panel(ax, y, x, h, x_sw, title, ymax):
    bare(ax)
    ax.contour(y, x, h, levels=np.arange(0, 1.6, 0.02), colors=INK, linewidths=0.3)
    ax.axhline(x_sw, color=ORANGE, lw=0.8)
    ax.set_ylim(0, ymax)
    ax.set_xlim(0, y[-1] + 0.05)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=8.5, pad=2)
    ax.set_ylabel("cross-shore (m)")


def fig_maps():
    d = np.load(os.path.join(R, "fig789.npz"))
    J = L("fig789")
    x, y = d["x"], d["y"]
    cyc = (50, 200, 400, 800, 1400, 2000)
    pub = {50: "8", 200: "8", 400: "7", 800: "7", 1400: "7", 2000: "about 6"}
    fig, axs = plt.subplots(len(cyc), 1, figsize=(9.2, 1.95 * len(cyc)))
    for ax, c in zip(axs, cyc):
        n = J[0]["n_horns"][str(c)]
        allv = sorted(q["n_horns"][str(c)] for q in J)
        contour_panel(ax, y, x, d[f"h_s1_c{c}"], 2.2,
                      f"{c} cycles: {n} horns in this run, {allv[0]}-{allv[-1]} over six seeds "
                      f"(published Fig. 9: {pub[c]})", 5.2)
    axs[-1].set_xlabel("alongshore (m)")
    fig.suptitle("Long-term run, 10 degree beach, swash excursion 1.8 m: bed contours every 2 cm\n"
                 "(orange line: swash / surf boundary; seaward at the bottom)", x=0.01, ha="left", fontsize=10,
                 fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    fig.savefig(os.path.join(FIGURES, "repro_fig9_maps.png"))
    plt.close(fig)

    d1 = np.load(os.path.join(R, "fig1.npz"))
    J1 = L("fig1")
    fig, axs = plt.subplots(2, 1, figsize=(11, 4.6))
    contour_panel(axs[0], d1["y"], d1["x"], d1["h0"], 3.3, "(a) initial plane beach, 8 degrees", 6.6)
    r = min(J1, key=lambda q: abs(q["n_horns"] - 10))
    contour_panel(axs[1], d1["y"], d1["x"], d1[f"h200_s{r['seed']}"], 3.3,
                  f"(b) after 200 cycles: {r['n_horns']} horns, mean spacing {r['mean_spacing']:.1f} m "
                  f"(published Fig. 1: 10 horns, 4.5 m); other seeds give "
                  f"{sorted(q['n_horns'] for q in J1 if q is not r)}", 6.6)
    axs[1].set_xlabel("alongshore (m)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_fig1_map.png"))
    plt.close(fig)


# Coco et al. (2000) Fig. 5, change of the mean profile after 100 cycles, read off the figure (cm)
COCO5 = np.array([[0.65, 0], [0.85, -0.5], [0.95, -0.7], [1.05, -1.1], [1.15, -1.3], [1.25, -1.6], [1.35, -1.9],
                  [1.45, -2.1], [1.55, -2.3], [1.65, -2.6], [1.75, -2.8], [1.85, -2.9], [1.95, -3.0], [2.05, -3.2],
                  [2.15, -3.4], [2.25, -3.4], [2.35, -3.5], [2.45, -3.4], [2.55, -3.4], [2.65, -3.2], [2.75, -3.0],
                  [2.85, -2.8], [2.95, -2.1], [3.05, -1.3], [3.15, -0.7], [3.25, 0.7], [3.35, 1.1], [3.45, 1.5],
                  [3.55, 1.8], [3.65, 1.8], [3.75, 2.1], [3.85, 2.1], [3.95, 2.2], [4.05, 2.6], [4.15, 2.8],
                  [4.25, 2.8], [4.35, 2.9], [4.45, 2.9], [4.55, 3.1], [4.65, 3.1], [4.75, 3.1], [4.85, 2.9],
                  [4.95, 2.6], [5.05, 1.6], [5.15, 0.7], [5.35, 0.0]])


def fig_profile():
    d = np.load(os.path.join(R, "fig5.npz"))
    J = L("fig5")
    x = d["x"]
    fig, axs = plt.subplots(1, 2, figsize=(10.4, 3.5), gridspec_kw=dict(width_ratios=[1.7, 1]))
    ax = axs[0]
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.axvline(3.0, color=MUTED, lw=0.6, ls=":")
    ax.text(3.03, -4.3, "swash / surf\nboundary", fontsize=7, color=INK2, va="bottom")
    ax.plot(COCO5[:, 0], COCO5[:, 1], "o", ms=3.5, color=ORANGE,
            label="Coco et al. (2000) Fig. 5, 100 cycles (read off, ±0.4 cm)")
    ch = d["change_100"] * 100
    ax.fill_between(x, ch.min(axis=0), ch.max(axis=0), color=BLUE, alpha=0.2, lw=0)
    ax.plot(x, ch.mean(axis=0), color=BLUE, label="this model, 100 cycles (mean and range, 6 seeds)")
    ax.plot(x, d["change_400"].mean(axis=0) * 100, color=BLUE, lw=1.0, ls="--", label="this model, 400 cycles")
    ax.set_xlim(0, 6)
    ax.set_ylim(-4.6, 5.2)
    ax.set_xlabel("cross-shore distance (m)")
    ax.set_ylabel("change in alongshore-mean bed level (cm)")
    ax.set_title("Mean profile: swash zone accretes, strip erodes")
    ax.legend(loc="upper left", fontsize=7)
    ax = axs[1]
    t = sorted(int(k) for k in J["swash_net_history"])
    ax.plot(t, [J["swash_net_history"][str(k)] * 100 for k in t], color=BLUE)
    ax.plot([100], [4.2], "o", color=ORANGE)
    ax.annotate("published, 100 cycles\n(about 4, read off Fig. 5)", (100, 4.2), xytext=(190, 2.2), fontsize=7,
                color=INK2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xlabel("swash cycles")
    ax.set_ylabel("sediment gained by the swash zone\n(10⁻² m³ per m of beach)")
    ax.set_title("The gain lasts in longer runs")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_fig5_profile.png"))
    plt.close(fig)


def fig_rates():
    fig, axs = plt.subplots(2, 2, figsize=(9.6, 6.6))
    # ---- alpha
    ax = axs[0, 0]
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in L("fig2"):
        for k in ("n_relief_0p15", "n_relief_0p5"):
            g[k][r["alpha"]].append(r[k])
    coco = np.array([[70, 0.02], [120, 0.015], [240, 0.01], [420, 0.007]])
    ax.plot(coco[:, 1], coco[:, 0], "o-", color=ORANGE, label='Coco et al. Fig. 2 ("quasi-equilibrium")')
    for k, lab, c, mk in (("n_relief_0p5", "this model: relief reaches half the swash height", BLUE, "s"),
                          ("n_relief_0p15", "this model: relief reaches 15 % of it", AQUA, "v")):
        al = [a for a in sorted(g[k]) if sum(v is not None for v in g[k][a]) >= 4]
        ax.plot(al, [med(g[k][a]) for a in al], mk + "-", color=c, label=lab)
    for a in (0.002, 0.004):
        ax.axvline(a, color=MUTED, lw=0.6, ls=":")
    ax.annotate("no cusps at\nα ≤ 0.004", (0.0021, 600), fontsize=7, color=INK2)
    ax.set_yscale("log")
    ax.set_xscale("log")
    ax.set_xticks([0.002, 0.005, 0.01, 0.02])
    ax.set_xticklabels(["0.002", "0.005", "0.01", "0.02"])
    ax.set_yticks([20, 50, 100, 200, 500, 1000])
    ax.set_yticklabels(["20", "50", "100", "200", "500", "1000"])
    ax.set_xlabel("transport coefficient α (s²/m)")
    ax.set_ylabel("swash cycles")
    ax.set_title("Formation time against α")
    ax.set_ylim(12, 2500)
    ax.legend(loc="lower left", fontsize=7)
    # ---- randomness
    ax = axs[0, 1]
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in L("fig3"):
        g[r["kind"]][r["u_rand"]].append(r["n_appear"])
    coco = np.array([[0.8, 25], [10, 35], [20, 55], [30, 85], [40, 130], [50, 180]])
    ax.plot(coco[:, 0], coco[:, 1], "o-", color=ORANGE, label="Coco et al. Fig. 3")
    for kind, lab, c, mk in (("one", "this model: speeds from u₀(1 − r) to u₀", BLUE, "s"),
                             ("sym", "this model: speeds u₀(1 ± r)", AQUA, "v")):
        u = [q for q in sorted(g[kind]) if sum(v is not None for v in g[kind][q]) >= 4]
        ax.plot([q * 100 for q in u], [med(g[kind][q]) for q in u], mk + "-", color=c, label=lab)
    ax.annotate("no cusps in 400 cycles\n(first reading)", (80, 330), ha="center", fontsize=7, color=BLUE)
    ax.axvspan(55, 85, color=ORANGE, alpha=0.08, lw=0)
    ax.annotate("published:\nno cusps above 50 %", (70, 150), ha="center", fontsize=7, color=INK2)
    ax.set_xlabel("randomness r in launch speed (% of u₀)")
    ax.set_ylabel("cycles until cusps appear")
    ax.set_ylim(0, 400)
    ax.set_xlim(-2, 85)
    ax.set_title("Irregular swash")
    ax.legend(loc="upper left", fontsize=7)
    # ---- exponent
    ax = axs[1, 0]
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in L("sensitivity"):
        if r["group"] == "expo":
            for c in (200, 800):
                if r[f"n_horns_{c}"]:
                    g[c][float(r["value"])].append(29.2 / r[f"n_horns_{c}"])
    for c, col, mk in ((200, AQUA, "v"), (800, BLUE, "s")):
        e = sorted(g[c])
        ax.plot(e, [np.mean(g[c][q]) for q in e], mk + "-", color=col, label=f"this model, {c} cycles")
    ax.set_xlim(1.3, 5.2)
    ax.set_ylim(0, 7.8)
    ax.annotate("exponent 1.5:\nno cusps", (1.5, 0.4), fontsize=7, color=INK2, ha="left")
    ax.annotate("published (text): spacing changes with the exponent,\nby less than a factor of 2", (2.0, 6.6),
                fontsize=7, color=INK2)
    ax.set_xlabel("transport-law exponent")
    ax.set_ylabel("cusp spacing (m)")
    ax.set_title("Spacing rises with the exponent")
    ax.legend(loc="lower right", fontsize=7)
    # ---- particles
    ax = axs[1, 1]
    g = collections.defaultdict(list)
    for r in L("sensitivity"):
        if r["group"] == "pspace":
            g[int(r["value"])].append(r["n_relief_0p3"])
    ps = sorted(g)
    v = [med(g[q]) for q in ps]
    ax.plot(ps, v, "s-", color=BLUE, label="this model: relief reaches 30 % of swash height")
    cf = np.polyfit(ps, v, 1)
    r2 = 1 - np.sum((np.polyval(cf, ps) - v) ** 2) / np.sum((np.array(v) - np.mean(v)) ** 2)
    npart = 292.0 / np.array(ps)
    cf2 = np.polyfit(npart, v, 1)
    r2n = 1 - np.sum((np.polyval(cf2, npart) - v) ** 2) / np.sum((np.array(v) - np.mean(v)) ** 2)
    ax.annotate(f"linear in particle spacing: R² = {r2:.2f}\nlinear in particle number: R² = {r2n:.2f}\n"
                f"(published, text: linear in number, R² = 0.98)", (1.1, max(v) * 0.76), fontsize=7, color=INK2)
    ax.set_xlabel("spacing between water particles (grid points)")
    ax.set_ylabel("swash cycles")
    ax.set_ylim(0, None)
    ax.set_title("Fewer particles, slower formation")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_rates.png"))
    plt.close(fig)


# Coco et al. (2000) Fig. 6, read off by eye (±0.02): Q_p against cycle
COCO6 = {0.0: [(0, 0.05), (20, 0.07), (30, 0.10), (42, 0.20), (60, 0.22), (80, 0.24), (100, 0.25), (150, 0.25), (200, 0.24)],
         6.0: [(100, 0.25), (125, 0.23), (140, 0.20), (160, 0.15), (180, 0.14), (200, 0.13)],
         13.0: [(100, 0.25), (110, 0.19), (120, 0.13), (130, 0.08), (140, 0.05), (200, 0.06)],
         23.0: [(100, 0.25), (108, 0.17), (115, 0.10), (125, 0.05), (200, 0.05)]}


def fig_oblique():
    d = np.load(os.path.join(R, "fig6.npz"))
    cols = {0.0: INK2, 6.0: AQUA, 13.0: BLUE, 23.0: ORANGE}
    fig, axs = plt.subplots(1, 3, figsize=(11.6, 3.4))
    t = np.arange(1, 301)
    ax = axs[0]
    for a, c in cols.items():
        p = np.array(COCO6[a])
        ax.plot(p[:, 0], p[:, 1], color=c, label=f"{a:.0f}°" if a else "normal (±2°)")
    ax.set_xlim(0, 300)
    ax.set_ylim(0, 0.3)
    ax.set_title("Published Q_p (Fig. 6, read off)")
    ax.set_xlabel("swash cycles")
    ax.set_ylabel("peakedness Q_p")
    ax.legend(loc="lower right", fontsize=7, title="approach after cycle 100", title_fontsize=7)
    ax = axs[1]
    for a, c in cols.items():
        q = d[f"qp{a}"].mean(axis=0)
        ax.plot(t, smooth(q, 9), color=c)
    ax.axvline(100, color=MUTED, lw=0.6, ls=":")
    ax.set_xlim(0, 300)
    ax.set_ylim(0, 0.3)
    ax.set_title("This model: Q_p (mean of 6 seeds)")
    ax.set_xlabel("swash cycles")
    ax = axs[2]
    for a, c in cols.items():
        ax.plot(t, d[f"relief{a}"].mean(axis=0) * 100, color=c)
    ax.axvline(100, color=MUTED, lw=0.6, ls=":")
    ax.set_xlim(0, 300)
    ax.set_title("This model: cusp relief")
    ax.set_xlabel("swash cycles")
    ax.set_ylabel("horn-to-bay relief (cm)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_fig6_oblique.png"))
    plt.close(fig)


def fig_spectra():
    d = np.load(os.path.join(R, "fig789.npz"))
    k = d["k"]
    lam = 1.0 / k
    # two seeds whose reorganisation happens at different times
    fig, axs = plt.subplots(3, 1, figsize=(8.4, 7.6), sharex=True)
    seeds = (2, 3)
    for ax, s in zip(axs[:2], seeds):
        bare(ax)
        sp = d[f"spec_s{s}"]
        t = (np.arange(sp.shape[0]) + 1) * 10
        sel = (lam <= 10) & (lam >= 1.5)
        order = np.argsort(lam[sel])
        Z = (sp[:, sel][:, order] / sp.max()).T
        ax.contourf(t, lam[sel][order], Z, levels=np.linspace(0.02, 1, 12), cmap="Blues")
        for n_, lab in ((9, "9 horns"), (8, "8"), (7, "7"), (6, "6")):
            ax.axhline(29.2 / n_, color=MUTED, lw=0.5, ls=":")
            ax.text(2010, 29.2 / n_, lab, fontsize=7, color=INK2, va="center")
        ax.set_ylim(1.5, 8)
        ax.set_ylabel("wavelength (m)")
        ax.set_title(f"Spectrum of the mid-swash bed line through time, seed {s}", fontsize=9)
    ax = axs[2]
    for s, c in zip(seeds, (BLUE, ORANGE)):
        q = d[f"qp_s{s}"]
        qs = smooth(q, 5)
        ax.plot((np.arange(q.size) + 1) * 10, qs, color=c, label=f"seed {s}")
    ax.axhline(0.2, color=MUTED, lw=0.6, ls="--")
    ax.text(1990, 0.205, "published level for well-developed cusps", fontsize=7, color=INK2, ha="right")
    ax.set_ylabel("peakedness Q_p")
    ax.set_xlabel("swash cycles")
    ax.set_xlim(0, 2000)
    ax.set_ylim(0, None)
    ax.set_title("Peakedness differs between seeds and wanders through time", fontsize=9)
    ax.legend(loc="upper right", ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_fig7_8_spectra.png"))
    plt.close(fig)


def fig_features():
    d = np.load(os.path.join(R, "fig1011.npz"))
    J = L("fig1011")
    x, y = d["x"], d["y"]
    fig, axs = plt.subplots(4, 1, figsize=(9.2, 7.6))
    for k, (name, lab) in enumerate((("bar", "ridge along the shore, 5 cm high"), ("bump", "plateau 7.2 m by 1.4 m, 5 cm high"))):
        rr = [q for q in J if q["name"] == name and q["hgt"] == 0.05]
        left = np.mean([q["left_200"] for q in rr])
        nh = [q["n_horns_200"] for q in rr]
        npl = [q["n_horns_plane_200"] for q in rr]
        contour_panel(axs[2 * k], y, x, d[f"{name}_0.05_h0"], 2.2, f"Initial bed: {lab}", 5.2)
        contour_panel(axs[2 * k + 1], y, x, d[f"{name}_0.05_h200"], 2.2,
                      f"After 200 cycles: {nh} horns in three runs (plane beach, same seeds: {npl}); "
                      f"{left * 100:.0f} % of the feature's shape is left", 5.2)
    axs[-1].set_xlabel("alongshore (m)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_fig10_11_features.png"))
    plt.close(fig)


# Coco et al. (2000) Fig. 12 read off the printed diagram (72 points): for each prominence, the outcome
# for imposed spacings of 1, 2, 3, ... m, i.e. 0.24, 0.48, ... of the published natural spacing
# (x destroyed, o persists, blank: no point)
COCO12 = {0.30: " xooooooooox", 0.25: " xooooooooox", 0.20: "xxooooooooox", 0.15: "xxooooooooxx", 0.10: "xxoooooooxx",
          0.05: "xxxooooxxx", 0.005: "  xooxx"}


def fig12_score(cycles=300, from_edge=True):
    """(cases with the published outcome, cases compared, published destruction points at 8 m or
    wider that the model also destroys, number of such points)."""
    f12 = [r for r in L("fig12") if r["from_edge"] == from_edge]
    agree = total = wide = wide_ok = 0
    for e, s in COCO12.items():
        for l in range(1, len(s) + 1):
            if s[l - 1] == " ":
                continue
            pub = s[l - 1] == "o"
            rr = [r for r in f12 if r["lam0"] == l and abs(r["eps"] - e) < 1e-9]
            ok = np.mean([r[f"n_{cycles}"] == r["n0"] and r[f"corr_{cycles}"] > 0.7 for r in rr]) >= 0.5
            total += 1
            agree += ok == pub
            if l >= 8 and not pub:
                wide += 1
                wide_ok += not ok
    return int(agree), total, int(wide_ok), wide


def fig_stability():
    f12 = [r for r in L("fig12") if r["from_edge"]]
    eps = (0.005, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
    lam_so = 29.2 / 8
    fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.4), sharey=True)
    for ax, which in zip(axs, ("model", "coco")):
        for i, e in enumerate(eps):
            for l in range(1, 13):
                s = COCO12[e]
                pub = None if (l - 1 >= len(s) or s[l - 1] == " ") else s[l - 1] == "o"
                rr = [r for r in f12 if r["lam0"] == l and abs(r["eps"] - e) < 1e-9]
                ok = np.mean([r["n_300"] == r["n0"] and r["corr_300"] > 0.7 for r in rr]) >= 0.5
                if which == "coco":
                    if pub is None:
                        continue
                    ok = pub
                xpos = l / lam_so if which == "model" else 0.24 * l
                ax.plot(xpos, i, "o" if ok else "x", color=(BLUE if which == "model" else ORANGE) if ok else MUTED,
                        ms=7 if ok else 5, mew=1.2)
        ax.set_xscale("log")
        ax.set_xlim(0.2, 3.7)
        ax.set_xticks([0.25, 0.5, 1, 2, 3])
        ax.set_xticklabels(["0.25", "0.5", "1", "2", "3"])
        ax.set_yticks(range(len(eps)))
        ax.set_yticklabels([str(e) for e in eps])
        ax.set_xlabel("imposed spacing / self-organised spacing")
        ax.set_title("this model (300 cycles, 2 seeds)" if which == "model" else "Coco et al. (2000) Fig. 12 (read off)")
    axs[0].set_ylabel("imposed cusp prominence ε")
    agree, total, wide_ok, wide = fig12_score()
    fig.suptitle(f"Pre-existing cusps of 1 to 12 m spacing: circle = imposed cusps persist, cross = destroyed "
                 f"(same outcome in {agree} of {total} published cases)", x=0.01, ha="left", fontsize=9.5,
                 fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(FIGURES, "repro_fig12_stability.png"))
    plt.close(fig)
    return dict(at300=fig12_score(300), at600=fig12_score(600), swash_only_300=fig12_score(300, False))


def fig_flow():
    d = np.load(os.path.join(R, "fig4.npz"))
    x, y, h, n, ub, vb = d["x"], d["y"], d["h"], d["n"], d["ub"], d["vb"]
    fig, ax = plt.subplots(figsize=(10.5, 3.0))
    bare(ax)
    dev = h - d["h_plane"]
    dev = dev - dev.mean(axis=1, keepdims=True)
    m = np.abs(dev).max()
    im = ax.pcolormesh(y, x, dev * 100, cmap=DIVERGE, vmin=-m * 100, vmax=m * 100, shading="auto")
    st = 5
    X, Y = np.meshgrid(y[::st], x[::st])
    U = np.array([[ub[i:i + st, j:j + st][n[i:i + st, j:j + st] > 0].mean() if (n[i:i + st, j:j + st] > 0).any() else 0
                   for j in range(0, y.size, st)] for i in range(0, x.size, st)])
    V = np.array([[vb[i:i + st, j:j + st][n[i:i + st, j:j + st] > 0].mean() if (n[i:i + st, j:j + st] > 0).any() else 0
                   for j in range(0, y.size, st)] for i in range(0, x.size, st)])
    ax.quiver(X, Y, V, U, color=INK, scale=28, width=0.0016)
    ax.axhline(2.2, color=INK2, lw=0.6, ls=":")
    ax.set_ylim(1.2, 4.9)
    ax.set_xlim(0, y[-1])
    ax.set_aspect("equal")
    ax.set_xlabel("alongshore (m)")
    ax.set_ylabel("cross-shore (m)")
    cb = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.01)
    cb.set_label("bed level relative to\nalongshore mean (cm)", fontsize=8)
    J = L("fig4")["150"]
    ax.set_title(f"Swash-averaged flow over cusps (cycles 150-180): net onshore over horns, sideways into bays, "
                 f"offshore in bays\n{J['horn_to_bay'] * 100:.0f}% of water entering over horns leaves through "
                 f"bays; {J['bay_to_bay'] * 100:.0f}% of water entering bays leaves through bays (six seeds)", fontsize=9)
    fig.savefig(os.path.join(FIGURES, "repro_fig4_flow.png"))
    plt.close(fig)


def fig_scaling():
    rows = L("spacing")
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    xx = np.linspace(0, 8.5, 10)
    ax.fill_between(xx, 1.0 * xx, 3.0 * xx, color=ORANGE, alpha=0.08, lw=0)
    ax.plot(xx, 1.7 * xx, color=ORANGE, lw=1.2, label="Werner & Fink Fig. 3: best fit 1.7 S (range 1-3 S by algorithm)")
    ax.plot([1.8, 2.4, 1.8], [4.5, 4.5, 3.65], "o", color=ORANGE, mec="white", mew=0.8, zorder=5,
            label="published runs: W&F Fig. 2; Coco et al. Figs 1 and 9")
    for dx, R_, mk, fc, lab in ((0.1, 2, "s", BLUE, "this model, 0.1 m cells"),
                                (0.05, 2, "s", "none", "this model, 0.05 m cells")):
        g = collections.defaultdict(list)
        for r in rows:
            if abs(r["dx"] - dx) < 1e-9 and r["footprint_R"] == R_:
                g[round(r["S"], 2)].append(r["lam_dev_0.5"])
        S = np.array(sorted(g))
        ok = np.array([sum(v is not None for v in g[s]) >= 2 for s in S])
        lam = np.array([np.mean([v for v in g[s] if v is not None]) if o else np.nan for s, o in zip(S, ok)])
        ax.plot(S[ok], lam[ok], mk, color=BLUE, mfc=fc, label=lab)
        if dx == 0.1:
            ax.plot(S[~ok], np.zeros((~ok).sum()) + 0.35, "x", color=BLUE)
            ax.annotate("no cusps with 0.1 m cells", (1.55, 0.2), fontsize=7, color=BLUE)
            f = (S[ok] * lam[ok]).sum() / (S[ok] ** 2).sum()
            ax.plot(xx, f * xx, color=BLUE, lw=0.8, ls="--")
            ax.annotate(f"model fit {f:.2f} S", (6.4, f * 6.4 - 1.6), fontsize=8, color=BLUE)
    ax.set_xlim(0, 8.6)
    ax.set_ylim(0, 20)
    ax.set_xlabel("swash excursion S (m)")
    ax.set_ylabel("cusp spacing (m)")
    ax.set_title("Spacing when relief first reaches half the swash height")
    ax.legend(loc="upper left", fontsize=7, framealpha=0.9, frameon=True, edgecolor="none")
    fig.savefig(os.path.join(FIGURES, "repro_spacing_vs_excursion.png"))
    plt.close(fig)


def fig_wf2():
    d = np.load(os.path.join(R, "wf_fig2.npz"))
    J = L("wf_fig2")
    x, y = d["x"], d["y"]
    fig, axs = plt.subplots(2, 1, figsize=(11, 4.6))
    ax = bare(axs[0])
    ch = (d["h100"] - d["h_plane"]) * 100
    m = np.abs(ch).max()
    im = ax.pcolormesh(y, x, ch, cmap=DIVERGE, vmin=-m, vmax=m, shading="auto")
    ax.axhline(2.2, color=INK2, lw=0.6, ls=":")
    ax.set_ylim(0, 5.2)
    ax.set_aspect("equal")
    ax.set_ylabel("cross-shore (m)")
    ax.set_title("(B) Bed change after 100 cycles (blue erosion, orange deposition)", fontsize=9)
    cb = fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01)
    cb.set_label("cm", fontsize=8)
    ax = bare(axs[1])
    ax.contour(y, x, d["h250"], levels=np.arange(0, 1.6, 0.02), colors=MUTED, linewidths=0.3)
    T = d["traj"]
    for i in range(T.shape[0]):
        ax.plot(T[i, :, 1] % 40.0, T[i, :, 0], ".", ms=0.7, color=BLUE)
    ax.axhline(2.2, color=INK2, lw=0.6, ls=":")
    ax.set_ylim(0, 5.2)
    ax.set_xlim(0, 40)
    ax.set_aspect("equal")
    ax.set_ylabel("cross-shore (m)")
    ax.set_xlabel("alongshore (m)")
    nh = [q["n_horns_250"] for q in J]
    ax.set_title(f"(C) After 250 cycles: {J[0]['n_horns_250']} cusps in this run, {min(nh)}-{max(nh)} over six seeds "
                 f"(published: about 9, spacing 2.5 S); blue dots: water-particle paths", fontsize=9)
    fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01).ax.set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "repro_wf_fig2.png"))
    plt.close(fig)


if __name__ == "__main__":
    for f in (fig_maps, fig_profile, fig_rates, fig_oblique, fig_spectra, fig_features, fig_stability, fig_flow,
              fig_scaling, fig_wf2):
        out = f()
        print("drew", f.__name__, out if out is not None else "")
