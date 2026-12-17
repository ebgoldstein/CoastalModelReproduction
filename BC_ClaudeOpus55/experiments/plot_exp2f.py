"""Figures for the two-grain-size experiments."""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RESULTS, FIGURES  # noqa: E402
from figstyle import plt, BLUE, ORANGE, AQUA, INK, INK2, MUTED, DIVERGE, FINECOARSE, bare  # noqa: E402

R = os.path.join(RESULTS, "exp2f")
L = lambda f: json.load(open(os.path.join(R, f + ".json")))  # noqa: E731
COARSE_C = "#a8742a"
FINE_C = AQUA
X_SW = 2.2
S = 1.834


def fig_maps():
    d = np.load(os.path.join(R, "E1.npz"))
    x, y = d["x"], d["y"]
    cases = [("reference", "Reference mixed bed: coarse grains overpass sand-rich surfaces"),
             ("coarse less mobile (mob 0.5) only", "Coarse grains simply less mobile than fine: the sign reverses")]
    fig, axs = plt.subplots(4, 1, figsize=(9.6, 8.6))
    for k, (name, title) in enumerate(cases):
        h = d["h|" + name]
        fc = d["fc|" + name]
        dev = (h - h.mean(axis=1, keepdims=True)) * 100
        ax = bare(axs[2 * k])
        m = 15
        im = ax.pcolormesh(y, x, dev, cmap=DIVERGE, vmin=-m, vmax=m, shading="auto")
        ax.contour(y, x, h, levels=np.arange(0, 1.4, 0.04), colors=INK, linewidths=0.25)
        ax.set_title(title + "\nbed level relative to the alongshore mean (cm), contours every 4 cm", fontsize=9)
        cb = fig.colorbar(im, ax=ax, shrink=0.9, pad=0.01)
        cb.set_label("cm", fontsize=8)
        ax2 = bare(axs[2 * k + 1])
        im2 = ax2.pcolormesh(y, x, fc, cmap=FINECOARSE, vmin=0.4, vmax=1.0, shading="auto")
        ax2.contour(y, x, dev, levels=[4], colors=INK, linewidths=0.7)
        ax2.set_title("surface coarse fraction (bulk 0.70); black outline: horns (4 cm above the alongshore mean)",
                      fontsize=9, fontweight="normal")
        cb2 = fig.colorbar(im2, ax=ax2, shrink=0.9, pad=0.01)
        cb2.set_label("coarse fraction", fontsize=8)
        for a in (ax, ax2):
            a.axhline(X_SW, color=INK2, lw=0.5, ls=":")
            a.set_ylim(1.4, 5.0)
            a.set_aspect("equal")
            a.set_ylabel("cross-shore (m)")
    axs[-1].set_xlabel("alongshore (m)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_maps.png"))
    plt.close(fig)


def fig_knockout():
    e1 = L("E1")
    order = ["reference", "reference, no infiltration", "reference, no threshold", "reference, no gross exchange",
             "reference, no overpassing", "overpassing only", "coarse more mobile (mob 2) only",
             "threshold only", "infiltration only", "neutral (passive tracers)",
             "coarse deposited first (sel_dep 2) only", "coarse always less mobile (mob 0.3, overpass 2.5)",
             "coarse less mobile (mob 0.5) only"]
    fig, axs = plt.subplots(1, 2, figsize=(10.6, 4.3), gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax = axs[0]
    v = [e1[k]["dfc_upper"] for k in order]
    sd = [e1[k]["dfc_upper_sd"] for k in order]
    yy = np.arange(len(order))[::-1]
    ax.barh(yy, v, xerr=sd, height=0.55, color=[COARSE_C if q > 0.004 else (FINE_C if q < -0.004 else MUTED) for q in v],
            error_kw=dict(lw=0.8, ecolor=INK2))
    ax.axvline(0, color=INK2, lw=0.6)
    ax.set_yticks(yy)
    ax.set_yticklabels([k.replace(" (passive tracers)", "").replace(" only", " alone")
                        .replace("coarse always less mobile (mob 0.3, overpass 2.5)",
                                 "coarse less mobile on every bed,\nless so on sand (0.3 to 0.75)")
                        for k in order], fontsize=8)
    ax.set_xlabel("horn minus bay surface coarse fraction, upper swash")
    ax.set_title("Which rule sorts the cusps")
    ax.grid(axis="y", visible=False)
    ax.text(0.19, yy[0] + 0.45, "coarse horns", fontsize=7.5, color=COARSE_C, ha="right")
    ax.text(-0.15, yy[-1] - 0.75, "fine horns", fontsize=7.5, color=FINE_C)
    ax = axs[1]
    d = np.load(os.path.join(R, "E1.npz"))
    xr = (d["x"] - X_SW) / S
    for k, c, ls in (("reference", COARSE_C, "-"), ("threshold only", BLUE, "-"),
                     ("coarse deposited first (sel_dep 2) only", ORANGE, "-"),
                     ("neutral (passive tracers)", MUTED, "--")):
        ax.plot(xr, e1[k]["fc_profile"], color=c, ls=ls, label=k.replace(" (passive tracers)", "").replace(" only", " alone"))
    ax.axvline(0, color=MUTED, lw=0.6, ls=":")
    ax.axvline(1, color=MUTED, lw=0.6, ls=":")
    ax.text(0.02, 0.862, "swash base", fontsize=7, color=INK2)
    ax.text(1.02, 0.862, "run-up limit", fontsize=7, color=INK2)
    ax.set_xlim(-1.0, 1.5)
    ax.set_ylim(0.52, 0.875)
    ax.set_xlabel("distance above the swash base / swash excursion")
    ax.set_ylabel("alongshore-mean surface coarse fraction")
    ax.set_title("Cross-shore sorting")
    ax.legend(loc="lower left", fontsize=7, bbox_to_anchor=(0.0, 0.0), framealpha=0.9, frameon=True, edgecolor="none")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_knockout.png"))
    plt.close(fig)


def fig_dose_bulk():
    e2, e3 = L("E2"), L("E3")
    fig, axs = plt.subplots(1, 3, figsize=(11.2, 3.4))
    ax = axs[0]
    sc = [d["scale"] for d in e2]
    ax.errorbar(sc, [d["dfc_upper"] for d in e2], yerr=[d["dfc_upper_sd"] for d in e2], color=COARSE_C, marker="o",
                capsize=2, label="upper swash")
    ax.plot(sc, [d["dfc_lower"] for d in e2], color=COARSE_C, marker="s", ls="--", lw=1, label="lower swash")
    ax.set_xlabel("strength of the size-dependent rules\n(0 = identical fractions, 1 = reference)")
    ax.set_ylabel("horn minus bay coarse fraction")
    ax.set_title("Contrast grows with size difference")
    ax.legend(loc="upper left")
    ax = axs[1]
    fc = [d["fc0"] for d in e3]
    ax.errorbar(fc, [d["dfc_upper"] for d in e3], yerr=[d["dfc_upper_sd"] for d in e3], color=COARSE_C, marker="o", capsize=2)
    ax.set_xlabel("bulk coarse fraction of the beach")
    ax.set_ylabel("horn minus bay coarse fraction")
    ax.set_title("Sorting is strongest in true mixtures")
    ax = axs[2]
    nh = [np.mean(d["n_horns_800"]) for d in e3]
    ax.plot(fc, [29.2 / q / S for q in nh], color=BLUE, marker="o", label="spacing / swash excursion, 800 cycles")
    ax.set_ylabel("spacing / swash excursion")
    ax.set_xlabel("bulk coarse fraction of the beach")
    ax.set_ylim(1.5, 2.6)
    ax.axvspan(0.65, 1.0, color=MUTED, alpha=0.15, lw=0)
    ax.text(0.66, 1.53, "sand no longer fills\nthe gravel pores", fontsize=7, color=INK2)
    ax.set_title("Spacing shortens on clean gravel")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_dose_bulk.png"))
    plt.close(fig)


def fig_timing():
    d = np.load(os.path.join(R, "E5.npz"))
    t = d["t"]
    rel = d["relief"] / d["relief"][:, -1:]
    dfc = d["dfc"] / d["dfc"][:, -1:]
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    for a, c, lab in ((dfc, COARSE_C, "horn-bay grain-size contrast"), (rel, BLUE, "cusp relief")):
        ax.fill_between(t, np.nanpercentile(a, 10, axis=0), np.nanpercentile(a, 90, axis=0), color=c, alpha=0.18, lw=0)
        ax.plot(t, np.nanmean(a, axis=0), color=c, label=lab)
    ax.axhline(0.5, color=MUTED, lw=0.6, ls="--")
    e5 = L("E5")
    tr = np.mean([r["t_relief_0.5"] for r in e5])
    td = np.mean([r["t_dfc_0.5"] for r in e5])
    ax.annotate(f"half-way at {td:.0f} cycles", (td, 0.5), (td + 25, 0.28), fontsize=8, color=COARSE_C,
                arrowprops=dict(arrowstyle="-", color=COARSE_C, lw=0.6))
    ax.annotate(f"half-way at {tr:.0f} cycles", (tr, 0.5), (tr + 30, 0.36), fontsize=8, color=BLUE,
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.6))
    ax.set_xlim(0, 400)
    ax.set_ylim(0, 1.35)
    ax.set_xlabel("swash cycles from a plane, well-mixed bed")
    ax.set_ylabel("fraction of the value at 400 cycles")
    ax.set_title("Sorting is established about five times faster than relief")
    ax.legend(loc="lower right")
    fig.savefig(os.path.join(FIGURES, "mix_timing.png"))
    plt.close(fig)


def fig_memory():
    e6 = L("E6")
    fig, axs = plt.subplots(1, 2, figsize=(10.6, 3.5))
    ax = axs[0]
    cyc = (50, 100, 200, 400)
    styles = {"patches": (COARSE_C, "o", "-", "coarse stripes, reference rules"),
              "patches, no overpassing": (ORANGE, "s", "-", "stripes, overpassing off"),
              "patches, no infiltration": (BLUE, "v", "-", "stripes, infiltration off"),
              "uniform": (MUTED, "x", "--", "no stripes (control)")}
    for kind, (c, mk, ls, lab) in styles.items():
        rr = [r for r in e6["nucleation"] if r["kind"] == kind]
        m = [np.mean([r[f"elev_on_patch_cm_{q}"] for r in rr]) for q in cyc]
        s = [np.std([r[f"elev_on_patch_cm_{q}"] for r in rr]) for q in cyc]
        ax.errorbar(cyc, m, yerr=s, color=c, marker=mk, ls=ls, capsize=2, label=lab)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_xlabel("swash cycles")
    ax.set_ylabel("bed level on the stripes minus off (cm)")
    ax.set_title("Horns grow on permeable coarse patches")
    ax.legend(loc="center right", fontsize=7.5)
    ax = axs[1]
    styles = {"texture mixed, 10% of relief kept": (BLUE, "o", "-", "10% of relief kept, texture mixed"),
              "texture kept, 10% of relief kept": (BLUE, "s", "--", "10% of relief kept, texture kept"),
              "texture kept, relief flattened": (COARSE_C, "o", "-", "relief erased, texture kept"),
              "texture mixed, relief flattened": (MUTED, "x", "--", "relief and texture erased")}
    for kind, (c, mk, ls, lab) in styles.items():
        rr = [r for r in e6["memory"] if r["kind"] == kind]
        m = [np.mean([r[f"corr_{q}"] for r in rr]) for q in cyc]
        s = [np.std([r[f"corr_{q}"] for r in rr]) / np.sqrt(len(rr)) for q in cyc]
        ax.errorbar(cyc, m, yerr=s, color=c, marker=mk, ls=ls, capsize=2, label=lab)
    ax.axhline(0, color=INK2, lw=0.6)
    ax.set_ylim(-0.3, 1.25)
    ax.set_xlabel("swash cycles after the reset")
    ax.set_ylabel("correlation of new relief with old relief")
    ax.set_title("Relief remembers horn positions; texture only weakly")
    ax.legend(loc="upper right", fontsize=7.5, ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_memory.png"))
    plt.close(fig)


def fig_storm():
    e7 = L("E7")
    fig, axs = plt.subplots(3, 1, figsize=(7.4, 6.6), sharex=True)
    for kind, ls, lab in (("irregular, oblique", "-", "irregular swash, oblique"),
                          ("irregular, shore-normal", "--", "irregular swash, shore-normal")):
        ob = "oblique" in kind and "normal" not in kind
        rr = [r for r in e7 if r["two"] and r["kind"] == kind]
        t = np.array([h["cycle"] for h in rr[0]["history"]])
        g = lambda k: np.nanmean([[h[k] for h in r["history"]] for r in rr], axis=0)  # noqa: E731
        axs[0].plot(t, g("relief") * 100, color=BLUE, ls=ls, label=lab)
        axs[1].plot(t, g("dfc_upper"), color=COARSE_C, ls=ls, label=lab)
        if ob:
            axs[2].plot(t, g("fc_upper_swash"), color=COARSE_C, ls="-", label="upper swash")
            axs[2].plot(t, g("fc_storm_zone"), color=INK2, ls="-", label="above the calm-weather run-up limit")
    for ax in axs:
        ax.axvspan(400, 500, color=MUTED, alpha=0.2, lw=0)
    axs[0].text(405, 3, "storm", fontsize=8, color=INK2)
    axs[0].set_ylabel("cusp relief (cm)")
    axs[0].set_ylim(0, 30)
    axs[0].set_title("A storm with oblique swash planes the cusps and erases the sorting; both return")
    axs[0].legend(loc="lower left", fontsize=7.5)
    axs[1].set_ylabel("horn minus bay coarse\nfraction, upper swash")
    axs[1].set_ylim(0, None)
    axs[2].set_ylabel("surface coarse fraction\n(oblique storm)")
    axs[2].legend(loc="lower right", fontsize=7.5)
    axs[2].set_xlabel("swash cycles")
    axs[2].set_xlim(200, 1000)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_storm.png"))
    plt.close(fig)


def fig_strat_infil():
    e8, e4 = L("E8"), L("E4")
    fig, axs = plt.subplots(1, 2, figsize=(10.2, 3.6), gridspec_kw=dict(width_ratios=[0.8, 1.2]))
    ax = axs[0]
    horn = np.mean([r["horn"] for r in e8], axis=0)
    bay = np.mean([r["bay"] for r in e8], axis=0)
    depth = (np.arange(horn.size) + 0.5)
    ax.plot(horn[:20], depth[:20], color=COARSE_C, marker="o", ms=3, label="under horns")
    ax.plot(bay[:20], depth[:20], color=FINE_C, marker="s", ms=3, label="under bays")
    ax.axvline(0.7, color=MUTED, lw=0.6, ls="--")
    ax.text(0.702, 19.4, "bulk", fontsize=7, color=INK2)
    ax.axhspan(0, 2, color=MUTED, alpha=0.15, lw=0)
    ax.text(0.706, 1.5, "2 cm active layer", fontsize=7, color=INK2)
    ax.invert_yaxis()
    ax.set_xlabel("coarse fraction")
    ax.set_ylabel("depth below the bed surface (cm)")
    ax.set_title("Horns: coarsening-upward package")
    ax.legend(loc="lower right", fontsize=7.5)
    ax = axs[1]
    for kind, fc, c, mk, lab in (("uniform", 0.7, BLUE, "o", "same loss everywhere (30% sand bed)"),
                                 ("comp", 0.9, COARSE_C, "s", "loss tied to composition, 10% sand bed"),
                                 ("comp", 0.7, ORANGE, "v", "loss tied to composition, 30% sand bed")):
        rr = sorted([d for d in e4 if d["kind"] == kind and abs(d["fc0"] - fc) < 1e-9], key=lambda q: q["water"],
                    reverse=True)
        ax.plot([(1 - d["water"]) * 100 for d in rr], [d["relief"] * 100 for d in rr], color=c, marker=mk, label=lab)
    ax.set_xlabel("water lost per swash at cycle 600, after the bed has adjusted (%)")
    ax.set_ylabel("cusp relief after 600 cycles (cm)")
    ax.set_title("Too much infiltration replaces cusps with a berm")
    ax.legend(loc="lower left", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_strat_infiltration.png"))
    plt.close(fig)


def fig_longrun():
    e = L("E12")["reference"]
    t = np.array(e["cycle"])
    fig, axs = plt.subplots(1, 3, figsize=(11.2, 3.2))
    for ax, key, lab, c, sc in ((axs[0], "dfc_upper", "horn minus bay coarse fraction,\nupper swash", COARSE_C, 1),
                                (axs[1], "relief", "cusp relief (cm)", BLUE, 100),
                                (axs[2], "n_horns", "horns in 29.2 m", INK2, 1)):
        m, sd = np.array(e[key]) * sc, np.array(e[key + "_sd"]) * sc
        ax.fill_between(t, m - sd, m + sd, color=c, alpha=0.18, lw=0)
        ax.plot(t, m, color=c)
        ax.set_xlabel("swash cycles")
        ax.set_ylabel(lab)
        ax.set_ylim(0, None)
    axs[0].set_title("Contrast peaks early, then fades")
    axs[1].set_title("Relief keeps growing slowly")
    axs[2].set_title("Cusps merge")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, "mix_longrun.png"))
    plt.close(fig)


if __name__ == "__main__":
    for f in (fig_maps, fig_knockout, fig_dose_bulk, fig_timing, fig_memory, fig_storm, fig_strat_infil, fig_longrun):
        f()
        print("drew", f.__name__)
