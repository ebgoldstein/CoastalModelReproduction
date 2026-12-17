"""
Reproduce the in-scope MODEL-GENERATED figures from Roelvink et al. (2009)
with the from-scratch 1D XBeach core in model.py.

Run from inside xbeach/:
    ../.venv/bin/python reproduce_figures.py

Writes:
    figures/analytical_runup_comparison.png   (NLSW flow-solver benchmark)
    figures/lip11d_HrmsHI_comparison.png      (Fig 2 middle-left)
    figures/lip11d_setup_comparison.png       (Fig 2 top-right)
    figures/lip11d_HrmsLO_comparison.png      (Fig 2 middle-right)
    figures/lip11d_hydro_panels.png           (Fig 2 multi-panel summary)
    figures/lip11d_profile_comparison.png     (Fig 4: 0 h vs 8 h profile)

Runtime ~30-60 s total on a laptop (all cases kept tractable).
"""
from __future__ import annotations

import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))

from tools.digitize import load_series_csv
from tools.validate import overlay_comparison, agreement_metrics, model_on_published_x
import cases

FIG = os.path.join(HERE, "figures")
DIG = os.path.join(HERE, "digitized")
os.makedirs(FIG, exist_ok=True)


def fig_analytical():
    """Analytical NLSW benchmark: Sampson/Thacker parabolic-basin oscillation.
    Exact moving-shoreline solution of the frictionless NLSW equations -- a
    direct quantitative test of the flow solver underlying the runup cases."""
    r = cases.analytical_basin()
    x, zb = r["x"], r["zb"]
    zm, ze, wet = r["zs_model"], r["zs_exact"], r["wet"]
    met = agreement_metrics(ze[wet], zm[wet])

    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.fill_between(x, -2, zb, color="0.8")
    ax.plot(x, zb, "k", lw=2, label="parabolic bed")
    ax.plot(x, ze, "r--", lw=2, label="exact (Sampson/Thacker)")
    ax.plot(x, np.where(wet, zm, np.nan), "C0-", lw=2, label="this model (NLSW)")
    ax.set_xlabel("x (m)"); ax.set_ylabel("water surface / bed z (m)")
    ax.set_ylim(-1, 16)
    ax.set_title("Analytical NLSW benchmark: parabolic-basin moving shoreline (2 periods)")
    ax.legend(loc="upper center")
    txt = f"RMSE={met['rmse']:.3f} m  ({met['pct_of_range']:.2f}% of range)  n={met['n']}"
    ax.text(0.02, 0.02, txt, transform=ax.transAxes, fontsize=9, va="bottom",
            bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    fig.tight_layout()
    out = os.path.join(FIG, "analytical_runup_comparison.png")
    fig.savefig(out, dpi=150); plt.close(fig)
    return out, met


def fig_lip11d_hydro(duration=900.0, spinup=180.0):
    """LIP11D-2E wave transformation (Fig 2): Hrms_HI, setup, Hrms_LO."""
    r = cases.lip11d_hydro(duration=duration, spinup=spinup)
    x = r["x"]
    results = {}

    def finite(curve):
        """Drop NaN (swash-masked) cells so interpolation/plotting is clean."""
        g = np.isfinite(curve)
        return x[g], curve[g]

    # --- Hrms_HI (Fig 2 middle-left) ---
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_HrmsHI_meas.csv"))
    met = overlay_comparison(os.path.join(FIG, "lip11d_HrmsHI_comparison.png"),
                             xp, yp, model_xy=finite(r["Hrms_HI"]),
                             title="LIP11D-2E Fig 2: HF (short-wave) rms wave height",
                             xlabel="x (m)", ylabel="Hrms,HI (m)",
                             published_label="measured (Fig 2)",
                             model_label="this model")
    results["Hrms_HI"] = met

    # --- mean water level / setup (Fig 2 top-right) ---
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_setup_meas.csv"))
    met = overlay_comparison(os.path.join(FIG, "lip11d_setup_comparison.png"),
                             xp, yp, model_xy=(x, r["mean_zs"]),
                             title="LIP11D-2E Fig 2: mean water level (setup)",
                             xlabel="x (m)", ylabel="mean w.l. (m)",
                             published_label="measured (Fig 2)",
                             model_label="this model")
    results["setup"] = met

    # --- Hrms_LO (Fig 2 middle-right): infragravity wave height ---
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_HrmsLO_meas.csv"))
    met = overlay_comparison(os.path.join(FIG, "lip11d_HrmsLO_comparison.png"),
                             xp, yp, model_xy=finite(r["Hrms_LO"]),
                             title="LIP11D-2E Fig 2: LF (infragravity) rms wave height",
                             xlabel="x (m)", ylabel="Hrms,LO (m)",
                             published_label="measured (Fig 2)",
                             model_label="this model")
    results["Hrms_LO"] = met

    # --- Urms_HI (Fig 2 bottom-left): HF orbital velocity ---
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_UrmsHI_meas.csv"))
    met = overlay_comparison(os.path.join(FIG, "lip11d_UrmsHI_comparison.png"),
                             xp, yp, model_xy=finite(r["Urms_HI"]),
                             title="LIP11D-2E Fig 2: HF orbital velocity",
                             xlabel="x (m)", ylabel="Urms,HI (m/s)",
                             published_label="measured (Fig 2)",
                             model_label="this model")
    results["Urms_HI"] = met

    # --- Urms_LO (Fig 2 bottom-right): LF orbital velocity ---
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_UrmsLO_meas.csv"))
    met = overlay_comparison(os.path.join(FIG, "lip11d_UrmsLO_comparison.png"),
                             xp, yp, model_xy=finite(r["Urms_LO"]),
                             title="LIP11D-2E Fig 2: LF orbital velocity",
                             xlabel="x (m)", ylabel="Urms,LO (m/s)",
                             published_label="measured (Fig 2)",
                             model_label="this model")
    results["Urms_LO"] = met

    # --- multi-panel summary mimicking Fig 2 layout ---
    fig, axs = plt.subplots(2, 2, figsize=(11, 7))
    # bed + WL
    ax = axs[0, 0]
    ax.plot(x, r["zb"], "k", lw=1.5, label="bed")
    ax.plot(x, r["mean_zs"], "C0", lw=1.5, label="mean w.l. (model)")
    ax.set_ylabel("z (m)"); ax.set_title("bed level & mean w.l."); ax.legend(fontsize=8)
    # Hrms_HI
    ax = axs[0, 1]
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_HrmsHI_meas.csv"))
    ax.plot(x, r["Hrms_HI"], "C0", lw=2, label="model")
    ax.plot(xp, yp, "ks", mfc="none", label="measured")
    ax.set_ylabel("Hrms,HI (m)"); ax.set_title("HF wave height"); ax.legend(fontsize=8)
    # Hrms_LO
    ax = axs[1, 0]
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_HrmsLO_meas.csv"))
    ax.plot(x, r["Hrms_LO"], "C0", lw=2, label="model")
    ax.plot(xp, yp, "ks", mfc="none", label="measured")
    ax.set_ylabel("Hrms,LO (m)"); ax.set_xlabel("x (m)")
    ax.set_title("LF (infragravity) wave height"); ax.legend(fontsize=8)
    # setup
    ax = axs[1, 1]
    xp, yp = load_series_csv(os.path.join(DIG, "lip11d_setup_meas.csv"))
    ax.plot(x, r["mean_zs"], "C0", lw=2, label="model")
    ax.plot(xp, yp, "ks", mfc="none", label="measured")
    ax.set_ylabel("mean w.l. (m)"); ax.set_xlabel("x (m)")
    ax.set_ylim(4.55, 4.70); ax.set_xlim(0, 200)
    ax.set_title("mean water level (setup)"); ax.legend(fontsize=8)
    fig.suptitle("LIP11D-2E hydrodynamics (Fig 2) -- this model vs measured")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "lip11d_hydro_panels.png"), dpi=150)
    plt.close(fig)
    return results


def fig_lip11d_profile(hydro_time=2880.0):
    """LIP11D-2E dune-erosion profile evolution (Fig 4): 0 h vs 8 h."""
    r = cases.lip11d_morpho(hydro_time=hydro_time, fmor=10.0)
    x, zi, zf = r["x"], r["zb_init"], r["zb_final"]

    x0, z0 = load_series_csv(os.path.join(DIG, "lip11d_prof_0h.csv"))
    x8, z8 = load_series_csv(os.path.join(DIG, "lip11d_prof_8h_meas.csv"))

    # compare modelled 8h profile with measured 8h profile over the dune region
    z8_model_on_meas = model_on_published_x(x8, x, zf)
    met = agreement_metrics(z8, z8_model_on_meas)

    fig, ax = plt.subplots(figsize=(8.5, 5))
    ax.plot(x, zi, "k-", lw=1.5, label="0 h (initial)")
    ax.plot(x8, z8, "b-", lw=2.5, alpha=0.6, label="8 h measured (Fig 4)")
    ax.plot(x, zf, "C0--", lw=2, label="8 h this model")
    ax.set_xlim(100, 200); ax.set_ylim(2, 6)
    ax.set_xlabel("x (m)"); ax.set_ylabel("z_b (m)")
    ax.set_title("LIP11D-2E dune erosion (Fig 4): profile after 8 h")
    ax.legend(loc="upper left")
    txt = (f"8h profile RMSE={met['rmse']:.3f} m  "
           f"({met['pct_of_range']:.2f}% of range)  n={met['n']}")
    ax.text(0.02, 0.02, txt, transform=ax.transAxes, fontsize=9, va="bottom",
            bbox=dict(boxstyle="round", fc="white", ec="0.7"))
    fig.tight_layout()
    out = os.path.join(FIG, "lip11d_profile_comparison.png")
    fig.savefig(out, dpi=150); plt.close(fig)
    return out, met


def main():
    t0 = time.time()
    print("=" * 70)
    print("Reproducing in-scope figures from Roelvink et al. (2009)")
    print("=" * 70)

    print("\n[1/3] Analytical NLSW benchmark (parabolic-basin runup)...")
    out, met = fig_analytical()
    print(f"      {os.path.basename(out)}  RMSE={met['rmse']:.3f} m "
          f"({met['pct_of_range']:.2f}% of range)")

    print("\n[2/3] LIP11D-2E wave transformation (Fig 2)...")
    res = fig_lip11d_hydro()
    for k, m in res.items():
        print(f"      {k:10s}  RMSE={m['rmse']:.4f}  "
              f"({m['pct_of_range']:.1f}% of range)  n={m['n']}")

    print("\n[3/3] LIP11D-2E dune-erosion profile (Fig 4)...")
    out, met = fig_lip11d_profile()
    print(f"      {os.path.basename(out)}  8h-profile RMSE={met['rmse']:.3f} m "
          f"({met['pct_of_range']:.2f}% of range)")

    print("\n" + "=" * 70)
    print(f"Done. Total runtime: {time.time() - t0:.1f} s")
    print(f"Figures written to: {FIG}")
    print("=" * 70)


if __name__ == "__main__":
    main()
