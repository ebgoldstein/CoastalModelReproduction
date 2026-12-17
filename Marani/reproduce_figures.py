"""
Reproduce ALL model-generated figures of Marani et al. (2010, JGR), the 2007 GRL
letter (+ Auxiliary Material), from the from-scratch implementation in model.py,
overlaying the model output against data digitized from the published figures and
reporting quantitative agreement metrics.

The wind-wave erosion closure now follows Carniello et al. (2005, JGR Earth Surface,
doi:10.1029/2004JF000232) -- see model.py and README.md.

Run from inside Marani/:
    ../.venv/bin/python reproduce_figures.py

Outputs <fig>_comparison.png / <fig>.png into Marani/figures/ and prints an
agreement table.  Figures reproduced (model output; pure field maps/photos/schematics
are skipped):

  2010:  Fig 2a tau(D,Uw),  Fig 2b (tau-tc)/tc,
         Fig 3a-d r(z)/m(z)/Bs(z),  Fig 4a-c phase portraits + subtidal phase line,
         Fig 5a-d QS/QT/QO/E,  Fig 6a-f QS/QT/(QS+QT) at two velocities,
         Fig 7a-b dz/dt(z),  Fig 8a-b gamma sensitivity,
         Fig 9a-c bifurcation z_eq(R),  Fig 10 z_eq(C0),  Fig 11 hysteresis.
  2007:  Fig 1A phase portrait + Jacobian inset,  Fig 1B bifurcation,
         Fig 2A-D dz/dt(z),  Fig 3A sediment-scenario dz/dt(z).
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

FIGDIR = os.path.join(os.path.dirname(__file__), "figures")
DIGDIR = os.path.join(os.path.dirname(__file__), "digitized")
os.makedirs(FIGDIR, exist_ok=True)

results = {}   # fig -> metrics dict


def _dig(name):
    return load_series_csv(os.path.join(DIGDIR, name))


def _metric(key, yp, ym, data_range=None):
    met = agreement_metrics(yp, ym, data_range=data_range)
    results[key] = met
    return met


# ==================================================================================
# Fig 2a : bottom shear stress tau vs water depth for several wind speeds
# ==================================================================================
def fig2a():
    p = M.MaraniParams()
    winds = [(4, "Uw4"), (5, "Uw5"), (10, "Uw10"), (15, "Uw15"), (20, "Uw20")]
    fig, ax = plt.subplots(figsize=(7, 5))
    D = np.linspace(0.05, 4.3, 220)
    allp, allm = [], []
    for i, (Uw, name) in enumerate(winds):
        xp, yp = _dig(f"fig2a_tau_{name}.csv")
        ym = np.array([M.tau_of_depth(d, Uw, p) for d in D])
        c = f"C{i}"
        ax.plot(D, ym, "-", color=c, lw=2, label=f"model Uw={Uw}")
        ax.plot(xp, yp, "o", color=c, ms=3, mfc="none", alpha=0.5)
        allp.append(yp); allm.append(model_on_published_x(xp, D, ym))
    ax.set_xlabel("water depth D [m]"); ax.set_ylabel(r"$\tau$ [Pa]")
    ax.set_title("Fig 2a: wind-wave bed shear stress (Carniello closure)")
    ax.legend(fontsize=8); ax.set_ylim(0, 1.0); ax.set_xlim(0, 4.5)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig2a_comparison.png"), dpi=130)
    plt.close(fig)
    _metric("Fig2a  tau(D,Uw)", np.concatenate(allp), np.concatenate(allm), data_range=1.0)


# ==================================================================================
# Fig 2b : tidally-averaged excess shear (tau-tc)/tc vs elevation, +/- MPB
# ==================================================================================
def fig2b():
    fig, ax = plt.subplots(figsize=(7, 5))
    z = np.linspace(-3.5, 0.45, 100)
    for i, Uw in enumerate((5, 10, 15, 20)):
        c = f"C{i}"
        for mpb, ls in [(True, "--"), (False, "-")]:
            p = M.MaraniParams(mpb=mpb, vegetation=False)
            ex = np.array([_mean_excess(zi, Uw, p) for zi in z])
            ax.plot(z, ex, ls, color=c, lw=1.6,
                    label=f"Uw={Uw} {'MPB' if mpb else 'no MPB'}" if i == 0 or True else None)
    ax.set_xlabel("z [m above MSL]"); ax.set_ylabel(r"$\langle(\tau-\tau_c)/\tau_c\rangle_+$")
    ax.set_title("Fig 2b: tidally-averaged excess shear (solid=no MPB, dashed=MPB)")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig2b_excess_shear.png"), dpi=130)
    plt.close(fig)


def _mean_excess(z, Uw, p):
    w = 2 * np.pi / p.T
    t = np.linspace(0, p.T, 400)
    D = p.H * np.sin(w * t) - z
    tc = M.tauc(z, p)
    tau = M.bed_shear_stress_vec(D, Uw, p)
    ex = np.clip((tau - tc) / tc, 0.0, None)
    ex[D <= 1e-3] = 0.0
    return np.trapz(ex, t) / p.T


# ==================================================================================
# Fig 3 : r(z), m(z), Bs(z)  (analytic linear vegetation forms)
# ==================================================================================
def fig3():
    z = np.linspace(0, 0.5, 100)
    fig, axes = plt.subplots(2, 2, figsize=(10, 8))
    for col, vt in enumerate(["multispecies", "spartina"]):
        p = M.MaraniParams(veg_type=vt)
        axes[0, col].plot(z, [M.r_of_z(zi, p) for zi in z], "C0-", label="r(z)")
        axes[0, col].plot(z, [M.m_of_z(zi, p) for zi in z], "C3--", label="m(z)")
        axes[0, col].set_title(f"Fig 3 {'a' if col==0 else 'c'}: {vt} r(z), m(z)")
        axes[0, col].legend(); axes[0, col].set_xlabel("z [m]"); axes[0, col].set_ylabel("rate [1/yr]")
        axes[1, col].plot(z, M.Bs_of_z(z, p) * 1000, "C2-")
        axes[1, col].set_title(f"Fig 3 {'b' if col==0 else 'd'}: {vt} Bs(z)")
        axes[1, col].set_xlabel("z [m]"); axes[1, col].set_ylabel(r"Bs [g/m$^2$]")
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig3_veg.png"), dpi=130)
    plt.close(fig)


# ==================================================================================
# Fig 4 : phase portraits (z,B) multispecies/Spartina + subtidal 1-D phase line
# ==================================================================================
def fig4():
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))
    for ax, vt, panel, zeq in [(axes[0], "multispecies", "a", 0.31),
                               (axes[1], "spartina", "b", 0.28)]:
        p = M.MaraniParams(veg_type=vt, C0=20e-3, R=3.5e-3)
        zg = np.linspace(0.01, 0.49, 12); Bg = np.linspace(0.03, 1.0, 12)
        Z, B = np.meshgrid(zg, Bg); dZ = np.zeros_like(Z); dB = np.zeros_like(B)
        for i in range(Z.shape[0]):
            for j in range(Z.shape[1]):
                dZ[i, j] = M.dzdt(Z[i, j], B[i, j], p) * 1000
                dB[i, j] = M.dBdt(Z[i, j], B[i, j], p) * 1000
        mag = np.hypot(dZ, dB); mag[mag == 0] = 1
        ax.quiver(Z, B * 1000, dZ / mag, dB / mag, color="0.6", angles="xy", scale=25, width=0.004)
        zz = np.linspace(0, 0.5, 100)
        ax.plot(zz, M.Bs_of_z(zz, p) * 1000, "C2-", lw=2, label="Bs(z)")
        for z0, B0 in [(0.45, 0.15), (0.05, 0.9), (0.45, 0.95), (0.15, 0.2)]:
            t, zt, Bt = M.simulate(z0, B0, p, t_years=400, n_eval=400)
            ax.plot(zt, Bt * 1000, "C0-", lw=1, alpha=0.8)
        eqs = [e for e in M.find_equilibria(p, n=200) if e["stable"] and e["z"] > 0]
        for e in eqs:
            ax.plot(e["z"], M.Bs_of_z(e["z"], p) * 1000, "ko", ms=9, zorder=5)
        ax.axvline(zeq, color="C3", ls=":", lw=1, label=f"paper z_eq={zeq}")
        ax.set_xlabel("z [m above MSL]"); ax.set_ylabel(r"B [g/m$^2$]")
        ax.set_title(f"Fig 4{panel}: phase portrait ({vt})")
        ax.set_xlim(0, 0.5); ax.set_ylim(0, 1050); ax.legend(fontsize=8)
    # 4c : subtidal 1-D phase line dz/dt vs z (B=0)
    ax = axes[2]
    p = M.MaraniParams(veg_type="multispecies", C0=20e-3, R=3.5e-3)
    zs = np.linspace(-2.6, 0.0, 160)
    dz = np.array([M.dzdt(zi, 0.0, p) for zi in zs]) * 1000
    ax.plot(zs, dz, "C0-", lw=2)
    ax.axhline(0, color="k", lw=0.7, ls="--")
    ax.axvline(-2.0, color="C3", ls=":", lw=1, label="paper z_eq=-2.0")
    # mark model subtidal zero
    roots = _zero_crossings(zs, dz)
    for r in roots:
        ax.plot(r, 0, "ko", ms=8)
    ax.set_xlabel("z [m above MSL]"); ax.set_ylabel("dz/dt [mm/yr]")
    ax.set_title("Fig 4c: subtidal 1-D phase line (B=0)")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig4_phase_portraits.png"), dpi=130)
    plt.close(fig)
    # checkpoint metric: model subtidal eq vs paper -2.0
    if roots:
        sub = min(roots, key=lambda r: abs(r + 2.0))
        _metric("Fig4c  subtidal z_eq", np.array([-2.0]), np.array([sub]), data_range=1.0)


def _zero_crossings(x, y):
    out = []
    for i in range(len(x) - 1):
        if y[i] == 0:
            out.append(x[i])
        elif y[i] * y[i + 1] < 0:
            out.append(x[i] + (x[i + 1] - x[i]) * (-y[i]) / (y[i + 1] - y[i]))
    return out


# ==================================================================================
# Fig 5 : yearly-averaged fluxes vs elevation
# ==================================================================================
def fig5():
    z = np.linspace(-3.5, 0.49, 140)

    # 5a settling flux (Spartina, solid)
    p = M.MaraniParams(veg_type="spartina")
    QS = np.array([M.QS_QT(zi, float(M.Bs_of_z(zi, p)) if zi >= 0 else 0.0, p)[0]
                   for zi in z]) * 1000
    xp, yp = _dig("fig5a_QS_spartina.csv")
    m = overlay_comparison(os.path.join(FIGDIR, "fig5a_QS_comparison.png"), xp, yp, (z, QS),
                           title="Fig 5a: settling flux QS(z) (Spartina)",
                           xlabel="z [m above MSL]", ylabel="QS [mm/yr]")
    results["Fig5a  QS(z)"] = m

    # 5b trapping flux QT(z), intertidal, both veg types
    fig, ax = plt.subplots(figsize=(7, 5))
    zc = np.linspace(0.0, 0.5, 120)
    for vt, ls, fn in [("spartina", "-", "fig5b_QT_spartina.csv"),
                       ("multispecies", "--", "fig5b_QT_multispecies.csv")]:
        p = M.MaraniParams(veg_type=vt)
        QT = np.array([M.QS_QT(zi, float(M.Bs_of_z(zi, p)), p)[1] for zi in zc]) * 1000
        ax.plot(zc, QT, ls, color="C0", lw=2, label=f"model {vt}")
        xp, yp = _dig(fn)
        ax.plot(xp, yp, "o", color="C3", mfc="none", ms=4)
        results[f"Fig5b  QT(z) {vt}"] = agreement_metrics(
            yp, model_on_published_x(xp, zc, QT), data_range=0.5)
    ax.set_xlabel("z [m above MSL]"); ax.set_ylabel("QT [mm/yr]")
    ax.set_title("Fig 5b: trapping flux QT(z)  (markers=digitized)")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig5b_QT_comparison.png"), dpi=130)
    plt.close(fig)

    # 5c organic flux QO(z), both cases
    for vt, fn in [("multispecies", "fig5c_QO_multispecies.csv"),
                   ("spartina", "fig5c_QO_spartina.csv")]:
        p = M.MaraniParams(veg_type=vt)
        zc = np.linspace(0, 0.5, 80)
        QO = np.array([M.QO(float(M.Bs_of_z(zi, p)), p) for zi in zc]) * 1000
        xp, yp = _dig(fn)
        results[f"Fig5c  QO(z) {vt}"] = overlay_comparison(
            os.path.join(FIGDIR, f"fig5c_QO_{vt}_comparison.png"), xp, yp, (zc, QO),
            title=f"Fig 5c: organic flux QO(z) ({vt})",
            xlabel="z [m above MSL]", ylabel="QO [mm/yr]")

    # 5d erosion E(z) no-biology
    p = M.MaraniParams(mpb=False, vegetation=False)
    zd = np.linspace(-2.6, 0.45, 120)
    E = np.array([M.erosion(zi, 0.0, p) for zi in zd]) * 1000
    xp, yp = _dig("fig5d_E_nobiology.csv")
    results["Fig5d  E(z) no-biology"] = overlay_comparison(
        os.path.join(FIGDIR, "fig5d_E_comparison.png"), xp, yp, (zd, E),
        title="Fig 5d: erosion E(z) (no biology)",
        xlabel="z [m above MSL]", ylabel="E [mm/yr]")


# ==================================================================================
# Fig 6 : QS, QT, QS+QT vs z for U=0.02 and U=0.10 m/s (trapping insensitivity)
# ==================================================================================
def fig6():
    fig, axes = plt.subplots(2, 3, figsize=(15, 9))
    z = np.linspace(-0.5, 0.5, 120)
    for row, U in enumerate((0.02, 0.10)):
        for col, (lab, idx) in enumerate([("QS", 0), ("QT", 1), ("QS+QT", 2)]):
            ax = axes[row, col]
            for vt, ls in [("spartina", "-"), ("multispecies", "--")]:
                p = M.MaraniParams(veg_type=vt, U=U)
                qs, qt = [], []
                for zi in z:
                    B = float(M.Bs_of_z(zi, p)) if zi >= 0 else 0.0
                    a, b = M.QS_QT(zi, B, p)
                    qs.append(a * 1000); qt.append(b * 1000)
                qs = np.array(qs); qt = np.array(qt)
                y = {0: qs, 1: qt, 2: qs + qt}[idx]
                ax.plot(z, y, ls, color="C0", lw=2, label=vt)
            ax.set_title(f"Fig 6: {lab}, U={U} m/s")
            ax.set_xlabel("z [m above MSL]"); ax.set_ylabel(f"{lab} [mm/yr]")
            if row == 0 and col == 0:
                ax.legend(fontsize=8)
            # overlays where available
            if U == 0.02 and idx == 0:
                xp, yp = _dig("fig6a_QS_U002.csv"); ax.plot(xp, yp, "C3o", mfc="none", ms=4)
            if U == 0.02 and idx == 2:
                xp, yp = _dig("fig6c_QSQT_U002.csv"); ax.plot(xp, yp, "C3o", mfc="none", ms=4)
            if U == 0.10 and idx == 1:
                xp, yp = _dig("fig6e_QT_U010_spartina.csv"); ax.plot(xp, yp, "C3o", mfc="none", ms=4)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig6_QSQT_velocity.png"), dpi=120)
    plt.close(fig)


# ==================================================================================
# Fig 7 : dz/dt vs z (multispecies & Spartina), C0=10 & 20, R=3.5
# ==================================================================================
def _dzdt_curve(p, zs_sub, zs_marsh):
    dzs = np.array([M.dzdt(zi, 0.0, p) for zi in zs_sub]) * 1000
    dzm = np.array([M.dzdt(zi, float(M.Bs_of_z(zi, p)), p) for zi in zs_marsh]) * 1000
    return np.concatenate([zs_sub, zs_marsh]), np.concatenate([dzs, dzm])


def fig7():
    for panel, vt, eq20, eq10 in [
            ("a", "multispecies", "fig7a_equilibria_multispecies.csv",
             "fig7a_equilibria_multispecies_C10.csv"),
            ("b", "spartina", "fig7b_equilibria_spartina.csv",
             "fig7b_equilibria_spartina_C10.csv")]:
        fig, ax = plt.subplots(figsize=(7, 5))
        zsub = np.linspace(-3.0, -0.02, 120); zmar = np.linspace(0.005, 0.5, 80)
        for C0, c in [(20e-3, "C0"), (10e-3, "C1")]:
            p = M.MaraniParams(veg_type=vt, C0=C0, R=3.5e-3)
            zmod, dmod = _dzdt_curve(p, zsub, zmar)
            ax.plot(zsub, dmod[:len(zsub)], "-", color=c, lw=2, label=f"C0={C0*1000:.0f}")
            ax.plot(zmar, dmod[len(zsub):], "-", color=c, lw=2)
        # no-biology dotted
        pnb = M.MaraniParams(veg_type=vt, C0=20e-3, R=3.5e-3, vegetation=False, mpb=False)
        znb = np.linspace(-2.6, 0.45, 120)
        ax.plot(znb, np.array([M.dzdt(zi, 0.0, pnb) for zi in znb]) * 1000, "r:", lw=1.5,
                label="no biology")
        ax.axhline(0, color="k", lw=0.6, ls="--")
        # equilibria overlays
        xp, yp = _dig(eq20); ax.plot(xp, yp, "ks", ms=8, mfc="none", label="paper eq (C0=20)")
        xp2, yp2 = _dig(eq10); ax.plot(xp2, yp2, "k^", ms=8, mfc="none", label="paper eq (C0=10)")
        ax.set_xlabel("z [m above MSL]"); ax.set_ylabel("dz/dt [mm/yr]")
        ax.set_title(f"Fig 7{panel}: dz/dt vs z ({vt}, R=3.5)")
        ax.set_ylim(-20, 10); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, f"fig7{panel}_dzdt_comparison.png"), dpi=130)
        plt.close(fig)
        # metric: model marsh equilibrium vs paper (C0=20)
        p = M.MaraniParams(veg_type=vt, C0=20e-3, R=3.5e-3)
        eqs = M.find_equilibria(p, n=400)
        zstab = [e["z"] for e in eqs if e["stable"]]
        if zstab:
            marsh = [z for z in zstab if z > 0]
            paper_marsh = yp[xp > 0] if np.any(xp > 0) else None
            paper_marsh_z = xp[xp > 0]
            if marsh and len(paper_marsh_z):
                mm = min(marsh, key=lambda z: abs(z - paper_marsh_z[0]))
                results[f"Fig7{panel}  marsh z_eq ({vt})"] = agreement_metrics(
                    np.array([paper_marsh_z[0]]), np.array([mm]), data_range=1.0)


# ==================================================================================
# Fig 8 : dz/dt vs z, gamma sensitivity, marsh equilibrium vs gamma
# ==================================================================================
def fig8():
    # Paper Fig 8 shows the FULL dz/dt(z) curves (subtidal + intertidal) for the two
    # vegetation cases and three gamma values; the gamma sensitivity only shifts the
    # marsh-equilibrium zero.  We plot the full curves and also extract the marsh
    # equilibrium vs gamma as the quantitative checkpoint (caption values).
    for panel, vt, fn in [("a", "spartina", "fig8a_marsheq_vs_gamma_spartina.csv"),
                          ("b", "multispecies", "fig8b_marsheq_vs_gamma_multispecies.csv")]:
        fig, ax = plt.subplots(figsize=(7, 5))
        zsub = np.linspace(-3.0, -0.02, 120); zmar = np.linspace(0.005, 0.5, 100)
        model_z = []
        gammas = [1e-3, 2e-3, 3e-3]
        for g, c in zip(gammas, ["C0", "C1", "C2"]):
            p = M.MaraniParams(veg_type=vt, gamma=g, C0=20e-3, R=3.5e-3)
            dsub = np.array([M.dzdt(zi, 0.0, p) for zi in zsub]) * 1000
            dzm = np.array([M.dzdt(zi, float(M.Bs_of_z(zi, p)), p) for zi in zmar]) * 1000
            ax.plot(zsub, dsub, "-", color=c, lw=2)
            ax.plot(zmar, dzm, "-", color=c, lw=2, label=f"$\\gamma$={g*1e3:.0f}e-3")
            roots = _zero_crossings(zmar, dzm)
            marsh = [r for r in roots if r > 0.05]
            model_z.append(marsh[0] if marsh else np.nan)
        ax.axhline(0, color="k", lw=0.6, ls="--")
        ax.set_xlabel("z [m above MSL]"); ax.set_ylabel("dz/dt [mm/yr]")
        ax.set_title(f"Fig 8{panel}: gamma sensitivity ({vt})")
        ax.set_ylim(-20, 8); ax.legend(fontsize=8)
        fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, f"fig8{panel}_gamma_comparison.png"), dpi=130)
        plt.close(fig)
        xp, yp = _dig(fn)
        _metric(f"Fig8{panel}  marsh z_eq vs gamma ({vt})",
                yp, np.array(model_z), data_range=0.5)


# ==================================================================================
# Fig 9 : bifurcation diagram z_eq vs R
# ==================================================================================
def _branches_vs_R(p, R_values, n=400, zmin=-3.0):
    E_table = M.build_erosion_table(p, zmin=zmin, n=n)
    zs, Fs = M.build_F_table(p, zmin=zmin, n=n, E_table=E_table)
    pts_s, pts_u = [], []
    for R in R_values:
        for eq in M.equilibria_from_table(zs, Fs, R):
            (pts_s if eq["stable"] else pts_u).append((R, eq["z"]))
    return (np.array(pts_s) if pts_s else np.zeros((0, 2)),
            np.array(pts_u) if pts_u else np.zeros((0, 2)))


def fig9():
    panels = [("a", "multispecies", True, "fig9a_subtidal_stable.csv", "fig9a_marsh_stable.csv"),
              ("b", "spartina", True, None, "fig9b_marsh_stable.csv"),
              ("c", "nobiology", False, None, None)]
    for panel, vt, has_bio, sub_csv, marsh_csv in panels:
        if vt == "nobiology":
            p = M.MaraniParams(veg_type="multispecies", vegetation=False, mpb=False)
        else:
            p = M.MaraniParams(veg_type=vt)
        Rs = np.linspace(-16, 13, 140) * 1e-3
        pts, pts_u = _branches_vs_R(p, Rs)
        fig, ax = plt.subplots(figsize=(7, 5))
        if pts.size:
            ax.plot(pts[:, 0] * 1000, pts[:, 1], ".", color="k", ms=4, label="model stable")
        if pts_u.size:
            ax.plot(pts_u[:, 0] * 1000, pts_u[:, 1], ".", color="C3", ms=3, label="model unstable")
        if sub_csv:
            xp, yp = _dig(sub_csv); ax.plot(xp, yp, "s", color="C2", mfc="none", ms=5, label="dig subtidal")
        if marsh_csv:
            xpm, ypm = _dig(marsh_csv); ax.plot(xpm, ypm, "o", color="C3", mfc="none", ms=5, label="dig marsh")
        ax.axvline(3.5, color="k", ls="--", lw=0.7)
        ax.set_xlabel("R [mm/yr]"); ax.set_ylabel("z_eq [m above MSL]")
        ax.set_title(f"Fig 9{panel}: bifurcation ({vt})")
        ax.set_ylim(-3, 0.6); ax.legend(fontsize=7)
        fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, f"fig9{panel}_bifurcation_comparison.png"), dpi=130)
        plt.close(fig)
        if marsh_csv and pts.size:
            marsh = pts[pts[:, 1] > 0.0]
            if marsh.size:
                mb = marsh[np.argsort(marsh[:, 0])]
                m_on_p = np.interp(xpm, mb[:, 0] * 1000, mb[:, 1], left=np.nan, right=np.nan)
                results[f"Fig9{panel}  marsh branch"] = agreement_metrics(ypm, m_on_p, data_range=1.0)
        if sub_csv and pts.size:
            sub = pts[pts[:, 1] < -0.6]
            if sub.size:
                sb = sub[np.argsort(sub[:, 0])]
                m_on_p = np.interp(xp, sb[:, 0] * 1000, sb[:, 1], left=np.nan, right=np.nan)
                results[f"Fig9{panel}  subtidal branch"] = agreement_metrics(yp, m_on_p, data_range=2.0)


# ==================================================================================
# Fig 10 : equilibrium elevation vs C0
# ==================================================================================
def fig10():
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    overlays = {
        "spartina": [("fig10_sp_marsh_R35.csv", "marsh")],
        "multispecies": [("fig10_ms_marsh_R35.csv", "marsh"),
                         ("fig10_ms_subtidal_R35.csv", "subtidal")],
    }
    for ax, vt in zip(axes, ["spartina", "multispecies"]):
        p = M.MaraniParams(veg_type=vt)
        E_table = M.build_erosion_table(p, zmin=-3.0, n=250)
        C0s = np.linspace(2, 100, 50) * 1e-3
        F_tables = [M.build_F_table(M._copy_with(p, C0=C0), zmin=-3.0, n=250, E_table=E_table)
                    for C0 in C0s]
        for R, c in [(3.5e-3, "C0"), (5.0e-3, "C1")]:
            pts_s = []
            for C0, (zs, Fs) in zip(C0s, F_tables):
                for eq in M.equilibria_from_table(zs, Fs, R):
                    if eq["stable"]:
                        pts_s.append((C0 * 1000, eq["z"]))
            pts_s = np.array(pts_s)
            if pts_s.size:
                ax.plot(pts_s[:, 0], pts_s[:, 1], ".", color=c, ms=4, label=f"R={R*1000:.1f}")
        for fn, lab in overlays[vt]:
            xp, yp = _dig(fn); ax.plot(xp, yp, "o", color="C3", mfc="none", ms=4)
            # metric vs R=3.5 stable branch nearest
            pts_s35 = []
            for C0, (zs, Fs) in zip(C0s, F_tables):
                for eq in M.equilibria_from_table(zs, Fs, 3.5e-3):
                    if eq["stable"]:
                        pts_s35.append((C0 * 1000, eq["z"]))
            pts_s35 = np.array(pts_s35)
            if pts_s35.size:
                # pick branch points close to digitized y
                mvals = []
                for xx, yy in zip(xp, yp):
                    cand = pts_s35[np.abs(pts_s35[:, 0] - xx) < 6]
                    if cand.size:
                        mvals.append(cand[np.argmin(np.abs(cand[:, 1] - yy)), 1])
                    else:
                        mvals.append(np.nan)
                results[f"Fig10  {vt} {lab} branch"] = agreement_metrics(
                    yp, np.array(mvals), data_range=2.5)
        ax.set_xlabel("C0 [g/m3]"); ax.set_ylabel("z_eq [m above MSL]")
        ax.set_title(f"Fig 10 ({vt})"); ax.set_ylim(-2.6, 0.6); ax.set_xlim(0, 100)
        ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig10_vs_C0.png"), dpi=130)
    plt.close(fig)


# ==================================================================================
# Fig 11 : hysteresis under accelerating / decelerating RSLR (Spartina)
# ==================================================================================
def fig11():
    p0 = M.MaraniParams(veg_type="spartina", C0=20e-3)
    # bifurcation enlargement to find transition thresholds (marsh upper fold; flat->marsh)
    E_table = M.build_erosion_table(p0, zmin=-3.0, n=300)
    zs, Fs = M.build_F_table(p0, zmin=-3.0, n=300, E_table=E_table)
    Rgrid = np.linspace(3.0, 9.0, 240) * 1e-3
    # follow the marsh (upper) stable branch as R rises until it disappears (-> transition up)
    up_R = down_R = None
    marsh_exists = []
    flat_exists = []
    for R in Rgrid:
        eqs = M.equilibria_from_table(zs, Fs, R)
        stab = [e["z"] for e in eqs if e["stable"]]
        marsh_exists.append(any(z > 0.05 for z in stab))
        flat_exists.append(any(-0.5 < z < 0.05 for z in stab))
    marsh_exists = np.array(marsh_exists); flat_exists = np.array(flat_exists)
    # transition up: highest R where marsh exists
    if marsh_exists.any():
        up_R = Rgrid[np.where(marsh_exists)[0][-1]] * 1000
    # transition down (flat->marsh recovery): lowest R where marsh reappears scanning down
    # = lowest R at which marsh branch exists (same fold for spartina); use marsh onset
    if marsh_exists.any():
        down_R = Rgrid[np.where(marsh_exists)[0][0]] * 1000

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    # left: phase-space hysteresis loop via time integration with R(t) sinusoid 3.5->9->3.5
    ax = axes[0]
    p = M.MaraniParams(veg_type="spartina", C0=20e-3, R=3.5e-3)
    import model
    # simulate slow RSLR cycle
    years = 4000
    def rhs(t, y):
        z, B = y
        R = 6.25e-3 + 2.75e-3 * np.sin(2 * np.pi * t / years)  # 3.5..9 mm/yr
        pp = M._copy_with(p, R=R)
        # coarser intratidal quadrature in the long time integration (the hysteresis
        # loop is insensitive to it) keeps fig11 runtime reasonable
        return [M.dzdt(z, max(B, 0.0), pp, n_per_cycle=400, n_ero=200),
                M.dBdt(z, max(B, 0.0), pp)]
    from scipy.integrate import solve_ivp
    sol = solve_ivp(rhs, (0, years), [0.3, float(M.Bs_of_z(0.3, p))],
                    t_eval=np.linspace(0, years, 400), method="LSODA",
                    rtol=1e-5, atol=1e-8, max_step=8.0)
    ax.plot(sol.y[0], sol.y[1] * 1000, "C0-", lw=1.5)
    ax.set_xlabel("z [m above MSL]"); ax.set_ylabel(r"B [g/m$^2$]")
    ax.set_title("Fig 11 (top): hysteresis loop (z,B), Spartina, R: 3.5->9->3.5")
    ax.set_xlim(-0.5, 0.5); ax.set_ylim(0, 1050)
    # right: bifurcation enlargement w/ transitions
    ax = axes[1]
    pts, pts_u = _branches_vs_R(p0, np.linspace(3.0, 11, 160) * 1e-3, zmin=-1.0)
    if pts.size:
        ax.plot(pts[:, 0] * 1000, pts[:, 1], "k.", ms=4, label="stable")
    if pts_u.size:
        ax.plot(pts_u[:, 0] * 1000, pts_u[:, 1], "C3.", ms=3, label="unstable")
    if up_R:
        ax.axvline(up_R, color="C1", ls="--", label=f"model marsh fold R={up_R:.1f}")
    xp, yp = _dig("fig11_hysteresis_thresholds.csv")
    ax.axvline(7.2, color="C2", ls=":", label="paper up R=7.2")
    ax.axvline(5.5, color="C0", ls=":", label="paper down R=5.5")
    ax.set_xlabel("R [mm/yr]"); ax.set_ylabel("z_eq [m above MSL]")
    ax.set_title("Fig 11 (bottom): bifurcation enlargement / thresholds")
    ax.legend(fontsize=7); ax.set_ylim(-0.6, 0.6)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "fig11_hysteresis.png"), dpi=130)
    plt.close(fig)
    if up_R:
        results["Fig11  marsh->flat R threshold"] = agreement_metrics(
            np.array([7.2]), np.array([up_R]), data_range=3.0)


# ==================================================================================
# 2007 GRL figures (H=0.74 m, 2H=1.48 m)
# ==================================================================================
def p2007(vt="multispecies", **kw):
    """2007 GRL parameter set.  Differences from the 2010 reference set (Aux Material):
      - larger tidal range, 2H = 1.48 m  (H = 0.74 m);
      - organic-production coefficient gamma = 2.5e-3 m3/yr/kg (2010 uses 2.0e-3);
      - fluxes are divided by the sediment (grain) density rho_s, NOT the bulk
        density rho_b (2007 Aux: QS = C ws/rho_s, E = nu/rho_s).  We emulate this by
        setting porosity = 0 so that rho_b = rho_s(1-lambda) = rho_s = 2650 kg/m3.
    C0 and R default to the 20th-century Venice values; override via **kw."""
    kw.setdefault("C0", 20e-3)
    kw.setdefault("R", 3.5e-3)
    kw.setdefault("gamma", 2.5e-3)
    kw.setdefault("porosity", 0.0)
    return M.MaraniParams(H=0.74, veg_type=vt, **kw)


def fig2007_1():
    # 1A phase portrait + 1B bifurcation
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    p = p2007("multispecies")
    ax = axes[0]
    zg = np.linspace(0.01, 0.73, 12); Bg = np.linspace(0.05, 1.4, 12)
    Z, B = np.meshgrid(zg, Bg); dZ = np.zeros_like(Z); dB = np.zeros_like(B)
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            dZ[i, j] = M.dzdt(Z[i, j], B[i, j], p) * 1000
            dB[i, j] = M.dBdt(Z[i, j], B[i, j], p) * 1000
    mag = np.hypot(dZ, dB); mag[mag == 0] = 1
    ax.quiver(Z, B * 1000, dZ / mag, dB / mag, color="0.6", angles="xy", scale=25, width=0.004)
    zz = np.linspace(0, 0.74, 100)
    ax.plot(zz, M.Bs_of_z(zz, p) * 1000, "C2-", lw=2, label="Bs(z)")
    eqs = [e for e in M.find_equilibria(p, zmax=0.74, n=250) if e["stable"] and e["z"] > 0]
    for e in eqs:
        ax.plot(e["z"], M.Bs_of_z(e["z"], p) * 1000, "ko", ms=9)
    ax.set_xlabel("z [m a.m.s.l.]"); ax.set_ylabel(r"B [g/m$^2$]")
    ax.set_title("2007 Fig 1A: phase portrait (H=0.74)"); ax.legend(fontsize=8)
    ax.set_xlim(0, 0.8)
    # 1B bifurcation
    ax = axes[1]
    pts, pts_u = _branches_vs_R(p2007("multispecies"), np.linspace(-2, 8, 120) * 1e-3, zmin=-3.0)
    if pts.size:
        ax.plot(pts[:, 0] * 1000, pts[:, 1], "k.", ms=4, label="model stable")
    if pts_u.size:
        ax.plot(pts_u[:, 0] * 1000, pts_u[:, 1], "C3.", ms=3, label="model unstable")
    xs, ys = _dig("m2007_fig1b_subtidal_stable.csv"); ax.plot(xs, ys, "C2s", mfc="none", ms=5, label="dig subtidal")
    xm, ym = _dig("m2007_fig1b_marsh_stable.csv"); ax.plot(xm, ym, "C3o", mfc="none", ms=5, label="dig marsh")
    ax.axvline(3.5, color="k", ls="-.", lw=0.8)
    ax.set_xlabel("R [mm/yr]"); ax.set_ylabel("z_eq [m a.m.s.l.]")
    ax.set_title("2007 Fig 1B: bifurcation"); ax.set_ylim(-3, 1); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "m2007_fig1_comparison.png"), dpi=130)
    plt.close(fig)
    if pts.size:
        sub = pts[pts[:, 1] < -0.6]
        if sub.size:
            sb = sub[np.argsort(sub[:, 0])]
            results["2007 Fig1B subtidal"] = agreement_metrics(
                ys, np.interp(xs, sb[:, 0] * 1000, sb[:, 1], left=np.nan, right=np.nan), data_range=2.0)


def fig2007_2():
    # dz/dt vs z, 4 panels: Spartina R=3.5/4.4, multispecies R=3.5/4.4
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    cfg = [("A", "spartina", 3.5e-3), ("B", "spartina", 4.4e-3),
           ("C", "multispecies", 3.5e-3), ("D", "multispecies", 4.4e-3)]
    for ax, (panel, vt, R) in zip(axes.ravel(), cfg):
        p = p2007(vt, R=R)
        zsub = np.linspace(-3.2, -0.02, 120); zmar = np.linspace(0.005, 0.74, 80)
        zmod, dmod = _dzdt_curve(p, zsub, zmar)
        ax.plot(zsub, dmod[:len(zsub)], "C0-", lw=2, label="with biology")
        ax.plot(zmar, dmod[len(zsub):], "C0-", lw=2)
        pnb = p2007(vt, R=R, vegetation=False, mpb=False)
        znb = np.linspace(-3.0, 0.7, 120)
        ax.plot(znb, np.array([M.dzdt(zi, 0.0, pnb) for zi in znb]) * 1000, "k--", lw=1.2, label="no biology")
        ax.axhline(0, color="k", lw=0.5, ls=":")
        ax.set_title(f"2007 Fig 2{panel}: {vt}, R={R*1000:.1f}")
        ax.set_xlabel("z [m a.m.s.l.]"); ax.set_ylabel("dz/dt [mm/yr]")
        ax.set_ylim(-8, 6); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "m2007_fig2_dzdt.png"), dpi=120)
    plt.close(fig)


def fig2007_3():
    # dz/dt vs z, C0=20 (20th c, solid) vs C0=40 (16th c, dashed), multispecies
    fig, ax = plt.subplots(figsize=(7, 5))
    for C0, ls, lab in [(20e-3, "-", "20th c (C0=20)"), (40e-3, "--", "16th c (C0=40)")]:
        p = p2007("multispecies", C0=C0)
        zsub = np.linspace(-3.2, -0.02, 120); zmar = np.linspace(0.005, 0.74, 80)
        zmod, dmod = _dzdt_curve(p, zsub, zmar)
        ax.plot(zsub, dmod[:len(zsub)], "C0" + ls, lw=2)
        ax.plot(zmar, dmod[len(zsub):], "C0" + ls, lw=2, label=lab)
    ax.axhline(0, color="k", lw=0.5, ls=":")
    ax.set_xlabel("z [m a.m.s.l.]"); ax.set_ylabel("dz/dt [mm/yr]")
    ax.set_title("2007 Fig 3A: sediment scenarios (C0=20 vs 40)")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(FIGDIR, "m2007_fig3_sediment.png"), dpi=130)
    plt.close(fig)


def main():
    import time
    t0 = time.time()
    print("Generating figures...")
    for fn in [fig2a, fig2b, fig3, fig4, fig5, fig6, fig7, fig8, fig9, fig10, fig11,
               fig2007_1, fig2007_2, fig2007_3]:
        fn(); print(f"  {fn.__name__} done", flush=True)

    print("\n=== AGREEMENT TABLE (model vs digitized) ===")
    print(f"{'figure':42s} {'n':>4s} {'RMSE':>10s} {'%range':>8s}")
    for k, v in results.items():
        print(f"{k:42s} {v['n']:4d} {v['rmse']:10.4g} {v['pct_of_range']:8.2f}")
    print(f"\nruntime: {time.time()-t0:.1f} s")


if __name__ == "__main__":
    main()
