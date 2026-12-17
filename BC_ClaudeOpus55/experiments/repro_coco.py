"""Reproduce the figures and stated behaviours of Coco, Huntley & O'Hare (2000) and
Werner & Fink (1993) with the single-grain baseline.

Usage:  python experiments/repro_coco.py [fig1 fig2 ...]   (no argument: everything)
Raw results go to results/repro/, one .npz and/or .json per experiment.
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RESULTS, run_batch, run_case, save_json, first_cycle, at_cycle  # noqa: E402
from presets import FIG1, FIG5, FIG9, G  # noqa: E402
from cuspmodel import diagnostics as dg  # noqa: E402
from cuspmodel.model import CuspModel, Params  # noqa: E402

OUT = os.path.join(RESULTS, "repro")
os.makedirs(OUT, exist_ok=True)
SEEDS = (1, 2, 3)
SEEDS6 = (1, 2, 3, 4, 5, 6)
HS = 2.5 ** 2 / (2 * G)          # swash height for 2.5 m/s (0.32 m)
WORKERS = max(1, min(24, (os.cpu_count() or 4) - 4))


def horns_of(r, cyc):
    p = r["params"]
    return dg.horn_positions(r["snap"][cyc]["h"], p["dx"], p["S"], p["x_swash"])


def _time_to(hist, frac=0.3, hs=HS):
    return first_cycle(hist, "relief", frac * hs)


def _settle(hist, tol=1, hold=150):
    """First recorded cycle from which the horn count stays within `tol` of its value
    there for the next `hold` cycles, relief being at least 0.15 Hs (None if never)."""
    for i, h in enumerate(hist):
        if h["relief"] < 0.15 * HS or h["n_horns"] == 0:
            continue
        later = [q["n_horns"] for q in hist[i:] if q["cycle"] <= h["cycle"] + hold]
        if hist[-1]["cycle"] < h["cycle"] + hold:
            return None
        if max(later) - h["n_horns"] <= tol and h["n_horns"] - min(later) <= tol:
            return h["cycle"]
    return None


# --------------------------------------------------------------------------- Fig. 1
def fig1():
    """8 degree showcase run, 45 m, 200 cycles (published: about 10 cusps, 4.5 m apart)."""
    jobs = [dict(name=f"s{s}", params={**FIG1, "seed": s}, ncycles=200, record_every=10, snapshots=(0, 200))
            for s in SEEDS6]
    res = run_batch(jobs)
    out = []
    for r in res:
        hp = horns_of(r, 200)
        gaps = np.diff(np.array(hp + [hp[0] + 45.0])) if hp else np.array([])
        out.append(dict(seed=r["params"]["seed"], n_horns=len(hp), mean_spacing=45.0 / max(len(hp), 1),
                        gap_min=float(gaps.min()) if gaps.size else None,
                        gap_max=float(gaps.max()) if gaps.size else None,
                        gap_cv=float(gaps.std() / gaps.mean()) if gaps.size else None,
                        horns=hp, S=r["params"]["S"], relief_200=r["history"][-1]["relief"],
                        landward_margin=r["history"][-1]["landward_margin"]))
    np.savez(os.path.join(OUT, "fig1.npz"), x=res[0]["x"], y=res[0]["y"], h0=res[0]["snap"][0]["h"],
             **{f"h200_s{r['params']['seed']}": r["snap"][200]["h"] for r in res})
    save_json(os.path.join(OUT, "fig1.json"), out)
    return out


# --------------------------------------------------------------------------- Fig. 2
def fig2():
    """Cycles needed to develop cusps versus the transport coefficient alpha.

    The paper plots "cycles to reach a quasi-equilibrium spacing" without defining it,
    so several measures are stored: relief reaching 0.15, 0.3 and 0.5 of the swash
    height, and the horn count settling."""
    alphas = (0.002, 0.004, 0.005, 0.006, 0.007, 0.010, 0.0117, 0.015, 0.020)
    jobs = [dict(name=f"a{a}_s{s}", params={**FIG9, "alpha": a, "seed": s}, ncycles=2000 if a < 0.007 else 1200,
                 record_every=5, snapshots=(800,)) for a in alphas for s in SEEDS6]
    res = run_batch(jobs)
    out = []
    for r in res:
        H = r["history"]
        out.append(dict(alpha=r["params"]["alpha"], seed=r["params"]["seed"],
                        n_relief_0p15=_time_to(H, 0.15), n_relief_0p3=_time_to(H, 0.3),
                        n_relief_0p5=_time_to(H, 0.5), n_settle=_settle(H),
                        n_horns_800=len(horns_of(r, 800)), relief_800=at_cycle(H, 800)["relief"],
                        relief_end=H[-1]["relief"], relief_max=max(h["relief"] for h in H)))
    save_json(os.path.join(OUT, "fig2.json"), out)
    return out


# --------------------------------------------------------------------------- Fig. 3
def fig3():
    """Randomness in the cross-shore launch speed and the time for cusps to appear.

    The paper gives the randomness as a percentage of the average velocity; both
    readings are run: a one-sided range u0 [1 - r, 1] (the form of the stated default,
    2.48-2.50 m/s) and a symmetric range u0 [1 - r, 1 + r]."""
    rand = (0.008, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8)
    jobs = []
    for sym in (False, True):
        for u in rand:
            nx = max(62, int((2.2 + 1.834 * ((1 + u) ** 2 if sym else 1.0) * 1.35) / 0.1) + 8)
            for s in SEEDS6:
                jobs.append(dict(name=f"{'sym' if sym else 'one'}|{u}|{s}",
                                 params={**FIG9, "nx": nx, "u_rand": u, "u_rand_sym": sym, "seed": s},
                                 ncycles=400, record_every=5))
    res = run_batch(jobs)
    out = []
    for r in res:
        H = r["history"]
        kind, u, s = r["name"].split("|")
        qp = [h["Qp"] for h in H if 180 <= h["cycle"] <= 200]
        out.append(dict(kind=kind, u_rand=float(u), seed=int(s),
                        n_appear=_time_to(H, 0.1), n_relief_0p15=_time_to(H, 0.15), n_relief_0p3=_time_to(H, 0.3),
                        qp_200=float(np.mean(qp)), relief_200=at_cycle(H, 200)["relief"],
                        relief_400=H[-1]["relief"], n_horns_200=at_cycle(H, 200)["n_horns"],
                        landward_margin=H[-1]["landward_margin"]))
    save_json(os.path.join(OUT, "fig3.json"), out)
    return out


# --------------------------------------------------------------------------- Fig. 4
def _fig4_case(seed):
    m = CuspModel(Params(**FIG9, seed=seed))
    out = {}
    keep = {}
    done = 0
    for age in (50, 150, 400):
        m.run(age - done)
        m.enable_flow_accumulators()
        ex = {k: [] for k in ("horn_to_bay", "horn_to_horn", "bay_to_bay", "bay_to_horn")}
        for _ in range(30):
            m.step_cycle()
            ok = np.isfinite(m.last_y_out)
            e = dg.exit_through_bays(m.last_y_in[ok], m.last_y_out[ok], m.h, m.p.dx, m.S, m.p.x_swash)
            for k in ex:
                ex[k].append(e[k])
        done = age + 30
        n, ub, vb = m.flow_field()
        r, frac = dg.flow_divergence_index(n, vb, m.h, m.p.dx, m.S, m.p.x_swash)
        sh, sb = dg.slope_horn_bay(m.h, m.p.dx, m.S, x0=m.p.x_swash)
        out[age] = dict(divergence_r=r, divergence_frac=frac, slope_horn=sh, slope_bay=sb,
                        delta_index=dg.delta_index(m.h, m.h_plane, m.p.dx, m.S, m.p.x_swash),
                        **{k: float(np.nanmean(v)) for k, v in ex.items()})
        m._acc = None
        if age == 150:
            keep = dict(x=m.x, y=m.y, h=m.h.copy(), n=n, ub=ub, vb=vb, h_plane=m.h_plane)
    return seed, out, keep


def fig4():
    """Swash-averaged flow over cusps of three ages; where particles that enter opposite
    horns and bays leave; deposition seaward of bays (Werner & Fink 1993, Fig. 2B)."""
    with ProcessPoolExecutor(len(SEEDS6)) as ex:
        res = list(ex.map(_fig4_case, SEEDS6))
    out = {}
    for age in (50, 150, 400):
        keys = res[0][1][age].keys()
        out[str(age)] = {k: float(np.nanmean([r[1][age][k] for r in res])) for k in keys}
        out[str(age)]["horn_to_bay_per_seed"] = [r[1][age]["horn_to_bay"] for r in res]
        out[str(age)]["horn_to_horn_per_seed"] = [r[1][age]["horn_to_horn"] for r in res]
        out[str(age)]["delta_index_per_seed"] = [r[1][age]["delta_index"] for r in res]
    np.savez(os.path.join(OUT, "fig4.npz"), **res[0][2])
    save_json(os.path.join(OUT, "fig4.json"), out)
    return out


# --------------------------------------------------------------------------- Fig. 5
def fig5():
    """Alongshore-averaged profile after 100 cycles, and whether the swash-zone accretion
    lasts in longer runs (the paper says it does)."""
    cyc = (100, 200, 400, 1000)
    jobs = [dict(name=f"s{s}", params={**FIG5, "seed": s}, ncycles=1000, record_every=50, snapshots=cyc)
            for s in SEEDS6]
    res = run_batch(jobs)
    x = res[0]["x"]
    arrays = dict(x=x, h_plane=res[0]["h_plane"][:, 0])
    out = {}
    for c in cyc:
        d = np.array([(r["snap"][c]["h"] - r["h_plane"]).mean(axis=1) for r in res])
        arrays[f"change_{c}"] = d
        m = d.mean(axis=0)
        imin = int(m[:int(4.0 / 0.1)].argmin())
        cross = next((float(x[i]) for i in range(imin, len(m)) if m[i] > 0), None)
        sw = d[:, x >= 3.0].sum(axis=1) * 0.1
        out[str(c)] = dict(peak_accretion_cm=float(m[x >= 3.0].max() * 100),
                           x_peak_accretion=float(x[x >= 3.0][m[x >= 3.0].argmax()]),
                           peak_erosion_cm=float(-m[:int(4.0 / 0.1)].min() * 100), x_peak_erosion=float(x[imin]),
                           crossover_x=cross,
                           swash_zone_net_m2=float(sw.mean()), swash_zone_net_min=float(sw.min()),
                           swash_zone_net_max=float(sw.max()),
                           seaward_0p8m_cm=float(m[x < 0.8].mean() * 100),
                           landward_limit_of_change=float(x[np.abs(m) > 0.002].max()))
    out["swash_net_history"] = {str(h["cycle"]): float(np.mean([at_cycle(r["history"], h["cycle"])["swash_net"]
                                                                for r in res])) for h in res[0]["history"]}
    out["landward_margin"] = min(r["history"][-1]["landward_margin"] for r in res)
    np.savez(os.path.join(OUT, "fig5.npz"), **arrays)
    save_json(os.path.join(OUT, "fig5.json"), out)
    return out


# --------------------------------------------------------------------------- Fig. 6
def _fig6_case(job):
    ang, seed, n_before, n_total, slope = job
    kw = dict(FIG9) if slope == 10.0 else dict(nx=int((2.2 + 2.3 * 2.5 ** 2 / (2 * G * np.sin(np.radians(slope)))) / 0.1) + 6,
                                               ny=int(round(16 * 2.5 ** 2 / (2 * G * np.sin(np.radians(slope))) / 0.2) * 2),
                                               x_swash=2.2, slope_deg=slope)
    m = CuspModel(Params(**kw, seed=seed, v_mean=0.0 if n_before > 0 else 2.5 * np.tan(np.radians(ang))))
    q = []
    rl = []
    nh = []
    for c in range(n_total):
        if c == n_before and n_before > 0 and ang > 0:
            m.p = m.p.with_(v_mean=m.p.u0 * np.tan(np.radians(ang)))
        m.step_cycle()
        q.append(dg.peakedness(m.h, m.p.dx, m.S, x0=m.p.x_swash))
        rl.append(dg.cusp_metrics(m.h, m.p.dx, m.S, x0=m.p.x_swash)["relief"])
        if m.cycle % 50 == 0:
            nh.append(len(dg.horn_positions(m.h, m.p.dx, m.S, m.p.x_swash)))
    return ang, seed, np.array(q), np.array(rl), nh


def fig6():
    """Q_p and relief when an oblique approach is imposed on 100-cycle-old cusps, and
    cusp formation from a plane beach under a steady oblique approach."""
    jobs = [(a, s, 100, 300, 10.0) for a in (0.0, 6.0, 13.0, 23.0) for s in SEEDS6]
    plane10 = [(a, s, 0, 1000, 10.0) for a in (0.0, 5.0, 10.0, 15.0, 23.0) for s in SEEDS]
    plane5 = [(a, s, 0, 1000, 5.0) for a in (0.0, 5.0, 10.0, 15.0, 20.0) for s in SEEDS]   # Werner & Fink: 5 degree beach
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(_fig6_case, jobs))
        resp = list(ex.map(_fig6_case, plane10))
        resp5 = list(ex.map(_fig6_case, plane5))
    out = {}
    series = {}
    for ang in (0.0, 6.0, 13.0, 23.0):
        q = np.array([r[2] for r in res if r[0] == ang])
        rl = np.array([r[3] for r in res if r[0] == ang])
        series[f"qp{ang}"] = q
        series[f"relief{ang}"] = rl
        qm, rm = q.mean(axis=0), rl.mean(axis=0)
        out[str(ang)] = dict(qp_100=float(qm[90:100].mean()), qp_150=float(qm[140:150].mean()),
                             qp_200=float(qm[190:200].mean()), qp_300=float(qm[290:300].mean()),
                             relief_100=float(rm[99]), relief_150=float(rm[149]), relief_200=float(rm[199]),
                             relief_300=float(rm[299]),
                             relief_ratio_200_per_seed=[float(v) for v in rl[:, 199] / rl[:, 99]],
                             n_horns_100_200=[[r[4][1], r[4][3]] for r in res if r[0] == ang])
    for name, rr, angs in (("plane_10deg", resp, (0.0, 5.0, 10.0, 15.0, 23.0)), ("plane_5deg", resp5, (0.0, 5.0, 10.0, 15.0, 20.0))):
        d = {}
        for ang in angs:
            rl = np.array([r[3] for r in rr if r[0] == ang])
            d[str(ang)] = dict(relief_200=float(rl[:, 199].mean()), relief_500=float(rl[:, 499].mean()),
                               relief_1000=float(rl[:, 999].mean()),
                               n_horns_1000=[r[4][-1] for r in rr if r[0] == ang])
        out[name] = d
    np.savez(os.path.join(OUT, "fig6.npz"), **series)
    save_json(os.path.join(OUT, "fig6.json"), out)
    return out


# --------------------------------------------------------------------------- Figs 7-9
def _fig789_case(s):
    snaps = (50, 200, 400, 800, 1400, 2000)
    m = CuspModel(Params(**FIG9, seed=s))
    spec, qp, rel, swn, nhist = [], [], [], [], []
    nh = {}
    arrays = {}
    for c in range(2000):
        m.step_cycle()
        if m.cycle % 10 == 0:
            k, P = dg.line_spectrum(m.h, m.p.dx, m.S, x0=m.p.x_swash)
            spec.append(P[:60])
            qp.append(dg.peakedness(m.h, m.p.dx, m.S, x0=m.p.x_swash))
            mm = m.metrics()
            rel.append(mm["relief"])
            swn.append(mm["swash_net"])
            nhist.append(mm["n_horns"])
        if m.cycle in snaps:
            arrays[f"h_s{s}_c{m.cycle}"] = m.h.copy()
            nh[m.cycle] = dg.horn_positions(m.h, m.p.dx, m.S, m.p.x_swash)
    arrays[f"spec_s{s}"] = np.array(spec)
    arrays[f"qp_s{s}"] = np.array(qp)
    arrays[f"relief_s{s}"] = np.array(rel)
    arrays[f"swashnet_s{s}"] = np.array(swn)
    arrays[f"nhorns_s{s}"] = np.array(nhist)
    lim = np.tan(np.radians(30.0)) * 0.1
    steep = max(np.abs(np.diff(m.h, axis=0)).max(), np.abs(m.h - np.roll(m.h, 1, axis=1)).max())
    d = m.h - m.h_plane
    # how far the horns moved between 800 and 1400 cycles (nearest-neighbour matching, periodic)
    a, b = np.array(nh[800]), np.array(nh[1400])
    L = m.p.ny * m.p.dx
    move = [float(np.min(np.abs((b - v + L / 2) % L - L / 2))) for v in a] if a.size and b.size else []
    info = dict(seed=s, n_horns={c: len(v) for c, v in nh.items()}, horns=nh, relief_200=float(rel[19]),
                relief_2000=float(rel[-1]), qp_relief_corr=float(np.corrcoef(qp[5:], rel[5:])[0, 1]),
                steepest_step_over_limit=float(steep / lim), bed_change_max=float(d.max()), bed_change_min=float(d.min()),
                seaward_row_change=float(d[0].mean()), swash_net_2000=float(swn[-1]),
                horn_move_800_1400=move, landward_margin=m.metrics()["landward_margin"],
                delta_index_200=dg.delta_index(arrays[f"h_s{s}_c200"], m.h_plane, m.p.dx, m.S, m.p.x_swash))
    return info, arrays, k[:60], m.x, m.y


def fig789():
    """Spectra and Q_p through time for six seeds (Figs 7, 8) and the long-term maps (Fig. 9)."""
    with ProcessPoolExecutor(len(SEEDS6)) as ex:
        res = list(ex.map(_fig789_case, SEEDS6))
    arrays = {}
    for r in res:
        arrays.update(r[1])
    arrays["k"] = res[0][2]
    arrays["x"] = res[0][3]
    arrays["y"] = res[0][4]
    np.savez(os.path.join(OUT, "fig789.npz"), **arrays)
    out = [r[0] for r in res]
    save_json(os.path.join(OUT, "fig789.json"), out)
    return out


# --------------------------------------------------------------------------- Figs 10, 11
def _fig1011_case(job):
    name, hgt, seed = job
    base = CuspModel(Params(**FIG9, seed=seed))
    x, y = base.x[:, None], base.y[None, :]
    in_x = (np.abs(x - 3.1) < 0.7) & np.ones_like(y, dtype=bool)
    in_y = (np.abs(y - 14.6) < 3.6) & np.ones_like(x, dtype=bool)
    if name == "bar":
        feat = hgt * np.exp(-0.5 * ((x - 3.2) / 0.35) ** 2) * np.ones_like(y)
    elif name == "bump":
        feat = hgt * (in_x & in_y)
    else:
        feat = np.zeros_like(base.h)
    m = CuspModel(Params(**FIG9, seed=seed), h0=base.h_plane + feat)
    ref = CuspModel(Params(**FIG9, seed=seed))
    tmpl = feat - feat.mean()
    out = dict(name=name, hgt=hgt, seed=seed)
    done = 0
    keep = {}
    for c in (100, 200, 400, 800):
        m.run(c - done)
        ref.run(c - done)
        done = c
        if name != "plane":
            # what is left of the feature: projection of (run - plane run with the same seed) on its
            # zero-mean shape, so that sediment spread evenly over the beach counts as gone
            out[f"left_{c}"] = float(((m.h - ref.h) * tmpl).sum() / (tmpl ** 2).sum())
        out[f"n_horns_{c}"] = len(dg.horn_positions(m.h, m.p.dx, m.S, m.p.x_swash))
        out[f"n_horns_plane_{c}"] = len(dg.horn_positions(ref.h, m.p.dx, m.S, m.p.x_swash))
        if c == 200 and seed == 1:
            keep = {f"{name}_{hgt}_h0": base.h_plane + feat, f"{name}_{hgt}_h200": m.h.copy()}
    return out, keep


def fig1011():
    """Barred initial profile (Fig. 10) and an initial bump (Fig. 11). The paper gives
    neither feature's size, so three heights are tried: a shore-parallel ridge 0.35 m
    wide (standard deviation) in the lower swash zone, and a 7.2 m by 1.4 m plateau."""
    jobs = [(n, h, s) for n in ("bar", "bump") for h in (0.02, 0.05, 0.10) for s in SEEDS]
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(_fig1011_case, jobs))
    arrays = {}
    out = []
    for o, k in res:
        out.append(o)
        arrays.update(k)
    b = CuspModel(Params(**FIG9))
    np.savez(os.path.join(OUT, "fig1011.npz"), x=b.x, y=b.y, **arrays)
    save_json(os.path.join(OUT, "fig1011.json"), out)
    return out


# --------------------------------------------------------------------------- Fig. 12
def _fig12_case(job):
    lam0, eps, from_edge, seed = job
    n = max(int(round(29.2 / lam0)), 1)
    ny = int(round(n * lam0 / 0.1))
    p = Params(**{**FIG9, "ny": ny, "nx": 70}, seed=seed)
    h0 = dg.cuspate_beach(p.nx, p.ny, p.dx, p.tan_beta, p.x_swash, eps, lam0, from_edge=from_edge)
    m = CuspModel(p, h0=h0)
    rows = dg.swash_rows(p.nx, p.dx, m.S, 0.3, 0.9, p.x_swash)
    a0 = dg.alongshore_anomaly(h0, rows)
    out = dict(lam0=lam0, eps=eps, from_edge=from_edge, seed=seed, n0=n)
    done = 0
    for c in (300, 600):
        m.run(c - done)
        done = c
        a1 = dg.alongshore_anomaly(m.h, rows)
        hp1 = dg.horn_positions(m.h, p.dx, m.S, p.x_swash, lo=0.3, hi=0.9)
        P = np.abs(np.fft.rfft(a1)) ** 2
        out[f"n_{c}"] = len(hp1)
        out[f"corr_{c}"] = float(np.corrcoef(a0, a1)[0, 1]) if a1.std() > 0 else 0.0
        out[f"frac_at_imposed_{c}"] = float(P[n] / P[1:].sum()) if P[1:].sum() > 0 else 0.0
        out[f"relief_{c}"] = float(np.percentile(a1, 95) - np.percentile(a1, 5))
    return out


def fig12():
    """Pre-existing cuspate beach (eq. 8): which imposed spacings and prominences persist."""
    lams = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0)
    eps = (0.005, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
    jobs = [(l, e, fe, s) for fe in (True, False) for l in lams for e in eps for s in (1, 2)]
    with ProcessPoolExecutor(WORKERS) as ex:
        out = list(ex.map(_fig12_case, jobs))
    save_json(os.path.join(OUT, "fig12.json"), out)
    return out


# --------------------------------------------------------------------------- spacing vs excursion
def spacing():
    """Cusp spacing versus swash excursion (Werner & Fink 1993, Fig. 3; Coco et al. 2000,
    section 2). Excursion is set through both slope and launch speed. Three small
    excursions are repeated with 0.05 m cells."""
    pts = [(1.0, 10.0), (1.2, 10.0), (1.4, 10.0), (1.6, 10.0), (1.8, 10.0), (2.4, 8.0), (3.0, 8.0), (3.6, 6.0),
           (4.5, 6.0), (6.1, 6.0), (8.0, 6.0)]
    jobs = []
    for S, sl in pts:
        u0 = float(np.sqrt(2 * G * np.sin(np.radians(sl)) * S))
        for dx in ((0.1, 0.05) if S <= 1.4 else (0.1,)):
            ny = int(round(max(29.2, 16 * S) / dx / 2) * 2)
            nx = int((2.2 + 2.3 * S) / dx) + 6
            for R in ((2, 3) if S in (3.0, 3.6) else (2,)):      # 7 x 7 footprint where it is < 15 % of the spacing
                for s in SEEDS:
                    jobs.append(dict(name=f"S{S}_dx{dx}_R{R}_s{s}",
                                     # alpha scaled with 1/dx so that the bed change per cycle is the same
                                     params=dict(nx=nx, ny=ny, dx=dx, x_swash=2.2, slope_deg=sl, u0=u0, seed=s,
                                                 alpha=0.0117 * 0.1 / dx, footprint_R=R),
                                     ncycles=1500, record_every=20, snapshots=(200, 400, 800, 1500)))
    res = run_batch(jobs, workers=WORKERS)
    out = []
    for r in res:
        p = r["params"]
        L = p["ny"] * p["dx"]
        hs = p["u0"] ** 2 / (2 * G)
        row = dict(S=p["S"], slope=p["slope_deg"], u0=p["u0"], dx=p["dx"], seed=p["seed"], L=L,
                   footprint_R=p["footprint_R"],
                   n_first=first_cycle(r["history"], "relief", 0.3 * hs),
                   landward_margin=r["history"][-1]["landward_margin"])
        # spacing at equal stages of development: when relief first reaches 0.3 and 0.5 of the swash height
        for frac in (0.3, 0.5):
            c = first_cycle(r["history"], "relief", frac * hs)
            nh = at_cycle(r["history"], c)["n_horns"] if c is not None else 0
            row[f"cycle_dev_{frac}"] = c
            row[f"lam_dev_{frac}"] = L / nh if nh else None
        for c in (200, 400, 800, 1500):
            hp = horns_of(r, c)
            row[f"n_{c}"] = len(hp)
            row[f"lam_{c}"] = L / len(hp) if hp else None
            row[f"relief_{c}"] = at_cycle(r["history"], c)["relief"] / hs
        out.append(row)
    save_json(os.path.join(OUT, "spacing.json"), out)
    return out


# --------------------------------------------------------------------------- Werner & Fink checks
def wf_checks():
    """Werner & Fink (1993): no cusps on gently sloping beaches, below about 1.5 degrees "for
    the parameters used in Fig. 2". Two readings are run: the same 1.8 m excursion on every
    slope (launch speed lowered), and the same 2.5 m/s launch speed on every slope (the
    excursion then grows to 12 m at 1.5 degrees)."""
    jobs = []
    for sl in (1.5, 2.0, 3.0, 5.0):
        S = 2.5 ** 2 / (2 * G * np.sin(np.radians(sl)))
        ny = int(round(max(29.2, 14 * S) / 0.2) * 2)
        nx = int((2.2 + 2.3 * S) / 0.1) + 6
        for s in SEEDS:
            jobs.append(dict(name=f"speed{sl}_s{s}", params=dict(nx=nx, ny=ny, x_swash=2.2, slope_deg=sl, seed=s),
                             ncycles=1000, record_every=20, snapshots=(1000,)))
    for sl in (1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 10.0):
        u0 = float(np.sqrt(2 * G * np.sin(np.radians(sl)) * 1.8))
        for s in SEEDS:
            # alongshore launch speeds scaled with u0, so the approach angle stays within +/-2.3 degrees
            jobs.append(dict(name=f"slope{sl}_s{s}", params=dict(nx=70, ny=292, x_swash=2.2, slope_deg=sl, u0=u0, seed=s,
                                                                 v_rand=0.1 * u0 / 2.5),
                             ncycles=1000, record_every=20, snapshots=(1000,)))
    res = run_batch(jobs, workers=WORKERS)
    out = []
    for r in res:
        p = r["params"]
        H = r["history"]
        hs = p["u0"] ** 2 / (2 * G)
        L = p["ny"] * p["dx"]
        nh = len(horns_of(r, 1000))
        out.append(dict(slope=p["slope_deg"], S=p["S"], u0=p["u0"], seed=p["seed"],
                        reading="fixed speed" if r["name"].startswith("speed") else "fixed excursion",
                        spacing_over_S=(L / nh) / p["S"] if nh else None,
                        n_first_0p3=first_cycle(H, "relief", 0.3 * hs),
                        landward_margin=H[-1]["landward_margin"],
                        relief_1000=H[-1]["relief"], relief_over_Hs=H[-1]["relief"] / hs,
                        relief_200_over_Hs=at_cycle(H, 200)["relief"] / hs,
                        n_horns=len(horns_of(r, 1000)), n_first=first_cycle(H, "relief", 0.15 * hs),
                        layer_mm=1e3 * p["alpha"] * 1.5 * 2 * G * np.sin(np.radians(p["slope_deg"])) * p["dx"]))
    save_json(os.path.join(OUT, "wf_checks.json"), out)
    return out


def _wf2_case(seed):
    from cuspmodel import core
    p = Params(nx=62, ny=400, x_swash=2.2, slope_deg=10.0, seed=seed)
    m = CuspModel(p)
    out = dict(seed=seed)
    keep = {}
    for c in (100, 250):
        m.run(c - m.cycle)
        out[f"n_horns_{c}"] = len(dg.horn_positions(m.h, p.dx, m.S, p.x_swash))
        out[f"relief_{c}"] = m.metrics()["relief"]
        out[f"delta_index_{c}"] = dg.delta_index(m.h, m.h_plane, p.dx, m.S, p.x_swash)
        keep[f"h{c}"] = m.h.copy()
    out["spacing_250"] = 40.0 / max(out["n_horns_250"], 1)
    out["f_250"] = out["spacing_250"] / m.S
    # water-particle paths over the 250-cycle bed (bed held fixed), one launched every 0.5 m
    tr = []
    for y0 in np.arange(0.25, 40.0, 0.5):
        x, y, u, v = 0.0, float(y0), p.u0, 0.0
        path = [(x, y)]
        for _ in range(5000):
            x, y, u, v, cr, s2, yc, ins = core.move_particle(m.h, x, y, u, v, p.g, p.dx, p.time_step, p.x_swash, -1.0)
            path.append((x, y))
            if x < 0:
                break
        tr.append(np.array(path))
    n = max(len(t) for t in tr)
    T = np.full((len(tr), n, 2), np.nan)
    for i, t in enumerate(tr):
        T[i, :len(t)] = t
    keep.update(traj=T, x=m.x, y=m.y, h_plane=m.h_plane)
    return out, keep


def wf_fig2():
    """Werner & Fink (1993) Fig. 2: 40 m of 10 degree beach, 1.8 m excursion; erosion and
    deposition after 100 cycles, cusps and water-particle paths after 250 (published
    spacing 2.5 times the excursion, i.e. about 9 cusps)."""
    with ProcessPoolExecutor(len(SEEDS6)) as ex:
        res = list(ex.map(_wf2_case, SEEDS6))
    np.savez(os.path.join(OUT, "wf_fig2.npz"), **res[0][1])
    out = [r[0] for r in res]
    save_json(os.path.join(OUT, "wf_fig2.json"), out)
    return out


# --------------------------------------------------------------------------- sensitivity and closure choices
def sensitivity():
    """One parameter or rule changed at a time (Coco et al. 2000, section 3), including
    the choices this implementation had to make for itself."""
    groups = {}
    for ps in (1, 2, 3, 4, 5):
        groups[f"pspace|{ps}"] = dict(particle_spacing=ps)
    for a in (1.5, 2.0, 3.0, 4.0, 5.0):
        # alpha rescaled so that the capacity at launch speed is the same for every exponent
        groups[f"expo|{a}"] = dict(exponent=a, alpha=0.0117 * (1.5 * 2.5 ** 2) / ((a / (a - 1.0)) * 2.5 ** (a - 1.0)))
    for rp in (20.0, 25.0, 30.0, 35.0, 0.0):
        groups[f"repose|{rp}"] = dict(repose_deg=rp)
    for sm in ("relax", "plane", "constant", "pyramid"):
        groups[f"smoothing|{sm}"] = dict(smoothing=sm)
    for th in (1.0, 0.3, 0.1):
        groups[f"theta|{th}"] = dict(theta=th)
    for R in (1, 2, 3):
        groups[f"footprint|{R}"] = dict(footprint_R=R)
    for dtf in (0.25, 0.5, 1.0, 2.0):
        groups[f"dt|{dtf}"] = dict(dt=dtf * 0.04)
        groups[f"dt_everystep|{dtf}"] = dict(dt=dtf * 0.04, smooth_every_step=True)
    for lg in (0.0, 0.5, 1.0, 1.5, 2.0):
        groups[f"lag_cells|{lg}"] = dict(lag_time=lg * 0.04)
    groups["cap|off"] = dict(cap_limit=False)
    groups["cap|on"] = dict()
    groups["strip|initial plane"] = dict()
    groups["strip|bed elevation"] = dict(surf_mode=1)
    groups["strip|elevation-defined edge"] = dict(surf_mode=3)
    groups["launch|random"] = dict()
    groups["launch|comb"] = dict(launch="comb")
    for pr in (0.0, 0.03, 0.05, 0.1, 0.2):
        groups[f"pressure|{pr}"] = dict(pressure_radius=pr)
    groups["lowalpha|relax 0.002"] = dict(alpha=0.002)
    groups["lowalpha|plane 0.002"] = dict(smoothing="plane", alpha=0.002)
    jobs = [dict(name=f"{k}|{s}", params={**FIG9, **v, "seed": s}, ncycles=800, record_every=5,
                 snapshots=(200, 400, 800)) for k, v in groups.items() for s in SEEDS6]
    res = run_batch(jobs)
    out = []
    lim = np.tan(np.radians(30.0)) * 0.1
    for r in res:
        grp, val, seed = r["name"].split("|")
        H = r["history"]
        h8 = r["snap"][800]["h"]
        steep = max(np.abs(np.diff(h8, axis=0)).max(), np.abs(h8 - np.roll(h8, 1, axis=1)).max())
        out.append(dict(group=grp, value=val, seed=int(seed), n_relief_0p15=_time_to(H, 0.15),
                        n_relief_0p3=_time_to(H, 0.3), n_relief_0p5=_time_to(H, 0.5),
                        n_horns_200=len(horns_of(r, 200)), n_horns_400=len(horns_of(r, 400)),
                        n_horns_800=len(horns_of(r, 800)), relief_200=at_cycle(H, 200)["relief"],
                        relief_400=at_cycle(H, 400)["relief"], relief_800=H[-1]["relief"],
                        relief_max=max(h["relief"] for h in H),
                        qp_200=float(np.mean([h["Qp"] for h in H if 180 <= h["cycle"] <= 200])),
                        swash_net_100=at_cycle(H, 100)["swash_net"], swash_net_800=H[-1]["swash_net"],
                        steepest_step_over_30deg=float(steep / lim),
                        blown_up=bool(max(h["relief"] for h in H) > 5 * HS)))
    save_json(os.path.join(OUT, "sensitivity.json"), out)
    return out


ALL = dict(fig1=fig1, fig2=fig2, fig3=fig3, fig4=fig4, fig5=fig5, fig6=fig6, fig789=fig789, fig1011=fig1011,
           fig12=fig12, spacing=spacing, sensitivity=sensitivity, wf_checks=wf_checks, wf_fig2=wf_fig2)

if __name__ == "__main__":
    import time
    todo = sys.argv[1:] or list(ALL)
    for name in todo:
        t = time.time()
        ALL[name]()
        print(f"{name}: done in {time.time() - t:.0f} s", flush=True)
