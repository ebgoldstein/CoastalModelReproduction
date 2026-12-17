"""Numerical experiments with the two-grain-size cusp model.

Usage:  python experiments/exp2f.py [E1 E2 ...]     (no argument: all)
Results: results/exp2f/<experiment>.json (+ .npz for maps).
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RESULTS, save_json  # noqa: E402
from presets import FIG9, G  # noqa: E402
from twofrac import run2f, snapshot, band_sorting  # noqa: E402
from cuspmodel import diagnostics as dg  # noqa: E402
from cuspmodel.model import CuspModel, Params  # noqa: E402
from cuspmodel.model2f import CuspModel2F, GrainParams  # noqa: E402

OUT = os.path.join(RESULTS, "exp2f")
os.makedirs(OUT, exist_ok=True)
SEEDS = (1, 2, 3, 4, 5)
HS = 2.5 ** 2 / (2 * G)
WORKERS = 24

# Reference mixed sand-gravel setting. Each value comes from independent evidence (see the report),
# not from fitting cusp sorting patterns:
REF = dict(fc0=0.7,          # 30 % sand, typical of mixed sand-gravel beaches
           fc_noise=0.02,
           overpass=3.0,     # coarse grains about 3x more easily moved over a sand-rich than a gravel-rich bed
           f0=0.15,
           thr=0.05,         # coarse competence threshold, fraction of launch kinetic energy
           chi=0.3,          # threshold on a sand-rich bed relative to a gravel bed
           exch=0.1,         # share of the load exchanged with the bed per 0.04 s
           infil=0.3,        # share of a particle's water lost per swash on clean gravel
           lam_c=0.35)       # sand fraction that fills the gravel pores


def pool(jobs):
    with ProcessPoolExecutor(WORKERS) as ex:
        return list(ex.map(run2f, jobs))


def summarise(rr, keys=("relief", "n_horns", "dfc_upper", "dfc_lower", "dfc_whole", "r_upper", "r_lower",
                        "fc_strip", "fc_base", "fc_mid", "fc_top", "fc_above", "water", "swash_net")):
    out = {}
    for k in keys:
        v = np.array([r["final"][k] for r in rr], dtype=float)
        out[k] = float(np.nanmean(v))
        out[k + "_sd"] = float(np.nanstd(v))
    out["n_seeds"] = len(rr)
    out["inv_err"] = float(max(abs(e) for r in rr for e in r["inventory_error"]))
    return out


def time_to(hist, key, thr):
    for h in hist:
        if np.isfinite(h[key]) and h[key] >= thr:
            return h["cycle"]
    return None


def E1():
    """Which rule does what: the reference setting, each rule removed in turn, and each rule alone."""
    cases = {
        "neutral (passive tracers)": dict(fc0=REF["fc0"], fc_noise=0.02),
        "reference": REF,
        "reference, no overpassing": dict(REF, overpass=1.0),
        "reference, no threshold": dict(REF, thr=0.0),
        "reference, no gross exchange": dict(REF, exch=0.0),
        "reference, no infiltration": dict(REF, infil=0.0),
        "overpassing only": dict(fc0=REF["fc0"], fc_noise=0.02, overpass=3.0),
        "threshold only": dict(fc0=REF["fc0"], fc_noise=0.02, thr=0.05, chi=0.3),
        "infiltration only": dict(fc0=REF["fc0"], fc_noise=0.02, infil=0.3),
        "coarse less mobile (mob 0.5) only": dict(fc0=REF["fc0"], fc_noise=0.02, mob=0.5),
        "coarse more mobile (mob 2) only": dict(fc0=REF["fc0"], fc_noise=0.02, mob=2.0),
        "coarse deposited first (sel_dep 2) only": dict(fc0=REF["fc0"], fc_noise=0.02, sel_dep=2.0),
        # coarse grains less mobile than fines on every bed, though less so on a sandy one
        # (the sense of river-gravel mixture relations): mobility 0.3 on gravel to 0.75 on sand
        "coarse always less mobile (mob 0.3, overpass 2.5)": dict(fc0=REF["fc0"], fc_noise=0.02, mob=0.3, overpass=2.5),
    }
    jobs = [dict(name=k, grain=g, params=dict(seed=s), ncycles=600, every=10, keep=(600,) if s == 1 else ())
            for k, g in cases.items() for s in SEEDS]
    res = pool(jobs)
    out = {k: summarise([r for r in res if r["name"] == k]) for k in cases}
    for k in cases:
        rr = [r for r in res if r["name"] == k]
        out[k]["fc_profile"] = np.mean([r["fc_profile"] for r in rr], axis=0).tolist()
        for c in (100, 200, 400):
            v = [min(r["history"], key=lambda q: abs(q["cycle"] - c))["dfc_upper"] for r in rr]
            out[k][f"dfc_upper_{c}"] = float(np.nanmean(v))
    arrays = dict(x=res[0]["x"], y=res[0]["y"], h_plane=res[0]["h_plane"])
    for r in res:
        if r["kept"]:
            key = r["name"].replace(" ", "_").replace(",", "").replace("(", "").replace(")", "")
            arrays["h|" + r["name"]] = r["kept"][600]["h"]
            arrays["fc|" + r["name"]] = r["kept"][600]["fc"]
    np.savez(os.path.join(OUT, "E1.npz"), **arrays)
    save_json(os.path.join(OUT, "E1.json"), out)
    return out


def E2():
    """Dose-response: scale all size-dependent rules together from 'identical fractions' (0) to twice the reference."""
    out = []
    jobs = []
    for sc in (0.0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0):
        g = dict(REF, overpass=1.0 + sc * (REF["overpass"] - 1.0), thr=sc * REF["thr"], infil=min(sc * REF["infil"], 0.9))
        for s in SEEDS:
            jobs.append(dict(name=str(sc), grain=g, params=dict(seed=s), ncycles=600, every=20))
    res = pool(jobs)
    for sc in sorted({float(r["name"]) for r in res}):
        rr = [r for r in res if float(r["name"]) == sc]
        d = summarise(rr)
        d["scale"] = sc
        out.append(d)
    save_json(os.path.join(OUT, "E2.json"), out)
    return out


def E3():
    """Bulk composition, from all sand to all gravel."""
    jobs = []
    for fc in (0.0, 0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 1.0):
        for s in SEEDS:
            jobs.append(dict(name=str(fc), grain=dict(REF, fc0=fc), params=dict(seed=s), ncycles=800, every=5,
                             keep=(800,) if s == 1 else ()))
    res = pool(jobs)
    out = []
    arrays = dict(x=res[0]["x"], y=res[0]["y"], h_plane=res[0]["h_plane"])
    for fc in sorted({float(r["name"]) for r in res}):
        rr = [r for r in res if float(r["name"]) == fc]
        d = summarise(rr)
        d["fc0"] = fc
        d["cycles_to_relief_0p15"] = [time_to(r["history"], "relief", 0.15 * HS) for r in rr]
        d["cycles_to_relief_0p3"] = [time_to(r["history"], "relief", 0.3 * HS) for r in rr]
        for c in (200, 400, 800):
            d[f"n_horns_{c}"] = [min(r["history"], key=lambda q: abs(q["cycle"] - c))["n_horns"] for r in rr]
            d[f"relief_{c}"] = float(np.mean([min(r["history"], key=lambda q: abs(q["cycle"] - c))["relief"] for r in rr]))
        out.append(d)
        for r in rr:
            if r["kept"]:
                arrays[f"h|{fc}"] = r["kept"][800]["h"]
                arrays[f"fc|{fc}"] = r["kept"][800]["fc"]
    np.savez(os.path.join(OUT, "E3.npz"), **arrays)
    save_json(os.path.join(OUT, "E3.json"), out)
    return out


def E4():
    """Permeability feedback: water loss tied to bed composition, against the same loss applied uniformly."""
    jobs = []
    for fc in (0.7, 0.9):
        for inf in (0.0, 0.15, 0.3, 0.6, 0.9):
            for s in SEEDS:
                jobs.append(dict(name=f"comp|{fc}|{inf}", grain=dict(REF, fc0=fc, infil=inf), params=dict(seed=s),
                                 ncycles=600, every=10))
    # uniform conductivity (independent of composition): lam_c so large that permeability is 1 everywhere
    for inf in (0.0, 0.05, 0.15, 0.3, 0.6):
        for s in SEEDS:
            jobs.append(dict(name=f"uniform|0.7|{inf}", grain=dict(REF, fc0=0.7, infil=inf, lam_c=1e9),
                             params=dict(seed=s), ncycles=600, every=10))
    res = pool(jobs)
    out = []
    for name in sorted({r["name"] for r in res}):
        rr = [r for r in res if r["name"] == name]
        kind, fc, inf = name.split("|")
        d = summarise(rr)
        d.update(kind=kind, fc0=float(fc), infil=float(inf),
                 cycles_to_relief_0p15=[time_to(r["history"], "relief", 0.15 * HS) for r in rr])
        out.append(d)
    save_json(os.path.join(OUT, "E4.json"), out)
    return out


def E5():
    """Timing: does sorting lead or lag relief? Fine time resolution from a plane, well-mixed bed."""
    jobs = [dict(name="ref", grain=REF, params=dict(seed=s), ncycles=400, every=2) for s in range(1, 11)]
    res = pool(jobs)
    t = np.array([h["cycle"] for h in res[0]["history"]])
    rel = np.array([[h["relief"] for h in r["history"]] for r in res])
    dfc = np.array([[h["dfc_whole"] for h in r["history"]] for r in res])
    rr = np.array([[h["r_whole"] for h in r["history"]] for r in res])
    np.savez(os.path.join(OUT, "E5.npz"), t=t, relief=rel, dfc=dfc, r=rr)
    out = []
    for i, r in enumerate(res):
        f_rel = rel[i] / rel[i, -1]
        f_dfc = dfc[i] / dfc[i, -1]
        row = dict(seed=r["seed"])
        for frac in (0.1, 0.25, 0.5):
            row[f"t_relief_{frac}"] = float(t[np.argmax(f_rel >= frac)])
            row[f"t_dfc_{frac}"] = float(t[np.argmax(np.nan_to_num(f_dfc) >= frac)])
            row[f"t_r_gt_{frac}"] = float(t[np.argmax(np.nan_to_num(rr[i]) >= frac)])
        out.append(row)
    save_json(os.path.join(OUT, "E5.json"), out)
    return out


def _e6_nucleation(job):
    """Coarse patches on a plane bed: do horns form on them?"""
    seed, kind = job
    p = Params(**FIG9, seed=seed)
    rng = np.random.default_rng(1000 + seed)
    ny = p.ny
    y = (np.arange(ny) + 0.5) * p.dx
    # irregularly placed 1 m wide shore-normal coarse stripes, mean spacing 5.8 m (not the natural 3.7-4.2 m)
    centres = np.sort((np.arange(5) * 5.84 + rng.uniform(-1.5, 1.5, 5)) % 29.2)
    mask = np.zeros(ny, dtype=bool)
    for c in centres:
        d = np.abs(((y - c + 14.6) % 29.2) - 14.6)
        mask |= d < 0.5
    fc_init = np.where(mask[None, :], 0.95, 0.65) * np.ones((p.nx, 1))
    if kind == "uniform":
        fc_init = np.full((p.nx, ny), float(fc_init.mean()))
    gd = dict(REF, fc_noise=0.0)
    if kind == "patches, no infiltration":
        gd["infil"] = 0.0
    if kind == "patches, no overpassing":
        gd["overpass"] = 1.0
    g = GrainParams(**gd)
    m = CuspModel2F(p, g, fc_init=fc_init)
    out = dict(seed=seed, kind=kind, centres=centres.tolist())
    for c in (50, 100, 200, 400):
        m.run(c - m.cycle)
        rows = dg.swash_rows(p.nx, p.dx, m.S, 0.1, 0.9, p.x_swash)
        an = dg.alongshore_anomaly(m.h, rows)
        out[f"elev_on_patch_cm_{c}"] = float((an[mask].mean() - an[~mask].mean()) * 100)
        hp = np.array(dg.horn_positions(m.h, p.dx, m.S, p.x_swash))
        if hp.size:
            dist = [float(np.min(np.abs(((hp - c0 + 14.6) % 29.2) - 14.6))) for c0 in centres]
            out[f"mean_dist_patch_to_horn_{c}"] = float(np.mean(dist))
            out[f"n_horns_{c}"] = int(hp.size)
        out[f"relief_{c}"] = float(np.percentile(an, 95) - np.percentile(an, 5))
    return out


def _e6_memory(job):
    """After flattening the relief, do horns come back where the coarse patches are?"""
    seed, kind = job
    p = Params(**FIG9, seed=seed)
    g = GrainParams(**REF)
    m = CuspModel2F(p, g)
    m.run(400)
    rows = dg.swash_rows(p.nx, p.dx, m.S, 0.1, 0.9, p.x_swash)
    an_old = dg.alongshore_anomaly(m.h, rows)
    fc_old = m.fc.copy()
    h_old = m.h.copy()
    p2 = Params(**FIG9, seed=seed + 500)          # different swash randomness from here on
    if kind == "texture kept, relief flattened":
        m2 = CuspModel2F(p2, GrainParams(**dict(REF, fc_noise=0.0)), fc_init=fc_old)
    elif kind == "texture mixed, relief flattened":
        m2 = CuspModel2F(p2, GrainParams(**dict(REF, fc_noise=0.0)), fc_init=float(fc_old.mean()))
    elif kind == "texture mixed, 10% of relief kept":
        h0 = m.h_plane + 0.1 * (h_old - h_old.mean(axis=1, keepdims=True))
        m2 = CuspModel2F(p2, GrainParams(**dict(REF, fc_noise=0.0)), h0=h0, fc_init=float(fc_old.mean()))
    elif kind == "texture kept, 10% of relief kept":
        h0 = m.h_plane + 0.1 * (h_old - h_old.mean(axis=1, keepdims=True))
        m2 = CuspModel2F(p2, GrainParams(**dict(REF, fc_noise=0.0)), h0=h0, fc_init=fc_old)
    out = dict(seed=seed, kind=kind)
    for c in (50, 100, 200, 400):
        m2.run(c - m2.cycle)
        an_new = dg.alongshore_anomaly(m2.h, rows)
        out[f"corr_{c}"] = float(np.corrcoef(an_old, an_new)[0, 1])
    return out


def E6():
    """Nucleation on coarse patches, and memory of horn positions held by texture or by residual relief."""
    jobs_n = [(s, k) for s in range(1, 9)
              for k in ("patches", "uniform", "patches, no infiltration", "patches, no overpassing")]
    kinds = ("texture kept, relief flattened", "texture mixed, relief flattened",
             "texture mixed, 10% of relief kept", "texture kept, 10% of relief kept")
    jobs_m = [(s, k) for s in range(1, 9) for k in kinds]
    with ProcessPoolExecutor(WORKERS) as ex:
        nuc = list(ex.map(_e6_nucleation, jobs_n))
        mem = list(ex.map(_e6_memory, jobs_m))
    out = dict(nucleation=nuc, memory=mem)
    save_json(os.path.join(OUT, "E6.json"), out)
    return out


STORMS = {
    # name: (launch speed, one-sided randomness, approach angle of the fastest swash in degrees)
    "irregular, shore-normal": (3.5, 0.6, 0.0),
    "irregular, oblique": (3.5, 0.6, 20.0),
    "regular, twice the energy, shore-normal": (2.5 * 2 ** 0.5, 0.008, 0.0),
    "regular, calm size, oblique": (2.5, 0.008, 20.0),
}


def _e7(job):
    seed, two, kind = job
    u_storm, r_storm, ang = STORMS[kind]
    oblique = ang > 0
    base = dict(FIG9, nx=80, dt=0.04, seed=seed)
    p = Params(**base)
    m = CuspModel2F(p, GrainParams(**REF)) if two else CuspModel(p)
    hist = []

    def rec(phase):
        # bands are fixed to the calm-weather excursion (1.83 m) throughout, storm included
        s = snapshot(m, S=1.834) if two else dict(cycle=m.cycle,
                                                  relief=dg.cusp_metrics(m.h, p.dx, 1.834, x0=2.2)["relief"],
                                                  n_horns=len(dg.horn_positions(m.h, p.dx, 1.834, 2.2)))
        if two:
            xr = (m.x - 2.2) / 1.834
            fc = m.fc
            s["fc_upper_swash"] = float(fc[(xr >= 0.5) & (xr < 1.1)].mean())
            s["fc_swash"] = float(fc[(xr >= 0.0) & (xr < 1.1)].mean())
            s["fc_storm_zone"] = float(fc[(xr >= 1.1) & (xr < 2.0)].mean())
        s["phase"] = phase
        hist.append(s)

    for _ in range(400):
        m.step_cycle()
        if m.cycle % 10 == 0:
            rec("calm")
    # storm (see STORMS): launch speeds uniform in u_storm * [1 - r_storm, 1]; alongshore speed
    # u_storm * tan(angle), the same for every particle
    m.p = m.p.with_(u0=u_storm, u_rand=r_storm, v_mean=u_storm * np.tan(np.radians(ang)))
    for _ in range(100):
        m.step_cycle()
        if m.cycle % 5 == 0:
            rec("storm")
    m.p = m.p.with_(u0=2.5, u_rand=0.008, v_mean=0.0)
    for _ in range(500):
        m.step_cycle()
        if m.cycle % 10 == 0:
            rec("recovery")
    return dict(seed=seed, two=two, oblique=oblique, kind=kind, history=hist)


def E7():
    """Storm and recovery: 400 calm cycles, 100 storm cycles, 500 calm cycles. Four storms separate
    irregularity, energy and obliquity (STORMS)."""
    jobs = [(s, two, k) for s in SEEDS for two in (True, False) for k in STORMS]
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(_e7, jobs))
    save_json(os.path.join(OUT, "E7.json"), res)
    return res


def E8():
    """Stratigraphy under horns and bays after 600 cycles."""
    jobs = [dict(name="ref", grain=REF, params=dict(seed=s), ncycles=600, every=50, want_strat=True) for s in SEEDS]
    res = pool(jobs)
    out = []
    arrays = {}
    dz = 0.01
    for r in res:
        p = Params(**r["params"])
        rows = dg.swash_rows(p.nx, p.dx, r["S"], 0.5, 0.95, p.x_swash)
        horn, bay, an = dg.horn_bay_masks(r["h"], rows)
        sub, thick, h, h0 = r["sub_fc"], r["thick"], r["h"], r["h_initial"]
        nz = sub.shape[2]
        base_k = nz // 2                      # layers above this index were laid down during the run
        prof = {}
        for name, msk in (("horn", horn), ("bay", bay)):
            dh = (h - h0)[rows][:, msk]
            # composition as a function of depth below the bed surface, averaged over cells:
            # the top La is the (mixed) active layer, the substrate stack lies beneath it
            La = 0.02
            depth_bins = np.arange(0, 0.24, 0.01)
            acc = np.zeros(depth_bins.size)
            cnt = np.zeros(depth_bins.size)
            for i in rows:
                for j in np.where(msk)[0]:
                    top = thick[i, j]
                    for b, dpt in enumerate(depth_bins):
                        if dpt + 0.005 < La:
                            acc[b] += r["fc"][i, j]
                            cnt[b] += 1
                            continue
                        zz = top - (dpt + 0.005 - La)   # height above stack base of the middle of this depth slice
                        k = int(zz / dz)
                        if 0 <= k < nz and zz > 0:
                            acc[b] += sub[i, j, k]
                            cnt[b] += 1
            prof[name] = (acc / np.maximum(cnt, 1)).tolist()
            prof[name + "_net_change_cm"] = float(dh.mean() * 100)
            prof[name + "_surface_fc"] = float(r["fc"][rows][:, msk].mean())
        prof["seed"] = r["seed"]
        prof["relief_cm"] = float((np.percentile(an, 95) - np.percentile(an, 5)) * 100)
        out.append(prof)
    save_json(os.path.join(OUT, "E8.json"), out)
    return out


def E9():
    """Numerical robustness of the sorting result: active-layer thickness, time step, substrate resolution."""
    jobs = []
    for La in (0.005, 0.01, 0.02, 0.04, 0.08):
        for s in SEEDS:
            jobs.append(dict(name=f"La|{La}", grain=dict(REF, La=La, dz=min(0.01, La)), params=dict(seed=s),
                             ncycles=600, every=20))
    for dtf in (0.25, 0.5, 1.0):
        for s in SEEDS:
            jobs.append(dict(name=f"dt|{dtf}", grain=REF, params=dict(seed=s, dt=0.04 * dtf), ncycles=600, every=20))
    for ps in (2, 3, 5):
        for s in SEEDS:
            jobs.append(dict(name=f"pspace|{ps}", grain=REF, params=dict(seed=s, particle_spacing=ps), ncycles=600,
                             every=20))
    res = pool(jobs)
    out = []
    for name in sorted({r["name"] for r in res}):
        rr = [r for r in res if r["name"] == name]
        d = summarise(rr)
        d["group"], d["value"] = name.split("|")
        out.append(d)
    save_json(os.path.join(OUT, "E9.json"), out)
    return out


def _e10(seed):
    """Flow and slope diagnostics on mixed-sediment cusps (and the single-grain run with the same seed)."""
    out = dict(seed=seed)
    for label, m in (("mixed", CuspModel2F(Params(**FIG9, seed=seed), GrainParams(**REF))),
                     ("single", CuspModel(Params(**FIG9, seed=seed)))):
        m.run(300)
        m.enable_flow_accumulators()
        ex = {k: [] for k in ("horn_to_bay", "horn_to_horn", "bay_to_bay")}
        wat_h, wat_b = [], []
        for _ in range(30):
            m.step_cycle()
            ok = np.isfinite(m.last_y_out)
            e = dg.exit_through_bays(m.last_y_in[ok], m.last_y_out[ok], m.h, m.p.dx, m.S, m.p.x_swash)
            for k in ex:
                ex[k].append(e[k])
            if label == "mixed":
                rows = dg.swash_rows(m.p.nx, m.p.dx, m.S, 0.2, 0.9, m.p.x_swash)
                horn, bay, _ = dg.horn_bay_masks(m.h, rows)
                jl = np.minimum((m.last_y_in / m.p.dx).astype(int), m.p.ny - 1)
                wat_h.append(1 - m.last_wat[horn[jl]].mean())
                wat_b.append(1 - m.last_wat[bay[jl]].mean())
        n, ub, vb = m.flow_field()
        r, frac = dg.flow_divergence_index(n, vb, m.h, m.p.dx, m.S, m.p.x_swash)
        sh, sb = dg.slope_horn_bay(m.h, m.p.dx, m.S, lo=0.5, hi=1.0, x0=m.p.x_swash)
        cm = dg.cusp_metrics(m.h, m.p.dx, m.S, x0=m.p.x_swash)
        nh = len(dg.horn_positions(m.h, m.p.dx, m.S, m.p.x_swash))
        d = dict(divergence_r=r, slope_horn_upper=sh, slope_bay_upper=sb, relief=cm["relief"], n_horns=nh,
                 relief_over_spacing=cm["relief"] / (29.2 / max(nh, 1)),
                 **{k: float(np.nanmean(v)) for k, v in ex.items()})
        if label == "mixed":
            d["water_loss_horn_entry"] = float(np.mean(wat_h))
            d["water_loss_bay_entry"] = float(np.mean(wat_b))
            rows = dg.swash_rows(m.p.nx, m.p.dx, m.S, 0.2, 0.9, m.p.x_swash)
            horn, bay, _ = dg.horn_bay_masks(m.h, rows)
            ff = 1 - m.fc[rows]
            perm = np.clip(1 - ff / REF["lam_c"], 0, None) ** 2
            d["perm_horn"] = float(perm[:, horn].mean())
            d["perm_bay"] = float(perm[:, bay].mean())
        out[label] = d
    return out


def E10():
    with ProcessPoolExecutor(WORKERS) as ex:
        res = list(ex.map(_e10, range(1, 9)))
    save_json(os.path.join(OUT, "E10.json"), res)
    return res


def _e11(seed):
    m = CuspModel2F(Params(**FIG9, seed=seed), GrainParams(**REF))
    xr = (m.x - m.p.x_swash) / m.S
    out = []
    prev = None
    for c in range(50, 601, 50):
        m.run(c - m.cycle)
        cur = (m.h.copy(), m.fc.copy())
        if prev is not None:
            for name, (a, b) in (("lower", (0.0, 0.5)), ("upper", (0.5, 1.1))):
                rows = (xr >= a) & (xr < b)
                dz = (cur[0] - prev[0])[rows].ravel()
                dfc = (cur[1] - prev[1])[rows].ravel()
                acc = dz > 0.005
                ero = dz < -0.005
                out.append(dict(seed=seed, block_end=c, band=name, r=float(np.corrcoef(dz, dfc)[0, 1]),
                                p_coarsen_given_accrete=float((dfc[acc] > 0).mean()) if acc.any() else None,
                                p_fine_given_erode=float((dfc[ero] < 0).mean()) if ero.any() else None,
                                n_acc=int(acc.sum()), n_ero=int(ero.sum())))
        prev = cur
    return out


def E11():
    """Does accretion go with coarsening? Cell-wise, over blocks of 50 cycles."""
    with ProcessPoolExecutor(WORKERS) as ex:
        res = [q for r in ex.map(_e11, SEEDS) for q in r]
    save_json(os.path.join(OUT, "E11.json"), res)
    return res


def E12():
    """Is the sorting pattern steady? 3000-cycle histories of contrast, relief and horn count."""
    cases = {"reference": REF, "overpassing only": dict(fc0=REF["fc0"], fc_noise=0.02, overpass=3.0)}
    jobs = [dict(name=k, grain=g, params=dict(seed=s, nx=70), ncycles=3000, every=25)
            for k, g in cases.items() for s in SEEDS]
    res = pool(jobs)
    out = {}
    for k in cases:
        rr = [r for r in res if r["name"] == k]
        t = [h["cycle"] for h in rr[0]["history"]]
        d = dict(cycle=t)
        for key in ("dfc_upper", "dfc_lower", "dfc_whole", "r_whole", "relief", "n_horns", "swash_net", "fc_top", "fc_base"):
            a = np.array([[h[key] for h in r["history"]] for r in rr], dtype=float)
            d[key] = np.nanmean(a, axis=0).tolist()
            d[key + "_sd"] = np.nanstd(a, axis=0).tolist()
        d["inv_err"] = float(max(abs(e) for r in rr for e in r["inventory_error"]))
        out[k] = d
    save_json(os.path.join(OUT, "E12.json"), out)
    return out


ALL = dict(E1=E1, E2=E2, E3=E3, E4=E4, E5=E5, E6=E6, E7=E7, E8=E8, E9=E9, E10=E10, E11=E11, E12=E12)

if __name__ == "__main__":
    import time
    for name in (sys.argv[1:] or list(ALL)):
        t = time.time()
        ALL[name]()
        print(f"{name}: done in {time.time() - t:.0f} s", flush=True)
