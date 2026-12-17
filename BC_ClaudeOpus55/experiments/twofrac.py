"""Helpers for the two-grain-size experiments: one run, with band-resolved sorting diagnostics."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT  # noqa: E402,F401
from presets import FIG9  # noqa: E402
from cuspmodel import diagnostics as dg  # noqa: E402
from cuspmodel.model import Params  # noqa: E402
from cuspmodel.model2f import CuspModel2F, GrainParams  # noqa: E402

BANDS = {"lower": (0.1, 0.5), "upper": (0.5, 1.0), "whole": (0.1, 1.0)}


def band_sorting(m, lo, hi, S=None):
    """Horn-minus-bay surface coarse fraction and elevation-composition correlation in one cross-shore band."""
    p = m.p
    s = dg.sorting_metrics(m.h, m.fc, p.dx, S or m.S, lo=lo, hi=hi, x0=p.x_swash)
    return s["dfc_horn_bay"], s["r_elev_coarse"]


def zone_means(m, S=None):
    """Alongshore-mean surface coarse fraction by cross-shore zone (fractions of the swash excursion above the boundary)."""
    p = m.p
    xr = (m.x - p.x_swash) / (S or m.S)
    fc = m.fc.mean(axis=1)
    z = lambda a, b: float(fc[(xr >= a) & (xr < b)].mean())  # noqa: E731
    return dict(fc_strip=z(-1.0, -0.1), fc_base=z(0.0, 0.2), fc_mid=z(0.35, 0.65), fc_top=z(0.85, 1.1),
                fc_above=z(1.15, 1.6))


def snapshot(m, S=None):
    """Diagnostics of the current state. S fixes the reference swash excursion used to define the
    cross-shore bands (default: the excursion of the current forcing)."""
    S = S or m.S
    out = dict(cycle=m.cycle)
    cm = dg.cusp_metrics(m.h, m.p.dx, S, x0=m.p.x_swash)
    out["relief"] = cm["relief"]
    out["n_horns"] = len(dg.horn_positions(m.h, m.p.dx, S, m.p.x_swash))
    for name, (lo, hi) in BANDS.items():
        d, r = band_sorting(m, lo, hi, S)
        out[f"dfc_{name}"] = d
        out[f"r_{name}"] = r
    out.update(zone_means(m, S))
    out["water"] = getattr(m, "last_water", 1.0)
    prof = (m.h - m.h_initial).mean(axis=1)
    out["swash_net"] = float(prof[m.x >= m.p.x_swash].sum() * m.p.dx)
    return out


def run2f(job):
    """job: name, grain={...}, [params={...}], ncycles, [every], [keep] (cycles at which to keep h and fc),
    [fc_init] (array or scalar), [h0]."""
    params = {**FIG9, **job.get("params", {})}
    m = CuspModel2F(Params(**params), GrainParams(**job.get("grain", {})), h0=job.get("h0"),
                    fc_init=job.get("fc_init"))
    every = int(job.get("every", 10))
    keep = set(job.get("keep", ()))
    hist = []
    kept = {}
    for _ in range(int(job["ncycles"])):
        m.step_cycle()
        if m.cycle % every == 0:
            hist.append(snapshot(m))
        if m.cycle in keep:
            kept[m.cycle] = dict(h=m.h.copy(), fc=m.fc.copy())
    out = dict(name=job["name"], grain=dict(job.get("grain", {})), params=params, seed=params.get("seed", 0),
               history=hist, final=snapshot(m), kept=kept, x=m.x, y=m.y, h_plane=m.h_plane,
               fc_profile=m.fc.mean(axis=1), inventory_error=[float(e) for e in m.inventory_error()], S=m.S)
    if job.get("want_strat"):
        out["sub_fc"] = m.sub_fc.copy()
        out["thick"] = m.thick.copy()
        out["h"] = m.h.copy()
        out["fc"] = m.fc.copy()
        out["h_initial"] = m.h_initial.copy()
    return out
