"""Shared helpers for running batches of model cases in parallel."""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from cuspmodel.model import CuspModel, Params  # noqa: E402
from cuspmodel.model2f import CuspModel2F, GrainParams  # noqa: E402

RESULTS = os.path.join(ROOT, "results")
FIGURES = os.path.join(ROOT, "figures")


def build(job):
    """Model for a job dict: params={...} and, for a two-fraction run, grain={...}."""
    p = Params(**job.get("params", {}))
    if "grain" in job:
        return CuspModel2F(p, GrainParams(**job["grain"]), h0=job.get("h0"), fc_init=job.get("fc_init"))
    return CuspModel(p, h0=job.get("h0"))


def run_case(job):
    """Run one case.

    job keys: name, params, [grain], ncycles, record_every (metrics cadence),
    snapshots (cycles at which to keep the bed and, for two-fraction runs, the
    surface coarse fraction), [h0], [fc_init].
    """
    t0 = time.time()
    m = build(job)
    rec = int(job.get("record_every", 50))
    snaps = set(int(c) for c in job.get("snapshots", ()))
    two = isinstance(m, CuspModel2F)
    hist = []
    snap = {}
    if 0 in snaps:
        snap[0] = {"h": m.h.copy()}
        if two:
            snap[0]["fc"] = m.fc.copy()
    for _ in range(int(job["ncycles"])):
        m.step_cycle()
        if m.cycle % rec == 0:
            hist.append(m.metrics())
        if m.cycle in snaps:
            snap[m.cycle] = {"h": m.h.copy()}
            if two:
                snap[m.cycle]["fc"] = m.fc.copy()
    out = {"name": job["name"], "params": m.params_dict(), "history": hist,
           "seconds": time.time() - t0, "snap": snap, "x": m.x, "y": m.y, "h_plane": m.h_plane}
    if two:
        out["inventory_error"] = m.inventory_error()
    return out


def run_batch(jobs, workers=None):
    workers = workers or min(len(jobs), max(1, (os.cpu_count() or 4) - 4))
    with ProcessPoolExecutor(workers) as ex:
        return list(ex.map(run_case, jobs))


def first_cycle(hist, key, thr):
    """First recorded cycle at which hist[key] >= thr (None if never)."""
    for h in hist:
        v = h.get(key)
        if v is not None and np.isfinite(v) and v >= thr:
            return h["cycle"]
    return None


def at_cycle(hist, cyc):
    return min(hist, key=lambda q: abs(q["cycle"] - cyc))


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items() if not isinstance(v, np.ndarray) and k != "snap"}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        o = o.item()
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o


def save_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(jsonable(obj), f, indent=1)
