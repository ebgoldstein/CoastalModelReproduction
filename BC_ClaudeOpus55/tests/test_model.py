"""Unit tests for the cellular beach-cusp model. Run with:  python -m pytest tests -q"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cuspmodel import core, strat  # noqa: E402
from cuspmodel.model import CuspModel, Params  # noqa: E402
from cuspmodel.model2f import CuspModel2F  # noqa: E402

G = 9.81


def _one_particle(p, u0, v0=0.0, y0=1.5):
    """Track one particle over a plane beach without moving any sediment."""
    m = CuspModel(p)
    x, y, u, v = 0.0, y0, u0, v0
    h_sw = m.h_ref if p.surf_mode == 3 else -1.0
    xs = [x]
    for _ in range(100000):
        x, y, u, v, crossed, sp2, ycr, insw = core.move_particle(m.h, x, y, u, v, p.g, p.dx, p.time_step, p.x_swash, h_sw)
        xs.append(x)
        if x < 0:
            break
    return np.array(xs), u, v


def test_swash_excursion_and_period_match_ballistic_theory():
    p = Params(ny=30)
    xs, u, v = _one_particle(p, p.u0)
    S = p.u0 ** 2 / (2 * G * np.sin(np.radians(p.slope_deg)))
    assert abs(S - 1.83) < 0.01                      # Coco et al. (2000): about 1.8 m for 2.5 m/s on 10 degrees
    assert abs((xs.max() - p.x_swash) - S) < 0.5 * p.dx
    T = (len(xs) - 1) * p.time_step
    assert abs(T - p.round_trip_time) < 2 * p.time_step


def test_particle_returns_with_launch_speed_on_plane_beach():
    p = Params(ny=30)
    xs, u, v = _one_particle(p, p.u0, v0=0.1)
    assert abs(np.hypot(u, v) - np.hypot(p.u0, 0.1)) < 1e-9


def test_slow_particle_turns_round_instead_of_sticking_at_the_swash_edge():
    """A particle that enters the swash zone and comes back within the same step must
    leave it again (moving seaward) rather than be parked on the edge."""
    p = Params(ny=30)
    m = CuspModel(p)
    x, y, u, v, crossed, sp2, ycr, insw = core.move_particle(
        m.h, p.x_swash - 1e-4, 1.5, 0.02, 0.0, p.g, p.dx, p.time_step, p.x_swash, -1.0)
    assert crossed and x < p.x_swash and u < 0 and abs(abs(u) - 0.02) < 1e-9


def test_horn_positions_finds_nothing_on_a_featureless_bed():
    from cuspmodel import diagnostics as dg
    rng = np.random.default_rng(0)
    p = Params(ny=292, nx=62, x_swash=2.2)
    m = CuspModel(p)
    assert dg.horn_positions(m.h + 1e-6 * rng.standard_normal(m.h.shape), p.dx, m.S, p.x_swash) == []
    y = (np.arange(p.ny) + 0.5) * p.dx
    bumpy = m.h + 0.05 * np.sin(2 * np.pi * y / 3.65)[None, :]
    assert len(dg.horn_positions(bumpy, p.dx, m.S, p.x_swash)) == 8


def test_sediment_is_conserved_exactly():
    m = CuspModel(Params(seed=4, ny=150))
    v0 = m.h.sum()
    m.run(60)
    assert abs(m.h.sum() - v0) < 1e-9
    assert m.metrics()["relief"] > 0.01               # and the bed has actually changed


def test_plane_beach_is_nearly_neutral_without_the_downstream_lag():
    """With lag_time = 0 (Werner & Fink's rule) the up-rush deposit and back-wash erosion nearly cancel on a plane beach:
    the net change of the mean profile after one cycle is a small fraction of the
    gross amount each row receives."""
    p = Params(seed=1, ny=300, lag_time=0.0)
    m = CuspModel(p)
    m.step_cycle()
    net = (m.h - m.h_initial).mean(axis=1)
    i0 = int((p.x_swash + 0.2 * m.S) / p.dx)
    i1 = int((p.x_swash + 0.8 * m.S) / p.dx)
    # gross deposit per cell per cycle: (particles per column) * capacity / rows in the swash
    gross = (m.n_particles / p.ny) * p.cs * p.u0 ** 2 / (m.S / p.dx)
    assert np.abs(net[i0:i1]).max() < 0.15 * gross


def test_downstream_exchange_moves_sediment_landward():
    """With the bed change applied 1.5 cells downstream of where the capacity changed (the default),
    the swash zone gains sediment at the expense of the seaward strip, as in
    Coco et al. (2000, Fig. 5)."""
    m = CuspModel(Params(seed=1, ny=300))
    m.run(20)
    mm = m.metrics()
    assert mm["swash_net"] > 0 and abs(mm["swash_net"] + mm["surf_net"]) < 1e-9


def test_transport_exponent_one_moves_no_sediment():
    m = CuspModel(Params(seed=1, ny=90, exponent=1.0))
    m.run(5)
    assert np.abs(m.h - m.h_initial).max() < 1e-12      # only the round-off of re-grading a plane


def test_footprint_change_conserves_and_flattens():
    rng = np.random.default_rng(0)
    h = rng.normal(0, 0.01, (20, 20)) + 0.17 * np.arange(20)[:, None] * 0.1
    rows = np.empty(core.MAXF, dtype=np.int64)
    cols = np.empty(core.MAXF, dtype=np.int64)
    dz = np.empty(core.MAXF)
    for mode in (0, 1, 2, 3):
        for amount in (0.004, -0.004):
            n = core.footprint_change(h, 10, 10, 2, amount, mode, 1.0, rows, cols, dz)
            assert n == 25
            assert abs(dz[:n].sum() - amount) < 1e-12
    # mode 3 with theta = 1 leaves the footprint exactly planar
    n = core.footprint_change(h, 10, 10, 2, 0.004, 3, 1.0, rows, cols, dz)
    z = np.array([h[rows[k], cols[k]] + dz[k] for k in range(n)]).reshape(5, 5)
    assert np.abs(np.diff(z, 2, axis=0)).max() < 1e-12 and np.abs(np.diff(z, 2, axis=1)).max() < 1e-12


def test_angle_of_repose_is_enforced():
    h = np.zeros((12, 12))
    h[6, 6] = 0.5
    e = np.empty((0, 0))
    lim = np.tan(np.radians(30.0)) * 0.1
    v0 = h.sum()
    qi = np.empty(4096, dtype=np.int64)
    qj = np.empty(4096, dtype=np.int64)
    inq = np.zeros(h.shape, dtype=np.bool_)
    core.repose_enforce(h, 6, 6, 1, lim, qi, qj, inq)      # one call, small window:
    assert abs(h.sum() - v0) < 1e-12                                    # the avalanche is followed to the end
    assert not inq.any()
    assert np.abs(np.diff(h, axis=0)).max() <= lim * 1.001
    dy = np.abs(h - np.roll(h, 1, axis=1))
    assert dy.max() <= lim * 1.001


def test_stratigraphy_conserves_each_fraction():
    rng = np.random.default_rng(1)
    nx, ny, La, dz, nz = 5, 6, 0.02, 0.005, 30
    ac, af, sub, thick = strat.init_bed(nx, ny, La, dz, nz, 0.3)
    budget = np.zeros(4)
    c0, f0 = strat.coarse_inventory(ac, af, sub, thick, dz)
    ext_c = ext_f = 0.0
    for it in range(1500):
        dc = np.maximum(rng.normal(0, 0.004, (nx, ny)), -ac)
        df = np.maximum(rng.normal(0.0003 * np.sin(it / 200), 0.004, (nx, ny)), -af)
        ac += dc
        af += df
        ext_c += dc.sum()
        ext_f += df.sum()
        strat.restore_active_layer(ac, af, sub, thick, La, dz, 0.3, budget)
        assert np.allclose(ac + af, La, atol=1e-12)
    c1, f1 = strat.coarse_inventory(ac, af, sub, thick, dz)
    assert abs(c1 - (c0 + ext_c - budget[0] + budget[2])) < 1e-9
    assert abs(f1 - (f0 + ext_f - budget[1] + budget[3])) < 1e-9


def test_two_fraction_neutral_limit_is_identical_to_single_grain():
    """Identical twins: with neutral grain rules the bed evolves exactly as the baseline
    and the composition never changes."""
    p = Params(seed=3, ny=150)
    a = CuspModel(p)
    b = CuspModel2F(p, fc0=0.4)
    a.run(60)
    b.run(60)
    assert np.array_equal(a.h, b.h)
    assert np.abs(b.fc - 0.4).max() < 1e-9


def test_two_fraction_budgets_close_with_all_rules_on():
    m = CuspModel2F(Params(seed=2, ny=150), fc0=0.7, fc_noise=0.05, sel_dep=2.0, trap=3.0, mob=0.8,
                    overpass=3.0, thr=0.08, chi=0.5, exch=0.2, infil=0.3)
    m.run(60)
    ec, ef = m.inventory_error()
    assert abs(ec) < 1e-10 and abs(ef) < 1e-10
    assert m.ac.min() >= -1e-12 and m.af.min() >= -1e-12
    assert 0.0 <= m.fc.min() and m.fc.max() <= 1.0 + 1e-12
    # the book-kept sediment column tracks the bed level
    assert np.abs((m.h - m.h_initial) - (m.thick - m.gp.nz // 2 * m.gp.dz)).max() < 1e-9
    assert m.fc.std() > 1e-3                           # sorting actually happened


def test_two_fraction_avalanches_move_sediment_with_the_bed():
    """Angle-of-repose transfers must carry their sediment: bed level and book-kept
    column stay identical even when avalanches are frequent (low repose angle)."""
    m = CuspModel2F(Params(seed=2, ny=150, repose_deg=12.0), fc0=0.6, fc_noise=0.05, overpass=3.0, exch=0.1)
    m.run(150)
    ec, ef = m.inventory_error()
    assert abs(ec) < 1e-10 and abs(ef) < 1e-10
    col = m.thick + m.ac + m.af - (m.gp.nz // 2 * m.gp.dz + m.gp.La)
    assert np.abs((m.h - m.h_initial) - col).max() < 1e-9


def test_single_fraction_limits_reproduce_baseline():
    """A bed of one fraction only must behave as the single-grain model whatever the
    size-selective rules say (there is nothing to select), and must stay one fraction."""
    p = Params(seed=5, ny=150)
    a = CuspModel(p)
    a.run(300)
    for fc0 in (0.0, 1.0):
        b = CuspModel2F(p, fc0=fc0, sel_dep=3.0, mob=0.5, overpass=3.0, exch=0.2)
        b.run(300)
        assert np.array_equal(a.h, b.h)
        assert np.abs(b.fc - fc0).max() < 1e-9
        ec, ef = b.inventory_error()
        assert abs(ec) < 1e-10 and abs(ef) < 1e-10


def test_gross_exchange_is_a_rate_in_time():
    """Halving the time step must leave the amount of gross exchange per unit time unchanged."""
    from cuspmodel.model2f import GrainParams
    m1 = CuspModel2F(Params(ny=60), GrainParams(exch=0.2))
    m2 = CuspModel2F(Params(ny=60, dt=0.02), GrainParams(exch=0.2))
    assert abs(m1._gp[7] - 0.2) < 1e-12
    assert abs((1 - m2._gp[7]) ** 2 - 0.8) < 1e-12
