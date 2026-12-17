"""
Case drivers for the XBeach 1D validation suite.

Each function builds an XBeach1D model for one validation case from the paper,
runs it, and returns the fields needed by reproduce_figures.py.

Cases:
  * analytical_basin    -- Sampson/Thacker parabolic-basin moving shoreline
                           (exact NLSW benchmark; flow-solver verification)
  * lip11d_hydro        -- LIP11D delta flume test 2E, wave transformation
                           (Fig 2: Hrms_HI, mean w.l. setup, Hrms_LO)
  * lip11d_morpho       -- LIP11D test 2E dune-erosion profile evolution
                           (Fig 4: 0 h vs 8 h profile)
"""
from __future__ import annotations

import os
import numpy as np

from model import XBeach1D, G, RHO, wave_celerity

HERE = os.path.dirname(os.path.abspath(__file__))
DIG = os.path.join(HERE, "digitized")


# ----------------------------------------------------------------------------
# wave-group generator: synthesize an envelope Hrms(t) from a JONSWAP spectrum
# ----------------------------------------------------------------------------
def jonswap_envelope(Hm0, Tp, duration, dt, gamma_j=3.3, seed=1, df=0.005):
    """Generate a short-wave-group rms-height time series Hrms(t).

    A JONSWAP spectrum is sampled with random phases to build a surface-
    elevation time series; the slowly-varying wave envelope is obtained from
    the analytic signal (Hilbert transform) and converted to a wave-group
    Hrms(t) = sqrt(8 * <eta^2>_envelope).
    """
    from scipy.signal import hilbert

    rng = np.random.default_rng(seed)
    t = np.arange(0.0, duration, dt)
    fp = 1.0 / Tp
    f = np.arange(df, 3.0 * fp, df)
    sigma = np.where(f <= fp, 0.07, 0.09)
    r = np.exp(-((f - fp) ** 2) / (2 * sigma ** 2 * fp ** 2))
    alpha = 1.0
    S = alpha * G ** 2 * (2 * np.pi) ** -4 * f ** -5 * \
        np.exp(-1.25 * (f / fp) ** -4) * gamma_j ** r
    # scale to target Hm0
    m0 = np.trapezoid(S, f)
    S *= (Hm0 / (4.0 * np.sqrt(m0))) ** 2
    amp = np.sqrt(2.0 * S * df)
    phase = rng.uniform(0, 2 * np.pi, f.size)
    eta = np.sum(amp[None, :] * np.cos(2 * np.pi * f[None, :] * t[:, None] + phase[None, :]), axis=1)
    env = np.abs(hilbert(eta))           # instantaneous (slowly-varying) amplitude
    # The wave-group-resolved short-wave rms height is proportional to the
    # envelope amplitude. We normalise so that the quadratic mean of the
    # Hrms time series equals the target offshore Hrms = Hm0/sqrt(2); this is
    # exactly Eq (0.32) at the boundary and preserves the wave-group
    # variability that generates the surf-beat / infragravity motions.
    Hrms_target = Hm0 / np.sqrt(2.0)
    Hrms = env / np.sqrt(np.mean(env ** 2)) * Hrms_target
    return t, Hrms, eta


# ----------------------------------------------------------------------------
# 1. analytical parabolic-basin moving-shoreline benchmark
# ----------------------------------------------------------------------------
def analytical_basin(h0=10.0, a=3000.0, B=2.0, nx=400, nper=2.0, CFL=0.5):
    x = np.linspace(-1.5 * a, 1.5 * a, nx)
    zb = h0 * x ** 2 / a ** 2
    omega = np.sqrt(2 * G * h0) / a
    T = 2 * np.pi / omega

    def exact(t):
        zs = h0 + B ** 2 / (4 * G) - B ** 2 / (4 * G) * np.cos(2 * omega * t) \
            - B * omega / G * x * np.cos(omega * t)
        return zs

    m = XBeach1D(x, zb, zs0=h0, waves=False, morphology=False, friction=False,
                 left_wall=True, right_wall=True, CFL=CFL)
    zs0 = exact(0.0)
    m.zs = np.maximum(zs0, zb); m._update_depth()
    u0 = B * 0.0  # u=0 at t=0
    m.uu[:] = 0.0
    tend = nper * T
    while m.t < tend:
        dt = min(m.auto_dt(), tend - m.t)
        if dt <= 0:
            break
        m.step(dt)
    zse = exact(m.t)
    wet = (zse - zb) > 0.05
    return dict(x=x, zb=zb, zs_model=m.zs, zs_exact=zse, wet=wet, T=T, t=m.t)


# ----------------------------------------------------------------------------
# 2. LIP11D-2E wave transformation (hydrodynamics only, Fig 2)
# ----------------------------------------------------------------------------
def _load_lip_bathy():
    from tools.digitize import load_series_csv
    xb, zb = load_series_csv(os.path.join(DIG, "lip11d_bathy.csv"))
    return xb, zb


def build_lip11d_grid(dx=1.0):
    import sys
    sys.path.insert(0, os.path.dirname(HERE))
    xb, zb = _load_lip_bathy()
    x = np.arange(0.0, 200.0 + dx, dx)
    zbed = np.interp(x, xb, zb)
    return x, zbed


def lip11d_hydro(dx=1.0, duration=600.0, spinup=120.0, seed=3, CFL=0.7):
    """Run LIP11D-2E hydrodynamics (first-order steering: no incoming bound
    long wave). Returns time-averaged Hrms_HI, mean w.l. (setup), Hrms_LO,
    Urms_HI, Urms_LO over the cross-shore profile.

    duration -- total wave-group simulation time [s]
    spinup   -- initial period excluded from statistics [s]
    """
    x, zbed = build_lip11d_grid(dx)
    zs0 = 4.58
    Tp = 5.0
    Hm0 = 1.4
    Hrms0 = Hm0 / np.sqrt(2.0)

    m = XBeach1D(x, zbed, zs0=zs0, Tp=Tp, Hrms0=Hrms0,
                 waves=True, morphology=False, roller=True,
                 left_wall=False, right_wall=True, CFL=CFL)

    # wave-group envelope offshore (first-order: bound long wave = 0)
    dt_ts = 0.25
    t_ts, Hrms_ts, eta_ts = jonswap_envelope(Hm0, Tp, duration + 5.0, dt_ts, seed=seed)
    # smooth slightly to group scale
    m.Hrms_ts = lambda t: float(np.interp(t, t_ts, Hrms_ts))
    m.zeta_in = lambda t: 0.0     # first-order steering: no bound long wave
    m.zs_bc = lambda t: zs0

    # accumulators for statistics
    nx = m.nx
    sumH2 = np.zeros(nx)          # <H^2> for Hrms_HI
    sum_zs = np.zeros(nx)
    sum_zs2 = np.zeros(nx)
    sum_u = np.zeros(nx)
    sum_u2 = np.zeros(nx)
    sum_urms2 = np.zeros(nx)
    sum_h = np.zeros(nx)
    nstat = 0

    while m.t < duration:
        dt = min(m.auto_dt(), 0.5)
        m.step(dt)
        if m.t >= spinup:
            sumH2 += m.Hrms ** 2
            sum_zs += m.zs
            sum_zs2 += m.zs ** 2
            uc = m._u_centre()
            sum_u += uc
            sum_u2 += uc ** 2
            sum_urms2 += m.urms ** 2
            sum_h += m.h
            nstat += 1

    Hrms_HI = np.sqrt(sumH2 / nstat)
    mean_zs = sum_zs / nstat
    var_zs = np.maximum(sum_zs2 / nstat - mean_zs ** 2, 0.0)
    Hrms_LO = np.sqrt(8.0 * var_zs)
    mean_u = sum_u / nstat
    var_u = np.maximum(sum_u2 / nstat - mean_u ** 2, 0.0)
    Urms_LO = np.sqrt(var_u)
    Urms_HI = np.sqrt(sum_urms2 / nstat)
    mean_h = sum_h / nstat

    # mask the swash/shoreline zone where the wave-group statistics become
    # invalid (mean depth too small): NaN there so curves are not plotted.
    swash = mean_h < 0.25
    for arr in (Hrms_HI, Hrms_LO, Urms_HI, Urms_LO):
        arr[swash] = np.nan

    return dict(x=x, zb=zbed, zs0=zs0, mean_h=mean_h,
                Hrms_HI=Hrms_HI, mean_zs=mean_zs, Hrms_LO=Hrms_LO,
                Urms_HI=Urms_HI, Urms_LO=Urms_LO)


# ----------------------------------------------------------------------------
# 3. LIP11D-2E dune-erosion profile evolution (morphodynamics, Fig 4)
# ----------------------------------------------------------------------------
def lip11d_morpho(dx=1.0, hydro_time=2880.0, fmor=10.0, seed=3, CFL=0.7,
                  duration_scale=1.0):
    """Run LIP11D-2E with morphology. Per the paper, 0.8 h of hydrodynamic
    time at fmor=10 represents 8 h morphological time. Returns the initial
    and final bed profiles.

    hydro_time -- hydrodynamic simulation time [s] (0.8 h = 2880 s)
    """
    x, zbed = build_lip11d_grid(dx)
    zs0 = 4.56          # Fig 4 caption: water level 4.56 m
    Tp = 5.0
    Hm0 = 1.4
    Hrms0 = Hm0 / np.sqrt(2.0)

    m = XBeach1D(x, zbed, zs0=zs0, Tp=Tp, Hrms0=Hrms0,
                 waves=True, morphology=True, roller=True,
                 fmor=fmor, d50=0.0002, d90=0.0003,
                 left_wall=False, right_wall=True, CFL=CFL)

    dt_ts = 0.25
    t_ts, Hrms_ts, _ = jonswap_envelope(Hm0, Tp, hydro_time * duration_scale + 5.0, dt_ts, seed=seed)
    m.Hrms_ts = lambda t: float(np.interp(t, t_ts, Hrms_ts))
    m.zeta_in = lambda t: 0.0
    m.zs_bc = lambda t: zs0

    zb_init = m.zb.copy()
    Tend = hydro_time * duration_scale
    nstep = 0
    while m.t < Tend:
        dt = min(m.auto_dt(), 0.5)
        m.step(dt)
        nstep += 1

    return dict(x=x, zb_init=zb_init, zb_final=m.zb.copy(),
                morph_time_h=hydro_time * fmor / 3600.0, nstep=nstep)
