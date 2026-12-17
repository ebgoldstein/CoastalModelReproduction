"""
Reproduction of the barrier morphodynamic model of

    Lorenzo-Trueba, J., and A. D. Ashton (2014), "Rollover, drowning, and
    discontinuous retreat: Distinct modes of barrier response to sea-level rise
    arising from a simple morphodynamic model", J. Geophys. Res. Earth Surf.,
    119, doi:10.1002/2013JF002941.

Implemented FROM SCRATCH from the paper PDF (equations cited by their number in
the paper).  No original/published model code was consulted.

----------------------------------------------------------------------------
Geometry (section 3.2, Figure 2)
----------------------------------------------------------------------------
Three moving boundaries, x positive landward, z positive up.  Origin at the
shoreface toe at t = 0.

  shoreface toe :  x = xT ,  z = Z(t) - DT          (DT = toe depth, constant)
  shoreline     :  x = xS ,  z = Z(t)
  back-barrier  :  x = xB ,  z = Z(t) + H(t)        (H = barrier height a.s.l.)

Derived quantities:
  shoreface slope        alpha = DT / (xS - xT)                          (eq 1)
  barrier width          W     = xB - xS                                 (eq 2)
  back-barrier depth     DB    = Z - beta * xB                           (eq 3)

----------------------------------------------------------------------------
Process fluxes
----------------------------------------------------------------------------
Shoreface flux (eq 4):
    QSF = K * (alpha_e - alpha)                        [m^3/m/yr]

Deficit volumes (eq 13-15):
    Vd_B = max(0, (We - W) * (H + DB))
    Vd_H = max(0, (He - H) * W)
    Vd   = Vd_B + Vd_H

Overwash partition (eq 16-18):
    QOW_B = QOW_max * Vd_B / max(Vd, Vd_max)
    QOW_H = QOW_max * Vd_H / max(Vd, Vd_max)
    QOW   = QOW_B + QOW_H

----------------------------------------------------------------------------
Coupled rate equations (eq 19-22)
----------------------------------------------------------------------------
    xT_dot = 4*QSF*(H+DT) / (DT*(2H+DT))  +  2*zdot/alpha            (eq 19)
    xS_dot = 2*QOW/(2H+DT)  -  4*QSF*(H+DT)/(2H+DT)**2               (eq 20)
    xB_dot = QOW_B / (H + DB)                                        (eq 21)
    H_dot  = QOW_H / W  -  zdot                                      (eq 22)

Sea level rises linearly:  Z(t) = DT + zdot * t   (Z(0) = DT, eq 29).

Initial condition (eq 29): static equilibrium
    alpha(0) = alpha_e ,  W(0) = We ,  Z(0) = DT
so that all rates are zero for zdot = 0.

Sediment exchange toe-to-shelf (eq 30):  qT = -xT_dot * hT,
with toe elevation relative to basement  hT = Z - DT - beta*xT (section 7.1).
"""

from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np


# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------
@dataclass
class Params:
    """Input parameters (Table 2 / Table 3).  Units: length m, time yr.

    Fluxes K and QOW_max are quoted in the paper as m^3/m/yr (== m^2/yr for a
    per-unit-width 2-D flux).
    """
    K: float = 10000.0          # shoreface response rate     [m^3/m/yr]
    Qow_max: float = 40.0       # max overwash flux           [m^3/m/yr]
    Vd_max: float = 300.0       # max deficit volume          [m^3/m]
    alpha_e: float = 0.02       # equilibrium shoreface slope [-]
    beta: float = 0.001         # back-barrier lagoon slope   [-]
    We: float = 300.0           # critical barrier width      [m]
    He: float = 2.0             # critical barrier height     [m]
    DT: float = 10.0            # shoreface toe depth         [m]
    zdot: float = 0.002         # SLR rate                    [m/yr]  (paper quotes mm/yr)


# ---------------------------------------------------------------------------
# Right-hand side of the ODE system
# ---------------------------------------------------------------------------
def _rhs(t, y, p: Params):
    """Return (dxT, dxS, dxB, dH) for state y = (xT, xS, xB, H).

    Z(t) = DT + zdot * t.  All equation numbers refer to the paper.
    """
    xT, xS, xB, H = y
    Z = p.DT + p.zdot * t

    # geometry
    W = xB - xS                          # eq 2
    sf = xS - xT
    # guard against degenerate geometry
    if sf <= 1e-9:
        alpha = np.inf
    else:
        alpha = p.DT / sf                # eq 1
    DB = Z - p.beta * xB                 # eq 3

    # shoreface flux (eq 4)
    QSF = p.K * (p.alpha_e - alpha)

    # deficit volumes (eq 13-15)
    Vd_B = max(0.0, (p.We - W) * (H + DB))
    Vd_H = max(0.0, (p.He - H) * W)
    Vd = Vd_B + Vd_H

    # overwash partition (eq 16-18)
    denom = max(Vd, p.Vd_max)
    if denom <= 0.0:
        QOW_B = QOW_H = 0.0
    else:
        QOW_B = p.Qow_max * Vd_B / denom
        QOW_H = p.Qow_max * Vd_H / denom
    QOW = QOW_B + QOW_H

    twoH_DT = 2.0 * H + p.DT

    # rate equations (eq 19-22)
    if np.isfinite(alpha) and alpha > 0:
        dxT = 4.0 * QSF * (H + p.DT) / (p.DT * twoH_DT) + 2.0 * p.zdot / alpha
    else:
        dxT = 4.0 * QSF * (H + p.DT) / (p.DT * twoH_DT)
    dxS = 2.0 * QOW / twoH_DT - 4.0 * QSF * (H + p.DT) / twoH_DT**2
    dxB = QOW_B / (H + DB) if (H + DB) != 0 else 0.0
    dH = QOW_H / W - p.zdot if W != 0 else -p.zdot

    return np.array([dxT, dxS, dxB, dH])


def _rhs_scalar(t, xT, xS, xB, H, p: Params):
    """Scalar version of ``_rhs`` returning a 4-tuple.

    Identical mathematics to ``_rhs`` (eq 19-22) but avoids per-step numpy
    array allocation so the fixed-step Euler integrator (called millions of
    times when building the regime diagrams) runs ~5x faster.
    """
    Z = p.DT + p.zdot * t

    W = xB - xS                          # eq 2
    sf = xS - xT
    alpha = (p.DT / sf) if sf > 1e-9 else float("inf")   # eq 1
    DB = Z - p.beta * xB                 # eq 3

    QSF = p.K * (p.alpha_e - alpha)      # eq 4

    Vd_B = (p.We - W) * (H + DB)
    if Vd_B < 0.0:
        Vd_B = 0.0
    Vd_H = (p.He - H) * W
    if Vd_H < 0.0:
        Vd_H = 0.0
    Vd = Vd_B + Vd_H

    denom = Vd if Vd > p.Vd_max else p.Vd_max
    if denom <= 0.0:
        QOW_B = QOW_H = 0.0
    else:
        QOW_B = p.Qow_max * Vd_B / denom
        QOW_H = p.Qow_max * Vd_H / denom

    twoH_DT = 2.0 * H + p.DT

    if alpha != float("inf") and alpha > 0.0:
        dxT = 4.0 * QSF * (H + p.DT) / (p.DT * twoH_DT) + 2.0 * p.zdot / alpha
    else:
        dxT = 4.0 * QSF * (H + p.DT) / (p.DT * twoH_DT)
    dxS = 2.0 * (QOW_B + QOW_H) / twoH_DT - 4.0 * QSF * (H + p.DT) / twoH_DT**2
    dxB = QOW_B / (H + DB) if (H + DB) != 0.0 else 0.0
    dH = QOW_H / W - p.zdot if W != 0.0 else -p.zdot
    return dxT, dxS, dxB, dH


def diagnostics(t, y, p: Params):
    """Compute all derived quantities along a trajectory.

    y has shape (4, N) = (xT, xS, xB, H).  Returns a dict of arrays.
    """
    t = np.asarray(t, float)
    xT, xS, xB, H = y
    Z = p.DT + p.zdot * t
    W = xB - xS
    sf = xS - xT
    alpha = np.where(sf > 0, p.DT / np.where(sf > 0, sf, np.nan), np.nan)
    DB = Z - p.beta * xB
    QSF = p.K * (p.alpha_e - alpha)

    Vd_B = np.maximum(0.0, (p.We - W) * (H + DB))
    Vd_H = np.maximum(0.0, (p.He - H) * W)
    Vd = Vd_B + Vd_H
    denom = np.maximum(Vd, p.Vd_max)
    with np.errstate(divide="ignore", invalid="ignore"):
        QOW_B = np.where(denom > 0, p.Qow_max * Vd_B / denom, 0.0)
        QOW_H = np.where(denom > 0, p.Qow_max * Vd_H / denom, 0.0)
    QOW = QOW_B + QOW_H

    # shoreline retreat rate via eq 20
    twoH_DT = 2.0 * H + p.DT
    xS_dot = 2.0 * QOW / twoH_DT - 4.0 * QSF * (H + p.DT) / twoH_DT**2
    xT_dot = 4.0 * QSF * (H + p.DT) / (p.DT * twoH_DT) + 2.0 * p.zdot / alpha

    # sediment exchange (eq 30): qT = -xT_dot * hT,  hT = Z - DT - beta*xT
    hT = Z - p.DT - p.beta * xT
    qT = -xT_dot * hT

    return dict(t=t, xT=xT, xS=xS, xB=xB, H=H, Z=Z, W=W, alpha=alpha,
                DB=DB, QSF=QSF, QOW=QOW, QOW_B=QOW_B, QOW_H=QOW_H,
                Vd=Vd, Vd_B=Vd_B, Vd_H=Vd_H, xS_dot=xS_dot, xT_dot=xT_dot,
                hT=hT, qT=qT)


# ---------------------------------------------------------------------------
# Dynamic-equilibrium analytic solution (section 4.1, eq 23-28)
# ---------------------------------------------------------------------------
def dynamic_equilibrium(p: Params):
    """Analytic dynamic-equilibrium values (eq 23-28).  Returns a dict.

    Valid (i.e. a true dynamic equilibrium exists) when the resulting Wde, Hde,
    alphade are physical (> 0 and below critical).
    """
    Wde = p.We - (p.zdot / p.beta) * p.Vd_max / p.Qow_max          # eq 23
    Hde = p.He - p.zdot * p.Vd_max / p.Qow_max                     # eq 24

    xi = 4.0 * p.beta * p.K / p.DT * (Hde + p.DT) / (2.0 * Hde + p.DT)   # eq 26
    disc = (xi * p.alpha_e - p.zdot) ** 2 + 8.0 * p.beta * xi * p.zdot
    alphade = (xi * p.alpha_e - p.zdot + np.sqrt(disc)) / (2.0 * xi)     # eq 25

    DB_de = p.DT * (1.0 - p.beta / alphade) + p.beta * Wde         # eq 28
    QOW_de = (p.zdot / p.beta) * (Hde + DB_de) + p.zdot * Wde      # eq 27
    QSF_de = p.K * (p.alpha_e - alphade)
    return dict(Wde=Wde, Hde=Hde, alphade=alphade, DB_de=DB_de,
                QOW_de=QOW_de, QSF_de=QSF_de, xi=xi)


# ---------------------------------------------------------------------------
# Time integration (explicit Euler, matching paper section 4.2)
# ---------------------------------------------------------------------------
def initial_state(p: Params):
    """Static-equilibrium initial geometry (eq 29).

    Place the toe at x = 0.  Then alpha = alpha_e gives xS = DT/alpha_e, and
    W = We gives xB = xS + We.  H = He.
    """
    xT0 = 0.0
    xS0 = p.DT / p.alpha_e
    xB0 = xS0 + p.We
    H0 = p.He
    return np.array([xT0, xS0, xB0, H0])


def run(p: Params, t_max: float = 1000.0, dt: float = 0.05,
        y0=None, stop_on_drowning: bool = True):
    """Integrate the system with a fixed-step explicit Euler scheme (eq 19-22).

    Returns (t, Y, diag) where Y has shape (4, N) and diag is the diagnostics
    dict.  Integration halts early if the barrier height H < 0 (height
    drowning) or the width W < 0 (width drowning) when stop_on_drowning.
    """
    if y0 is None:
        y0 = initial_state(p)
    n = int(round(t_max / dt))
    t = np.empty(n + 1)
    Y = np.empty((4, n + 1))
    t[0] = 0.0
    Y[:, 0] = y0
    xT, xS, xB, H = (float(y0[0]), float(y0[1]), float(y0[2]), float(y0[3]))
    Y0, Y1, Y2, Y3 = Y[0], Y[1], Y[2], Y[3]   # row views (scalar stores, no realloc)
    last = n
    for i in range(1, n + 1):
        ti = (i - 1) * dt
        dxT, dxS, dxB, dH = _rhs_scalar(ti, xT, xS, xB, H, p)
        xT += dt * dxT
        xS += dt * dxS
        xB += dt * dxB
        H += dt * dH
        t[i] = i * dt
        Y0[i] = xT; Y1[i] = xS; Y2[i] = xB; Y3[i] = H
        if stop_on_drowning and (H < 0.0 or (xB - xS) < 0.0):
            last = i
            break
    t = t[: last + 1]
    Y = Y[:, : last + 1]
    diag = diagnostics(t, Y, p)
    return t, Y, diag


# ---------------------------------------------------------------------------
# Mode classification for the regime diagram (section 6)
# ---------------------------------------------------------------------------
MODES = ["height_drowning", "width_drowning", "mixed",
         "dynamic_equilibrium", "periodic_retreat"]

# integer codes used in the regime maps (ordering matches paper legend
# lightness:  height(black)=0, width=1, mixed=2, dyn.eq=3, periodic(white)=4)
MODE_CODE = {m: i for i, m in enumerate(MODES)}


def _trajectory_HW(p: Params, t_max: float, dt: float):
    """Fast Euler integration returning only (t, H, W) arrays.

    Identical dynamics to ``run`` (eq 19-22) but skips storing xT/xS/xB and the
    full diagnostics call -- used by ``classify`` (millions of regime-grid
    cells) where only barrier height H and width W = xB - xS are needed.
    Halts on H < 0 (height drowning) or W < 0 (width drowning).
    """
    y0 = initial_state(p)
    xT, xS, xB, H = float(y0[0]), float(y0[1]), float(y0[2]), float(y0[3])
    n = int(round(t_max / dt))
    t = np.empty(n + 1)
    Ha = np.empty(n + 1)
    Wa = np.empty(n + 1)
    t[0] = 0.0
    Ha[0] = H
    Wa[0] = xB - xS
    last = n
    for i in range(1, n + 1):
        ti = (i - 1) * dt
        dxT, dxS, dxB, dH = _rhs_scalar(ti, xT, xS, xB, H, p)
        xT += dt * dxT
        xS += dt * dxS
        xB += dt * dxB
        H += dt * dH
        t[i] = i * dt
        Ha[i] = H
        W = xB - xS
        Wa[i] = W
        if H < 0.0 or W < 0.0:
            last = i
            break
    return t[: last + 1], Ha[: last + 1], Wa[: last + 1]


def classify(p: Params, t_max: float = 1000.0, dt: float = 0.05):
    """Classify which of the five behaviors a run falls into.

    Follows the paper's heuristic (section 6):
      * height drowning  : H < 0 reached first
      * width drowning   : W < 0 reached first
      * dynamic eq.      : W, H, alpha settle to their analytic dynamic-eq values
      * periodic retreat : sustained width oscillations  (mean amplitude > 1 m
                           and the amplitude is roughly maintained -- the
                           instantaneous amplitude stays within 80% of the mean)
      * mixed            : everything else (period or drowning time exceeds the
                           1000-yr running window)
    """
    t, H, W = _trajectory_HW(p, t_max=t_max, dt=dt)

    # drowning: which threshold was hit at the end of an early-terminated run
    if t[-1] < t_max - dt:           # run stopped early -> a drowning occurred
        if H[-1] < 0.0:
            return "height_drowning"
        if W[-1] < 0.0:
            return "width_drowning"

    # ----- analyse the width series -----
    de = dynamic_equilibrium(p)
    Wde, Hde, alphade = de["Wde"], de["Hde"], de["alphade"]
    physical_de = (Wde > 0) and (Hde > 0) and (alphade > 0)
    half = len(t) // 2
    Wlate = W[half:]

    # Sustained late-time oscillation amplitude (peak-to-peak of the second
    # half of the record, after the static-IC start-up overshoot has decayed).
    pp_late = float(np.nanmax(Wlate) - np.nanmin(Wlate)) if Wlate.size else 0.0

    # Dynamic equilibrium (section 5.1, Figures 5a/6, P2 in Figure 10):
    # the barrier settles to the analytic dynamic-equilibrium width/height and
    # any residual oscillation is small (a few percent of Wde).  The paper
    # places P2 = (K=10000, Qow,max=40) in this region even though it shows a
    # tiny residual wobble in Figure 10b, so the criterion is "small amplitude
    # about Wde", not "perfectly constant".
    if physical_de:
        amp_thresh = max(15.0, 0.06 * Wde)          # small relative to Wde
        w_ok = abs(np.nanmean(Wlate) - Wde) < max(8.0, 0.06 * Wde)
        h_ok = abs(np.nanmean(H[half:]) - Hde) < max(0.10, 0.06 * Hde)
        if w_ok and h_ok and pp_late < amp_thresh:
            return "dynamic_equilibrium"

    # Periodic retreat (section 5.3, Figures 5d/9): sustained, large-amplitude
    # width oscillations that are roughly maintained over the record.
    is_periodic, mean_amp = _oscillation_amplitude(t, W)
    if is_periodic and mean_amp > 1.0 and pp_late >= 15.0:
        return "periodic_retreat"

    # Mixed (section 6 catch-all): drowning time or oscillation period exceeds
    # the running window, or behaviour does not cleanly fit the above.
    return "mixed"


def _oscillation_amplitude(t, w, min_swing=2.0):
    """Return (is_periodic, mean_amplitude) for a width series w(t).

    The amplitude of each half-cycle is |local max - adjacent local min|.  We
    call the series periodic when (paper criteria, section 6):
      (1) the mean half-cycle amplitude exceeds 1 m, and
      (2) every half-cycle amplitude stays within 80% of the mean amplitude
          (i.e. the oscillation amplitude is roughly maintained).

    Long-period orbits only show 1-2 cycles in the 1000-yr window, so we accept
    runs with at least two interior turning points (one full down-up swing) as
    long as those swings are of comparable size.  Tiny ripples (< min_swing m)
    are ignored as numerical noise / settling.
    """
    w = np.asarray(w, float)
    if w.size < 10:
        return False, 0.0
    # interior local extrema (slope sign changes)
    dw = np.diff(w)
    sign = np.sign(dw)
    sign[sign == 0] = 1.0
    turn = np.where(np.diff(sign) != 0)[0] + 1
    if turn.size < 2:
        return False, 0.0
    ext = w[turn]
    amps = np.abs(np.diff(ext))                 # half-cycle amplitudes
    # drop the leading start-up overshoot (first half-cycle from the static IC)
    if amps.size >= 3:
        amps = amps[1:]
    amps = amps[amps > min_swing]               # ignore noise-level wiggles
    if amps.size < 2:
        return False, 0.0
    mean_amp = float(np.mean(amps))
    if mean_amp <= 0:
        return False, 0.0
    within = np.all(np.abs(amps - mean_amp) <= 0.8 * mean_amp)
    return bool(within), mean_amp


def regime_map(K_vals, Q_vals, base: Params, t_max: float = 1000.0,
               dt: float = 0.05):
    """Compute a regime diagram over a grid of (Qow_max, K).

    Returns an integer array M of shape (len(K_vals), len(Q_vals)) with values
    from MODE_CODE, suitable for imshow with origin='lower'.
    """
    import dataclasses
    M = np.empty((len(K_vals), len(Q_vals)), dtype=int)
    for i, K in enumerate(K_vals):
        for j, Q in enumerate(Q_vals):
            p = dataclasses.replace(base, K=float(K), Qow_max=float(Q))
            mode = classify(p, t_max=t_max, dt=dt)
            M[i, j] = MODE_CODE[mode]
    return M


# ---------------------------------------------------------------------------
# Section 7 diagnostics:  barrier-shelf sediment exchange and drowning time
# ---------------------------------------------------------------------------
def avg_sediment_exchange(p: Params, t_max: float = 1000.0, dt: float = 0.05):
    """Time-averaged barrier-shelf sediment exchange flux  q_bar_T  (Figure 14).

    The paper (section 7.1, eq 30) defines the exchange flux qT = -xT_dot * hT,
    with toe elevation hT = Z - DT - beta*xT.  qT < 0 means the barrier exports
    sediment to the shelf (net loss).  Figure 14 plots the run-average of qT as
    the barrier migrates landward, as a function of Qow_max for different SLR
    rates (a) and back-barrier slopes (b).

    Returns the mean of qT over the trajectory (run terminates on drowning).
    """
    t, Y, d = run(p, t_max=t_max, dt=dt, stop_on_drowning=True)
    return float(np.nanmean(d["qT"]))


def drowning_time(p: Params, t_max: float = 2000.0, dt: float = 0.05):
    """Time at which the barrier drowns (Figure 15), or NaN if it never drowns.

    Drowning is H < 0 (height drowning) or W < 0 (width drowning), whichever
    occurs first -- the same termination used by ``run``.  Returns NaN when the
    integration reaches t_max without drowning (dynamic-equilibrium or periodic
    behaviour).
    """
    t, Y, d = run(p, t_max=t_max, dt=dt, stop_on_drowning=True)
    if t[-1] < t_max - dt:
        return float(t[-1])
    return float("nan")


if __name__ == "__main__":
    # quick smoke test: the dynamic-equilibrium case (Fig 5a / 6)
    p = Params(K=10000, Qow_max=40, Vd_max=300, alpha_e=0.02, beta=0.001,
               We=300, He=2, DT=10, zdot=0.002)
    de = dynamic_equilibrium(p)
    print("dynamic equilibrium:", {k: round(v, 4) for k, v in de.items()})
    print("classify ->", classify(p))
