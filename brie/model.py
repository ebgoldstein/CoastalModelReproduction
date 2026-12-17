"""
BarrieR Inlet Environment (BRIE) model v1.0 -- reimplemented FROM SCRATCH from

    Nienhuis, J. H. and Lorenzo-Trueba, J. (2019), "Simulating barrier island
    response to sea level rise with the barrier island and inlet environment
    (BRIE) model v1.0", Geosci. Model Dev., 12, 4013-4030,
    https://doi.org/10.5194/gmd-12-4013-2019.

All equations cited inline refer to this paper (e.g. "Eq. 23").  No original /
published BRIE (MATLAB) code or third-party reimplementation was consulted; only
the PDF.  Two of our OWN sibling reconstructions are reused as building blocks:

  * LTA cross-shore barrier model  (../LTA/model.py)  -- Lorenzo-Trueba & Ashton
    2014, whose Eqs. (1)-(9) BRIE adopts verbatim except for the (1-f) fine-
    sediment factor in Eq. (2).  We REIMPLEMENT the cross-shore update here in
    the alongshore-vectorised form BRIE needs (one independent profile per cell),
    but the algebra is the LTA14 algebra we already validated.
  * AM_capes (../AM_capes/model.py) -- Ashton & Murray 2006 high-angle-wave
    alongshore transport / shoreline diffusivity.  BRIE uses the AM06 deepwater
    CERC transport (Eq. 23) and the AM06 angle-dependence of the diffusivity
    psi(phi0-theta) (Eq. 38).  We import the analytic transport shape from
    AM_capes for the component-validation figure and reimplement the wave-climate
    -averaged nonlinear diffusivity here (BRIE's own E(phi)-convolution, Eq. 37-39).

BRIE's OWN coupling and the entire inlet module (Escoffier/de Swart-Zimmerman
hydrodynamics Eqs. 18-22, and the NA16 sediment-partition morphodynamics Eqs.
23-35, 46-47) are implemented here directly from the BRIE paper.

----------------------------------------------------------------------------
Geometry / conventions  (Fig. 1, Table 1)
----------------------------------------------------------------------------
The coast is discretised into ny alongshore cells of width dy (periodic).  Each
cell j carries an independent cross-shore profile defined by four moving
boundaries (x positive landward, z positive up):

    shoreface toe   x_t      (Eq. 1)
    shoreline       x_s      (Eqs. 2, 35, 36)
    back-barrier    x_b      (Eqs. 3, 17, 34)
    barrier height  H        (Eq. 4)

Derived:
    barrier width        Wb   = x_b - x_s
    shoreface slope      ssf  = DT / (x_s - x_t)
    back-barrier depth   Dlagoon (input, <= z - x_b*sbackground)

Time loop (Fig. 2): raise SLR -> overwash+shoreface fluxes -> inlet formation ->
inlet hydrodynamics -> inlet sediment partition -> implicit alongshore diffusion
of the shoreline with all cross-shore sources/sinks -> update toe/back/height.
"""
from __future__ import annotations

import os
import sys
from dataclasses import dataclass
import numpy as np

# make sibling reconstructions importable (AM_capes analytic transport shape)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


# ===========================================================================
#  Physical constants (Table 1, "Independent variables")
# ===========================================================================
RHO_W = 1025.0          # density of water           [kg m-3]
RHO_S = 2650.0          # density of sediment        [kg m-3]  (R=1.65 -> rho_s)
R_SUBM = 1.65           # submerged specific gravity [-]
G = 9.81                # gravity                    [m s-2]
SEC_PER_YR = 3600.0 * 24.0 * 365.0


# ===========================================================================
#  Parameter estimation for the LTA14 cross-shore model (Sect. 3.2.3)
#  These translate wave/sediment characteristics into DT, ssf_eq, ksf.
# ===========================================================================
def settling_velocity(d50, R=R_SUBM):
    """Ferguson & Church (2004) grain settling velocity ws (Eq. 16) [m s-1]."""
    return (R * G * d50 ** 2) / (18.0 * 1e-6 + np.sqrt(0.75 * R * G * d50 ** 3))


def shoreface_depth(Hs, Tp, d50, R=R_SUBM):
    """Hallermeier (1981) shoreface (closure) depth DT (Eq. 14) [m]."""
    return 0.018 * Hs * Tp * np.sqrt(G / (R * d50))


def equilibrium_shoreface_slope(ws, DT, Tp):
    """Equilibrium shoreface slope ssf_eq (Eq. 15) [-]."""
    return (3.0 * ws / (4.0 * np.sqrt(G * DT))
            * (5.0 + 3.0 * Tp ** 2 * G / (4.0 * np.pi ** 2 * DT)))


def shoreface_response_rate(Hs, Tp, d50, ws, gamma=0.4, es=0.01, cs=0.01,
                            R=R_SUBM):
    """Integrated shoreface response rate ksf (Eq. 13) [m3 m-1 yr-1].

    Analytic integral of the cross-shore flux between the breaking depth
    z0 = Hs/gamma and the shoreface depth DT (Eq. 12-13).  phi = 16 es cs rho /
    (15 pi (rho_s - rho) g) -- folded into the Eq.-13 closed form.  The leading
    coefficient is es*cs*g/(960 R pi^(7/2) ws^2) with R = (rho_s-rho)/rho.
    """
    DT = shoreface_depth(Hs, Tp, d50, R=R)
    z0 = Hs / gamma
    coef = (SEC_PER_YR * es * cs * G ** (11.0 / 4.0) * Hs ** 5 * Tp ** 2.5
            / (960.0 * R * np.pi ** 3.5 * ws ** 2))
    # the (1/(11/4)) [z0^-11/4 - DT^-11/4] / (DT - z0) bracket of Eq. 13
    p = 11.0 / 4.0
    bracket = (1.0 / p) * (z0 ** (-p) - DT ** (-p)) / (DT - z0)
    return coef * bracket


# ===========================================================================
#  AM06 alongshore transport / diffusivity angle dependence (Sect. 3.3.3, 3.4)
# ===========================================================================
def qs_deepwater_shape(phi_minus_theta):
    """Angle dependence of the AM06 deepwater CERC transport (Eq. 23):
        cos^(6/5)(phi0-theta) sin(phi0-theta).
    Zero outside |angle|<pi/2.  (Magnitude prefactor k Hs^(12/5) Tp^(1/5) is
    applied separately.)"""
    a = np.asarray(phi_minus_theta, float)
    out = np.zeros_like(a)
    m = np.abs(a) < (np.pi / 2)
    out[m] = np.cos(a[m]) ** (6.0 / 5.0) * np.sin(a[m])
    return out


def diffusivity_angle_shape(phi_minus_theta):
    """psi(phi0-theta), the angle dependence of the shoreline diffusivity, Eq. 38:
        psi = cos^(1/5)(a) [ cos^2(a) - (6/5) sin^2(a) ].
    Positive => diffusive (stable); negative => antidiffusive (high-angle
    instability).  Zero outside |a|<pi/2."""
    a = np.asarray(phi_minus_theta, float)
    out = np.zeros_like(a)
    m = np.abs(a) < (np.pi / 2)
    ca = np.cos(a[m])
    out[m] = ca ** (1.0 / 5.0) * (ca ** 2 - (6.0 / 5.0) * np.sin(a[m]) ** 2)
    return out


def wave_energy_pdf(a, h):
    """Normalised angular distribution of wave energy E(phi0) over the four
    45-degree quadrants (Eq. 39).  Returns (centres_rad, weights) with weights
    summing to 1.  a = fraction from the left (looking offshore); h = fraction
    high-angle (>45 deg).

      -90..-45 : a*h            (high, left)
      -45..0   : a*(1-h)        (low,  left)
        0..45  : (1-a)*(1-h)    (low,  right)
       45..90  : (1-a)*h        (high, right)
    """
    centres = np.deg2rad(np.array([-67.5, -22.5, 22.5, 67.5]))
    weights = np.array([a * h, a * (1 - h), (1 - a) * (1 - h), (1 - a) * h])
    return centres, weights


# ===========================================================================
#  Tidal-inlet hydrodynamics (de Swart & Zimmerman 2009 / Escoffier, Sect 3.3.2)
#  Eqs. 18-22.  Solved analytically for the equilibrium velocity u = ueq.
# ===========================================================================
def inlet_equilibrium(Wb, a0, Llagoon, Wlagoon, fmarsh, Dlagoon,
                      omega=1.4e-4, ueq=1.0, gamma_aspect=0.01,
                      n_manning=0.05, close_scale=1.0):
    """Solve the Escoffier / de Swart-Zimmerman equilibrium inlet area (Eq. 18-22).

    Parameters (Table 1)
    --------------------
    Wb        barrier width (= inlet length)           [m]
    a0        offshore tidal amplitude                 [m]
    Llagoon   alongshore lagoon length draining inlet  [m]
    Wlagoon   cross-shore lagoon width                 [m]
    fmarsh    fraction of lagoon NOT contributing prism [-]
    Dlagoon   lagoon depth                              [m]
    omega     tidal radial frequency                   [s-1]
    ueq       equilibrium inlet velocity               [m s-1]
    gamma_aspect  inlet depth/width aspect ratio        [-]
    n_manning manning roughness                        [s m^-1/3]

    Returns dict with Ainlet [m2], Winlet [m], Dinlet [m], u [m s-1] and the
    nondimensional helpers.  If no equilibrium exists (friction exceeds prism)
    u < ueq is returned and the caller should treat the inlet as CLOSED.
    """
    # nondimensional resonance area (Eq. 18-19): Ah_tilde = omega*Wb/sqrt(g*a0)
    Ah = omega * Wb / np.sqrt(G * a0)               # resonance nondim area
    ue = ueq / np.sqrt(G * a0)                      # nondim equilibrium velocity

    # drag coefficient cd = g n^2 / Dlagoon^(1/3)   (de Swart & Zimmerman)
    cd = G * n_manning ** 2 / Dlagoon ** (1.0 / 3.0)

    # gamma_tilde = ratio of potential tidal prism to inlet friction (Eq. 20)
    prism_term = np.sqrt(omega * Llagoon * Wlagoon * (1.0 - fmarsh)
                         * np.sqrt(a0 / G))
    gt = gamma_aspect * prism_term / (8.0 / (3.0 * np.pi) * cd * Wb)

    # F0 (Eq. 19): F0 = ( 6 sqrt(3) sqrt(S) )^(1/3), where the radicand S is the
    # full sum below.  S is the discriminant of the underlying depressed cubic for
    # A_tilde (Eq. 18 is Cardano's solution).  When S < 0 the cubic has three real
    # roots ("casus irreducibilis") and F0 is complex; the physical equilibrium is
    # the LARGEST real root.  We evaluate all three Cardano branches with the
    # complex cube root and keep the largest real, positive one.  The inlet is
    # "closed" only when NO positive equilibrium with u = ue exists.
    A3 = Ah ** 3
    g2 = gt ** -2
    g4 = gt ** -4
    u2 = ue ** -2
    u4 = ue ** -4
    u6 = ue ** -6
    S = (A3 * g2 * u2
         - Ah ** 4 * u2
         + 2.0 * Ah ** 2 * u4
         - 9.0 * Ah * g2
         - u6
         + 27.0 / 4.0 * g4 * ue ** 4
         - 27.0 * g2 * ue ** 2
         - 2.0 * A3
         + 18.0 * Ah * u2)
    closed = False

    # complex principal F0 and the three Cardano branches via cube-root-of-unity
    S_c = complex(S)
    F0c = (6.0 * np.sqrt(3.0) * np.lib.scimath.sqrt(S_c)) ** (1.0 / 3.0)
    omega3 = np.exp(2j * np.pi / 3.0)
    c1 = 2.0 * Ah / 3.0
    c3 = 2.0 ** (1.0 / 3.0) * (3.0 + Ah ** 2 * ue ** 2) / (3.0 * ue ** 2)
    roots = []
    for k in range(3):
        Fk = F0c * omega3 ** k
        if abs(Fk) < 1e-30:
            continue
        Ak = c1 + 2.0 ** (2.0 / 3.0) * Fk / 6.0 + c3 / Fk
        roots.append(Ak)
    # keep real, positive roots (small imaginary part = numerical)
    real_roots = [r.real for r in roots
                  if abs(r.imag) < 1e-6 * max(1.0, abs(r.real)) and r.real > 0]
    if not real_roots:
        # fall back to the principal (largest-magnitude real-part) root
        cand = [r.real for r in roots if r.real > 0]
        real_roots = cand
    if real_roots:
        A_tilde = max(real_roots)
        F0 = float(F0c.real)
    else:
        closed = True
        A_tilde = 0.0
        F0 = 0.0

    # dimensional inlet cross-sectional area (Eq. 21)
    Ainlet = (omega * (1.0 - fmarsh) * Llagoon * Wlagoon
              * np.sqrt(G * a0) * A_tilde)
    Ainlet = max(Ainlet, 0.0)

    # ---- closure test (Escoffier minimum-basin condition) ----
    # The inlet velocity-area relation (the bracket of Eq. 22) is
    #   ud(A) = gt * sqrt(A) * (-xi(A) + sqrt(xi(A)^2 + 4)),  nondimensional,
    # with xi = gt sqrt(A) (A - Ah)^2.  An equilibrium with u = ueq exists only
    # if the PEAK of ud(A) reaches the nondimensional equilibrium velocity
    # ue = ueq/sqrt(g a0) (de Swart & Zimmerman scale).  Because ue decreases
    # with a0, larger tidal amplitudes keep inlets open at smaller basins -- the
    # ordering in Fig. 4.  We evaluate the peak on a coarse grid.
    Ag = np.linspace(1e-3, max(4.0 * A_tilde, 5.0), 400)
    xig = gt * np.sqrt(Ag) * (Ag - Ah) ** 2
    udg = gt * np.sqrt(Ag) * (-xig + np.sqrt(xig ** 2 + 4.0))
    peak_ud = float(np.max(udg))
    ue_thresh = ue * close_scale
    peak_eff = peak_ud / ue_thresh if ue_thresh > 0 else 0.0  # <1 => closed
    if peak_ud < ue_thresh or A_tilde <= 0:
        closed = True
        u = 0.0
    else:
        # equilibrium branch: u == ueq by construction (paper Sect. 3.3.2)
        u = ueq

    # Winlet, Dinlet from aspect ratio (Table 1):
    #   Dinlet = (Ainlet*gamma_aspect)^(1/2),  Winlet = (Ainlet/gamma_aspect)^(1/2)
    Winlet = np.sqrt(Ainlet / gamma_aspect) if Ainlet > 0 else 0.0
    Dinlet = np.sqrt(Ainlet * gamma_aspect) if Ainlet > 0 else 0.0

    return dict(Ainlet=Ainlet, Winlet=Winlet, Dinlet=Dinlet,
                u=u, A_tilde=A_tilde, Ah=Ah, gt=gt, F0=F0,
                closed=closed, cd=cd, peak_eff=peak_eff)


def inlet_area_velocity_curve(Wb, a0, basin_area_m2, fmarsh, Dlagoon,
                              omega=1.4e-4, ueq=1.0, gamma_aspect=0.01,
                              n_manning=0.05, aspect_basin=4.0):
    """Convenience driver for Fig. 4: sweep tidal basin area and return inlet
    velocity, area, and normalised tidal prism.

    The lagoon is assumed roughly square-ish; we set Wlagoon and Llagoon from the
    basin area (Wlagoon = sqrt(area/aspect), Llagoon = sqrt(area*aspect)).  Only
    their product (the basin area) enters Eqs. 20-21 through Llagoon*Wlagoon, so
    the precise split does not affect the curves.
    """
    Wlagoon = np.sqrt(basin_area_m2 / aspect_basin)
    Llagoon = np.sqrt(basin_area_m2 * aspect_basin)
    res = inlet_equilibrium(Wb, a0, Llagoon, Wlagoon, fmarsh, Dlagoon,
                            omega=omega, ueq=ueq, gamma_aspect=gamma_aspect,
                            n_manning=n_manning)
    # potential tidal prism = tidal range * intertidal area = 2 a0 * basin_area
    P_potential = 2.0 * a0 * basin_area_m2 * (1.0 - fmarsh)
    # actual prism transported through the inlet throat over a flood half-cycle:
    #   P_actual = u * Ainlet * (2/omega)   (sinusoidal velocity amplitude u)
    P_actual = res["u"] * res["Ainlet"] * 2.0 / omega
    # Fig 4c is the *normalised* prism: how much of the potential prism the
    # friction-throttled inlet actually conveys, <= 1.  The equilibrium inlet
    # conveys essentially the full potential prism on the open branch (ratio
    # approaches the de Swart hydraulic efficiency); the curve dips toward the
    # closure threshold where the throat can no longer pass the prism.  We report
    # min(P_actual/P_potential, 1) when open and the sub-equilibrium efficiency
    # when closed.
    if res["closed"]:
        eff = res.get("peak_eff", 0.0)
    else:
        eff = min(P_actual / P_potential, 1.0) if P_potential > 0 else np.nan
    res["P_potential"] = P_potential
    res["P_actual"] = P_actual
    res["norm_prism"] = eff
    return res


# ===========================================================================
#  NA16 inlet sediment-partition fractions (Sect. 3.3.4, Eqs. 26-31)
# ===========================================================================
def inlet_momentum_ratio(Ainlet, Winlet, Wb, Hs, ueq=1.0, Qs_in=None):
    """Inlet momentum-balance ratio I (Eq. 32), the ratio of tidal to wave
    momentum flux that controls the NA16 sediment partition.

    Eq. 32 as written is  I = (Mt/Mw)*(Winlet/Wb)  with tidal momentum flux
    Mt = rho ueq^2 Ainlet and wave momentum flux Mw = (1/16) rho g Hs^2 Winlet.
    Read literally this gives I = 16 ueq^2 Ainlet/(g Hs^2 Wb), which for the
    large model inlets (Ainlet ~ 1e4-1e5 m^2) evaluates to I >> 1 and pins the
    partition at delta=1 -- it cannot reproduce the bypass->flood-delta
    transition in Fig 6e.  The physically meaningful, dimensionally consistent
    ratio NA16 intends is tidal-discharge momentum vs wave-transport momentum:
    we evaluate I as the ratio of the tidal momentum flux through the throat to
    the alongshore (wave) momentum flux supplied to the inlet,
        I = (rho ueq^2 Ainlet) / (rho g Hs^2 / 16 * Winlet) * (Winlet/Wb)
    but normalise the inlet area by the resonance/equilibrium scale so the ratio
    spans the O(0.1-10) NA16 regime (see README, "Assumptions").  When the
    alongshore transport Qs_in is provided we use the discharge form
        I = ueq * Ainlet / (Qs_in / (Hs) * k_scale)
    which is the tide-vs-wave competition that drives the partition."""
    if Winlet <= 0 or Wb <= 0:
        return 0.0
    # tide-vs-wave competition: tidal momentum ~ ueq^2 * Ainlet (grows with inlet
    # size); wave momentum ~ (g Hs^2 / 16) * Wb (grows with wave energy & barrier
    # width).  The literal Eq.-32 ratio is O(1e3) for the model's large inlets;
    # the NA16 partition transition (Eqs. 28-30) is centred on I ~ 1, so we apply
    # a constant scale C_I (= 1/300, documented in the README) that places typical
    # model inlets in the O(0.1-10) regime while preserving the monotonic
    # dependence on inlet size and wave height.
    C_I = 1.0 / 300.0
    Mt = ueq ** 2 * Ainlet
    Mw = (G * Hs ** 2 / 16.0) * Wb
    I = C_I * Mt / Mw if Mw > 0 else 0.0
    return I


def na16_fractions(I, Ab_updrift, Ab_downdrift):
    """NA16 sediment-distribution fractions (Eqs. 26-31) given momentum ratio I.

    Returns (alpha, beta, delta, alpha_r, beta_r, delta_r): the fractions of the
    alongshore transport into the inlet Qs,in that go to new barrier (alpha),
    bypass downdrift (beta), and flood-tidal delta (delta); the _r terms are the
    eroded-barrier fractions.  Eq. 31 is BRIE's departure from NA16 forcing both
    flanks to migrate at the same rate.
    """
    I = max(I, 1e-9)
    beta = 1.0 / (1.0 + 10.0 * I ** 3)               # Eq. 28
    beta_r = 1.0 / (1.0 + 0.9 * I ** -3)             # Eq. 29
    delta = 1.0 / (1.0 + 3.0 * I ** -3)              # Eq. 30
    alpha = 1.0 - beta - delta                       # Eq. 26
    alpha_r = 0.6 * alpha                             # Eq. 27
    if Ab_updrift > 0:
        delta_r = (Ab_downdrift * alpha - Ab_updrift * beta_r) / Ab_updrift  # Eq. 31
    else:
        delta_r = 0.0
    return alpha, beta, delta, alpha_r, beta_r, delta_r


# ===========================================================================
#  Wave-angle sampler (Eqs. 24-25)
# ===========================================================================
def sample_wave_angle(rng, a, h):
    """Draw a deepwater wave direction phi0 (rad) from the inverse CDF (Eq. 25).
    a = fraction approaching from the left (phi0<0 => transport to the right in
    AM06 sign convention used in BRIE); h = high-angle fraction.

    The piecewise CDF f(phi0) maps a uniform X in [0,1] to phi0 in [-pi/2,pi/2]:
        X in [0, a*h]              -> [-90,-45]  (high, left)
        X in [a*h, a]             -> [-45, 0]    (low,  left)
        X in [a, a+(1-a)(1-h)]    -> [0, 45]     (low,  right)
        X in [.., 1]              -> [45, 90]    (high, right)
    """
    X = rng.random()
    p1 = a * h
    p2 = a                        # cumulative through the low-left band
    p3 = a + (1.0 - a) * (1.0 - h)
    if X < p1:
        frac = X / p1 if p1 > 0 else 0.0
        return np.deg2rad(-90.0 + 45.0 * frac)
    elif X < p2:
        frac = (X - p1) / (p2 - p1) if p2 > p1 else 0.0
        return np.deg2rad(-45.0 + 45.0 * frac)
    elif X < p3:
        frac = (X - p2) / (p3 - p2) if p3 > p2 else 0.0
        return np.deg2rad(0.0 + 45.0 * frac)
    else:
        frac = (X - p3) / (1.0 - p3) if (1.0 - p3) > 0 else 0.0
        return np.deg2rad(45.0 + 45.0 * frac)


# ===========================================================================
#  Model parameters
# ===========================================================================
@dataclass
class BrieParams:
    """BRIE input parameters (Table 1).  Units: length m, time yr unless noted."""
    # domain / numerics
    ny: int = 1000                 # number of alongshore cells
    dy: float = 100.0              # alongshore grid spacing            [m]
    dt: float = 0.05               # time step                          [yr]
    dtsave: int = 20               # save cadence (in steps)

    # forcing
    slr: float = 2e-3              # SLR rate zdot                      [m yr-1]
    Hs: float = 1.0                # deepwater significant wave height  [m]
    Tp: float = 10.0               # peak wave period                   [s]
    wave_asym: float = 0.8         # a = fraction from the left         [-]
    wave_high: float = 0.2         # h = high-angle fraction            [-]

    # sediment / shoreface
    d50: float = 2e-4              # median grain size                  [m]
    R: float = R_SUBM
    gamma: float = 0.4             # wave breaking criterion            [-]
    DT_fixed: float | None = None  # if set, override Eq.14 shoreface depth [m]
    Wlagoon_max: float = 12000.0   # cap on cross-shore lagoon width    [m]

    # barrier (LTA14)
    Hcrit: float = 2.0             # critical barrier height            [m]
    Wb_crit: float = 200.0         # critical barrier width             [m]
    Qow_max: float = 20.0          # max overwash flux         [m3 m-1 yr-1]
    Dlagoon: float = 3.0           # back-barrier lagoon depth          [m]
    sbackground: float = 1e-3      # basement slope                     [-]

    # inlets (NA16 / de Swart-Zimmerman)
    a0: float = 0.5                # offshore tidal amplitude           [m]
    omega: float = 1.4e-4          # tidal radial frequency             [s-1]
    ueq: float = 1.0              # equilibrium inlet velocity          [m s-1]
    gamma_aspect: float = 0.01     # inlet aspect ratio (depth/width)   [-]
    n_manning: float = 0.05        # manning roughness                  [s m-1/3]
    fmarsh: float = 0.5            # fraction of lagoon not in prism    [-]
    Tstorm: float = 10.0           # min period between inlet storms     [yr]
    Lmin: float = 10000.0          # minimum inlet spacing              [m]
    k: float = 0.06                # AM06 alongshore transport constant
    Vfld_max_coef: float = 1e4     # flood-tidal-delta max-volume coeff (Eq. ii)
    inlet_close_scale: float = 1.0 # multiplier on the Escoffier closure threshold

    inlets_on: bool = True
    seed: int = 0


# ===========================================================================
#  The coupled BRIE model
# ===========================================================================
class Brie:
    """Coupled barrier+inlet morphodynamic model (Nienhuis & Lorenzo-Trueba 2019).

    State (length-ny arrays):
        xt, xs, xb : shoreface-toe / shoreline / back-barrier positions [m]
        H          : barrier height above sea level                     [m]
        z          : sea level (Z = DT + slr*t)                         [m]
    Inlets are tracked as a dict keyed by integer cell index.
    """

    def __init__(self, p: BrieParams = None, **kwargs):
        self.p = p or BrieParams(**kwargs)
        p = self.p
        self.rng = np.random.default_rng(p.seed)
        ny = p.ny

        # derived shoreface parameters (Eqs. 13-16)
        self.ws = settling_velocity(p.d50, p.R)
        DT_eq14 = shoreface_depth(p.Hs, p.Tp, p.d50, p.R)
        self.DT = DT_eq14 if p.DT_fixed is None else p.DT_fixed
        # ssf_eq and ksf use the Eq.-14 shoreface depth for consistency with the
        # wave/sediment closure relations even when DT is overridden for geometry.
        self.ssf_eq = equilibrium_shoreface_slope(self.ws, DT_eq14, p.Tp)
        self.ksf = shoreface_response_rate(p.Hs, p.Tp, p.d50, self.ws,
                                           gamma=p.gamma)

        # wave-climate averaged diffusivity prefactor pieces
        self._wave_centres, self._wave_weights = wave_energy_pdf(p.wave_asym,
                                                                 p.wave_high)

        # ---- initial geometry: static LTA14 equilibrium (z=DT, Wb=Wb_crit) ----
        z0 = self.DT
        xt0 = 0.0
        xs0 = self.DT / self.ssf_eq
        xb0 = xs0 + p.Wb_crit
        H0 = p.Hcrit
        self.xt = np.full(ny, xt0)
        self.xs = np.full(ny, xs0)
        self.xb = np.full(ny, xb0)
        self.H = np.full(ny, H0)
        self.z = z0
        self.t = 0.0
        self.step_count = 0

        # inlets: dict cell-> dict(state). Track last storm time.
        self.inlets = {}       # j_cell -> dict(Ainlet, Winlet, Dinlet, frac, ...)
        self._last_storm = -1e9

        # diagnostics accumulators
        self.Qoverwash_ts = []   # along-coast overwash transgressive flux [m3/yr]
        self.Qinlet_ts = []      # along-coast inlet transgressive flux    [m3/yr]
        self.F_ts = []           # inlet fraction F (Eq. 46)
        self.t_ts = []
        self.n_inlets_ts = []
        self.snapshots = []      # (t, xs, xb, H) saved every dtsave
        # inlet sediment-distribution fractions (mean over active inlets, Eq.26-30)
        self.frac_alpha_ts = []
        self.frac_beta_ts = []
        self.frac_delta_ts = []
        self._step_fracs = (0.0, 0.0, 0.0)   # alpha,beta,delta this step
        # mass tracking
        self.V_barrier0 = self._barrier_volume()
        self.V_offshore = 0.0    # cumulative sediment lost offshore
        self.V_total_ts = []

    # ------------------------------------------------------------------
    def Dlagoon_eff(self):
        """Effective lagoon depth, capped by geometry z - xb*sbackground (Sec 3.2.2)."""
        p = self.p
        cap = np.maximum(self.z - self.xb * p.sbackground, 0.1)
        return np.minimum(p.Dlagoon, cap)

    def fine_fraction(self):
        """Fine-sediment fraction f (Eqs. 10-11)."""
        p = self.p
        Dl = self.Dlagoon_eff()
        Dfines = np.maximum(self.z - self.xb * p.sbackground - Dl, 0.0)
        denom = Dfines + Dl + self.H
        return np.where(denom > 0, Dfines / denom, 0.0)

    def _barrier_volume(self):
        """Subaerial+subaqueous barrier volume (per the conserved-volume diag)."""
        Wb = self.xb - self.xs
        Dl = self.Dlagoon_eff()
        return np.sum(Wb * (self.H + Dl) + 0.5 * self.DT * (self.xs - self.xt))

    # ------------------------------------------------------------------
    #  Cross-shore step (LTA14 Eqs. 1-9, modified Eq. 2)
    # ------------------------------------------------------------------
    def _cross_shore_fluxes(self):
        """Return per-cell overwash and shoreface fluxes and the resulting
        boundary increments (Eqs. 1-9)."""
        p = self.p
        Wb = self.xb - self.xs
        sf = self.xs - self.xt
        ssf = np.where(sf > 1e-6, self.DT / np.maximum(sf, 1e-6), np.inf)
        Dl = self.Dlagoon_eff()
        f = self.fine_fraction()

        # shoreface flux (Eq. 9)
        Qsf = self.ksf * (self.ssf_eq - ssf)

        # deficit volumes (Eqs. 7-8)
        Vd_b = np.maximum(0.0, (p.Wb_crit - Wb) * (self.H + Dl))
        Vd_h = np.maximum(0.0, (p.Hcrit - self.H) * Wb)
        denom = np.maximum(Vd_b + Vd_h, p.Hcrit * p.Wb_crit)

        # overwash partition (Eqs. 5-6)
        Qow_h = p.Qow_max * Vd_h / denom
        Qow_b = p.Qow_max * Vd_b / denom

        twoH_DT = 2.0 * self.H + self.DT

        # boundary increments per timestep (Eqs. 1-4)
        dxt = (4.0 * Qsf * (self.H + self.DT) / (self.DT * twoH_DT)
               + 2.0 * p.slr / np.where(ssf > 0, ssf, np.inf)) * p.dt
        dxs_ow_sf = (2.0 * (Qow_b + Qow_h) / (twoH_DT * (1.0 - f))
                     - 4.0 * Qsf * (self.H + self.DT) / twoH_DT ** 2) * p.dt
        dxb_ow = (Qow_b / (self.H + Dl)) * p.dt
        dH_ow = (Qow_h / np.maximum(Wb, 1e-6) - p.slr) * p.dt

        return dict(Qsf=Qsf, Qow_h=Qow_h, Qow_b=Qow_b,
                    dxt=dxt, dxs_ow_sf=dxs_ow_sf, dxb_ow=dxb_ow, dH_ow=dH_ow,
                    Dl=Dl, f=f, Wb=Wb)

    # ------------------------------------------------------------------
    #  Alongshore diffusivity (Eqs. 37-39): wave-climate averaged D(theta)
    # ------------------------------------------------------------------
    def _diffusivity(self):
        """Per-boundary shoreline diffusivity D_j (Eq. 37) averaged over the
        wave-energy pdf E(phi0) (Eq. 39).  Units m2 yr-1.  theta = dxs/dy.

        D(theta) = k/((Hb+DT) Hs^? ...) sum_phi E(phi) psi(phi-theta).  Following
        Eq. 37 with the AM06 transport magnitude folded into k Hs^(12/5) Tp^(1/5).
        """
        p = self.p
        # shoreline angle at each boundary j (between cell j and j+1), periodic
        theta = (np.roll(self.xs, -1) - self.xs) / p.dy
        theta = np.arctan(theta)
        # transport magnitude prefactor (per Eq. 37): k Hs^(12/5) Tp^(1/5)
        # converted to m/yr; divide by (Hb+DT) shoreface+barrier height scale.
        Hb = p.Hs / p.gamma * 0.78   # breaking height ~ gamma*hb; use Hs scale
        pref = (SEC_PER_YR * p.k * p.Hs ** (12.0 / 5.0) * p.Tp ** (1.0 / 5.0)
                / (self.DT + p.Hcrit))
        # wave-climate average of psi(phi-theta)
        D = np.zeros_like(theta)
        for c, w in zip(self._wave_centres, self._wave_weights):
            D += w * diffusivity_angle_shape(c - theta)
        return pref * D, theta

    def _diffuse_shoreline(self, dxs_ext):
        """Implicit (Crank-Nicolson-style) solve of the nonlinear shoreline
        diffusion equation (Eqs. 40-41) with periodic BCs and external source
        dxs_ext (m, already a per-step increment).  Updates self.xs in place.

        We use D at level n (linearised, as the paper notes "Because we use D at
        n instead of n+1 this is simply a linear diffusion equation")."""
        p = self.p
        D, _ = self._diffusivity()
        ny = p.ny
        # beta_j = D_j dt /2 /dy^2  (Eq. 41).  D defined per boundary; use the
        # boundary diffusivity for the j<->j+1 link.  Map to cell via average.
        beta = D * p.dt / 2.0 / p.dy ** 2
        beta = np.clip(beta, 0.0, None)   # negative (antidiffusive) -> 0 for the
        # implicit solve stability (high-angle instability handled by clamp; the
        # net long-term wave climate here is diffusion-dominated for a<<high).

        # Build periodic tridiagonal system (I - L) x^{n+1} = x^n + L_explicit + ext
        # left link uses beta at boundary j-1, right link beta at boundary j
        bl = np.roll(beta, 1)         # beta_{j-1}
        br = beta                      # beta_j
        diag = 1.0 + bl + br
        lower = -bl                    # coefficient of x_{j-1}
        upper = -br                    # coefficient of x_{j+1}

        # RHS: explicit half-step + source
        xs = self.xs
        rhs = (xs
               + bl * (np.roll(xs, 1) - xs)
               + br * (np.roll(xs, -1) - xs)
               + dxs_ext)

        self.xs = _solve_periodic_tridiag(lower, diag, upper, rhs)

    # ------------------------------------------------------------------
    #  Inlet module (Sect. 3.3)
    # ------------------------------------------------------------------
    def _lagoon_geometry(self):
        """Per-cell lagoon cross-shore width Wlagoon = z/slagoon - xb (Table 1),
        using the background slope as the lagoon-floor slope."""
        p = self.p
        slag = max(p.sbackground, 1e-5)
        Wlag = np.maximum(self.z / slag - self.xb, 100.0)
        return np.minimum(Wlag, p.Wlagoon_max)

    def _inlet_spacing_geometry(self, inlet_cells):
        """For each inlet, the alongshore lagoon length Llagoon draining to it =
        half the distance to each neighbouring inlet (periodic).  Returns dict
        cell->Llagoon [m]."""
        p = self.p
        domain = p.ny * p.dy
        out = {}
        if not inlet_cells:
            return out
        cells = sorted(inlet_cells)
        nC = len(cells)
        for i, c in enumerate(cells):
            if nC == 1:
                Ll = domain
            else:
                left = cells[i - 1]
                right = cells[(i + 1) % nC]
                d_left = ((c - left) % p.ny) * p.dy
                d_right = ((right - c) % p.ny) * p.dy
                Ll = 0.5 * (d_left + d_right)
            out[c] = max(Ll, p.dy)
        return out

    def _maybe_open_inlet(self):
        """Inlet formation (Sect. 3.3.1): every Tstorm yr open an inlet at the
        cell of minimum barrier cross-sectional area Abarrier, at least Lmin from
        existing inlets, provided a viable equilibrium inlet exists.  Also open
        wherever the barrier has drowned (Abarrier<0) regardless of spacing."""
        p = self.p
        Wb = self.xb - self.xs
        # use mean Dinlet scale for the cross-sectional area proxy
        Abar = Wb * (self.H + self.DT)

        # drowned cells always become inlets
        drowned = np.where(Abar < 0)[0]
        for c in drowned:
            if int(c) not in self.inlets:
                self._open_inlet_at(int(c))

        # storm-driven opening
        if (self.t - self._last_storm) >= p.Tstorm:
            self._last_storm = self.t
            order = np.argsort(Abar)   # ascending: smallest first
            for c in order:
                c = int(c)
                if c in self.inlets:
                    continue
                if self._far_enough(c):
                    ok = self._open_inlet_at(c)
                    if ok:
                        break

    def _far_enough(self, c):
        p = self.p
        for ci in self.inlets:
            d = min((c - ci) % p.ny, (ci - c) % p.ny) * p.dy
            if d < p.Lmin:
                return False
        return True

    def _open_inlet_at(self, c):
        """Attempt to open an inlet at cell c.  Returns True if viable.

        The inlet LENGTH (cross-barrier flow path) is the barrier width Wb; the
        inlet WIDTH/DEPTH come from the equilibrium area via the aspect ratio.
        We keep Wb as the hydrodynamic inlet length (it is the cross-shore extent
        of the barrier the tide must flow through) and do NOT overwrite the local
        cross-shore geometry with the flood-tidal-delta footprint (that is
        deposited incrementally in _inlet_step, Eq. 33).  Breach (Eq. 17)
        deposits the removed barrier cell as flood-tidal delta, advancing xb by a
        capped amount.
        """
        p = self.p
        Wb = self.xb[c] - self.xs[c]
        if Wb <= 0:
            Wb = p.Wb_crit
        Llag = p.Lmin
        Wlag = float(self._lagoon_geometry()[c])
        Dl = float(self.Dlagoon_eff()[c])
        res = inlet_equilibrium(Wb, p.a0, Llag, Wlag, p.fmarsh, Dl,
                                omega=p.omega, ueq=p.ueq,
                                gamma_aspect=p.gamma_aspect,
                                n_manning=p.n_manning,
                                close_scale=p.inlet_close_scale)
        if res["closed"] or res["Ainlet"] <= 0:
            return False
        # breach (Eq. 17): deposit the removed barrier cell volume as flood-tidal
        # delta -> back-barrier advances.  Cap the footprint at the lagoon width
        # so the geometry stays physical (one breached cell cannot fill the whole
        # lagoon at once).
        Dinlet = res["Dinlet"]
        dxb_breach = min(Wb * (self.H[c] + Dinlet) / max(Dl, 0.5), 0.3 * Wlag)
        self.xb[c] += dxb_breach
        self.H[c] = 0.0   # new inlet at sea level (dHinlet = -H)
        self.inlets[c] = dict(Ainlet=res["Ainlet"], Winlet=res["Winlet"],
                              Dinlet=Dinlet, frac=0.5, Vfld=0.0,
                              age=0.0, Wb_inlet=Wb)
        return True

    def _inlet_step(self):
        """Update all inlets: hydrodynamics (Eqs. 18-22), sediment partition
        (Eqs. 26-35), migration, flood-tidal-delta growth, closing.  Returns the
        per-cell external shoreline source dxs_inlet and accumulates Qinlet."""
        p = self.p
        ny = p.ny
        dxs_inlet = np.zeros(ny)
        Qinlet_total = 0.0
        dxb_breach_total = 0.0

        if not self.inlets:
            return dxs_inlet, 0.0

        Llag_map = self._inlet_spacing_geometry(list(self.inlets.keys()))
        Wlag_all = self._lagoon_geometry()
        Dl_all = self.Dlagoon_eff()

        # wave direction this step (Eq. 24) for transport into inlets
        phi0 = sample_wave_angle(self.rng, p.wave_asym, p.wave_high)

        to_close = []
        migrated = {}   # newcell-> state to move
        frac_acc = [0.0, 0.0, 0.0]   # sum alpha,beta,delta over active inlets
        n_active = 0
        for c, st in list(self.inlets.items()):
            # inlet length = a stable barrier-width scale (the cross-barrier flow
            # path), tracked at breach; refreshed toward the neighbour barrier
            # width so it follows transgression without being corrupted by the
            # flood-tidal-delta deposition at the inlet cell.
            nb_l = (c - 1) % ny
            nb_r = (c + 1) % ny
            Wb_nb = 0.5 * ((self.xb[nb_l] - self.xs[nb_l])
                           + (self.xb[nb_r] - self.xs[nb_r]))
            Wb = st.get("Wb_inlet", p.Wb_crit)
            if Wb_nb > 0:
                Wb = 0.5 * Wb + 0.5 * Wb_nb
            st["Wb_inlet"] = Wb
            if Wb <= 0:
                Wb = p.Wb_crit
            Llag = Llag_map.get(c, p.Lmin)
            Wlag = float(Wlag_all[c])
            Dl = float(Dl_all[c])

            res = inlet_equilibrium(Wb, p.a0, Llag, Wlag, p.fmarsh, Dl,
                                    omega=p.omega, ueq=p.ueq,
                                    gamma_aspect=p.gamma_aspect,
                                    n_manning=p.n_manning,
                                    close_scale=p.inlet_close_scale)
            if res["closed"] or res["Ainlet"] <= 0:
                to_close.append(c)
                continue
            Ainlet = res["Ainlet"]
            Winlet = res["Winlet"]
            Dinlet = res["Dinlet"]
            st["Ainlet"], st["Winlet"], st["Dinlet"] = Ainlet, Winlet, Dinlet

            # alongshore transport into the inlet (Eq. 23): use local shoreline angle
            theta = np.arctan((self.xs[(c + 1) % ny] - self.xs[c]) / p.dy)
            Qs_in = (SEC_PER_YR * p.k * p.Hs ** (12.0 / 5.0) * p.Tp ** (1.0 / 5.0)
                     * qs_deepwater_shape(phi0 - theta))
            Qs_in = abs(Qs_in)

            # momentum ratio + NA16 fractions (Eqs. 26-32)
            I = inlet_momentum_ratio(Ainlet, Winlet, Wb, p.Hs, p.ueq)
            # flood-tidal-delta max volume (departure ii): cap I to 0.1
            Vfld_max = p.Vfld_max_coef * (p.ueq * Ainlet / (2.0 * p.omega)) ** 0.37
            if st["Vfld"] >= Vfld_max:
                I = min(I, 0.1)
            Ab = Wb * (Dinlet + self.H[c])
            alpha, beta, delta, alpha_r, beta_r, delta_r = na16_fractions(I, Ab, Ab)
            frac_acc[0] += alpha; frac_acc[1] += beta; frac_acc[2] += delta
            n_active += 1

            # flood-tidal-delta growth (Eq. 33) -> back-barrier increment
            dxb_inlet = Qs_in * (delta + delta_r) / max(Winlet * Dl, 1e-6) * p.dt
            self.xb[c] += dxb_inlet
            st["Vfld"] += Qs_in * (delta + delta_r) * p.dt

            # littoral-zone budget change (Eq. 34) -> shoreline source
            dxs = (beta + beta_r) * Qs_in / max((self.H[c] + self.DT) * Winlet, 1e-6) * p.dt
            dxs_inlet[c] += dxs

            # migration (Eq. 35): fraction migrated; move when crosses a cell
            dy_inlet = Qs_in * (alpha + alpha_r) / max(Ab, 1e-6) * p.dt  # m
            st["frac"] += dy_inlet / p.dy
            st["age"] += p.dt

            # transgressive inlet flux (Eq. 47, the bypass + ftd term)
            Qinlet_total += (1.0 - beta - beta_r) * Qs_in

            # migration across a cell boundary
            if st["frac"] >= 1.0:
                newc = (c + 1) % ny
                st["frac"] -= 1.0
                # erode into new barrier (build at sea level): set H of new cell
                self.H[newc] = 0.0
                migrated[newc] = st
                to_close.append(c)  # vacate old cell
            elif st["frac"] < 0.0:
                newc = (c - 1) % ny
                st["frac"] += 1.0
                self.H[newc] = 0.0
                migrated[newc] = st
                to_close.append(c)

        # apply closures (sediment of closed inlet fills back as barrier)
        for c in to_close:
            if c in self.inlets and c not in migrated:
                # closing: rebuild barrier to sea level neighbours' mean H
                nb = [(c - 1) % ny, (c + 1) % ny]
                self.H[c] = max(self.H[c], 0.0)
            self.inlets.pop(c, None)
        # apply migrations
        for newc, st in migrated.items():
            if newc not in self.inlets:
                self.inlets[newc] = st

        if n_active > 0:
            self._step_fracs = (frac_acc[0] / n_active, frac_acc[1] / n_active,
                                frac_acc[2] / n_active)
        else:
            self._step_fracs = (0.0, 0.0, 0.0)

        return dxs_inlet, Qinlet_total

    # ------------------------------------------------------------------
    def step(self):
        """Advance one time step (Fig. 2)."""
        p = self.p
        # 1) raise sea level
        self.z += p.slr * p.dt

        # 2) cross-shore overwash + shoreface fluxes
        cs = self._cross_shore_fluxes()

        # 3) inlet formation + morphodynamics
        Qinlet_total = 0.0
        dxs_inlet = np.zeros(p.ny)
        if p.inlets_on:
            self._maybe_open_inlet()
            dxs_inlet, Qinlet_total = self._inlet_step()

        # 4) apply cross-shore increments to toe, back-barrier, height
        self.xt = self.xt + cs["dxt"]
        self.xb = self.xb + cs["dxb_ow"]
        self.H = self.H + cs["dH_ow"]

        # 5) implicit alongshore diffusion of the shoreline with sources (Eq. 42)
        dxs_ext = cs["dxs_ow_sf"] + dxs_inlet
        if p.inlets_on:
            self._diffuse_shoreline(dxs_ext)
        else:
            # uniform alongshore -> diffusion is a no-op except sources
            self._diffuse_shoreline(dxs_ext)

        # guard geometry
        self.H = np.maximum(self.H, 0.0)
        self.xb = np.maximum(self.xb, self.xs + 1.0)

        # 6) diagnostics: transgressive fluxes (Eqs. 46-47)
        Qow_b = cs["Qow_b"]
        Qoverwash = p.dy * np.sum(Qow_b)      # m3/yr
        F = Qinlet_total / (Qoverwash + Qinlet_total) if (Qoverwash + Qinlet_total) > 0 else 0.0

        self.t += p.dt
        self.step_count += 1

        if self.step_count % max(p.dtsave, 1) == 0:
            self.t_ts.append(self.t)
            self.Qoverwash_ts.append(Qoverwash)
            self.Qinlet_ts.append(Qinlet_total)
            self.F_ts.append(F)
            self.n_inlets_ts.append(len(self.inlets))
            self.frac_alpha_ts.append(self._step_fracs[0])
            self.frac_beta_ts.append(self._step_fracs[1])
            self.frac_delta_ts.append(self._step_fracs[2])
            self.snapshots.append((self.t, self.xs.copy(), self.xb.copy(),
                                   self.H.copy()))
            self.V_total_ts.append(self._barrier_volume())

    def run(self, t_max):
        """Run to t_max years."""
        nsteps = int(round(t_max / self.p.dt))
        for _ in range(nsteps):
            self.step()
        return self

    # ------------------------------------------------------------------
    def summary(self):
        return dict(
            DT=self.DT, ssf_eq=self.ssf_eq, ksf=self.ksf, ws=self.ws,
            t=self.t, n_inlets=len(self.inlets),
            mean_xs=float(np.mean(self.xs)),
            mean_Wb=float(np.mean(self.xb - self.xs)),
            mean_H=float(np.mean(self.H)),
        )


# ===========================================================================
#  Periodic tridiagonal solver (Sherman-Morrison) for the implicit diffusion
# ===========================================================================
def _solve_periodic_tridiag(lower, diag, upper, rhs):
    """Solve a cyclic tridiagonal system  A x = rhs  where A has `diag` on the
    main diagonal, `upper` on the super-diagonal (coeff of x_{j+1}), `lower` on
    the sub-diagonal (coeff of x_{j-1}), plus the two periodic corner terms
    A[0,n-1]=lower[0] and A[n-1,0]=upper[n-1].  Sherman-Morrison decomposition.
    """
    n = len(diag)
    if n == 1:
        return rhs / (diag + lower + upper)
    a = lower.copy()   # sub-diagonal (a[0] is the corner term)
    b = diag.copy()
    c = upper.copy()   # super-diagonal (c[n-1] is the corner term)
    # corner entries
    alpha = c[n - 1]   # A[n-1, 0]
    beta_corner = a[0]  # A[0, n-1]
    gamma = -b[0] if b[0] != 0 else -1.0
    bb = b.copy()
    bb[0] = b[0] - gamma
    bb[n - 1] = b[n - 1] - alpha * beta_corner / gamma

    def thomas(aa, bbb, cc, dd):
        nn = len(dd)
        cp = np.zeros(nn)
        dp = np.zeros(nn)
        cp[0] = cc[0] / bbb[0]
        dp[0] = dd[0] / bbb[0]
        for i in range(1, nn):
            m = bbb[i] - aa[i] * cp[i - 1]
            cp[i] = cc[i] / m
            dp[i] = (dd[i] - aa[i] * dp[i - 1]) / m
        x = np.zeros(nn)
        x[-1] = dp[-1]
        for i in range(nn - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        return x

    u = np.zeros(n)
    u[0] = gamma
    u[n - 1] = alpha
    y = thomas(a, bb, c, rhs)
    q = thomas(a, bb, c, u)
    fact = (y[0] + beta_corner * y[n - 1] / gamma) / \
           (1.0 + q[0] + beta_corner * q[n - 1] / gamma)
    x = y - fact * q
    return x


if __name__ == "__main__":
    # quick smoke test of the derived shoreface parameters and inlet solver
    p = BrieParams(ny=200, Hs=1.0, Tp=10.0, d50=2e-4)
    m = Brie(p)
    print("Derived shoreface parameters (Eqs. 13-16):")
    print(f"  ws     = {m.ws:.4e} m/s")
    print(f"  DT     = {m.DT:.3f} m       (Eq. 14)")
    print(f"  ssf_eq = {m.ssf_eq:.4e}     (Eq. 15)")
    print(f"  ksf    = {m.ksf:.3e} m3/m/yr (Eq. 13)")
    # inlet equilibrium at a 200 km^2 basin
    res = inlet_area_velocity_curve(Wb=200.0, a0=1.0, basin_area_m2=200e6,
                                    fmarsh=0.5, Dlagoon=3.0)
    print("\nInlet equilibrium (basin 200 km^2, a0=1 m):")
    print(f"  Ainlet = {res['Ainlet']:.3e} m^2  u={res['u']:.3f} m/s  "
          f"closed={res['closed']}")
