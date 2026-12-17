"""
Point (0-D) biomorphodynamic model of a tidal platform, reproduced from scratch
from:

  Marani, M., A. D'Alpaos, S. Lanzoni, L. Carniello, A. Rinaldo (2010),
  "The importance of being coupled: Stable states and catastrophic shifts in
  tidal biomorphodynamics", J. Geophys. Res., 115, F04004, doi:10.1029/2009JF001600.

and the earlier letter + auxiliary material:

  Marani et al. (2007), GRL 34, L11402, doi:10.1029/2007GL030178 (+ Aux. Material).

The state variables are platform elevation z(t) [m, relative to local MSL] and
above-ground halophytic biomass B(t) [kg/m2].  Elevation evolves by an annual
sediment balance (Marani 2010, eq. 1):

    dz/dt = QS(z,B) + QT(z,B) + QO(B) - E(z,B,MPB) - R

with
  QS : settling deposition flux                       (eq. 2)
  QT : trapping deposition flux by the canopy         (eq. 3)
  QO : organic soil production = gamma * B            (eq. 6)
  E  : wind-wave erosion flux (bare bed only)         (eqs. 7-12)
  R  : rate of relative sea-level rise.

QS and QT come from integrating the intratidal suspended-sediment balance for the
water column over one tidal cycle (eq. 4-5).  Vegetation follows a logistic model
(eq. 13-14) with elevation-dependent reproduction r(z) and mortality m(z) and
equilibrium biomass Bs(z) (eq. 15-17).

All numerical constants are taken from the 2010 paper (section 2) unless noted, with
the 2007 Aux. Material as a cross-check.

Units: SI internally for the intratidal balance (kg, m, s); fluxes Q, E, R are
reported in m/yr (and figures in mm/yr).  Elevation in m, biomass in kg/m2.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ----------------------------------------------------------------------------------
# physical constants
# ----------------------------------------------------------------------------------
G = 9.81          # gravity [m/s2]
RHO_W = 1000.0    # water density [kg/m3]
SEC_PER_YEAR = 365.25 * 24 * 3600.0


@dataclass
class MaraniParams:
    """Parameters for the Marani (2010) point model (reference Venice Lagoon set)."""
    # --- tide ---
    H: float = 0.50            # tidal half-amplitude [m]; tidal range 2H = 1 m (2010 sec 2.3)
    T: float = 12 * 3600.0     # tidal period [s] (12 h)

    # --- sediment ---
    ws: float = 0.2e-3         # settling velocity [m/s]  (d50=50um)
    rho_s: float = 2650.0      # sediment (grain) density [kg/m3]
    porosity: float = 0.5      # lambda; bulk density rho_b = rho_s*(1-lambda) (2010 eq. text)
    C0: float = 20e-3          # reference SSC [kg/m3]  (20 g/m3)
    d50: float = 50e-6         # median grain size [m]

    # --- trapping (Mudd et al. 2004; 2010 eq. 3 text) ---
    beta: float = 0.382        # trapping exponent
    U: float = 0.02            # mean tidal flow velocity [m/s] (reference)
    # alpha = 1.02e6 * d50^2 * U^1.7  [m/s (m2/g)^beta] ; converted to SI below

    # --- organic production (2010 eq. 6) ---
    gamma: float = 2.0e-3      # [m3/yr/kg]  -> organic accretion rate per unit biomass

    # --- erosion (2010 eqs. 7-12; 2007 Aux) ---
    eps_e: float = 1.0e-4      # erosion coefficient e [kg/m2/s] (paper value)
    Tw: float = 2.0            # wave period [s]
    tauc_low: float = 0.4      # critical shear stress, bare bed (z<-H) [Pa]
    tauc_high: float = 0.8     # critical shear stress, MPB biostabilized (z>-H) [Pa]
    # Overall erosion magnitude scaling, calibrated so the no-biology E(z) peak
    # matches Marani 2010 Fig. 5d (~25.5 mm/yr).  This absorbs the combined
    # uncertainty in (i) the literal erosion coefficient (paper range 1e-5..1e-3),
    # (ii) the off-figure Carniello wind-wave energy balance, and (iii) the
    # digitized wind-speed pdf tail.  Equivalent to an effective e ~ 5.3e-6.
    erosion_scale: float = 0.0530

    # --- vegetation (2010 eqs. 15-17) ---
    Bmax: float = 1.0          # carrying-capacity biomass [kg/m2]  (1000 g/m2)
    veg_type: str = "multispecies"   # "multispecies" or "spartina"

    # --- biological switches ---
    mpb: bool = True           # microphytobenthos biostabilization present
    vegetation: bool = True    # halophytic vegetation present

    # --- forcing ---
    R: float = 3.5e-3          # relative sea-level rise [m/yr]

    # --- wind-wave closure (calibrated to reproduce Marani 2010 Fig. 2a) ---
    # f(Uw) wind-speed probability distribution (Venice Lagoon, Fig. 2a inset).
    wind_speeds: np.ndarray = field(default_factory=lambda: np.arange(0.5, 20.0, 1.0))
    wind_probs: np.ndarray | None = None  # if None, set to Venice distribution below

    def __post_init__(self):
        if self.wind_probs is None:
            self.wind_speeds, self.wind_probs = venice_wind_distribution()

    # ----- derived -----
    @property
    def rho_b(self) -> float:
        """Bulk (dry) density of deposited sediment [kg/m3]."""
        return self.rho_s * (1.0 - self.porosity)

    @property
    def alpha(self) -> float:
        """Trapping coefficient alpha [m/s (m2/kg)^beta] in SI.

        Mudd et al. (2004): alpha = 1.02e6 * d50^2 * U^1.7  with units
        m/s (m2/g)^beta.  We convert the (m2/g)^beta part to (m2/kg)^beta by
        multiplying by 1000^beta so that B may be supplied in kg/m2.
        """
        a_cgs = 1.02e6 * self.d50**2 * self.U**1.7       # [m/s (m2/g)^beta]
        return a_cgs * (1000.0**self.beta)               # [m/s (m2/kg)^beta]


# ----------------------------------------------------------------------------------
# wind distribution (Venice Lagoon, Fig. 2a inset)  -- field data, read off the figure
# ----------------------------------------------------------------------------------
def venice_wind_distribution():
    """Approximate wind-speed pdf observed in the Venice Lagoon (Marani 2010 Fig 2a
    inset).  Bin centres at 0.5,1.5,... m/s, normalised to sum 1.  This enters only
    the subtidal erosion (intertidal erosion is ~0 due to biostabilization), per
    Marani 2010 paragraph [24]."""
    centres = np.arange(0.5, 20.0, 1.0)
    # relative bar heights read off the histogram
    h = np.array([0.085, 0.140, 0.155, 0.115, 0.100, 0.075, 0.060, 0.050,
                  0.040, 0.035, 0.027, 0.022, 0.016, 0.012, 0.010, 0.008,
                  0.006, 0.004, 0.003, 0.002])
    h = h[:len(centres)]
    h = h / h.sum()
    return centres, h


# ==================================================================================
# 1. Vegetation: r(z), m(z), equilibrium biomass Bs(z)
# ==================================================================================
def r_of_z(z, p: MaraniParams):
    """Reproduction rate r(z) [1/yr]  (Marani 2010 eqs. 16 / 17)."""
    zr = z / p.H
    if p.veg_type == "multispecies":
        return 0.5 * zr + 0.5     # r(0)=0.5, r(H)=1
    elif p.veg_type == "spartina":
        return -0.5 * zr + 1.0    # r(0)=1, r(H)=0.5
    raise ValueError(p.veg_type)


def m_of_z(z, p: MaraniParams):
    """Mortality rate m(z) [1/yr]  (Marani 2010 eqs. 16 / 17)."""
    zr = z / p.H
    if p.veg_type == "multispecies":
        return -0.5 * zr + 0.5    # m(0)=0.5, m(H)=0
    elif p.veg_type == "spartina":
        return 0.5 * zr           # m(0)=0, m(H)=0.5
    raise ValueError(p.veg_type)


def Bs_of_z(z, p: MaraniParams):
    """Steady-state (equilibrium) above-ground biomass Bs(z) [kg/m2] (eq. 15).

    Valid for 0 <= z <= H; Bs = 0 for z < 0.  Above MHWL we keep the linear
    extrapolation clipped to [0, Bmax]."""
    z = np.asarray(z, float)
    out = np.zeros_like(z)
    veg = (z >= 0.0) & p.vegetation
    r = r_of_z(z, p)
    m = m_of_z(z, p)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = p.Bmax * (1.0 - m / r)
    b = np.clip(b, 0.0, p.Bmax)
    out = np.where(veg, b, 0.0)
    return out if out.shape else float(out)


# ==================================================================================
# 2. Intratidal suspended-sediment balance  ->  QS, QT   (eqs. 2-5)
# ==================================================================================
def _tide(t, p: MaraniParams):
    """Sinusoidal tide h(t) and dh/dt about MSL (amplitude H, period T)."""
    w = 2 * np.pi / p.T
    h = p.H * np.sin(w * t)
    dh = p.H * w * np.cos(w * t)
    return h, dh


def intratidal_concentration(z, B, p: MaraniParams, n_per_cycle: int = 4000):
    """Solve the intratidal sediment balance (eq. 4-5) over one tidal cycle and
    return time array, depth D(t), and concentration C(t) [kg/m3].

    d/dt [ D C ] = -ws C - alpha B^beta C + Ctilde dh/dt
    with Ctilde = C0 on flood (dh/dt>0), Ctilde = C on ebb (dh/dt<0).

    The platform is wet only when h(t) > z (D = h - z > 0); when dry C = 0 and the
    column is empty.  We integrate C directly (not D*C) using
        dC/dt = [ -ws C - alpha B^beta C + Ctilde dh/dt - C dD/dt ] / D
    where dD/dt = dh/dt (z fixed over a cycle).  On flood the incoming water carries
    C0, on ebb it carries C, so the dD/dt term cancels with Ctilde dh/dt on ebb.
    """
    alphaBbeta = p.alpha * (B ** p.beta) if B > 0 else 0.0
    w = 2 * np.pi / p.T
    t = np.linspace(0.0, p.T, n_per_cycle + 1)
    h = p.H * np.sin(w * t)
    dh = p.H * w * np.cos(w * t)
    D = h - z                      # instantaneous depth
    dt = t[1] - t[0]

    always_wet = np.all(D > 1e-4)

    def integrate_cycle(c_init):
        """March C(t) over one tidal cycle from initial concentration c_init."""
        C = np.zeros_like(t)
        c = c_init
        C[0] = c if D[0] > 1e-4 else 0.0
        for i in range(1, len(t)):
            Di = D[i]
            if Di <= 1e-4:
                c = 0.0
                C[i] = 0.0
                continue
            dhi = dh[i]
            if D[i - 1] <= 1e-4:
                # platform just became wet: incoming flood water at ambient C0
                c = p.C0
                C[i] = c
                continue
            # d(DC)/dt = -ws C - alpha B^beta C + Ctilde dh/dt ; dD/dt = dh
            if dhi > 0:      # flood: incoming water carries C0
                Ctilde = p.C0
            else:            # ebb: outgoing water carries C (settling only)
                Ctilde = c
            dDC = -p.ws * c - alphaBbeta * c + Ctilde * dhi
            dc = (dDC - c * dhi) / Di
            c = c + dc * dt
            if c < 0:
                c = 0.0
            C[i] = c
        return C

    if always_wet:
        # iterate to a periodic steady state: C(0) == C(T) (geometric convergence)
        c0 = p.C0
        for _ in range(40):
            C = integrate_cycle(c0)
            if abs(C[-1] - c0) < 1e-8 * p.C0:
                c0 = C[-1]
                break
            c0 = C[-1]
        C = integrate_cycle(c0)
    else:
        # platform dries each cycle: starts empty, re-fills at C0 on flooding
        C = integrate_cycle(0.0)
    return t, D, C


def QS_QT(z, B, p: MaraniParams, n_per_cycle: int = 4000):
    """Annually averaged settling QS and trapping QT fluxes [m/yr] (eqs. 2-3).

    QS = (ws/rho_b) * nT * (1/T) integral_T C dt
    QT = (alpha B^beta / rho_b) * nT * (1/T) integral_T C dt
    nT = number of tidal cycles per year.  Multiplying (1/T)*integral by nT*T_seconds
    is equivalent to integrating C over a year; we express the result in m/yr.
    """
    z = float(z); B = float(B)
    if z >= p.H:
        return 0.0, 0.0     # never flooded -> no deposition
    t, D, C = intratidal_concentration(z, B, p, n_per_cycle)
    meanC = np.trapz(C, t) / p.T            # tidal-cycle mean concentration [kg/m3]
    nT = SEC_PER_YEAR / p.T                  # cycles per year
    # flux per cycle (m of sediment) = (deposition velocity)*meanC/rho_b * T ; *nT -> per year
    QS = (p.ws / p.rho_b) * meanC * p.T * nT
    alphaBbeta = p.alpha * (B ** p.beta) if B > 0 else 0.0
    QT = (alphaBbeta / p.rho_b) * meanC * p.T * nT
    return QS, QT


# ==================================================================================
# 3. Wind-wave erosion  E(z, B, MPB)   (eqs. 7-12)
# ==================================================================================
def _wave_number(Tw, D):
    """Solve linear dispersion 2pi = Tw [g k tanh(kD)]^(1/2) for k (eq. 10).

    Scalar version (kept for clarity)."""
    if D <= 0:
        return np.inf
    omega = 2 * np.pi / Tw
    f = lambda k: G * k * np.tanh(k * D) - omega**2
    return brentq(f, 1e-6, 50.0, xtol=1e-9)


def _wave_number_vec(Tw, D):
    """Vectorized dispersion solver (Newton iteration) for an array of depths D."""
    D = np.asarray(D, float)
    omega = 2 * np.pi / Tw
    w2 = omega**2
    k = np.where(D > 0, omega / np.sqrt(G * np.maximum(D, 1e-6)), 0.0)  # shallow guess
    for _ in range(60):
        th = np.tanh(k * D)
        f = G * k * th - w2
        # df/dk = g tanh(kD) + g k D sech^2(kD)
        sech2 = 1.0 - th**2
        df = G * th + G * k * D * sech2
        df = np.where(np.abs(df) < 1e-30, 1e-30, df)
        k_new = k - f / df
        k_new = np.where(k_new <= 0, k * 0.5, k_new)
        if np.all(np.abs(k_new - k) < 1e-10):
            k = k_new
            break
        k = k_new
    return k


def wave_height(D, Uw, p: MaraniParams):
    """Fully-developed wind-wave height Hw(D, Uw) [m].

    Marani computes Hw from the Carniello et al. (2005) wind-wave energy balance
    (eqs. 13-22; see the module-level comment by p_wave_A1).  That balance CANNOT be
    closed point-wise at the fixed Tw=2 s used here -- the Komen white-capping term
    crushes Hw to ~mm -- so we use the parametric solution of the same fully-developed
    balance, a depth-limited Young & Verhagen (1996) / SMB growth law whose
    dimensionless coefficients are least-squares fit to the digitized Marani 2010
    Fig. 2a tau(D,Uw) curves.  Full discussion in README ("Wave closure").

        Hhat = A1 * tanh( B1 * dhat^n1 )            (depth-limited wave growth)
        Hw   = Hhat * Uw^2 / g ,   dhat = g D / Uw^2 ,   Hw <= gbrk * D

    A1, B1, n1 calibrated to Fig. 2a.
    """
    if D <= 0 or Uw <= 0:
        return 0.0
    dhat = G * D / Uw**2
    A1, B1, n1 = p_wave_A1, p_wave_B1, p_wave_n1
    Hhat = A1 * np.tanh(B1 * dhat**n1)
    Hw = Hhat * Uw**2 / G
    # cap by depth-limited breaking
    Hw = min(Hw, p_wave_gbrk * D)
    return Hw


# --- wind-wave height closure: parametric stand-in for the Carniello (2005) balance ---
# Marani (2010) eq. (after eq. 10) states Hw "is computed from an equation of wave
# energy conservation forced by the shear stress induced by wind on the water surface
# (see Carniello et al. [2005])" under a fully-developed / fetch-unlimited assumption.
# Carniello et al. (2005), section 3, gives the wave-action conservation
#   dN/dt + d(cg N)/dx = S/sigma          (Carniello eq. 9/11), N = E/sigma
# with source S = Swg - Sbf - Swc - Sbrk, where (Carniello eqs. 13-22):
#   Swg = a + b E   wind input  : a = 80 (rho_a^2 sigma)/(rho_w^2 g^2 k^2) cd^2 U^4
#                                 b = 5 (rho_a/rho_w) f (U cos d / c - 0.90)
#   Sbf = 4 c_C (pi H / Tw) k/(sinh kD sinh 2kD) E    bottom friction, c_C=0.015
#   Swc = c_s (gamma/gamma_PM)^m E   white-capping, gamma=E sigma^4/g^2,
#                                    gamma_PM=4.57e-3, c_s=3.33e-5, m=2
#   Sbrk: depth-induced breaking, H <= 0.78 D (McCowan criterion)
# We VERIFIED (scratch tests) that the literal point-wise / fetch-marched balance
# S=0 is NOT closeable for this 0-D application: with Marani's fixed Tw~2 s the
# Komen white-capping steepness gamma=E sigma^4/g^2 is ~10^4 x gamma_PM for any
# significant wave, so Swc collapses Hw to ~mm.  Carniello's constants are calibrated
# for the spatial 2-D model on the Venice mesh (with a dynamically growing period),
# not for a point balance; reproducing Hw(D,Uw) literally would require their full
# 2-D solver and bathymetry, which the PDFs do not provide.
# We therefore use the parametric *solution* of the same fully-developed wind-wave
# energy balance, of the depth-limited Young & Verhagen (1996) / SMB family,
#   Hw = A1 tanh(B1 dhat^n1) Uw^2/g ,   dhat = g D / Uw^2 ,   Hw <= gbrk D
# with A1,B1,n1 least-squares fit to the digitized Marani 2010 Fig. 2a tau(D,Uw)
# curves (Uw=5,10,15,20 m/s), and Tw=2 s and eqs. 7-10 applied exactly as in Marani.
# This reproduces Fig. 2a to ~6% of range; see README for the full discussion.
p_wave_A1 = 0.5740
p_wave_B1 = 0.6169
p_wave_n1 = 0.8912
p_wave_gbrk = 0.96


def bed_shear_stress(D, Uw, p: MaraniParams):
    """Wind-wave bed shear stress tau [Pa] (eqs. 7-9)."""
    if D <= 1e-3 or Uw <= 0:
        return 0.0
    Hw = wave_height(D, Uw, p)
    if Hw <= 0:
        return 0.0
    k = _wave_number(p.Tw, D)
    um = (np.pi * Hw) / (p.Tw * np.sinh(min(k * D, 50.0)))   # eq. 9
    # Soulsby (1997) wave friction factor (eq. 8)
    A_orb = um * p.Tw / (2 * np.pi)                          # orbital semi-excursion
    r = A_orb / (p.d50 / 12.0)
    if r <= 0:
        return 0.0
    cf = 1.39 * r ** (-0.52)                                 # eq. 8
    tau = 0.5 * RHO_W * cf * um**2                           # eq. 7
    return tau


def tau_of_depth(D, Uw, p: MaraniParams):
    """Public helper: tau as function of water depth for a given wind speed."""
    return bed_shear_stress(D, Uw, p)


def bed_shear_stress_vec(D, Uw, p: MaraniParams):
    """Vectorized wind-wave bed shear stress tau [Pa] over an array of depths D
    at a single wind speed Uw (eqs. 7-10)."""
    D = np.asarray(D, float)
    tau = np.zeros_like(D)
    wet = D > 1e-3
    if Uw <= 0 or not np.any(wet):
        return tau
    Dw = D[wet]
    dhat = G * Dw / Uw**2
    Hhat = p_wave_A1 * np.tanh(p_wave_B1 * dhat**p_wave_n1)
    Hw = Hhat * Uw**2 / G
    Hw = np.minimum(Hw, p_wave_gbrk * Dw)
    k = _wave_number_vec(p.Tw, Dw)
    sh = np.sinh(np.minimum(k * Dw, 50.0))
    um = (np.pi * Hw) / (p.Tw * sh)
    A_orb = um * p.Tw / (2 * np.pi)
    r = A_orb / (p.d50 / 12.0)
    cf = np.where(r > 0, 1.39 * np.maximum(r, 1e-12) ** (-0.52), 0.0)
    tau[wet] = 0.5 * RHO_W * cf * um**2
    return tau


def tauc(z, p: MaraniParams):
    """Critical shear stress tc(z) [Pa] with MPB switch (2010 sec 2.1).

    tc = 0.4 Pa for z < -H, tc = 0.8 Pa for z > -H (MPB biostabilization).  If
    MPB is disrupted (p.mpb False) tc = 0.4 Pa everywhere."""
    if not p.mpb:
        return p.tauc_low
    return p.tauc_high if z > -p.H else p.tauc_low


def erosion_at_wind(z, B, Uw, p: MaraniParams, n_per_cycle: int = 600):
    """Tidally averaged erosion at a single wind speed Ew(z,B,MPB,Uw) [m/yr] (eq. 11).

    Ew = e_scale (e/rho_b) I(B) (1/T) integral_T [ (tau(D,Uw) - tc)/tc ]_+ dt
    Only bare bed erodes: I(B)=1 if B==0 else 0.
    """
    if p.vegetation and B > 0:
        return 0.0                       # I(B)=0
    w = 2 * np.pi / p.T
    t = np.linspace(0.0, p.T, n_per_cycle + 1)
    D = p.H * np.sin(w * t) - z
    tc = tauc(z, p)
    tau = bed_shear_stress_vec(D, Uw, p)
    excess = np.clip((tau - tc) / tc, 0.0, None)
    excess[D <= 1e-3] = 0.0
    mean_excess = np.trapz(excess, t) / p.T
    nT = SEC_PER_YEAR / p.T
    return p.erosion_scale * (p.eps_e / p.rho_b) * mean_excess * p.T * nT


def erosion(z, B, p: MaraniParams, n_per_cycle: int = 600):
    """Erosion flux E(z,B,MPB) [m/yr] averaged over the wind distribution (eq. 12)."""
    z = float(z); B = float(B)
    if p.vegetation and B > 0:
        return 0.0
    w = 2 * np.pi / p.T
    t = np.linspace(0.0, p.T, n_per_cycle + 1)
    D = p.H * np.sin(w * t) - z
    wet = D > 1e-3
    tc = tauc(z, p)
    if not np.any(wet):
        return 0.0
    nT = SEC_PER_YEAR / p.T
    E = 0.0
    for Uw, fw in zip(p.wind_speeds, p.wind_probs):
        tau = bed_shear_stress_vec(D, Uw, p)
        excess = np.clip((tau - tc) / tc, 0.0, None)
        excess[~wet] = 0.0
        mean_excess = np.trapz(excess, t) / p.T
        E += fw * p.erosion_scale * (p.eps_e / p.rho_b) * mean_excess * p.T * nT
    return E


# ==================================================================================
# 4. Flux assembly and right-hand sides
# ==================================================================================
def QO(B, p: MaraniParams):
    """Organic production flux [m/yr] (eq. 6)."""
    if not p.vegetation:
        return 0.0
    return p.gamma * B


def fluxes(z, B, p: MaraniParams, n_per_cycle: int = 2000, n_ero: int = 400):
    """Return dict of all yearly-averaged fluxes [m/yr] at (z,B)."""
    QS, QT = QS_QT(z, B, p, n_per_cycle)
    return {
        "QS": QS,
        "QT": QT if (p.vegetation and B > 0) else 0.0,
        "QO": QO(B, p),
        "E": erosion(z, B, p, n_ero),
    }


def dzdt(z, B, p: MaraniParams, **kw):
    """dz/dt = QS + QT + QO - E - R  [m/yr]  (eq. 1)."""
    f = fluxes(z, B, p, **kw)
    return f["QS"] + f["QT"] + f["QO"] - f["E"] - p.R


def dBdt(z, B, p: MaraniParams):
    """dB/dt = r(z) B (1 - B/Bmax) - m(z) B  [kg/m2/yr]  (eq. 14)."""
    if z < 0 or not p.vegetation:
        return -B            # decay toward 0 below MSL
    r = r_of_z(z, p); m = m_of_z(z, p)
    return r * B * (1 - B / p.Bmax) - m * B


# --- equilibrium-vegetation reduction: dz/dt = F(z) (eq. 24) ---
def dzdt_equilibrium_veg(z, p: MaraniParams, **kw):
    """dz/dt with B = Bs(z) substituted (equilibrium-vegetation model, eq. 24).

    For z<0 vegetation is absent (B=0).  This is the function whose zeros give the
    equilibrium elevations plotted in Figs 7, 9, 10."""
    z = float(z)
    B = float(Bs_of_z(z, p)) if (z >= 0 and p.vegetation) else 0.0
    return dzdt(z, B, p, **kw)


# ==================================================================================
# 5. Equilibria and stability
# ==================================================================================
def build_erosion_table(p: MaraniParams, zmin=-3.0, zmax=None, n=400, n_ero=400):
    """Precompute the bare-bed erosion E(z) on a grid (m/yr).  Independent of C0,
    R, and biomass magnitude (only of vegetation presence via I(B))."""
    if zmax is None:
        zmax = p.H
    zs = np.linspace(zmin, zmax - 1e-4, n)
    Es = np.array([erosion(z, 0.0, p, n_ero) for z in zs])
    return zs, Es


def F_of_z(z, p: MaraniParams, E_table=None, **kw):
    """Net deposition F(z) = QS + QT + QO - E with B=Bs(z) (eq. 24, *without* -R).

    dz/dt = F(z) - R, so equilibria are roots of F(z) = R.  If E_table=(zs,Es) is
    supplied, the (expensive, C0-independent) erosion is read from it."""
    z = float(z)
    B = float(Bs_of_z(z, p)) if (z >= 0 and p.vegetation) else 0.0
    QS, QT = QS_QT(z, B, p, kw.get("n_per_cycle", 2000))
    if not (p.vegetation and B > 0):
        QT = 0.0
    Qo = QO(B, p)
    if p.vegetation and B > 0:
        E = 0.0                       # vegetated bed: I(B)=0
    elif E_table is not None:
        E = float(np.interp(z, E_table[0], E_table[1]))
    else:
        E = erosion(z, B, p, kw.get("n_ero", 400))
    return QS + QT + Qo - E


def build_F_table(p: MaraniParams, zmin=-3.0, zmax=None, n=400, E_table=None, **kw):
    """Precompute F(z) on a grid (independent of R).  Returns (zs, Fs) [Fs in m/yr].

    F(z) does not depend on R, so a single table serves an entire R-bifurcation
    sweep.  F *does* depend on C0 (deposition), so a new table is needed per C0,
    but the erosion sub-table E_table can be shared across all C0."""
    if zmax is None:
        zmax = p.H
    zs = np.linspace(zmin, zmax - 1e-4, n)
    Fs = np.array([F_of_z(z, p, E_table=E_table, **kw) for z in zs])
    return zs, Fs


def _roots_from_table(zs, vals):
    """Return sign-change roots of vals(zs) by linear interpolation, with the local
    slope d(vals)/dz at each root."""
    roots = []
    for i in range(len(zs) - 1):
        a, b = vals[i], vals[i + 1]
        if np.isnan(a) or np.isnan(b):
            continue
        if a == 0.0:
            roots.append((zs[i], (vals[min(i + 1, len(zs) - 1)] - vals[max(i - 1, 0)])))
        elif a * b < 0:
            zr = zs[i] + (zs[i + 1] - zs[i]) * (-a) / (b - a)
            slope = (b - a) / (zs[i + 1] - zs[i])
            roots.append((zr, slope))
    return roots


def equilibria_from_table(zs, Fs, R):
    """Equilibria for a given R using a precomputed F(z) table: roots of F(z)-R.

    Stable if d(F - R)/dz < 0 (1-D reduction)."""
    vals = Fs - R
    out = []
    for zr, slope in _roots_from_table(zs, vals):
        out.append({"z": zr, "stable": slope < 0, "dFdz": slope})
    return out


def find_equilibria(p: MaraniParams, zmin=-3.0, zmax=None, n=400, **kw):
    """Find all roots of dz/dt = F(z) (equilibrium-vegetation model, eq. 24).

    Returns list of dicts: {z, stable, dFdz}.  Stability from the sign of the
    derivative of dz/dt wrt z (1-D reduction): stable if d(dz/dt)/dz < 0.
    """
    if zmax is None:
        zmax = p.H
    zs = np.linspace(zmin, zmax - 1e-4, n)
    vals = np.array([dzdt_equilibrium_veg(z, p, **kw) for z in zs])
    roots = []
    for i in range(len(zs) - 1):
        a, b = vals[i], vals[i + 1]
        if np.isnan(a) or np.isnan(b):
            continue
        if a == 0.0:
            za = zs[i]
            roots.append(za)
        elif a * b < 0:
            za = brentq(lambda z: dzdt_equilibrium_veg(z, p, **kw),
                        zs[i], zs[i + 1], xtol=1e-5)
            roots.append(za)
    out = []
    for zr in roots:
        dz = 1e-3
        f1 = dzdt_equilibrium_veg(zr + dz, p, **kw)
        f0 = dzdt_equilibrium_veg(zr - dz, p, **kw)
        dF = (f1 - f0) / (2 * dz)
        out.append({"z": zr, "stable": dF < 0, "dFdz": dF})
    return out


def jacobian(z0, B0, p: MaraniParams, dz=1e-3, dB=1e-3):
    """Numerical Jacobian of the coupled (z,B) system (eqs. 19-23) at (z0,B0).

    F(z,B)-R for dz/dt and G(z,B) for dB/dt."""
    def F(z, B):
        f = fluxes(z, B, p)
        return f["QS"] + f["QT"] + f["QO"] - f["E"] - p.R
    def Gf(z, B):
        return dBdt(z, B, p)
    dFdz = (F(z0 + dz, B0) - F(z0 - dz, B0)) / (2 * dz)
    dFdB = (F(z0, B0 + dB) - F(z0, B0 - dB)) / (2 * dB)
    dGdz = (Gf(z0 + dz, B0) - Gf(z0 - dz, B0)) / (2 * dz)
    dGdB = (Gf(z0, B0 + dB) - Gf(z0, B0 - dB)) / (2 * dB)
    return np.array([[dFdz, dFdB], [dGdz, dGdB]])


def classify_equilibrium(z0, p: MaraniParams):
    """Classify a coupled-system equilibrium at z0 (B0=Bs(z0)) via Jacobian
    eigenvalues (eqs. 22-23).  Returns dict with trace, det, eigenvalues, stable."""
    B0 = float(Bs_of_z(z0, p)) if z0 >= 0 else 0.0
    J = jacobian(z0, B0, p)
    tr = np.trace(J); det = np.linalg.det(J)
    eig = np.linalg.eigvals(J)
    stable = (tr < 0 and det > 0)
    return {"z": z0, "B": B0, "trace": tr, "det": det,
            "eigenvalues": eig, "stable": stable}


# ==================================================================================
# 6. Bifurcation helpers
# ==================================================================================
def equilibria_vs_R(R_values, p: MaraniParams, zmin=-3.0, **kw):
    """Equilibrium elevations as a function of R (bifurcation diagram, Fig. 9).

    Returns list of (R, z, stable) tuples across all branches."""
    out = []
    for R in R_values:
        pp = _copy_with(p, R=R)
        for eq in find_equilibria(pp, zmin=zmin, **kw):
            out.append((R, eq["z"], eq["stable"]))
    return out


def equilibria_vs_C0(C0_values, p: MaraniParams, zmin=-3.0, **kw):
    """Equilibrium elevations vs available SSC C0 (Fig. 10)."""
    out = []
    for C0 in C0_values:
        pp = _copy_with(p, C0=C0)
        for eq in find_equilibria(pp, zmin=zmin, **kw):
            out.append((C0, eq["z"], eq["stable"]))
    return out


def _copy_with(p: MaraniParams, **changes):
    from dataclasses import replace
    pp = replace(p, **changes)
    # keep wind distribution
    pp.wind_speeds = p.wind_speeds
    pp.wind_probs = p.wind_probs
    return pp


# ==================================================================================
# 7. Time integration (coupled dynamic-vegetation model)
# ==================================================================================
def simulate(z0, B0, p: MaraniParams, t_years, n_eval=300):
    """Integrate the coupled (z,B) system (eq. 19) forward in time [years]."""
    def rhs(t, y):
        z, B = y
        return [dzdt(z, max(B, 0.0), p), dBdt(z, max(B, 0.0), p)]
    sol = solve_ivp(rhs, (0, t_years), [z0, B0],
                    t_eval=np.linspace(0, t_years, n_eval),
                    method="LSODA", rtol=1e-6, atol=1e-9, max_step=2.0)
    return sol.t, sol.y[0], sol.y[1]
