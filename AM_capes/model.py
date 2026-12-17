"""
Coastline Evolution Model (CEM) -- reimplemented from scratch from the papers:

  Ashton, Murray & Arnault (2001), Nature 414, 296-300.
  Ashton & Murray (2006a), JGR-ES 111, F04011  (full model description).
  Ashton & Murray (2006b), JGR-ES 111, F04012  (wave-climate application).

This is a one-contour-line, cellular plan-view shoreline model driven by gradients
in alongshore sediment transport.  Transport is computed with the CERC formula
evaluated using DEEPWATER wave angles, which produces a maximum in transport near a
relative angle of ~42 deg.  Above that angle the alongshore-transport / shoreline
relationship has NEGATIVE diffusivity -> the "high-angle wave instability" that
grows capes, spits and flying spits.

Everything here is derived from the equations in the PDFs (equation numbers cited
inline).  No original/published CEM code was consulted.

Author note on conventions
---------------------------
* alpha == (phi0 - theta) is the DEEPWATER relative wave angle (wave-crest angle
  minus local shoreline orientation).  alpha > 0 drives transport to the right
  (looking offshore, +x direction); alpha < 0 to the left.
* The grid is a 2-D occupancy array `F[y, x]` of fractional land fraction (0..1).
  y is the cross-shore index (row 0 = landward), x is alongshore (periodic).
"""
from __future__ import annotations

import numpy as np

# ----------------------------------------------------------------------------------
# Physical constants / default parameters (Ashton & Murray 2006a, section 3)
# ----------------------------------------------------------------------------------
G = 9.81              # gravity, m/s^2
GAMMA = 0.78          # breaking wave height / depth ratio (Komar 1998)
SEC_PER_DAY = 86400.0

# CERC coefficient.  In SI the CERC/Komar constant is ~0.34-0.40 m^(1/2)/s, giving
# Qs in m^3/s.  The CEM works in m^3/day, so we fold the seconds->day conversion in.
# (A&M 2001 quote an effective K ~ 6.4e4 m^3/day for Hb=O(1 m); with K1_SI=0.34 and
#  Hb~2 m the breaking formula gives ~2 m^3/s ~ 1.7e5 m^3/day, same order.)
K1_SI = 0.34          # m^(1/2)/s
K1 = K1_SI * SEC_PER_DAY      # -> Qs in m^3/day when Hb in m
# K2 / K1 = ( sqrt(g*gamma) / (2 pi) )^(1/5)   ... Eq (6) of 06a
K2 = (np.sqrt(G * GAMMA) / (2.0 * np.pi)) ** 0.2 * K1

# The maximizing deepwater angle for Eq (5): d/dalpha[cos^(6/5)a sin a] = 0
#   -> cos^2 a = (6/5) sin^2 a  -> tan^2 a = 5/6  -> a* = atan(sqrt(5/6))
ALPHA_MAX = np.arctan(np.sqrt(5.0 / 6.0))     # ~= 0.7404 rad = 42.40 deg


# ==================================================================================
#  1.  ANALYTIC RELATIONSHIPS  (exact, closed-form)
# ==================================================================================
def qs_deepwater(alpha, H0=2.0, T=8.0, K2_=K2):
    """
    Alongshore sediment flux in the DEEPWATER-angle form, Eq. (5) of A&M 2006a:

        Qs = K2 * H0^(12/5) * T^(1/5) * cos^(6/5)(phi0-theta) * sin(phi0-theta)

    `alpha` = (phi0 - theta) in radians.  Returns Qs (m^3/day-ish units; the
    absolute scale depends on K2 -- only the *shape* matters for the analytic
    curve comparison).  Valid for |alpha| < pi/2; zero outside.
    """
    a = np.asarray(alpha, float)
    out = np.zeros_like(a)
    m = np.abs(a) < (np.pi / 2)
    ca = np.cos(a[m])
    out[m] = (K2_ * H0 ** (12.0 / 5.0) * T ** (1.0 / 5.0)
              * np.sign(a[m]) * ca ** (6.0 / 5.0) * np.sin(np.abs(a[m])))
    return out


def qs_relative(alpha):
    """Qs normalized to its maximum (the published Fig 3c / Fig 2b 'relative Qs')."""
    a = np.asarray(alpha, float)
    val = np.where(np.abs(a) < np.pi / 2,
                   np.sign(a) * np.cos(np.clip(np.abs(a), 0, np.pi / 2)) ** 1.2
                   * np.sin(np.abs(a)), 0.0)
    norm = np.cos(ALPHA_MAX) ** 1.2 * np.sin(ALPHA_MAX)
    return val / norm


def shoreline_diffusivity_shape(alpha):
    """
    Angle-dependence psi of the shoreline diffusivity, the curly-bracket term in
    Eq. (8) of A&M 2006a:

        psi(a) = cos^(1/5)(a) * [ cos^2(a) - (6/5) sin^2(a) ]

    Normalized so psi(0) = 1 (matches published Fig 4).  Positive => stable
    (diffusive), negative => unstable (antidiffusive).  Crosses zero at ALPHA_MAX.
    """
    a = np.asarray(alpha, float)
    out = np.full_like(a, np.nan)
    m = np.abs(a) < (np.pi / 2)
    ca = np.cos(a[m])
    out[m] = ca ** 0.2 * (ca ** 2 - (6.0 / 5.0) * np.sin(a[m]) ** 2)
    return out


def shoreline_diffusivity(alpha, H0=2.0, T=8.0, Dsf=10.0, K2_=K2):
    """
    Full (dimensional) shoreline diffusivity from Eq. (8):
        mu(a) = (K2/Dsf) H0^(12/5) T^(1/5) * psi(a)
    Units m^2/day.  Positive = smoothing, negative = growth.
    """
    pref = K2_ * H0 ** (12.0 / 5.0) * T ** (1.0 / 5.0) / Dsf
    return pref * shoreline_diffusivity_shape(alpha)


# ----------------------------------------------------------------------------------
#  Breaking-wave transformation (Eq. 1) -- used by the cellular model
# ----------------------------------------------------------------------------------
def refract_to_breaking(alpha0, H0, T):
    """
    Refract/shoal a deepwater wave (deepwater relative angle alpha0, height H0,
    period T) over shore-parallel contours to depth-limited breaking, using linear
    wave theory and the shallow-water approximation used by A&M 2006a (Eq. 4:
    cos^{1/5}(fb-theta) ~ 1).  Returns (alpha_b, Hb): breaking relative angle and
    breaking height.

    Derivation (Komar 1998 / A&M 2006a):
      Conserve Sxy ~ H^2 sin(a) cos(a)  (Eq. 7, conserved in refraction).
      Deepwater group celerity Cg0 = (g T)/(4 pi).  Energy flux H^2 Cg cos(a)
      conserved.  At depth-limited breaking, Hb = gamma * hb and the wave is
      shallow: Cb = sqrt(g hb) = sqrt(g Hb/gamma).
      Snell: sin(a_b)/Cb = sin(a0)/C0  with C0 = g T/(2 pi).
    The combination yields a closed expression for Hb (see A&M 2006a Eq. 1/5
    consistency).  We solve it directly.
    """
    a0 = np.atleast_1d(np.asarray(alpha0, float))
    Hb = np.zeros_like(a0)
    ab = np.zeros_like(a0)
    C0 = G * T / (2.0 * np.pi)            # deepwater phase speed
    Cg0 = C0 / 2.0                        # deepwater group speed

    for i, a in enumerate(a0):
        aa = abs(a)
        if aa >= np.pi / 2 - 1e-9:
            Hb[i] = 0.0
            ab[i] = np.sign(a) * np.pi / 2
            continue
        # Energy + Snell + depth-limited breaking lead to:
        #   Hb^(12/5) relation; solve iteratively for Hb (robust, few iters).
        # Snell in shallow water: sin(ab) = sin(a0) * Cb/C0, Cb = sqrt(g Hb/gamma)
        # Energy flux: H0^2 Cg0 cos(a0) = Hb^2 Cgb cos(ab), Cgb = Cb (shallow)
        Hb_guess = H0
        for _ in range(60):
            Cb = np.sqrt(G * Hb_guess / GAMMA)
            s_ab = np.clip(np.sin(aa) * Cb / C0, 0.0, 1.0)
            c_ab = np.sqrt(max(1.0 - s_ab ** 2, 0.0))
            c_a0 = np.cos(aa)
            # Hb^2 * Cb * c_ab = H0^2 * Cg0 * c_a0
            Hb_new = np.sqrt(H0 ** 2 * Cg0 * c_a0 / (Cb * c_ab + 1e-12))
            if abs(Hb_new - Hb_guess) < 1e-6:
                Hb_guess = Hb_new
                break
            Hb_guess = 0.5 * (Hb_guess + Hb_new)
        Cb = np.sqrt(G * Hb_guess / GAMMA)
        s_ab = np.clip(np.sin(aa) * Cb / C0, 0.0, 1.0)
        Hb[i] = Hb_guess
        ab[i] = np.sign(a) * np.arcsin(s_ab)
    if np.isscalar(alpha0):
        return float(ab[0]), float(Hb[0])
    return ab, Hb


def qs_breaking(alpha_b, Hb, K1_=K1):
    """CERC formula in breaking-wave form, Eq. (1):  Qs = K1 Hb^(5/2) cos(ab) sin(ab)."""
    ab = np.asarray(alpha_b, float)
    Hb = np.asarray(Hb, float)
    return K1_ * Hb ** 2.5 * np.cos(ab) * np.sin(ab)


# ----------------------------------------------------------------------------------
#  Alternative sediment-transport formulae (A&M 2006b, Table 1 / Figure 2)
# ----------------------------------------------------------------------------------
# Each function returns the ANGLE-DEPENDENCE of Qs only (proportionality constants,
# Hb and period dropped, as A&M do for Fig 2 -- "normalizing their proportionality
# constants and looking at them only in terms of their dependence on ... angle").
# These are the *breaking-frame* shapes (argument = breaking relative angle phi_b-theta)
# except Deigaard, which is defined directly for the DEEPWATER angle (phi0-theta).
# Maximizing angles quoted in 06b Table 1 are reproduced in the unit tests below.

def _shape_cerc_break(ab):
    """CERC: cos(ab) sin(ab)  -> max at breaking angle 45 deg."""
    ab = np.asarray(ab, float)
    return np.cos(ab) * np.sin(ab)


def _shape_kamphuis_break(ab):
    """Kamphuis: cos^0.6(ab) sin^0.6(ab)  -> max at breaking angle 45 deg."""
    ab = np.asarray(ab, float)
    s, c = np.sin(np.abs(ab)), np.cos(np.abs(ab))
    return np.sign(ab) * c ** 0.6 * s ** 0.6


def _shape_bailard_break(ab):
    """Bailard: [0.05 + 2.6 sin^2(2 ab)] cos(ab) sin(ab) (umb/W term dropped).
    -> max at breaking angle 45 deg."""
    ab = np.asarray(ab, float)
    return (0.05 + 2.6 * np.sin(2.0 * ab) ** 2) * np.cos(ab) * np.sin(ab)


def _shape_hypothetical_break(ab):
    """Hypothetical (CERC-like but NO breaking maximum): sin(ab)  -> max at 90 deg."""
    ab = np.asarray(ab, float)
    return np.sin(ab)


def _shape_deigaard_deep(a0):
    """Deigaard, defined directly for the DEEPWATER angle a0 = phi0-theta (06b Table1):
        Qs/Qmax = ( sin{ 2 a0 [1 - 0.4 (a0/90)(1 - a0/90)] } )^(5/2)
    -> deepwater maximum near 50 deg.  (No simple breaking-frame form -> 'N/A'.)"""
    a0 = np.asarray(a0, float)
    deg = np.rad2deg(np.abs(a0))
    arg = 2.0 * np.abs(a0) * (1.0 - 0.4 * (deg / 90.0) * (1.0 - deg / 90.0))
    val = np.clip(np.sin(arg), 0.0, None)        # negative lobe -> 0 (no reverse transport)
    out = np.sign(a0) * val ** 2.5
    out[np.abs(a0) >= np.pi / 2] = 0.0
    return out


# name -> (breaking-frame shape OR None, "deep" deepwater-frame shape OR None)
TRANSPORT_FORMULAE = {
    "CERC":         (_shape_cerc_break,        None),
    "Kamphuis":     (_shape_kamphuis_break,    None),
    "Bailard":      (_shape_bailard_break,     None),
    "Hypothetical": (_shape_hypothetical_break, None),
    "Deigaard":     (None,                     _shape_deigaard_deep),
}


def qs_formula_vs_breaking(name, ab_deg):
    """Relative Qs vs BREAKING angle (06b Fig 2a), Hb held constant.  Normalized to
    the curve's own max over 0..90 deg.  Deigaard is N/A in the breaking frame."""
    fb, fd = TRANSPORT_FORMULAE[name]
    if fb is None:
        return None
    ab = np.deg2rad(np.asarray(ab_deg, float))
    grid = np.deg2rad(np.linspace(0, 90, 901))
    norm = np.nanmax(np.abs(fb(grid)))
    return fb(ab) / norm


def qs_formula_vs_deepwater(name, a0_deg, H0=2.0, T=10.0):
    """Relative Qs vs DEEPWATER angle (06b Fig 2b).  For breaking-frame formulae the
    deepwater wave is refracted to breaking (refract_to_breaking) and the breaking-frame
    shape is evaluated at the refracted angle and weighted by Hb^(exponent); for
    Deigaard the deepwater form is used directly.  Normalized to its own max."""
    a0 = np.deg2rad(np.asarray(a0_deg, float))
    fb, fd = TRANSPORT_FORMULAE[name]
    grid0 = np.deg2rad(np.linspace(0, 89.9, 900))
    if fd is not None:                       # Deigaard: deepwater form direct
        norm = np.nanmax(np.abs(fd(grid0)))
        return fd(a0) / norm
    # breaking-frame formula: refract deepwater -> breaking, include Hb dependence
    pwr = 2.0 if name == "Kamphuis" else 2.5   # Hb^2 (Kamphuis) vs Hb^(5/2) (others)
    ab, Hb = refract_to_breaking(a0, H0, T)
    qs = Hb ** pwr * fb(ab)
    abg, Hbg = refract_to_breaking(grid0, H0, T)
    norm = np.nanmax(np.abs(Hbg ** pwr * fb(abg)))
    return qs / norm


def diffusivity_formula_vs_deepwater(name, a0_deg, H0=2.0, T=10.0):
    """Relative shoreline diffusivity mu = -(1/D) dQs/dtheta = +(1/D) dQs/d(a0) vs
    DEEPWATER angle (06b Fig 2c).  Computed by numerically differentiating the
    deepwater-frame Qs(a0) of each formula and normalizing so mu(0)=1 (positive =>
    stable/diffusive, negative => unstable/antidiffusive)."""
    a0 = np.deg2rad(np.asarray(a0_deg, float))
    da = np.deg2rad(0.25)
    qp = qs_formula_vs_deepwater(name, np.rad2deg(a0 + da), H0, T)
    qm = qs_formula_vs_deepwater(name, np.rad2deg(np.clip(a0 - da, 0, np.pi / 2)), H0, T)
    mu = (qp - qm) / (2 * da)
    # normalize so mu(0 deg) = 1
    q0p = qs_formula_vs_deepwater(name, np.array([0.25]), H0, T)
    q0m = qs_formula_vs_deepwater(name, np.array([0.0]), H0, T)
    mu0 = (q0p - q0m) / da
    return mu / mu0[0] if mu0[0] != 0 else mu


def alongshore_breaking(theta, phi0, H0=2.0, T=8.0):
    """
    Breaking-wave quantities along an undulating shoreline (A&M 2006b Fig. 3).

    Given the local shoreline orientation `theta` (radians, array along x) and a
    single deepwater wave-crest angle `phi0` (radians), refract each location's
    deepwater relative angle (phi0 - theta) to depth-limited breaking and evaluate
    the CERC transport.  Returns a dict with arrays:
        alpha0  -- deepwater relative angle (phi0 - theta)
        alpha_b -- breaking relative angle (phi_b - theta)
        Hb      -- breaking height (m)
        Qs      -- alongshore transport (m^3/day, signed)
    This is the per-cell calculation the cellular model performs; exposed here so
    the along-shore variation of Hb / breaking-angle / Qs can be plotted directly.
    """
    theta = np.asarray(theta, float)
    alpha0 = phi0 - theta
    ab, Hb = refract_to_breaking(alpha0, H0, T)
    Qs = qs_breaking(ab, Hb)
    return {"alpha0": alpha0, "alpha_b": np.asarray(ab, float),
            "Hb": np.asarray(Hb, float), "Qs": np.asarray(Qs, float)}


# ==================================================================================
#  2.  WAVE CLIMATE SAMPLER  (U, A) -- A&M 2006a, section 3.3 + Figure 8
# ==================================================================================
def sample_wave_angle(rng, U, A):
    """
    Draw a deepwater relative wave angle phi0 (radians) from the (U, A) PDF
    (A&M 2006a Fig. 8):

      * with probability U the wave is HIGH angle (|phi0| in (45,90) deg),
        otherwise LOW angle (|phi0| in (0,45) deg)           -> U = high-angle fraction
      * with probability A the wave comes from the LEFT (phi0 > 0, transport to
        the right), otherwise from the right                 -> A = asymmetry
      * within the chosen 45-deg band, phi0 is uniform.

    Returns phi0 in radians (sign included).
    """
    high = rng.random() < U
    left = rng.random() < A
    if high:
        mag = np.deg2rad(45.0 + 45.0 * rng.random())
    else:
        mag = np.deg2rad(45.0 * rng.random())
    return mag if left else -mag


def wave_angle_pdf(U, A, n_bins=4):
    """Return (bin_edges_deg, density) for the 4-quadrant (U,A) PDF, for plotting."""
    # bins: [-90,-45],[-45,0],[0,45],[45,90]  (phi0)
    edges = np.array([-90, -45, 0, 45, 90], float)
    # probabilities per bin
    p_high_left = U * A
    p_low_left = (1 - U) * A
    p_low_right = (1 - U) * (1 - A)
    p_high_right = U * (1 - A)
    probs = np.array([p_high_right, p_low_right, p_low_left, p_high_left])
    width = 45.0
    density = probs / width
    return edges, density


# ==================================================================================
#  3.  CELLULAR CEM
# ==================================================================================
class _RefractionLUT:
    """
    Precomputed lookup of breaking angle & height vs deepwater relative angle, for
    fixed (H0, T).  refract_to_breaking is iterative and called for every boundary
    every step; tabulating it (and the resulting CERC Qs) makes the model fast.
    Also tabulates the *breaking* Qs (Eq. 1) so the per-step update is pure numpy.
    """
    def __init__(self, H0, T, n=2001):
        self.H0, self.T = H0, T
        self.a = np.linspace(-np.pi / 2 + 1e-6, np.pi / 2 - 1e-6, n)
        ab, Hb = refract_to_breaking(self.a, H0, T)
        self.qs = qs_breaking(ab, Hb, K1)          # m^3/day, signed
        # max |Qs| and the angle of it (~+-42 deg)
        self.qs_max = np.nanmax(np.abs(self.qs))

    def Qs(self, alpha):
        """Vectorized signed breaking Qs(alpha) via interpolation; 0 for |a|>=90."""
        a = np.asarray(alpha, float)
        out = np.interp(np.clip(a, self.a[0], self.a[-1]), self.a, self.qs)
        out[np.abs(a) >= np.pi / 2 - 1e-6] = 0.0
        return out

    def Qs_cap(self):
        return self.qs_max


class CEM:
    """
    Cellular Coastline Evolution Model (one-contour-line cellular scheme).

    The shoreline is represented by its cross-shore position y[x] (in cell-width
    units) at each alongshore cell x (periodic).  This is the standard one-line
    representation; A&M's full model additionally allows a shoreline to double back
    on itself (true flying-spit overhang), which a single-valued y[x] cannot.  The
    instability, cuspate bumps, alongshore sand waves, downdrift migration and the
    wavelength scaling -- the quantitative targets here -- are all captured by this
    representation.  (Spit overhang is discussed in the README.)

    Implements (A&M 2006a sec. 3):
      - Qs from deepwater->breaking refraction + CERC (Eq. 1,4,5), tabulated
      - boundary-based angle for transport direction; cell-based angle to pick scheme
      - central differencing for low-angle, upwind for high-angle waves (sec 3.2.1)
      - flux maximum enforced at the central<->upwind transition cell (sec 3.2.1)
      - wave shadowing by seaward-extending features (sec 3.2.2); no transport out
        of a shadowed cell; transport into shadow is upwind
      - fractional update by flux divergence / (Dsf+B)/dW^2 (Eq. 9), periodic BCs
    """

    def __init__(self, nx=400, dw=100.0, H0=2.0, T=8.0,
                 Dsf=10.0, B=2.0, U=0.6, A=0.5, dt=1.0,
                 init_shore=30.0, pert_amp=1.0, seed=0, wave_period_days=1.0):
        self.nx = nx
        self.dw = dw                     # cell width (m)
        self.H0, self.T = H0, T
        self.Dsf, self.B = Dsf, B        # shoreface depth, berm height (m)
        self.U, self.A = U, A
        self.dt = dt                     # timestep (days)
        self.wave_period_days = wave_period_days   # how long one wave angle persists
        self.rng = np.random.default_rng(seed)
        self.t = 0.0
        self.step_count = 0

        # shoreline cross-shore position in cell units, len nx, periodic.
        self.y = init_shore + pert_amp * (self.rng.random(nx) - 0.5)
        self._init_shore = init_shore

        self.lut = _RefractionLUT(H0, T)
        self._phi0 = None
        self._steps_with_phi = 0

    # ------------------------------------------------------------------
    def shoreline_position(self):
        """Cross-shore shoreline position y[x] in cell units (periodic alongshore)."""
        return self.y.copy()

    def shoreline_xy_m(self):
        """Return (x_m, y_m): shoreline coordinates in metres for plotting."""
        x = np.arange(self.nx) * self.dw
        return x, self.y * self.dw

    # ------------------------------------------------------------------
    def _new_wave(self):
        self._phi0 = sample_wave_angle(self.rng, self.U, self.A)

    def step(self):
        """Advance one timestep dt; resample wave angle every wave_period_days."""
        # (re)sample wave angle on its own cadence
        if (self._phi0 is None or
                self._steps_with_phi * self.dt >= self.wave_period_days):
            self._new_wave()
            self._steps_with_phi = 0
        phi0 = self._phi0
        self._steps_with_phi += 1

        y = self.y
        nx = self.nx

        # boundary-based slope/orientation: boundary i is between cell i and i+1
        dy_bnd = np.roll(y, -1) - y                    # y[i+1]-y[i]
        theta_bnd = np.arctan(dy_bnd)                  # coast orientation at bnd i
        # cell-based orientation: slope across cell i (between i-1 and i+1)
        dy_cell = (np.roll(y, -1) - np.roll(y, 1)) / 2.0
        theta_cell = np.arctan(dy_cell)

        alpha_bnd = phi0 - theta_bnd                   # relative deepwater angle, bnd
        alpha_cell = phi0 - theta_cell                 # relative angle, cell

        # transport direction across each boundary: sign of alpha_bnd
        # source cell of boundary i:  i if alpha>0 (transport +x), else i+1
        right = alpha_bnd > 0                            # True -> source is cell i
        src = np.where(right, np.arange(nx), (np.arange(nx) + 1) % nx)

        # shadowing
        shadow = self._compute_shadow(y, phi0)

        # choose scheme by cell-based angle at the SOURCE cell
        a_src_cell = alpha_cell[src]
        high = np.abs(a_src_cell) > ALPHA_MAX

        # candidate transport angle:
        #   low-angle  -> boundary angle (central differencing)
        #   high-angle -> updrift boundary angle (upwind differencing)
        # updrift boundary index: for rightward transport it's boundary i-1; for
        # leftward transport it's boundary i+1.
        up_bnd = np.where(right, (np.arange(nx) - 1) % nx, (np.arange(nx) + 1) % nx)
        a_use = np.where(high, alpha_bnd[up_bnd], alpha_bnd)

        # flux-maximum enforcement at central<->upwind transition (sec 3.2.1):
        # when upwind boundary is low-angle but this boundary is high-angle, cap at
        # the flux-maximizing angle (use the maximum Qs).
        trans = high & (np.abs(alpha_bnd[up_bnd]) < ALPHA_MAX) & (np.abs(alpha_bnd) > ALPHA_MAX)
        a_use = np.where(trans, np.sign(a_use + 1e-12) * ALPHA_MAX, a_use)

        # compute |Qs| from the chosen angle, signed by transport direction
        Qmag = np.abs(self.lut.Qs(a_use))
        Qs = np.where(right, Qmag, -Qmag)              # signed: +x if right

        # no transport out of shadowed source cells
        Qs = np.where(shadow[src], 0.0, Qs)

        # flux divergence -> change in y (cell units).  net into cell i =
        # Qs across left boundary (i-1) minus Qs across right boundary (i):
        net = np.roll(Qs, 1) - Qs                      # m^3/day
        dy = net * self.dt / ((self.Dsf + self.B) * self.dw ** 2)

        self.y = np.clip(y + dy, 0.5, None)
        self.t += self.dt
        self.step_count += 1

    # ------------------------------------------------------------------
    def _compute_shadow(self, y, phi0):
        """
        Vectorized line-of-sight wave shadowing (A&M 2006a sec 3.2.2).

        Waves approach FROM relative angle phi0 (measured from shore-normal +y).
        The ray of sight from a shoreline point toward deep water goes offshore
        and alongshore toward the wave source.  Walking that direction, a cell is
        shadowed if another part of the shore rises above the line of sight:
            y[x + k*dxstep] >= y[x] + k/tan(|phi0|)   for some k>=1
        dxstep points toward the wave source (= -sign(phi0)).
        """
        nx = self.nx
        if abs(phi0) < 1e-6:
            return np.zeros(nx, bool)
        dxstep = -int(np.sign(phi0))
        inv_tan = 1.0 / np.tan(abs(phi0))
        ymax = y.max()
        # how many alongshore steps until the line of sight clears the tallest
        # feature: los = y0 + k*inv_tan > ymax  -> k > (ymax-y0)/inv_tan
        kmax = int(np.ceil((ymax - y.min()) / inv_tan)) + 1
        kmax = min(kmax, nx)
        shadow = np.zeros(nx, bool)
        # iteratively march alongshore; once blocked, stays blocked
        for k in range(1, kmax + 1):
            shifted = np.roll(y, -dxstep * k)         # y at x + dxstep*k
            los_k = y + k * inv_tan
            newly = (~shadow) & (shifted >= los_k)
            shadow |= newly
        return shadow

    # ------------------------------------------------------------------
    def run(self, nsteps, record_every=0):
        """Run nsteps; optionally record shoreline snapshots every record_every steps."""
        snaps, times = [], []
        for s in range(nsteps):
            self.step()
            if record_every and (s % record_every == 0):
                snaps.append(self.y.copy())
                times.append(self.t)
        return np.array(times), (np.array(snaps) if snaps else None)



# ==================================================================================
#  4.  DIAGNOSTICS: characteristic wavelength + aspect ratio
# ==================================================================================
def characteristic_wavelength(y, dw=100.0):
    """
    Characteristic alongshore wavelength of a shoreline y[x] (cell units of
    cross-shore position), via the autocorrelation: the lag of the first strong
    peak after the central peak.  Returns wavelength in metres.
    """
    yy = np.asarray(y, float)
    yy = yy - yy.mean()
    n = len(yy)
    if np.allclose(yy, 0):
        return np.nan
    # circular autocorrelation via FFT (periodic domain)
    f = np.fft.rfft(yy)
    ac = np.fft.irfft(f * np.conj(f), n=n)
    ac = ac[:n // 2] / ac[0]
    # find first local max after the zero crossing
    # locate first zero crossing
    zc = np.where(ac < 0)[0]
    if len(zc) == 0:
        return np.nan
    start = zc[0]
    seg = ac[start:]
    if len(seg) < 3:
        return np.nan
    # first local maximum in seg
    peak = None
    for i in range(1, len(seg) - 1):
        if seg[i] > seg[i - 1] and seg[i] >= seg[i + 1] and seg[i] > 0.05:
            peak = start + i
            break
    if peak is None:
        return np.nan
    # sub-cell refinement: parabolic interpolation of the autocorrelation peak
    if 0 < peak < len(ac) - 1:
        ym1, y0, yp1 = ac[peak - 1], ac[peak], ac[peak + 1]
        denom = (ym1 - 2 * y0 + yp1)
        if denom != 0:
            peak = peak + 0.5 * (ym1 - yp1) / denom
    return peak * dw


def characteristic_wavelength_fft(y, dw=100.0):
    """
    Alternative: wavelength from the spectral centroid / dominant spectral peak.
    Returns metres.  More robust early when features are small.
    """
    yy = np.asarray(y, float)
    yy = yy - yy.mean()
    n = len(yy)
    if np.allclose(yy, 0):
        return np.nan
    ps = np.abs(np.fft.rfft(yy)) ** 2
    k = np.fft.rfftfreq(n, d=1.0)        # cycles per cell
    ps[0] = 0.0
    if ps.sum() == 0:
        return np.nan
    # power-weighted mean wavenumber -> wavelength
    kbar = np.sum(k * ps) / np.sum(ps)
    if kbar <= 0:
        return np.nan
    return dw / kbar


def aspect_ratio(y, dw=100.0):
    """
    Aspect ratio = GLOBAL peak-to-trough cross-shore amplitude / wavelength
    (A&M 2006a, Fig 10 definition, read literally).  Dominated by the single
    largest feature, so on a multi-feature noisy field it over-estimates the
    *typical* aspect ratio -- use aspect_ratio_typical for the comparison curve.
    """
    yy = np.asarray(y, float) * dw       # to metres
    amp = yy.max() - yy.min()
    lam = characteristic_wavelength(np.asarray(y, float), dw=dw)
    if not np.isfinite(lam) or lam == 0:
        return np.nan
    return amp / lam


def aspect_ratio_typical(y, dw=100.0):
    """
    Representative aspect ratio using the TYPICAL peak-to-trough amplitude rather
    than the single global extreme: typical peak-to-trough = 2*sqrt(2)*RMS for a
    quasi-sinusoidal field.  This is the apples-to-apples comparison against the
    published 06a Fig 10/11 aspect-ratio curve (the paper's value reflects typical
    features, not the one tallest cape).
    """
    yy = np.asarray(y, float) * dw
    rms = np.std(yy)
    amp = 2.0 * np.sqrt(2.0) * rms       # typical peak-to-trough
    lam = characteristic_wavelength(np.asarray(y, float), dw=dw)
    if not np.isfinite(lam) or lam == 0:
        return np.nan
    return amp / lam


if __name__ == "__main__":
    # quick self-test of analytic pieces
    print("ALPHA_MAX = %.3f deg" % np.rad2deg(ALPHA_MAX))
    print("psi(0)   = %.3f" % shoreline_diffusivity_shape(0.0))
    print("psi(42d) = %.4f" % shoreline_diffusivity_shape(np.deg2rad(42.0)))
    print("psi(90d) ->", shoreline_diffusivity_shape(np.deg2rad(89.9)))
    print("K2/K1 =", K2 / K1)
    # transport-formulae maximizing angles (06b Table 1)
    deg = np.linspace(0, 90, 1801)
    print("--- 06b Table 1 maximizing breaking angles (CERC/Kamphuis/Bailard 45, Hyp 90) ---")
    for name in ["CERC", "Kamphuis", "Bailard", "Hypothetical"]:
        q = qs_formula_vs_breaking(name, deg)
        print("  %-12s %.0f deg" % (name, deg[np.nanargmax(q)]))
