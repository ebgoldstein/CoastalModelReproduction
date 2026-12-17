"""
A 0-D / 1-D impulse model of coastal foredune height.

Reproduced from scratch from:
    Goldstein, E. B., and L. J. Moore (2016), "Stability and bistability in a
    one-dimensional model of coastal foredune height", J. Geophys. Res. Earth
    Surf., 121, 964-977, doi:10.1002/2015JF003783.

Model in a nutshell
-------------------
Dunes grow continuously between storms following the Verhulst logistic equation
(eq. 1) and are eroded instantaneously at discrete storm times by a
genetic-programming-derived erosion rule fit to the Long et al. [2014] data
(eq. 2). Combining the analytic logistic solution over one (nondimensional)
storm period with the erosion impulse yields a stroboscopic map (eq. 8) whose
fixed points are the equilibrium dune heights. Stability is classified by the
magnitude of the map derivative at the fixed point.

Nondimensionalization (paper section 2.4):
    D* = D / Dmax          nondimensional dune height
    t* = r t               nondimensional time
    R* = R / Dmax          nondimensional total water level
    S* = S / r             nondimensional storm frequency
The interstorm interval in nondimensional time is 1/S*.

Equations implemented (paper numbering):
    (1)  dD/dt = r D (1 - D/Dmax)
    (3a) logistic solution; growth map f below (also eq. 9)
    (2)/(3b) erosion rule  dD*/D* form -> absolute drop dD* (eq. 6)
    (7)  D*+ = D*- - erosion(D*-)
    (8)  full stroboscopic map  D*_{t+1/S} = stroboscopic_map(D*_t)

All functions are pure and importable.  Run this file directly for a self-check.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np


# ----------------------------------------------------------------------------
# Erosion-rule coefficient sets (paper sections 2.2 / 3.1)
# ----------------------------------------------------------------------------
# Optimized "last cliff" GP solution (eq. 2):       C1 = 8.8, C2 = 4.6
# Upper envelope of Long et al. data (max erosion):  C1 = 6,   C2 = 4
# Lower envelope of Long et al. data (min erosion):  C1 = 32,  C2 = 7
COEFFS = {
    "optimized": (8.8, 4.6),
    "upper": (6.0, 4.0),
    "lower": (32.0, 7.0),
}

# When the upper-envelope parameterization erodes a dune below zero, the paper
# clamps D* to this floor (section 3.1).
DSTAR_FLOOR = 0.01


# ----------------------------------------------------------------------------
# Continuous logistic growth
# ----------------------------------------------------------------------------
def logistic_growth(D0, t, r=1.0, Dmax=1.0):
    """Analytic solution of the logistic equation (eq. 1).

    D(t) = D0 Dmax / (D0 + (Dmax - D0) e^{-r t})
    """
    D0 = np.asarray(D0, float)
    return D0 * Dmax / (D0 + (Dmax - D0) * np.exp(-r * t))


def growth_map(Dstar, Sstar):
    """Nondimensional logistic growth over one storm period 1/S* (eq. 9 / 3a).

    f(D*) = D* / (D* + (1 - D*) e^{-1/S*})
    """
    Dstar = np.asarray(Dstar, float)
    e = np.exp(-1.0 / Sstar)
    return Dstar / (Dstar + (1.0 - Dstar) * e)


# ----------------------------------------------------------------------------
# Storm erosion rule
# ----------------------------------------------------------------------------
def erosion_fraction(RoverD, C1, C2):
    """GP-derived fractional dune erosion dD/D as a function of R/D (eq. 2).

        dD/D = (R/D) / (C1 + (R/D)((R/D) - C2))

    This is the curve plotted in Figure 1.  Used for digitizing/plotting Fig 1.
    """
    x = np.asarray(RoverD, float)
    return x / (C1 + x * (x - C2))


def erosion_drop(Dstar, Rstar, C1, C2, threshold=False):
    """Absolute nondimensional dune-height drop from one storm (eq. 3b / 6).

        dD* = R* / (C1 + (R*/D*)((R*/D*) - C2))

    Note the numerator is R* (not R*/D*): the fractional rule (eq. 2) is
    multiplied by D*, and after substituting R/D = R*/D* the algebra gives a
    numerator of R*.  See eqs. (3b) and (6) of the paper.

    threshold=True implements the Heaviside variant (section 3.2): no erosion
    in the collision regime (R*/D* < 1).
    """
    Dstar = np.asarray(Dstar, float)
    # guard against division by zero for D* == 0
    safe_D = np.where(Dstar <= 0, np.nan, Dstar)
    RoverD = Rstar / safe_D
    drop = Rstar / (C1 + RoverD * (RoverD - C2))
    drop = np.where(Dstar <= 0, 0.0, drop)
    if threshold:
        drop = np.where(RoverD >= 1.0, drop, 0.0)
    return drop


# ----------------------------------------------------------------------------
# Stroboscopic map
# ----------------------------------------------------------------------------
@dataclass
class DuneModel:
    """One-dimensional impulse model of foredune height.

    Parameters
    ----------
    Rstar : nondimensional total water level (R/Dmax)
    Sstar : nondimensional storm frequency (S/r)
    coeffs : "optimized" | "upper" | "lower", or an explicit (C1, C2) tuple
    threshold : use the Heaviside erosion variant (section 3.2)
    floor : if True clamp post-storm D* to DSTAR_FLOOR when it goes <= 0
            (used by the upper-envelope parameterization)
    """
    Rstar: float
    Sstar: float
    coeffs: object = "optimized"
    threshold: bool = False
    floor: bool = False   # only the 'upper' envelope needs the D*=0.01 clamp

    @property
    def C1C2(self):
        if isinstance(self.coeffs, str):
            return COEFFS[self.coeffs]
        return tuple(self.coeffs)

    def step(self, Dstar):
        """Advance the dune height by one storm period (the stroboscopic map, eq. 8).

        D*_{t+1/S} = f(D*_t) - erosion(f(D*_t))
        """
        C1, C2 = self.C1C2
        pre = growth_map(Dstar, self.Sstar)            # immediately pre-storm (eq. 5/9)
        drop = erosion_drop(pre, self.Rstar, C1, C2, threshold=self.threshold)
        post = pre - drop                              # eq. 7
        post = np.maximum(post, DSTAR_FLOOR if self.floor else 0.0)
        post = np.minimum(post, 1.0)
        return post

    # -- helpers ---------------------------------------------------------------
    def iterate(self, D0, n):
        """Iterate the map n times from D0; return the array of post-storm heights
        including the initial value (length n+1)."""
        out = np.empty(n + 1, float)
        out[0] = D0
        D = float(D0)
        for i in range(1, n + 1):
            D = float(self.step(D))
            out[i] = D
        return out

    def attractor(self, D0, n=2000, tol=1e-9):
        """Iterate from D0 to convergence; return the post-storm attractor value."""
        D = float(D0)
        for _ in range(n):
            Dn = float(self.step(D))
            if abs(Dn - D) < tol:
                return Dn
            D = Dn
        return D

    def map_derivative(self, Dstar, h=1e-6):
        """Numerical derivative of the stroboscopic map at Dstar (for stability)."""
        Dstar = float(Dstar)
        hh = h * max(1.0, abs(Dstar))
        lo = max(0.0, Dstar - hh)
        hi = min(1.0, Dstar + hh)
        return (float(self.step(hi)) - float(self.step(lo))) / (hi - lo)


# ----------------------------------------------------------------------------
# Fixed points and stability
# ----------------------------------------------------------------------------
def fixed_points(model: DuneModel, n_grid=4001, tol=1e-7):
    """Find all fixed points D* of the stroboscopic map on [0, 1].

    Solves g(D) = step(D) - D = 0 by scanning a dense grid for sign changes and
    bisecting.  Returns a list of (D*, derivative, stable_bool) sorted by D*.

    A fixed point is stable iff |map'(D*)| < 1.
    """
    grid = np.linspace(0.0, 1.0, n_grid)
    g = model.step(grid) - grid          # vectorized residual
    roots = []

    # interior sign-change roots via bisection
    sign = np.sign(g)
    for i in range(n_grid - 1):
        a, b = grid[i], grid[i + 1]
        ga, gb = g[i], g[i + 1]
        if ga == 0.0:
            roots.append(a)
            continue
        if ga * gb < 0:
            # bisection
            lo, hi, glo = a, b, ga
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                gm = float(model.step(mid)) - mid
                if glo * gm <= 0:
                    hi = mid
                else:
                    lo, glo = mid, gm
            roots.append(0.5 * (lo + hi))

    # Endpoint fixed points.  The interior sign-change scan misses roots that
    # sit exactly on the boundary (g touches 0 without crossing).  D* = 1 is a
    # fixed point whenever the map maps 1 -> 1 (always true here: growth holds
    # at 1 and, e.g. in the threshold model, no erosion occurs).  Likewise the
    # absorbing floor at D* = DSTAR_FLOOR.
    for d in (1.0, DSTAR_FLOOR if model.floor else 0.0):
        if abs(float(model.step(d)) - d) < 1e-6:
            roots.append(d)

    # dedupe
    roots = sorted(roots)
    deduped = []
    for r in roots:
        if not deduped or abs(r - deduped[-1]) > 1e-5:
            deduped.append(r)

    out = []
    for r in deduped:
        deriv = model.map_derivative(r)
        stable = abs(deriv) < 1.0
        out.append((r, deriv, stable))
    return out


def stable_states(model: DuneModel, n_grid=4001):
    """Return sorted list of stable fixed-point D* values."""
    return [fp for (fp, d, s) in fixed_points(model, n_grid=n_grid) if s]


def n_stable_states(model: DuneModel, n_grid=4001):
    """Number of distinct stable attracting states (1 or 2 in this model).

    n_grid controls the density of the fixed-point root scan.  Counting (1 vs 2
    stable states) is robust at a coarser grid than locating the roots precisely,
    so the stability-diagram sweeps pass a smaller n_grid for speed."""
    ss = stable_states(model, n_grid=n_grid)
    # merge near-duplicates
    distinct = []
    for v in sorted(ss):
        if not distinct or abs(v - distinct[-1]) > 1e-3:
            distinct.append(v)
    return len(distinct)


def classify_via_iteration(model: DuneModel, n_init=41, n_iter=4000, tol=1e-4):
    """Alternate, robust route to counting attractors: iterate the map from many
    initial conditions and count the distinct converged values.  Returns the
    sorted list of distinct attractors."""
    finals = []
    for D0 in np.linspace(1e-3, 1.0, n_init):
        finals.append(model.attractor(D0, n=n_iter))
    finals = np.sort(finals)
    distinct = []
    for v in finals:
        if not distinct or abs(v - distinct[-1]) > tol:
            distinct.append(v)
    return distinct


# ----------------------------------------------------------------------------
# Time series (Figures 6 and 7) -- fine-grained continuous growth + storm drops
# ----------------------------------------------------------------------------
def time_series(model: DuneModel, D0, n_storms, n_sub=60):
    """Continuous-time trajectory sampled finer than the storm period.

    Between storms the dune grows by the analytic logistic solution (eq. 3a);
    at each storm time the erosion impulse (eq. 3b/6, threshold optional) is
    applied instantaneously.  Returns (t_star, D_star) arrays suitable for the
    saw-tooth time-series figures.
    """
    C1, C2 = model.C1C2
    period = 1.0 / model.Sstar          # nondimensional interstorm interval
    ts, Ds = [], []
    D = float(D0)
    t = 0.0
    for k in range(n_storms):
        # continuous growth across the interstorm interval
        tau = np.linspace(0.0, period, n_sub)
        Dseg = logistic_growth(D, tau, r=1.0, Dmax=1.0)
        ts.extend(t + tau)
        Ds.extend(Dseg)
        # storm at end of interval: erosion impulse on the pre-storm height
        pre = Dseg[-1]
        drop = float(erosion_drop(pre, model.Rstar, C1, C2, threshold=model.threshold))
        post = pre - drop
        post = max(post, DSTAR_FLOOR if model.floor else 0.0)
        post = min(post, 1.0)
        t = t + period
        ts.append(t)            # vertical drop at storm time
        Ds.append(post)
        D = post
    return np.asarray(ts), np.asarray(Ds)


# ----------------------------------------------------------------------------
# Stability diagram (Figures 3a, 4, 5a)
# ----------------------------------------------------------------------------
def stability_diagram(Sstar_vals, Rstar_vals, coeffs="optimized",
                      threshold=False, floor=None, n_grid=1001):
    """Compute the number of stable states (1 or 2) on an S*-R* grid.

    Returns a 2-D array nstates[i_R, j_S].  floor defaults to True for the
    'upper' coefficient set (per the paper) and False otherwise.  n_grid is the
    fixed-point scan density used per cell; 1001 reliably distinguishes 1 vs 2
    stable states while being several times faster than the 4001 default.
    """
    if floor is None:
        floor = (coeffs == "upper")
    nstates = np.zeros((len(Rstar_vals), len(Sstar_vals)), int)
    for i, R in enumerate(Rstar_vals):
        for j, S in enumerate(Sstar_vals):
            m = DuneModel(Rstar=R, Sstar=S, coeffs=coeffs,
                          threshold=threshold, floor=floor)
            nstates[i, j] = n_stable_states(m, n_grid=n_grid)
    return nstates


def bifurcation_branches(Sstar_vals, Rstar, coeffs="optimized",
                         threshold=False, floor=None):
    """For a fixed R*, return stable and unstable fixed-point branches vs S*.

    Returns dict with keys 'S', 'stable' (list of (S, D) tuples) and
    'unstable' (list of (S, D) tuples) for plotting bifurcation diagrams
    (Figures 3b-d, 5b-d).
    """
    if floor is None:
        floor = (coeffs == "upper")
    stable, unstable, separatrix = [], [], []
    for S in Sstar_vals:
        m = DuneModel(Rstar=Rstar, Sstar=S, coeffs=coeffs,
                      threshold=threshold, floor=floor)
        fps = fixed_points(m)
        st_vals = sorted(fp for fp, d, s in fps if s)
        un_vals = sorted(fp for fp, d, s in fps if not s)
        for fp, deriv, s in fps:
            if s:
                stable.append((S, fp))
            else:
                unstable.append((S, fp))
        # the true separatrix is the unstable root strictly between the lowest
        # and highest stable states (excludes the spurious D*=0 boundary root)
        if len(st_vals) >= 2:
            lo, hi = st_vals[0], st_vals[-1]
            for u in un_vals:
                if lo + 1e-4 < u < hi - 1e-4:
                    separatrix.append((S, u))
    return {"stable": np.array(stable), "unstable": np.array(unstable),
            "separatrix": np.array(separatrix)}


# ----------------------------------------------------------------------------
# Self-check
# ----------------------------------------------------------------------------
if __name__ == "__main__":
    print("Erosion curve peak (optimized C1=8.8,C2=4.6):")
    x = np.linspace(0.01, 4.5, 400)
    y = erosion_fraction(x, 8.8, 4.6)
    print(f"  max dD/D = {y.max():.3f} at R/D = {x[y.argmax()]:.2f}")

    print("\nBasic model fixed points at R*=0.2, S*=3 (bistable region):")
    m = DuneModel(Rstar=0.2, Sstar=3.0, coeffs="optimized")
    for fp, d, s in fixed_points(m):
        print(f"  D*={fp:.4f}  map'={d:+.3f}  {'STABLE' if s else 'unstable'}")
    print("  attractors via iteration:",
          np.round(classify_via_iteration(m), 4))

    print("\nBifurcation onset (basic, R*=0.1): scan S* for appearance of 2 states")
    for S in [0.5, 0.7, 0.75, 0.8, 1.0]:
        m = DuneModel(Rstar=0.1, Sstar=S, coeffs="optimized")
        print(f"  S*={S}: n_stable={n_stable_states(m)}")

    print("\nThreshold model fixed points at R*=0.4, S*=2:")
    m = DuneModel(Rstar=0.4, Sstar=2.0, coeffs="optimized", threshold=True)
    for fp, d, s in fixed_points(m):
        print(f"  D*={fp:.4f}  map'={d:+.3f}  {'STABLE' if s else 'unstable'}")
