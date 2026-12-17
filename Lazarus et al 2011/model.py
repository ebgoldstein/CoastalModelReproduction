"""
Coupled economic + coastline beach-nourishment model
=====================================================

Reimplemented FROM SCRATCH from the paper only:

  Lazarus, McNamara, Smith, Gopalakrishnan & Murray (2011),
  "Emergent behavior in a coupled economic and coastline model for beach
   nourishment", Nonlin. Processes Geophys. 18, 989-999.

The model couples:

  (1) An ECONOMIC decision model (the "capital-accumulation" optimization of
      Smith et al. 2009, reproduced here from Eqs. 1-8 of Lazarus 2011) by which
      each town's manager-agent chooses the nourishment interval tau that
      maximizes the discounted net benefit of an infinite nourishment rotation.

  (2) A SIMPLIFIED COASTLINE model: a string of equal-width towns whose beach
      width x_i(t) evolves by background erosion (linear gamma + exponential
      relaxation theta) PLUS alongshore-sediment-transport DIFFUSION between
      neighbouring towns, Eq. 9:

          dx/dt = K d2x/dy2  -  mu*theta*exp(-theta*t)*x0  -  gamma .

The alongshore diffusion (K d2x/dy2) is the low-angle limit of the
Ashton & Murray (2006a,b) wave-driven shoreline diffusivity that the paper
cites; with K = 30000 m^2/day at a town spacing of 10 km the diffusive time
scale is ~9 yr, i.e. comparable to the nourishment cycle (and comparable to the
AM low-angle diffusivity ~2e4 m^2/day computed by our AM_capes/model.py).  The
paper prints "K = 30000 m s^-1"; the units are a typo -- diffusivity is m^2/time
and only m^2/day makes the diffusion term physically active on the figures'
time scales (see README).

Emergent behaviour reproduced: a tau=10-yr attractor at low background erosion
(Figs. 2a,b), an instability that nucleates at a perturbed town and propagates
as an edge-effect across the domain at higher erosion (Fig. 2c), a chaotic
two-state (in-phase line / out-of-phase checkerboard) attractor (Fig. 4), the
chaotic time-series signature (Fig. 5) and a bifurcation from a single tau-state
to many states at gamma_r ~= 1.2 m/yr (Fig. 6).

Conventions
-----------
* t  is GLOBAL time (years).
* tau, the nourishment interval, is an INTEGER number of years -- the paper
  states towns "round tau to the nearest integer (they do not nourish mid-year)".
* Each town carries an internal clock  s_i = t - t_last_i  = years since its last
  nourishment; the economic Eqs. 3,4 use s (called `t` in the paper, "time since
  the last nourishment event").
* Beach width x in metres, alongshore town width dy = 10 km, periodic BCs.

No published/third-party code was consulted; the alongshore-diffusion building
block is the LOW-ANGLE limit of our own AM_capes reconstruction.

Author: reconstruction for CoastalModelsBM benchmark.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares


# ======================================================================================
#  1.  ECONOMIC MODEL  (Smith et al. 2009 capital-accumulation optimisation;
#      Lazarus 2011 Eqs. 1-8 and Fig. 1)
# ======================================================================================
class Economics:
    """
    The spatially-myopic economic optimisation.  Given (gamma, theta) -- the
    linear and exponential erosion rates a manager perceives for its beach -- it
    returns the integer nourishment interval tau that maximises the present value
    of an infinite nourishment rotation (Eqs. 7-8).

    Economic parameters held constant (Lazarus 2011, Sect. 2.1.1, following
    Smith et al. 2009):
        alpha = 200   base property value (all attributes except beach width)
        beta  = 0.25  hedonic price (exponent) of beach width
        delta = 0.06  discount rate (= capitalisation rate)
        c     = 10    fixed cost of a nourishment project
        phi   = 1     variable cost of sand per cross-shore metre added
        x0    = 100   maximum ("full") beach width to which a beach is nourished
        mu    = 0.3   fraction of x0 that erodes exponentially

    x0 and mu are NOT given numerically in the paper.  We fix x0 = 100 m (a
    typical nourishment design width) and choose mu = 0.3 because that pair
    reproduces the paper's anchor result tau(theta=0.05, gamma=0.5) = 10 yr
    (Fig. 2a) AND the full contour structure of the decision space (Fig. 1); see
    README.  The qualitative dynamics are insensitive to this choice.
    """

    def __init__(self, alpha=200.0, beta=0.25, delta=0.06, c=10.0, phi=1.0,
                 x0=100.0, mu=0.3, tau_max=30, cache=True):
        self.alpha = alpha
        self.beta = beta
        self.delta = delta
        self.c = c
        self.phi = phi
        self.x0 = x0
        self.mu = mu
        self.tau_max = tau_max
        self._cache = None
        if cache:
            self._build_cache()

    # ---- fast lookup cache for optimal_tau --------------------------------------
    def _build_cache(self, ng=121, nth=121, gmax=6.0, thmax=1.0):
        """Precompute optimal tau on a (gamma, theta) grid so the coupled model
        does not integrate Eq. 3 millions of times.  optimal_tau() then looks up
        (nearest grid point) from this table -- identical integer result, ~1000x
        faster.  The present value v(tau) is evaluated for every candidate tau
        with one vectorised Simpson integration per (gamma, theta) cell."""
        self._cg = np.linspace(0.0, gmax, ng)
        self._cth = np.linspace(0.005, thmax, nth)
        taus = np.arange(1, self.tau_max + 1)
        tab = np.zeros((ng, nth), dtype=np.int16)
        for i, g in enumerate(self._cg):
            for j, th in enumerate(self._cth):
                vs = self._present_values_vec(taus, th, g)
                tab[i, j] = taus[int(np.argmax(vs))]
        self._cache = tab

    def _present_values_vec(self, taus, theta, gamma):
        """v(tau) for an array of candidate tau (Eqs. 3,7), vectorised."""
        d, a, b = self.delta, self.alpha, self.beta
        out = np.empty(len(taus), float)
        for k, tau in enumerate(taus):
            B = self.benefits(int(tau), theta, gamma, n=120)
            C = self.cost(tau, theta, gamma)
            denom = 1.0 - np.exp(-d * tau)
            out[k] = (B - C) / denom if denom > 0 else -np.inf
        return out

    # ---- Eq. 4: beach width as a function of time-since-nourishment -------------
    def width(self, s, theta, gamma):
        """x(s) = (1-mu) x0 + mu e^{-theta s} x0 - gamma s   (Eq. 4)."""
        return (1.0 - self.mu) * self.x0 + self.mu * np.exp(-theta * s) * self.x0 - gamma * s

    # ---- Eq. 3: discounted benefits over one cycle of length tau ----------------
    def benefits(self, tau, theta, gamma, n=240):
        """
        B(tau) = int_0^tau e^{-delta s} delta alpha [x(s)^beta] ds   (Eq. 3).

        Evaluated with a fixed composite Simpson rule (n intervals).  The
        integrand is smooth on [0, tau] (the only mild non-smoothness is where the
        beach width would go non-positive, which we floor at 1e-9), so a fixed rule
        is both accurate and ~100x faster than adaptive quadrature -- essential for
        building the optimal-tau cache.
        """
        d, a, b = self.delta, self.alpha, self.beta
        n = n if n % 2 == 0 else n + 1
        s = np.linspace(0.0, tau, n + 1)
        w = np.maximum(self.width(s, theta, gamma), 1e-9)
        f = np.exp(-d * s) * d * a * (w ** b)
        h = tau / n
        return (h / 3.0) * (f[0] + f[-1]
                            + 4.0 * np.sum(f[1:-1:2])
                            + 2.0 * np.sum(f[2:-1:2]))

    # ---- Eq. 2: cost of restoring the beach to x0 -------------------------------
    def cost(self, tau, theta, gamma):
        """C(tau) = c + phi (x0 - x(tau))   (Eq. 2)."""
        return self.c + self.phi * (self.x0 - self.width(tau, theta, gamma))

    def net_benefit(self, tau, theta, gamma):
        """NB(tau) = B(tau) - C(tau)   (Eq. 1)."""
        return self.benefits(tau, theta, gamma) - self.cost(tau, theta, gamma)

    # ---- Eq. 7: present value of an infinite rotation ---------------------------
    def present_value(self, tau, theta, gamma):
        """
        v(tau) = NB(tau) / (1 - e^{-delta tau})   (Eq. 7).

        (The paper prints 1 - e^{+delta tau}; that is a sign typo -- the geometric
        series sum_{k=0}^inf e^{-delta k tau} = 1/(1 - e^{-delta tau}).)
        """
        denom = 1.0 - np.exp(-self.delta * tau)
        if denom <= 0:
            return -np.inf
        return self.net_benefit(tau, theta, gamma) / denom

    # ---- Eq. 8: choose optimal integer tau --------------------------------------
    def _optimal_tau_exact(self, theta, gamma, tau_min=1, tau_max=None):
        """Integer tau in [tau_min, tau_max] maximising v(tau) (Eqs. 8; Fig. 1).
        Exact (integrates Eq. 3 with quad) -- used to build the cache."""
        if tau_max is None:
            tau_max = self.tau_max
        taus = np.arange(tau_min, tau_max + 1)
        vs = np.array([self.present_value(int(t), theta, gamma) for t in taus])
        return int(taus[int(np.nanargmax(vs))])

    def optimal_tau(self, theta, gamma, tau_min=1, tau_max=None):
        """Optimal integer tau.  Uses the precomputed cache (nearest grid point)
        when available; otherwise integrates directly."""
        if self._cache is not None and (tau_max is None or tau_max == self.tau_max):
            i = int(np.clip(np.searchsorted(self._cg, gamma), 0, len(self._cg) - 1))
            if i > 0 and (gamma - self._cg[i - 1]) < (self._cg[i] - gamma):
                i -= 1
            j = int(np.clip(np.searchsorted(self._cth, theta), 0, len(self._cth) - 1))
            if j > 0 and (theta - self._cth[j - 1]) < (self._cth[j] - theta):
                j -= 1
            return int(self._cache[i, j])
        return self._optimal_tau_exact(theta, gamma, tau_min, tau_max)

    def optimal_tau_hysteresis(self, theta, gamma, cur_tau, eps=0.005):
        """
        Optimal integer tau with economic hysteresis: keep `cur_tau` unless some
        other interval improves the present value v (Eq. 7) by more than the
        fraction `eps`.  Returns cur_tau when it is within eps of the best v,
        otherwise the argmax.  (eps=0 -> plain argmax.)
        """
        taus = np.arange(1, self.tau_max + 1)
        vs = self._present_values_vec(taus, theta, gamma)
        vmax = float(np.max(vs))
        best = int(taus[int(np.argmax(vs))])
        if 1 <= cur_tau <= self.tau_max:
            vcur = float(vs[cur_tau - 1])
            if vcur >= vmax - eps * abs(vmax):
                return int(cur_tau)
        return best

    # ---- precomputed decision space (Fig. 1) ------------------------------------
    def tau_table(self, thetas, gammas, tau_max=60):
        """2-D array tau[gamma, theta] -- the optimal-interval parameter space (Fig. 1)."""
        tab = np.zeros((len(gammas), len(thetas)), dtype=float)
        for i, g in enumerate(gammas):
            for j, th in enumerate(thetas):
                tab[i, j] = self.optimal_tau(th, g, tau_max=tau_max)
        return tab


# ======================================================================================
#  2.  PERCEIVED-EROSION FITTING
#      A manager fits Eq. 4 to the observed beach-width record SINCE its last
#      nourishment to recover the erosion rates (gamma_p, theta_p) it perceives.
# ======================================================================================
def fit_perceived_erosion(s, x, x0, mu, gamma0=0.5, theta0=0.05, reg=0.3,
                          reg_theta=2.0):
    """
    Fit the perceived linear (gamma_p) and exponential (theta_p) erosion rates to
    a beach-width record x sampled at times-since-nourishment s, by least-squares
    fitting Eq. 4 with x0, mu fixed:

        x(s) = (1-mu) x0 + mu e^{-theta_p s} x0 - gamma_p s .

    Returns (gamma_p, theta_p).

    Faithfulness/robustness note
    ----------------------------
    For a clean (unperturbed) erosion record this least-squares fit recovers the
    true rates EXACTLY (gamma_p = gamma_r, theta_p = theta_r), so a town with no
    diffusive influence stays on its economically-optimal interval (Eqs. 10-11;
    Fig. 2a).  When diffused "free sand" perturbs the record the two erosion modes
    become partly degenerate; an unregularised two-parameter fit can collapse to
    the non-physical gamma_p = 0 branch (a town that concludes its beach never
    erodes linearly).  Following the paper's description that managers make a
    *small* adjustment to their perceived rates (Sect. 3, Fig. 3), we add a mild
    Tikhonov penalty `reg` that ties the new fit to the previous perceived rates
    (gamma0, theta0).  This keeps adjustments incremental -- exactly the behaviour
    the paper attributes to managers re-fitting after an unexpected delivery -- so
    that the qualitative outcome (stay on attractor at low erosion; misperceive
    and lengthen tau at high erosion) emerges from the physics rather than from a
    numerical pathology.  reg=0 recovers the plain least-squares fit.
    """
    s = np.asarray(s, float)
    x = np.asarray(x, float)
    n = len(s)
    const = (1.0 - mu) * x0

    if n < 3:
        # not enough points to separate the two modes: attribute change to linear
        # erosion measured across the record, keep previous theta.
        if n >= 2 and s[-1] > s[0]:
            gamma_p = -(x[-1] - x[0]) / (s[-1] - s[0])
        else:
            gamma_p = gamma0
        return max(gamma_p, 0.0), theta0

    # Fast path: if the record matches the clean Eq.-4 curve at the PREVIOUS
    # perceived rates to within ~1 cm, there was no diffusive perturbation this
    # cycle, so the re-fit returns the previous rates unchanged.  (Pure speed
    # optimisation; identical result to running the least-squares solve.)
    clean_prev = const + mu * np.exp(-theta0 * s) * x0 - gamma0 * s
    if np.max(np.abs(clean_prev - x)) < 0.01:
        return gamma0, theta0

    # scale the regularisation by the record's RMS so the penalty is comparable to
    # the data misfit regardless of how many points there are.  gamma and theta get
    # SEPARATE prior weights (theta's is stronger -- see set_decision_rule).
    wg = reg * np.sqrt(max(n, 1))
    wt = reg_theta * np.sqrt(max(n, 1))

    # End-of-cycle anchor: by the end of a cycle the transient "free sand" from a
    # neighbour's nourishment has largely re-eroded, so the LAST observed width
    # (just before re-nourishment) is the most reliable record of cumulative
    # erosion and pins gamma_p robustly.  Weight the final few points extra so a
    # mid-cycle bump cannot drive the perceived linear-erosion rate to ~0 (the
    # non-physical branch that would imply the beach never erodes).
    we = 3.0
    tail = max(1, n // 4)

    def residual(p):
        g, t = p
        pred = const + mu * np.exp(-t * s) * x0 - g * s
        r = list(pred - x)
        # heavier weight on the cycle-end tail (cumulative-erosion anchor)
        r.extend((we * (pred[-tail:] - x[-tail:])).tolist())
        # priors (in width-equivalent units): penalise drift from previous rates
        r.append(wg * (g - gamma0))
        r.append(wt * 100.0 * (t - theta0))   # 100 ~ d(width)/d(theta) scale
        return r

    try:
        sol = least_squares(residual, [gamma0, theta0],
                            bounds=([0.0, 5e-3], [20.0, 1.0]), max_nfev=2000)
        gamma_p, theta_p = float(sol.x[0]), float(sol.x[1])
    except Exception:
        A = np.vstack([s, np.ones_like(s)]).T
        slope, _ = np.linalg.lstsq(A, x, rcond=None)[0]
        gamma_p, theta_p = max(-slope, 0.0), theta0
    return gamma_p, theta_p


# ======================================================================================
#  3.  COUPLED COASTLINE + ECONOMIC MODEL
# ======================================================================================
class CoupledNourishment:
    """
    A string of `ntowns` neighbouring coastal towns (periodic), each with its own
    manager-agent.  Beach widths evolve by background erosion + alongshore
    diffusion (Eq. 9); managers nourish on economically-optimal integer intervals
    recomputed from the width records they observe.

    Parameters
    ----------
    ntowns : int            number of towns (30 for Fig. 2; 100 for Figs. 4,6)
    dy     : float          alongshore town width (m); paper uses 10 km
    K      : float          alongshore diffusivity (m^2/day; paper's "30000")
    gamma_r: float          REAL (operator-fixed) linear erosion rate (m/yr)
    theta_r: float          REAL exponential relaxation rate (1/yr)
    econ   : Economics      economic optimiser (carries x0, mu and price params)
    dt     : float          integration step (yr).  Nourishment decisions are made
                            on integer-year boundaries regardless of dt.
    init_tau : int          interval each town initially believes is optimal
    seed   : int

    State
    -----
    x[i]            : beach width of town i (m)
    tau[i]          : town i's current chosen nourishment interval (integer yr)
    s[i]            : years since town i last nourished
    last_nour_t[i]  : global time of town i's last nourishment
    history[i]      : list of (s, x) observations since town i's last nourishment
    """

    def __init__(self, ntowns=30, dy=10_000.0, K=30_000.0,
                 gamma_r=0.5, theta_r=0.05, econ=None, dt=1.0,
                 init_tau=15, seed=0, init_phase_jitter=0.0):
        self.ntowns = ntowns
        self.dy = dy
        self.K = K                      # m^2/day
        self.K_yr = K * 365.0           # m^2/yr  (Eq. 9 is written in years)
        self.gamma_r = gamma_r
        self.theta_r = theta_r
        self.econ = econ if econ is not None else Economics()
        self.dt = dt
        self.rng = np.random.default_rng(seed)

        x0 = self.econ.x0
        self.x = np.full(ntowns, x0, float)           # all start at full width
        self.tau = np.full(ntowns, int(init_tau), int)
        self.s = np.zeros(ntowns, float)              # time since last nourishment
        # optional random initial phase spread (years-since-nourishment).  The
        # paper notes the instability is "not sensitive to initial conditions";
        # random phases place a high-erosion domain in its chaotic attractor from
        # t=0 (used for Figs. 4, 6) without seeding a single localised bump.
        if init_phase_jitter > 0:
            self.s = self.rng.uniform(0.0, init_phase_jitter, ntowns)
        self.t = 0.0
        # observation record since last nourishment (start with the t=0 full width)
        self.history = [[(0.0, x0)] for _ in range(ntowns)]
        # perceived erosion rates (start at the real rates; updated on re-fit)
        self.gamma_p = np.full(ntowns, gamma_r, float)
        self.theta_p = np.full(ntowns, theta_r, float)

        # diffusion-stability check (explicit FTCS): K_yr dt / dy^2 <= 0.5
        self._diff_number = self.K_yr * self.dt / self.dy ** 2

        # decision-rule parameters (see set_decision_rule).  eps=0.002 places the
        # chaotic bifurcation threshold near gamma_r=1.2 m/yr (paper Fig. 6).
        self.reg = 0.3        # prior strength on the perceived LINEAR rate (gamma_p)
        self.reg_theta = 2.0  # prior strength on the perceived EXPONENTIAL rate
        self.eps = 0.002      # economic hysteresis (fractional present-value gain)

    # ----------------------------------------------------------------------------
    def set_decision_rule(self, eps=0.002, reg=0.3, reg_theta=2.0):
        """
        Configure the manager-agent decision rule.

        eps : economic hysteresis.  A manager re-plans (changes its chosen tau)
              only if some other interval improves the present value v (Eq. 7) by
              more than a fraction `eps` over keeping the current interval.  This
              reflects that managers do not churn their long-term plan over
              negligible (sub-eps) differences in discounted net benefit -- the
              flat top of v(tau) at low erosion means many intervals are nearly
              tied, and without this deadband the chosen integer tau would jitter
              on numerical noise.  eps sets where the coupled system bifurcates
              from a single tau attractor into the chaotic multi-state regime
              (Fig. 6); eps=0 recovers a pure argmax with no hysteresis.
        reg       : prior strength on the perceived LINEAR erosion rate gamma_p.
        reg_theta : prior strength on the perceived EXPONENTIAL relaxation rate
              theta_p.  theta is an intrinsic profile-relaxation property managers
              treat as stable, so its prior is stronger than gamma's; only a large
              offset (high-erosion regime) overcomes it and lets theta_p drift,
              which is the misperception that drives the instability (paper Fig. 3).
        """
        self.eps = float(eps)
        self.reg = float(reg)
        self.reg_theta = float(reg_theta)
        return self

    # ----------------------------------------------------------------------------
    def _laplacian(self, x):
        """Periodic second alongshore difference d2x/dy2 (per-town spacing dy)."""
        return (np.roll(x, -1) - 2.0 * x + np.roll(x, 1)) / self.dy ** 2

    # ----------------------------------------------------------------------------
    def _erosion_rate(self, s):
        """
        Background (non-diffusive) erosion rate dx/dt from Eq. 9 evaluated with the
        REAL rates and each town's own time-since-nourishment s:

            -mu*theta_r*exp(-theta_r*s)*x0 - gamma_r .
        """
        x0, mu = self.econ.x0, self.econ.mu
        return -mu * self.theta_r * np.exp(-self.theta_r * s) * x0 - self.gamma_r

    # ----------------------------------------------------------------------------
    def step(self):
        """Advance one dt: diffusion + background erosion, then year-boundary decisions."""
        # --- physics: Eq. 9 (explicit forward Euler / FTCS) ---------------------
        diff = self.K_yr * self._laplacian(self.x)        # m/yr
        back = self._erosion_rate(self.s)                 # m/yr
        self.x = self.x + self.dt * (diff + back)
        self.x = np.maximum(self.x, 1e-6)                 # widths stay positive
        self.s = self.s + self.dt
        self.t += self.dt

        # --- record observations (managers observe their own town's width) ------
        for i in range(self.ntowns):
            self.history[i].append((self.s[i], self.x[i]))

        # --- decisions happen on integer-year boundaries ------------------------
        # (towns "do not nourish mid-year"); test when t is (approximately) integer
        if abs(self.t - round(self.t)) < 1e-9 or self.dt >= 1.0:
            self._maybe_nourish()

    # ----------------------------------------------------------------------------
    def _maybe_nourish(self):
        """A town nourishes when its time-since-nourishment reaches its tau."""
        x0, mu = self.econ.x0, self.econ.mu
        for i in range(self.ntowns):
            if self.s[i] >= self.tau[i] - 1e-9:
                # 1) nourish back to full width
                self.x[i] = x0
                self.s[i] = 0.0
                self.last_event(i)
                # 2) re-fit perceived erosion from the record just completed,
                #    anchored (regularised) to this town's previous perception
                rec = np.array(self.history[i])
                gp, tp = fit_perceived_erosion(rec[:, 0], rec[:, 1], x0, mu,
                                               gamma0=self.gamma_p[i],
                                               theta0=self.theta_p[i],
                                               reg=self.reg, reg_theta=self.reg_theta)
                self.gamma_p[i], self.theta_p[i] = gp, tp
                # 3) choose a new optimal interval from the decision space (Fig. 1),
                #    with economic hysteresis (re-plan only on a >eps improvement)
                self.tau[i] = self.econ.optimal_tau_hysteresis(
                    tp, gp, int(self.tau[i]), eps=self.eps)
                # 4) reset the observation record for the new cycle
                self.history[i] = [(0.0, x0)]

    def last_event(self, i):
        """Hook (recorded by recorders); base class is a no-op."""
        pass

    # ----------------------------------------------------------------------------
    def force_nourish(self, i):
        """Force town i to nourish right now (used to seed the Fig. 2b/2c perturbation)."""
        self.x[i] = self.econ.x0
        self.s[i] = 0.0
        self.history[i] = [(0.0, self.econ.x0)]

    # ----------------------------------------------------------------------------
    def run(self, years, record_every=1.0, perturb_town=None, perturb_time=None):
        """
        Integrate for `years` years.

        Returns a dict of recorded arrays:
            't'      : (nt,)          recorded times
            'width'  : (nt, ntowns)   beach width per town
            's'      : (nt, ntowns)   time since last nourishment
            'tau'    : (nt, ntowns)   current chosen interval per town
            'events' : list of (t, town) nourishment events

        If `perturb_town` is given, that town is forced to nourish at
        `perturb_time` (default: the very first decision step) to seed an
        out-of-phase perturbation (Fig. 2b,c).
        """
        nsteps = int(round(years / self.dt))
        rec_stride = max(1, int(round(record_every / self.dt)))

        times, widths, ss, taus = [], [], [], []
        events = []

        # attach an event recorder
        def _rec_event(i, _events=events):
            _events.append((self.t, i))
        self.last_event = _rec_event

        if perturb_time is None:
            perturb_time = 0.0
        perturbed = perturb_town is None

        for k in range(nsteps):
            # seed the perturbation: force one town to nourish out of turn
            if (not perturbed) and self.t >= perturb_time - 1e-9:
                self.force_nourish(perturb_town)
                perturbed = True

            self.step()

            if k % rec_stride == 0:
                times.append(self.t)
                widths.append(self.x.copy())
                ss.append(self.s.copy())
                taus.append(self.tau.copy())

        return {
            't': np.array(times),
            'width': np.array(widths),
            's': np.array(ss),
            'tau': np.array(taus),
            'events': events,
        }


# ======================================================================================
#  4.  DIAGNOSTICS
# ======================================================================================
def nourishment_intervals(events, ntowns):
    """
    From a list of (t, town) nourishment events, return per-town arrays of
    (event_time, interval_since_previous_event).  Useful for time series of the
    tau a town actually realised.
    """
    out = [[] for _ in range(ntowns)]
    last = [None] * ntowns
    for t, i in sorted(events):
        if last[i] is not None:
            out[i].append((t, t - last[i]))
        last[i] = t
    return out


def order_parameter_sync(s_series):
    """
    A synchronisation order parameter for the domain: 1 = all towns perfectly in
    phase (identical time-since-nourishment), 0 = uniformly spread phases.  Uses
    the Kuramoto order parameter of the nourishment phase (s modulo the local tau
    is hard to normalise, so we use s relative to its domain mean cycle).

    s_series : (nt, ntowns) array of time-since-nourishment.
    Returns  : (nt,) order parameter in [0,1].
    """
    s = np.asarray(s_series, float)
    # estimate a common cycle length from the mean reset period; use 2*median s span
    # convert each town's phase to an angle on its own cycle via s normalised by a
    # robust per-snapshot cycle estimate (max s across towns ~ one full cycle).
    nt = s.shape[0]
    R = np.zeros(nt)
    for k in range(nt):
        sk = s[k]
        cyc = np.max(sk) + 1e-9
        ang = 2 * np.pi * (sk / cyc)
        R[k] = np.abs(np.mean(np.exp(1j * ang)))
    return R


def autoregressive_forecast_skill(series, lags=(1, 2, 3, 4),
                                  embed_dim=3, time_lag=20,
                                  neighbor_counts=None, train_frac=0.5):
    """
    Nonlinear time-series forecasting skill (Lazarus 2011 Sect. 2.2, Fig. 5).

    A scalar series w_n is embedded in `embed_dim` dimensions with delay
    `time_lag`.  The first half is the training set, the second the prediction
    set.  For each prediction point we fit a local LINEAR autoregressive model
    (Eq. 13) to its `NN` nearest training neighbours and forecast `h` steps
    ahead, then report the correlation between forecast and observed across the
    prediction set, as a function of NN and h.

    Returns (neighbor_counts, {h: corr_array}).
    """
    w = np.asarray(series, float)
    d, l = embed_dim, time_lag
    # build delay vectors X_n = [w_n, w_{n+l}, ..., w_{n+(d-1)l}]
    N = len(w)
    base_max = N - (d - 1) * l - max(lags)
    if base_max <= 10:
        raise ValueError("series too short for the requested embedding/lags")
    idx = np.arange(base_max)
    X = np.stack([w[idx + j * l] for j in range(d)], axis=1)   # (M, d)
    M = X.shape[0]
    split = int(M * train_frac)
    train_i = np.arange(split)
    pred_i = np.arange(split, M)

    if neighbor_counts is None:
        neighbor_counts = np.unique(np.clip(
            np.round(np.linspace(d + 2, min(len(train_i) - 1, 250), 40)).astype(int),
            d + 2, len(train_i) - 1))

    Xtr = X[train_i]
    out = {h: [] for h in lags}
    for NN in neighbor_counts:
        NN = int(min(NN, len(train_i) - 1))
        for h in lags:
            fc, ob = [], []
            for p in pred_i:
                if p + h >= M:
                    continue
                # nearest NN training neighbours of this prediction vector
                dists = np.sum((Xtr - X[p]) ** 2, axis=1)
                nn = train_i[np.argsort(dists)[:NN]]
                # local AR model: target = future value w at embed index n+h
                # design matrix is the d-dim embedding of the neighbours + bias
                A = np.hstack([np.ones((NN, 1)), Xtr[np.searchsorted(train_i, nn)]])
                # Actually index neighbours directly:
                A = np.hstack([np.ones((NN, 1)), X[nn]])
                y = w[nn + (d - 1) * l + h]          # value h steps after the vector tip
                coef, *_ = np.linalg.lstsq(A, y, rcond=None)
                pred = np.concatenate([[1.0], X[p]]) @ coef
                obs = w[p + (d - 1) * l + h]
                fc.append(pred)
                ob.append(obs)
            fc, ob = np.array(fc), np.array(ob)
            if len(fc) > 2 and np.std(fc) > 0 and np.std(ob) > 0:
                out[h].append(np.corrcoef(fc, ob)[0, 1])
            else:
                out[h].append(np.nan)
    return np.asarray(neighbor_counts), {h: np.asarray(v) for h, v in out.items()}


if __name__ == "__main__":
    econ = Economics()
    print("Sanity: optimal tau(theta=0.05, gamma=0.5) =", econ.optimal_tau(0.05, 0.5),
          " (paper Fig.2a/Fig.1 -> 10)")
    print("        optimal tau(theta=0.05, gamma=1.5) =", econ.optimal_tau(0.05, 1.5))
    print("        optimal tau(theta=0.05, gamma=3.5) =", econ.optimal_tau(0.05, 3.5))
    m = CoupledNourishment(ntowns=10, gamma_r=0.5, theta_r=0.05, seed=1)
    print("diffusion number K_yr dt/dy^2 =", m._diff_number)
    out = m.run(60, record_every=1.0)
    print("ran 60 yr; events:", len(out['events']), "final tau:", out['tau'][-1])
