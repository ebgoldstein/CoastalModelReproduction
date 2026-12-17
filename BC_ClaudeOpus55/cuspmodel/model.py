"""Driver for the cellular beach-cusp model (single-grain baseline).

Defaults are the standard run of Coco, Huntley & O'Hare (2000), which is also the
run of Werner & Fink (1993, Fig. 2): 0.1 m cells, a 10 degree plane beach with no
imposed perturbation, a seaward "surf" strip, one water particle per three
alongshore grid points launched at 2.48-2.50 m/s (swash excursion 1.8 m) with
+/-0.1 m/s alongshore, cubic transport law, 5 x 5 plane-fit smoothing and a 30
degree angle of repose.

Where the two papers leave a rule open, or disagree, this is what is done (the
report shows what each choice does to the published figures):

  smoothing        Each time a particle's exchange point moves onto a new cell, the
                   5 x 5 patch round it is re-graded to its best-fit plane (Werner &
                   Fink: "smoothed by rearranging the sediment slabs to minimize
                   local variation from a plane ... each time it moves over a new
                   cell"; Coco et al. smooth "at each time step", the same thing if
                   a step is one cell). Formation time, relief and horn count then do not
                   depend on the time step up to one cell per step; the swash-zone
                   sediment gain still changes by 10 to 20 %.
  alpha            0.0117 s^2/m, used as a flux coefficient: capacity = 1.5 alpha v^2 =
                   0.0176 v^2, so that on the plane beach a particle lays down a 6 mm
                   layer per cell on run-up and removes it on run-down (Werner & Fink,
                   Fig. 2 caption). The factor 1.5 between flux and capacity
                   coefficients is this implementation's (Params.cs). Coco et al.
                   tested 0.007-0.02 without giving the conversion.
  capacity cap     The carrying capacity never exceeds the value it has at the base
                   of the swash zone. Neither paper states this (Werner & Fink's
                   "maximum value at the bottom of the swash zone" describes the ramp
                   in the strip). Without the cap, particles that return faster than
                   they were launched export sediment from the swash zone in long
                   runs, against Coco et al.'s statement that the swash zone accretes.
  surf strip       Its landward edge is a fixed distance from the grid edge and its
                   capacity is linear in that distance (Werner & Fink: an edge at a
                   set bed elevation and capacity linear in elevation; that variant
                   is surf_mode = 3 and is unstable here).
  exchange point   In the swash zone each bed change is applied where the particle
                   would be 0.06 s later (lag_time): 1.5 cells downstream at launch
                   speed, falling to nothing at the run-up limit. Neither paper says
                   this: Werner & Fink deposit "in the cell they occupy". It was
                   fitted to the swash-zone accretion of Coco et al., Fig. 5;
                   lag_time = 0 gives the literal Werner & Fink rule.
  launch           Alongshore launch positions are independent random draws each
                   cycle (Coco et al.: particles at every third grid point, starting
                   position random each cycle; launch="comb" gives that reading).

Not included: the 0.5 mm sediment slabs and the particle-concentration force of
Werner & Fink (pressure_radius gives the simpler surrogate Coco et al. tested).
"""
from dataclasses import dataclass, asdict, replace
import numpy as np

from . import core
from . import diagnostics as dg

SMOOTH_MODES = {"plane": 0, "constant": 1, "pyramid": 2, "relax": 3}


@dataclass
class Params:
    # --- grid
    nx: int = 65                 # cross-shore cells
    ny: int = 450                # alongshore cells (periodic)
    dx: float = 0.1              # cell size (m)
    slope_deg: float = 10.0      # initial plane-beach slope
    x_swash: float = 3.0         # width of the seaward surf strip (m); swash zone lies landward
    # --- forcing
    u0: float = 2.5              # nominal cross-shore launch speed (m/s)
    u_rand: float = 0.008        # launch speed drawn uniformly from u0 * [1 - u_rand, 1]
    u_rand_sym: bool = False     # True: launch speed uniform in u0 * [1 - u_rand, 1 + u_rand] instead
    v_rand: float = 0.1          # alongshore launch speed uniform in [-v_rand, +v_rand] (m/s)
    v_mean: float = 0.0          # mean alongshore launch speed (oblique approach)
    particle_spacing: float = 3  # one particle per this many alongshore grid points
    launch: str = "random"       # "random" positions, or "comb" (regular spacing, random offset)
    pressure_radius: float = 0.0 # > 0: a swash particle heading alongshore toward another one closer than this (m)
                                 # reverses its alongshore velocity (pressure-gradient surrogate of Coco et al. 2000)
    # --- dynamics
    g: float = 9.81
    dt: float = 0.0              # time step (s); 0 -> dx / u0, i.e. one cell per step at launch speed
    # --- sediment
    alpha: float = 0.0117        # transport coefficient (s^2/m) in q = alpha v^exponent; this value makes one
                                 # particle lay down 6 mm per cell on run-up (Werner & Fink 1993, Fig. 2 caption)
    exponent: float = 3.0        # transport-law exponent a; capacity ~ v^(a-1)
    footprint_R: int = 2         # half-width of the smoothing footprint (2 -> 5 x 5 cells)
    smoothing: str = "relax"     # "relax" (diffusive plane fit), "plane" (fill lows / shave highs), "constant", "pyramid"
    theta: float = 1.0           # "relax" smoothing: fraction of the departure from the best-fit plane removed per visit
    smooth_every_step: bool = False  # re-grade the patch at every time step instead of once per new cell
    repose_deg: float = 30.0     # angle of repose; 0 disables the check
    lag_time: float = -1.0       # in the swash zone each bed change is applied where the step mid-point would be
                                 # this many seconds later at the particle's velocity; 0 = no downstream shift
                                 # (Werner & Fink's "cell they occupy"); negative = 1.5 dx / u0 (one and a half
                                 # cells at launch speed), fitted to Fig. 5 of Coco et al. (2000)
    cap_limit: bool = True       # the carrying capacity never exceeds the maximum it has at the base of the swash zone
    surf_mode: int = 0           # surf-strip capacity: 0 initial plane, 1 evolving bed (both continuous at the
                                 # junction), 2 fixed coefficient times evolving bed elevation (mismatch at junction),
                                 # 3 evolving bed with the swash edge at a bed elevation (Werner & Fink; unstable)
    surf_factor: float = 1.0     # mode 2: strip capacity at the junction relative to the nominal swash capacity
    # --- cycle length
    cycle_factor: float = 0.0    # cycle lasts this multiple of the plane-beach round-trip time; 0 = until all return
    drop_on_cutoff: bool = True  # particles cut off at the end of a cycle drop their load in place
    # --- misc
    seed: int = 0
    max_steps: int = 20000

    @property
    def sin_beta(self):
        return float(np.sin(np.radians(self.slope_deg)))

    @property
    def tan_beta(self):
        return float(np.tan(np.radians(self.slope_deg)))

    @property
    def swash_excursion(self):
        """Frictionless run-up distance above the base of the swash zone, u0^2 / (2 g sin(beta))."""
        return self.u0 ** 2 / (2.0 * self.g * self.sin_beta)

    @property
    def swash_period(self):
        return 2.0 * self.u0 / (self.g * self.sin_beta)

    @property
    def cs(self):
        """Capacity coefficient: bed change per particle step is cs * d(|v|^(a-1)).

        From q = alpha v^a and the time dx/v a particle takes to cross a cell,
        dh = dq (dx/v) / dx = alpha d(v^a) / v = alpha a/(a-1) d(v^(a-1)).
        """
        a = self.exponent
        return self.alpha * a / (a - 1.0) if a > 1.0 else 0.0

    @property
    def round_trip_time(self):
        """Launch-to-exit time of a particle on the initial plane beach (surf strip both ways + swash)."""
        return 2.0 * self.x_swash / self.u0 + self.swash_period

    @property
    def steps_per_cycle(self):
        if self.cycle_factor <= 0:
            return self.max_steps
        return int(np.ceil(self.cycle_factor * self.round_trip_time / self.time_step))

    @property
    def lag(self):
        return self.lag_time if self.lag_time >= 0 else 1.5 * self.dx / self.u0

    @property
    def time_step(self):
        return self.dt if self.dt > 0 else self.dx / self.u0

    def with_(self, **kw):
        return replace(self, **kw)


class CuspModel:
    """Single-grain cellular beach-cusp model."""

    def __init__(self, params=None, h0=None, **kw):
        p = params if params is not None else Params()
        if kw:
            p = replace(p, **kw)
        if p.footprint_R > 5 or 2 * p.footprint_R + 1 > p.ny:
            raise ValueError("footprint_R must be <= 5 and the footprint narrower than the grid")
        self.p = p
        self.rng = np.random.default_rng(p.seed)
        self.x = (np.arange(p.nx) + 0.5) * p.dx
        self.y = (np.arange(p.ny) + 0.5) * p.dx
        self.h_plane = (self.x * p.tan_beta)[:, None] * np.ones((1, p.ny))
        self.h = self.h_plane.copy() if h0 is None else np.array(h0, dtype=float)
        self.h_initial = self.h.copy()
        self.cycle = 0
        self.n_particles = max(int(round(p.ny / p.particle_spacing)), 1)
        self.h_ref = p.x_swash * p.tan_beta
        self.surf_cap0 = p.surf_factor * (p.cs * p.u0 ** (p.exponent - 1.0) if p.exponent > 1.0 else 0.0)
        self.history = []
        self.n_cut_total = 0
        self.last_cut = 0
        self._acc = None

    # ------------------------------------------------------------------ forcing
    def _launch(self):
        p = self.p
        n = self.n_particles
        Ly = p.ny * p.dx
        if p.launch == "comb":
            # regular spacing, random offset; the update order is shuffled so that the
            # in-order bed update does not favour one alongshore direction
            yp = self.rng.permutation((np.arange(n) * (Ly / n) + self.rng.random() * Ly) % Ly)
        else:
            yp = self.rng.random(n) * Ly
        xp = np.zeros(n)
        if p.u_rand_sym:
            up = p.u0 * (1.0 + p.u_rand * (2.0 * self.rng.random(n) - 1.0))
        else:
            up = p.u0 * (1.0 - p.u_rand * self.rng.random(n))
        vp = p.v_mean + p.v_rand * (2.0 * self.rng.random(n) - 1.0)
        return xp, yp, up, vp

    # ------------------------------------------------------------------ stepping
    def enable_flow_accumulators(self):
        p = self.p
        self._acc = [np.zeros((p.nx, p.ny)) for _ in range(3)]

    def flow_field(self, reset=True):
        """Swash-averaged velocity per cell accumulated since the last reset: (count, <u>, <v>)."""
        n, su, sv = self._acc
        with np.errstate(invalid="ignore", divide="ignore"):
            out = (n.copy(), np.where(n > 0, su / n, 0.0), np.where(n > 0, sv / n, 0.0))
        if reset:
            for a in self._acc:
                a[:] = 0.0
        return out

    def step_cycle(self):
        p = self.p
        xp, yp, up, vp = self._launch()
        load = np.zeros(xp.size)     # particles enter empty and leave empty, so sediment is conserved
                                     # (except with drop_on_cutoff=False, which discards cut-off loads)
        sp2 = up * up + vp * vp
        cref = p.cs * sp2 ** (0.5 * (p.exponent - 1.0)) if p.exponent > 1.0 else np.zeros(xp.size)
        alive = np.ones(xp.size, dtype=np.bool_)
        e = np.empty((0, 0))
        acc = self._acc if self._acc is not None else (e, e, e)
        lim = np.tan(np.radians(p.repose_deg)) * p.dx if p.repose_deg > 0 else 0.0
        ycross = np.full(xp.size, np.nan)
        y_in = (yp + vp * (p.x_swash / up)) % (p.ny * p.dx)     # where each particle enters the swash zone
        steps, n_cut = core.swash_cycle(
            self.h, xp, yp, up, vp, load, cref, alive, ycross,
            p.g, p.dx, p.time_step, p.x_swash, p.cs, p.exponent, self.h_ref, p.cap_limit, p.surf_mode, self.surf_cap0,
            p.footprint_R, SMOOTH_MODES[p.smoothing], p.theta, p.smooth_every_step, lim, p.lag, p.steps_per_cycle, p.drop_on_cutoff,
            p.pressure_radius, acc[0], acc[1], acc[2])
        self.cycle += 1
        self.n_cut_total += n_cut
        self.last_cut = n_cut
        self.last_y_in = y_in
        self.last_y_out = ycross
        return steps

    def run(self, ncycles, record_every=0, callback=None):
        for _ in range(int(ncycles)):
            self.step_cycle()
            if record_every and self.cycle % record_every == 0:
                self.history.append(self.metrics())
            if callback is not None:
                callback(self)
        return self

    # ------------------------------------------------------------------ diagnostics
    @property
    def S(self):
        return self.p.swash_excursion

    def metrics(self):
        p = self.p
        m = dg.cusp_metrics(self.h, p.dx, self.S, x0=p.x_swash)
        m["cycle"] = self.cycle
        m["n_horns"] = len(dg.horn_positions(self.h, p.dx, self.S, p.x_swash))
        m["Qp"] = dg.peakedness(self.h, p.dx, self.S, x0=p.x_swash)
        m["lam_over_S"] = m["lam_fft"] / self.S
        prof = (self.h - self.h_initial).mean(axis=1)
        sw = self.x >= p.x_swash
        m["swash_net"] = float(prof[sw].sum() * p.dx)      # net volume change per m alongshore
        m["surf_net"] = float(prof[~sw].sum() * p.dx)
        m["cut_frac"] = self.last_cut / self.n_particles
        changed = np.where(np.abs(self.h - self.h_initial).max(axis=1) > 1e-6)[0]
        # distance between the most landward cell changed so far and the landward grid edge
        m["landward_margin"] = float((p.nx - 1 - (changed.max() if changed.size else 0)) * p.dx)
        return m

    def params_dict(self):
        d = asdict(self.p)
        d.update(S=self.S, T_swash=self.p.swash_period, n_particles=self.n_particles)
        return d
