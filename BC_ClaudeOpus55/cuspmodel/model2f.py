"""Driver for the two-grain-size (coarse + fine) cellular beach-cusp model."""
from dataclasses import dataclass, asdict, replace
import numpy as np

from . import core2f, strat
from . import diagnostics as dg
from .model import CuspModel, Params, SMOOTH_MODES


@dataclass
class GrainParams:
    """Grain-size rules. The defaults are neutral: the two fractions are passive
    tracers and the bed evolves exactly as in the single-grain model."""
    fc0: float = 0.5           # initial (bulk) coarse fraction of the bed
    fc_noise: float = 0.0      # s.d. of random cell-to-cell variation in initial composition (whole column; clipped to 0-1)
    La: float = 0.02           # active (surface exchange) layer thickness (m)
    dz: float = 0.01           # thickness of a substrate book-keeping layer (m)
    nz: int = 160              # number of substrate layers (stack starts half full)
    # --- size-selective transport
    sel_dep: float = 1.0       # >1: coarse fraction of the load is deposited preferentially
    trap: float = 1.0          # >1: coarse grains are retained by coarse beds (deposition selectivity x trap on a coarse bed)
    mob: float = 1.0           # relative entrainment mobility of coarse grains on a coarse bed
    overpass: float = 1.0      # >1: coarse grains more mobile over fine beds (mobility x overpass on a fine bed)
    f0: float = 0.15           # fines fraction scale of the hiding function
    thr: float = 0.0           # coarse competence threshold as a fraction of launch kinetic energy
    chi: float = 1.0           # threshold on a fine bed relative to a coarse bed
    exch: float = 0.0          # fraction of the load exchanged with the bed per 0.04 s at constant capacity
    # --- permeability feedback
    infil: float = 0.0         # fraction of a particle's water lost over one swash period on a clean coarse bed
    lam_c: float = 0.35        # fines fraction that fills the pores of the coarse framework (permeability -> 0)

    def __post_init__(self):
        if not (0.0 <= self.fc0 <= 1.0 and 0.0 <= self.exch < 1.0 and 0.0 <= self.infil < 1.0):
            raise ValueError("fc0 must lie in [0, 1], exch and infil in [0, 1)")
        if min(self.sel_dep, self.trap, self.overpass, self.lam_c, self.La, self.dz) <= 0 or self.mob < 0:
            raise ValueError("sel_dep, trap, overpass, lam_c, La and dz must be positive and mob non-negative")

    def with_(self, **kw):
        return replace(self, **kw)


EXCH_REF_TIME = 0.04    # s; GrainParams.exch is the fraction exchanged in this time


class CuspModel2F(CuspModel):
    """Cellular beach-cusp model with a coarse and a fine sediment fraction."""

    def __init__(self, params=None, grain=None, h0=None, fc_init=None, **kw):
        gk = {k: kw.pop(k) for k in list(kw) if k in GrainParams.__dataclass_fields__}
        super().__init__(params, h0=h0, **kw)
        self.gp = replace(grain if grain is not None else GrainParams(), **gk)
        p, q = self.p, self.gp
        if p.pressure_radius > 0:
            raise NotImplementedError("the pressure-gradient surrogate is only in the single-grain kernel")
        # composition uses its own random stream so that the water-particle forcing is
        # identical to a single-grain run with the same seed
        self.rng_bed = np.random.default_rng(p.seed + 7919)
        f0 = q.fc0 if fc_init is None else fc_init
        self.ac, self.af, self.sub_fc, self.thick = strat.init_bed(
            p.nx, p.ny, q.La, q.dz, q.nz, f0, self.rng_bed, q.fc_noise)
        self.budget = np.zeros(4)
        self.inventory0 = strat.coarse_inventory(self.ac, self.af, self.sub_fc, self.thick, q.dz)
        k_inf = -np.log(max(1.0 - q.infil, 1e-12)) / p.swash_period if q.infil > 0 else 0.0
        exch_step = 1.0 - (1.0 - q.exch) ** (p.time_step / EXCH_REF_TIME)
        self._gp = np.array([q.sel_dep, q.trap, q.mob, q.overpass, q.f0, q.thr, q.chi, exch_step,
                             k_inf, q.lam_c, p.u0 ** 2, 0.0])
        # composition of the (unlimited) basement below the book-kept stack
        self.fc_base = float(np.mean(f0))

    @property
    def fc(self):
        """Coarse fraction of the surface (active) layer."""
        T = self.ac + self.af
        return np.where(T > 0, self.ac / np.where(T > 0, T, 1.0), 0.0)

    def step_cycle(self):
        p, q = self.p, self.gp
        xp, yp, up, vp = self._launch()
        n = xp.size
        load = np.zeros(n)
        lc = np.zeros(n)
        wat = np.ones(n)
        sp2 = up * up + vp * vp
        cref = p.cs * sp2 ** (0.5 * (p.exponent - 1.0)) if p.exponent > 1.0 else np.zeros(n)
        alive = np.ones(n, dtype=np.bool_)
        e = np.empty((0, 0))
        acc = self._acc if self._acc is not None else (e, e, e)
        lim = np.tan(np.radians(p.repose_deg)) * p.dx if p.repose_deg > 0 else 0.0
        ycross = np.full(n, np.nan)
        y_in = (yp + vp * (p.x_swash / up)) % (p.ny * p.dx)
        steps, n_cut = core2f.swash_cycle_2f(
            self.h, self.ac, self.af, self.sub_fc, self.thick, self.budget, q.La, q.dz, self.fc_base,
            xp, yp, up, vp, load, lc, wat, cref, alive, ycross,
            p.g, p.dx, p.time_step, p.x_swash, p.cs, p.exponent, self.h_ref, p.cap_limit, p.surf_mode,
            self.surf_cap0, p.footprint_R, SMOOTH_MODES[p.smoothing], p.theta, p.smooth_every_step, lim,
            p.lag, p.steps_per_cycle, p.drop_on_cutoff, self._gp, acc[0], acc[1], acc[2])
        strat.restore_active_layer(self.ac, self.af, self.sub_fc, self.thick, q.La, q.dz, self.fc_base, self.budget)
        self.cycle += 1
        self.n_cut_total += n_cut
        self.last_cut = n_cut
        self.last_water = float(wat.mean())
        self.last_wat = wat
        self.last_y_in = y_in
        self.last_y_out = ycross
        return steps

    # ------------------------------------------------------------------ diagnostics
    def inventory_error(self):
        """Error in the coarse and in the fine sediment budget, each as a fraction of
        the total initial inventory (should be round-off)."""
        c, f = strat.coarse_inventory(self.ac, self.af, self.sub_fc, self.thick, self.gp.dz)
        c0, f0 = self.inventory0
        b = self.budget
        tot = c0 + f0
        return ((c - (c0 - b[0] + b[2])) / tot, (f - (f0 - b[1] + b[3])) / tot)

    def metrics(self):
        m = super().metrics()
        p = self.p
        m.update(dg.sorting_metrics(self.h, self.fc, p.dx, self.S, x0=p.x_swash))
        fc = self.fc
        sw = self.x >= p.x_swash
        up = self.x >= p.x_swash + 0.75 * self.S
        top = up & (self.x <= p.x_swash + 1.1 * self.S)
        m["fc_surface_mean"] = float(fc[sw & (self.x <= p.x_swash + 1.1 * self.S)].mean())
        m["fc_swash_top"] = float(fc[top].mean())
        m["fc_swash_base"] = float(fc[sw & (self.x <= p.x_swash + 0.25 * self.S)].mean())
        m["fc_std"] = float(fc[sw & (self.x <= p.x_swash + 1.1 * self.S)].std())
        return m

    def params_dict(self):
        d = super().params_dict()
        d.update({"grain_" + k: v for k, v in asdict(self.gp).items()})
        return d
