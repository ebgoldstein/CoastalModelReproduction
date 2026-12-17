"""
CASCADE -- CoAStal Community-lAnDscape Evolution -- reimplemented FROM SCRATCH
from the two papers (no original CASCADE/Barrier3D/BRIE code used):

  [P1] Anarde, K. A., Moore, L. J., Murray, A. B., & Reeves, I. R. B. (2024).
       "The Future of Developed Barrier Systems: 1. Pathways Toward
       Uninhabitability, Drowning, and Rebound." Earth's Future, 12,
       e2023EF003672.

  [P2] Anarde, K. A., Moore, L. J., Murray, A. B., & Reeves, I. R. B. (2024).
       "The Future of Developed Barrier Systems: 2. Alongshore Complexities and
       Emergent Climate Change Dynamics." Earth's Future, 12, e2023EF004200.

================================================================================
WHAT CASCADE IS  ([P1] sec 2, Fig 1)
================================================================================
CASCADE couples our SIBLING reconstructions of two exploratory models:

  * Barrier3D (Reeves et al. 2021)  -> ../reeves/model.py  (cross-shore: SLR,
    storm dune erosion + cellular overwash routing, dune logistic growth,
    shoreface/shoreline relaxation, drowning).  This is the LANDSCAPE core.
  * BRIE (Nienhuis & Lorenzo-Trueba 2019) -> ../brie/model.py  (alongshore
    diffusive wave-driven sediment transport, Ashton & Murray 2006).  Used only
    in Part 2 to connect Barrier3D segments via shoreline diffusion (the inlet
    and cross-shore barrier modules in BRIE are turned OFF, [P1] sec 2.1).

On top of that, CASCADE adds TWO NEW human-dynamics modules ([P1] sec 2.2),
applied to the POST-STORM Barrier3D domain at the END of each model year:

  1. ROADWAY barrier management ([P1] sec 2.2.1): keep a low roadway buried,
     remove washover off the road, build/rebuild a protective dune relative to
     the (SLR-lowering) roadway elevation, relocate the road landward when the
     dune migrates onto it; abandon when barrier too narrow (<40 m) or 20% of
     road touches bay water.
  2. COMMUNITY barrier management ([P1] sec 2.2.2): hold the shoreline in a
     fixed cross-shore position via beach nourishment (triggered at a minimum
     beach width), rebuild a fixed-elevation dune, filter overwash by
     development (40% residential / 90% commercial) and remove 9% off
     roads/lots back to the dune; abandon when barrier <50 m wide.

This file reuses the Barrier3D MECHANISMS from ../reeves/model.py but with
CASCADE's own parameterization (the paper re-tunes Barrier3D to the BRIE
shoreface; sec 2.3) and re-implements the bits CASCADE changes (Lagrangian SLR
on a fixed berm/MHW datum, the dune crest measured above the time-invariant
berm, the human modules, and the alongshore coupling).

================================================================================
GEOMETRY / DATUM  ([P1] sec 2.3)
================================================================================
All elevations are relative to MHW.  Conversions used throughout:
    NAVD88 -> MHW : subtract 0.46 m  (MHW = 0.46 m NAVD88)
    berm crest (dune toe)          = 1.9 m NAVD88 = 1.44 m MHW   (time-invariant)
    natural equilibrium dune crest = 3.4 m NAVD88 = 2.94 m MHW
    => natural max dune height above berm  Dmax = 2.94 - 1.44 = 1.50 m
    bay depth = 3 m ; shoreface depth dsf = 8.9 m (BRIE config)
A barrier *segment* is 0.5 km long (50 alongshore cells x 10 m).  The barrier
interior is a grid of 10x10 m cells; row 0 is frontmost (just behind the dune),
rows increase landward toward the bay.  "barrier elevation" plotted in the
papers = average interior elevation (m MHW); "barrier width" = subaerial
interior width (m).

================================================================================
KEY MECHANISM ([P1] abstract, secs 3-4)
================================================================================
Managed (tall) dunes block overwash -> the interior is starved of sand -> with
SLR (Lagrangian lowering) the interior lowers and narrows -> eventually too
narrow/low to host a road or community (UNINHABITABLE -> management ceases).
After abandonment the fate (DROWN vs REBOUND) hinges on dune-storm
stochasticity: if a storm overtops the tall remnant dune before SLR drowns the
interior, overwash rebuilds elevation/width (rebound); otherwise the interior is
passively inundated (drowning).

Where the SI (Text S1 / Table S1 / GitHub pseudocode) is not in the supplied
PDFs, choices are flagged "ASSUMPTION".
"""
from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from reeves.model import dune_erosion_drop, make_storm_list  # noqa: E402


# ===========================================================================
#  Datum constants ([P1] sec 2.3)
# ===========================================================================
NAVD_TO_MHW = 0.46          # MHW = 0.46 m NAVD88
BERM_NAVD = 1.9             # berm crest / dune toe [m NAVD88]
EQ_CREST_NAVD = 3.4         # natural equilibrium dune crest [m NAVD88]

BERM_MHW = BERM_NAVD - NAVD_TO_MHW          # 1.44 m MHW   (dune toe, fixed)
EQ_CREST_MHW = EQ_CREST_NAVD - NAVD_TO_MHW  # 2.94 m MHW
DMAX_NAT = EQ_CREST_MHW - BERM_MHW          # 1.50 m  (natural max dune height)


# ===========================================================================
#  Storm climatology ([P1] sec 2.3: Wahl 2016 / Reeves synthetic storms)
# ===========================================================================
# We reuse the reeves surrogate 10,000-storm population (Rhigh marginal matched
# to Reeves 2021 Fig 1c, MHW datum).  Each storm = (duration hr, Rhigh m MHW,
# Rlow m MHW).  The paper uses an average of 8 storms/yr ([P1] sec 2.3).
def cascade_storms(n=10000, seed=0):
    return make_storm_list(n=n, seed=seed)


def increased_storminess_storms(storms, seed=0):
    """[P2] sec 2.1: increase storm INTENSITY by shifting Rhigh +0.15 m
    (preferentially select higher-TWL storms) and frequency 8 -> 12/yr.
    We return a re-sampled storm population biased toward higher Rhigh; the
    frequency change is applied via Params.storms_per_year.
    ASSUMPTION: Gaussian reweighting toward median(Rhigh)+0.15 (same effect as
    the paper's preferential selection)."""
    rng = np.random.default_rng(seed)
    Rhigh = storms[:, 1]
    target = np.median(Rhigh) + 0.15
    w = np.exp(-0.5 * ((Rhigh - target) / 0.6) ** 2)
    w = w / w.sum()
    idx = rng.choice(len(storms), size=len(storms), p=w)
    return storms[idx]


# ===========================================================================
#  Accelerated SLR ([P2] sec 2.1: sigmoidal, Rohling et al. 2013)
# ===========================================================================
def accelerated_slr_curve(nyears, total_100=0.65, total_200=2.3):
    """Cumulative SLR (m) for an accelerating (sigmoidal) scenario capped at
    200 yr ([P2] sec 2.1): ~0.65 m by year 100 and ~2.3 m by year 200.
    Returns per-year SLR increments (m/yr), length nyears.

    ASSUMPTION: exact Rohling sigmoid not in PDF; we fit a smooth quadratic-in-
    time cumulative curve through (0,0),(100,0.65),(200,2.3) so the *rate*
    increases gradually with time (accelerating), matching the two anchor
    points the paper gives."""
    t = np.arange(nyears + 1, dtype=float)
    # cumulative S(t) = a t^2 + b t, fit through the two anchors
    # 100^2 a + 100 b = 0.65 ; 200^2 a + 200 b = 2.3
    A = np.array([[100.0 ** 2, 100.0], [200.0 ** 2, 200.0]])
    a, b = np.linalg.solve(A, np.array([total_100, total_200]))
    S = a * t ** 2 + b * t
    return np.diff(S)


# ===========================================================================
#  Parameters
# ===========================================================================
@dataclass
class Params:
    """CASCADE / Barrier3D-segment parameters.  Units: m, yr (storms in hr)."""
    # --- grid / domain ([P1] sec 2.1, 2.3) ---
    dx: float = 10.0                # cell size [m]
    segment_length: int = 50        # alongshore cells per segment (=500 m)
    dune_width: int = 2             # dune rows (=20 m, [P1] sec 2.3)
    bay_depth: float = 3.0          # back-barrier bay depth [m] ([P1] sec 2.3)

    # --- datum / elevations (m MHW) ---
    berm: float = BERM_MHW          # dune toe / berm crest, time-invariant
    eq_crest: float = EQ_CREST_MHW  # natural equilibrium dune crest
    Dmax: float = DMAX_NAT          # natural max dune height above berm

    # --- sea level ([P1] sec 2.3) ---
    RSLR: float = 0.004             # linear RSLR [m/yr]
    slr_increments: np.ndarray = None   # optional per-year SLR (accelerated)

    # --- dunes ---
    # dune growth rate r drawn per alongshore cell in [rmin, rmax]; "low" and
    # "high" dune growth-rate configurations ([P1] sec 2.3, Fig S3).
    rmin: float = 0.25
    rmax: float = 0.65
    init_dune_lo: float = 0.4       # initial dune heights 0.4-0.6 m ([P1] sec 2.3)
    init_dune_hi: float = 0.6
    C1: float = 8.8                 # Goldstein & Moore erosion coeff
    C2: float = 4.6

    # --- storms ---
    storms_per_year: float = 8.0    # mean storms/yr ([P1] sec 2.3)
    storm_sd: float = 5.7           # sd storms/yr (Reeves 35-yr record)

    # --- overwash routing (Murray & Paola style; reeves mechanism) ---
    Kow: float = 14.0               # washover load coeff (calibrated so natural
                                    # barriers keep pace with SLR, [P1] sec 2.3)
    OwExp: float = 1.5              # freeboard exponent
    Lpen: float = 25.0              # cross-shore penetration scale (cells)
    berm_cap: float = 2.0           # washover berm cap above toe [m] (calibrated)

    # --- shoreface / shoreline (LTA 2014, BRIE config; [P1] sec 2.3) ---
    dsf: float = 8.9                # shoreface depth dT [m]
    s_sf_eq: float = 0.017          # equilibrium shoreface slope (BRIE)
    k_sf: float = 19000.0           # shoreface flux constant [m3/m/yr] (BRIE)
    Gow: float = 1.0                # overwash->shoreline translation gain (calib)
    background_erosion: float = 0.0 # extra chronic retreat [m/yr] ([P1] Table 1)

    # --- beach ([P1] sec 2.2.2) ---
    beach_slope: float = 0.029      # constant beach slope beta (ASSUMPTION;
                                    # gives wb0 = berm/beta ~ 50 m so the
                                    # nourishment sawtooth runs 30<->50 m as in
                                    # [P2] Fig 4 and recurs on decadal scales,
                                    # matching Nags Head, [P1] sec 2.2.2)

    # --- management mode ---
    # one of: "natural", "roadway", "community"
    mode: str = "natural"

    # roadway management ([P1] sec 2.2.1)
    dune_design_height: float = 2.0     # dune height above ROAD [m] (1,2,3)
    road_setback: float = 20.0          # m landward of dune line
    road_width_cells: int = 2           # 20 m road
    dune_rebuild_above_road: float = 0.5  # rebuild trigger: <0.5 m above road
    min_barrier_width_road: float = 40.0  # abandon if interior <40 m
    road_bay_touch_frac: float = 0.20     # abandon if 20% of road touches bay

    # community management ([P1] sec 2.2.2)
    community_dune_design: float = 2.0    # dune design height above berm [m]
    community_dune_rebuild: float = 1.0   # rebuild trigger: dune <1 m above berm
    min_beach_width: float = 30.0         # nourish if beach <30 m
    overwash_filter: float = 0.90         # fraction of washover removed (0.4/0.9)
    road_removal_frac: float = 0.09       # 9% returned to dune
    min_barrier_width_comm: float = 50.0  # abandon if <50 m wide

    seed: int = 0


# ===========================================================================
#  A single CASCADE barrier segment (Barrier3D + a human module)
# ===========================================================================
class Segment:
    """One Barrier3D barrier segment with an optional human-dynamics module.

    Reuses the Barrier3D mechanisms (dune logistic growth, Goldstein-Moore dune
    erosion, Murray-Paola cellular overwash routing, LTA shoreface/shoreline
    relaxation, drowning) reimplemented here with CASCADE's parameterization so
    the human modules and alongshore coupling can hook into each annual step.
    """

    def __init__(self, p: Params, storms=None, rng=None,
                 init_interior=None, init_dune=None):
        self.p = p
        self.rng = rng if rng is not None else np.random.default_rng(p.seed)
        self.storms = storms if storms is not None else cascade_storms(seed=p.seed)

        L = p.segment_length
        # dune growth rate per alongshore cell
        self.r_cells = self.rng.uniform(p.rmin, p.rmax, size=L)

        # dune height field above the berm, Hd[row, along]; row 0 frontmost
        if init_dune is None:
            Hd0 = self.rng.uniform(p.init_dune_lo, p.init_dune_hi)
            self.Hd = np.full((p.dune_width, L), Hd0)
            self.Hd += self.rng.uniform(-0.05, 0.05, size=self.Hd.shape)
            self.Hd = np.clip(self.Hd, 0.0, None)
        else:
            self.Hd = np.array(init_dune, float)

        # interior elevation above MHW, [row, along]; row 0 frontmost
        if init_interior is None:
            self.interior = self._default_interior(p, L)
        else:
            self.interior = np.array(init_interior, float)

        # shoreface / shoreline state
        self.x_s = 0.0                  # ocean shoreline position (+landward) [m]
        self.s_sf = p.s_sf_eq
        self._last_cell = 0

        # beach (community module): width [m]
        self.beach_width = p.berm / max(p.beach_slope, 1e-6)   # wb0 = hberm/beta
        self.wb0 = self.beach_width

        # roadway state (roadway module)
        self.road_row = None            # interior row index of the road
        self.road_elev = None           # current road elevation [m MHW]
        self.n_road_relocations = 0
        self.n_dune_rebuilds = 0
        self.n_dune_rebuilds_retreat = 0

        # management state
        self.managed = (p.mode != "natural")
        self.abandoned_year = None      # year management ceased
        self.drowned = False
        self.drown_year = None
        self.t = 0

        if p.mode == "roadway":
            self._init_road()
        if p.mode == "community":
            # community dune design = "2 m above the initial AVERAGE barrier
            # elevation" ([P1] sec 3.2, Fig 6 caption).  Stored as a height above
            # the berm so the fixed-elevation rebuild matches the paper (the dune
            # is rebuilt to this same elevation for the duration of management).
            init_avg = self.mean_elevation()
            design_crest = init_avg + p.community_dune_design        # m MHW
            self.community_dune_Hd = max(design_crest - p.berm, 1.0)
            self._rebuild_dune_to(self.community_dune_Hd, force=True)

        # nourishment bookkeeping
        self.nourish_years = []
        self.nourish_volume = []        # m3/m per nourishment

        # diagnostics
        self.history = {k: [] for k in (
            "elevation", "width", "shoreline", "overwash", "dune_height",
            "road_elev", "beach_width", "dune_crest")}
        self.cum_overwash = 0.0
        self._year_trans_vol = 0.0

    # ------------------------------------------------------------------
    def _default_interior(self, p, L):
        """Surrogate interior wedge (Hog Island DEM not distributed).

        ASSUMPTION: front rows near berm-ish elevation, decreasing toward the
        bay.  The four published initial configurations (I-IV, [P1] Fig 2) are
        produced by `make_initial_config` which overrides this."""
        W = 30
        crest = max(p.berm + 0.4, 1.2)
        prof = np.linspace(crest, 0.3, W)
        I = np.tile(prof[:, None], (1, L))
        I += self.rng.uniform(-0.03, 0.03, size=I.shape)
        return I

    # ------------------------------------------------------------------
    @property
    def dune_crest(self):
        """Frontmost dune crest elevation above MHW = berm + Hd[0]."""
        return self.p.berm + self.Hd[0, :]

    def mean_dune_height(self):
        return float(np.mean(self.Hd[0, :]))

    def interior_width_cells(self):
        """Subaerial interior width per alongshore cell (# cells above MHW=0)."""
        return (self.interior > 0.0).sum(axis=0)

    def mean_width_m(self):
        return float(self.interior_width_cells().mean()) * self.p.dx

    def max_width_cells(self):
        return int(self.interior_width_cells().max())

    def mean_elevation(self):
        """Average subaerial interior elevation [m MHW] (paper's 'barrier
        elevation')."""
        sub = self.interior[self.interior > 0.0]
        return float(sub.mean()) if sub.size else 0.0

    # ==================================================================
    #  one model year ([P1] Fig 1a time loop)
    # ==================================================================
    def step_natural(self, slr):
        """Natural Barrier3D processes for the year (before human module).

        Order ([P1] Fig 1a): SLR lowering -> dune growth -> storms (dune erosion
        + overwash) -> shoreline/shoreface relaxation.  Dune MIGRATION (lateral
        erosion of the dune line on shoreline retreat) is handled in
        _shoreline_change and is suppressed for the community module while
        managed ([P1] sec 2.2.2)."""
        p = self.p
        # (1) RSLR Lagrangian lowering
        self.interior -= slr
        if self.road_elev is not None:
            self.road_elev -= slr
        # (2) dune logistic growth toward Dmax, unless held high by management
        self._grow_dunes()
        # (3) storms
        self._year_trans_vol = 0.0
        year_overwash = self._do_storms()
        # (4) shoreline / shoreface
        year_trans = self._year_trans_vol / (p.segment_length * p.dx)
        allow_migration = not (self.managed and p.mode == "community"
                               and self.abandoned_year is None)
        self._shoreline_change(year_trans, slr, allow_migration)
        return year_overwash

    # ------------------------------------------------------------------
    def _grow_dunes(self):
        p = self.p
        Hd = self.Hd
        # natural growth only where crest is below natural equilibrium crest
        # ([P1] sec 2.2.1: "When and where dunes are below the natural
        # equilibrium dune crest elevation, dunes are allowed to grow")
        for j in range(p.dune_width):
            below = (p.berm + Hd[j, :]) < p.eq_crest
            rr = self.r_cells
            grow = rr * Hd[j, :] * (1.0 - Hd[j, :] / max(p.Dmax, 1e-6))
            Hd[j, :] = np.where(below, Hd[j, :] + grow, Hd[j, :])
        Hd[0, :] = np.maximum(Hd[0, :], 0.02)
        np.clip(Hd, 0.0, None, out=Hd)

    # ------------------------------------------------------------------
    def _do_storms(self):
        """Draw the year's storms; erode dunes and route overwash. Returns
        overwash flux this year [m3/m]."""
        p = self.p
        nstorm = max(0, int(round(self.rng.normal(p.storms_per_year,
                                                  p.storm_sd))))
        total_ow_vol = 0.0
        for _ in range(nstorm):
            idx = self.rng.integers(0, len(self.storms))
            dur, Rhigh, Rlow = self.storms[idx]
            drop = dune_erosion_drop(self.Hd[0, :], Rhigh, p.C1, p.C2,
                                     Zt=p.berm)
            self.Hd[0, :] -= drop
            np.clip(self.Hd, 0.0, None, out=self.Hd)
            overtop = Rhigh > self.dune_crest
            if overtop.any():
                vol = self._route_overwash(Rhigh, dur, overtop)
                total_ow_vol += vol
        return total_ow_vol / (p.segment_length * p.dx)

    # ------------------------------------------------------------------
    def _route_overwash(self, Rhigh, dur, overtop):
        """Cellular landward washover routing (Murray & Paola 1994/97 style).

        Overtopped columns inject a load ~ freeboard^OwExp * duration; the load
        deposits along the cross-shore profile with an exponential-decay
        penetration, aggrading the interior toward a washover-berm cap; surplus
        is carried landward and builds the back-barrier (translation).  Returns
        total deposited volume [m3]."""
        p = self.p
        I = self.interior
        W, L = I.shape
        cell_area = p.dx * p.dx
        free = np.maximum(0.0, Rhigh - self.dune_crest)
        load = np.where(overtop, p.Kow * (free ** p.OwExp) * max(dur, 1.0), 0.0)
        load = load.astype(float)
        if load.sum() <= 0:
            return 0.0
        # Deposition fills the interior toward the washover-berm cap front-to-
        # back (Murray-Paola sheet flow aggrading the barrier toward an
        # equilibrium washover profile).  A cell takes min(base_depfrac*load,
        # headroom-to-cap); surplus is carried landward.  This actively raises
        # the interior toward the cap so the barrier keeps pace with SLR while
        # migrating (rather than starving and drowning).
        depfrac = 1.0 - np.exp(-1.0 / max(p.Lpen, 0.5))
        deposited = np.zeros_like(I)
        remaining = load.copy()
        cap = p.berm + p.berm_cap
        front_third = max(2, W // 3)
        trans_vol = 0.0
        for row in range(W):
            if remaining.sum() <= 1e-9:
                break
            dep = remaining * depfrac
            headroom = np.maximum(cap - I[row, :], 0.0) * cell_area
            np.minimum(dep, headroom, out=dep)
            deposited[row, :] += dep / cell_area
            remaining -= dep
            if row >= front_third:
                trans_vol += float(dep.sum())
        self.interior += deposited
        back_vol = float(remaining.sum())
        if back_vol > 1e-9:
            self._extend_backbarrier(remaining)
        trans_vol += back_vol
        self._year_trans_vol += trans_vol
        self._last_overwash_grid = deposited      # for human-module filtering
        return float(np.sum(deposited) * cell_area)

    def _extend_backbarrier(self, load):
        p = self.p
        W, L = self.interior.shape
        cell_area = p.dx * p.dx
        ncell = 5
        decay = np.exp(-np.arange(ncell) / 2.0)
        decay /= decay.sum()
        row_submerged = (self.interior <= 0.0).all(axis=1)
        n_bay_back = 0
        for sub in row_submerged[::-1]:
            if sub:
                n_bay_back += 1
            else:
                break
        need = ncell + 2 - n_bay_back
        if need > 0:
            extra = np.full((need, L), -0.35)
            self.interior = np.vstack([self.interior, extra])
            W = self.interior.shape[0]
            n_bay_back += need
        first_bay = W - n_bay_back
        for k in range(ncell):
            r = first_bay + k
            if 0 <= r < W:
                self.interior[r, :] += load * decay[k] / cell_area

    # ------------------------------------------------------------------
    def _shoreline_change(self, year_overwash_flux, slr, allow_migration=True):
        """LTA (2014)-style mass-conservative shoreline change + background
        erosion ([P1] sec 2.1; Lorenzo-Trueba & Ashton 2014 eqs).

        The shoreline retreats by (a) a Bruun background term from SLR
        (slr/s_sf_eq), plus (b) a TRANSLATION term equal to the overwash flux
        that crosses the barrier divided by the active cross-shore height
        (H + dsf): removing Qow from the upper shoreface forces the shoreline
        landward to conserve mass.  Because Qow is bounded (it is limited by the
        freeboard and the available headroom), this closure is self-limiting and
        does not run away.  Returns the shoreline increment (m, +landward)."""
        p = self.p
        DT = p.dsf
        H = p.berm + self.mean_dune_height()
        Qow = year_overwash_flux                        # m3/m delivered landward
        bruun = slr / p.s_sf_eq
        # mass-conservation translation: shoreline retreat that supplies Qow
        dxs_trans = p.Gow * Qow / (H + DT)
        dxs = bruun + dxs_trans + p.background_erosion
        self.apply_shoreline_increment(max(dxs, 0.0), allow_migration)
        return max(dxs, 0.0)

    def apply_shoreline_increment(self, dxs, allow_migration=True):
        """Apply a shoreline increment dxs (m, +landward). Migrates the grid
        by whole cells when crossed; if community-managed, the shoreline change
        only affects the BEACH WIDTH (dune line fixed) until abandonment."""
        p = self.p
        if not allow_migration:
            # community module while managed: shoreline change consumes beach
            self.beach_width -= dxs
            self.x_s += dxs
            return
        self.x_s += dxs
        ncross = int(np.floor(self.x_s / p.dx) - self._last_cell)
        if ncross > 0:
            for _ in range(ncross):
                self._erode_one_cell()
            self._last_cell = int(np.floor(self.x_s / p.dx))

    def _erode_one_cell(self):
        """Shoreline retreats one cell: drop the front dune row; the first
        interior row becomes the back dune row (keeps its elevation as Hd); the
        interior loses its front row ([P1] sec 2.1)."""
        p = self.p
        promoted = self.interior[0, :]
        newHd = np.empty_like(self.Hd)
        if p.dune_width == 1:
            newHd[0, :] = np.clip(promoted - p.berm, 0.0, None)
        else:
            newHd[:-1, :] = self.Hd[1:, :]
            newHd[-1, :] = np.clip(promoted - p.berm, 0.0, None)
        self.Hd = newHd
        if self.interior.shape[0] > 1:
            self.interior = self.interior[1:, :]
            if self.road_row is not None:
                self.road_row -= 1
        # a dune rebuilt by shoreline retreat (roadway module bookkeeping)
        self._dune_eroded_by_retreat = True

    # ==================================================================
    #  ROADWAY barrier management ([P1] sec 2.2.1)
    # ==================================================================
    def _init_road(self):
        """Place the road in the interior at a fixed setback from the dune line,
        at grade (natural interior elevation)."""
        p = self.p
        setback_cells = int(round(p.road_setback / p.dx))
        self.road_row = min(setback_cells, self.interior.shape[0] - 1)
        self.road_elev = float(np.mean(self.interior[self.road_row, :]))
        self._rebuild_dune_to_road(force=True)

    def _road_design_crest(self):
        """Dune design crest = road elevation + design height, but never below
        berm + 1 m (min protection for low-lying roads, [P1] sec 2.2.1)."""
        p = self.p
        crest = self.road_elev + p.dune_design_height
        return max(crest, p.berm + 1.0)

    def _road_rebuild_threshold(self):
        """Rebuild trigger crest = road elevation + 0.5 m, floored at berm
        crest ([P1] sec 2.2.1)."""
        p = self.p
        return max(self.road_elev + p.dune_rebuild_above_road, p.berm)

    def _rebuild_dune_to_road(self, force=False):
        """Rebuild the dune line to the road design crest (above the berm)."""
        p = self.p
        target_Hd = self._road_design_crest() - p.berm
        target_Hd = max(target_Hd, 0.0)
        for j in range(p.dune_width):
            self.Hd[j, :] = target_Hd

    def _rebuild_dune_to(self, height_above_berm, force=False):
        """Community module: rebuild the dune to a fixed height above the berm."""
        for j in range(self.p.dune_width):
            self.Hd[j, :] = max(height_above_berm, 0.0)

    def _roadway_manage(self):
        """End-of-year roadway management ([P1] sec 2.2.1).

        Steps: (a) remove washover from the road back onto the dune cells;
        (b) infill road scour to pre-storm elevation; (c) relocate road if the
        dune migrated onto it; (d) rebuild dune if its crest fell below the
        rebuild threshold. Returns True if still managed."""
        p = self.p
        W = self.interior.shape[0]
        if self.road_row is None or self.road_row >= W:
            return self._check_road_abandon()

        # (a) remove washover off the road, place on adjacent dune cells
        if hasattr(self, "_last_overwash_grid"):
            owr = self._last_overwash_grid
            if owr.shape[0] > self.road_row:
                removed = float(owr[self.road_row, :].sum()) * p.dx * p.dx
                self.interior[self.road_row, :] -= owr[self.road_row, :]
                # place uniformly on dune (raise Hd)
                add = removed / (p.dune_width * p.segment_length * p.dx * p.dx)
                self.Hd += add
        # (b) infill scour: road kept at pre-storm (here: design grade) elevation
        self.interior[self.road_row, :] = np.maximum(
            self.interior[self.road_row, :], self.road_elev)

        # (c) relocate road if dune line has migrated onto it (shoreline retreat
        # consumed the setback so road_row <= 0)
        if self.road_row <= 0:
            self._relocate_road()

        # (d) rebuild dune if crest below threshold (storm-driven dune gap) OR
        # dune eroded by shoreline retreat
        thr = self._road_rebuild_threshold()
        retreat = getattr(self, "_dune_eroded_by_retreat", False)
        if np.any(self.dune_crest < thr) or retreat:
            self._rebuild_dune_to_road()
            self.n_dune_rebuilds += 1
            if retreat and not np.any(self.dune_crest < thr):
                self.n_dune_rebuilds_retreat += 1
            elif retreat:
                self.n_dune_rebuilds_retreat += 1
        self._dune_eroded_by_retreat = False
        return True

    def _relocate_road(self):
        """Relocate the road landward to the fixed setback; new elevation = mean
        interior elevation at the new location ([P1] sec 2.2.1)."""
        p = self.p
        setback_cells = int(round(p.road_setback / p.dx))
        W = self.interior.shape[0]
        new_row = min(setback_cells, W - 1)
        if new_row < 1:
            return
        self.road_row = new_row
        self.road_elev = float(np.mean(self.interior[new_row, :]))
        self.n_road_relocations += 1

    def _check_road_abandon(self):
        """Abandon roadway management when barrier too narrow to relocate the
        road (<40 m) or 20% of the road touches bay water ([P1] sec 2.2.1).
        Returns True if still managed."""
        p = self.p
        if self.max_width_cells() * p.dx < p.min_barrier_width_road:
            return False
        if self.road_row is not None and self.road_row < self.interior.shape[0]:
            road_cells = self.interior[self.road_row, :]
            frac_bay = float((road_cells <= 0.0).mean())
            if frac_bay >= p.road_bay_touch_frac:
                return False
        return True

    # ==================================================================
    #  COMMUNITY barrier management ([P1] sec 2.2.2)
    # ==================================================================
    def _community_manage(self, slr):
        """End-of-year community management ([P1] sec 2.2.2).

        Steps: (a) filter overwash by development (remove `overwash_filter`
        fraction from interior, return to shoreface; remove 9% to the dune);
        (b) nourish to hold the shoreline if beach < min width; (c) rebuild a
        fixed-elevation dune if its crest fell below the rebuild threshold.
        Returns True if still managed (else community abandoned)."""
        p = self.p
        # (a) overwash filtering: remove a uniform fraction of THIS YEAR'S
        # washover from the interior, return it to the shoreface; remove 9% to
        # the dune ([P1] sec 2.2.2, Rogers 2015)
        if hasattr(self, "_last_overwash_grid"):
            owr = self._last_overwash_grid
            filt = p.overwash_filter
            removed = owr * filt
            removed_vol = float(removed.sum()) * p.dx * p.dx     # m3
            self.interior[:owr.shape[0], :] -= removed
            # 9% of original overwash returned to the dune
            road_removed = float(owr.sum()) * p.dx * p.dx * p.road_removal_frac
            self.Hd += road_removed / (p.dune_width * p.segment_length
                                       * p.dx * p.dx)
            # return filtered volume to the shoreface (advances the shoreline
            # seaward) via the nourishment relation, m3/m
            v_per_m = removed_vol / (p.segment_length * p.dx)
            self._nourish_shoreface(v_per_m, count=False)

        # (b) nourishment to hold the shoreline
        if self.beach_width < p.min_beach_width:
            self._do_nourishment()

        # (c) rebuild fixed-elevation dune (to the same elevation each time,
        # [P1] sec 2.2.2); trigger when crest < berm + 1 m
        thr = p.berm + p.community_dune_rebuild
        if np.any(self.dune_crest < thr):
            self._rebuild_dune_to(self.community_dune_Hd)
            self.n_dune_rebuilds += 1

    def _do_nourishment(self):
        """Nourish: place sand to restore the beach to wb0 ([P1] eq 2).

        Shoreline advances seaward by dxs = 2*v / (2*hbarrier + dsf); we choose v
        so that beach returns to wb0 (i.e. dxs = wb0 - beach_width).
        ASSUMPTION: nourish back to the initial beach width wb0 each event."""
        p = self.p
        H = p.berm + self.mean_dune_height()
        dxs_needed = self.wb0 - self.beach_width            # m of seaward advance
        if dxs_needed <= 0:
            return
        v = dxs_needed * (2.0 * H + p.dsf) / 2.0            # m3/m ([P1] eq 2)
        self._nourish_shoreface(v, count=True)

    def _nourish_shoreface(self, v_per_m, count=True):
        """Apply nourishment/return volume v (m3/m): advance shoreline seaward
        ([P1] eq 2), widen the beach, relax shoreface slope."""
        p = self.p
        H = p.berm + self.mean_dune_height()
        dxs = 2.0 * v_per_m / (2.0 * H + p.dsf)             # seaward shift (m)
        self.x_s -= dxs
        self.beach_width += dxs
        self.s_sf += (p.s_sf_eq - self.s_sf) * 0.1          # relax toward eq
        if count:
            self.nourish_years.append(self.t)
            self.nourish_volume.append(v_per_m)

    # ==================================================================
    #  drowning ([P1] sec 2.1)
    # ==================================================================
    def _check_drown(self):
        """Barrier segment drowns if the interior elevation falls ENTIRELY below
        sea level ([P1] sec 2.1)."""
        if self.max_width_cells() < 1:
            self.drowned = True
            if self.drown_year is None:
                self.drown_year = self.t

    # ==================================================================
    def record(self, year_overwash):
        h = self.history
        h["elevation"].append(self.mean_elevation())
        h["width"].append(self.mean_width_m())
        h["shoreline"].append(self.x_s)
        self.cum_overwash += year_overwash
        h["overwash"].append(year_overwash)
        h["dune_height"].append(self.mean_dune_height())
        h["dune_crest"].append(float(self.dune_crest.mean()))
        h["road_elev"].append(self.road_elev if self.road_elev is not None
                              else np.nan)
        h["beach_width"].append(self.beach_width)


# ===========================================================================
#  The coupled CASCADE model (one or many segments)
# ===========================================================================
class Cascade:
    """CASCADE: a row of Barrier3D segments, optionally coupled alongshore by
    BRIE-style diffusive shoreline transport ([P1] sec 2.1; [P2] sec 2.1)."""

    def __init__(self, segments, alongshore_coupling=False, diffusivity=80.0,
                 dy=500.0):
        """segments: list of Segment objects (each 0.5 km).
        alongshore_coupling: enable BRIE-style shoreline diffusion ([P2]).
        diffusivity: shoreline diffusivity D [m2/yr] used for the diffusion
            (ASSUMPTION; BRIE computes D from the wave climate, here a constant
            calibrated so nourishment "suckers/freeriders" lags appear on
            decadal scales, [P2] sec 3.1, Fig 4).
        dy: alongshore length represented by one diffusion node [m]."""
        self.segments = segments
        self.alongshore = alongshore_coupling
        self.D = diffusivity
        self.dy = dy
        self.t = 0
        self.history = {"drown_any": [], "abandoned": []}

    @property
    def drowned(self):
        return any(s.drowned for s in self.segments)

    def _slr_for_year(self, s, year):
        p = s.p
        if p.slr_increments is not None and year < len(p.slr_increments):
            return float(p.slr_increments[year])
        return p.RSLR

    def step(self):
        if self.drowned:
            return
        year = self.t
        nat_dxs = []
        year_ow = []
        # (1) natural processes per segment (records its own shoreline increment)
        for s in self.segments:
            if s.drowned:
                nat_dxs.append(0.0)
                year_ow.append(0.0)
                continue
            slr = self._slr_for_year(s, year)
            # snapshot shoreline to recover the natural increment for coupling
            xs0 = s.x_s
            ow = s.step_natural(slr)
            year_ow.append(ow)
            nat_dxs.append(s.x_s - xs0)

        # (2) alongshore diffusion of shoreline ([P2] sec 2.1): redistribute the
        # natural shoreline increments by smoothing the shoreline.  Community
        # segments hold their shoreline fixed (managed), so they act as pinned
        # nodes that "donate" sediment to neighbors ("suckers/freeriders").
        if self.alongshore and len(self.segments) > 1:
            self._diffuse_shoreline()

        # (3) human modules (end of year).  Per the paper, abandonment criteria
        # are evaluated at the END of the year BEFORE management actions are
        # applied ([P1] sec 2.2.1).
        for s in self.segments:
            if s.drowned:
                continue
            if s.managed and s.abandoned_year is None:
                if s.p.mode == "roadway":
                    if not s._check_road_abandon():
                        s.abandoned_year = s.t
                    else:
                        s._roadway_manage()
                elif s.p.mode == "community":
                    if s.max_width_cells() * s.p.dx < s.p.min_barrier_width_comm:
                        s.abandoned_year = s.t
                    else:
                        slr = self._slr_for_year(s, year)
                        s._community_manage(slr)
            s._check_drown()

        # [P2] sec 2.2: a roadway must be continuous to function -> if ANY
        # roadway segment is abandoned, all adjacent roadway segments are
        # considered abandoned at the same time.
        if self.alongshore:
            road_abandoned = any(
                s.p.mode == "roadway" and s.abandoned_year is not None
                for s in self.segments)
            if road_abandoned:
                for s in self.segments:
                    if (s.p.mode == "roadway" and s.abandoned_year is None
                            and not s.drowned):
                        s.abandoned_year = s.t

        # (4) record
        for s, ow in zip(self.segments, year_ow):
            if not s.drowned or len(s.history["elevation"]) == 0:
                s.record(ow)
            s.t += 1
        self.history["drown_any"].append(self.drowned)
        self.t += 1

    def _diffuse_shoreline(self):
        """One explicit diffusion sweep over segment shoreline positions
        (periodic BCs, [P2] sec 2.1).  Managed community segments are PINNED
        (shoreline held fixed) and donate sediment to neighbors; the donated
        amount widens/narrows neighbor beaches/interiors only through the
        shoreline position, reproducing the 'suckers and freeriders' lag
        ([P2] Fig 4)."""
        xs = np.array([s.x_s for s in self.segments], float)
        pinned = np.array([
            (s.managed and s.p.mode == "community" and s.abandoned_year is None)
            for s in self.segments], bool)
        beta = self.D * 1.0 / self.dy ** 2          # dt=1 yr
        beta = min(beta, 0.4)                         # stability clamp
        lap = (np.roll(xs, 1) + np.roll(xs, -1) - 2.0 * xs)
        new_xs = xs + beta * lap
        for i, s in enumerate(self.segments):
            if pinned[i]:
                # community holds the line: extra retreat from diffusion is
                # countered by nourishment; the donated sand is what stabilizes
                # neighbors.  Keep its xs unchanged but let neighbors update.
                continue
            dxs = new_xs[i] - xs[i]
            if dxs > 0:
                s.apply_shoreline_increment(dxs, allow_migration=True)
            else:
                # seaward shift from imported sand -> widen beach / advance
                s.x_s += dxs
                s.beach_width -= dxs

    def run(self, years):
        for _ in range(years):
            self.step()
            if self.drowned:
                break
        return self.diagnostics()

    def diagnostics(self):
        out = {"segments": []}
        for s in self.segments:
            d = {k: np.asarray(v, float) for k, v in s.history.items()}
            d["years"] = np.arange(len(d["elevation"]), dtype=float)
            d["drowned"] = s.drowned
            d["drown_year"] = (float(s.drown_year) if s.drown_year is not None
                               else np.nan)
            d["abandoned_year"] = (float(s.abandoned_year)
                                   if s.abandoned_year is not None else np.nan)
            d["n_road_relocations"] = s.n_road_relocations
            d["n_dune_rebuilds"] = s.n_dune_rebuilds
            d["nourish_years"] = np.asarray(s.nourish_years, float)
            out["segments"].append(d)
        out["drown_year"] = (float(min(s.drown_year for s in self.segments
                                       if s.drown_year is not None))
                             if self.drowned else np.nan)
        return out


# ===========================================================================
#  Initial barrier configurations I-IV ([P1] sec 2.3, Fig 2)
# ===========================================================================
def make_initial_config(config, p: Params, rng):
    """Build initial interior + dune for configurations I-IV ([P1] Fig 2).

    Configurations (dune growth rate x barrier elevation):
        I   : low growth rate,  low  barrier  (profile I,   Fig 2B solid)
        II  : low growth rate,  high barrier  (profile II,  Fig 2B dashed)
        III : high growth rate, low  barrier  (profile III, Fig 2C solid)
        IV  : high growth rate, high barrier  (profile IV,  Fig 2C dashed)

    Read off the published cross-sections (Fig 2 B/C, MHW datum):
      - I/II are WIDER (interior ~40-60 cells subaerial) and HIGHER
        (interior ~1.5-2.2 m MHW); II slightly higher than I.
      - III/IV are NARROWER (III interior drops to bay quickly, ~negative; IV
        stays ~1.5 m for ~30 cells).
    Dune heights initialized 0.4-0.6 m above the berm for all ([P1] sec 2.3).

    ASSUMPTION: the exact Hog Island topographies are not distributed; these are
    idealized profiles matching the published cross-sections' width and height."""
    L = p.segment_length
    # Interiors slope gently DOWN landward (front higher than back) so that SLR
    # floods the barrier gradually from the bay side -> the subaerial width
    # narrows progressively (instead of the whole flat interior drowning at
    # once), which lets the width-based abandonment criteria trigger before
    # complete drowning, as in the papers.
    if config == "I":      # low growth, low barrier: wide; crest ~1.85 near the
        # front, sloping gently DOWN to the bay so SLR narrows it progressively.
        # The crest is kept high enough that a NOURISHED (held-in-place)
        # community can persist for ~130-180 yr under accelerated SLR ([P2]),
        # while still giving a natural-baseline mean elevation ~1.3-1.4 m ([P1]).
        W = 50
        prof = np.concatenate([
            np.linspace(p.berm, 1.85, 4),         # rise from toe to crest
            np.linspace(1.85, 1.2, 32),           # broad interior plateau slope
            np.linspace(1.1, -0.8, 14)])          # back-barrier ramp to bay
    elif config == "II":   # low growth, high barrier: wider & higher than I
        W = 52
        prof = np.concatenate([
            np.linspace(p.berm, 2.1, 4),
            np.linspace(2.1, 1.55, 34),
            np.linspace(1.45, -0.8, 14)])
    elif config == "III":  # high growth, low barrier: LOWEST & NARROWEST
        # ~10 subaerial cells (~100 m), peaking ~1.7 m then dropping steeply to
        # the bay ([P1] Fig 2C solid, "lowest and narrowest").  Lowest config so
        # it narrows fastest under managed (overwash-blocked) SLR.
        W = 22
        prof = np.linspace(1.7, -1.7, W)
    elif config == "IV":   # high growth, high barrier: narrow, ~1.5 m
        W = 28
        prof = np.linspace(1.7, 0.9, W)
        prof[:2] = np.linspace(p.berm, prof[2], 2)
        prof[-7:] = np.linspace(prof[-7], -1.0, 7)
    else:
        raise ValueError(f"unknown config {config!r}")
    interior = np.tile(prof[:, None], (1, L))
    interior += rng.uniform(-0.04, 0.04, size=interior.shape)
    # dune growth rate ranges for low/high growth
    if config in ("I", "II"):
        p.rmin, p.rmax = 0.15, 0.45      # low growth rate
    else:
        p.rmin, p.rmax = 0.45, 0.85      # high growth rate
    Hd0 = rng.uniform(p.init_dune_lo, p.init_dune_hi)
    dune = np.full((p.dune_width, L), Hd0)
    dune += rng.uniform(-0.03, 0.03, size=dune.shape)
    return interior, np.clip(dune, 0.0, None)


# convenient config -> (growth, barrier) labels
CONFIG_LABELS = {
    "I": "low dune growth rate, low barrier",
    "II": "low dune growth rate, high barrier",
    "III": "high dune growth rate, low barrier",
    "IV": "high dune growth rate, high barrier",
}


def build_segment(config, mode="natural", seed=0, storms=None, **kw):
    """Convenience: build one Segment with initial config and a management mode.
    Extra keyword args override Params fields (e.g. dune_design_height=3.0)."""
    p = Params(mode=mode, seed=seed)
    for k, v in kw.items():
        setattr(p, k, v)
    rng = np.random.default_rng(seed)
    interior, dune = make_initial_config(config, p, rng)
    return Segment(p, storms=storms, rng=rng,
                   init_interior=interior, init_dune=dune)


if __name__ == "__main__":
    # smoke test: one natural + one roadway segment for each config
    storms = cascade_storms(seed=1)
    print("CASCADE smoke test (300 yr)")
    for cfg in ["I", "II", "III", "IV"]:
        s_nat = build_segment(cfg, "natural", seed=3, storms=storms)
        c = Cascade([s_nat]); c.run(300)
        s_road = build_segment(cfg, "roadway", seed=3, storms=storms,
                               dune_design_height=2.0)
        c2 = Cascade([s_road]); c2.run(300)
        d_nat = c.diagnostics()["segments"][0]
        d_road = c2.diagnostics()["segments"][0]
        print(f"  cfg {cfg:3s}: nat elev {d_nat['elevation'][-1]:.2f}m "
              f"width {d_nat['width'][-1]:.0f}m | "
              f"road abandon yr {d_road['abandoned_year']}, "
              f"relocs {d_road['n_road_relocations']}, "
              f"drown {d_road['drowned']}")
