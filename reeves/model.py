"""
Barrier3D -- spatially-explicit exploratory barrier-island model.

Reproduced FROM SCRATCH from the two papers (no published Barrier3D code used):

  Reeves, I. R. B., Moore, L. J., Murray, A. B., Anarde, K. A., & Goldstein,
    E. B. (2021). "Dune dynamics drive discontinuous barrier retreat."
    Geophys. Res. Lett., 48, e2021GL092958.   [paper "2021"]

  Reeves, I. R. B., Goldstein, E. B., Moore, L. J., & Zinnert, J. C. (2022).
    "Exploring the impacts of shrub-overwash feedbacks in coastal barrier
    systems with an ecological-morphological model."  JGR Earth Surf., 127,
    e2021JF006397.   [paper "2022"]

The two papers describe the SAME model (Barrier3D); 2022 adds a shrub module.
The detailed flow-routing / shoreface equations live in the papers' Supporting
Information (Text S1), which is NOT included in the supplied PDFs.  Those parts
are therefore reconstructed from the prose descriptions in both papers (cited
inline below), the cellular flow-routing scheme of Murray & Paola (1994, 1997),
and the shoreface/shoreline relaxation of Lorenzo-Trueba & Ashton (2014) that
the papers say Barrier3D uses.  Where a quantity is underspecified, the
assumption is flagged with "ASSUMPTION".

================================================================================
CENTRAL MECHANISM (2021): DUNE-HEIGHT BISTABILITY
================================================================================
Each year a dune grows logistically toward Hd_max:
    Hd <- Hd + r*Hd*(1 - Hd/Hd_max)                                  (eq. dune)
Storm dune erosion uses the Goldstein & Moore (2016) predictor.  The paper
prints it (2021, between Figs 1 and 2) as the fractional change in dune
ELEVATION as a function of the runup elevation relative to the pre-storm dune
elevation, BOTH normalized by the pre-storm dune elevation Zd = Zt + Hd:
    x   = Rhigh / Zd
    dZd = Zd * x / (8.8 + x*(x - 4.6))     (only where Rhigh > Zd)   (eq. ero)
The denominator x^2 - 4.6x + 8.8 has no real roots (>0 everywhere, min 3.51 at
x=2.3), so dZd is a smooth bump: tall dunes (large Zd -> small x) are nearly
immune except to the very largest storms; low dunes (small Zd -> large x) are
strongly eroded.  Combined with logistic regrowth and a stochastic storm
count, this produces the two stable dune states (tall/overwash-resistant and
low/overwash-vulnerable) and the BISTABLE regime on the diagonal of the
(Ns, r-bar) plane where storm return period ~ dune-growth timescale, which is
exactly the structure of 2021 Fig 2.

Overwash flux is gated by dune height: water only overtops where Rhigh > crest.
Tall dunes -> little overwash -> barrier immobile (loses elevation/narrows by
passive back-barrier inundation).  Low dunes -> overwash -> aggradation +
landward translation (transgression).  Alternating dune states therefore drive
the alternating immobile/transgressive periods = DISCONTINUOUS RETREAT.

================================================================================
SHRUBS (2022 sec 2.3)
================================================================================
percent cover phi grows logarithmically to full cover in 9 yr; height
Hs = phi*Hs_max.  Seed dispersal (lognormal distance, random direction),
establishment filters (fronting-dune-height threshold OR > SprayDist from
shoreline; elevation range; unoccupied; interior).  Mortality: elevation out of
range, burial > 75% H, uproot erosion > 0.2 m, saline flooding of immature
shrubs (Q>5), shoreline erosion.  Living shrubs reduce overwash penetration
(Qi_eff = Qi*(1-Lambda)^phi); dead shrubs use Lambda*0.66.  The net effect is
to deposit washover closer to the front (narrower, more ocean-skewed barrier;
2022 Figs 2, 4) and to prolong immobile periods (2022 Figs 3, 5).
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np


# ===========================================================================
# Synthetic storm climatology  (2021 sec 2.1, Fig 1c)
# ===========================================================================
# The real list comes from the Wahl et al. (2016) copula model on a 35-yr Hog
# Island record and is not distributed with the PDFs.  We GENERATE a surrogate
# 10,000-storm population whose Rhigh marginal matches the histogram digitized
# from 2021 Fig 1c (mode ~0.65 m MSL, mean ~0.9 m, right-skewed tail to ~3.3 m).
# Duration and Rlow are correlated to Rhigh (Stockdon-style runup).  ASSUMPTION:
# marginal matched to Fig 1c; correlation structure simplified (no copula).
_FIG1C_RH = np.array([-0.2, -0.05, 0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 1.0, 1.15,
                      1.3, 1.45, 1.6, 1.75, 1.9, 2.05, 2.2, 2.35, 2.5, 2.65,
                      2.8, 2.95, 3.1, 3.25])
_FIG1C_CT = np.array([20, 60, 150, 300, 460, 600, 650, 640, 600, 520, 470, 420,
                      360, 310, 260, 210, 170, 130, 95, 70, 45, 28, 15, 6],
                     float)


def make_storm_list(n=10000, seed=0):
    """Structured synthetic storm population (2021 sec 2.1; Fig 1c).

    Columns: duration (hr), Rhigh (m above MSL), Rlow (m above MSL).
    Rhigh is sampled from the digitized 2021 Fig 1c marginal by inverse-CDF
    interpolation with small within-bin jitter; Rlow and duration are
    correlated to Rhigh.
    """
    rng = np.random.default_rng(seed)
    centres = _FIG1C_RH
    w = np.clip(_FIG1C_CT, 0, None)
    cdf = np.cumsum(w) / w.sum()
    u = rng.random(n)
    Rhigh = np.interp(u, cdf, centres)
    Rhigh = Rhigh + rng.uniform(-0.075, 0.075, size=n)
    Rhigh = np.clip(Rhigh, 0.0, 4.5)
    frac = np.clip(rng.normal(0.55, 0.12, size=n), 0.2, 0.9)
    Rlow = Rhigh * frac
    dur = np.clip(rng.normal(6.0 + 6.0 * (Rhigh - 0.9), 3.0, size=n), 1.0, 40.0)
    storms = np.empty((n, 3))
    storms[:, 0] = np.round(dur)
    storms[:, 1] = Rhigh
    storms[:, 2] = Rlow
    return storms


def storm_intensity_weights(Rhigh, shift):
    """Probability weights for selecting storms shifted by `shift` m in Rhigh.

    2021 sec 3.3: storms are binned by Rhigh, a beta distribution is fit, and
    shifted +/-0.15 m so higher/lower-Rhigh bins are preferentially chosen
    ("high"/"low" storm intensity); 0 == "observed".  We implement the shift as
    a Gaussian re-weighting of the storm list centred on (median(Rhigh)+shift).
    ASSUMPTION: Gaussian reweighting in place of the fitted beta (same effect).
    """
    if shift == 0.0:
        return None
    target = np.median(Rhigh) + shift
    w = np.exp(-0.5 * ((Rhigh - target) / 0.6) ** 2)
    return w / w.sum()


# ===========================================================================
# Parameters
# ===========================================================================
@dataclass
class Params:
    """Barrier3D parameters.  Units: length m, time yr (storms sub-annual hr).

    Values from 2021 text + 2022 Table 1/Table 2 + Barrier3D prose; ASSUMPTIONs
    flagged for the underspecified shoreface / flow-routing constants (those
    lived in the missing Text S1).
    """
    # --- grid / domain ---
    dx: float = 10.0               # cell size [m]               (both papers)
    BarrierLength: int = 20        # alongshore cells (default reduced for speed;
                                   # papers use 50 cells = 500 m)
    DuneWidth: int = 1             # dune-domain rows Wd       (ASSUMPTION: 1 row)
    InteriorWidth0: int = 40       # initial interior cross-shore cells (=400 m;
                                   # surrogate for the Hog Island DEM segment)
    BayDepth: float = 3.0          # back-barrier bay depth [m] (2021 sec 2.3)

    # --- sea level ---
    RSLR: float = 0.004            # relative SLR [m/yr]        (2021: 4 mm/yr)

    # --- dunes ---
    # Hog Island dune ridges are 3-4 m NAVD88 (2022 sec 2.1); toe Zt = MHW =
    # 0.46 m NAVD88; so Hd_max above the toe ~ 2.5-3.5 m.  Hd_max = 3.0 m places
    # the bistable diagonal inside the paper's Ns=4-12 / r-bar=0.3-0.9 window.
    Dmax: float = 3.0              # max dune height above toe Hd_max [m]
    init_dune_lo: float = 0.1      # random initial dune height range (2022 sec 3)
    init_dune_hi: float = 1.4
    rmin: float = 0.35             # min dune growth rate [1/yr]
    rmax: float = 0.85             # max dune growth rate [1/yr] (r-bar = 0.6)
    C1: float = 8.8               # Goldstein & Moore erosion coeff (2021 eq)
    C2: float = 4.6               # Goldstein & Moore erosion coeff (2021 eq)
    Zt: float = 0.46              # dune toe / MHW elevation above MSL [m]
                                   # (2022 Table 1: MHW = 0.46 m NAVD88)
    HdDiffuse: float = 0.65       # exp decay of Hd across dune rows (ASSUMPTION)

    # --- storms ---
    StormMean: float = 8.0         # mean # storms/yr (Ns)
    StormSD: float = 5.7           # sd of storms/yr (2021: from 35-yr record)
    StormShift: float = 0.0        # Rhigh shift for intensity expts [m]

    # --- overwash flow routing (Murray & Paola style) ---
    # Each overtopped dune cell injects a washover load proportional to the
    # freeboard (Rhigh - crest) and duration; the load is deposited along the
    # cross-shore profile with an exponential-decay penetration profile (flow
    # decelerates / percolates landward; Schwartz 1982).  Constants tuned so
    # washover fluxes are ~10^3-10^4 m3/m over 1000 yr (2022 Figs 2b, 4b) and
    # low-dune years exceed the 0.5 m/yr transgression threshold while tall-dune
    # years stay below it (2021 immobile/transgressive split).  ASSUMPTION.
    Kow: float = 3.0              # washover load coefficient [m3 per m freeboard
                                   #   per hr per column] (ASSUMPTION, calibrated)
    OwExp: float = 1.5            # freeboard exponent in load           (ASSUMP)
    Lpen: float = 20.0            # baseline cross-shore penetration scale (cells)
    LpenShrub: float = 2.5        # (retained for reference; shrub blocking is
                                   #   now applied per-cell via (1-Lambda)^phi)

    # --- shoreline / shoreface (LTA 2014) ---
    DShoreface: float = 10.0      # shoreface toe depth DT [m]     (LTA default)
    s_sf_eq: float = 0.02         # equilibrium shoreface slope    (LTA default)
    k_sf: float = 5000.0          # shoreface response rate K [m3/m/yr] (ASSUMP)
    Gow: float = 0.08            # translating-flux -> shoreline coupling gain
                                   #   (ASSUMPTION; calibrated so equilibrium
                                   #   widths ~250 m and shoreline ~600-1200 m /
                                   #   1000 yr match 2022 Fig 2)

    # --- shrubs (2022 Table 1) ---
    shrubs_on: bool = False
    Lambda: float = 0.15          # max flow reduction at full cover
    DeadFrac: float = 0.66        # dead-shrub flow-reduction multiplier
    # Dshrub = 2.29 m MHW threshold fronting-dune crest for establishment.
    # Crest elevation in the model is Zt + Hd (m MSL); 2.29 m MHW + 0.46 = 2.75
    # m MSL, i.e. Hd >= 2.29 m above the toe.  (2022 sec 2.3.2: "~2.75 m".)
    Dshrub: float = 2.29          # threshold dune HEIGHT above toe [m]
    SprayDist: int = 13           # cells (130 m) from foredune crest shrubs can
                                   #   establish without a dune (2022 sec 2.3.2)
    Zshrub_min: float = 0.74      # min surface elev for shrubs [m MHW]
    Zshrub_max: float = 1.84      # max surface elev for shrubs [m MHW]
    Hs_max: float = 5.3           # max shrub height [m]
    Tfruit: int = 5               # age to start producing seeds [yr]
    Female: float = 0.5           # proportion female
    GermRate: float = 0.6         # germination rate
    Seedmin: int = 1000           # min seeds/yr/shrub
    Seedmax: int = 10000          # max seeds/yr/shrub
    Disp_mu: float = -0.721891    # lognormal seed dispersal mean (km)
    Disp_sigma: float = 1.5       # lognormal seed dispersal sd
    BurialLimit: float = 0.75     # burial fraction of height -> death
    UprootLimit: float = -0.2     # erosion depth (m) -> uproot
    SalineLimit: float = 5.0      # discharge -> kills immature shrubs [m3/hr]
    FullCoverYears: int = 9       # years to reach full cover (log growth)
    SeedMax_per_plant: int = 40   # cap dispersed seeds/plant (runtime; ASSUMP)
    seed_region: str = "all"      # "all" -> drop annual repop seed anywhere;
                                   # "front100" -> only first 100 m alongshore
                                   #   (2022 Fig 6/7 expansion experiments)

    seed: int = 0                 # RNG seed


# ===========================================================================
# Dune erosion predictor (Goldstein & Moore 2016, eq ero)
# ===========================================================================
def dune_erosion_drop(Hd, Rhigh, C1=8.8, C2=4.6, Zt=0.46):
    """Vertical dune-crest drop for cells overtopped by a storm (eq. ero).

    Goldstein & Moore (2016) predictor as printed in 2021: the change in dune
    ELEVATION normalized by pre-storm dune elevation Zd = Zt + Hd, as a function
    of x = Rhigh / Zd:
        dZd = Zd * x / (C1 + x*(x - C2)),   only where Rhigh > Zd.
    Returns drops in [0, Hd].  Hd, Rhigh may be arrays.
    """
    Hd = np.asarray(Hd, float)
    R = np.asarray(Rhigh, float)
    Zd = Zt + Hd
    x = R / np.maximum(Zd, 1e-6)
    frac = x / (C1 + x * (x - C2))
    drop = frac * Zd
    overtop = R > Zd
    drop = np.where(overtop & np.isfinite(drop), drop, 0.0)
    return np.clip(drop, 0.0, Hd)


def _front_align_max(a, b):
    """Element-wise max of two front-aligned (row 0 = front) 2-D arrays whose
    row counts may differ (the interior grows rows landward mid-year).  Pads the
    shorter one with zeros at the back before taking the max."""
    na, nb = a.shape[0], b.shape[0]
    n = max(na, nb)
    ncol = b.shape[1] if b.size else (a.shape[1] if a.size else 0)
    out = np.zeros((n, ncol))
    if a.size:
        out[:na, :] = a
    if b.size:
        out[:nb, :] = np.maximum(out[:nb, :], b)
    return out


# ===========================================================================
# The model
# ===========================================================================
class Barrier3D:
    """Spatially-explicit barrier-island model (Barrier3D)."""

    def __init__(self, p: Params, storms=None, init_interior=None,
                 init_dune=None):
        self.p = p
        self.rng = np.random.default_rng(p.seed)
        self.storms = storms if storms is not None else make_storm_list(seed=p.seed)
        self._iw = storm_intensity_weights(self.storms[:, 1], p.StormShift)

        L = p.BarrierLength
        # dune growth rate per alongshore cell (random in [rmin, rmax])
        self.r_cells = self.rng.uniform(p.rmin, p.rmax, size=L)

        # dune height field Hd[row, along], row 0 = frontmost
        if init_dune is None:
            Hd0 = self.rng.uniform(p.init_dune_lo, p.init_dune_hi)
            self.Hd = np.zeros((p.DuneWidth, L))
            for j in range(p.DuneWidth):
                self.Hd[j, :] = Hd0 * (p.HdDiffuse ** j)
            self.Hd += self.rng.uniform(-0.1, 0.1, size=self.Hd.shape)
            self.Hd = np.clip(self.Hd, 0.0, p.Dmax)
        else:
            self.Hd = np.array(init_dune, float)

        # interior elevation field (above MSL), [row, along], row 0 frontmost
        if init_interior is None:
            self.interior = self._default_interior(p, L)
        else:
            self.interior = np.array(init_interior, float)

        # shoreface / shoreline state (LTA): x_s shoreline position (+landward)
        self.x_s = 0.0
        self.s_sf = p.s_sf_eq               # shoreface slope starts at eq
        self._last_cell = 0

        # shrub state (per interior cell)
        self._alloc_shrubs()

        # diagnostics
        self.t = 0
        self.history = {k: [] for k in (
            "shoreline", "width", "volume", "overwash", "dune_height",
            "shrub_count", "shrub_front", "drowned")}
        self.cum_overwash = 0.0        # cumulative washover flux [m3/m]
        self._year_trans_vol = 0.0     # translating washover volume this year [m3]
        self.drowned = False
        self.vol_profile_sum = None    # accumulator for cross-shore volume dist
        self.vol_profile_n = 0

    # ------------------------------------------------------------------
    def _alloc_shrubs(self):
        s = self.interior.shape
        self.shrub_age = np.zeros(s)
        self.shrub_dead = np.zeros(s, bool)
        self.shrub_female = np.zeros(s, bool)
        self.shrub_estab_elev = np.full(s, np.nan)
        self.shrub_dead_cover = np.zeros(s)

    def _default_interior(self, p, L):
        """Initial interior: gentle wedge from front (near dune toe) to bay.

        ASSUMPTION surrogate for the Hog-Island DEM (not distributed): interior
        starts near the toe elevation at the front and decreases landward, with
        low alongshore white noise.
        """
        W = p.InteriorWidth0
        crest = max(p.Zt + 0.6, 1.2)
        prof = np.linspace(crest, 0.4, W)
        I = np.tile(prof[:, None], (1, L))
        I += self.rng.uniform(-0.05, 0.05, size=I.shape)
        return I

    # ------------------------------------------------------------------
    @property
    def dune_crest(self):
        """Frontmost dune crest elevation above MSL = toe + Hd[0]."""
        return self.p.Zt + self.Hd[0, :]

    def interior_width(self):
        """Subaerial interior width per alongshore cell (# cells above MHW)."""
        return (self.interior > self.p.Zt).sum(axis=0)

    def mean_width_m(self):
        return float(self.interior_width().mean()) * self.p.dx

    def max_width_cells(self):
        return int(self.interior_width().max())

    def mean_dune_height(self):
        return float(np.mean(self.Hd[0, :]))

    # ==================================================================
    # one model year
    # ==================================================================
    def step(self):
        p = self.p
        if self.drowned:
            return
        # (1) RSLR: Lagrangian lowering of all elevations
        self.interior -= p.RSLR
        # (2) dune logistic growth (toe held fixed -> dunes at Dmax keep up)
        self._grow_dunes()
        # (3) shrubs: growth + dispersal/establishment (start of year)
        if p.shrubs_on:
            self._shrub_growth()
            self._shrub_disperse()
        # (4) storms: dune erosion + overwash
        self._year_trans_vol = 0.0
        year_overwash, year_maxQ = self._do_storms()
        self.cum_overwash += year_overwash
        # (5) shoreline / shoreface update (LTA): driven by the TRANSLATING flux
        #     (sediment delivered past the frontal zone / to the back), per unit
        #     alongshore length
        year_trans = self._year_trans_vol / (p.BarrierLength * p.dx)
        self._shoreline_change(year_trans)
        # (6) shrub mortality from this year's changes
        if p.shrubs_on:
            self._shrub_mortality(year_maxQ)
        # (7) drowning check (2022: max subaerial width < 1 cell)
        if self.max_width_cells() < 1:
            self.drowned = True
        # diagnostics
        self._record(year_overwash)
        self.t += 1

    # ------------------------------------------------------------------
    def _grow_dunes(self):
        p = self.p
        Hd = self.Hd
        for j in range(p.DuneWidth):
            rr = self.r_cells * (p.HdDiffuse ** j if j > 0 else 1.0)
            Hd[j, :] = Hd[j, :] + rr * Hd[j, :] * (1.0 - Hd[j, :] / p.Dmax)
        # seed a tiny embryo so a fully-flattened dune can regrow logistically
        Hd[0, :] = np.maximum(Hd[0, :], 0.02)
        np.clip(Hd, 0.0, p.Dmax, out=Hd)

    # ------------------------------------------------------------------
    def _do_storms(self):
        """Draw the year's storms; erode dunes and route overwash.

        Returns (overwash flux this year [m3/m], max discharge proxy this year).
        """
        p = self.p
        nstorm = max(0, int(round(self.rng.normal(p.StormMean, p.StormSD))))
        total_ow_vol = 0.0   # m3 over whole segment
        # front-aligned max discharge proxy (interior may gain rows mid-year)
        year_maxQ = np.zeros((0, p.BarrierLength))
        for _ in range(nstorm):
            if self._iw is None:
                idx = self.rng.integers(0, len(self.storms))
            else:
                idx = self.rng.choice(len(self.storms), p=self._iw)
            dur, Rhigh, Rlow = self.storms[idx]
            # dune erosion (crest height above toe)
            drop = dune_erosion_drop(self.Hd[0, :], Rhigh, p.C1, p.C2, Zt=p.Zt)
            self.Hd[0, :] -= drop
            np.clip(self.Hd, 0.0, p.Dmax, out=self.Hd)
            # overwash where Rhigh exceeds dune crest
            overtop = Rhigh > self.dune_crest
            if overtop.any():
                vol, Qcell = self._route_overwash(Rhigh, dur, overtop)
                total_ow_vol += vol
                if p.shrubs_on:
                    year_maxQ = _front_align_max(year_maxQ, Qcell)
        return total_ow_vol / (p.BarrierLength * p.dx), year_maxQ

    # ------------------------------------------------------------------
    def _route_overwash(self, Rhigh, dur, overtop):
        """Cellular landward washover routing (Murray & Paola 1994/1997 style).

        Each overtopped dune column injects a sediment load proportional to the
        freeboard (Rhigh - crest) and storm duration (this is sediment scoured
        from the shoreface/beach).  The load is deposited along the cross-shore
        profile with an exponential-decay penetration profile (flow decelerates
        / percolates / spreads landward; Schwartz 1982).  Shrubs SHORTEN the
        penetration scale (frictional drag -> deposition closer to the front;
        2022 sec 2.3.4), making barriers narrower and more ocean-skewed.

        Returns (total sediment volume deposited [m3], per-cell discharge proxy).
        """
        p = self.p
        I = self.interior
        W, L = I.shape
        cell_area = p.dx * p.dx

        free = np.maximum(0.0, Rhigh - self.dune_crest)        # (L,) m freeboard
        load = np.where(overtop, p.Kow * (free ** p.OwExp) * max(dur, 1.0), 0.0)
        load = load.astype(float)                              # m3 per column
        if load.sum() <= 0:
            return 0.0, np.zeros_like(I)

        base_depfrac = 1.0 - np.exp(-1.0 / max(p.Lpen, 0.5))   # scalar
        phi = None
        track_Q = p.shrubs_on
        if p.shrubs_on:
            phi = self._shrub_cover()                           # (W,L)

        deposited = np.zeros_like(I)
        Qcell = np.zeros_like(I) if track_Q else None
        remaining = load.copy()                                 # (L,)
        # Overwash deposits as a thin sheet that aggrades the interior toward an
        # equilibrium "washover berm" elevation (sheet-flow cannot pile sediment
        # arbitrarily high right behind the dune); any sediment a cell cannot
        # accept is carried to the next landward cell (Murray & Paola routing).
        # This prevents an artificial frontal spike and keeps the first interior
        # row near berm level, so dunes promoted to the back on shoreline retreat
        # stay LOW when the system is in its low-dune (transgressive) state.
        # SHRUBS: a living/dead shrub cell reduces the discharge it passes to its
        # landward neighbour by (1-Lambda)^phi (2022 eq. Qi_eff); that blocked
        # fraction deposits IN the shrub cell (trapped washover, building front
        # relief), so less sediment reaches the back -> narrower, ocean-skewed
        # barrier, and longer immobility because the translating flux is starved.
        berm = p.Zt + 1.1                                       # berm cap [m MSL]
        berm_shrub = p.Zt + 1.6                                 # shrubs trap more
        # "translating" flux = sediment delivered past the frontal third of the
        # interior (this is what actually rolls the barrier over / removes sand
        # from the shoreface for landward transport).  Sediment trapped frontally
        # by shrubs does NOT translate the barrier, so shrubs starve this flux,
        # prolonging immobility (2022 sec 3.1).
        front_third = max(2, W // 3)
        trans_vol = 0.0
        for row in range(W):
            if remaining.sum() <= 1e-9:
                break
            if track_Q:
                Qcell[row, :] = remaining / cell_area
            depfrac = base_depfrac
            cap = berm
            if phi is not None and np.any(phi[row, :] > 0):
                lam = np.where(self.shrub_dead[row, :], p.Lambda * p.DeadFrac,
                               p.Lambda)
                block = 1.0 - (1.0 - lam) ** phi[row, :]        # blocked fraction
                depfrac = depfrac + (1.0 - depfrac) * block
                cap = np.where(phi[row, :] > 0, berm_shrub, berm)
            dep = remaining * depfrac                            # (L,) m3
            headroom = np.maximum(cap - I[row, :], 0.0) * cell_area
            np.minimum(dep, headroom, out=dep)
            deposited[row, :] += dep / cell_area
            remaining -= dep
            if row >= front_third:
                trans_vol += float(dep.sum())

        self.interior += deposited
        # Whatever load reaches the back-barrier shoreline builds washover fans
        # that prograde the back-barrier and let the barrier TRANSLATE landward
        # (2021 sec 2.3).  Shrubs deplete the load earlier, so less reaches the
        # back and the barrier narrows (2022).
        back_vol = float(remaining.sum())
        if back_vol > 1e-9:
            self._extend_backbarrier(remaining)
        trans_vol += back_vol

        if Qcell is None:
            Qcell = np.zeros((0, L))
        self._year_trans_vol += trans_vol
        return float(np.sum(deposited) * cell_area), Qcell

    def _extend_backbarrier(self, load):
        """Distribute washover reaching the back across new bay-margin cells,
        raising them toward subaerial and extending the barrier landward
        (2021 sec 2.3).  Lets the barrier translate during transgression.
        """
        p = self.p
        W, L = self.interior.shape
        cell_area = p.dx * p.dx
        ncell = 5
        decay = np.exp(-np.arange(ncell) / 2.0)
        decay /= decay.sum()
        # count trailing all-submerged rows (vectorized)
        row_submerged = (self.interior <= 0.0).all(axis=1)      # (W,)
        n_bay_back = 0
        for sub in row_submerged[::-1]:
            if sub:
                n_bay_back += 1
            else:
                break
        need = ncell + 2 - n_bay_back
        if need > 0:
            # new margin cells start at shallow bay-margin elevation (just below
            # MSL) so a storm's load can raise them to subaerial; ASSUMPTION
            extra = np.full((need, L), -0.35)
            self.interior = np.vstack([self.interior, extra])
            if p.shrubs_on:
                z = lambda: np.zeros((need, L))
                self.shrub_age = np.vstack([self.shrub_age, z()])
                self.shrub_dead = np.vstack([self.shrub_dead, z().astype(bool)])
                self.shrub_female = np.vstack([self.shrub_female, z().astype(bool)])
                self.shrub_estab_elev = np.vstack(
                    [self.shrub_estab_elev, np.full((need, L), np.nan)])
                self.shrub_dead_cover = np.vstack([self.shrub_dead_cover, z()])
            W = self.interior.shape[0]
            n_bay_back += need
        first_bay = W - n_bay_back
        for k in range(ncell):
            r = first_bay + k
            if 0 <= r < W:
                self.interior[r, :] += load * decay[k] / cell_area

    # ------------------------------------------------------------------
    def _shoreline_change(self, year_overwash_flux):
        """LTA (2014)-style coupled shoreline & shoreface evolution.

        Shoreline change = (a) Bruun background retreat from RSLR; (b) landward
        translation driven by sediment removed from the upper shoreface by
        overwash (+ dune growth); (c) shoreface relaxation toward equilibrium
        slope.  KEY PROPERTY: when overwash ~ 0 (tall-dune, immobile periods)
        the only shoreline motion is the modest Bruun term, so the SCR stays
        below the 0.5 m/yr immobility threshold; high-overwash (low-dune) years
        push the SCR well above it -> transgression.
        """
        p = self.p
        DT = p.DShoreface
        H = p.Zt + self.mean_dune_height()          # barrier height scale
        Qow = year_overwash_flux                    # m3/m removed this year

        # (a) Bruun background retreat
        bruun = p.RSLR / p.s_sf_eq
        # (b) overwash-driven shoreline advance: removing Qow from the upper
        #     shoreface forces the shoreline landward by Qow / active height
        dxs_ow = p.Gow * Qow / max(H, 0.5)
        # (c) shoreface slope relaxes toward equilibrium (LTA eq 4 form).  Net
        #     overwash steepens the upper shoreface; the relaxation flux imports
        #     sediment and translates the shoreline a small extra amount.
        # track slope steepening from this year's removed volume, then relax
        self.s_sf += 0.0008 * Qow / DT              # steepen (ASSUMPTION scale)
        Qsf = p.k_sf * (p.s_sf_eq - self.s_sf)      # <0 when too steep
        dxs_relax = -2.0 * Qsf * (H + DT) / (2.0 * H + DT) ** 2
        self.s_sf += (p.s_sf_eq - self.s_sf) * 0.25  # relax 25%/yr toward eq

        dxs = bruun + dxs_ow + dxs_relax
        self.x_s += max(dxs, 0.0)                    # shoreline only retreats

        # discrete grid migration: erode whole cells landward
        ncross = int(np.floor(self.x_s / p.dx) - self._last_cell)
        if ncross > 0:
            for _ in range(ncross):
                self._erode_one_cell()
            self._last_cell = int(np.floor(self.x_s / p.dx))

    # ------------------------------------------------------------------
    def _erode_one_cell(self):
        """Shoreline retreats one cell (2021/2022 sec 2.2): drop the front dune
        row; the first interior row becomes the back dune row (retaining its
        elevation as Hd); the interior loses its front row.  Shrubs in the lost
        front row are removed (shoreline-erosion mortality, 2022 sec 2.3.3.5).
        """
        p = self.p
        promoted = self.interior[0, :]
        newHd = np.empty_like(self.Hd)
        if p.DuneWidth == 1:
            newHd[0, :] = np.clip(promoted - p.Zt, 0.0, p.Dmax)
        else:
            newHd[:-1, :] = self.Hd[1:, :]
            newHd[-1, :] = np.clip(promoted - p.Zt, 0.0, p.Dmax)
        self.Hd = newHd
        if self.interior.shape[0] > 1:
            self.interior = self.interior[1:, :]
            if p.shrubs_on:
                self.shrub_age = self.shrub_age[1:, :]
                self.shrub_dead = self.shrub_dead[1:, :]
                self.shrub_female = self.shrub_female[1:, :]
                self.shrub_estab_elev = self.shrub_estab_elev[1:, :]
                self.shrub_dead_cover = self.shrub_dead_cover[1:, :]

    # ==================================================================
    # SHRUB MODULE (2022 sec 2.3)
    # ==================================================================
    def _shrub_cover(self):
        """Percent cover phi[row,along] in [0,1]; log growth to full in 9 yr."""
        a = self.shrub_age.astype(float)
        with np.errstate(invalid="ignore", divide="ignore"):
            phi = np.log1p(a) / np.log1p(self.p.FullCoverYears)
        phi = np.clip(phi, 0.0, 1.0)
        return np.where(self.shrub_age > 0, phi, 0.0)

    def _shrub_growth(self):
        alive = (self.shrub_age > 0) & (~self.shrub_dead)
        self.shrub_age[alive] += 1

    def _shrub_disperse(self):
        """Seed dispersal + establishment (2022 sec 2.3.2)."""
        p = self.p
        W, L = self.interior.shape
        rng = self.rng
        # annual repopulation seed
        if p.seed_region == "front100":
            ncol = max(1, int(round(100.0 / p.dx)))
            self._try_establish(rng.integers(0, W), rng.integers(0, min(ncol, L)))
        else:
            self._try_establish(rng.integers(0, W), rng.integers(0, L))

        fruit = ((self.shrub_age >= p.Tfruit) & self.shrub_female
                 & (~self.shrub_dead))
        rows, cols = np.where(fruit)
        for r0, c0 in zip(rows, cols):
            nseed = rng.integers(p.Seedmin, p.Seedmax + 1)
            nseed = rng.binomial(nseed, p.GermRate)
            if nseed <= 0:
                continue
            nseed = min(nseed, p.SeedMax_per_plant)   # runtime cap (ASSUMPTION)
            dist_km = rng.lognormal(p.Disp_mu, p.Disp_sigma, size=nseed)
            ang = rng.uniform(0, 2 * np.pi, size=nseed)
            dcells = dist_km * 1000.0 / p.dx
            dr = np.round(r0 + dcells * np.sin(ang)).astype(int)
            dc = np.round(c0 + dcells * np.cos(ang)).astype(int)
            dc = np.mod(dc, L)                         # alongshore periodic
            for rr, cc in zip(dr, dc):
                if 0 <= rr < W:
                    self._try_establish(rr, cc)

    def _try_establish(self, r, c):
        p = self.p
        W, L = self.interior.shape
        if not (0 <= r < W and 0 <= c < L):
            return
        if self.shrub_age[r, c] > 0:
            return
        elev_mhw = self.interior[r, c] - p.Zt          # elev relative to MHW
        if not (p.Zshrub_min <= elev_mhw <= p.Zshrub_max):
            return
        dune_ok = self.Hd[0, c] >= p.Dshrub            # fronting dune tall enough
        far_ok = r >= p.SprayDist                       # or far from shoreline
        if not (dune_ok or far_ok):
            return
        self.shrub_age[r, c] = 1
        self.shrub_dead[r, c] = False
        self.shrub_female[r, c] = self.rng.random() < p.Female
        self.shrub_estab_elev[r, c] = self.interior[r, c]

    def _shrub_mortality(self, year_maxQ):
        """Apply mortality from this year's physical changes (2022 sec 2.3.3)."""
        p = self.p
        elev = self.interior
        elev_mhw = elev - p.Zt
        alive = (self.shrub_age > 0) & (~self.shrub_dead)
        # elevation out of range -> kill living
        out = alive & ((elev_mhw < p.Zshrub_min) | (elev_mhw > p.Zshrub_max))
        self.shrub_dead_cover[out] = self._shrub_cover()[out]
        self.shrub_dead[out] = True
        # dead shrub below MSL -> remove entirely
        gone = self.shrub_dead & (elev < 0.0)
        self._remove_shrub(gone)
        # saline flooding of immature (age==1) shrubs (discharge > SalineLimit)
        Q = np.zeros(elev.shape)
        nr = min(year_maxQ.shape[0], Q.shape[0]) if year_maxQ.size else 0
        if nr:
            Q[:nr, :] = year_maxQ[:nr, :]
        immature = (self.shrub_age == 1) & (Q > p.SalineLimit)
        self._remove_shrub(immature)
        # burial / uproot relative to establishment elevation
        with np.errstate(invalid="ignore"):
            change = elev - self.shrub_estab_elev
        Hs = np.maximum(self._shrub_cover() * p.Hs_max, 0.3)
        present = self.shrub_age > 0
        buried = present & np.isfinite(change) & (change > p.BurialLimit * Hs)
        self.shrub_dead[buried] = True
        removed = present & np.isfinite(change) & (change > Hs)        # >100% H
        uproot = present & np.isfinite(change) & (change < p.UprootLimit)
        self._remove_shrub(removed | uproot)

    def _remove_shrub(self, mask):
        self.shrub_age[mask] = 0
        self.shrub_dead[mask] = False
        self.shrub_estab_elev[mask] = np.nan
        self.shrub_dead_cover[mask] = 0.0

    def shrub_count(self):
        return int(((self.shrub_age > 0) & (~self.shrub_dead)).sum())

    def shrub_front_m(self, q=0.95):
        """Alongshore position of the shrub front [m] = q-quantile of the
        alongshore positions of all living-shrub cells (2022 sec 4)."""
        alive = (self.shrub_age > 0) & (~self.shrub_dead)
        cols = np.where(alive.any(axis=0))[0]
        if cols.size == 0:
            return 0.0
        return float(np.quantile(cols, q)) * self.p.dx

    # ==================================================================
    def volume_distribution(self, nbins=20):
        """Average normalized cross-shore distribution of subaerial volume
        (2022 Figs 2e, 4e): mean over recorded years of the fraction of barrier
        volume in each of nbins bins across the (normalized) interior width."""
        if self.vol_profile_sum is None or self.vol_profile_n == 0:
            return np.linspace(0, 1, nbins), np.zeros(nbins)
        prof = self.vol_profile_sum / self.vol_profile_n
        x = (np.arange(nbins) + 0.5) / nbins
        return x, prof

    def _accumulate_volume_profile(self, nbins=20):
        """Bin the current subaerial cross-shore volume profile (front->back)
        onto a normalized axis and accumulate (for Figs 2e/4e)."""
        col = np.maximum(self.interior - self.p.Zt, 0.0).sum(axis=1)  # per row
        sub = col[col > 0] if np.any(col > 0) else col
        if sub.sum() <= 0:
            return
        # normalized position front(0)->back(1) of the subaerial wedge
        n = len(sub)
        pos = (np.arange(n) + 0.5) / n
        edges = np.linspace(0, 1, nbins + 1)
        binned = np.zeros(nbins)
        idx = np.clip(np.digitize(pos, edges) - 1, 0, nbins - 1)
        for i, v in zip(idx, sub):
            binned[i] += v
        binned = binned / binned.sum()
        if self.vol_profile_sum is None:
            self.vol_profile_sum = np.zeros(nbins)
        self.vol_profile_sum += binned
        self.vol_profile_n += 1

    def _record(self, year_overwash):
        h = self.history
        h["shoreline"].append(self.x_s)
        h["width"].append(self.mean_width_m())
        vol = float(np.sum(np.maximum(self.interior - self.p.Zt, 0.0))
                    * self.p.dx ** 2)
        h["volume"].append(vol / (self.p.BarrierLength * self.p.dx))
        h["overwash"].append(self.cum_overwash)
        h["dune_height"].append(self.mean_dune_height())
        h["shrub_count"].append(self.shrub_count() if self.p.shrubs_on else 0)
        h["shrub_front"].append(self.shrub_front_m() if self.p.shrubs_on else 0.0)
        h["drowned"].append(self.drowned)
        # accumulate the volume profile over the last ~80% of the run
        self._accumulate_volume_profile()

    def run(self, years, record_profile_after=0):
        for y in range(years):
            self.step()
            if self.drowned:
                break
        return self.diagnostics()

    def diagnostics(self):
        d = {k: np.asarray(v, float) for k, v in self.history.items()
             if k != "drowned"}
        d["years"] = np.arange(len(d["shoreline"]), dtype=float)
        d["drowned"] = self.drowned
        d["drown_year"] = float(self.t) if self.drowned else np.nan
        return d


# ===========================================================================
# Behaviour classification (2021 sec 3; 2022 sec 3)
# ===========================================================================
def classify_retreat(shoreline, immob_thresh=0.5, dur_thresh=30):
    """Classify a shoreline trajectory as continuous or discontinuous.

    Discontinuous (punctuated) retreat if the run includes TWO OR MORE
    alternating periods of both transgression and relative immobility.
    Immobility (transgression) periods are >= 30 yr with shoreline change rate
    under (over) 0.5 m/yr.

    Returns (is_discontinuous, immobile_durations, transgressive_durations).
    """
    s = np.asarray(shoreline, float)
    if s.size < 2:
        return False, [], []
    scr = np.diff(s)
    state = np.where(scr >= immob_thresh, 1, 0)   # 1 transgress, 0 immobile
    runs = []
    cur, length = state[0], 1
    for v in state[1:]:
        if v == cur:
            length += 1
        else:
            runs.append((cur, length))
            cur, length = v, 1
    runs.append((cur, length))
    immob = [L for (st, L) in runs if st == 0 and L >= dur_thresh]
    trans = [L for (st, L) in runs if st == 1 and L >= dur_thresh]
    qual = [(st, L) for (st, L) in runs if L >= dur_thresh]
    alt, prev = 0, None
    for st, L in qual:
        if prev is not None and st != prev:
            alt += 1
        prev = st
    is_disc = (len(immob) >= 1 and len(trans) >= 1 and alt >= 2)
    return is_disc, immob, trans


if __name__ == "__main__":
    # smoke test: scan the (Ns, r-bar) plane and check bistability + retreat
    print("Barrier3D smoke test")
    for rbar, Ns in [(0.4, 12), (0.6, 8), (0.85, 4)]:
        rmin, rmax = rbar - 0.25, rbar + 0.25
        nd = 0
        Hd_lo = Hd_hi = 0
        for s in range(6):
            p = Params(BarrierLength=20, InteriorWidth0=30, StormMean=Ns,
                       rmin=rmin, rmax=rmax, RSLR=0.004, seed=s)
            m = Barrier3D(p)
            d = m.run(500)
            disc, im, tr = classify_retreat(d["shoreline"])
            nd += int(disc)
            dh = d["dune_height"][200:]
            Hd_lo += (dh < 0.5).mean()
            Hd_hi += (dh > 1.5).mean()
        print(f"  rbar={rbar:.2f} Ns={Ns:2d}: P(disc)={nd/6:.2f}  "
              f"final_width={d['width'][-1]:.0f}m  shoreline={d['shoreline'][-1]:.0f}m  "
              f"fracHd_low={Hd_lo/6:.2f} fracHd_high={Hd_hi/6:.2f}")
