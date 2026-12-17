"""
Waterbots -- an agent-based ("robot") overland-flow landscape-evolution model.

Reimplementation FROM SCRATCH of the model described in

    Peter K. Haff, "Waterbots," Chapter 9 in *Landscape Erosion and Evolution
    Modeling* (R.S. Harmon & W.W. Doe III, eds.), Kluwer/Plenum, New York, 2001,
    pp. 239-275.

The chapter is a scanned, text-layer-free document; all equations and rules below
were transcribed by reading rendered page images (page numbers cited inline).

------------------------------------------------------------------------------------
WHAT A WATERBOT IS  (p.241, Fig. 2)
------------------------------------------------------------------------------------
A waterbot is a discrete mobile agent representing a parcel (an "effective volume")
of water.  One waterbot is dropped onto a cell of a digital elevation model (DEM),
then routed downslope cell-by-cell -- to the lowest of its 8 neighbours (D8), or by
a stochastic downslope-weighted choice -- until it leaves the edge of the map or
reaches a local depression.  As it travels it picks up, carries and drops sediment
according to a simple LOCAL rule, updating the topography "on the fly" (p.243).

------------------------------------------------------------------------------------
SEDIMENT TRANSPORT RULES  (pp.242-247)
------------------------------------------------------------------------------------
General fluvial capacity (Eq. 1, p.242):     q_s = k q^n S^m
The chapter uses the LINEAR case n = m = 1 throughout the illustrative examples
(p.252: "it is assumed that the effective sediment transport algorithm ... is
linear").  For a single waterbot (p.244):

    capacity carried by one waterbot:   L_cap = k * R * dl * S          (Eq. 1, lin.)
                                              = k * q_cell * S,   q_cell = R*dl

The waterbot rule (p.242, italic):
    "Always carry an amount of sediment that is proportional to local slope."

Implemented at every cell visited:
    if  L_cap > load :  erode (pick up)  min(deficit, available alluvium)
    if  L_cap < load :  deposit          excess
    update cell elevation accordingly, then move on (p.243, topography "on the fly").

Stability (so a passing waterbot never reverses the local slope), Eq. 2/3 (p.244):
    k R S tau < (1/2) dz      <=>      k R tau < (1/2) dl       (von Neumann, Eq. 3)

BEDROCK EROSION  (Eqs. 5-7, pp.246-247).  Linear (v = mu = 1):
    (dz/dt)_br = k_br q^v S^mu                                          (Eq. 5)
    eroded bedrock thickness per waterbot:   dz_br = phi_br * R * dl * S / phi   (Eq. 7)
Combined bedrock-alluvial rule (p.247):
    (i)  if possible, carry sediment proportional to slope;
    (ii) if not enough alluvium, pick up what is available; if still under capacity,
         erode a thickness of bedrock per Eq. 7 (but don't erode more bedrock than the
         remaining capacity), converting it to a sediment thickness.

HILLSLOPE DIFFUSION ("diffusionbots", Eq. 4, p.245):  q_s,diff = D S
  (slope-dependent, independent of water discharge).  In the Black Mountains examples
  Haff assumes runoff dominates and diffusionbots are NOT deployed (p.246); provided
  here as an option for completeness.

------------------------------------------------------------------------------------
DIMENSIONLESS TRANSPORT NUMBERS  (Section 10, Eqs. 13-15, pp.261-263)
------------------------------------------------------------------------------------
    hillslope:  E_h = h_r / (k R tau S_h)                               (Eq. 13)
    channel:    E_c = min(h_r, k R tau S_h) / (k R tau S_c)             (Eq. 14)
    fan:        E_f = min(h_r + h_a, k R tau S_k) / (k R tau S_f)       (Eq. 15)
  >1 => aggradation / dynamic equilibrium when ==1 ; <1 => incision.

------------------------------------------------------------------------------------
NUMBERS OF WATERBOTS  (p.243)
------------------------------------------------------------------------------------
Uniform precipitation -> ~1 waterbot per cell -> ~P^2 waterbots for a P x P map.
Sediment calculations scale ~P^3 (each bot may traverse ~P cells).
"Iteration" = one pass of one population of waterbots over the DEM (p.243); long-term
evolution = repeated iterations dropping fresh populations (p.244: DEM_0 -> DEM_1 ...).
"""
from __future__ import annotations

import numpy as np

# D8 neighbour offsets (N, NE, E, SE, S, SW, W, NW) and step lengths.
_NEI = np.array([(-1, 0), (-1, 1), (0, 1), (1, 1),
                 (1, 0), (1, -1), (0, -1), (-1, -1)], dtype=int)
_DIAG = np.array([1.0, np.sqrt(2), 1.0, np.sqrt(2),
                  1.0, np.sqrt(2), 1.0, np.sqrt(2)])
_IDIAG = 1.0 / _DIAG
# plain-Python copies for the hot routing loop (avoid numpy scalar overhead)
_DI = [-1, -1, 0, 1, 1, 1, 0, -1]
_DJ = [0, 1, 1, 1, 0, -1, -1, -1]
_IDIAG_L = [float(v) for v in _IDIAG]


class WaterbotModel:
    """Agent-based waterbot landscape-evolution model on a square DEM.

    Parameters
    ----------
    z : 2-D array
        Initial surface elevation (bedrock + regolith/alluvium), metres.
    dl : float
        Cell size dl (m).  30 m in the chapter's USGS-DEM examples (p.243).
    k : float
        Linear transport coefficient (Eq. 1, dimensionless / per-length form;
        with q_cell = R*dl, capacity = k*R*dl*S).  Set k=0 for pure routing
        (no erosion), as in the drainage-network figures (p.256: "Because k=0,
        no erosion occurs").
    R : float
        Effective sediment-mobilising rainfall intensity per cell (p.244,
        q_cell = R*dl).  Acts as a flux scale.
    tau : float
        Time between iterations (p.244).  Sediment volume per bot ~ R*dl^2*S*tau.
    regolith : 2-D array or float
        Thickness h_r of erodible alluvium/regolith over bedrock (m).  np.inf =>
        always alluvial (transport-limited everywhere).
    bedrock_erodible : bool
        If True, bedrock below the regolith may be incised once alluvium is
        exhausted (Eq. 7).  If False, bedrock is a floor (p.260, bare-bedrock case).
    phi_br, phi : float
        Bedrock and deposited-sediment porosities for Eq. 7 (default 0/0.3).
    D : float
        Hillslope diffusivity for diffusionbots (Eq. 4).  0 => not deployed (default).
    stochastic : bool
        If True, route by downslope-weighted random choice (p.255, to reduce D8
        grid artifacts); else deterministic steepest descent.
    route_power : float
        Exponent on slope in the stochastic routing weights (w ~ S_down^p).
    rng : np.random.Generator or int or None
        Random source.
    """

    def __init__(self, z, dl=30.0, k=1.0e-3, R=1.0, tau=1.0,
                 regolith=np.inf, bedrock_erodible=True,
                 phi_br=0.0, phi=0.3, D=0.0,
                 stochastic=True, route_power=1.0, rng=None):
        self.z = np.asarray(z, float).copy()
        self.ny, self.nx = self.z.shape
        self.dl = float(dl)
        self.k = float(k)
        self.R = float(R)
        self.tau = float(tau)
        if np.isscalar(regolith):
            self.h_r = np.full_like(self.z, float(regolith))
        else:
            self.h_r = np.asarray(regolith, float).copy()
        # bedrock elevation = current surface minus available regolith
        self.bedrock = self.z - np.where(np.isfinite(self.h_r), self.h_r, 0.0)
        self.bedrock_erodible = bool(bedrock_erodible)
        self.phi_br = float(phi_br)
        self.phi = float(phi)
        self.D = float(D)
        self.stochastic = bool(stochastic)
        self.route_power = float(route_power)
        self.rng = np.random.default_rng(rng)

        # diagnostics accumulated over the most recent iteration
        self.waterbot_count = np.zeros_like(self.z)      # cells * #bots passing
        self.erosion_dep = np.zeros_like(self.z)         # net dz this iteration
        self.path_lengths = []                            # cells traversed per bot
        self.n_iter = 0

        # scratch buffers for the hot routing path
        self._bni = np.empty(8, dtype=np.intp)
        self._bnj = np.empty(8, dtype=np.intp)
        self._bsl = np.empty(8, dtype=float)
        self._bw = np.empty(8, dtype=float)
        self._ubuf = self.rng.random(1_000_000)
        self._ubuf_i = 0

    # ---------------------------------------------------------------- routing
    def _alluvium(self, i, j):
        """Available erodible alluvium thickness at (i,j) (Eq. (i)/(ii), p.247)."""
        h = self.h_r[i, j]
        return np.inf if not np.isfinite(h) else max(h, 0.0)

    def _next_uniform(self):
        """Fast source of U(0,1) draws (buffered for speed)."""
        if self._ubuf_i >= self._ubuf.size:
            self._ubuf = self.rng.random(self._ubuf.size)
            self._ubuf_i = 0
        u = self._ubuf[self._ubuf_i]
        self._ubuf_i += 1
        return u

    def _choose_downslope(self, i, j):
        """Return (ni, nj, slope) for the next cell, or None if a pit / edge.

        Deterministic: steepest descent.  Stochastic: pick among downslope
        neighbours with probability ~ (slope)^route_power (p.255).  Inlined and
        buffer-randomised for speed (this is the hot path -- millions of calls).
        """
        z = self.z
        z0 = z[i, j]
        ny, nx = self.ny, self.nx
        p = self.route_power
        idl = 1.0 / self.dl
        # accumulate downslope candidates into fixed buffers
        bni = self._bni; bnj = self._bnj; bsl = self._bsl; bw = self._bw
        nc = 0
        wsum = 0.0
        steep_d = -1
        steep_s = -1e300
        for d in range(8):
            ni = i + _DI[d]; nj = j + _DJ[d]
            if ni < 0 or nj < 0 or ni >= ny or nj >= nx:
                return ("EDGE", d, 0.0)        # leave the map (open boundary)
            slope = (z0 - z[ni, nj]) * idl * _IDIAG_L[d]
            if slope > steep_s:
                steep_s = slope; steep_d = d
            if slope > 0.0:
                bni[nc] = ni; bnj[nc] = nj; bsl[nc] = slope
                w = slope ** p
                bw[nc] = w
                wsum += w
                nc += 1
        if nc == 0:
            return None                        # local depression
        if not self.stochastic:
            d = steep_d
            return (i + _DI[d], j + _DJ[d], steep_s)
        # weighted choice via one uniform draw + cumulative scan
        u = self._next_uniform() * wsum
        acc = 0.0
        for c in range(nc):
            acc += bw[c]
            if u <= acc:
                return (bni[c], bnj[c], bsl[c])
        return (bni[nc - 1], bnj[nc - 1], bsl[nc - 1])

    # ----------------------------------------------------- single waterbot run
    def _run_one(self, i, j):
        """Route one waterbot from (i,j) downslope, eroding/depositing en route."""
        load = 0.0           # sediment volume currently carried (m^3-equiv: thickness)
        ncells = 0
        kqcell = self.k * self.R * self.dl   # capacity per unit slope = k*q_cell
        cell_area = self.dl * self.dl
        while True:
            self.waterbot_count[i, j] += 1
            ncells += 1
            nxt = self._choose_downslope(i, j)
            if nxt is None:
                # local depression: drop everything (p.246 conditioning context)
                self._deposit(i, j, load)
                load = 0.0
                break
            if nxt[0] == "EDGE":
                # leaving the map: carry remaining load off-map (p.243). The cell's
                # own slope toward the edge still allows one last transport step.
                break
            ni, nj, slope = nxt
            slope = max(slope, 0.0)
            # ---- sediment rule (linear, Eq.1; rules i/ii p.247) -----------
            capacity = kqcell * slope                       # thickness units
            if self.k > 0.0:
                if capacity > load:
                    # under capacity: pick up (erode) the deficit
                    want = capacity - load
                    alluv = self._alluvium(i, j)
                    take = min(want, alluv)
                    self._erode_alluvium(i, j, take)
                    load += take
                    want -= take
                    # rule (ii): if still under capacity, incise bedrock (Eq.7)
                    if want > 0 and self.bedrock_erodible:
                        # Eq.7 thickness, capped by remaining capacity 'want'
                        dz_br = self.phi_br * self.R * self.dl * slope / max(self.phi, 1e-9)
                        cut = min(want, dz_br) if dz_br > 0 else want
                        self._erode_bedrock(i, j, cut)
                        load += cut
                elif capacity < load:
                    # over capacity: deposit the excess
                    drop = load - capacity
                    self._deposit(i, j, drop)
                    load -= drop
            i, j = ni, nj
        self.path_lengths.append(ncells)
        return ncells

    def _erode_alluvium(self, i, j, thick):
        if thick <= 0:
            return
        self.z[i, j] -= thick
        if np.isfinite(self.h_r[i, j]):
            self.h_r[i, j] = max(self.h_r[i, j] - thick, 0.0)
        self.erosion_dep[i, j] -= thick

    def _erode_bedrock(self, i, j, thick):
        if thick <= 0:
            return
        self.z[i, j] -= thick
        self.bedrock[i, j] -= thick
        self.erosion_dep[i, j] -= thick

    def _deposit(self, i, j, thick):
        if thick <= 0:
            return
        self.z[i, j] += thick
        if np.isfinite(self.h_r[i, j]):
            self.h_r[i, j] += thick
        self.erosion_dep[i, j] += thick

    # ----------------------------------------------------------- conditioning
    def fill_pits(self, max_passes=200, eps=1e-3):
        """Pre-fill closed depressions ("conditioningbots", p.255).

        Priority-flood pit filling: raises every interior cell to at least the
        lowest spill elevation toward the map edge, so routed waterbots always
        reach the boundary.  (Haff fills pits iteratively by routing fill-bots;
        priority-flood gives the same hydrologically-conditioned surface.)
        """
        import heapq
        z = self.z
        ny, nx = self.ny, self.nx
        filled = np.full_like(z, np.inf)
        visited = np.zeros(z.shape, bool)
        h = []
        # seed with all edge cells
        for i in range(ny):
            for j in (0, nx - 1):
                heapq.heappush(h, (z[i, j], i, j))
                visited[i, j] = True
        for j in range(nx):
            for i in (0, ny - 1):
                if not visited[i, j]:
                    heapq.heappush(h, (z[i, j], i, j))
                    visited[i, j] = True
        while h:
            zc, i, j = heapq.heappop(h)
            filled[i, j] = zc
            for d in range(8):
                ni, nj = i + _NEI[d, 0], j + _NEI[d, 1]
                if 0 <= ni < ny and 0 <= nj < nx and not visited[ni, nj]:
                    visited[ni, nj] = True
                    nz = max(z[ni, nj], zc + eps)
                    heapq.heappush(h, (nz, ni, nj))
        added = np.maximum(filled - z, 0.0)
        self.z = filled
        # treat fill as alluvium where finite regolith is tracked
        fin = np.isfinite(self.h_r)
        self.h_r[fin] += added[fin]
        return added

    # ------------------------------------------------------------- iteration
    def iterate(self, n_drops=None, reset_diag=True, drop_mask=None):
        """One iteration: drop a fresh population of waterbots (p.243-244).

        n_drops : number of waterbots.  Default ~ one per cell (uniform
        precipitation, p.243) i.e. nx*ny.
        drop_mask : optional boolean array; if given, waterbots are only dropped
        on True cells (the precipitation 'cloud' footprint / contributing basin,
        p.252 'CONTRIBUTING AREA').  Cells outside are basin rim / off-map.
        """
        if n_drops is None:
            n_drops = self.nx * self.ny
        if reset_diag:
            self.waterbot_count[:] = 0
            self.erosion_dep[:] = 0
            self.path_lengths = []
        if drop_mask is not None:
            src_i, src_j = np.nonzero(drop_mask)
            pick = self.rng.integers(0, src_i.size, size=n_drops)
            ii, jj = src_i[pick], src_j[pick]
        else:
            # random drop cells (uniform precipitation over the whole map)
            ii = self.rng.integers(0, self.ny, size=n_drops)
            jj = self.rng.integers(0, self.nx, size=n_drops)
        for i, j in zip(ii, jj):
            self._run_one(int(i), int(j))
        if self.D > 0.0:
            self._diffuse()
        self.n_iter += 1
        return self.erosion_dep.copy()

    def _diffuse(self):
        """Hillslope diffusion step (Eq. 4) -- explicit, von Neumann-stable."""
        z = self.z
        lap = (-4 * z
               + np.roll(z, 1, 0) + np.roll(z, -1, 0)
               + np.roll(z, 1, 1) + np.roll(z, -1, 1)) / (self.dl ** 2)
        dt = 0.2 * self.dl ** 2 / max(self.D, 1e-12)  # stable explicit step
        self.z = z + self.D * dt * lap

    # ------------------------------------------------------------ diagnostics
    def contributing_area(self):
        """Number of waterbots passing each cell in the last iteration -> proxy
        for contributing/drainage area (p.256, Fig. 5)."""
        return self.waterbot_count.copy()

    def drainage_network(self, threshold):
        """Boolean channel mask: cells with > `threshold` waterbots passing
        (Figs. 5a/5b/5c: 1000-, 100-, 2-cell contributing-area thresholds)."""
        return self.waterbot_count > threshold

    def pseudo_hydrograph(self, outlet=None, nbins=None):
        """Distribution of travel distances (cells traversed) for waterbots
        arriving at the outlet -- the "pseudo-hydrograph" (Fig. 3, p.253).

        If outlet is None, use all routed waterbots (full map)."""
        lengths = np.asarray(self.path_lengths, float)
        if lengths.size == 0:
            return np.array([]), np.array([])
        if nbins is None:
            nbins = int(max(lengths.max(), 10))
        counts, edges = np.histogram(lengths, bins=nbins,
                                     range=(0, lengths.max() + 1))
        centers = 0.5 * (edges[:-1] + edges[1:])
        return centers, counts

    def hypsometry(self, nbins=50):
        """Hypsometric curve: relative area a/A vs relative elevation h/H."""
        z = self.z.ravel()
        zmin, zmax = z.min(), z.max()
        if zmax <= zmin:
            return np.array([0, 1.0]), np.array([1.0, 0.0])
        hr = (z - zmin) / (zmax - zmin)
        thr = np.linspace(0, 1, nbins)
        a = np.array([(hr >= t).mean() for t in thr])
        return a, thr

    # -------------------------------------------------- dimensionless numbers
    def E_h(self, S_h):
        return self.h_r_mean() / (self.k * self.R * self.tau * S_h)

    def E_c(self, S_h, S_c):
        krts = self.k * self.R * self.tau
        return min(self.h_r_mean(), krts * S_h) / (krts * S_c)

    def E_f(self, S_k, S_f, h_a=0.0):
        krts = self.k * self.R * self.tau
        return min(self.h_r_mean() + h_a, krts * S_k) / (krts * S_f)

    def h_r_mean(self):
        fin = np.isfinite(self.h_r)
        return float(self.h_r[fin].mean()) if fin.any() else np.inf


# ---------------------------------------------------------------------------
# Synthetic test landscapes
# ---------------------------------------------------------------------------
def synthetic_fractal_dem(n=128, relief=300.0, seed=0, tilt=0.0):
    """A rough, fractal (1/f) random surface -- generic eroding upland for
    drainage-network / erosion-deposition demonstrations."""
    rng = np.random.default_rng(seed)
    ky = np.fft.fftfreq(n)[:, None]
    kx = np.fft.fftfreq(n)[None, :]
    kr = np.sqrt(kx ** 2 + ky ** 2)
    kr[0, 0] = 1.0
    amp = kr ** (-2.0)            # 1/f^2 spectrum -> realistic topography
    amp[0, 0] = 0.0
    phase = rng.uniform(0, 2 * np.pi, (n, n))
    spec = amp * np.exp(1j * phase)
    z = np.fft.ifft2(spec).real
    z -= z.min()
    z *= relief / np.ptp(z)
    if tilt:
        z = z + tilt * np.linspace(0, 1, n)[None, :] * relief
    return z


def black_mountains_basin_mask(n=140):
    """Boolean mask of the interior (open) basin for black_mountains_dem with
    single_outlet=True -- i.e. cells NOT under the enclosing rim.  Use as the
    precipitation footprint (drop_mask) so waterbots are seeded only inside the
    contributing basin, not on the basin walls."""
    yy, xx = np.mgrid[0:n, 0:n] / (n - 1.0)
    inside = (yy > 0.06) & (yy < 0.94) & (xx < 0.95) & (xx > 0.05)
    return inside


def black_mountains_dem(n=140, seed=1, single_outlet=True):
    """A synthetic *Black-Mountains-like* drainage basin (cf. p.254-256, Figs. 5).

    The real chapter uses the actual 1:24000 USGS Furnace Creek quadrangle, which
    is FIELD DATA not contained in the scanned document.  This synthetic stand-in
    reproduces the same *geomorphic setting* -- a mountain range whose canyons
    drain westward across alluvial FANS to a low-slope PLAYA outlet -- so the
    model's emergent behaviour (dendritic networks, canyon incision, fan
    deposition, travel-distance distribution) can be compared figure-for-figure.

    Geometry (single_outlet=True): the range crest sits at the EAST edge and the
    surface grades down to a single low PLAYA outlet on the WEST edge; the N, E
    and S edges are high so essentially all flow exits west, exactly as a real
    closed drainage basin feeds one canyon mouth.  Fractal roughness dissects the
    range into branching canyons.
    """
    yy, xx = np.mgrid[0:n, 0:n] / (n - 1.0)     # yy,xx in [0,1]
    relief = 700.0
    if single_outlet:
        # regional westward tilt: high (east) -> low (west, the playa outlet)
        regional = relief * (xx ** 0.85)
        # fractal dissection, strongest on the upland (east), weak on the playa
        rough = synthetic_fractal_dem(n=n, relief=1.0, seed=seed)
        rough -= rough.mean()
        upland = np.clip(xx, 0, 1)              # 0 at outlet, 1 at crest
        z = regional + rough * (220.0 * upland + 8.0)
        # Enclose the basin: high rims on N, S and E, with a single open outlet
        # notch on the W edge (the canyon mouth).  Flow from the whole basin
        # funnels through one outlet.  Tributaries join the trunk all along its
        # length, so waterbot travel distances span the basin -> the rising-then-
        # falling travel-distance distribution of Fig.3 (p.253).
        rim = 450.0
        wall = np.zeros_like(z)
        wall += rim * np.clip(1 - yy / 0.05, 0, 1) ** 2          # north wall
        wall += rim * np.clip(1 - (1 - yy) / 0.05, 0, 1) ** 2    # south wall
        wall += rim * np.clip(1 - (1 - xx) / 0.04, 0, 1) ** 2    # east wall
        notch = np.abs(yy - 0.5) < 0.07
        west_wall = rim * np.clip(1 - xx / 0.035, 0, 1) ** 2
        west_wall[notch] = 0.0
        wall += west_wall
        z = z + wall
    else:
        # legacy: NW-SE ridge with fans on both sides (open on all edges)
        d = (yy - xx) / np.sqrt(2.0)
        mtn = relief * np.clip(1.0 - np.abs(d) / 0.32, 0, 1) ** 1.3
        base = np.where(d > 0, 120.0 * (1 - np.clip(d / 0.5, 0, 1)),
                        180.0 * (1 - np.clip(-d / 0.5, 0, 1)))
        rough = synthetic_fractal_dem(n=n, relief=1.0, seed=seed)
        rough -= rough.mean()
        z = mtn + base + rough * (40.0 + 60.0 * np.clip(np.abs(d) / 0.32, 0, 1))
    z -= z.min()
    return z
