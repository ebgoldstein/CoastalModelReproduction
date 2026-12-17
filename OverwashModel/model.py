"""
Reduced-complexity cellular model of barrier OVERWASH and back-barrier washover-lobe
pattern formation, reconstructed from:

    Lazarus, E.D. & Armstrong, S. (2015), "Self-organized pattern formation in coastal
    barrier washover deposits", Geology 43(4), doi:10.1130/G36329.1
    + GSA Data Repository 2015130 (supplement).

The model is implemented FROM SCRATCH from the paper's four governing equations and the
parameter tables in the main text (Fig. 2 caption) and supplement (Figs. DR4, DR6, DR7).
No original/published model code was consulted.

--------------------------------------------------------------------------------------
GEOMETRY  (paper "NUMERICAL MODEL" section)
--------------------------------------------------------------------------------------
- A flat, square-lattice domain Z[i, j], i = alongshore (rows), j = cross-shore (cols).
  I x J cells, unit length 5 mm (to match the experimental grid). Fig. 2: I = J = 114.
- Along the seaward edge (column j = 0) sits an erodible barrier one column wide with
  initial height Z[:,0] = Zb = 1. The rest of the domain is initially flat (Z = 0): a
  level plane onto which washover sediment is deposited.
- Flow is landward: from the barrier (j = 0) toward increasing j ("back-barrier").
- Alongshore boundary is PERIODIC (stated for the diffusion step).

--------------------------------------------------------------------------------------
GOVERNING RULES (equation numbers are the paper's; read from the rendered PDF)
--------------------------------------------------------------------------------------
Eq 1 (water conservation):  H(t) = H0 - (Zb0 - Zb_mean)/I
    Water against the barrier is conserved; as the barrier erodes (mean barrier height
    drops below Zb0) the water height H drops. H0 = Zb0 = 1.

Eq 2 (throat discharge):    qw_i = p_i * (H - Zb_i)
    A "throat" is a local minimum in the barrier crest where H > Zb. Discharge through a
    throat is the head (H - Zb_i) times p_i = the fraction of alongshore cells nearer to
    that throat than to any other throat (a 1-D watershed / nearest-throat partition,
    after McNamara & Werner 2008).

Routing + deposition:
    Water flux from a cell is distributed proportionally to its nearest DOWNSLOPE
    neighbours (multiple-flow-direction). Sediment flux qs = c * qw (0<c<1). No sediment
    flux up positive slopes. Flow stops where water depth < qwmin (minimum depth to move
    sediment). Deposition raises Z; the routing builds washover lobes on the plane.
    Back-barrier shoreline = the contour Z = a (<<1). All water drains out (no ponding).

Eq 3 (alongshore diffusion, periodic BC):  dZ/dt = K d2Z/dY2,  Y = 1
    Applied at the start of each step to relax steep alongshore slopes (K diffusivity).

Eq 4 (new-incision siting, Thiem well array):
    eps(t)  = sum_i  A_i * (Zb_i - H_i)/(2 pi T) * ln(R / r_i)
    epshat  = eps / max(eps)
    A_i = elevation difference between the first and second rows/cols at alongshore i
          (here columns j=0 and j=1; i.e. back-barrier face steepness).
    A new incision is sited at the global maximum of epshat (random among ties). Throats
    act like an array of pumping wells: overlapping radii of influence R suppress new
    incisions near existing throats, seeding new throats near midpoints of long
    undissected barrier segments. T = transmissivity, r_i = alongshore distance to throat i.

Incision depth:  d = b * A  (b a small proportion of barrier height; here A ~ Zb so d ~ b).
New incision occurs at each step with probability 0.5 (the experimental intermittency).

--------------------------------------------------------------------------------------
PARAMETERS  (paper values vs our defaults)
--------------------------------------------------------------------------------------
Paper, Fig. 2 caption:  I=J=114 (5 mm cells), K=0.35, c=0.23, R=20 mm, qwmin=0.0295,
                        a=0.0295, b=0.1, T=1, Zb=1, p_incise=0.5.
Our defaults keep the paper's c, R, qwmin, a, b, T, Zb, p_incise and grid, and use:
    K = 0.1   (paper Fig.2 = 0.35; we lower K so lobes stay distinct in our deposition
               scheme. The paper states diffusion is "not essential to the dynamics" and
               that higher K -> longer wavelength, so a lower K to hit the ~100 mm target
               is consistent with the paper's stated K-sensitivity.)
    R_site = 60 mm  (minimum throat separation for siting new incisions; our explicit
               realisation of the paper's "overlapping radii of influence inhibit a new
               incision" -- the emergent control on lobe spacing. Tuned to the ~100 mm
               target; the paper leaves the exact siting suppression underspecified.)
    lateral_weight = 0.3  (down-weight of pure-lateral flow routing; reconstruction
               choice controlling lobe width vs alongshore smearing.)
See README.md for the full list of which parameters are paper-given vs reconstructed/tuned.
"""
from __future__ import annotations

import numpy as np


# ======================================================================================
#  Parameters
# ======================================================================================
class Params:
    def __init__(self,
                 I: int = 114, J: int = 114, cell_mm: float = 5.0,
                 Zb: float = 1.0,
                 K: float = 0.1,         # alongshore diffusivity (see note below / README)
                 c: float = 0.23,        # sediment-entrainment proportion
                 R_mm: float = 20.0,     # radius of influence (mm) for the Thiem drawdown
                 R_site_mm: float = 60.0,  # min throat separation for new incisions (mm)
                 qwmin: float = 0.0295,  # minimum water depth to move sediment
                 a: float = 0.0295,      # shoreline contour
                 b: float = 0.1,         # incision depth proportion
                 T: float = 1.0,         # transmissivity
                 p_incise: float = 0.5,  # probability of a new incision per step
                 n_init_incisions: int = 2,
                 lateral_weight: float = 0.3):  # down-weight of pure-lateral routing
        self.I, self.J, self.cell_mm = I, J, cell_mm
        self.Zb = Zb
        self.K = K
        self.c = c
        self.R = R_mm / cell_mm          # radius of influence in CELLS (Thiem drawdown)
        self.R_site = R_site_mm / cell_mm  # min throat separation in CELLS
        self.qwmin = qwmin
        self.a = a
        self.b = b
        self.T = T
        self.p_incise = p_incise
        self.n_init_incisions = n_init_incisions
        self.lateral_weight = lateral_weight


# ======================================================================================
#  Model
# ======================================================================================
class OverwashModel:
    """
    Cellular overwash model. Index convention Z[i, j]:
        i = alongshore (rows, 0..I-1), periodic
        j = cross-shore (cols, 0..J-1), j=0 is the barrier, flow toward increasing j.
    """

    def __init__(self, params: Params | None = None, seed: int | None = 0,
                 init_template: dict | None = None):
        """init_template (optional) overrides the default two-random-incision seeding,
        used by the DR7 initial-condition exploration. Recognised forms:
            {"mode": "random", "n": N}                         N random-location incisions
                                                               (default depth d = b*A)
            {"mode": "random_depth", "n": N, "depth_frac": (lo, hi)}
                                                               N random locations, each
                                                               incised to a random fraction
                                                               of barrier height in [lo, hi)
            {"mode": "equidistant", "spacing_cells": S}        evenly spaced equal-depth
                                                               incisions every S cells
            {"mode": "single", "width_cells": W, "depth_frac": f}
                                                               one wide incision (W cells)
                                                               cut to fraction f of Zb
        """
        self.p = params or Params()
        self.rng = np.random.default_rng(seed)
        P = self.p
        # flat plane; barrier in column 0
        self.Z = np.zeros((P.I, P.J), dtype=float)
        self.Z[:, 0] = P.Zb
        self.Zb0 = P.Zb
        self.H0 = P.Zb                       # H = Zb at t = 0
        self.H = self.H0
        self.t = 0
        # persistent floor on the barrier crest: active throats stay open against
        # diffusive infilling (flow keeps them incised). Initialised to barrier height.
        self.barrier_floor = np.full(P.I, P.Zb, dtype=float)
        # diagnostics: cumulative number of new incisions emplaced (Fig DR5E)
        self.n_incisions = 0
        self.incision_history = []           # (t, n_incisions) after each step
        self._seed_initial(init_template)
        # the initial-condition incisions form the t=0 baseline of the cumulative count
        self.n_init_seeded = self.n_incisions = int(
            np.sum(self.barrier_floor < self.Zb0 - 1e-9))
        self.incision_history.append((0, self.n_incisions))

    def _seed_initial(self, init_template):
        """Cut the initial-condition incisions (default: two at random alongshore cells)."""
        P = self.p
        if init_template is None:
            for _ in range(P.n_init_incisions):
                i = int(self.rng.integers(0, P.I))
                self._incise(i)
            return
        mode = init_template["mode"]
        if mode == "random":
            n = init_template["n"]
            locs = self.rng.choice(P.I, size=min(n, P.I), replace=False)
            for i in locs:
                self._incise(int(i))
        elif mode == "random_depth":
            n = init_template["n"]
            lo, hi = init_template.get("depth_frac", (0.0, 0.6))
            locs = self.rng.choice(P.I, size=min(n, P.I), replace=False)
            for i in locs:
                f = float(self.rng.uniform(lo, hi))
                self._incise_to_fraction(int(i), f)
        elif mode == "equidistant":
            S = int(init_template["spacing_cells"])
            for i in range(0, P.I, S):
                self._incise(int(i))
        elif mode == "single":
            W = int(init_template.get("width_cells", 8))
            f = float(init_template.get("depth_frac", 0.8))
            i0 = int(self.rng.integers(0, P.I))
            for k in range(W):
                self._incise_to_fraction((i0 + k) % P.I, f)
        else:
            raise ValueError(f"unknown init_template mode: {mode}")

    # ---- helpers -------------------------------------------------------------------
    @property
    def barrier(self):
        return self.Z[:, 0]

    def _update_water_height(self):
        """Eq 1: H = H0 - (Zb0 - mean barrier height)/I."""
        P = self.p
        self.H = self.H0 - (self.Zb0 - self.barrier.mean()) / P.I

    def _incise(self, i: int):
        """Cut an incision in the barrier at alongshore cell i (Eq: d = b*A).

        The incision deepens the crest by d = b*A and lowers the persistent floor so the
        active throat is not refilled by alongshore diffusion in later steps."""
        P = self.p
        A = self.barrier_floor[i] - self.Z[i, 1]   # face steepness (crest - back-barrier)
        A = max(A, 0.0)
        d = P.b * A
        new_h = max(self.barrier_floor[i] - d, 0.0)
        self.barrier_floor[i] = new_h
        self.barrier[i] = min(self.barrier[i], new_h)

    def _incise_to_fraction(self, i: int, frac: float):
        """Cut an incision at cell i to a given FRACTION of the initial barrier height
        (used by DR7 templates: equal/random-depth/single large incisions)."""
        frac = min(max(frac, 0.0), 1.0)
        new_h = max(self.Zb0 * (1.0 - frac), 0.0)
        self.barrier_floor[i] = min(self.barrier_floor[i], new_h)
        self.barrier[i] = min(self.barrier[i], self.barrier_floor[i])

    # ---- 1. alongshore diffusion (Eq 3) --------------------------------------------
    def _diffuse(self):
        """dZ/dt = K d2Z/dY2 alongshore (axis 0), periodic BC. Applied to all columns."""
        K = self.p.K
        if K <= 0:
            return
        lap = (np.roll(self.Z, 1, axis=0) + np.roll(self.Z, -1, axis=0) - 2.0 * self.Z)
        self.Z = self.Z + K * lap
        # active throats stay open against diffusive infilling
        self.Z[:, 0] = np.minimum(self.Z[:, 0], self.barrier_floor)

    # ---- 2/3. throats, partition, discharge (Eq 2) ---------------------------------
    def _find_throats(self):
        """Active throats = barrier cells that have been incised below the initial crest
        (barrier_floor < Zb) and over which water can flow (H > crest height).

        Adjacent incised cells are collapsed to a single throat (the local minimum), so a
        widened incision counts once. This avoids spurious throats from minor diffusive
        roughness and keeps throats tied to genuine incision events (Eq 4 siting)."""
        P = self.p
        b = self.barrier
        incised = self.barrier_floor < P.Zb - 1e-9
        wet = self.H > b
        active = incised & wet
        idx = np.where(active)[0]
        if idx.size == 0:
            return []
        # group consecutive (periodic) indices, take the min-height cell of each group
        throats = []
        used = np.zeros(P.I, bool)
        for k in idx:
            if used[k]:
                continue
            # expand group left/right over contiguous active cells
            grp = [k]
            used[k] = True
            jj = (k + 1) % P.I
            while active[jj] and not used[jj]:
                used[jj] = True; grp.append(jj); jj = (jj + 1) % P.I
            jj = (k - 1) % P.I
            while active[jj] and not used[jj]:
                used[jj] = True; grp.append(jj); jj = (jj - 1) % P.I
            grp = np.array(grp)
            throats.append(int(grp[np.argmin(b[grp])]))
        return sorted(throats)

    def _partition(self, throats):
        """p_i = number of alongshore cells nearer to throat i than to any other
        (periodic nearest-throat assignment), after McNamara & Werner (2008).

        The paper calls p a "proportion of cells"; we use the catchment WIDTH in cells
        (the count) so that discharge qw = p*(H-Zb) has a magnitude large enough to route
        across the back-barrier and build lobes against the qwmin stopping threshold --
        i.e. a wider catchment delivers proportionally more water to its throat. This is
        the one scale interpretation the paper's arbitrary units leave free; see README."""
        I = self.p.I
        if len(throats) == 0:
            return {}
        ti = np.array(throats)
        cells = np.arange(I)
        # periodic circular distance from every cell to every throat
        d = np.abs(cells[:, None] - ti[None, :])
        d = np.minimum(d, I - d)
        nearest = np.argmin(d, axis=1)          # ties -> first throat (deterministic)
        counts = np.bincount(nearest, minlength=len(ti))
        return {int(t): float(counts[k]) for k, t in enumerate(ti)}

    # ---- 4. route water + sediment, build lobes ------------------------------------
    def _route_and_deposit(self, throats, pfrac):
        """For each throat, inject discharge qw=p*(H-Zb) at (i,0) and route landward,
        distributing flux to downslope neighbours (MFD) and depositing qs=c*qw."""
        P = self.p
        Z = self.Z
        I, J = P.I, P.J
        # accumulate deposition for this step
        deposit = np.zeros_like(Z)
        for t in throats:
            # Eq 2 discharge qw = p*(H - Zb). The EFFECTIVE driving head is reduced once a
            # washover lobe builds up immediately behind the throat: the relevant gradient
            # is (H - the higher of the crest or the back-barrier deposit at the throat).
            # A mature lobe (filled cell j=1) chokes its own throat -> self-limiting growth,
            # which equalises lobe sizes and lets new throats compete (paper: lobes reach a
            # steady state as their slope adjusts to uniform flow).
            ctrl = max(self.barrier[t], Z[t, 1])
            head = self.H - ctrl
            if head <= 0:
                continue
            qw0 = pfrac.get(t, 0.0) * head
            if qw0 <= 0:
                continue
            self._route_one(t, qw0, Z, deposit)
        self.Z = Z + deposit

    def _route_one(self, i0, qw0, Z, deposit):
        """Route a single throat's discharge across the back-barrier plane and build a
        washover lobe.

        Water (flux) is injected at the back-barrier cell behind the throat and routed
        landward by multiple-flow-direction (proportional to downslope gradient). It
        carries a sediment load qs = c*qw (paper's deposition rule). Sediment is
        deposited where the flow DECELERATES / stops:
          - flow advances only to LOWER neighbours (no up-slope sediment flux),
          - the carried load is deposited at the flow FRONT, i.e. where the depth drops
            below qwmin (the minimum depth to keep sediment moving) or where there is no
            downslope outlet. This builds a prograding lobe whose toe advances landward
            as it fills in -- reproducing the prograding back-barrier shoreline.
        Mass is conserved: every unit of injected sediment load is deposited somewhere.
        """
        P = self.p
        I, J = P.I, P.J
        c, qwmin = P.c, P.qwmin
        load0 = c * qw0                      # sediment supplied by this discharge (qs=c*qw)
        # WATER flux (drains out the back; not consumed) and the SEDIMENT load with it.
        flux = np.zeros((I, J))
        load = np.zeros((I, J))
        flux[i0, 1] += qw0
        load[i0, 1] += load0
        for j in range(1, J - 1):
            wet = np.where(flux[:, j] > qwmin)[0]    # water flows while depth > qwmin
            if wet.size == 0:
                break
            for i in wet:
                q = flux[i, j]
                ld = load[i, j]
                z_here = Z[i, j] + deposit[i, j]
                # downslope neighbours: landward (j+1), diagonal-landward, and lateral
                # (same j). Lateral flow is down-weighted (wlat<1) so washover lobes stay
                # distinct rather than smearing alongshore into one broad sheet.
                nbrs = [(i, j + 1),
                        ((i - 1) % I, j + 1),
                        ((i + 1) % I, j + 1),
                        ((i - 1) % I, j),
                        ((i + 1) % I, j)]
                wlat = self.p.lateral_weight
                wdir = np.array([1.0, 0.7, 0.7, wlat, wlat])
                slopes = []
                for (ni, nj) in nbrs:
                    z_n = Z[ni, nj] + deposit[ni, nj]
                    s = z_here - z_n
                    slopes.append(s if s > 0 else 0.0)
                slopes = np.array(slopes) * wdir
                stot = slopes.sum()
                load[i, j] = 0.0          # consume this cell's load (re-distributed below)
                # CAPACITY-LIMITED deposition: transport capacity = c * (water flux). The
                # flow drops any sediment it carries in excess of capacity (deposition);
                # if it carries less than capacity it transports it all. As the flow
                # spreads landward, flux-per-cell thins (MFD splitting) so capacity falls
                # and the lobe progrades and fans out -- exactly qs = c*qw (Eq deposition).
                cap = c * q
                if ld > cap:
                    deposit[i, j] += (ld - cap)
                    ld_carry = cap
                else:
                    ld_carry = ld
                if stot <= 0:
                    deposit[i, j] += ld_carry        # no outlet: drop the rest
                    continue
                w = slopes / stot
                for (ni, nj), wk in zip(nbrs, w):
                    if wk > 0:
                        flux[ni, nj] += q * wk
                        if ld_carry > 0:
                            load[ni, nj] += ld_carry * wk
        # settle any load still in transit where the flow stopped (conserve mass)
        rem = load.sum()
        if rem > 0:
            deposit += load

    # ---- 5. new-incision siting (Eq 4, Thiem well array) ---------------------------
    def _site_new_incision(self, throats):
        """eps(t) = sum_i A_i (Zb_i - H)/(2 pi T) ln(R/r_i); incise at argmax(epshat)."""
        P = self.p
        I = P.I
        A = np.maximum(self.Z[:, 0] - self.Z[:, 1], 0.0)   # face steepness per alongshore cell
        cells = np.arange(I)
        eps = np.zeros(I)
        if len(throats) == 0:
            # no throats yet: incise at steepest face
            i_new = int(np.argmax(A)) if A.max() > 0 else int(self.rng.integers(0, I))
            self._incise(i_new)
            return i_new
        ti = np.array(throats)
        # drawdown contribution of each existing throat to every alongshore cell
        # (Thiem: head depression ~ (Zb-H)/(2 pi T) ln(R/r), only within radius R)
        for t in ti:
            r = np.abs(cells - t)
            r = np.minimum(r, I - r).astype(float)        # periodic distance
            r = np.maximum(r, 1e-3)
            head_t = self.Zb0 - self.H                      # (Zb_i - H_i); use barrier datum
            # only cells within the radius of influence are affected
            within = r < P.R
            contrib = np.zeros(I)
            contrib[within] = head_t / (2 * np.pi * P.T) * np.log(P.R / r[within])
            eps += contrib
        # the alongshore hydraulic gradient: high A (steep face) and LOW cumulative
        # drawdown -> favourable for a new incision. eps above is cumulative drawdown
        # (suppression). Favourability = A * (1 - normalized drawdown).
        if eps.max() > 0:
            draw = eps / eps.max()
        else:
            draw = eps
        favour = A * (1.0 - draw)
        # forbid incising within the radius of influence of an existing throat: overlapping
        # radii suppress new incisions (paper: "neighbouring throats with overlapping radii
        # of influence depress the hydraulic gradient between them, inhibiting a new
        # incision there"). This makes R the minimum throat separation and sets the
        # emergent alongshore spacing of washover lobes.
        Rsite = P.R_site
        for t in ti:
            r = np.abs(cells - t)
            r = np.minimum(r, I - r)
            favour[r < Rsite] = -np.inf
        mx = favour.max()
        if not np.isfinite(mx) or mx <= 0:
            return None
        winners = np.where(np.isclose(favour, mx))[0]
        i_new = int(self.rng.choice(winners))
        self._incise(i_new)
        return i_new

    # ---- one model step ------------------------------------------------------------
    def step(self):
        self._diffuse()
        self._update_water_height()
        throats = self._find_throats()
        pfrac = self._partition(throats)
        self._route_and_deposit(throats, pfrac)
        # intermittent new incision
        if self.rng.random() < self.p.p_incise:
            i_new = self._site_new_incision(throats)
            if i_new is not None:
                self.n_incisions += 1
        self.t += 1
        self.incision_history.append((self.t, self.n_incisions))
        return self

    def run(self, nsteps: int):
        for _ in range(nsteps):
            self.step()
        return self

    # ---- diagnostics ---------------------------------------------------------------
    def back_barrier_shoreline(self):
        """Cross-shore position (in mm) of the Z = a contour for each alongshore cell.

        Returns the landward-most cross-shore distance the washover (Z>=a) reaches,
        i.e. the back-barrier shoreline planform that the paper analyses."""
        P = self.p
        thresh = P.a
        sh = np.zeros(P.I)
        for i in range(P.I):
            prof = self.Z[i, 1:]                  # exclude the barrier column
            above = np.where(prof >= thresh)[0]
            sh[i] = (above.max() + 1) * P.cell_mm if above.size else 0.0
        return sh

    def alongshore_mm(self):
        return np.arange(self.p.I) * self.p.cell_mm


# ======================================================================================
#  Alongshore power spectrum helper
# ======================================================================================
def power_spectrum(shoreline, cell_mm: float = 5.0,
                   scales_mm=None, detrend: bool = True):
    """
    Compute an alongshore power spectrum of a back-barrier shoreline planform.

    The paper uses mean continuous-wavelet-transform variance (Morlet) vs alongshore
    scale (mm). We reproduce that: a Morlet CWT, square it to get variance, and average
    the variance over alongshore position at each scale. Returns (scales_mm, power).

    Morlet wavelet (supplement DR3):  psi(f) = exp(-f^2/2) * cos(5 f)

    Parameters
    ----------
    shoreline : 1-D array of back-barrier shoreline position (will be detrended).
    cell_mm   : alongshore cell size in mm.
    scales_mm : array of physical wavelengths (mm) to evaluate (default 20..280 base 2,
                matching Fig. 3 caption).
    """
    y = np.asarray(shoreline, float).copy()
    n = y.size
    if detrend:
        x = np.arange(n)
        coef = np.polyfit(x, y, 1)
        y = y - np.polyval(coef, x)
    # reflect-pad to reduce edge effects (supplement DR3)
    pad = n
    yext = np.concatenate([y[::-1], y, y[::-1]])
    if scales_mm is None:
        # 20..280 mm, base-2 spaced (Fig. 3 caption)
        scales_mm = 20.0 * 2.0 ** np.linspace(0, np.log2(280.0 / 20.0), 40)
    scales_mm = np.asarray(scales_mm, float)

    # Morlet wavelet; central frequency w0 = 5 (cos(5 f)). The Fourier wavelength of this
    # Morlet relates to the CWT scale s by  lambda = 2 pi s / w0  (standard relation).
    w0 = 5.0
    # scale s in CELLS for a target physical wavelength:
    scales_cells = (scales_mm / cell_mm) * w0 / (2.0 * np.pi)

    power = np.zeros(scales_mm.size)
    for k, s in enumerate(scales_cells):
        # build Morlet kernel over a support of ~ +-4 s
        m = max(int(np.ceil(8 * s)), 3)
        if m % 2 == 0:
            m += 1
        tt = (np.arange(m) - m // 2) / s
        psi = np.exp(-tt ** 2 / 2.0) * np.cos(w0 * tt)
        psi = psi - psi.mean()
        psi = psi / (np.sqrt(s))                 # L2-ish scale normalization
        conv = np.convolve(yext, psi[::-1], mode="same")
        # interior portion (drop the reflected pads)
        interior = conv[pad:pad + n]
        power[k] = np.mean(interior ** 2)        # mean transform variance
    return scales_mm, power


def cwt_matrix(shoreline, cell_mm: float = 5.0, scales_mm=None, detrend: bool = True):
    """
    Full continuous Morlet wavelet transform of a back-barrier shoreline (Fig DR3).

    Returns (scales_mm, alongshore_mm, W, V) where
        W = transform coefficient matrix (n_scales, n_alongshore)   -> DR3 A/B
        V = transform variance = W**2                               -> DR3 C/D
    Averaging V over alongshore position at each scale reproduces power_spectrum()
    (the DR3 -> Fig 3 relationship stated in the supplement).
    """
    y = np.asarray(shoreline, float).copy()
    n = y.size
    if detrend:
        x = np.arange(n)
        y = y - np.polyval(np.polyfit(x, y, 1), x)
    pad = n
    yext = np.concatenate([y[::-1], y, y[::-1]])
    if scales_mm is None:
        scales_mm = 20.0 * 2.0 ** np.linspace(0, np.log2(280.0 / 20.0), 40)
    scales_mm = np.asarray(scales_mm, float)
    w0 = 5.0
    scales_cells = (scales_mm / cell_mm) * w0 / (2.0 * np.pi)
    W = np.zeros((scales_mm.size, n))
    for k, s in enumerate(scales_cells):
        m = max(int(np.ceil(8 * s)), 3)
        if m % 2 == 0:
            m += 1
        tt = (np.arange(m) - m // 2) / s
        psi = np.exp(-tt ** 2 / 2.0) * np.cos(w0 * tt)
        psi = psi - psi.mean()
        psi = psi / np.sqrt(s)
        conv = np.convolve(yext, psi[::-1], mode="same")
        W[k] = conv[pad:pad + n]
    along_mm = np.arange(n) * cell_mm
    return scales_mm, along_mm, W, W ** 2


def dominant_wavelength(scales_mm, power):
    """Return the alongshore scale (mm) of the spectral peak."""
    scales_mm = np.asarray(scales_mm); power = np.asarray(power)
    return float(scales_mm[int(np.argmax(power))])


if __name__ == "__main__":
    m = OverwashModel(seed=1)
    m.run(25)
    sh = m.back_barrier_shoreline()
    sc, pw = power_spectrum(sh, cell_mm=m.p.cell_mm)
    print("steps:", m.t, " throats now:", len(m._find_throats()))
    print("shoreline range (mm):", sh.min(), sh.max(), " mean:", sh.mean())
    print("dominant wavelength (mm):", dominant_wavelength(sc, pw))
