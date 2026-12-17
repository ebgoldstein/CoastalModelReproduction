"""
From-scratch reimplementation of the Forrest & Haff (1992) cellular
saltation--reptation wind-ripple model.

Reference
---------
S. B. Forrest and P. K. Haff, "Mechanics of Wind Ripple Stratigraphy,"
Science 255 (5049), 1240-1243 (6 March 1992).

This module is built ONLY from the prose description in that paper (the paper
contains no equations).  The model is a two-dimensional (vertical x--z
cross-section) cellular automaton that tracks sand grain by grain:

  * A windblown saltating grain travels a long hop downwind and obliquely
    strikes the bed at a fixed impact angle (paper: 11.5 deg, 3 m/s).
  * On impact it "splashes" out a number n of low-energy *reptating* grains
    (the splash function; paper Fig. 1: mean n = 4.4, ejecta angle 64 deg,
    ejection speed 0.35 m/s).  Each reptating grain hops a short distance
    downwind (a "few to a few hundred grain diameters") and is re-deposited.
  * The impacting saltator is re-injected downwind (it "rebounds a great
    distance").  Net accumulation (climb) is produced by *depositing* a
    fraction of impacting grains, i.e. adding them to the bed (paper:
    "impacting grains were deposited by adding them to the distribution of
    ejected particles").
  * Impact shadowing: because grains arrive at a low angle, lee slopes behind
    crests are shielded from impact (the "impact shadow").  Grains that come
    to rest in a shadow are stable (lower re-entrainment).
  * Avalanche: wherever the local bed slope exceeds the angle of repose
    (paper: 34 deg) grains topple downslope until stable.

The geometric instability -- upwind (stoss) slopes intercept more of the
oblique impact flux than downwind (lee) slopes -- spontaneously grows ripples,
which coarsen by merger, develop a regular wavelength, migrate downwind and
build climbing-ripple cross-stratification, exactly as described in the paper.

Conventions
-----------
* Wind and ripple migration are to the right (+x), as in the paper figures.
* The bed is stored as integer column heights ``h[x]`` (number of grain cells
  stacked in column x).  x is periodic.
* All lengths internal to the model are in *grain cells*.  ``GRAIN_CM`` (cm per
  cell) converts to physical units for reporting (d ~= 0.023 cm, paper).
* Stratigraphy: every ``stain_interval`` impacts the current surface is
  "stained".  Each deposited grain stores the stain epoch that was current when
  it was buried, so a colour-banded cross-section (laminae) can be drawn, as in
  the paper's Fig. 1-3.

The class is importable and fully seedable.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np


# Physical scale used only for reporting in cm.  The paper uses fine sand with
# d = 0.02-0.04 cm and quotes a Fig. 1 amplitude of 2.3 cm.  One cell == one
# grain diameter.  We take d = 0.023 cm (mid fine-sand, the 0.23 mm splash sand).
GRAIN_CM = 0.023


@dataclass
class RippleModel:
    """Cellular saltation--reptation wind-ripple model (Forrest & Haff 1992)."""

    # --- grid --------------------------------------------------------------
    L: int = 400                 # domain length in cells (periodic)
    h0: int = 40                 # initial mean bed height (cells)

    # --- splash / reptation rule -------------------------------------------
    n_eject_mean: float = 4.4    # mean ejecta per impact (paper Fig. 1)
    reptation_mean: float = 5.0  # mean reptation hop (cells)  [tuned, see README]
    reptation_max: int = 40      # cap on reptation hop (cells)

    # --- impact geometry ---------------------------------------------------
    impact_angle_deg: float = 11.5   # paper: saltation impact angle
    repose_angle_deg: float = 34.0   # paper: angle of repose

    # --- deposition (climb) ------------------------------------------------
    deposit_prob: float = 0.10   # fraction of impacts whose saltator is added
                                 # to the bed (controls the climb angle / set
                                 # thickness).  subcritical for small values.

    # --- wind direction ----------------------------------------------------
    wind: int = +1               # +1 => wind/transport to the right; -1 => left.
                                 # Reversing wind mid-run produces cyclic
                                 # cross-bedding (paper Fig. 2B).

    # --- staining / stratigraphy ------------------------------------------
    stain_interval: int = 1      # impacts per stain epoch (1 => continuous record)

    # --- initial roughness -------------------------------------------------
    init_noise: int = 1          # +-init_noise cells of white noise on flat bed

    # --- bookkeeping -------------------------------------------------------
    seed: int = 0

    # filled in __post_init__
    h: np.ndarray = field(init=False, default=None)
    epoch: int = field(init=False, default=0)
    impacts_done: int = field(init=False, default=0)
    rng: np.random.Generator = field(init=False, default=None)
    # stratigraphy store: one surface-profile snapshot per stain epoch.
    # _snap_h[k] is the bed-height profile at the start of epoch k (the "stained"
    # surface).  The preserved deposit is reconstructed from these snapshots so
    # that erosional truncations appear correctly (see stratigraphy_grid).
    _snap_h: list = field(init=False, default_factory=list)
    _snap_t: list = field(init=False, default_factory=list)   # impact count at snap

    def __post_init__(self):
        self.rng = np.random.default_rng(self.seed)
        base = np.full(self.L, self.h0, dtype=np.int64)
        if self.init_noise > 0:
            base = base + self.rng.integers(-self.init_noise, self.init_noise + 1,
                                            size=self.L)
        self.h = base.astype(np.int64)
        self._tan_impact = np.tan(np.deg2rad(self.impact_angle_deg))
        # repose expressed as max height difference between neighbour columns
        self._repose_step = max(1, int(round(np.tan(np.deg2rad(self.repose_angle_deg)))))
        # record the initial surface as epoch-0 stained layer
        self._snap_h.append(self.h.copy())
        self._snap_t.append(0)

    # ------------------------------------------------------------------ utils
    def _wrap(self, x: int) -> int:
        return x % self.L

    # ---------------------------------------------------- shadow computation
    def shadow_mask(self) -> np.ndarray:
        """
        Boolean array, True where a column is in the impact shadow of an upwind
        crest.  Grains arrive from the left at angle ``impact_angle_deg`` above
        horizontal, so a column x is shadowed if some upwind column j<x has a
        surface high enough that the straight impact ray
            z = h[j] - tan(angle) * (x - j)
        passes above the surface h[x].  We sweep downwind maintaining the
        decaying "ray ceiling" cast by the highest recent crest.
        """
        h = self.h
        L = self.L
        tan = self._tan_impact
        shadow = np.zeros(L, dtype=bool)
        # Run two periods so the wrap-around shadow from the tallest crest is
        # captured regardless of where the array starts.
        ceiling = -1e18
        # initialise ceiling by sweeping a full period first
        for x in range(L):
            ceiling -= tan
            if h[x] >= ceiling:
                ceiling = h[x]
        for x in range(L):
            ceiling -= tan
            if h[x] >= ceiling:
                ceiling = float(h[x])
                shadow[x] = False
            else:
                shadow[x] = True
        return shadow

    # ----------------------------------------------------- impact site choice
    def _choose_impact_site(self, shadow: np.ndarray) -> int:
        """
        Pick a column to be struck by a saltating grain.  Only illuminated
        (non-shadowed) columns can be hit.  Among illuminated columns the
        oblique flux preferentially strikes upwind(stoss)-facing surfaces; we
        weight by the projected target area seen by the incoming ray, which is
        proportional to (1 + slope_upwind) clipped to be non-negative
        (upwind-facing slopes -> larger weight).  This realises the paper's
        key statement that upwind slopes are impacted more frequently.
        """
        h = self.h
        L = self.L
        lit = ~shadow
        # Local surface inclination angle beta (rad): positive on upwind-facing
        # (stoss) slopes, negative on lee slopes.  Use the centred slope.
        slope = 0.5 * (np.roll(h, 1).astype(float) - np.roll(h, -1).astype(float))
        beta = np.arctan(slope)
        alpha = np.deg2rad(self.impact_angle_deg)
        # Geometric flux intercepted by a surface inclined at beta and struck by
        # a beam at angle alpha above horizontal: proportional to
        # sin(alpha + beta) / sin(alpha).  This is the bounded projected-area
        # factor; it is larger on stoss faces, ~1 on flat ground, and ->0 as the
        # lee slope approaches the grazing impact angle (then shadow takes over).
        weight = np.clip(np.sin(alpha + beta) / np.sin(alpha), 0.0, None)
        weight = weight * lit
        tot = weight.sum()
        if tot <= 0:
            # everything shadowed (degenerate) -> uniform over lit, else uniform
            idx = np.flatnonzero(lit)
            if idx.size == 0:
                return int(self.rng.integers(L))
            return int(self.rng.choice(idx))
        return int(self.rng.choice(L, p=weight / tot))

    # ------------------------------------------------------ reptation landing
    def _reptation_hop(self) -> int:
        """Draw a reptation hop length (cells).  Exponential-ish, capped."""
        a = int(round(self.rng.exponential(self.reptation_mean)))
        if a < 1:
            a = 1
        if a > self.reptation_max:
            a = self.reptation_max
        return a

    def _deposit_grain(self, x: int):
        """Add one grain to column x (net accumulation; produces climb)."""
        x = self._wrap(x)
        self.h[x] += 1

    # ----------------------------------------------------------- avalanching
    def _avalanche(self, seeds):
        """
        Enforce the angle of repose.  Wherever a column exceeds a downwind or
        upwind neighbour by more than the repose step, move grains down the
        slope until stable.  Processed as a local relaxation seeded at the
        columns just modified (fast, and equivalent to a global sweep because
        slopes only change locally).
        """
        step = self._repose_step
        h = self.h
        L = self.L
        stack = list(seeds)
        while stack:
            x = stack.pop()
            xL = (x - 1) % L
            xR = (x + 1) % L
            # topple toward the lower neighbour if too steep
            dL = h[x] - h[xL]
            dR = h[x] - h[xR]
            if dL > step and dL >= dR:
                self._move_grain(x, xL)
                stack.extend((x, xL, (xL - 1) % L, xR))
            elif dR > step:
                self._move_grain(x, xR)
                stack.extend((x, xR, (xR + 1) % L, xL))

    def _move_grain(self, frm: int, to: int):
        """Move the topmost grain from column ``frm`` to column ``to`` (avalanche)."""
        self.h[frm] -= 1
        self.h[to] += 1

    # --------------------------------------------------------------- one step
    def impact(self):
        """Process a single saltation impact (one model time step).

        All transport physics is coded for wind to the right.  When ``wind`` is
        -1 we mirror the bed left<->right, run the rightward step, then mirror
        back, so the same code base produces leftward transport (used for the
        wind-reversal cross-bedding experiment, Fig. 2B).
        """
        flipped = self.wind < 0
        if flipped:
            self.h = self.h[::-1].copy()

        shadow = self.shadow_mask()
        x0 = self._choose_impact_site(shadow)

        # number of reptating grains ejected by this impact (splash function)
        n = self.rng.poisson(self.n_eject_mean)

        touched = []
        # 1) reptation: eject n grains from the impact site, hop them downwind.
        #    They are removed from x0 and re-deposited at the landing column.
        for _ in range(n):
            if self.h[x0] <= 1:
                break
            a = self._reptation_hop()
            land = self._wrap(x0 + a)
            # grains landing on a lee (shadowed) slope are trapped there;
            # otherwise they rest at the landing column.
            self.h[x0] -= 1
            self.h[land] += 1
            touched.extend((x0, land))

        # 2) deposition (climb): a fraction of saltators are added to the bed.
        #    The saltator lands a reptation-like short distance downwind of the
        #    impact and is buried -> net accumulation, producing climb.
        if self.rng.random() < self.deposit_prob:
            land = self._wrap(x0 + self._reptation_hop())
            self._deposit_grain(land)
            touched.append(land)

        # 3) avalanche to repose angle around everything we touched.
        if touched:
            self._avalanche(touched)

        if flipped:
            self.h = self.h[::-1].copy()

        self.impacts_done += 1
        if self.stain_interval > 0 and self.impacts_done % self.stain_interval == 0:
            self.epoch += 1
            self._snap_h.append(self.h.copy())
            self._snap_t.append(self.impacts_done)

    def run(self, n_impacts: int, progress: bool = False):
        """Run ``n_impacts`` saltation impacts."""
        for i in range(n_impacts):
            self.impact()
            if progress and (i % max(1, n_impacts // 10) == 0):
                print(f"  {i}/{n_impacts} impacts, "
                      f"lambda={self.wavelength():.1f}, amp={self.amplitude():.1f}")
        return self

    # ----------------------------------------------------- measurement tools
    def surface(self) -> np.ndarray:
        """Return the current surface profile (column heights) as float."""
        return self.h.astype(float)

    def detrended_surface(self) -> np.ndarray:
        s = self.surface()
        return s - s.mean()

    def wavelength(self) -> float:
        """
        Dominant ripple wavelength (cells) from the autocorrelation of the
        detrended surface: the lag of the first autocorrelation peak after the
        zero-lag central maximum.  Returns nan if no clear ripple.
        """
        s = self.detrended_surface()
        if np.allclose(s, 0):
            return float("nan")
        ac = np.correlate(np.r_[s, s], s, mode="valid")[: self.L]
        ac = ac / ac[0]
        # find first local max after the first zero crossing
        first_min = None
        for i in range(1, self.L - 1):
            if ac[i] < 0 and first_min is None:
                first_min = i
            if first_min is not None and ac[i] > ac[i - 1] and ac[i] >= ac[i + 1]:
                return float(i)
        return float("nan")

    def wavelength_fft(self) -> float:
        """Dominant wavelength (cells) from the FFT power spectrum peak."""
        s = self.detrended_surface()
        if np.allclose(s, 0):
            return float("nan")
        power = np.abs(np.fft.rfft(s)) ** 2
        power[0] = 0.0
        k = np.argmax(power)
        if k == 0:
            return float("nan")
        return float(self.L / k)

    def amplitude(self) -> float:
        """Ripple amplitude = 2*std (crest-to-trough scale) of the surface (cells)."""
        return float(2.0 * self.detrended_surface().std())

    def height_range(self) -> float:
        """Peak-to-peak surface relief (cells)."""
        return float(np.ptp(self.surface()))

    def _smoothed_surface(self, win: int | None = None) -> np.ndarray:
        """Periodic moving-average of the detrended surface (smooths grain noise)."""
        s = self.detrended_surface()
        if win is None:
            win = max(3, self.L // 50)        # ~2% of domain
        if win % 2 == 0:
            win += 1
        pad = win // 2
        ext = np.r_[s[-pad:], s, s[:pad]]
        return np.convolve(ext, np.ones(win) / win, "same")[pad:-pad]

    def n_crests(self, win: int | None = None) -> int:
        """Number of ripple crests in the (periodic) domain.

        Robust estimate via zero-up-crossings of the smoothed, detrended surface:
        each ripple contributes exactly one upward crossing of the mean level, so
        the up-crossing count equals the crest count.  This is far less sensitive
        to grain-scale roughness than local-maximum peak finding (important during
        the chaotic merging phase).
        """
        sm = self._smoothed_surface(win)
        s = sm - sm.mean()
        if np.allclose(s, 0):
            return 0
        nxt = np.roll(s, -1)                       # next element (periodic)
        up = np.sum((s <= 0) & (nxt > 0))          # upward zero crossings
        return int(up)

    def wavelength_crests(self) -> float:
        """Dominant wavelength as domain length / number of crests (cells).

        This is the most robust coarsening measure: it decreases monotonically
        as ripples merge.  Returns nan if no crests.
        """
        n = self.n_crests()
        return float(self.L / n) if n > 0 else float("nan")

    # ---------------------------------------------------------- stratigraphy
    def surface_snapshots(self):
        """Return (times, profiles) of every stained-surface snapshot.

        ``profiles`` is shape (n_epochs, L); ``times`` the impact count at each.
        """
        return (np.asarray(self._snap_t, dtype=np.int64),
                np.asarray(self._snap_h, dtype=np.int64))

    def stratigraphy_grid(self, zmax: int | None = None):
        """
        Reconstruct the PRESERVED stratigraphic record as a 2-D grid
        ``epoch_grid[z, x]`` whose value is the stain epoch of the lamina
        occupying each cell, or -1 for air/eroded.

        Method (exact, with erosional truncations): the deposit is built up
        from the sequence of stained-surface snapshots S_0, S_1, ... S_K.  A
        cell (x, z) belongs to the lamina deposited at epoch k if the surface
        first rose to cover z during epoch k AND z stayed buried thereafter,
        i.e. z is below the running minimum of all *later* surfaces.  We compute
        this by scanning epochs forward while tracking, per column, the highest
        level guaranteed to remain buried (the "preserved top"); when a later
        surface dips below a previously deposited level, those exposed cells are
        truncated (reassigned to whichever younger surface re-covers them).
        Equivalently we assign each z the YOUNGEST epoch k whose surface S_k
        covers z and for which all subsequent surfaces also cover z.
        """
        t, snaps = self.surface_snapshots()          # snaps: (K+1, L)
        K = snaps.shape[0]
        if zmax is None:
            zmax = int(self.h.max()) + 1
        # future_min[k, x] = min over j>=k of snaps[j, x]
        future_min = np.empty_like(snaps)
        future_min[-1] = snaps[-1]
        for k in range(K - 2, -1, -1):
            future_min[k] = np.minimum(snaps[k], future_min[k + 1])

        grid = np.full((zmax, self.L), -1, dtype=np.int64)
        # future_min[:, x] is monotone non-decreasing in k (later windows have a
        # larger running minimum).  For cell z, the deposition age is the first
        # epoch k with future_min[k, x] >= z+1  (z stays buried from then on).
        for x in range(self.L):
            fm = future_min[:, x]                       # (K,) non-decreasing
            top = min(int(self.h[x]), zmax)
            if top <= 0:
                continue
            zz = np.arange(top)
            idx = np.searchsorted(fm, zz + 1, side="left")
            idx = np.clip(idx, 0, K - 1)
            grid[zz, x] = idx
        return grid

    def migration_rate(self, prev_surface: np.ndarray) -> float:
        """
        Cross-correlation lag (cells) between a previous surface and the current
        one -> downwind shift since then.  Positive = moved right (downwind).
        """
        a = prev_surface - prev_surface.mean()
        b = self.detrended_surface()
        xc = np.fft.irfft(np.fft.rfft(b) * np.conj(np.fft.rfft(a)), n=self.L)
        lag = int(np.argmax(xc))
        if lag > self.L // 2:
            lag -= self.L
        return float(lag)


def quick_metrics(model: "RippleModel") -> dict:
    """Convenience: report wavelength/amplitude in cells and cm.

    The primary wavelength is the crest-count estimate (robust, monotone under
    coarsening); the FFT estimate is reported alongside as a cross-check.
    """
    lam = model.wavelength_crests()
    return {
        "impacts": model.impacts_done,
        "wavelength_cells": round(lam, 1) if np.isfinite(lam) else None,
        "wavelength_cm": round(lam * GRAIN_CM, 3) if np.isfinite(lam) else None,
        "wavelength_fft_cells": round(model.wavelength_fft(), 1),
        "amplitude_cells": round(model.amplitude(), 2),
        "amplitude_cm": round(model.amplitude() * GRAIN_CM, 3),
        "n_crests": model.n_crests(),
    }


if __name__ == "__main__":
    m = RippleModel(L=400, seed=1, deposit_prob=0.1)
    m.run(20000, progress=True)
    import json
    print(json.dumps(quick_metrics(m), indent=2))
