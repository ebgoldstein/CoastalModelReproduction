"""
Stochastic cellular-automata model of salt-marsh boundary erosion by waves.

Reproduced FROM SCRATCH from:
    Leonardi & Fagherazzi (2014), "How waves shape salt marshes",
    Geology v.42 no.10 p.887-890, doi:10.1130/G35751.1.

Rules implemented (paper Eqs. 1-2, Fig. 1, METHODS section):

  * Domain: a 2-D square lattice. Initially the left half is marsh (occupied
    cells), the right half is sea (empty / already-eroded cells). The boundary
    is the marsh edge facing the sea.

  * Each marsh cell i has a randomly distributed resistance r_i in [0, 1]
    (Eq. text). For the Fig. 4 experiment r_i is drawn from a band of width
    Dr_i centred on 0.5 (so the mean is held fixed while the variability
    Dr_i changes).

  * Per-cell erosion RATE (Eq. 1):
        E_i = alpha * P**beta * exp(-r_i / P)
    with alpha = 0.35, beta = 1.1 (Schwimmer, 2001), P = wave power [kW/m].
    The exp(-r_i/P) term makes local resistance matter at LOW P (strong
    contrast between weak and resistant cells) and washes out at HIGH P
    (all cells erode at a similar rate -> "exponent goes to 1, every cell
    has the same erosion rate").

  * At each time step only the SEA-facing neighbours of already-eroded cells
    are susceptible to erosion ("boundary" cells). Neighbour = sharing one
    side (von Neumann / 4-connectivity), per Fig. 1.

  * Each boundary cell is eroded with probability (Eq. 2):
        p_i = E_i / sum_j E_j      (sum over current boundary cells)
    Boundary cells are eroded by INDEPENDENT Bernoulli trials with these
    probabilities. (With p_i normalised to sum to 1 this removes ~1 cell per
    step on average from direct erosion; the heavy tail at low P comes from
    the connectivity cleanup below.)

  * Connectivity cleanup: after the direct erosions, any marsh cell no longer
    connected (via 4-connectivity) to the "mainland" (the un-erodable left
    edge column) is automatically removed -- it is an isolated marsh stack
    that waves destroy quickly (Fig. 1C). These detached cells are counted as
    part of the SAME erosion event.

  * Magnitude of an erosion event = number of cells removed within a TIME
    INTERVAL Dt (paper Fig. 3 caption: "N(n) is number of times n cells are
    eroded within a time interval"). A single model step removes a small,
    variable number of cells (direct erosion + auto-removed detached cells);
    summing those removals over Dt consecutive steps gives the event
    magnitude n. The frequency-magnitude distribution N(n) is the histogram
    of these windowed magnitudes over the run:
      - HIGH P: each step removes a similar small amount, so the Dt-window
        total is a sum of many comparable contributions -> Gaussian (CLT).
      - LOW  P: window totals are dominated by rare large avalanches
        (selective removal of weak sites then mass detachment) -> heavy tail
        / power law.

This module is importable and deterministic given a seed.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy import ndimage

# von Neumann (4-connectivity) structuring element
_STRUCT4 = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=bool)


# Paper constants (page 1 / page 2 text, after Eq. 1)
ALPHA = 0.35   # Schwimmer (2001)
BETA = 1.1     # Schwimmer (2001)

# Cell-state codes
MARSH = 1
SEA = 0


def erosion_rate(r, P, alpha=ALPHA, beta=BETA):
    """Per-cell erosion rate E_i = alpha * P**beta * exp(-r/P)  (Eq. 1)."""
    return alpha * (P ** beta) * np.exp(-np.asarray(r, float) / P)


# --------------------------------------------------------------------------
# Invasion-percolation threshold (Fig. 4 timing)
# --------------------------------------------------------------------------
# The paper (text + Roux & Guyon, 1989; Wilkinson & Willemsen, 1983) states
# that for LOW wave power the erosion front behaves like classical invasion
# percolation: the front advances by removing the weakest exposed cell, and
# the *rate-limiting* step is the largest resistance that has to be crossed to
# carry the front across the domain (the "invasion-percolation threshold").
#
# The time to erode a fraction f of the domain is therefore set by that
# minimax threshold r_c:
#     tau(f) = 1 / E(r_c) = exp(r_c / P) / (alpha * P**beta).
#
# r_c is found by a minimax (Dijkstra-on-max / invasion-percolation) front
# advance: repeatedly remove the lowest-resistance boundary cell and record
# the running maximum resistance crossed until fraction f is eroded.
def invasion_percolation_threshold(ny, nx, r_mean, dr, fraction=0.5, seed=0):
    """
    Minimax resistance threshold r_c to erode `fraction` of the initial marsh
    by invasion percolation (remove weakest exposed cell first).

    Returns r_c (the largest resistance crossed along the least-resistant
    front advance). For uniform r in [r_mean-dr/2, r_mean+dr/2] this scales as
    r_c ~ r_mean + (p_c - 0.5) * dr, with p_c the site-percolation threshold.
    """
    import heapq

    rng = np.random.default_rng(seed)
    lo, hi = r_mean - dr / 2.0, r_mean + dr / 2.0
    r = np.clip(rng.uniform(lo, hi, size=(ny, nx)), 0.0, 1.0)
    state = np.full((ny, nx), SEA, dtype=np.int8)
    state[:, : nx // 2] = MARSH
    init = int((state == MARSH).sum())
    target = init * (1.0 - fraction)

    inq = np.zeros((ny, nx), dtype=bool)
    pq = []

    # seed the queue with the initial sea-facing boundary
    m = state == MARSH
    sea = ~m
    nb = np.zeros_like(m)
    nb[:, :-1] |= sea[:, 1:]
    nb[:, 1:] |= sea[:, :-1]
    nb[:-1, :] |= sea[1:, :]
    nb[1:, :] |= sea[:-1, :]
    nb[:, -1] = True
    for y, x in np.argwhere(m & nb):
        heapq.heappush(pq, (float(r[y, x]), int(y), int(x)))
        inq[y, x] = True

    rc = 0.0
    while int((state == MARSH).sum()) > target and pq:
        rv, y, x = heapq.heappop(pq)
        if state[y, x] != MARSH:
            continue
        rc = max(rc, rv)
        state[y, x] = SEA
        for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            yy, xx = y + dy, x + dx
            if 0 <= yy < ny and 0 <= xx < nx and state[yy, xx] == MARSH \
                    and not inq[yy, xx]:
                heapq.heappush(pq, (float(r[yy, xx]), yy, xx))
                inq[yy, xx] = True
    return rc


@dataclass
class MarshEdgeModel:
    """
    Stochastic cellular marsh-edge erosion model.

    Parameters
    ----------
    ny, nx : int
        Lattice height (alongshore) and width (cross-shore). Marsh starts in
        the left ``nx//2`` columns; sea occupies the right columns.
    P : float
        Wave power [kW/m].
    r_mean, dr : float
        Resistances drawn uniformly from [r_mean - dr/2, r_mean + dr/2],
        clipped to [0, 1]. Default dr=1.0, r_mean=0.5 -> r in [0, 1].
    seed : int
        RNG seed for reproducibility.
    """
    ny: int = 200
    nx: int = 100
    P: float = 1.0
    r_mean: float = 0.5
    dr: float = 1.0
    seed: int = 0

    # filled in __post_init__
    rng: np.random.Generator = field(init=False, repr=False)
    state: np.ndarray = field(init=False, repr=False)
    r: np.ndarray = field(init=False, repr=False)
    event_sizes: list = field(init=False, default_factory=list, repr=False)
    phys_time: float = field(init=False, default=0.0, repr=False)
    rmax_eroded: float = field(init=False, default=0.0, repr=False)

    def __post_init__(self):
        self.rng = np.random.default_rng(self.seed)
        self.reset()

    # ------------------------------------------------------------------ setup
    def reset(self):
        self.rng = np.random.default_rng(self.seed)
        self.state = np.full((self.ny, self.nx), SEA, dtype=np.int8)
        marsh_w = self.nx // 2
        self.state[:, :marsh_w] = MARSH
        lo = self.r_mean - self.dr / 2.0
        hi = self.r_mean + self.dr / 2.0
        self.r = np.clip(self.rng.uniform(lo, hi, size=(self.ny, self.nx)), 0.0, 1.0)
        self.event_sizes = []
        self.phys_time = 0.0      # accumulated physical time (sum of 1/sum(E_i))
        self.rmax_eroded = 0.0    # largest resistance crossed (invasion threshold)

    # ------------------------------------------------------------- mechanics
    def _boundary_mask(self):
        """Marsh cells that have at least one SEA neighbour (4-connectivity)."""
        m = self.state == MARSH
        sea = ~m
        nb = np.zeros_like(m)
        # a marsh cell is exposed if any 4-neighbour is sea (treat off-grid
        # right/top/bottom as NOT sea except the right edge which faces open sea)
        nb[:, :-1] |= sea[:, 1:]    # neighbour to the right is sea
        nb[:, 1:] |= sea[:, :-1]    # neighbour to the left is sea
        nb[:-1, :] |= sea[1:, :]    # neighbour below is sea
        nb[1:, :] |= sea[:-1, :]    # neighbour above is sea
        # the rightmost column faces the open sea
        nb[:, -1] = True
        return m & nb

    def _remove_disconnected(self):
        """
        Remove marsh cells not connected (4-connectivity) to the mainland
        (column 0, which is treated as permanently attached). Returns the
        number of detached cells removed.
        """
        m = self.state == MARSH
        if not m[:, 0].any():
            # mainland column fully eroded: nothing anchors the marsh.
            return 0
        # label 4-connected marsh clusters; keep only those touching column 0
        labels, _ = ndimage.label(m, structure=_STRUCT4)
        mainland_labels = np.unique(labels[:, 0])
        mainland_labels = mainland_labels[mainland_labels != 0]
        connected = np.isin(labels, mainland_labels)
        detached = m & ~connected
        n_det = int(detached.sum())
        if n_det:
            self.state[detached] = SEA
        return n_det

    def step(self):
        """
        Advance one time step. Returns the event magnitude (number of cells
        eroded this step, including auto-removed detached cells), or None if
        no marsh remains exposed.
        """
        bmask = self._boundary_mask()
        idx = np.argwhere(bmask)
        if idx.size == 0:
            return None
        r_b = self.r[bmask]
        E = erosion_rate(r_b, self.P)
        tot = E.sum()
        if tot <= 0:
            return 0
        p = E / tot                       # Eq. 2; sums to 1 over boundary
        # Physical time advance: with absolute erosion rates E_i, the total
        # rate of erosion of the front is sum_i E_i, so the mean waiting time
        # to the next erosion is 1/sum E_i (continuous-time / Gillespie view).
        # This is what makes "time" depend on resistance: when selective
        # removal leaves only resistant (low-E) cells, sum E drops and the
        # waiting time grows. Used by time_to_fraction (Fig. 4).
        self.phys_time += 1.0 / tot
        draws = self.rng.random(p.shape[0])
        eroded = draws < p                # independent Bernoulli trials
        n_direct = int(eroded.sum())
        if n_direct == 0:
            # guarantee progress: erode the single most-likely cell
            j = int(np.argmax(p))
            eroded[j] = True
            n_direct = 1
        ys = idx[eroded, 0]
        xs = idx[eroded, 1]
        # invasion threshold = largest resistance crossed so far (Roux & Guyon
        # 1989 invasion-percolation timing); used by ip_time_to_fraction.
        if ys.size:
            self.rmax_eroded = max(self.rmax_eroded, float(r_b[eroded].max()))
        self.state[ys, xs] = SEA
        n_det = self._remove_disconnected()
        mag = n_direct + n_det
        self.event_sizes.append(mag)
        return mag

    # ------------------------------------------------------------- run loops
    def n_marsh(self):
        return int((self.state == MARSH).sum())

    def run(self, max_steps=None, until_fraction_eroded=None):
        """
        Run the model.

        until_fraction_eroded : float in (0,1]
            Stop once this fraction of the INITIAL marsh has eroded
            (used for the Fig. 4 'time to erode half' experiment).
        max_steps : int
            Hard cap on steps. Default: ny*nx.
        Returns the list of per-step event magnitudes.
        """
        if max_steps is None:
            max_steps = self.ny * self.nx
        init_marsh = self.n_marsh()
        target = None
        if until_fraction_eroded is not None:
            target = init_marsh * (1.0 - until_fraction_eroded)
        for t in range(max_steps):
            if target is not None and self.n_marsh() <= target:
                break
            mag = self.step()
            if mag is None:
                break
        return self.event_sizes

    def steps_to_fraction(self, fraction=0.5, max_steps=None):
        """Number of time steps to erode `fraction` of the initial marsh."""
        if max_steps is None:
            max_steps = self.ny * self.nx
        init_marsh = self.n_marsh()
        target = init_marsh * (1.0 - fraction)
        for t in range(1, max_steps + 1):
            mag = self.step()
            if mag is None:
                return t
            if self.n_marsh() <= target:
                return t
        return max_steps

    def time_to_fraction(self, fraction=0.5, max_steps=None):
        """
        PHYSICAL time (accumulated 1/sum(E_i)) to erode `fraction` of the
        initial marsh. This is the tau_i of Fig. 4.
        """
        if max_steps is None:
            max_steps = self.ny * self.nx
        init_marsh = self.n_marsh()
        target = init_marsh * (1.0 - fraction)
        for t in range(1, max_steps + 1):
            mag = self.step()
            if mag is None:
                break
            if self.n_marsh() <= target:
                break
        return self.phys_time

    def ip_time_to_fraction(self, fraction=0.5, max_steps=None):
        """
        Invasion-percolation time (Roux & Guyon, 1989, cited by the paper) to
        erode `fraction` of the initial marsh: the time is set by the slowest
        (most resistant) cell that had to be crossed,
            tau = 1 / E(r_threshold) = exp(r_threshold / P) / (alpha * P**beta),
        where r_threshold is the largest resistance eroded along the way.
        This is the tau_i plotted in Fig. 4.
        """
        if max_steps is None:
            max_steps = self.ny * self.nx
        init_marsh = self.n_marsh()
        target = init_marsh * (1.0 - fraction)
        for t in range(1, max_steps + 1):
            mag = self.step()
            if mag is None:
                break
            if self.n_marsh() <= target:
                break
        return 1.0 / erosion_rate(self.rmax_eroded, self.P)


# --------------------------------------------------------------------------
# Ensemble helpers (the model is stochastic -> average over seeds)
# --------------------------------------------------------------------------
def ensemble_event_sizes(P, n_seeds=20, ny=200, nx=100, r_mean=0.5, dr=1.0,
                         max_steps=None, base_seed=0):
    """Pool per-step erosion event magnitudes over many seeded realisations."""
    all_events = []
    for s in range(n_seeds):
        m = MarshEdgeModel(ny=ny, nx=nx, P=P, r_mean=r_mean, dr=dr,
                           seed=base_seed + s)
        all_events.extend(m.run(max_steps=max_steps))
    return np.asarray(all_events, dtype=float)


def ensemble_ip_threshold(dr, fraction=0.5, n_seeds=20, ny=120, nx=60,
                          r_mean=0.5, base_seed=0):
    """
    Mean invasion-percolation minimax threshold r_c to erode `fraction` of the
    domain, averaged over many seeds, for a given resistance range `dr`
    (Fig. 4). r_c is the rate-limiting resistance; tau = exp(r_c/P)/(alpha*P^b).
    """
    rcs = [invasion_percolation_threshold(ny, nx, r_mean, dr, fraction,
                                          seed=base_seed + s)
           for s in range(n_seeds)]
    return float(np.mean(rcs)), float(np.std(rcs))


def ensemble_ip_time(P, dr, fraction=0.5, n_seeds=20, ny=120, nx=60,
                     r_mean=0.5, base_seed=0):
    """
    Mean invasion-percolation time to erode `fraction` of the domain, over
    many seeds, for a given resistance range `dr` (Fig. 4). The time is set by
    the minimax invasion-percolation threshold r_c (Roux & Guyon, 1989):
        tau = 1 / E(r_c) = exp(r_c / P) / (alpha * P**beta).
    """
    rc, _ = ensemble_ip_threshold(dr, fraction, n_seeds, ny, nx, r_mean,
                                  base_seed)
    return float(1.0 / erosion_rate(rc, P))


def window_event_sizes(per_step_sizes, dt):
    """
    Aggregate per-step cell removals into non-overlapping windows of `dt`
    steps. Returns the number of cells eroded within each Dt window -- the
    'magnitude of an erosion event' of the paper (Fig. 3 caption).
    """
    ev = np.asarray(per_step_sizes, dtype=float)
    if dt <= 1:
        return ev
    n_full = (ev.size // dt) * dt
    if n_full == 0:
        return np.array([ev.sum()])
    return ev[:n_full].reshape(-1, dt).sum(axis=1)


def ensemble_window_events(P, dt, n_seeds=20, ny=200, nx=100, r_mean=0.5,
                           dr=1.0, max_steps=None, base_seed=0):
    """
    Pool Dt-windowed erosion-event magnitudes over many seeded realisations.
    This is the quantity histogrammed for Fig. 3 (N(n)).
    """
    all_windows = []
    for s in range(n_seeds):
        m = MarshEdgeModel(ny=ny, nx=nx, P=P, r_mean=r_mean, dr=dr,
                           seed=base_seed + s)
        per_step = m.run(max_steps=max_steps)
        all_windows.extend(window_event_sizes(per_step, dt))
    return np.asarray(all_windows, dtype=float)


def freq_magnitude(event_sizes, bins=None):
    """
    Histogram of event sizes -> (n, N(n)) where n is event magnitude and
    N(n) is the number of times an event of that magnitude occurred.
    Integer-magnitude counts by default.
    """
    ev = np.asarray(event_sizes, dtype=int)
    ev = ev[ev > 0]
    if ev.size == 0:
        return np.array([]), np.array([])
    counts = np.bincount(ev)
    n = np.nonzero(counts)[0]
    N = counts[n]
    return n.astype(float), N.astype(float)


def logbin_freq_magnitude(event_sizes, base=1.4, nbins=18):
    """
    Logarithmically-binned frequency-magnitude distribution.

    The published Fig. 3B shows ~log-spaced points spanning n=1..~100; a
    log-binned histogram (raw event counts per geometrically-growing bin)
    reproduces that sparse-point structure. Returns (centers, counts).
    """
    ev = np.asarray(event_sizes, dtype=float)
    ev = ev[ev >= 1]
    if ev.size == 0:
        return np.array([]), np.array([])
    edges = np.unique(np.floor(base ** np.arange(0, nbins)).astype(int))
    edges = edges[edges >= 1]
    edges = np.append(edges, edges[-1] + 1)
    counts, _ = np.histogram(ev, bins=edges)
    centers = np.sqrt(edges[:-1] * edges[1:])
    m = counts > 0
    return centers[m].astype(float), counts[m].astype(float)


def fit_powerlaw_slope(n, N, nmin=1, nmax=None):
    """
    Least-squares slope of log10(N) vs log10(n) over [nmin, nmax].
    Returns (slope, intercept).
    """
    n = np.asarray(n, float)
    N = np.asarray(N, float)
    mask = (n >= nmin) & (N > 0)
    if nmax is not None:
        mask &= n <= nmax
    if mask.sum() < 2:
        return np.nan, np.nan
    x = np.log10(n[mask])
    y = np.log10(N[mask])
    A = np.vstack([x, np.ones_like(x)]).T
    slope, intercept = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(slope), float(intercept)


if __name__ == "__main__":
    # quick smoke test
    for P in (0.1, 5.0):
        ev = ensemble_event_sizes(P, n_seeds=3, ny=120, nx=60)
        n, N = freq_magnitude(ev)
        sl, _ = fit_powerlaw_slope(n, N, nmin=2)
        print(f"P={P}: {len(ev)} events, max mag={ev.max():.0f}, "
              f"mean={ev.mean():.2f}, loglog slope={sl:.2f}")
