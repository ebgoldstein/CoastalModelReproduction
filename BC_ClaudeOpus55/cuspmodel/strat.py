"""Bed bookkeeping for a two-fraction (coarse + fine) bed.

Each cell holds
  * an ACTIVE LAYER of fixed thickness La that the swash exchanges sediment with,
    stored as the coarse and fine thickness it contains (ac, af; ac + af = La
    between swash cycles), and
  * a SUBSTRATE stack of layers of thickness dz, each remembering its coarse
    fraction, so that sediment buried by accretion is exhumed with the right
    composition when the cell later erodes (Hirano-type active layer over a
    book-keeping stratigraphy).

All quantities are thicknesses of sediment (volume per unit bed area, pore space
included), so mass conservation per fraction is conservation of the summed
thicknesses.
"""
import numpy as np
from numba import njit


@njit(cache=True)
def _push(sub_fc, thick, i, j, d, f, dz, lost):
    """Bury thickness d with coarse fraction f on top of the substrate of cell (i, j)."""
    nz = sub_fc.shape[2]
    eps = 1e-12 * dz
    while d > 0.0:
        kt = int(thick[i, j] / dz + 1e-9)
        p = thick[i, j] - kt * dz
        if p < 0.0:
            p = 0.0
        if kt >= nz:
            # stack full: drop the deepest layer and shift down (its sediment is
            # remembered in `lost` so the budget still closes)
            lost[0] += sub_fc[i, j, 0] * dz
            lost[1] += (1.0 - sub_fc[i, j, 0]) * dz
            for k in range(nz - 1):
                sub_fc[i, j, k] = sub_fc[i, j, k + 1]
            sub_fc[i, j, nz - 1] = 0.0
            thick[i, j] -= dz
            continue
        room = dz - p
        add = d if d < room else room
        sub_fc[i, j, kt] = (sub_fc[i, j, kt] * p + f * add) / (p + add)
        thick[i, j] += add
        d -= add
        if d < eps:
            break


@njit(cache=True)
def _pull(sub_fc, thick, i, j, d, dz, fc_base, gained):
    """Exhume thickness d from the top of the substrate; return the coarse thickness in it.

    If the stack is exhausted the remainder comes from an unlimited basement of
    coarse fraction fc_base (recorded in `gained`).
    """
    coarse = 0.0
    eps = 1e-12 * dz
    while d > eps:
        if thick[i, j] <= eps:
            coarse += fc_base * d
            gained[0] += fc_base * d
            gained[1] += (1.0 - fc_base) * d
            thick[i, j] = 0.0
            break
        kt = int(thick[i, j] / dz - 1e-9)
        if kt < 0:
            kt = 0
        p = thick[i, j] - kt * dz
        take = d if d < p else p
        coarse += sub_fc[i, j, kt] * take
        thick[i, j] -= take
        d -= take
        if thick[i, j] - kt * dz <= eps:
            sub_fc[i, j, kt] = 0.0
            thick[i, j] = kt * dz
    return coarse


@njit(cache=True)
def restore_cell(ac, af, sub_fc, thick, i, j, La, dz, fc_base, budget):
    """Return the active layer of cell (i, j) to thickness La by exchange with the substrate.

    Where the layer is thicker than La the excess (at the layer's mixed composition)
    is buried; where thinner, substrate is exhumed into it. The bed elevation is not
    touched: only the position of the active-layer base moves.
    """
    T = ac[i, j] + af[i, j]
    d = T - La
    if d > 0.0:
        f = ac[i, j] / T
        _push(sub_fc, thick, i, j, d, f, dz, budget[0:2])
        ac[i, j] -= f * d
        af[i, j] -= (1.0 - f) * d
    elif d < 0.0:
        c = _pull(sub_fc, thick, i, j, -d, dz, fc_base, budget[2:4])
        ac[i, j] += c
        af[i, j] += (-d) - c


@njit(cache=True)
def restore_active_layer(ac, af, sub_fc, thick, La, dz, fc_base, budget):
    """restore_cell() for every cell.

    budget[0:2] accumulates coarse/fine dropped off the bottom of a full stack,
    budget[2:4] coarse/fine drawn from the basement.
    """
    nx, ny = ac.shape
    for i in range(nx):
        for j in range(ny):
            restore_cell(ac, af, sub_fc, thick, i, j, La, dz, fc_base, budget)


def init_bed(nx, ny, La, dz, nz, fc0, rng=None, fc_noise=0.0, fill=0.5):
    """Uniformly mixed bed: active layer and a half-full substrate stack at coarse fraction fc0.

    fc0 may be a scalar or an (nx, ny) array (e.g. to prescribe coarse patches).
    """
    f = np.broadcast_to(np.asarray(fc0, dtype=float), (nx, ny)).copy()
    if fc_noise > 0 and rng is not None:
        f = np.clip(f + fc_noise * rng.standard_normal((nx, ny)), 0.0, 1.0)
    ac = La * f
    af = La * (1.0 - f)
    n_fill = int(round(fill * nz))
    sub_fc = np.zeros((nx, ny, nz))
    sub_fc[:, :, :n_fill] = f[:, :, None]
    thick = np.full((nx, ny), n_fill * dz)
    return ac, af, sub_fc, thick


def coarse_inventory(ac, af, sub_fc, thick, dz):
    """Total coarse and fine thickness summed over all cells (active layer + substrate)."""
    nz = sub_fc.shape[2]
    k = np.arange(nz)[None, None, :]
    lay = np.clip(thick[:, :, None] - k * dz, 0.0, dz)
    coarse = (sub_fc * lay).sum() + ac.sum()
    fine = ((1.0 - sub_fc) * lay).sum() + af.sum()
    return float(coarse), float(fine)
