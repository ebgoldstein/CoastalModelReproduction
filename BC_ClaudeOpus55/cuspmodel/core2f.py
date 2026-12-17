"""Two-grain-size (coarse + fine) version of the swash-cycle kernel.

The bulk rules are those of core.swash_cycle (Coco et al. 2000): the same particle
motion, the same total carrying capacity, the same morphological smoothing and
angle of repose. With the grain-size switches at their neutral values the bed
elevation evolves exactly as in the single-grain model and the two fractions are
passive tracers.

What is added
  * every cell has an active layer holding a coarse and a fine thickness (ac, af)
    over a substrate stack (strat.py);
  * every particle carries a coarse part `lc` of its load and a water fraction `w`;
  * the composition of what a particle deposits and erodes is size selective;
  * optionally the bed composition feeds back on the flow through infiltration
    (water lost on permeable, fines-poor beds lowers the carrying capacity).

Grain parameters, passed as the array gp (see model2f.GrainParams):
  gp[0] sel_dep    coarse deposited preferentially: share of a deposit that is coarse
                   is s Lc / (s Lc + Lf), s = sel_dep * (1 + (trap - 1) Fc_bed)
  gp[1] trap       >1: coarse grains are retained by coarse beds
  gp[2] mob        relative entrainment mobility of coarse grains on a coarse bed;
                   share of an erosion that is coarse is m Fc / (m Fc + Ff),
                   m = mob * (1 + (overpass - 1) hide(Ff))
  gp[3] overpass   >1: coarse grains are more easily moved over fine beds
  gp[4] f0         e-folding fines fraction of the hiding function hide(Ff)
  gp[5] thr        competence threshold of the coarse fraction, as a fraction of the
                   launch kinetic energy: where w |v|^2 < thr_eff u0^2 fines are
                   entrained in preference to coarse sediment and the coarse load is
                   dropped (exchanged for fine); thr_eff = thr * (chi + (1 - chi)(1 - hide(Ff))).
                   The bulk amount eroded is still set by the single-grain rule, so
                   where the active layer has no fines left coarse sediment is
                   entrained all the same: the rule only acts where fines are available.
  gp[6] chi        threshold on a fine bed relative to a coarse bed (<= 1)
  gp[7] exch       fraction of the load exchanged with the bed in this time step at
                   constant capacity (gross exchange; lets composition change where the
                   bed level does not). model2f converts GrainParams.exch, a fraction
                   per 0.04 s, to the step in use, so the exchange is a rate in time.
  gp[8] k_inf      water-loss rate (1/s) on a clean coarse bed
  gp[9] lam_c      fines fraction at which the pores of the coarse framework are full;
                   permeability falls as (1 - Ff/lam_c)^2 and is zero beyond
  gp[10] u0sq      reference launch speed squared (for the threshold)

Grain size reaches the bed elevation only through infiltration: with gp[8] = 0 the
bed evolves exactly as in the single-grain model whatever the other rules are.
"""
import numpy as np
from numba import njit

from .core import MAXF, footprint_change, bed_at, move_particle, exchange_cell
from .strat import restore_cell


@njit(cache=True)
def hide(ff, f0):
    """0 on a coarse bed, 1 on a fine bed; rises steeply once fines exceed ~f0."""
    if f0 <= 0.0:
        return ff
    return (1.0 - np.exp(-ff / f0)) / (1.0 - np.exp(-1.0 / f0))


@njit(cache=True)
def take(ac, af, sub_fc, thick, budget, La, dzs, fc_base, i, j, amt, m_eff):
    """Remove thickness amt from cell (i, j) and return the coarse thickness in it.

    The share that is coarse is m_eff Fc / (m_eff Fc + Ff) of the active layer
    (m_eff = 1: the layer's own mixture; 0: fines only while any remain). The
    active layer is topped up from the substrate whenever it runs low, so any
    amount can be taken and the bed bookkeeping stays in step with the bed level.
    """
    got_c = 0.0
    low = 0.25 * La
    guard = 0
    while amt > 0.0 and guard < 1000000:
        guard += 1
        T = ac[i, j] + af[i, j]
        if T - amt < low:
            restore_cell(ac, af, sub_fc, thick, i, j, La, dzs, fc_base, budget)
            T = ac[i, j] + af[i, j]
        a_ = amt if amt <= 0.5 * T else 0.5 * T
        # shares and caps from non-negative thicknesses, so that a round-off negative
        # thickness (pure beds) is never handed on
        ca = ac[i, j] if ac[i, j] > 0.0 else 0.0
        fa = af[i, j] if af[i, j] > 0.0 else 0.0
        dn = m_eff * ca + fa
        ec = a_ * m_eff * ca / dn if dn > 0.0 else 0.0
        if ec > ca:
            ec = ca
        ef = a_ - ec
        if ef > fa:
            ef = fa
            ec = a_ - ef
        ac[i, j] -= ec
        af[i, j] -= ef
        got_c += ec
        amt -= a_
    return got_c


@njit(cache=True)
def repose_enforce_2f(h, ic, jc, R, lim, ac, af, sub_fc, thick, budget, La, dzs, fc_base, qi, qj, inq):
    """core.repose_enforce for a two-fraction bed.

    The sediment of every transfer is taken from the donor cell with take() (which
    exhumes substrate when the active layer runs low) and added to the receiving
    cell's active layer, so bed level and sediment column always move together.
    """
    nx, ny = h.shape
    cap = qi.shape[0]
    head = 0
    tail = 0
    count = 0
    i_lo = ic - R
    if i_lo < 0:
        i_lo = 0
    i_hi = ic + R
    if i_hi > nx - 1:
        i_hi = nx - 1
    for i in range(i_lo, i_hi + 1):
        for dj in range(-R, R + 1):
            j = jc + dj
            if j < 0:
                j += ny
            elif j >= ny:
                j -= ny
            qi[tail] = i
            qj[tail] = j
            inq[i, j] = True
            tail += 1
            count += 1
    if tail >= cap:
        tail -= cap
    tol = lim * (1.0 + 1e-9)
    moved = 0
    while count > 0:
        i = qi[head]
        j = qj[head]
        head += 1
        if head == cap:
            head = 0
        count -= 1
        inq[i, j] = False
        if moved >= 200000:
            continue
        for nb in range(4):
            if nb == 0:
                i2 = i + 1
                j2 = j
            elif nb == 1:
                i2 = i - 1
                j2 = j
            elif nb == 2:
                i2 = i
                j2 = j + 1 if j < ny - 1 else 0
            else:
                i2 = i
                j2 = j - 1 if j > 0 else ny - 1
            if i2 < 0 or i2 > nx - 1:
                continue
            diff = h[i, j] - h[i2, j2]
            if diff > tol:
                ih = i
                jh = j
                il = i2
                jl = j2
            elif -diff > tol:
                ih = i2
                jh = j2
                il = i
                jl = j
                diff = -diff
            else:
                continue
            e = 0.5 * (diff - lim)
            got_c = take(ac, af, sub_fc, thick, budget, La, dzs, fc_base, ih, jh, e, 1.0)
            ac[il, jl] += got_c
            af[il, jl] += e - got_c
            h[ih, jh] -= e
            h[il, jl] += e
            moved += 1
            if not inq[ih, jh] and count < cap:
                qi[tail] = ih
                qj[tail] = jh
                inq[ih, jh] = True
                tail += 1
                if tail == cap:
                    tail = 0
                count += 1
            if not inq[il, jl] and count < cap:
                qi[tail] = il
                qj[tail] = jl
                inq[il, jl] = True
                tail += 1
                if tail == cap:
                    tail = 0
                count += 1
    return moved


@njit(cache=True)
def swash_cycle_2f(h, ac, af, sub_fc, thick, budget, La, dzs, fc_base,
                   xp, yp, up, vp, load, lc, wat, cref, alive, ycross,
                   g, dx, dt, x_sw, cs, expo, h_ref, cap_limit, surf_mode, surf_cap0,
                   R, smooth_mode, theta, smooth_every_step, repose_lim, lag, max_steps, drop_on_cutoff,
                   gp, acc_n, acc_u, acc_v):
    """One swash cycle with two sediment fractions. See the module docstring.

    Returns (steps taken, particles cut off).
    """
    nx, ny = h.shape
    n = xp.shape[0]
    inv = 1.0 / dx
    Ly = ny * dx
    rows = np.empty(MAXF, dtype=np.int64)
    cols = np.empty(MAXF, dtype=np.int64)
    dz = np.empty(MAXF)
    do_acc = acc_n.shape[0] == nx
    pw = 0.5 * (expo - 1.0)
    sel_dep = gp[0]
    trap = gp[1]
    mob = gp[2]
    overpass = gp[3]
    f0 = gp[4]
    thr = gp[5]
    chi = gp[6]
    exch = gp[7]
    k_inf = gp[8]
    lam_c = gp[9]
    u0sq = gp[10]
    last_i = np.full(n, -1)
    last_j = np.full(n, -1)
    qi = np.empty(4096, dtype=np.int64)
    qj = np.empty(4096, dtype=np.int64)
    inq = np.zeros((nx, ny), dtype=np.bool_)
    h_sw = h_ref if surf_mode == 3 else -1.0
    n_alive = 0
    for p in range(n):
        if alive[p]:
            n_alive += 1
    step = 0
    while n_alive > 0 and step < max_steps:
        for p in range(n):
            if not alive[p]:
                continue
            x = xp[p]
            y = yp[p]
            xn, yn, u, v, crossed, sp2x, ycr, in_sw = move_particle(h, x, y, up[p], vp[p], g, dx, dt, x_sw, h_sw)
            if crossed:
                cx = cs * sp2x if expo == 3.0 else cs * sp2x ** pw
                cx *= wat[p]
                if cap_limit and cx > cref[p]:
                    cx = cref[p]
                cref[p] = cx
            if yn < 0.0:
                yn += Ly
            elif yn >= Ly:
                yn -= Ly
            if crossed:
                ycross[p] = ycr - Ly * np.floor(ycr / Ly)
            xp[p] = xn
            yp[p] = yn
            up[p] = u
            vp[p] = v
            ie, je = exchange_cell(x, y, xn, yn, u, v, dx, nx, ny, lag, in_sw)
            gone = xn < 0.0
            in_swash = in_sw
            # ---- local bed composition (cell under the exchange point)
            T0 = ac[ie, je] + af[ie, je]
            fcb = ac[ie, je] / T0 if T0 > 0.0 else 0.0
            ffb = 1.0 - fcb
            hd = hide(ffb, f0)
            # ---- infiltration: water lost on permeable (fines-poor) beds
            if k_inf > 0.0 and in_swash and not gone:
                perm = 1.0 - ffb / lam_c
                if perm > 0.0:
                    wat[p] *= np.exp(-k_inf * perm * perm * dt)
            # ---- new carrying capacity (same rule as the single-grain model, times water)
            sp2 = u * u + v * v
            if gone:
                cap = 0.0
            elif in_swash:
                cap = cs * sp2 if expo == 3.0 else cs * sp2 ** pw
                cap *= wat[p]
                if cap_limit and cap > cref[p]:
                    cap = cref[p]
            elif surf_mode == 2:
                hb = bed_at(h, xn, yn, inv)
                cap = surf_cap0 * hb / h_ref if hb > 0.0 else 0.0
            elif surf_mode == 1 or surf_mode == 3:
                hb = bed_at(h, xn, yn, inv)
                cap = cref[p] * hb / h_ref if hb > 0.0 else 0.0
            else:
                cap = cref[p] * xn / x_sw
            L_old = load[p]
            amount = L_old - cap          # > 0: deposit, < 0: erode
            load[p] = cap
            # ---- size-selective rules at this point
            below = in_swash and (not gone) and thr > 0.0 and (
                wat[p] * sp2 < thr * (chi + (1.0 - chi) * (1.0 - hd)) * u0sq)
            m_eff = 0.0 if below else mob * (1.0 + (overpass - 1.0) * hd)
            s_eff = sel_dep * (1.0 + (trap - 1.0) * fcb)
            new_cell = ie != last_i[p] or je != last_j[p]
            last_i[p] = ie
            last_j[p] = je
            if smooth_every_step:
                new_cell = True
            mode = smooth_mode if (new_cell or smooth_mode != 3) else 1
            if amount != 0.0 or (new_cell and smooth_mode == 3):
                m = footprint_change(h, ie, je, R, amount, mode, theta, rows, cols, dz)
                e_uni = amount / m
                # (1) smoothing part of the bed change: sediment moved between cells
                #     carries the composition of the cells it leaves
                if mode == 3:
                    pool = 0.0
                    pool_c = 0.0
                    for k in range(m):
                        r = dz[k] - e_uni
                        if r < 0.0:
                            pool_c += take(ac, af, sub_fc, thick, budget, La, dzs, fc_base,
                                           rows[k], cols[k], -r, 1.0)
                            pool -= r
                    rpos = 0.0
                    for k in range(m):
                        r = dz[k] - e_uni
                        if r > 0.0:
                            rpos += r
                    if rpos > 0.0:
                        # receivers share the pooled coarse sediment in proportion to what
                        # they receive (exactly conservative even for round-off-sized pools)
                        for k in range(m):
                            r = dz[k] - e_uni
                            if r > 0.0:
                                gc = pool_c * (r / rpos)
                                ac[rows[k], cols[k]] += gc
                                af[rows[k], cols[k]] += r - gc
                # (2) the exchange with the particle
                if amount > 0.0:
                    Lc0 = lc[p]
                    Lf0 = L_old - Lc0
                    if Lf0 < 0.0:
                        Lf0 = 0.0
                    den = s_eff * Lc0 + Lf0
                    q = s_eff * Lc0 / den if den > 0.0 else 0.0
                    dcs = q * amount
                    if dcs > Lc0:
                        dcs = Lc0
                    if amount - dcs > Lf0:
                        dcs = amount - Lf0
                    qd = dcs / amount
                    lc[p] = Lc0 - dcs
                    for k in range(m):
                        e = e_uni if mode == 3 else dz[k]
                        ac[rows[k], cols[k]] += qd * e
                        af[rows[k], cols[k]] += (1.0 - qd) * e
                else:
                    gain = 0.0
                    for k in range(m):
                        e = -(e_uni if mode == 3 else dz[k])
                        if e <= 0.0:
                            continue
                        gain += take(ac, af, sub_fc, thick, budget, La, dzs, fc_base,
                                     rows[k], cols[k], e, m_eff)
                    lc[p] += gain
                for k in range(m):
                    h[rows[k], cols[k]] += dz[k]
                if repose_lim > 0.0:
                    repose_enforce_2f(h, ie, je, R + 1, repose_lim, ac, af, sub_fc, thick, budget,
                                      La, dzs, fc_base, qi, qj, inq)
            # (3) exchange at constant capacity: part of the load is swapped with the
            #     bed (all of the coarse load where the flow is below coarse competence)
            if not gone and (exch > 0.0 or below) and load[p] > 0.0:
                Lc0 = lc[p]
                Lf0 = load[p] - Lc0
                if Lf0 < 0.0:
                    Lf0 = 0.0
                if below:
                    X = Lc0
                    xc = Lc0
                else:
                    X = exch * load[p]
                    den = s_eff * Lc0 + Lf0
                    q = s_eff * Lc0 / den if den > 0.0 else 0.0
                    xc = q * X
                    if xc > Lc0:
                        xc = Lc0
                    if X - xc > Lf0:
                        xc = X - Lf0
                if X > 0.0:
                    m = footprint_change(h, ie, je, R, 0.0, 1, 0.0, rows, cols, dz)
                    per = X / m
                    got_c = 0.0
                    for k in range(m):
                        got_c += take(ac, af, sub_fc, thick, budget, La, dzs, fc_base,
                                      rows[k], cols[k], per, m_eff)
                    # each cell gets back the thickness it gave, with the composition of the swapped load
                    for k in range(m):
                        ac[rows[k], cols[k]] += xc / m
                        af[rows[k], cols[k]] += (X - xc) / m
                    lc[p] = Lc0 - xc + got_c
            if do_acc and not gone:
                ia = int(xn * inv)
                ja = int(yn * inv)
                if ja >= ny:
                    ja = ny - 1
                acc_n[ia, ja] += 1.0
                acc_u[ia, ja] += u
                acc_v[ia, ja] += v
            if gone:
                alive[p] = False
                n_alive -= 1
        step += 1
    # ---- particles still on the beach when the cycle ends
    n_cut = 0
    for p in range(n):
        if not alive[p]:
            continue
        n_cut += 1
        alive[p] = False
        if drop_on_cutoff and load[p] != 0.0:
            ie = int(xp[p] * inv) if xp[p] > 0.0 else 0
            if ie > nx - 1:
                ie = nx - 1
            je = int(yp[p] * inv)
            if je >= ny:
                je = ny - 1
            m = footprint_change(h, ie, je, R, load[p], 1, 0.0, rows, cols, dz)
            qd = lc[p] / load[p]
            for k in range(m):
                h[rows[k], cols[k]] += dz[k]
                ac[rows[k], cols[k]] += qd * dz[k]
                af[rows[k], cols[k]] += (1.0 - qd) * dz[k]
            load[p] = 0.0
            lc[p] = 0.0
    return step, n_cut
