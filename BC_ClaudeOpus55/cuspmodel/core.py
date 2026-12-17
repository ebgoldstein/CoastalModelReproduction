"""Numba kernels for the cellular swash-particle beach-cusp model.

Single-grain rules follow Werner & Fink (1993, Science 260, 968-971) and its
re-implementation by Coco, Huntley & O'Hare (2000, JGR 105, 21991-22002). The
header of model.py lists the rules the papers leave open and what is done here.

Grid convention: field[i, j]; i cross-shore, cell i spans x in [i dx, (i+1) dx),
i = 0 at the seaward edge; j alongshore, periodic. Particles live in continuous
(x, y) and act on the cell that contains them.
"""
import numpy as np
from numba import njit

MAXF = 121  # largest footprint (11 x 11 cells)


@njit(cache=True)
def footprint_change(h, ic, jc, R, amount, mode, theta, rows, cols, dz):
    """Split a bed change `amount` (>0 deposition, <0 erosion; summed thickness)
    over the (2R+1) x (2R+1) cells centred on (ic, jc).

    mode 0  "plane" (Coco et al. 2000): fit a plane to the footprint elevations
            and put the sediment where it most reduces departures from that plane:
            deposition fills the lowest residuals up to a common level, erosion
            shaves the highest residuals down to a common level.
    mode 1  constant kernel (ignores the existing topography)
    mode 2  pyramidal kernel (ignores the existing topography)

    Fills rows, cols, dz (signed thickness change per cell; sum(dz) == amount)
    and returns the number of cells. Does NOT modify h.
    """
    nx, ny = h.shape
    i_lo = ic - R
    if i_lo < 0:
        i_lo = 0
    i_hi = ic + R
    if i_hi > nx - 1:
        i_hi = nx - 1
    n = 0
    for i in range(i_lo, i_hi + 1):
        for dj in range(-R, R + 1):
            j = jc + dj
            if j < 0:
                j += ny
            elif j >= ny:
                j -= ny
            rows[n] = i
            cols[n] = j
            n += 1
    if amount == 0.0 and mode != 3:
        for k in range(n):
            dz[k] = 0.0
        return n
    if mode == 1:
        a = amount / n
        for k in range(n):
            dz[k] = a
        return n
    if mode == 2:
        wsum = 0.0
        k = 0
        for i in range(i_lo, i_hi + 1):
            for dj in range(-R, R + 1):
                w = (R + 1.0 - abs(i - ic)) * (R + 1.0 - abs(dj))
                dz[k] = w
                wsum += w
                k += 1
        for k in range(n):
            dz[k] *= amount / wsum
        return n
    # ---- plane fit: z ~ zbar + b (xi - xibar) + c eta
    xibar = 0.5 * (i_lo + i_hi) - ic
    zbar = 0.0
    for k in range(n):
        zbar += h[rows[k], cols[k]]
    zbar /= n
    sxx = 0.0
    sxz = 0.0
    syy = 0.0
    syz = 0.0
    k = 0
    for i in range(i_lo, i_hi + 1):
        xi = (i - ic) - xibar
        for dj in range(-R, R + 1):
            z = h[rows[k], cols[k]] - zbar
            sxx += xi * xi
            sxz += xi * z
            syy += dj * dj
            syz += dj * z
            k += 1
    b = sxz / sxx if sxx > 0.0 else 0.0
    c = syz / syy if syy > 0.0 else 0.0
    res = np.empty(MAXF)
    order = np.empty(MAXF, dtype=np.int64)
    k = 0
    for i in range(i_lo, i_hi + 1):
        xi = (i - ic) - xibar
        for dj in range(-R, R + 1):
            res[k] = h[rows[k], cols[k]] - zbar - b * xi - c * dj
            order[k] = k
            k += 1
    if mode == 3:
        # diffusive plane-fit smoothing: spread the bed change evenly and relax the
        # footprint a fraction theta of the way toward its best-fit plane
        # (volume-conserving because the residuals sum to zero)
        a = amount / n
        for k in range(n):
            dz[k] = a - theta * res[k]
        return n
    sgn = 1.0 if amount > 0.0 else -1.0
    # insertion sort of indices by sgn * residual, ascending
    # (deposition: lowest residual first; erosion: highest residual first)
    for a_ in range(1, n):
        ka = order[a_]
        va = sgn * res[ka]
        b_ = a_ - 1
        while b_ >= 0 and sgn * res[order[b_]] > va:
            order[b_ + 1] = order[b_]
            b_ -= 1
        order[b_ + 1] = ka
    mag = abs(amount)
    csum = 0.0
    level = 0.0
    for m in range(1, n + 1):
        csum += sgn * res[order[m - 1]]
        level = (mag + csum) / m
        if m == n or level <= sgn * res[order[m]]:
            break
    for k in range(n):
        d = level - sgn * res[k]
        dz[k] = sgn * d if d > 0.0 else 0.0
    return n


@njit(cache=True)
def repose_enforce(h, ic, jc, R, lim, qi, qj, inq):
    """Enforce the angle of repose starting from the cells within R of (ic, jc).

    Wherever two 4-neighbours differ by more than `lim`, half the excess is moved
    from the higher to the lower cell, so the difference returns to the limit. Cells
    changed by a transfer are re-checked (work queue), so an avalanche is followed
    as far as it runs and no pair touched by it is left steeper than the limit
    (Werner & Fink 1993: "moved down the steepest gradient until no surface angle
    exceeds the angle of repose"). core2f.repose_enforce_2f is the two-fraction version.
    qi, qj (int arrays) and inq (bool grid, all False on entry and on return) are
    scratch space. Returns the number of transfers made.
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
        if moved >= 200000:      # safety valve; just drain the queue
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
def bed_at(h, x, y, inv):
    """Bed elevation at (x, y): linear in x between cell centres (extrapolated to the
    seaward edge), nearest cell in y."""
    nx, ny = h.shape
    j = int(y * inv)
    if j >= ny:
        j = ny - 1
    if j < 0:
        j = 0
    fx = x * inv - 0.5
    i0 = int(np.floor(fx))
    if i0 < 0:
        i0 = 0
    if i0 > nx - 2:
        i0 = nx - 2
    tx = fx - i0
    return h[i0, j] + tx * (h[i0 + 1, j] - h[i0, j])


@njit(cache=True)
def _slope_acc(h, x, y, g, dx):
    """Gravity acceleration components g sin(beta_x), g sin(beta_y) at the cell holding (x, y)."""
    nx, ny = h.shape
    inv = 1.0 / dx
    Ly = ny * dx
    four_dx2 = 4.0 * dx * dx
    i = int(x * inv)
    if i > nx - 2:
        i = nx - 2
    if i < 1:
        i = 1
    yy = y
    if yy < 0.0:
        yy += Ly
    elif yy >= Ly:
        yy -= Ly
    j = int(yy * inv)
    if j >= ny:
        j = ny - 1
    jm = j - 1 if j > 0 else ny - 1
    jp = j + 1 if j < ny - 1 else 0
    ddx = h[i + 1, j] - h[i - 1, j]
    ddy = h[i, jp] - h[i, jm]
    ax = g * ddx / np.sqrt(ddx * ddx + four_dx2)
    ay = g * ddy / np.sqrt(ddy * ddy + four_dx2)
    return ax, ay


@njit(cache=True)
def _bed_wrapped(h, x, y, dx):
    Ly = h.shape[1] * dx
    yy = y - Ly * np.floor(y / Ly)
    return bed_at(h, x, yy, 1.0 / dx)


@njit(cache=True)
def move_particle(h, x, y, u, v, g, dx, dt, x_sw, h_sw):
    """Advance one water particle by dt.

    Swash zone: ballistic under gravity on the BED slope,
        x <- x + u dt - g sin(beta_x) dt^2 / 2,   u <- u - g sin(beta_x) dt,
    with sin(beta) from centred differences of bed elevation at the particle's cell
    (Coco et al. 2000, eqs 1-5); the same in y.
    Surf strip: constant velocity.
    The seaward edge of the swash zone is the line x = x_sw (h_sw <= 0), or the
    bed-elevation contour h = h_sw (h_sw > 0; Werner & Fink 1993). A step that
    crosses the edge is split at the crossing, so gravity acts over the swash-zone
    part of the path only.

    Returns (x, y, u, v, crossed_out, speed^2 at the seaward crossing, y at that
    crossing, in_swash_at_end). y is NOT wrapped here.
    """
    nx, ny = h.shape
    xmax = (nx - 1) * dx
    crossed = False
    sp2x = 0.0
    ycr = 0.0
    if h_sw > 0.0:
        # ------------------------------------------------ edge at a bed elevation
        t_left = dt
        xn = x
        yn = y
        hb = _bed_wrapped(h, x, y, dx)
        if hb < h_sw:
            xe = x + u * dt
            ye = y + v * dt
            if xe < 0.0:
                return xe, ye, u, v, False, 0.0, 0.0, False
            if xe > xmax:
                xe = xmax
            he = _bed_wrapped(h, xe, ye, dx)
            if he < h_sw:
                return xe, ye, u, v, False, 0.0, 0.0, False
            f = (h_sw - hb) / (he - hb)
            t1 = f * dt
            xn = x + u * t1
            yn = y + v * t1
            t_left = dt - t1
        ax, ay = _slope_acc(h, xn, yn, g, dx)
        x2 = xn + u * t_left - 0.5 * ax * t_left * t_left
        y2 = yn + v * t_left - 0.5 * ay * t_left * t_left
        u2 = u - ax * t_left
        v2 = v - ay * t_left
        if x2 > xmax:
            x2 = xmax
            if u2 > 0.0:
                u2 = 0.0
        h2 = _bed_wrapped(h, x2, y2, dx) if x2 >= 0.0 else -1.0
        if h2 < h_sw:
            hs = _bed_wrapped(h, xn, yn, dx)
            den = hs - h2
            f = (hs - h_sw) / den if den > 1e-12 else 0.0
            if f < 0.0:
                f = 0.0
            elif f > 1.0:
                f = 1.0
            t1 = f * t_left
            xc = xn + u * t1 - 0.5 * ax * t1 * t1
            ycr = yn + v * t1 - 0.5 * ay * t1 * t1
            u2 = u - ax * t1
            v2 = v - ay * t1
            crossed = True
            sp2x = u2 * u2 + v2 * v2
            rem = t_left - t1
            x2 = xc + u2 * rem
            y2 = ycr + v2 * rem
            return x2, y2, u2, v2, crossed, sp2x, ycr, False
        return x2, y2, u2, v2, False, 0.0, 0.0, True
    # ---------------------------------------------------- edge at a fixed distance
    t_left = dt
    xn = x
    yn = y
    if x < x_sw:
        if u > 0.0 and x + u * t_left >= x_sw:
            t1 = (x_sw - x) / u
            xn = x_sw
            yn = y + v * t1
            t_left -= t1
        else:
            xn = x + u * t_left
            yn = y + v * t_left
            t_left = 0.0
    if t_left > 0.0:
        ax, ay = _slope_acc(h, xn, yn, g, dx)
        x2 = xn + u * t_left - 0.5 * ax * t_left * t_left
        if x2 < x_sw and xn >= x_sw:
            # leaves the swash zone during this step: crossing time solves
            # 0.5 ax t^2 - u t + (x_sw - xn) = 0
            c0 = x_sw - xn
            if abs(ax) > 1e-12:
                disc = u * u - 2.0 * ax * c0
                if disc < 0.0:
                    disc = 0.0
                sq = np.sqrt(disc)
                ta = (u - sq) / ax
                tb = (u + sq) / ax
                # earliest crossing; a root at t = 0 only counts for a particle that is
                # already moving seaward (on its entry step the particle sits exactly
                # on the edge moving landward, and the crossing wanted is the later one)
                t1 = t_left
                if (ta > 1e-12 or (ta >= 0.0 and u <= 0.0)) and ta < t1:
                    t1 = ta
                if (tb > 1e-12 or (tb >= 0.0 and u <= 0.0)) and tb < t1:
                    t1 = tb
            else:
                t1 = c0 / u if u < 0.0 else t_left
            yn = yn + v * t1 - 0.5 * ay * t1 * t1
            ycr = yn
            u -= ax * t1
            v -= ay * t1
            crossed = True
            sp2x = u * u + v * v
            rem = t_left - t1
            xn = x_sw + u * rem
            if xn >= x_sw:          # guard against round-off
                xn = x_sw - 1e-12
            yn += v * rem
        else:
            yn = yn + v * t_left - 0.5 * ay * t_left * t_left
            xn = x2
            u -= ax * t_left
            v -= ay * t_left
    if xn > xmax:
        xn = xmax
        if u > 0.0:
            u = 0.0
    return xn, yn, u, v, crossed, sp2x, ycr, xn >= x_sw


@njit(cache=True)
def exchange_cell(x, y, xn, yn_wrapped, u, v, dx, nx, ny, lag, in_sw):
    """Cell on which a step's bed change is centred.

    The reference point is the mid-point of the step (so that, with lag = 0, the
    up-rush and back-wash are treated symmetrically whatever the time step). In the
    swash zone (in_sw) the point is then carried on for a further time `lag` (s)
    at the particle's current velocity: sediment is exchanged with the bed a
    distance |v| lag downstream of the particle. No lag is applied in the surf strip.
    """
    inv = 1.0 / dx
    Ly = ny * dx
    xe = 0.5 * (x + xn)
    dy = yn_wrapped - y                 # undo the periodic wrap of the end point
    if dy > 0.5 * Ly:
        dy -= Ly
    elif dy < -0.5 * Ly:
        dy += Ly
    ye = y + 0.5 * dy
    if ye < 0.0:
        ye += Ly
    elif ye >= Ly:
        ye -= Ly
    if lag != 0.0 and in_sw:
        xe += lag * u
        ye += lag * v
        if ye < 0.0:
            ye += Ly
        elif ye >= Ly:
            ye -= Ly
    ie = int(xe * inv) if xe > 0.0 else 0
    if ie > nx - 1:
        ie = nx - 1
    je = int(ye * inv)
    if je >= ny:
        je = ny - 1
    if je < 0:
        je = 0
    return ie, je


@njit(cache=True)
def swash_cycle(h, xp, yp, up, vp, load, cref, alive, ycross,
                g, dx, dt, x_sw, cs, expo, h_ref, cap_limit, surf_mode, surf_cap0,
                R, smooth_mode, theta, smooth_every_step, repose_lim, lag, max_steps, drop_on_cutoff,
                press_r, acc_n, acc_u, acc_v):
    """One swash cycle of the single-grain model (Coco et al. 2000 rules).

    Per time step, per particle (in index order; the bed is updated immediately,
    so later particles feel the changes made by earlier ones):

      motion    move_particle().
      sediment  carrying capacity C = cs |v|^(expo-1) in the swash zone (so flux
                C |v| ~ |v|^expo); in the surf strip C rises linearly from zero at
                the seaward edge to its maximum at the base of the swash zone.
                surf_mode selects how: 0, C = cref x / x_sw (follows the initial
                plane; cref = the particle's own swash-zone capacity at the
                junction, at launch speed on the way in and at exit speed on the
                way out, so the load is continuous across the junction); 1, the
                same with the evolving bed elevation; 2, C = surf_cap0 h / h_ref
                with one fixed coefficient for all particles, so any difference
                between a particle's load and the strip's capacity is exchanged
                with the bed right at the junction.
                3 (Werner & Fink 1993): the edge of the swash zone is the bed
                contour h = h_ref rather than a fixed distance, and C = cref h / h_ref.
                With cap_limit the swash-zone capacity never exceeds the value the
                particle had when it entered the swash zone.
                The particle's load is set to C; the difference is deposited on /
                eroded from the bed through footprint_change(), followed by an
                angle-of-repose check.
      pressure  optional surrogate for alongshore pressure gradients (Coco et al.
                2000, section 3; off when press_r = 0): a swash-zone particle whose
                alongshore velocity is carrying it toward another particle closer
                than press_r has that velocity component reversed.
      removal   a particle leaving the seaward edge drops its remaining load there.
                The cycle ends after max_steps time steps; particles still on the
                beach then are removed and (drop_on_cutoff) drop their load where
                they are.

    acc_n, acc_u, acc_v (optional, pass shape-(0,0) arrays to skip) accumulate
    visit counts and velocity sums per cell for swash-averaged flow maps.
    ycross[p] receives the alongshore position at which particle p left the swash zone.
    Returns (steps taken, particles cut off).
    """
    nx, ny = h.shape
    n = xp.shape[0]
    inv = 1.0 / dx
    Ly = ny * dx
    rows = np.empty(MAXF, dtype=np.int64)
    cols = np.empty(MAXF, dtype=np.int64)
    dz = np.empty(MAXF)
    dummy = np.empty((0, 0))
    do_acc = acc_n.shape[0] == nx
    pw = 0.5 * (expo - 1.0)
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
                # capacity carried into the surf strip = capacity at the crossing
                cx = cs * sp2x if expo == 3.0 else cs * sp2x ** pw
                if cap_limit and cx > cref[p]:
                    cx = cref[p]
                cref[p] = cx
            if yn < 0.0:
                yn += Ly
            elif yn >= Ly:
                yn -= Ly
            if crossed:
                ycross[p] = ycr - Ly * np.floor(ycr / Ly)
            if press_r > 0.0 and in_sw and v != 0.0:
                r2 = press_r * press_r
                for q in range(n):
                    if q == p or not alive[q]:
                        continue
                    ddx = xp[q] - xn
                    if ddx > press_r or ddx < -press_r:
                        continue
                    ddy = yp[q] - yn
                    if ddy > 0.5 * Ly:
                        ddy -= Ly
                    elif ddy < -0.5 * Ly:
                        ddy += Ly
                    if ddx * ddx + ddy * ddy < r2 and ddy * v > 0.0:
                        v = -v
                        break
            xp[p] = xn
            yp[p] = yn
            up[p] = u
            vp[p] = v
            ie, je = exchange_cell(x, y, xn, yn, u, v, dx, nx, ny, lag, in_sw)
            # ---- new carrying capacity
            gone = xn < 0.0
            if gone:
                cap = 0.0
            elif in_sw:
                sp2 = u * u + v * v
                cap = cs * sp2 if expo == 3.0 else cs * sp2 ** pw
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
            amount = load[p] - cap          # > 0: deposit, < 0: erode
            load[p] = cap
            # the patch is smoothed each time the exchange point moves over a new cell;
            # while it stays in the same cell the bed change is only spread evenly
            new_cell = ie != last_i[p] or je != last_j[p]
            last_i[p] = ie
            last_j[p] = je
            if smooth_every_step:
                new_cell = True
            mode = smooth_mode if (new_cell or smooth_mode != 3) else 1
            if amount != 0.0 or (new_cell and smooth_mode == 3):
                m = footprint_change(h, ie, je, R, amount, mode, theta, rows, cols, dz)
                for k in range(m):
                    h[rows[k], cols[k]] += dz[k]
                if repose_lim > 0.0:
                    repose_enforce(h, ie, je, R + 1, repose_lim, qi, qj, inq)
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
            for k in range(m):
                h[rows[k], cols[k]] += dz[k]
            load[p] = 0.0
    return step, n_cut
