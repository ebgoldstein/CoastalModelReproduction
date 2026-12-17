"""Diagnostics for cusp morphology and grain-size sorting.

Conventions: arrays are indexed [i, j] with i cross-shore (i = 0 at the seaward
boundary, increasing landward) and j alongshore (periodic).
"""
import numpy as np


def swash_rows(nx, dx, S, lo=0.2, hi=0.9, x0=0.0):
    """Row indices of cell centres lying between lo*S and hi*S landward of x0."""
    x = (np.arange(nx) + 0.5) * dx - x0
    return np.where((x >= lo * S) & (x <= hi * S))[0]


def alongshore_anomaly(field, rows):
    """Cross-shore average, over `rows`, of the deviation from each row's alongshore mean."""
    sub = field[rows]
    return (sub - sub.mean(axis=1, keepdims=True)).mean(axis=0)


def spectrum_wavelength(anom, dx):
    """Dominant alongshore wavelength from the periodogram peak (parabolic refinement).

    Returns (wavelength, fraction of variance in the peak bin and its two neighbours).
    """
    n = anom.size
    a = anom - anom.mean()
    P = np.abs(np.fft.rfft(a)) ** 2
    P[0] = 0.0
    if P.sum() <= 0:
        return np.nan, 0.0
    k = int(np.argmax(P))
    kf = float(k)
    if 1 <= k < P.size - 1:
        y0, y1, y2 = P[k - 1], P[k], P[k + 1]
        den = y0 - 2 * y1 + y2
        if den != 0:
            kf = k + 0.5 * (y0 - y2) / den
    lo, hi = max(k - 1, 1), min(k + 1, P.size - 1)
    return n * dx / kf, float(P[lo:hi + 1].sum() / P.sum())


def autocorr_wavelength(anom, dx):
    """Wavelength from the first positive peak of the (periodic) autocorrelation."""
    a = anom - anom.mean()
    if not np.any(a):
        return np.nan
    F = np.fft.rfft(a)
    ac = np.fft.irfft(np.abs(F) ** 2, n=a.size)
    ac = ac / ac[0]
    half = ac[: a.size // 2]
    for k in range(2, half.size - 1):
        if half[k] > half[k - 1] and half[k] >= half[k + 1] and half[k] > 0:
            y0, y1, y2 = half[k - 1], half[k], half[k + 1]
            den = y0 - 2 * y1 + y2
            kf = k + (0.5 * (y0 - y2) / den if den != 0 else 0.0)
            return kf * dx
    return np.nan


def count_wavelength(anom, dx, smooth_cells=0):
    """Mean spacing from the number of horns: up-crossings of zero of the anomaly."""
    a = anom - anom.mean()
    if smooth_cells and smooth_cells > 1:
        k = np.ones(int(smooth_cells)) / int(smooth_cells)
        a = np.convolve(np.concatenate([a[-smooth_cells:], a, a[:smooth_cells]]), k, mode="same")[
            smooth_cells:-smooth_cells]
    up = np.sum((a < 0) & (np.roll(a, -1) >= 0))
    if up == 0:
        return np.nan
    return a.size * dx / up


def cusp_metrics(h, dx, S, lo=0.2, hi=0.9, x0=0.0):
    """Spacing and relief of the alongshore pattern in the swash zone."""
    rows = swash_rows(h.shape[0], dx, S, lo, hi, x0)
    an = alongshore_anomaly(h, rows)
    lam_fft, peak_frac = spectrum_wavelength(an, dx)
    lam_ac = autocorr_wavelength(an, dx)
    lam_cnt = count_wavelength(an, dx, smooth_cells=max(int(0.15 * S / dx), 1))
    return {
        "lam_fft": lam_fft,
        "lam_acf": lam_ac,
        "lam_count": lam_cnt,
        "peak_frac": peak_frac,
        "amp_std": float(an.std()),
        "relief": float(np.percentile(an, 95) - np.percentile(an, 5)),
    }


def horn_bay_masks(h, rows, thresh=0.5):
    """Alongshore boolean masks of horns and bays from the swash-zone elevation anomaly.

    Horn: anomaly > +thresh*std; bay: anomaly < -thresh*std.
    """
    an = alongshore_anomaly(h, rows)
    sd = an.std()
    return an > thresh * sd, an < -thresh * sd, an


def sorting_metrics(h, fc, dx, S, lo=0.2, hi=0.9, x0=0.0):
    """How surface coarse fraction co-varies with cusp morphology in the swash zone.

    r_elev_coarse   Pearson r between band-averaged elevation anomaly and coarse-fraction anomaly
    r_cells         the same correlation computed cell by cell (row means removed)
    dfc_horn_bay    mean surface coarse fraction on horns minus in bays
    """
    rows = swash_rows(h.shape[0], dx, S, lo, hi, x0)
    horn, bay, an = horn_bay_masks(h, rows)
    fca = alongshore_anomaly(fc, rows)
    out = {"r_elev_coarse": np.nan, "r_cells": np.nan, "dfc_horn_bay": np.nan,
           "fc_horn": np.nan, "fc_bay": np.nan, "fc_swash_mean": float(fc[rows].mean())}
    if an.std() > 0 and fca.std() > 0:
        out["r_elev_coarse"] = float(np.corrcoef(an, fca)[0, 1])
    hh = h[rows] - h[rows].mean(axis=1, keepdims=True)
    ff = fc[rows] - fc[rows].mean(axis=1, keepdims=True)
    if hh.std() > 0 and ff.std() > 0:
        out["r_cells"] = float(np.corrcoef(hh.ravel(), ff.ravel())[0, 1])
    if horn.any() and bay.any():
        out["fc_horn"] = float(fc[rows][:, horn].mean())
        out["fc_bay"] = float(fc[rows][:, bay].mean())
        out["dfc_horn_bay"] = out["fc_horn"] - out["fc_bay"]
    return out


def slope_horn_bay(h, dx, S, lo=0.2, hi=0.9, x0=0.0):
    """Mean cross-shore beach slope over the swash zone on horns and in bays."""
    rows = swash_rows(h.shape[0], dx, S, lo, hi, x0)
    horn, bay, _ = horn_bay_masks(h, rows)
    if not (horn.any() and bay.any()) or rows.size < 2:
        return np.nan, np.nan
    sl = (h[rows[-1]] - h[rows[0]]) / ((rows[-1] - rows[0]) * dx)
    return float(sl[horn].mean()), float(sl[bay].mean())


def midswash_row(nx, dx, S, x0=0.0, frac=0.5):
    """Index of the alongshore grid line `frac` of the way up the swash zone."""
    return int(np.clip(round((x0 + frac * S) / dx - 0.5), 0, nx - 1))


def line_spectrum(h, dx, S, x0=0.0, frac=0.5):
    """Wavenumber spectrum of bed elevation along one alongshore grid line near the
    centre of the swash zone (the measurement used by Coco et al. 2000).

    Returns (k in cycles/m, periodogram), zero wavenumber excluded.
    """
    line = h[midswash_row(h.shape[0], dx, S, x0, frac)]
    a = line - line.mean()
    P = np.abs(np.fft.rfft(a)) ** 2
    k = np.fft.rfftfreq(a.size, d=dx)
    return k[1:], P[1:]


def peakedness(h, dx, S, x0=0.0, frac=0.5):
    """Spectral peakedness Q_p = (2 / m0^2) * sum_k k S(k)^2 of the mid-swash line.

    Coco et al. (2000, eq. 7) use this as the degree of cusp development. Their
    spectral estimator is not specified; here S(k) is the raw periodogram, m0 its
    sum and k is in cycles per metre, so values are comparable between runs of this
    code but only loosely with the published 0.05 (flat) to 0.2 (developed).

    As written (no wavenumber increment) the number is not dimensionless: a pure
    sinusoid of any amplitude scores 2 / wavelength (0.55 for 3.65 m) and white noise
    2 / domain length (0.07 for 29.2 m). Those two limits bracket the published range
    for a 30 m domain, which is why this form is kept, but the value says nothing
    about amplitude; use it together with relief, and only at one domain length.
    """
    k, P = line_spectrum(h, dx, S, x0, frac)
    m0 = P.sum()
    if m0 <= 0:
        return 0.0
    return float(2.0 * np.sum(k * P ** 2) / m0 ** 2)


def cuspate_beach(nx, ny, dx, tan_beta, x0, eps, lam, from_edge=True):
    """Pre-existing cuspate beach of Coco et al. (2000, eq. 8),
    h = x tan(beta) [1 + eps sin(2 pi y / lam)], eps = (tan b_horn - tan b_bay) / (tan b_horn + tan b_bay).

    from_edge=True takes x from the seaward grid edge, as the equation is written, so
    the surf strip is modulated too. from_edge=False modulates only the swash zone
    (x measured from its base x0; plane seaward of it).
    """
    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dx
    xr = x[:, None] if from_edge else np.maximum(x - x0, 0.0)[:, None]
    return (x * tan_beta)[:, None] + xr * tan_beta * eps * np.sin(2 * np.pi * y / lam)[None, :]


def delta_index(h, h_ref, dx, S, x0):
    """Correlation between the alongshore pattern of bed change in the surf strip
    (its landward 60 %) and the cusp pattern in the swash zone. Negative values mean
    deposition seaward of bays and erosion seaward of horns (Werner & Fink 1993, Fig. 2B)."""
    rows_sw = swash_rows(h.shape[0], dx, S, 0.2, 0.9, x0)
    x = (np.arange(h.shape[0]) + 0.5) * dx
    rows_st = np.where((x >= 0.4 * x0) & (x < x0 - 0.15))[0]
    a = alongshore_anomaly(h - h_ref, rows_sw)
    b = alongshore_anomaly(h - h_ref, rows_st)
    if a.std() <= 0 or b.std() <= 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def flow_divergence_index(count, vbar, h, dx, S, x0=0.0, lo=0.2, hi=0.9):
    """Is the swash-averaged alongshore flow directed from horns toward bays?

    Returns the correlation between the alongshore-mean-removed mean alongshore
    velocity and minus the alongshore bed slope (band-averaged over the swash
    zone): positive = flow runs downhill alongshore, away from horns (horn
    divergent); also the fraction of visited cells where that holds.
    """
    rows = swash_rows(h.shape[0], dx, S, lo, hi, x0)
    hb = h[rows].mean(axis=0)
    slope_y = (np.roll(hb, -1) - np.roll(hb, 1)) / (2 * dx)
    w = count[rows].sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        vb = np.where(w > 0, (vbar[rows] * count[rows]).sum(axis=0) / np.where(w > 0, w, 1), 0.0)
    ok = w > 0
    if ok.sum() < 5 or slope_y[ok].std() == 0 or vb[ok].std() == 0:
        return np.nan, np.nan
    r = np.corrcoef(-slope_y[ok], vb[ok])[0, 1]
    frac = np.mean(np.sign(vb[ok]) == np.sign(-slope_y[ok]))
    return float(r), float(frac)


def exit_through_bays(y_launch, y_exit, h, dx, S, x0=0.0):
    """Share of particles launched opposite horns that leave opposite bays (and vice versa)."""
    rows = swash_rows(h.shape[0], dx, S, 0.2, 0.9, x0)
    horn, bay, _ = horn_bay_masks(h, rows)
    ny = h.shape[1]
    jl = np.minimum((np.asarray(y_launch) / dx).astype(int), ny - 1)
    je = np.minimum((np.asarray(y_exit) / dx).astype(int), ny - 1)
    hl = horn[jl]
    bl = bay[jl]
    out = {}
    out["horn_to_bay"] = float(np.mean(bay[je][hl])) if hl.any() else np.nan
    out["horn_to_horn"] = float(np.mean(horn[je][hl])) if hl.any() else np.nan
    out["bay_to_bay"] = float(np.mean(bay[je][bl])) if bl.any() else np.nan
    out["bay_to_horn"] = float(np.mean(horn[je][bl])) if bl.any() else np.nan
    out["horn_width_frac"] = float(horn.mean())
    out["bay_width_frac"] = float(bay.mean())
    return out


def horn_positions(h, dx, S, x0=0.0, lo=0.1, hi=0.6, min_sep=0.5, min_height=0.25, min_relief=0.01):
    """Alongshore positions (m) of horns: local maxima of the lower-swash elevation
    anomaly, smoothed over 0.3 S, at least min_height standard deviations high and
    at least min_sep * S apart (periodic). A bed whose smoothed anomaly has a 5-95
    percentile range below min_relief (m) has no horns."""
    rows = swash_rows(h.shape[0], dx, S, lo, hi, x0)
    an = alongshore_anomaly(h, rows)
    n = an.size
    k = max(int(0.3 * S / dx), 1)
    a = np.convolve(np.concatenate([an[-k:], an, an[:k]]), np.ones(k) / k, mode="same")[k:-k]
    sd = a.std()
    if sd <= 0 or np.percentile(a, 95) - np.percentile(a, 5) < min_relief:
        return []
    pk = [j for j in range(n) if a[j] > a[j - 1] and a[j] >= a[(j + 1) % n] and a[j] > min_height * sd]
    out = []
    for j in pk:
        if out and (j - out[-1]) * dx < min_sep * S:
            if a[j] > a[out[-1]]:
                out[-1] = j
        else:
            out.append(j)
    if len(out) > 1 and (out[0] + n - out[-1]) * dx < min_sep * S:
        if a[out[0]] >= a[out[-1]]:
            out.pop()
        else:
            out.pop(0)
    return [float((j + 0.5) * dx) for j in out]
