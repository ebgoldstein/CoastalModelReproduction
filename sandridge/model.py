"""
Linear-stability model for shoreface-connected sand ridges and tidal sand banks
on the inner/mid shelf, reproduced FROM SCRATCH from:

    Calvete, Walgreen, de Swart & Falques (2001),
    "A model for sand ridges on the shelf: Effect of tidal and steady currents",
    J. Geophys. Res. Oceans 106(C5), 9311-9325.

This is a LINEAR STABILITY ANALYSIS (not a time-stepping simulation). A
depth-averaged shallow-water flow over an erodible, transversely sloping shelf
carries a basic-state longshore current that is the superposition of a steady
and a tidal component. Infinitesimal bed perturbations  h'(x,y) ~ h(x) exp(i k y + w tau)
are introduced; eliminating the surface and longshore-velocity perturbations leaves
a single cross-shore ODE for the cross-shore velocity perturbation u(x,t) forced by
h(x) (the "flow-over-topography", FOT, problem), plus a tidally averaged bed-evolution
equation that yields a generalized eigenvalue problem for the complex growth rate w(k).

Conventions and equations implemented (paper eq numbers in brackets)
-------------------------------------------------------------------
Nondimensionalization [p.9314]:
    t = sigma^-1 t',  (x,y) = L_S (x',y'),  z_b = L_V z_b',  v = U v',
    z_s = (U sigma L_S / g) z_s',  q = Q q'.
The Froude number F^2 = sigma L_S / sqrt(g L_V) ~ 0.01 is small, so free-surface
terms (~F^2) are dropped; water depth = H(x) (basic) or H - h' (perturbed).

Basic state [eq 11]:
    V(x,t) = alpha*U0(x) + (1-|alpha|)*U1(x)*sin(t + phi(x)),
    U0 = 1 + a*(H-1),   U1 = H*sqrt(1+r^2)/sqrt(H^2+r^2),   phi = arctan(r/H).
    alpha in [-1,1] sets the steady/tidal balance (steady amplitude at x=0).

Reference depth [eq 19]:
    H(x) = 1 + s*x   (0<=x<1),   H(x) = 1+s   (x>=1),    s = s_* L_S / L_V.

FOT problem [eq 16] for u(x,t) given h(x):
    U12 u_txx + U11 u_tx + U10 u_t + U02 u_xx + U01 u_x + U00 u = H1 h_x + H0 h
with the Appendix-A coefficients (U12..U00, H1, H0).

Bed evolution / eigenvalue problem [eq 17, 18]:
    w h = -beta <S1> - eps (1-beta) <S3>,
    S1 = -(H_x/H) u + i k (V/H) h - gamma1 (h_xx - k^2 h)                         [18a]
    S3 = |V|^2 [ (-3 H_x/H + 2 V_x/V) u - 2 u_x + 3 i k (V/H) h
                 - gamma3 |V| ( h_xx + (3 V_x/V) h_x - k^2 h ) ]                   [18b]
    <.> = average over the tidal cycle (over fast time t).
BCs: u(0)=u(inf)=0, h(0)=h(inf)=0.   Growth rate Omega_r = Re[w], migration c = -Im[w]/k.

Numerics
--------
Cross-shore x: finite differences on a truncated domain [0, Lx] (Lx >> 1).
Fast tidal time t: Fourier pseudospectral collocation on Nt equally spaced points
in [0, 2pi) (exact for trig. polynomials), capturing the tidal harmonics generated
by the V, V^2, ... coefficients. This is the spectral t-treatment the paper uses
(Fourier-Galerkin in t); collocation is equivalent for periodic problems.

For each h basis vector we solve the FOT linear system for u(x,t), tidally average
S1,S3 to get the per-x bed-tendency, assemble the dense operator  L  such that
w h = L h, and solve the standard eigenvalue problem with numpy/scipy.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
import scipy.linalg as sla


# ----------------------------------------------------------------------------------
# Parameters
# ----------------------------------------------------------------------------------
@dataclass
class Params:
    """Model parameters (nondimensional unless noted).  Defaults: Dutch-shelf set."""
    # --- geometry / hydrodynamics ---
    alpha: float = -0.44      # steady/tidal balance, V0 amplitude at x=0   (in [-1,1])
    r: float = 0.38           # nondim bottom friction  r = mu/(sigma L_V)
    fhat: float = 0.8         # nondim Coriolis  f/sigma
    lam: float = 0.48         # advection number  lambda = U/(sigma L_S)
    s: float = 0.33           # nondim shelf slope (H goes 1 -> 1+s over 0<x<1)
    a: float = 1.0            # fraction of steady flow driven by longshore pressure
                              # gradient (a=1 -> realistic shoreface-connected ridges;
                              # a=0 -> wind-driven, uniform steady current).
    tau_sx: float = 0.0       # cross-shore wind stress (nondim); default none
    s0: float | None = None   # steady longshore pressure-gradient forcing (nondim).
                              # If None it is set consistently from a, r, alpha as
                              # s0 = -a*r*alpha  (see eq 11/12: -s0/r = a*alpha).

    # --- weather / sediment ---
    beta: float = 1.0         # fraction of time with storms  (1 = storm dominated)
    eps: float = 8.7e-2       # Q3/Q1 ratio of fair-weather to storm flux scale
    gamma1: float = 9.4e-5    # storm bed-slope coefficient
    gamma3: float = 1.8e-3    # fair-weather bed-slope coefficient

    # --- numerics ---
    Lx: float = 6.0           # truncated offshore extent (x in [0, Lx]); H flat for x>1
    Nx: int = 121             # number of cross-shore grid points (incl. boundaries)
    Nt: int = 16              # number of tidal collocation points (Fourier)

    # --- dimensional scales (for converting nondim -> physical) ---
    sigma: float = 1.4e-4     # M2 tidal frequency [1/s]
    L_S: float = 12.0e3       # inner-shelf width [m]
    L_V: float = 15.0         # depth at x=0 [m]
    U: float = 0.80           # velocity scale (storm total amplitude) [m/s]
    Q1: float = 8.8e-5        # storm sediment flux scale [m^2/s]
    porosity: float = 0.4

    def __post_init__(self):
        # consistent longshore pressure-gradient forcing if not given explicitly.
        if self.s0 is None:
            self.s0 = -self.a * self.r * self.alpha

    def copy(self, **kw):
        d = self.__dict__.copy()
        # if alpha/a/r change but s0 was auto-derived, recompute unless s0 explicitly set
        explicit_s0 = "s0" in kw
        d.update(kw)
        if not explicit_s0:
            d["s0"] = None  # force recompute in __post_init__
        return Params(**d)


# ----------------------------------------------------------------------------------
# Cross-shore grid + finite-difference operators
# ----------------------------------------------------------------------------------
def make_grid(p: Params):
    """Uniform x grid on [0, Lx] and 2nd-order FD first/second derivative matrices."""
    x = np.linspace(0.0, p.Lx, p.Nx)
    dx = x[1] - x[0]
    n = p.Nx
    D1 = np.zeros((n, n))
    D2 = np.zeros((n, n))
    # interior: centered 2nd order
    for i in range(1, n - 1):
        D1[i, i - 1] = -1.0 / (2 * dx)
        D1[i, i + 1] = 1.0 / (2 * dx)
        D2[i, i - 1] = 1.0 / dx ** 2
        D2[i, i] = -2.0 / dx ** 2
        D2[i, i + 1] = 1.0 / dx ** 2
    # one-sided 2nd order at boundaries (used only where rows are not overwritten by BCs)
    D1[0, 0:3] = np.array([-3.0, 4.0, -1.0]) / (2 * dx)
    D1[-1, -3:] = np.array([1.0, -4.0, 3.0]) / (2 * dx)
    D2[0, 0:4] = np.array([2.0, -5.0, 4.0, -1.0]) / dx ** 2
    D2[-1, -4:] = np.array([-1.0, 4.0, -5.0, 2.0]) / dx ** 2
    return x, dx, D1, D2


def basic_state(x, p: Params):
    """Return H, H_x, H_xx and the steady/tidal velocity building blocks (all on x grid).

    V(x,t) = V0(x) + Vs(x) sin(t + phi(x));  V0 = alpha*U0, Vs = (1-|alpha|)*U1.
    We return V0, Vs, phi and their x-derivatives so V, V_x, V_xx, V_t, V_tx can be
    formed at any t.
    """
    H = np.where(x < 1.0, 1.0 + p.s * x, 1.0 + p.s)
    Hx = np.where(x < 1.0, p.s * np.ones_like(x), 0.0)
    Hxx = np.zeros_like(x)
    # NOTE: kink in H' at x=1 is a measure-zero point; Hxx=0 elsewhere (piecewise linear/const)

    U0 = 1.0 + p.a * (H - 1.0)
    U0x = p.a * Hx

    rt = np.sqrt(1.0 + p.r ** 2)
    U1 = H * rt / np.sqrt(H ** 2 + p.r ** 2)
    # dU1/dx
    denom = np.sqrt(H ** 2 + p.r ** 2)
    U1x = rt * (denom - H * (H / denom)) / (denom ** 2) * Hx  # quotient rule
    # = rt * (H^2+r^2 - H^2) / (H^2+r^2)^{3/2} * Hx = rt*r^2/denom^3 * Hx
    U1x = rt * p.r ** 2 / denom ** 3 * Hx

    phi = np.arctan2(p.r, H)
    # d phi/dx = d/dx arctan(r/H) = -r/(H^2+r^2) * Hx
    phix = -p.r / (H ** 2 + p.r ** 2) * Hx
    phixx = np.zeros_like(x)  # Hx piecewise const so phix piecewise -> phixx ~ 0 in interior

    V0 = p.alpha * U0
    V0x = p.alpha * U0x
    Vs = (1.0 - abs(p.alpha)) * U1
    Vsx = (1.0 - abs(p.alpha)) * U1x

    return dict(H=H, Hx=Hx, Hxx=Hxx, V0=V0, V0x=V0x, Vs=Vs, Vsx=Vsx,
                phi=phi, phix=phix, phixx=phixx, U0=U0, U0x=U0x)


def velocity_field(bs, t):
    """V, V_x, V_xx, V_t, V_tx, V_xxx-free at tidal phase t (arrays over x).

    V  = V0 + Vs sin(t+phi)
    V_x= V0x + Vsx sin(t+phi) + Vs cos(t+phi) phix
    V_t= Vs cos(t+phi)
    V_tx = Vsx cos(t+phi) - Vs sin(t+phi) phix
    V_xx: requires Vsxx, phixx; with piecewise-linear H both ~0 in the interior, but we
          include the dominant cross term.  (Hxx=0 interior => leading terms vanish.)
    """
    s_ = np.sin(t + bs["phi"])
    c_ = np.cos(t + bs["phi"])
    V = bs["V0"] + bs["Vs"] * s_
    Vx = bs["V0x"] + bs["Vsx"] * s_ + bs["Vs"] * c_ * bs["phix"]
    Vt = bs["Vs"] * c_
    Vtx = bs["Vsx"] * c_ - bs["Vs"] * s_ * bs["phix"]
    # V_xx (interior; Hxx=Vsxx=phixx=0): V_xx = 2*Vsx*c*phix - Vs*s*phix^2
    Vxx = 2.0 * bs["Vsx"] * c_ * bs["phix"] - bs["Vs"] * s_ * bs["phix"] ** 2
    return V, Vx, Vxx, Vt, Vtx


# ----------------------------------------------------------------------------------
# Time (tidal) Fourier collocation operator
# ----------------------------------------------------------------------------------
def fourier_diff_matrix(Nt):
    """First-derivative matrix for a 2pi-periodic function sampled on Nt equispaced pts.
    (Standard spectral differentiation matrix; exact for trig polynomials of degree<Nt/2.)
    """
    if Nt % 2 != 0:
        raise ValueError("use even Nt")
    j = np.arange(Nt)
    t = 2 * np.pi * j / Nt
    D = np.zeros((Nt, Nt))
    for i in range(Nt):
        for k in range(Nt):
            if i != k:
                D[i, k] = 0.5 * (-1) ** (i - k) / np.tan((t[i] - t[k]) / 2.0)
    return t, D


# ----------------------------------------------------------------------------------
# Assemble the FOT operator and the eigenvalue operator
# ----------------------------------------------------------------------------------
def build_operator(p: Params, k: float, return_grid: bool = False,
                   return_fot: bool = False):
    """Assemble the generalized operator L (size Nx x Nx) so that the eigenproblem is
    w h = L h, where h is the bed-perturbation amplitude on the x grid.

    Steps:
      1. Build FOT system A_FOT u = B_FOT h  on the (x,t) tensor grid.
         u, h are eliminated of v and eta already (eq 16).  u(0)=u(Lx)=0 enforced.
      2. Solve u = A_FOT^{-1} B_FOT  (Nx*Nt  x  Nx) for each unit h column.
      3. Form tidally-averaged bed tendency  -beta<S1> - eps(1-beta)<S3> as a linear
         map of (u, h): gives L (Nx x Nx).  h(0)=h(Lx)=0 enforced.

    If return_fot=True, also return U_of_h (the FOT solution operator mapping a full
    h-vector to u(x,t) on the time-tensored grid), the tidal collocation times tt, and
    the FD matrices (D1,D2) -- used by mode_fields() to reconstruct the perturbed
    tidally-averaged velocity field of an eigenmode (for the Fig 5 / Fig 7 patterns).
    """
    x, dx, D1, D2 = make_grid(p)
    bs = basic_state(x, p)
    H, Hx, Hxx = bs["H"], bs["Hx"], bs["Hxx"]
    Nx, Nt = p.Nx, p.Nt
    lam, r, fhat = p.lam, p.r, p.fhat

    tt, Dt = fourier_diff_matrix(Nt)

    I_x = np.eye(Nx)
    I_t = np.eye(Nt)

    # index helper for tensor grid:  flat = it*Nx + ix   (time-major blocks)
    def kron_t(time_mat, space_mat):
        return np.kron(time_mat, space_mat)

    # ----- constant-in-time (diagonal-in-t) parts of the U-coefficients -----
    # U12=1, U11=Hx/H, U10=-k^2+Hxx/H-Hx^2/H^2  (no V): act with d/dt via Dt
    U11 = Hx / H
    U10 = -k ** 2 + Hxx / H - Hx ** 2 / H ** 2
    # time-derivative terms:  U12 u_txx + U11 u_tx + U10 u_t
    #   d/dt -> Dt (in t),  combined with x-operators
    A = np.zeros((Nx * Nt, Nx * Nt), dtype=complex)
    # U12 * u_txx :  Dt (x) D2
    A += kron_t(Dt, D2)
    # U11 * u_tx :  Dt (x) diag(U11) D1
    A += kron_t(Dt, np.diag(U11) @ D1)
    # U10 * u_t :  Dt (x) diag(U10)
    A += kron_t(Dt, np.diag(U10))

    # constant part of U02 = r/H  -> u_xx ;  and the (fhat/lam) part inside U00
    A += kron_t(I_t, np.diag(r / H) @ D2)

    # constant part of U00:  r(-k^2/H + Hxx/H^2 - 2Hx^2/H^3) + ikλ*(fhat/λ)*Hx/H
    U00_const = (r * (-k ** 2 / H + Hxx / H ** 2 - 2 * Hx ** 2 / H ** 3)
                 + 1j * k * fhat * Hx / H)          # ikλ*(fhat/λ)/H * Hx = i k fhat Hx/H
    A += kron_t(I_t, np.diag(U00_const))

    # ----- time-dependent (V-bearing) parts: evaluate per tidal collocation point -----
    # RHS B (forcing from h):  H1 h_x + H0 h ; both depend on t via V.
    B = np.zeros((Nx * Nt, Nx), dtype=complex)

    for it in range(Nt):
        t = tt[it]
        V, Vx, Vxx, Vt, Vtx = velocity_field(bs, t)
        sl = slice(it * Nx, (it + 1) * Nx)

        # U02 time part: + i k lam V * u_xx   (added into this time row-block)
        A[sl, sl] += (np.diag(1j * k * lam * V) @ D2)
        # U01 = i k lam V Hx/H  * u_x
        A[sl, sl] += (np.diag(1j * k * lam * V * Hx / H) @ D1)
        # U00 time part: ikλ[ -k^2 V - V_xx + (Vx Hx + V Hxx)/H - V Hx^2/H^2 ]
        U00_t = 1j * k * lam * (-k ** 2 * V - Vxx
                                + (Vx * Hx + V * Hxx) / H
                                - V * Hx ** 2 / H ** 2)
        A[sl, sl] += np.diag(U00_t)

        # ----- RHS forcing  H1 h_x + H0 h -----
        # H1 = -lam k^2 V^2 / H + ik[ Vt/H + r(2V - alpha U0)/H^2 - s0/H ]
        H1 = (-lam * k ** 2 * V ** 2 / H
              + 1j * k * (Vt / H + r * (2 * V - p.alpha * bs["U0"]) / H ** 2 - p.s0 / H))
        # H0 = lam k^2 [ (-2 V Vx - (fhat/lam) V)/H + V^2 Hx/H^2 ] - k^2 tau_sx/H^2
        #      + ik{ Vtx/H - Vt Hx/H^2 + (s0/H^2) Hx
        #            + r[ (2Vx - alpha U0x)/H^2 - 2(2V - alpha U0)Hx/H^3 ] }
        H0 = (lam * k ** 2 * ((-2 * V * Vx - (fhat / lam) * V) / H + V ** 2 * Hx / H ** 2)
              - k ** 2 * p.tau_sx / H ** 2
              + 1j * k * (Vtx / H - Vt * Hx / H ** 2 + (p.s0 / H ** 2) * Hx
                          + r * ((2 * Vx - p.alpha * bs["U0x"]) / H ** 2
                                 - 2 * (2 * V - p.alpha * bs["U0"]) * Hx / H ** 3)))
        B[sl, :] = np.diag(H1) @ D1 + np.diag(H0)

    # ----- boundary conditions on u: u(0)=u(Lx)=0 at every tidal time -----
    for it in range(Nt):
        for ib in (0, Nx - 1):
            row = it * Nx + ib
            A[row, :] = 0.0
            A[row, row] = 1.0
            B[row, :] = 0.0

    # ----- solve FOT:  u = A^{-1} B  (Nx*Nt x Nx) -----
    U_of_h = np.linalg.solve(A, B)   # u for each unit-h column

    # ----- bed tendency operator: L h = -beta<S1> - eps(1-beta)<S3>, eliminate u -----
    # S1, S3 are linear in (u, h).  Build their x-operators per tidal time then average.
    L = np.zeros((Nx, Nx), dtype=complex)
    g1, g3 = p.gamma1, p.gamma3
    Hx_over_H = Hx / H

    for it in range(Nt):
        t = tt[it]
        V, Vx, Vxx, Vt, Vtx = velocity_field(bs, t)
        sl = slice(it * Nx, (it + 1) * Nx)
        u_blk = U_of_h[sl, :]   # u(x) at this t as linear map of h  (Nx x Nx)

        # S1 = -(Hx/H) u + i k (V/H) h - gamma1 (h_xx - k^2 h)        [18a]
        #   u_blk is u as a linear map of h; the h-only terms add as diagonal/D2 ops.
        S1 = (np.diag(-Hx_over_H) @ u_blk
              + np.diag(1j * k * V / H)
              - g1 * (D2 - k ** 2 * I_x))

        # S3 = |V|^2 [ (-3Hx/H + 2 Vx/V) u - 2 u_x + 3 i k (V/H) h
        #              - gamma3 |V| ( h_xx + (3 Vx/V) h_x - k^2 h ) ]  [18b]
        absV = np.abs(V)
        Vsafe = np.where(np.abs(V) < 1e-9, 1e-9, V)
        coef_u = (-3 * Hx_over_H + 2 * Vx / Vsafe)
        S3 = (np.diag(absV ** 2) @ (np.diag(coef_u) @ u_blk
                                    - 2.0 * (D1 @ u_blk)
                                    + np.diag(3j * k * V / H)
                                    - g3 * (np.diag(absV) @ (D2
                                                             + np.diag(3 * Vx / Vsafe) @ D1
                                                             - k ** 2 * I_x))))
        # tidal average (mean over equispaced points = trapezoid for periodic)
        L += -(p.beta * S1 + p.eps * (1 - p.beta) * S3) / Nt

    # ----- boundary conditions on h: h(0)=h(Lx)=0 -----
    # Enforce by deleting boundary rows/cols (Dirichlet) -> reduced eigenproblem.
    interior = np.arange(1, Nx - 1)
    L_red = L[np.ix_(interior, interior)]

    if return_fot:
        return L_red, x, interior, bs, U_of_h, tt, D1, D2
    if return_grid:
        return L_red, x, interior, bs
    return L_red


# ----------------------------------------------------------------------------------
# Perturbed (tidally-averaged) velocity field of an eigenmode -> for the pattern plots
# ----------------------------------------------------------------------------------
def mode_fields(p: Params, k: float, mode_select="fastest", k_is_target=False):
    """Reconstruct, for the preferred bed mode at wavenumber k, the cross-shore bed
    amplitude h(x) AND the perturbed tidally-averaged depth-mean velocity (u_bar, v_bar)
    over x, used to draw the Fig 5 / Fig 7 patterns (bed contours + velocity vectors).

    The velocity perturbation is obtained from the FOT solution u(x,t)=U_of_h @ h and the
    continuity relation (15):  v = (V/H) h + (i/k)(u_x + (H_x/H) u).  Both are then
    tidally averaged.  Returns dict(x, h, ubar, vbar, omega, growth, migration).
    """
    out = build_operator(p, k, return_fot=True)
    L_red, x, interior, bs, U_of_h, tt, D1, D2 = out
    H, Hx = bs["H"], bs["Hx"]
    Nx, Nt = p.Nx, p.Nt

    evals, evecs = sla.eig(L_red)
    if mode_select == "fastest":
        idx = int(np.argmax(evals.real))
    else:
        # mode_select is an integer rank into the descending-growth ordering
        order = np.argsort(-evals.real)
        idx = order[int(mode_select)]
    w = evals[idx]
    h_full = np.zeros(Nx, dtype=complex)
    h_full[interior] = evecs[:, idx]
    # normalize bed amplitude (peak = 1, real-positive at the peak)
    ip = int(np.argmax(np.abs(h_full)))
    if abs(h_full[ip]) > 0:
        h_full = h_full / h_full[ip]

    # u(x,t) for this mode on the time-tensored grid, then v from (15); tidally average.
    u_xt = U_of_h @ h_full                      # length Nx*Nt
    ubar = np.zeros(Nx, dtype=complex)
    vbar = np.zeros(Nx, dtype=complex)
    for it in range(Nt):
        t = tt[it]
        V, *_ = velocity_field(bs, t)
        u_t = u_xt[it * Nx:(it + 1) * Nx]
        ux = D1 @ u_t
        v_t = (V / H) * h_full + (1j / k) * (ux + (Hx / H) * u_t)
        ubar += u_t / Nt
        vbar += v_t / Nt

    growth = w.real
    migration = -w.imag / k if k != 0 else np.nan
    return dict(x=x, h=h_full, ubar=ubar, vbar=vbar,
                omega=w, growth=growth, migration=migration)


# ----------------------------------------------------------------------------------
# Eigenvalue solve + dispersion
# ----------------------------------------------------------------------------------
def growth_and_mode(p: Params, k: float, n_return: int = 1):
    """Solve the eigenvalue problem at wavenumber k.

    Returns (omega, growth, migration, mode_x, mode_h) for the fastest-growing mode,
    where growth = Re[omega], migration c = -Im[omega]/k, mode on the full x grid.
    """
    L_red, x, interior, bs = build_operator(p, k, return_grid=True)
    evals, evecs = sla.eig(L_red)
    # fastest growing = max real part
    order = np.argsort(-evals.real)
    w = evals[order[0]]
    growth = w.real
    migration = -w.imag / k if k != 0 else np.nan
    # reconstruct mode on full grid (zeros at boundaries)
    h_full = np.zeros(p.Nx, dtype=complex)
    h_full[interior] = evecs[:, order[0]]
    # normalize
    if np.max(np.abs(h_full)) > 0:
        h_full = h_full / h_full[np.argmax(np.abs(h_full))]
    return w, growth, migration, x, h_full


def growth_migration(p: Params, k: float):
    """Fast: fastest-growing eigenvalue only (no eigenvectors). Returns (growth, c)."""
    L_red = build_operator(p, k)
    ev = sla.eigvals(L_red)
    w = ev[np.argmax(ev.real)]
    return w.real, (-w.imag / k if k != 0 else np.nan)


def dispersion(p: Params, ks):
    """Compute growth rate and migration over an array of wavenumbers k."""
    ks = np.asarray(ks, float)
    grow = np.empty_like(ks)
    mig = np.empty_like(ks)
    for i, k in enumerate(ks):
        grow[i], mig[i] = growth_migration(p, k)
    return grow, mig


def preferred_mode(p: Params, k_lo=0.5, k_hi=20.0, nk=60, refine=True):
    """Find the wavenumber of maximum growth rate (the preferred ridge mode)."""
    ks = np.linspace(k_lo, k_hi, nk)
    grow, mig = dispersion(p, ks)
    i = int(np.argmax(grow))
    k_star = ks[i]
    if refine and 0 < i < nk - 1:
        # parabolic (3-point) refinement of the peak location
        x0, x1, x2 = ks[i - 1], ks[i], ks[i + 1]
        y0, y1, y2 = grow[i - 1], grow[i], grow[i + 1]
        denom = (y0 - 2 * y1 + y2)
        if abs(denom) > 1e-30:
            dxk = x1 - x0
            k_star = x1 + 0.5 * dxk * (y0 - y2) / denom
    w, g, c, xg, h = growth_and_mode(p, k_star)
    return dict(k=k_star, omega=w, growth=g, migration=c, x=xg, h=h, ks=ks, grow=grow, mig=mig)


def preferred_k(p: Params, ks):
    """Return (k_star, growth_max) over a given wavenumber array, with parabolic peak
    refinement. Faster than preferred_mode (no eigenvector). Used for the locus curves."""
    ks = np.asarray(ks, float)
    grow = np.array([growth_migration(p, k)[0] for k in ks])
    i = int(np.argmax(grow))
    k_star = ks[i]
    if 0 < i < len(ks) - 1:
        x0, x1, x2 = ks[i - 1], ks[i], ks[i + 1]
        y0, y1, y2 = grow[i - 1], grow[i], grow[i + 1]
        d = (y0 - 2 * y1 + y2)
        if abs(d) > 1e-30:
            k_star = x1 + 0.5 * (x1 - x0) * (y0 - y2) / d
    return float(k_star), float(grow[i])


# ----------------------------------------------------------------------------------
# Dimensional conversions
# ----------------------------------------------------------------------------------
def wavelength_km(k, p: Params):
    """Dimensional alongshore wavelength from nondim wavenumber k."""
    return 2 * np.pi / k * p.L_S / 1000.0


def efolding_years(growth, p: Params):
    """Dimensional e-folding time T_e = 1/(growth) on the morphological timescale.
    Morphological timescale T_M = L_V L_S / Q1.  Growth is per T_M, so T_e = T_M/growth.
    """
    T_M = p.L_V * p.L_S / p.Q1     # seconds
    yr = 365.25 * 24 * 3600.0
    return (T_M / growth) / yr if growth != 0 else np.inf


def migration_m_per_yr(c, p: Params):
    """Dimensional migration speed [m/yr] from nondim phase speed c.
    Phase speed scale: the bed migrates on the morphological timescale; the nondim
    migration c (=-Im w / k) is in units of (L_S / T_M).  So c_dim = c * L_S / T_M.
    """
    T_M = p.L_V * p.L_S / p.Q1
    yr = 365.25 * 24 * 3600.0
    return c * p.L_S / T_M * yr


# ----------------------------------------------------------------------------------
# Resolution self-check
# ----------------------------------------------------------------------------------
def convergence_check(p: Params, k=8.5, verbose=True):
    """Report the fastest-growth eigenvalue at increasing Nx and Nt."""
    rows = []
    for Nx in (61, 91, 121, 161):
        pp = p.copy(Nx=Nx)
        _, g, c, _, _ = growth_and_mode(pp, k)
        rows.append(("Nx", Nx, g, c))
        if verbose:
            print(f"  Nx={Nx:4d}  growth={g:+.6f}  migration={c:+.6f}")
    for Nt in (8, 12, 16, 24):
        pp = p.copy(Nt=Nt)
        _, g, c, _, _ = growth_and_mode(pp, k)
        rows.append(("Nt", Nt, g, c))
        if verbose:
            print(f"  Nt={Nt:4d}  growth={g:+.6f}  migration={c:+.6f}")
    return rows


if __name__ == "__main__":
    p = Params()
    print("Convergence check (Dutch shelf, storm-dominated, k=8.5):")
    convergence_check(p, k=8.5)
    res = preferred_mode(p)
    print(f"\nPreferred mode: k*={res['k']:.2f}  "
          f"lambda={wavelength_km(res['k'], p):.2f} km  "
          f"growth={res['growth']:.4f}  migration={res['migration']:.3f}")
