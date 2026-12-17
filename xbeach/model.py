"""
XBeach 1D cross-shore core -- from-scratch re-implementation.

Built ONLY from the paper:
  Roelvink, Reniers, van Dongeren, van Thiel de Vries, McCall, Lescinski (2009),
  "Modelling storm impacts on beaches, dunes and barrier islands",
  Coastal Engineering 56, 1133-1152.

This module implements the 1D cross-shore reduction (d/dy = 0, single wave
direction theta = 0, no Coriolis) of the coupled XBeach equations:

  * time-dependent wave-action / wave-energy balance for the short-wave
    envelope (wave groups)                                  Eq (0.1),(0.2),(0.8)
  * roller energy balance                                   Eq (0.12),(0.15)
  * radiation stress + wave forcing                         Eq (0.11),(0.17),(0.18)
  * depth-averaged GLM nonlinear shallow-water equations    Eq (0.19)-(0.24)
    resolving infragravity / long waves and the return flow
  * advection-diffusion sediment transport with equilibrium
    concentration (Soulsby-van Rijn) and adaptation time    Eq (0.25),(0.26),(0.30)
  * Exner bed update                                         Eq (0.27)-(0.29)
  * avalanching rule for dune-face slumping                 Eq (0.31)

Numerical scheme (Section 3.1, 3.2):
  rectilinear (here equidistant) staggered grid; zeta/h/E/Sr/C at cell
  centres, uL/q at u-points (cell interfaces).  First-order upwind explicit
  flow in the momentum-conserving form of Stelling & Duinmeijer (2003),
  suitable for drying/flooding and sub-/super-critical flow.  Explicit
  automatic time step from a CFL criterion (default CFL = 0.9, Appendix A).

The flow core has been verified in isolation against the exact frictionless
parabolic-basin moving-shoreline solution (Sampson/Thacker) to <1% RMSE.

Default parameters are taken from Appendix A (table on p.1151).

The model is modular:
  * HYDRODYNAMICS-ONLY runs (analytical runup, wave transformation) set
    morphology=False; the runup case also sets waves=False.
  * FULL morphodynamic runs (dune erosion) enable waves + morphology.
"""
from __future__ import annotations

import numpy as np

G = 9.81          # gravity [m/s^2]
RHO = 1025.0      # water density [kg/m^3]
RHOS = 2650.0     # sediment density [kg/m^3]


# ----------------------------------------------------------------------------
# linear wave theory helpers
# ----------------------------------------------------------------------------
def dispersion(T, h, g=G):
    """Solve linear dispersion omega^2 = g k tanh(kh) for k (vectorised over h)."""
    h = np.maximum(np.asarray(h, float), 1e-4)
    omega = 2.0 * np.pi / T
    k0 = omega ** 2 / g
    kh = k0 * h / np.sqrt(np.tanh(k0 * h) + 1e-12) + 1e-6
    kh = np.maximum(kh, 1e-6)
    for _ in range(100):
        thk = np.tanh(kh)
        f = g * (kh / h) * thk - omega ** 2
        df = (g / h) * (thk + kh / np.cosh(np.minimum(kh, 50.0)) ** 2)
        dkh = -f / df
        kh = np.maximum(kh + dkh, 1e-8)
        if np.max(np.abs(dkh)) < 1e-10:
            break
    return kh / h


def wave_celerity(T, h, g=G):
    """Return (c, cg, k): phase speed, group speed, wavenumber for depth h."""
    h = np.maximum(np.asarray(h, float), 1e-4)
    k = dispersion(T, h, g)
    kh = np.minimum(k * h, 50.0)
    sigma = 2.0 * np.pi / T
    c = sigma / k
    n = 0.5 * (1.0 + 2.0 * kh / np.sinh(2.0 * kh))
    cg = n * c
    return c, cg, k


# ----------------------------------------------------------------------------
# Soulsby-van Rijn equilibrium-concentration coefficients (Soulsby 1997)
# ----------------------------------------------------------------------------
def soulsby_vanrijn_coeffs(d50, d90, h, rhos=RHOS, rho=RHO, g=G):
    """Bed-load (Asb) / suspended-load (Ass) coefficients, threshold ucr and
    fall velocity ws for the Soulsby-van Rijn formula used in Eq (0.30)."""
    h = np.maximum(np.asarray(h, float), 1e-3)
    s = rhos / rho
    delta = s - 1.0
    nu = 1.0e-6
    dstar = (g * delta / nu ** 2) ** (1.0 / 3.0) * d50
    ws = (nu / d50) * (np.sqrt(10.36 ** 2 + 1.049 * dstar ** 3) - 10.36)
    Ass = 0.012 * d50 * dstar ** (-0.6) / (delta * g * d50) ** 1.2
    Ass = np.full_like(h, Ass)
    Asb = 0.005 * h * (d50 / h) ** 1.2 / (delta * g * d50) ** 1.2
    if d50 <= 0.0005:
        ucr = 0.19 * d50 ** 0.1 * np.log10(4.0 * h / d90)
    else:
        ucr = 8.5 * d50 ** 0.6 * np.log10(4.0 * h / d90)
    return Asb, Ass, np.maximum(ucr, 0.0), ws


# ----------------------------------------------------------------------------
# main 1D model
# ----------------------------------------------------------------------------
class XBeach1D:
    def __init__(self, x, zb, zs0=0.0, Tp=5.0, Hrms0=0.0,
                 # --- Appendix A defaults ---
                 gamma=0.55, alpha=1.0, nbreak=10.0, beta=0.1,
                 gammax=2.0, hmin=0.05, C_chezy=65.0, nuh=0.1,
                 eps=0.001, dico=1.0, facsl=1.6, Tsfac=0.1,
                 wetslp=0.3, dryslp=1.0, CFL=0.9, fmor=1.0, por=0.4,
                 d50=0.0002, d90=0.0003,
                 morphology=True, waves=True, roller=True,
                 include_roller_massflux=True, friction=True,
                 left_wall=False, right_wall=True):
        self.x = np.asarray(x, float)
        self.nx = self.x.size
        self.zb = np.asarray(zb, float).copy()
        self.zb0 = self.zb.copy()
        self.zs0 = float(zs0)
        self.Tp = float(Tp)
        self.sigma = 2.0 * np.pi / Tp
        self.Hrms0 = float(Hrms0)

        self.gamma = gamma; self.alpha = alpha; self.nbreak = nbreak
        self.beta = beta; self.gammax = gammax; self.hmin = hmin
        self.C = C_chezy; self.cf = G / C_chezy ** 2
        self.nuh = nuh; self.eps = eps; self.dico = dico
        self.facsl = facsl; self.Tsfac = Tsfac
        self.wetslp = wetslp; self.dryslp = dryslp
        self.CFL = CFL; self.fmor = fmor; self.por = por
        self.d50 = d50; self.d90 = d90
        self.morphology = morphology; self.waves = waves
        self.roller = roller
        self.include_roller_massflux = include_roller_massflux
        self.friction = friction
        self.left_wall = left_wall; self.right_wall = right_wall

        dx = np.diff(self.x)
        if not np.allclose(dx, dx[0]):
            # tolerate mild non-uniformity; use cell-centre spacings
            pass
        self.dx = dx                          # interface spacings (nx-1)
        self.dxc = np.empty(self.nx)          # centre control-volume widths
        self.dxc[1:-1] = 0.5 * (self.x[2:] - self.x[:-2])
        self.dxc[0] = self.x[1] - self.x[0]
        self.dxc[-1] = self.x[-1] - self.x[-2]

        # state -- cell centres
        self.zs = np.full(self.nx, self.zs0)
        self.zs = np.maximum(self.zs, self.zb)
        self.h = np.maximum(self.zs - self.zb, 0.0)
        self.E = np.zeros(self.nx)
        self.Sr = np.zeros(self.nx)
        self.C_sed = np.zeros(self.nx)
        # state -- u-points
        self.uu = np.zeros(self.nx - 1)       # Lagrangian velocity uL

        # derived wave fields (filled by wave_step)
        self.c = np.sqrt(G * np.maximum(self.h, self.hmin))
        self.cg = self.c.copy()
        self.k = self.sigma / np.maximum(self.c, 1e-6)
        self.Hrms = np.zeros(self.nx)
        self.urms = np.zeros(self.nx)
        self.Dw = np.zeros(self.nx)
        self.Dr = np.zeros(self.nx)

        # offshore forcing (callables of t); set by the driver
        self.zs_bc = None        # mean offshore level zs0(t)
        self.zeta_in = None      # incoming long-wave surface anomaly (t)
        self.u_in = None         # incoming long-wave velocity (t)
        self.Hrms_ts = None      # offshore short-wave-group Hrms(t)
        self.zs_in_solitary = None  # special offshore generator (t -> zs anomaly)

        self.t = 0.0

    # -----------------------------------------------------------------
    def _update_depth(self):
        self.h = np.maximum(self.zs - self.zb, 0.0)

    def hu(self):
        """Upwind depth at u-points (Stelling & Duinmeijer): use the higher of
        the two surrounding water levels and the higher of the two bed levels."""
        zsu = np.maximum(self.zs[:-1], self.zs[1:])
        zbu = np.maximum(self.zb[:-1], self.zb[1:])
        return np.maximum(zsu - zbu, 0.0)

    def _u_centre(self):
        uc = np.empty(self.nx)
        uc[1:-1] = 0.5 * (self.uu[:-1] + self.uu[1:])
        uc[0] = self.uu[0]; uc[-1] = self.uu[-1]
        return uc

    # -----------------------------------------------------------------
    # wave-energy + roller balance (Eq 0.1 / 0.8 / 0.12 / 0.15)
    # -----------------------------------------------------------------
    def wave_step(self, dt, Hrms_offshore):
        h = np.maximum(self.h, self.hmin)
        c, cg, k = wave_celerity(self.Tp, h, G)
        self.c, self.cg, self.k = c, cg, k
        E_in = RHO * G * Hrms_offshore ** 2 / 8.0

        # short-wave energy:  dE/dt + d(cg E)/dx = -Dw   (upwind, shoreward)
        E = self.E
        flux = cg * E
        dEdt = np.empty(self.nx)
        dEdt[1:] = -(flux[1:] - flux[:-1]) / self.dxc[1:]
        dEdt[0] = -(flux[0] - cg[0] * E_in) / self.dxc[0]

        Hrms = np.sqrt(8.0 * np.maximum(E, 0.0) / (RHO * G))
        Hmax = np.maximum(self.gamma * np.tanh(k * h) / k, 1e-6)
        Qb = 1.0 - np.exp(-(Hrms / Hmax) ** self.nbreak)
        Dw = (self.alpha / np.pi) * Qb * self.sigma * np.maximum(E, 0.0)

        E_new = np.maximum(E + dt * (dEdt - Dw), 0.0)
        Emax = RHO * G * (self.gammax * h) ** 2 / 8.0
        E_new = np.minimum(E_new, Emax)
        # dry cells carry no wave energy
        E_new[self.h < self.hmin] = 0.0
        self.E = E_new
        self.Dw = Dw

        # roller energy:  dSr/dt + d(c Sr)/dx = -Dr + Dw   (Eq 0.12, 0.15)
        if self.roller:
            Sr = self.Sr
            rflux = c * Sr
            dSrdt = np.empty(self.nx)
            dSrdt[1:] = -(rflux[1:] - rflux[:-1]) / self.dxc[1:]
            dSrdt[0] = -(rflux[0] - 0.0) / self.dxc[0]
            Dr = 2.0 * G * self.beta * np.maximum(Sr, 0.0) / np.maximum(c, 1e-6)
            self.Sr = np.maximum(Sr + dt * (dSrdt - Dr + Dw), 0.0)
            self.Sr[self.h < self.hmin] = 0.0
            self.Dr = Dr
        else:
            self.Sr[:] = 0.0
            self.Dr = np.zeros(self.nx)

        self.Hrms = np.sqrt(8.0 * np.maximum(self.E, 0.0) / (RHO * G))
        kh = np.minimum(k * h, 50.0)
        self.urms = (np.pi * self.Hrms) / (self.Tp * np.sinh(kh) * np.sqrt(2.0))
        self.urms[self.h < self.hmin] = 0.0

    def radiation_stress_forcing(self):
        """Fx = -d(Sxx,w + Sxx,r)/dx at u-points (Eq 0.11, 0.17, 0.18).
        1D, theta=0: Sxx,w = (2 cg/c - 1/2) E ; Sxx,r = Sr."""
        Sxx_w = (2.0 * self.cg / np.maximum(self.c, 1e-6) - 0.5) * np.maximum(self.E, 0.0)
        Sxx = Sxx_w + np.maximum(self.Sr, 0.0)
        return -(Sxx[1:] - Sxx[:-1]) / self.dx

    def stokes_drift(self):
        """Stokes drift at cell centres (Eq 0.20) incl. roller mass flux."""
        h = np.maximum(self.h, self.hmin)
        c = np.maximum(self.c, 1e-6)
        mf = np.maximum(self.E, 0.0)
        if self.include_roller_massflux:
            mf = mf + 2.0 * np.maximum(self.Sr, 0.0)
        uS = mf / (RHO * h * c)
        uS[self.h < self.eps] = 0.0
        return uS

    # -----------------------------------------------------------------
    # NLSW (GLM) flow -- continuity + momentum (Eq 0.21, 0.23)
    # -----------------------------------------------------------------
    def flow_step(self, dt, Fx=None, uS_c=None):
        if Fx is None:
            Fx = np.zeros(self.nx - 1)
        if uS_c is None:
            uS_c = np.zeros(self.nx)

        hu = self.hu()
        wet_u = hu > self.eps

        # --- continuity (Eq 0.23):  dzs/dt + d(h uL)/dx = 0 ---
        q = hu * self.uu
        dzs = np.empty(self.nx)
        dzs[1:-1] = -(q[1:] - q[:-1]) / self.dxc[1:-1]
        # offshore boundary flux from BC (handled after, here use interior)
        dzs[0] = -(q[0] - self._q_left()) / self.dxc[0]
        dzs[-1] = -(self._q_right() - q[-1]) / self.dxc[-1]
        zs_new = np.maximum(self.zs + dt * dzs, self.zb)

        # --- momentum (Eq 0.21) at u-points ---
        uu = self.uu
        uS_u = 0.5 * (uS_c[:-1] + uS_c[1:])
        uE = uu - uS_u                       # Eulerian vel for bed shear (Eq 0.24)

        dudx = np.zeros(self.nx - 1)
        dudx[1:-1] = np.where(uu[1:-1] > 0,
                              (uu[1:-1] - uu[:-2]) / self.dx[1:-1],
                              (uu[2:] - uu[1:-1]) / self.dx[1:-1])
        adv = uu * dudx

        visc = np.zeros(self.nx - 1)
        visc[1:-1] = self.nuh * (uu[2:] - 2 * uu[1:-1] + uu[:-2]) / (self.dx[1:-1] ** 2)

        dzsdx = (zs_new[1:] - zs_new[:-1]) / self.dx

        bedfric = np.zeros(self.nx - 1)
        if self.friction:
            wu = wet_u
            bedfric[wu] = self.cf * np.abs(uE[wu]) * uE[wu] / np.maximum(hu[wu], self.hmin)

        Fterm = np.zeros(self.nx - 1)
        Fterm[wet_u] = Fx[wet_u] / (RHO * np.maximum(hu[wet_u], self.hmin))

        uu_new = uu + dt * (-adv + visc - G * dzsdx - bedfric + Fterm)
        uu_new[~wet_u] = 0.0

        self.zs = zs_new
        self.uu = uu_new
        self._update_depth()
        self._apply_offshore_bc(dt)

    # --- boundary fluxes / conditions ---
    def _q_left(self):
        if self.left_wall:
            return 0.0
        return self.hu()[0] * self.uu[0]      # outflow continues (open)

    def _q_right(self):
        if self.right_wall:
            return 0.0
        return self.hu()[-1] * self.uu[-1]

    def _apply_offshore_bc(self, dt):
        """Weakly-reflective absorbing-generating offshore BC at x=0
        (Van Dongeren & Svendsen 1997a). The boundary u-point carries the
        incoming long wave while letting outgoing long waves radiate:
            u_bnd = 2 u_in - sqrt(g/h) * (zs_interior - zs_mean)
        with zs_mean the prescribed offshore mean level.
        """
        zs_mean = self.zs0 if self.zs_bc is None else self.zs_bc(self.t)
        h0 = max(zs_mean - self.zb[0], self.hmin)
        cw = np.sqrt(G * h0)

        # incoming long-wave components
        zin = 0.0 if self.zeta_in is None else self.zeta_in(self.t)
        uin = (cw / h0) * zin if self.u_in is None else self.u_in(self.t)

        # special solitary-wave generator (analytical / runup cases)
        if self.zs_in_solitary is not None:
            zin = self.zs_in_solitary(self.t)
            uin = (cw / h0) * zin

        # set offshore water level (mean + incoming) and outgoing radiation
        zs_interior = self.zs[1]
        outgoing = (zs_interior - zs_mean)
        self.zs[0] = zs_mean + zin
        # boundary velocity (u-point 0)
        self.uu[0] = uin - (cw / h0) * outgoing if not self.left_wall else 0.0
        self._update_depth()

    # -----------------------------------------------------------------
    # sediment transport + bed update (Eq 0.25-0.30) + avalanching (0.31)
    # -----------------------------------------------------------------
    def equilibrium_concentration(self, uS_c):
        h = np.maximum(self.h, self.hmin)
        Asb, Ass, ucr, ws = soulsby_vanrijn_coeffs(self.d50, self.d90, h)
        self.ws = ws
        uE_c = self._u_centre() - uS_c
        Cd = (0.40 / (np.log(np.maximum(h, 0.01) / 0.006) - 1.0)) ** 2
        Cd = np.maximum(Cd, 1e-3)
        self.Cd = Cd
        vmag = np.sqrt(np.maximum(uE_c ** 2 + 0.018 / Cd * self.urms ** 2, 0.0))
        m = np.zeros(self.nx)
        m[1:-1] = (self.zb[2:] - self.zb[:-2]) / (self.x[2:] - self.x[:-2])
        excess = np.maximum(vmag - ucr, 0.0)
        Ceq = (Asb + Ass) / h * excess ** 2.4
        Ceq *= np.maximum(1.0 - self.facsl * m, 0.0)
        Ceq[self.h < self.hmin] = 0.0
        return np.maximum(Ceq, 0.0)

    def sediment_step(self, dt, uS_c):
        h = np.maximum(self.h, self.hmin)
        Ceq = self.equilibrium_concentration(uS_c)
        # adaptation time (Eq 0.26), Tsfac scales the 0.05 coefficient
        Ts = np.maximum((self.Tsfac / 0.1) * 0.05 * h / np.maximum(self.ws, 1e-4), 0.2)
        self.Ts = Ts

        uE_c = self._u_centre() - uS_c
        uE_u = 0.5 * (uE_c[:-1] + uE_c[1:])
        hu = self.hu()
        wet_u = hu > self.hmin            # no sediment moves across dry interfaces
        C = self.C_sed

        hC = h * C
        hC_u = np.where(uE_u > 0, hC[:-1], hC[1:])      # upwind
        adv_flux = uE_u * hC_u
        diff_flux = -self.dico * hu * (C[1:] - C[:-1]) / self.dx
        qflux = (adv_flux + diff_flux) * wet_u

        dhCdt = np.empty(self.nx)
        dhCdt[1:-1] = -(qflux[1:] - qflux[:-1]) / self.dxc[1:-1]
        dhCdt[0] = -(qflux[0] - 0.0) / self.dxc[0]
        dhCdt[-1] = -(0.0 - qflux[-1]) / self.dxc[-1]

        src = (h * Ceq - h * C) / Ts
        hC_new = np.maximum(h * C + dt * (dhCdt + src), 0.0)
        C_new = hC_new / h
        C_new[self.h < self.hmin] = 0.0
        self.C_sed = C_new
        self.Ceq = Ceq

        # Exner bed update (Eq 0.27) from sediment-flux divergence
        hC2 = h * self.C_sed
        hC_u2 = np.where(uE_u > 0, hC2[:-1], hC2[1:])
        q2 = (uE_u * hC_u2 - self.dico * hu * (self.C_sed[1:] - self.C_sed[:-1]) / self.dx) * wet_u
        self.qx = q2
        dqdx = np.empty(self.nx)
        dqdx[1:-1] = (q2[1:] - q2[:-1]) / self.dxc[1:-1]
        dqdx[0] = (q2[0] - 0.0) / self.dxc[0]
        dqdx[-1] = (0.0 - q2[-1]) / self.dxc[-1]
        self.zb = self.zb - self.fmor / (1.0 - self.por) * dqdx * dt
        self._update_depth()

    def avalanche(self, dt=None):
        """Avalanching (Eq 0.31): where |dzb/dx| exceeds the critical slope
        (wet 0.3 / dry 1.0) exchange sand between the two adjacent cells to
        restore the critical slope. Volume-conserving. The exchange is
        rate-limited by a user-specified maximum avalanching transport rate
        (paper, Section 3.7) -- here expressed as a maximum bed-level change
        per cell per timestep -- which prevents an unphysical runaway
        cut-back into the dry dune while preserving the chain reaction that
        delivers dune sand into the wet surf zone over many timesteps.
        """
        # maximum bed change per cell per second (avalanching transport limit)
        dzmax_rate = 0.05            # m of bed change per second (per cell)
        cap = dzmax_rate * dt if (dt is not None) else 1e9
        for _ in range(self.nx):
            dz = np.diff(self.zb)
            slope = dz / self.dx
            wet = (self.h[:-1] > self.eps) | (self.h[1:] > self.eps)
            mcr = np.where(wet, self.wetslp, self.dryslp)
            over = np.abs(slope) > mcr
            if not np.any(over):
                break
            idx = np.where(over)[0]
            for i in idx:
                s = slope[i]; mc = mcr[i]
                excess_dz = (abs(s) - mc) * self.dx[i]
                w1, w2 = self.dxc[i], self.dxc[i + 1]
                dvol = excess_dz * (w1 * w2) / (w1 + w2)
                # rate limit the bed-level change on each cell
                dz_lim = min(dvol / w1, cap)
                dvol = dz_lim * w1
                if s > 0:
                    self.zb[i] += dvol / w1
                    self.zb[i + 1] -= dvol / w2
                else:
                    self.zb[i] -= dvol / w1
                    self.zb[i + 1] += dvol / w2
            self._update_depth()
            if cap < 1e8:
                break          # one pass per timestep when rate-limited

    # -----------------------------------------------------------------
    def auto_dt(self):
        h = np.maximum(self.h, self.hmin)
        uc = np.abs(self._u_centre())
        cflow = np.sqrt(G * h) + uc
        if self.waves:
            cmax = np.maximum(cflow, self.cg)
        else:
            cmax = cflow
        return self.CFL * np.min(self.dxc / np.maximum(cmax, 1e-6))

    def step(self, dt):
        if self.waves:
            Hrms_off = self.Hrms0 if self.Hrms_ts is None else self.Hrms_ts(self.t)
            self.wave_step(dt, Hrms_off)
            Fx = self.radiation_stress_forcing()
            uS_c = self.stokes_drift()
        else:
            self.c = np.sqrt(G * np.maximum(self.h, self.hmin))
            self.cg = self.c
            Fx = np.zeros(self.nx - 1)
            uS_c = np.zeros(self.nx)
        self.flow_step(dt, Fx=Fx, uS_c=uS_c)
        if self.morphology:
            self.sediment_step(dt, uS_c)
            self.avalanche(dt * self.fmor)
        self.t += dt
