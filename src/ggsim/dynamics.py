"""Attitude dynamics with prescribed shape change (Rev C eq. 8-10) and the shape-coordinate
generalized force (Rev C eq. 16).

State y = [q_IB (4, scalar first), omega_B/I in B (3)].
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

from . import frames as F
from . import environment as env
from .control import MagnetorquerPD
from .massprops import MassModel, SlideModel
from .orbit import make_orbit
from .aeropanel import PanelAero
from .pantograph import FixedProfile, QuinticProfile
from .torques import gg_potential_dalpha, gravity_gradient, srp_box_forces


@dataclass
class ShapeState:
    a: float
    ad: float
    add: float
    I: np.ndarray
    Idot: np.ndarray
    h: np.ndarray
    hdot: np.ndarray
    dI: np.ndarray = field(default_factory=lambda: np.zeros((3, 3)))
    A: np.ndarray = field(default_factory=lambda: np.zeros(3))
    dA: np.ndarray = field(default_factory=lambda: np.zeros(3))
    Mss: float = 0.0
    dMss: float = 0.0


class Model:
    def __init__(self, cfg: dict):
        self.cfg = cfg
        o = cfg["orbit"]
        # run length (for propagated orbits and time tables): coast + deployment + evaluation orbits
        a_m = 6378.137e3 + float(o["alt_km"]) * 1e3
        P_est = 2 * np.pi * np.sqrt(a_m**3 / 3.986004418e14)
        d0 = cfg["deploy"]
        self.t_end_est = float(cfg["run"]["orbits"]) * P_est * 1.01 + (float(d0["t_start_s"]) + float(d0["duration_s"]) if d0["enabled"] else 0.0) + 120.0
        self.orbit = make_orbit(o, self.t_end_est)
        self.mm = SlideModel(cfg) if cfg["geometry"]["type"] == "slide" else MassModel(cfg)
        tq = cfg["torques"]
        self.gg_on = bool(tq["gravity_gradient"])
        self.aero_on = bool(tq["aero"])
        self.mag_on = bool(tq["magnetic"])
        self.srp_on = bool(tq["srp"])
        e = cfg["environment"]
        self.env = e
        self.rho = env.density(o["alt_km"], e["density_case"]) if tq["aero"] else None
        self._rho_tab = None
        if tq["aero"] and e.get("density_model", "table") == "msis":
            # NRLMSIS 2.1 along the actual orbit (day/night, latitude, altitude), tabulated once per run
            f107, f107a, ap = env.space_weather(e)
            self._rho_dt = float(e.get("density_table_step_s", 60.0))
            tg = np.arange(0.0, self.t_end_est + 2 * self._rho_dt, self._rho_dt)
            self._rho_tab, _ = env.msis_density_table(self.orbit, tg, e.get("field_epoch", "2027-01-01"), f107, f107a, ap)
            self._lnrho_tab = np.log(self._rho_tab)
            self.rho = float(np.mean(self._rho_tab))
        self.panel = None
        if tq["aero"] and e.get("aero_model", "box") == "panel":
            self.panel = PanelAero(self.mm.drag_boxes(self.mm.a_final), sigma=float(e.get("aero_accommodation", 0.85)),
                                   wall_T=float(e.get("wall_temp_K", 300.0)), cd_fallback=float(e["cd"]))
        self.field = None
        if tq["magnetic"] or cfg["control"]["type"] == "magnetorquer_pd" or (cfg.get("rods", {}) or {}).get("enabled"):
            # The orbit is circular and fixed, so the inertial field along it depends on time only:
            # tabulate it every 10 s over the run and interpolate linearly (relative error ~1e-5).
            fld = env.make_field(e, self.orbit.r)
            self._Bfun = fld
            self._Bdt = float(e.get("field_table_step_s", 10.0))
            if self._Bdt > 0:
                T = self.t_end_est + 60.0
                tg = np.arange(0.0, T + self._Bdt, self._Bdt)
                self._Btab = np.array([fld(self.orbit.state(ti)[0], ti) for ti in tg])
                self.field = self._field_tab
            else:
                self.field = fld
        self.m_res = np.array(e["residual_dipole_Am2"], float)
        dist = e.get("residual_dipole_dist")
        if dist:
            # residual dipole drawn per run: log-uniform magnitude, uniformly random direction (seed = run.seed)
            rng = np.random.default_rng(int(cfg["run"].get("seed", 0)) + 7919)
            mag = np.exp(rng.uniform(np.log(float(dist["min_Am2"])), np.log(float(dist["max_Am2"]))))
            v = rng.normal(size=3); self.m_res = mag * v / np.linalg.norm(v)
        # hysteresis damping rods (Flatley-Henretty 1995 model), one state (rod flux density B) per rod
        rc = cfg.get("rods", {}) or {}
        self.rods = None
        if rc.get("enabled"):
            ax = np.array([np.asarray(r["axis"], float) / np.linalg.norm(r["axis"]) for r in rc["rods"]])
            vol = np.array([np.pi * (float(r["d_m"]) / 2) ** 2 * float(r["L_m"]) for r in rc["rods"]])
            Hc, Br, Bs = float(rc["Hc_Apm"]), float(rc["Br_T"]), float(rc["Bs_T"])
            self.rods = {"axis": ax, "vol": vol, "Hc": Hc, "Bs": Bs, "k": np.tan(np.pi * Br / (2 * Bs)) / Hc}
        th = cfg.get("thermal", {}) or {}
        self.thermal = th if th.get("enabled") else None
        c = cfg["control"]
        self.ctrl = MagnetorquerPD(c, self.mm.props(self.mm.a_final).I, self.orbit.n) if c["type"] == "magnetorquer_pd" else None
        self.ctrl_t_on = float(c["t_on_s"])
        self.visc = float(c.get("damping_Nms", 0.0)) if c["type"] == "viscous" else None
        self._epoch = str(e.get("field_epoch", "2027-01-01"))
        self.flex = None
        if cfg.get("flex", {}).get("enabled"):
            from .flex import PantographFE
            fc = cfg["flex"]
            fe = PantographFE(cfg, self.mm)
            H = fe.hybrid(n_modes=fc["n_modes"], f_max=fc["f_max_hz"])
            H["fe"] = fe
            H["m"] = len(H["f_hz"])
            H["Omega2"] = H["Omega"] ** 2
            H["C2"] = 2.0 * H["zeta"] * H["Omega"]
            H["dynamic"] = fc["mode"] == "dynamic"
            self.flex = H
        d = cfg["deploy"]
        if d["enabled"]:
            self.t_dep0 = float(d["t_start_s"])
            self.t_dep1 = self.t_dep0 + float(d["duration_s"])
            self.profile = QuinticProfile(self.mm.a_stow, self.mm.a_final, self.t_dep0, float(d["duration_s"]))
        else:
            self.t_dep0 = self.t_dep1 = None
            self.profile = FixedProfile(self.mm.a_final)

    def _field_tab(self, r_I, t):
        """Field along the orbit from the 10 s table, 4-point cubic (Lagrange) interpolation: error ~1e-10
        relative. Linear interpolation (before v0.6.1) erred ~1e-5, enough to move a spinning case by 3 deg
        over 3 orbits against the exact field (verification G10)."""
        u = t / self._Bdt
        i = int(u)
        if i < 1 or i >= len(self._Btab) - 2:
            return self._Bfun(r_I, t)
        f = u - i
        w0 = -f * (f - 1) * (f - 2) / 6; w1 = (f + 1) * (f - 1) * (f - 2) / 2
        w2 = -(f + 1) * f * (f - 2) / 2; w3 = (f + 1) * f * (f - 1) / 6
        T = self._Btab
        return w0 * T[i - 1] + w1 * T[i] + w2 * T[i + 1] + w3 * T[i + 2]

    # ---- shape ----
    def shape(self, t: float) -> ShapeState:
        a, ad, add = self.profile(t)
        P = self.mm.props(a)
        if ad == 0.0 and add == 0.0:
            z3 = np.zeros(3)
            return ShapeState(a, 0.0, 0.0, P.I, np.zeros((3, 3)), z3, z3, A=P.A, Mss=P.Mss)
        dI, dA, dM = self.mm.derivs(a)
        return ShapeState(a, ad, add, P.I, dI * ad, P.A * ad, dA * ad * ad + P.A * add,
                          dI=dI, A=P.A, dA=dA, Mss=P.Mss, dMss=dM)

    # ---- dynamics ----
    def torque_parts(self, t, C_IB, w, s):
        """External torques by source (B frame) and the commanded magnetorquer dipole."""
        r_I, v_I = self.orbit.state(t)
        out = {}
        if self.gg_on:
            out["gg"] = gravity_gradient(C_IB.T @ r_I, s.I)
        if self.aero_on:
            cm = self.mm.props(s.a).cm
            Ta = np.zeros(3)
            for c, Fb in self.aero_forces(r_I, v_I, C_IB, s.a, t):
                Ta += F.cross3(c - cm, Fb)
            out["aero"] = Ta
        if self.srp_on:
            s_I = env.sun_I(t, self._epoch, self.env.get("sun_lambda_deg"))
            if not (self.env.get("srp_eclipse", True) and env.in_shadow(r_I, s_I)):
                cm = self.mm.props(s.a).cm
                Ts = np.zeros(3)
                for c, Fb in self.srp_forces(C_IB.T @ s_I, s.a):
                    Ts += F.cross3(c - cm, Fb)
                out["srp"] = Ts
            else:
                out["srp"] = np.zeros(3)
        if self.visc is not None and t >= self.ctrl_t_on:
            C_BL = C_IB.T @ F.lvlh_dcm(r_I, v_I)
            out["damper"] = -self.visc * (w - C_BL @ np.array([0.0, -self.orbit.n, 0.0]))
        m_cmd = np.zeros(3)
        if self.rods is not None and getattr(self, "_rodB", None) is not None:
            B_B = C_IB.T @ self.field(r_I, t)
            m_rod = (self._rodB * self.rods["vol"] / (4e-7 * np.pi)) @ self.rods["axis"]
            out["hysteresis_rods"] = F.cross3(m_rod, B_B)
        if self.mag_on or self.ctrl is not None:
            B_B = C_IB.T @ self.field(r_I, t)
            if self.mag_on:
                out["residual_dipole"] = F.cross3(self.m_res, B_B)
            if self.ctrl is not None and t >= self.ctrl_t_on:
                C_BL = C_IB.T @ F.lvlh_dcm(r_I, v_I)
                m_cmd = self.ctrl.dipole(C_BL, w, B_B)
                out["magnetorquer"] = F.cross3(m_cmd, B_B)
        return out, m_cmd

    def rho_at(self, t):
        """Density along the orbit from the NRLMSIS table: 4-point cubic interpolation of log(rho) (density is
        close to exponential in time between nodes). Linear interpolation of rho (before v0.6.1) erred 0.28%
        at mid-interval against direct NRLMSIS (verification G8)."""
        if self._rho_tab is None or t is None:
            return self.rho
        u = t / self._rho_dt; i = int(u)
        n = len(self._rho_tab)
        if i < 1 or i >= n - 2:
            i = min(max(i, 0), n - 2); f = min(max(u - i, 0.0), 1.0)
            return float(self._rho_tab[i] * (1 - f) + self._rho_tab[i + 1] * f)
        f = u - i
        w0 = -f * (f - 1) * (f - 2) / 6; w1 = (f + 1) * (f - 1) * (f - 2) / 2
        w2 = -(f + 1) * f * (f - 2) / 2; w3 = (f + 1) * f * (f - 1) / 6
        L = self._lnrho_tab
        return float(np.exp(w0 * L[i - 1] + w1 * L[i] + w2 * L[i + 1] + w3 * L[i + 2]))

    def aero_forces(self, r_I, v_I, C_IB, a, t=None):
        """Drag force (B frame) on each exposed box, as (box center, force) in drag_boxes order."""
        vw = C_IB.T @ env.wind_I(r_I, v_I, self.env["corotation"])
        vn = np.linalg.norm(vw); vh = vw / vn
        rho = self.rho_at(t)
        if self.panel is not None and abs(a - self.mm.a_final) < 1e-9:
            # panel model (Schaaf-Chambre hyperthermal, self-shadowing) tabulated by flow direction
            return self.panel.forces(vh, 0.5 * rho * vn * vn)
        q = 0.5 * rho * vn * vn * self.env["cd"]
        out = []
        for c, d in self.mm.drag_boxes(a):
            area = abs(vh[0]) * d[1] * d[2] + abs(vh[1]) * d[0] * d[2] + abs(vh[2]) * d[0] * d[1]
            out.append((c, -q * area * vh))
        return out

    def srp_forces(self, s_B, a):
        """Solar radiation pressure force (B frame) on each lit face of the exposed boxes."""
        boxes = self.mm.drag_boxes(a)
        surf = self.env.get("srp_surfaces")
        if not surf:
            return srp_box_forces(boxes, s_B, env.P_SUN, float(self.env["srp_specular"]), float(self.env["srp_diffuse"]))
        out = []
        for name, box in zip(("bus", "tip", "boom"), boxes):     # drag_boxes order: bus, tip, boom
            sp, df = surf.get(name, [self.env["srp_specular"], self.env["srp_diffuse"]])
            out += srp_box_forces([box], s_B, env.P_SUN, float(sp), float(df))
        return out

    def modal_force(self, t, C_IB, eta):
        """Generalized forces on the boom modes from the tidal (gravity-gradient) field and drag."""
        H = self.flex
        r_I, v_I = self.orbit.state(t)
        Q = np.zeros(H["m"])
        if self.gg_on:
            r_B = C_IB.T @ r_I
            r = np.linalg.norm(r_B); rh = r_B / r
            A = -(3.986004418e14 / r**3) * (np.eye(3) - 3.0 * np.outer(rh, rh))
            Q += np.einsum("ab,abk->k", A, H["C_gg"]) + np.einsum("ab,abkl->kl", A, H["D_gg"]) @ eta
        if self.aero_on:
            fb = self.aero_forces(r_I, v_I, C_IB, self.mm.a_final, t)
            if self.panel is not None:
                fb = PanelAero.as_boxes(fb, len(self.mm.drag_boxes(self.mm.a_final)))
            Q += H["Phi_hub"].T @ fb[0][1] + H["Phi_top"][:3].T @ fb[1][1]
            if len(fb) > 2:
                Q += self._pg_modal(fb[2][1])
        return Q

    def _pg_modal(self, F_strip):
        """Strip drag spread evenly over the pantograph link nodes."""
        return self.flex["Phi_pg"].T @ F_strip

    def ext_torque(self, t, C_IB, I, w=None, s=None):
        if s is None:
            s = self.shape(t)
        parts, _ = self.torque_parts(t, C_IB, np.zeros(3) if w is None else w, s)
        return sum(parts.values()) if parts else np.zeros(3)

    @property
    def n_core(self):
        return 7 + (2 * self.flex["m"] if self.flex is not None and self.flex["dynamic"] else 0)

    @property
    def n_rods(self):
        return 0 if self.rods is None else len(self.rods["vol"])

    def rhs(self, t, y):
        nc = self.n_core
        nr = self.n_rods
        has_extra = len(y) > nc
        has_rods = self.rods is not None and has_extra
        self._rodB = np.asarray(y[nc:nc + nr], float) if has_rods else None
        self._heat = float(y[nc + nr]) if (self.thermal is not None and has_extra) else None
        if self.flex is not None and self.flex["dynamic"] and len(y) >= nc:
            core = self.rhs_flex(t, y[:nc])
        else:
            core = self._rhs_rigid(t, y[:7])
        extra = []
        if has_rods:
            extra.append(self.rod_rates(t, y))
        if self.thermal is not None and has_extra:
            # first-order thermal lag: the gradient builds and decays with time constant tau after eclipse transitions
            r_I, _ = self.orbit.state(t)
            lit = 0.0 if env.in_shadow(r_I, env.sun_I(t, self._epoch, self.env.get("sun_lambda_deg"))) else 1.0
            extra.append(np.array([(lit - self._heat) / float(self.thermal.get("tau_s", 600.0))]))
        return np.concatenate([core, *extra]) if extra else core

    def thermal_offset(self, t, C_IB, s):
        """Quasi-static thermal bending of the boom in sunlight (bound, no thermal lag): the sunlit side grows
        by alpha dT, the boom curves away from the Sun with curvature alpha dT / depth, and the tip moves
        kappa L^2 / 2. Returns the inertia change (B, about the CM) from moving the tip mass."""
        th = self.thermal
        r_I, _ = self.orbit.state(t)
        s_I = env.sun_I(t, self._epoch, self.env.get("sun_lambda_deg"))
        heat = self._heat if getattr(self, "_heat", None) is not None else (0.0 if env.in_shadow(r_I, s_I) else 1.0)
        if heat <= 0.0:
            return np.zeros((3, 3))
        s_B = C_IB.T @ s_I
        P = self.mm.props(s.a)
        L = float(P.tip_pos[2] - self.mm.root[2])
        s_perp = s_B - s_B[2] * np.array([0.0, 0.0, 1.0])
        sp = np.linalg.norm(s_perp)
        if sp < 1e-9 or L <= 0:
            return np.zeros((3, 3))
        Rm = getattr(self.mm, "R", np.eye(3))
        x_in, n_out = Rm[:, 0], Rm[:, 1]
        d_in = th.get("depth_inplane_m") or self.mm.pg.l * np.sin(s.a)
        d_out = th.get("depth_outplane_m") or 2.0 * self.mm.pg.t
        u = s_perp / sp
        d_eff = abs(u @ x_in) * d_in + abs(u @ n_out) * d_out
        kappa = float(th["alpha_per_K"]) * float(th["dT_K"]) / max(d_eff, 1e-6)
        delta = -0.5 * kappa * L * L * s_perp * heat     # magnitude scales with sin(angle Sun-boom) and the lag state
        p = P.tip_pos - P.cm
        q = p + delta
        m = self.mm.m_tip
        return m * ((q @ q) * np.eye(3) - np.outer(q, q) - (p @ p) * np.eye(3) + np.outer(p, p))

    def rod_rates(self, t, y):
        """Flatley-Henretty hysteresis: dB/dH follows the limiting loop B = (2 Bs / pi) atan(k (H -/+ Hc)),
        weighted by how far the rod state is from the opposite branch, so minor loops are traced."""
        R = self.rods
        q, w = y[:4], y[4:7]
        Brod = np.asarray(y[self.n_core:self.n_core + self.n_rods], float)
        C_IB = F.q_to_dcm(q)
        r_I, _ = self.orbit.state(t)
        B_I = self.field(r_I, t)
        if getattr(self, "_Btab", None) is not None and self._Bdt > 0 and 1 <= int(t / self._Bdt) < len(self._Btab) - 2:
            # derivative of the same cubic used by _field_tab
            u = t / self._Bdt; i = int(u); f = u - i; T = self._Btab
            d0 = -(3 * f * f - 6 * f + 2) / 6; d1 = (3 * f * f - 4 * f - 1) / 2
            d2 = -(3 * f * f - 2 * f - 2) / 2; d3 = (3 * f * f - 1) / 6
            dB_I = (d0 * T[i - 1] + d1 * T[i] + d2 * T[i + 1] + d3 * T[i + 2]) / self._Bdt
        else:
            h = 1.0
            dB_I = (self.field(self.orbit.state(t + h)[0], t + h) - self.field(self.orbit.state(t - h)[0], t - h)) / (2 * h)
        B_B = C_IB.T @ B_I
        dB_B = C_IB.T @ dB_I - F.cross3(w, B_B)
        mu0 = 4e-7 * np.pi
        H = R["axis"] @ B_B / mu0
        Hd = R["axis"] @ dB_B / mu0
        from .hysteresis import dB_dt
        return dB_dt(Brod, H, Hd, R["Hc"], R["Bs"], R["k"])


    def _rhs_rigid(self, t, y):
        q, w = y[:4], y[4:7]
        C_IB = F.q_to_dcm(q)
        s = self.shape(t)
        if self.thermal is not None:
            import dataclasses
            s = dataclasses.replace(s, I=s.I + self.thermal_offset(t, C_IB, s))
        T = self.ext_torque(t, C_IB, s.I, w, s)
        wdot = np.linalg.solve(s.I, T - s.Idot @ w - s.hdot - F.cross3(w, s.I @ w + s.h))
        qdot = 0.5 * F.qmul(q, np.array([0.0, *w]))
        return np.concatenate([qdot, wdot])

    def rhs_flex(self, t, y):
        """Hybrid-coordinate equations: rigid attitude of the main body plus the boom modes."""
        H = self.flex
        m = H["m"]
        q, w, eta, etad = y[:4], y[4:7], y[7:7 + m], y[7 + m:]
        C_IB = F.q_to_dcm(q)
        s = self.shape(t)
        # mass matrix from the FE model the modes were built with (v0.3 used the rigid mass model's
        # inertia here, 0.04% different, which shifted the coupled first mode 0.8%: diagnostic C07)
        I, dl = H["I"], H["delta"]
        T = self.ext_torque(t, C_IB, I, w, s)
        h = I @ w + dl.T @ etad
        rhs1 = T - F.cross3(w, h)
        rhs2 = self.modal_force(t, C_IB, eta) - H["C2"] * etad - H["Omega2"] * eta
        # [I  dl^T; dl  E] [w'; eta''] = [rhs1; rhs2]  ->  Schur complement on the 3x3 block
        S = I - dl.T @ dl
        wdot = np.linalg.solve(S, rhs1 - dl.T @ rhs2)
        etadd = rhs2 - dl @ wdot
        qdot = 0.5 * F.qmul(q, np.array([0.0, *w]))
        return np.concatenate([qdot, wdot, etad, etadd])

    def flex_quasi_static(self, t, y):
        """Modal response when every boom mode is far faster than the forcing: eta = Omega^-2 (Q - delta w')."""
        H = self.flex
        C_IB = F.q_to_dcm(y[:4])
        wdot = self.rhs(t, y[:7])[4:7]
        Q = self.modal_force(t, C_IB, np.zeros(H["m"]))
        return (Q - H["delta"] @ wdot) / H["Omega2"]

    def generalized_force(self, t, y):
        """Rev C eq. 16: generalized force the actuator must supply on alpha (ideal, frictionless)."""
        q, w = y[:4], y[4:7]
        s = self.shape(t)
        if s.ad == 0.0 and s.add == 0.0:
            return 0.0
        wdot = self.rhs(t, y)[4:7]
        Q = wdot @ s.A + s.Mss * s.add + 0.5 * s.dMss * s.ad**2 - 0.5 * w @ s.dI @ w
        if self.gg_on:
            r_I, _ = self.orbit.state(t)
            Q += gg_potential_dalpha(F.q_to_dcm(q).T @ r_I, s.dI)
        return float(Q)

    def squeeze_force(self, t, y):
        """Ideal actuator force (N). Pantograph: base-pin squeeze, positive pushes the root pins together.
        Slide: push force on the top section, positive outward."""
        if self.mm.pg is None:
            return self.generalized_force(t, y)
        a = self.profile(t)[0]
        return -self.generalized_force(t, y) / self.mm.pg.dx_act(a)

    # ---- helpers ----
    def initial_state(self):
        ini = self.cfg["initial"]
        yaw, pitch, roll = np.radians(ini["euler321_deg"])
        C_BL = F.euler321_to_C_BL(yaw, pitch, roll)
        r_I, v_I = self.orbit.state(0.0)
        C_IL = F.lvlh_dcm(r_I, v_I)
        C_IB = C_IL @ C_BL.T
        w_rel = np.radians(ini["rates_rel_lvlh_degps"])
        w = w_rel + C_BL @ np.array([0.0, -self.orbit.n, 0.0])
        y = np.concatenate([F.dcm_to_q(C_IB), w])
        if self.flex is not None and self.flex["dynamic"]:
            fc, m = self.cfg["flex"], self.flex["m"]
            def _pad(v):       # entries beyond the retained modes are dropped, missing ones are zero
                out = np.zeros(m)
                if v is not None:
                    v = np.asarray(v, float)[:m]
                    out[:len(v)] = v
                return out
            e0, e1 = _pad(fc["init_eta"]), _pad(fc["init_eta_dot"])
            y = np.concatenate([y, e0, e1])
        if self.rods is not None:
            y = np.concatenate([y, np.zeros(len(self.rods["vol"]))])     # rods start demagnetized
        if self.thermal is not None:
            r_I0, _ = self.orbit.state(0.0)
            lit = 0.0 if env.in_shadow(r_I0, env.sun_I(0.0, self._epoch, self.env.get("sun_lambda_deg"))) else 1.0
            y = np.concatenate([y, [lit]])
        return y

    def kinetic_energy(self, t, y):
        s = self.shape(t)
        w = y[4:7]
        return 0.5 * w @ s.I @ w + w @ s.h + 0.5 * s.Mss * s.ad**2

    def angular_momentum_inertial(self, t, y):
        s = self.shape(t)
        w = y[4:7]
        return F.q_to_dcm(y[:4]) @ (s.I @ w + s.h)

    def jacobi(self, t, y, I=None):
        """Rev C eq. 11 (valid for a fixed shape, circular orbit, GG only; not conserved with J2 or eccentricity)."""
        q, w = y[:4], y[4:7]
        if I is None:
            I = self.shape(t).I
        r_I, v_I = self.orbit.state(t)
        C_BL = F.q_to_dcm(q).T @ F.lvlh_dcm(r_I, v_I)
        n = self.orbit.n
        wr = w - C_BL @ np.array([0.0, -n, 0.0])
        c3 = C_BL @ np.array([0.0, 0.0, 1.0])
        c2 = C_BL @ np.array([0.0, 1.0, 0.0])
        return 0.5 * wr @ I @ wr + 0.5 * n * n * (3 * c3 @ I @ c3 - c2 @ I @ c2)


def integrate(model: Model, t_span, y0, dt_out, max_step, rtol, atol, method="DOP853"):
    t0, t1 = t_span
    n = max(2, int(round((t1 - t0) / dt_out)) + 1)
    t_eval = np.linspace(t0, t1, n)
    sol = solve_ivp(model.rhs, (t0, t1), y0, method=method, t_eval=t_eval,
                    rtol=rtol, atol=atol, max_step=max_step)
    if not sol.success:
        raise RuntimeError(sol.message)
    Y = sol.y.T.copy()
    Y[:, :4] /= np.linalg.norm(Y[:, :4], axis=1)[:, None]
    return sol.t, Y
