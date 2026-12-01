"""Mission sequence after release (v0.6.2): tumble, B-dot detumble, rate-triggered deployment, capture.

Phases
  detumble  boom stowed; magnetorquers run B-dot from magnetometer samples
  deploy    triggered when the gyro rate stays under deploy_rate_degps for trigger_hold_s; the link angle follows
            the prescribed quintic over deploy_duration_s (B-dot keeps running)
  capture   boom out; the cross-product PD (control.*) holds the boom on the vertical

Flight software model: every control period Tc the magnetorquers switch off for meas_frac Tc, the magnetometer
is read at the end of that window (plus white noise), the next dipole is computed and held for the rest of the
period (zero-order hold, so the torque is not constant: it steps every period and is zero during readings).
B-dot (Avanzini and Giulietti 2012): m = -(k / |B|) d(B/|B|)/dt, k = gain_mult 2 n (1 + sin xi) J_min, with the
derivative from the last two samples, xi = orbit inclination, J_min of the stowed spacecraft. The PD uses the
true attitude and rate (no estimator). Every command is scaled so no axis exceeds m_max (keeps the direction).
Integration: fixed-step RK4 on the ggsim rigid-body equations (variable inertia during deployment), step
chosen so the body turns at most step_rad per step; the hold intervals are integrated exactly as held.
"""
from __future__ import annotations

import copy

import numpy as np

from . import environment as env
from . import frames as F
from .control import MagnetorquerPD
from .dynamics import Model
from .pantograph import FixedProfile, QuinticProfile

DEFAULTS = {"enabled": True, "tipoff_rate_degps": 10.0, "tipoff_axis": None, "seed": 0,
            "m_max_Am2": 0.2, "control_period_s": 1.0, "meas_frac": 0.2, "mag_noise_T": 0.0,
            "bdot_gain_mult": 1.0, "deploy_rate_degps": 0.5, "trigger_hold_s": 600.0, "deploy_duration_s": 110.0,
            "deploy_at_s": None, "capture_tilt_deg": 10.0, "capture_hold_orbits": 1.0, "t_max_orbits": 10.0,
            "after_capture_orbits": 1.0, "record_s": 10.0, "step_rad": 0.03, "max_step_s": 2.0,
            "random_attitude": False, "stop_after": None}


def _scale(m, m_max):
    peak = float(np.max(np.abs(m)))
    return m * (m_max / peak) if peak > m_max else m


class Mission:
    def __init__(self, cfg: dict, mcfg: dict | None = None):
        c = dict(DEFAULTS)
        c.update(cfg.get("mission") or {})
        c.update(mcfg or {})
        self.c = c
        cfg = copy.deepcopy(cfg)
        self.ctrl_cfg = dict(cfg["control"], m_max_Am2=c["m_max_Am2"])
        if self.ctrl_cfg.get("type") in (None, "none", "viscous"):
            self.ctrl_cfg.update(type="magnetorquer_pd")
        cfg["control"]["type"] = "none"
        cfg["deploy"]["enabled"] = False
        cfg["torques"]["magnetic"] = True              # builds the field table; residual dipole as configured
        cfg["run"]["orbits"] = float(c["t_max_orbits"])
        m = self.model = Model(cfg)
        self.cfg = cfg
        mm = m.mm
        self.a_stow, self.a_final = mm.a_stow, mm.a_final
        m.profile = FixedProfile(self.a_stow)
        self.n = m.orbit.n
        J_min = float(np.min(np.linalg.eigvalsh(mm.props(self.a_stow).I)))
        xi = np.radians(float(cfg["orbit"]["inc_deg"]))
        self.k_bdot = float(c["bdot_gain_mult"]) * 2 * self.n * (1 + np.sin(xi)) * J_min
        self.pd = MagnetorquerPD(self.ctrl_cfg, mm.props(self.a_final).I, self.n)
        self.m_hold = np.zeros(3)
        self.rng = np.random.default_rng(int(c["seed"]))
        self._solar = None

    # ---- dynamics with the held dipole ----
    def rhs(self, t, y):
        d = self.model._rhs_rigid(t, y)
        if self.m_hold.any():
            r_I, _ = self.model.orbit.state(t)
            C_IB = F.q_to_dcm(y[:4])
            B_B = C_IB.T @ self.model.field(r_I, t)
            s = self.model.shape(t)
            d[4:7] += np.linalg.solve(s.I, F.cross3(self.m_hold, B_B))
        return d

    def _rk4(self, t0, t1, y):
        w = np.linalg.norm(y[4:7]) + 1e-9
        n = max(1, int(np.ceil((t1 - t0) / min(self.c["max_step_s"], self.c["step_rad"] / w))))
        h = (t1 - t0) / n
        t = t0
        for _ in range(n):
            k1 = self.rhs(t, y)
            k2 = self.rhs(t + h / 2, y + h / 2 * k1)
            k3 = self.rhs(t + h / 2, y + h / 2 * k2)
            k4 = self.rhs(t + h, y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            y[:4] /= np.linalg.norm(y[:4])
            t += h
        return y

    def initial_state(self):
        c, m = self.c, self.model
        y = m.initial_state()
        ax = c["tipoff_axis"]
        if ax is None:
            v = self.rng.normal(size=3)
        else:
            v = np.asarray(ax, float)
        v = v / np.linalg.norm(v)
        y[4:7] = np.radians(float(c["tipoff_rate_degps"])) * v       # body rate (inertial), B frame
        if c["random_attitude"]:
            qr = self.rng.normal(size=4)
            y[:4] = qr / np.linalg.norm(qr)                             # uniform random attitude
        return y

    def solar(self):
        if self._solar is None:
            from .solar import BoomSolar
            self._solar = BoomSolar(self.model.mm, self.cfg.get("solar"), self.cfg["orbit"]["alt_km"] * 1e3)
        return self._solar

    def run(self, y0=None, with_power=True):
        c, m = self.c, self.model
        Tc = float(c["control_period_s"]); t_off = float(c["meas_frac"]) * Tc
        P = m.orbit.period
        y = self.initial_state() if y0 is None else np.asarray(y0, float)
        t, phase = 0.0, "detumble"
        b_prev = None
        calm_since, t_trig, t_dep_end, t_cap = None, None, None, None
        good_since = None
        thr = np.radians(float(c["deploy_rate_degps"]))
        rec = {k: [] for k in ("t", "q", "w", "alpha", "phase", "m", "B_B", "tilt", "rate", "power", "s_B", "nadir_B", "dark")}
        next_rec = 0.0
        t_max = float(c["t_max_orbits"]) * P
        while t < t_max:
            r_I, v_I = m.orbit.state(t)
            C_IB = F.q_to_dcm(y[:4])
            B_true = C_IB.T @ m.field(r_I, t)
            B = B_true + float(c["mag_noise_T"]) * self.rng.normal(size=3)
            b = B / np.linalg.norm(B)
            rate = float(np.linalg.norm(y[4:7]))
            if phase == "detumble":
                calm_since = (calm_since if calm_since is not None else t) if rate < thr else None
                due = c["deploy_at_s"] is not None and t >= float(c["deploy_at_s"])
                if due or (c["deploy_at_s"] is None and calm_since is not None and t - calm_since >= float(c["trigger_hold_s"])):
                    phase, t_trig = "deploy", t
                    m.profile = QuinticProfile(self.a_stow, self.a_final, t, float(c["deploy_duration_s"]))
            elif phase == "deploy" and t >= t_trig + float(c["deploy_duration_s"]):
                phase, t_dep_end = "capture", t
                m.profile = FixedProfile(self.a_final)
            C_BL = C_IB.T @ F.lvlh_dcm(r_I, v_I)
            tilt, _, tip_up = F.boom_tilt(C_BL)
            tip_zenith = not tip_up                       # boom_tilt flags tip-to-nadir with b_L[2] > 0
            if phase in ("detumble", "deploy"):
                cmd = np.zeros(3) if b_prev is None else -(self.k_bdot / np.linalg.norm(B)) * (b - b_prev) / Tc
                cmd = _scale(cmd, float(c["m_max_Am2"]))
            else:
                cmd = self.pd.dipole(C_BL, y[4:7], B)
                ok = np.degrees(tilt) < float(c["capture_tilt_deg"]) and (tip_zenith == (self.ctrl_cfg["target"] == "boom_up"))
                good_since = (good_since if good_since is not None else t) if ok else None
                if t_cap is None and good_since is not None and t - good_since >= float(c["capture_hold_orbits"]) * P:
                    t_cap = good_since
            b_prev = b
            if t >= next_rec - 1e-9:
                s_I = env.sun_I(t, m._epoch, m.env.get("sun_lambda_deg"))
                rh = r_I / np.linalg.norm(r_I)
                rec["t"].append(t); rec["q"].append(y[:4].copy()); rec["w"].append(y[4:7].copy())
                rec["alpha"].append(m.profile(t)[0]); rec["phase"].append(phase); rec["m"].append(cmd.copy())
                rec["B_B"].append(B_true.copy()); rec["tilt"].append(float(np.degrees(tilt)) if tip_zenith else 180 - float(np.degrees(tilt)))
                rec["rate"].append(np.degrees(rate)); rec["s_B"].append(C_IB.T @ s_I); rec["nadir_B"].append(-(C_IB.T @ rh))
                dark = env.in_shadow(r_I, s_I); rec["dark"].append(bool(dark))
                if with_power:
                    d, al, _ = self.solar().power(C_IB.T @ s_I, m.profile(t)[0], dark, -(C_IB.T @ rh), float(max(0.0, rh @ s_I)))
                    rec["power"].append(d + al)
                next_rec += float(c["record_s"])
            # torquers off while the magnetometer reads, then on with the new command
            self.m_hold = np.zeros(3)
            y = self._rk4(t, t + t_off, y)
            self.m_hold = cmd
            y = self._rk4(t + t_off, t + Tc, y)
            self.m_hold = np.zeros(3)
            t += Tc
            if c["stop_after"] == "deploy" and t_dep_end is not None:
                break
            if t_cap is not None and t >= t_cap + (float(c["capture_hold_orbits"]) + float(c["after_capture_orbits"])) * P:
                break
        out = {k: np.array(v) for k, v in rec.items()}
        out.update({"t_deploy_s": t_trig, "t_deployed_s": t_dep_end, "t_capture_s": t_cap, "period_s": P,
                    "k_bdot": self.k_bdot, "t_end_s": t, "settings": dict(c)})
        return out


def summary(res):
    P = res["period_s"]
    t, ph = res["t"], res["phase"]
    cap = res["t_capture_s"]
    after = (t >= cap) if cap is not None else np.zeros(len(t), bool)
    return {
        "detumble_min": None if res["t_deploy_s"] is None else res["t_deploy_s"] / 60.0,
        "rate_at_deploy_degps": None if res["t_deploy_s"] is None else float(res["rate"][np.searchsorted(t, res["t_deploy_s"])]),
        "capture_orbits_after_deploy": None if cap is None or res["t_deployed_s"] is None else (cap - res["t_deployed_s"]) / P,
        "captured": cap is not None,
        "tilt_max_after_capture_deg": float(res["tilt"][after].max()) if after.any() else None,
        "power_avg_after_capture_W": float(res["power"][after].mean()) if after.any() and len(res["power"]) else None,
        "power_avg_detumble_W": float(res["power"][ph == "detumble"].mean()) if len(res["power"]) and (ph == "detumble").any() else None,
        "t_end_orbits": res["t_end_s"] / P,
    }
