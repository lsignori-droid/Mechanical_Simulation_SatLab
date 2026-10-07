"""First-order structural screening of the pantograph (STR-01 to STR-07).

Load path (ideal scissor, eq. 12): an axial tip load P needs a base-pin squeeze force
F_s = N tan(alpha) P. The base-stage link therefore carries an end load F_s: perpendicular part
F_s cos(alpha) (bending about the center pin over l/2) and axial part F_s sin(alpha). The base
pins carry F_s in shear. This is the most heavily loaded link; upper stages carry less.
Screening only: no stress concentration at pin holes, no friction, no dynamic amplification.
"""
from __future__ import annotations

import numpy as np

from .config import MATERIAL_E, MATERIAL_YIELD

G0 = 9.80665


def screen(cfg, mm, f_libration_hz: float, deploy_time_s: float):
    st, p = cfg["structures"], cfg["pantograph"]
    pg = mm.pg
    E, sy = MATERIAL_E[p["material"]], MATERIAL_YIELD[p["material"]]
    fos = st["fos"]
    w, t, l, d = pg.w, pg.t, pg.l, p["pin_d_m"]
    A = w * t
    I_inplane = t * w**3 / 12          # bending in the pantograph plane
    I_min = w * t**3 / 12              # weakest axis for buckling
    P_ground = mm.m_tip * G0 * st["ground_factor"]
    P = st["design_tip_load_N"] if st["design_tip_load_N"] is not None else P_ground
    out = {"design_tip_load_N": float(P),
           "load_case": "user design load" if st["design_tip_load_N"] is not None
           else f"vertical 1 g test x {st['ground_factor']} (worst case, no offload)"}

    def at(a):
        Fs = pg.static_squeeze_force(a, P)
        # The base link carries the squeeze force Fs and also half the vertical tip load at its root
        # pin (v0.3 left the vertical reaction out; diagnostic C14). Components are added in magnitude,
        # which is conservative.
        Fv = 0.5 * P
        Fperp, Fax = Fs * np.cos(a) + Fv * np.sin(a), Fs * np.sin(a) + Fv * np.cos(a)
        M = Fperp * l / 2
        sigma = Fax / A + M * (w / 2) / I_inplane
        Pcr = np.pi**2 * E * I_min / (st["buckling_K"] * l / 2) ** 2
        tau_center = 2 * Fperp / (np.pi * d * d / 4)
        F_base = float(np.hypot(Fs, Fv))
        tau_base = F_base / (np.pi * d * d / 4)
        bearing = max(2 * Fperp, F_base) / (d * t)
        return dict(alpha_deg=float(np.degrees(a)), squeeze_force_N=float(Fs), link_axial_N=float(Fax),
                    link_moment_Nm=float(M), link_stress_MPa=float(sigma / 1e6),
                    buckling_margin=float(Pcr / Fax) if Fax > 0 else float("inf"),
                    center_pin_shear_MPa=float(tau_center / 1e6), base_pin_shear_MPa=float(tau_base / 1e6),
                    bearing_MPa=float(bearing / 1e6))

    cases = {"stowed": at(mm.a_stow), "deployed": at(mm.a_final)}
    worst = {k: max(c[k] for c in cases.values()) for k in
             ("link_stress_MPa", "center_pin_shear_MPa", "base_pin_shear_MPa", "bearing_MPa")}
    bm = min(c["buckling_margin"] for c in cases.values())
    allow, allow_tau = sy / fos / 1e6, 0.577 * sy / fos / 1e6
    out["cases"] = cases
    chk = {
        "STR-01_buckling_margin": (bm, st["buckling_margin"], bm >= st["buckling_margin"]),
        "STR-02_link_stress_MPa": (worst["link_stress_MPa"], allow, worst["link_stress_MPa"] <= allow),
        "STR-03_center_pin_shear_MPa": (worst["center_pin_shear_MPa"], allow_tau, worst["center_pin_shear_MPa"] <= allow_tau),
        "STR-03_base_pin_shear_MPa": (worst["base_pin_shear_MPa"], allow_tau, worst["base_pin_shear_MPa"] <= allow_tau),
        "STR-03_bearing_MPa": (worst["bearing_MPa"], allow, worst["bearing_MPa"] <= allow),
        "STR-04_link_thickness_m": (t, st["min_link_t_m"], t >= st["min_link_t_m"]),
        "STR-04_pin_diameter_m": (d, st["min_pin_d_m"], d >= st["min_pin_d_m"]),
    }
    # STR-05 first bending mode (equivalent beam), STR-06 sag, STR-07 launch lock
    L = mm.boom_length_beyond_face(mm.a_final)
    EI = st["EI_eq_Nm2"]
    f_req = 10 * max(f_libration_hz, 1.0 / deploy_time_s)
    out["STR-05_required_first_mode_Hz"] = float(f_req)
    out["STR-05_assumed_deploy_time_s"] = float(deploy_time_s)
    out["STR-05_required_set_by"] = "deployment time" if 1.0 / deploy_time_s > f_libration_hz else "libration"
    use_fe = EI is None and st.get("fe_modes", False) and cfg["geometry"]["type"] == "pantograph"
    if use_fe:
        # finite-element linkage model (flex.py): main body clamped, first mode of the deployed boom
        from .flex import PantographFE
        fe = PantographFE(cfg, mm)
        fr, Phi = fe.modes("cantilever", n=4)
        f1 = float(fr[0])
        chk["STR-05_first_mode_Hz"] = (f1, f_req, f1 >= f_req)
        out["STR-05_first_mode_source"] = f"FE linkage model ({fe.classify(Phi[:, :1])[0]})"
        sag = {k: float(np.linalg.norm(fe.ground_sag(d))) for k, d in (("out_of_plane", fe.n_pin), ("in_plane", fe.x_slide))}
        out["STR-06_ground_sag_horizontal_m"] = sag
    elif EI is None:
        out["STR-05_first_mode_Hz"] = "TBD (set structures.EI_eq_Nm2 or structures.fe_modes: true)"
        out["STR-06_ground_sag_horizontal_m"] = "TBD (needs EI_eq)"
        # stiffness the boom would need to meet STR-05
        out["STR-05_min_EI_eq_Nm2"] = float((2 * np.pi * f_req) ** 2 * (mm.m_tip + 0.24 * pg.mass) * L**3 / 3)
    else:
        f1 = 1 / (2 * np.pi) * np.sqrt(3 * EI / ((mm.m_tip + 0.24 * pg.mass) * L**3))
        chk["STR-05_first_mode_Hz"] = (f1, f_req, f1 >= f_req)
        out["STR-06_ground_sag_horizontal_m"] = float(mm.m_tip * G0 * L**3 / (3 * EI) + (pg.mass * G0 / L) * L**4 / (8 * EI))
    out["STR-07_launch_lock_force_N"] = float(st["launch_g"] * G0 * (mm.m_tip + pg.mass))
    # largest equivalent tip load the linkage tolerates (all checks scale linearly with P)
    scale = min(allow / worst["link_stress_MPa"], allow_tau / worst["base_pin_shear_MPa"],
                allow_tau / worst["center_pin_shear_MPa"], allow / worst["bearing_MPa"], bm / st["buckling_margin"])
    out["max_equivalent_tip_load_N"] = float(P * scale)
    out["checks"] = {k: {"value": float(v), "limit": float(lim), "pass": bool(ok)} for k, (v, lim, ok) in chk.items()}
    out["all_pass"] = all(c["pass"] for c in out["checks"].values())
    return out
