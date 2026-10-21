"""Run one case: pre-deploy coast, prescribed deployment, post-deploy evaluation."""
from __future__ import annotations

import numpy as np

from .dynamics import Model, integrate
from .linear import frequencies, stability
from .outcomes import attitude_history, metrics


def run(cfg: dict) -> dict:
    model = Model(cfg)
    r = cfg["run"]
    P = model.orbit.period
    y = model.initial_state()
    segs = []
    if model.t_dep0 is not None:
        if model.t_dep0 > 0:
            segs.append(((0.0, model.t_dep0), r["output_step_s"], r["max_step_s"]))
        T = model.t_dep1 - model.t_dep0
        segs.append(((model.t_dep0, model.t_dep1), T / 200.0, T / 200.0))
        t_after = model.t_dep1
    else:
        t_after = 0.0
    segs.append(((t_after, t_after + r["orbits"] * P), r["output_step_s"], r["max_step_s"]))

    ts, Ys = [], []
    for span, dt_out, max_step in segs:
        t, Y = integrate(model, span, y, dt_out, max_step, r["rtol"], r["atol"], r.get("method") or "DOP853")
        y = Y[-1]
        if ts:
            t, Y = t[1:], Y[1:]
        ts.append(t); Ys.append(Y)
    t = np.concatenate(ts); Y = np.vstack(Ys)
    hist = attitude_history(model, t, Y)
    res = {"model": model, "t": t, "Y": Y, "hist": hist, "config": cfg}
    res["metrics"] = metrics(model, t, Y, hist, cfg)
    res["metrics"].update(summary(model))
    if model.ctrl is not None or model.aero_on or model.mag_on or model.srp_on or model.visc is not None:
        res["metrics"].update(torque_metrics(model, t, Y, cfg))
    if model.flex is not None:
        res["flex"] = flex_history(model, t, Y, cfg)
        res["metrics"].update(res["flex"]["metrics"])
    if model.t_dep0 is not None:
        md = (t >= model.t_dep0) & (t <= model.t_dep1)
        F = np.array([model.squeeze_force(ti, yi) for ti, yi in zip(t[md], Y[md])])
        H = np.array([model.angular_momentum_inertial(ti, yi) for ti, yi in zip(t[md], Y[md])])
        res["deploy"] = {"t": t[md], "squeeze_N": F, "alpha": hist["alpha"][md], "H_I": H}
        w = np.linalg.norm(Y[:, 4:7], axis=1)
        i0 = np.searchsorted(t, model.t_dep0); i1 = np.searchsorted(t, model.t_dep1)
        res["metrics"].update({
            "deploy_peak_squeeze_N_ideal": float(np.max(np.abs(F))),
            # inertial body rate magnitude (includes the orbit rate n); the _rel_lvlh values remove it
            "bus_rate_inertial_before_deploy_degps": float(np.degrees(w[i0])),
            "bus_rate_inertial_after_deploy_degps": float(np.degrees(w[min(i1, len(w) - 1)])),
            "bus_rate_rel_lvlh_before_deploy_degps": float(np.degrees(np.linalg.norm(
                [hist["wx"][i0], hist["wy"][i0], hist["wz"][i0]]))),
            "bus_rate_rel_lvlh_after_deploy_degps": float(np.degrees(np.linalg.norm(
                [hist["wx"][min(i1, len(w) - 1)], hist["wy"][min(i1, len(w) - 1)], hist["wz"][min(i1, len(w) - 1)]]))),
        })
    return res


def flex_history(model, t, Y, cfg):
    """Boom modal coordinates and top-section deflection relative to the undeformed boom."""
    H = model.flex
    m = H["m"]
    if H["dynamic"]:
        eta, etad = Y[:, 7:7 + m], Y[:, 7 + m:]
    else:
        eta = np.array([model.flex_quasi_static(ti, yi) for ti, yi in zip(t, Y)])
        etad = np.gradient(eta, t, axis=0)
    fe = H["fe"]
    u = eta @ H["Phi_top"][:3].T                     # top-section translation (B)
    th = eta @ H["Phi_top"][3:].T                    # top-section rotation (B)
    L = float(H["fe"].mm.props(H["fe"].mm.a_final).tip_pos[2] - H["fe"].mm.root[2])
    out = {"t": t, "eta": eta, "eta_dot": etad,
           "tip_out_of_plane_m": u @ fe.n_pin, "tip_in_plane_m": u @ fe.x_slide, "tip_axial_m": u[:, 2],
           "tip_tilt_rad": np.linalg.norm(th[:, :2], axis=1)}
    t0 = (model.t_dep1 or 0.0) + cfg["outcomes"]["eval_delay_orbits"] * model.orbit.period
    w = t >= t0 if np.any(t >= t0) else np.ones_like(t, bool)
    lat = np.hypot(out["tip_out_of_plane_m"], out["tip_in_plane_m"])
    out["metrics"] = {
        "flex_mode_hz": H["f_hz"].tolist(), "flex_mode_labels": H["labels"], "flex_mode_kind": "dynamic" if H["dynamic"] else "quasi_static",
        "flex_tip_lateral_max_m": float(lat[w].max()), "flex_tip_axial_max_m": float(np.abs(out["tip_axial_m"][w]).max()),
        "flex_boom_bend_angle_max_deg": float(np.degrees(lat[w].max() / L)),
        "flex_tip_tilt_max_deg": float(np.degrees(out["tip_tilt_rad"][w].max())),
    }
    return out


def torque_metrics(model, t, Y, cfg):
    """Mean torque magnitude by source and magnetorquer duty over the evaluation window."""
    t0 = (model.t_dep1 or 0.0) + cfg["outcomes"]["eval_delay_orbits"] * model.orbit.period
    idx = np.where(t >= t0)[0][::4]
    acc, duty = {}, []
    from . import frames as F
    for i in idx:
        s = model.shape(t[i])
        parts, m = model.torque_parts(t[i], F.q_to_dcm(Y[i, :4]), Y[i, 4:7], s)
        for k, v in parts.items():
            acc.setdefault(k, []).append(np.linalg.norm(v))
        if model.ctrl is not None:
            duty.append(np.max(np.abs(m)) / model.ctrl.m_max)
    out = {f"torque_mean_{k}_Nm": float(np.mean(v)) for k, v in acc.items()}
    if duty:
        out["magnetorquer_duty_mean"] = float(np.mean(duty))
        out["magnetorquer_saturated_frac"] = float(np.mean(np.array(duty) > 0.999))
    return out


def summary(model) -> dict:
    mm = model.mm
    Pf = mm.props(mm.a_final)
    Ps = mm.props(mm.a_stow)
    lam = np.linalg.eigvalsh(Pf.I)
    n = model.orbit.n
    wp, wry = frequencies(Pf.I, n)
    st = stability(Pf.I)
    return {
        "total_mass_kg": mm.total_mass,
        "boom_mass_kg": mm.boom_mass,
        "boom_beyond_face_m": mm.boom_length_beyond_face(mm.a_final),
        "I_deployed_principal": lam.tolist(),
        "I_stowed_principal": np.linalg.eigvalsh(Ps.I).tolist(),
        "orbit_period_min": model.orbit.period / 60,
        "linear_pitch_period_min": 2 * np.pi / wp / 60,
        "linear_roll_yaw_periods_min": [float(2 * np.pi / w / 60) if w > 0 else float("inf") for w in wry],
        "stability": st,                                   # principal axes: the equilibrium it settles into
        "stability_as_mounted": stability(Pf.I, axes="body"),   # body y on the orbit normal, as designed
    }
