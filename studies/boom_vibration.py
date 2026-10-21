"""Boom vibration (harmonics) study for the side-pocket pantograph, 6 Oct 2026.

Uses ggsim.flex (finite-element linkage model + hybrid-coordinate coupling). Every input not already in
studies/side_pantograph.py PARAMS is listed in PARAMS below with its source:
  "lit" = taken from the literature cited in docs/MODEL.md, "assumed" = placeholder to replace.

Steps (python studies/boom_vibration.py --step NAME, or --step all):
  modes     modes of the recommended design and the 8 mm variant, mesh convergence, STR-05/06, free-play
  sweeps    first frequencies vs stack thickness, stages, top mass, joint fit, actuator lock stiffness
  frf       frequency response to a torque on the main body, torque-step response
  latch     latch-shock transient (dynamic, coupled to attitude and magnetorquer) vs the rigid model
  orbit     quasi-static boom deflection over 8 orbits at 400 / 500 / 600 km
Results: studies/results/boom_vibration_*.json; plots: studies/plot_boom_vibration.py
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ggsim import flex, sim  # noqa: E402
from ggsim.linear import frequencies  # noqa: E402
from ggsim.massprops import MassModel  # noqa: E402
from ggsim.orbit import CircularOrbit  # noqa: E402
import side_pantograph as SP  # noqa: E402

PARAMS = {
    "damping_ratio": (0.005, "lit", "bending modes of a deployable truss with a tip mass, 0.45% (NASA Mini-MAST); 0.2% possible in vacuum"),
    "pin_material": ("steel, E 200 GPa", "assumed", ""),
    "joint_translation_stiffness": ("pin bending in series with two hole bearings", "assumed", "first-order formula in flex.py"),
    "joint_rocking_stiffness": ("pin bearing over the hole length, two holes in series", "assumed", "fit factor 1 = tight, preloaded pins"),
    "actuator_lock_stiffness_Npm": (1.0e6, "assumed", "locked root slider, along the slide"),
    "pin_clearance_um": (50, "assumed", "diametral; precision space truss joints reach about 15 um (NASA CR-202590)"),
    "latch_speed_mps": (0.01, "assumed", "top-section speed when the latch catches; results scale linearly"),
    "magnetorquer_update_hz": (1.0, "assumed", "command update rate, where torque steps happen"),
    "elements_per_half_link": (2, "study", "mesh convergence checked in the modes step"),
    "modes_kept_dynamic": (6, "study", "up to about 10 Hz for the latch transient"),
}
DESIGNS = {"recommended": dict(N=12, body=2.5, top=0.6, stack=4), "8mm": dict(N=12, body=2.5, top=0.8, stack=8)}
OUT = Path(__file__).resolve().parent / "results"


def cfg_for(N=12, body=2.5, top=0.6, stack=4, alt=500.0, yaw=0.0, **flex_over):
    cfg, _, _ = SP.build(N, body, top, stack, alt, yaw)
    cfg["structures"]["fe_modes"] = True
    cfg["flex"].update(flex_over)
    return cfg


def first_of(f, labels, kind):
    for fr, lb in zip(f, labels):
        if lb.startswith(kind):
            return float(fr)
    return float("nan")


def mode_table(cfg, n=10):
    mm = MassModel(cfg)
    fe = flex.PantographFE(cfg, mm)
    out = {"k_trans_Npm": fe.k_tr, "k_rock_Nmprad": fe.k_rock}
    for fix in ("cantilever", "free"):
        f, Phi = fe.modes(fix, n=n)
        out[fix] = [{"f_hz": float(a), "label": b} for a, b in zip(f, fe.classify(Phi))]
        if fix == "free":   # mode shapes along the boom for plotting (link nodes only)
            shapes = []
            for k in range(min(6, Phi.shape[1])):
                U = Phi[:, k].reshape(-1, 6)
                zs, un, ux = [], [], []
                for j in range(2, fe.nn):
                    zs.append(float(fe.nodes[j][2])); un.append(float(U[j, :3] @ fe.n_pin)); ux.append(float(U[j, :3] @ fe.x_slide))
                o = np.argsort(zs)
                shapes.append({"z": np.array(zs)[o].tolist(), "out_of_plane": np.array(un)[o].tolist(), "in_plane": np.array(ux)[o].tolist(),
                               "hub": U[0].tolist(), "top": U[1].tolist()})
            out["free_shapes"] = shapes
    out["free_play_50um"] = fe.free_play(50e-6)
    out["sag_1g_m"] = {"out_of_plane": float(np.linalg.norm(fe.ground_sag(fe.n_pin))), "in_plane": float(np.linalg.norm(fe.ground_sag(fe.x_slide))),
                       "axial_down": float(np.linalg.norm(fe.ground_sag([0, 0, -1])))}
    orb = CircularOrbit(cfg["orbit"]["alt_km"], 51.6)
    P = mm.props(mm.a_final)
    wp, wry = frequencies(P.I, orb.n)
    out["f_pitch_hz"] = float(wp / (2 * np.pi)); out["f_rollyaw_hz"] = (wry / (2 * np.pi)).tolist()
    T_dep = 2 * orb.period
    out["STR05_required_hz"] = float(10 * max(out["f_pitch_hz"], 1 / T_dep))
    out["boom_length_m"] = float(P.tip_pos[2] - mm.root[2])
    return out


def step_modes():
    res = {"params": PARAMS, "designs": {}}
    for name, d in DESIGNS.items():
        res["designs"][name] = {"design": d, **mode_table(cfg_for(**d))}
    conv = []
    for ne in (1, 2, 3, 4):
        cfg = cfg_for(**DESIGNS["recommended"], elements_per_half_link=ne)
        fe = flex.PantographFE(cfg, MassModel(cfg))
        f, _ = fe.modes("free", n=6)
        conv.append({"elements_per_half_link": ne, "ndof": fe.ndof, "f_hz": f.tolist()})
    res["mesh_convergence"] = conv
    json.dump(res, open(OUT / "boom_vibration_modes.json", "w"), indent=1)
    print("modes done")


def step_sweeps():
    base = DESIGNS["recommended"]
    def row(cfg, **tag):
        mm = MassModel(cfg); fe = flex.PantographFE(cfg, mm)
        ff, Pf = fe.modes("free", n=12); lf = fe.classify(Pf)
        fc, Pc = fe.modes("cantilever", n=12); lc = fe.classify(Pc)
        r = dict(tag)
        for kind, key in (("out-of-plane", "oop"), ("in-plane", "ip"), ("torsion", "tor"), ("axial", "ax")):
            r[f"free_{key}"] = first_of(ff, lf, kind); r[f"cant_{key}"] = first_of(fc, lc, kind)
        r["free_first"] = float(ff[0]); r["cant_first"] = float(fc[0])
        r["mass_kg"] = mm.total_mass; r["pg_mass_kg"] = mm.pg.mass
        r["sag_oop_m"] = float(np.linalg.norm(fe.ground_sag(fe.n_pin)))
        fp = fe.free_play(50e-6)
        r["play_oop_rss_m"] = fp["out_of_plane_m_rss"]; r["play_oop_worst_m"] = fp["out_of_plane_m_worst"]
        r["play_ip_rss_m"] = fp["in_plane_m_rss"]; r["play_tilt_rss_rad"] = fp["tilt_rad_rss"]
        return r
    res = {"params": PARAMS, "base": base}
    res["stack"] = [row(cfg_for(**{**base, "stack": s}), stack_mm=s) for s in (2, 3, 4, 5, 6, 7, 8, 9, 10)]
    res["stages"] = [row(cfg_for(**{**base, "N": n}), stages=n) for n in (4, 6, 8, 10, 12, 14, 16, 20)]
    res["top"] = [row(cfg_for(**{**base, "top": m}), top_kg=m) for m in (0.2, 0.4, 0.6, 0.8, 1.0)]
    res["fit"] = [row(cfg_for(**base, joint_fit_factor=float(f)), fit=float(f)) for f in np.logspace(-2, 2, 9)]
    res["fit_8mm"] = [row(cfg_for(**DESIGNS["8mm"], joint_fit_factor=float(f)), fit=float(f)) for f in np.logspace(-2, 2, 9)]
    res["actuator"] = [row(cfg_for(**base, actuator_k_Npm=float(k)), k_act=float(k)) for k in np.logspace(3, 8, 6)]
    cl = []
    for s in (4, 8):
        cfg = cfg_for(**{**base, "stack": s}); fe = flex.PantographFE(cfg, MassModel(cfg))
        for c in (10e-6, 25e-6, 50e-6, 100e-6):
            cl.append({"stack_mm": s, "clearance_um": c * 1e6, **fe.free_play(c)})
    res["clearance"] = cl
    json.dump(res, open(OUT / "boom_vibration_sweeps.json", "w"), indent=1)
    print("sweeps done")


def step_frf():
    res = {"params": PARAMS}
    fr = np.logspace(-4, 2, 700)
    for name, d in DESIGNS.items():
        cfg = cfg_for(**d)
        mm = MassModel(cfg); fe = flex.PantographFE(cfg, mm)
        H = fe.hybrid(n_modes=20)
        out = {"f_hz": fr.tolist(), "modes_hz": H["f_hz"].tolist(), "labels": H["labels"]}
        for ax, vec in (("x", [1, 0, 0]), ("y", [0, 1, 0]), ("z", [0, 0, 1])):
            tip, rot = flex.frf(H, fr, np.array(vec, float))
            out[f"tip_lateral_per_Nm_{ax}"] = np.abs(np.hypot(np.abs(tip @ fe.n_pin), np.abs(tip @ fe.x_slide))).tolist()
            out[f"hub_rot_per_Nm_{ax}"] = np.abs(rot @ np.array(vec, float)).tolist()
        # torque step of the full magnetorquer authority about each axis: quasi-static elastic response x 2
        B = 3.0e-5
        T = 0.2 * B
        steps = {}
        I = H["I"]; dl = H["delta"]
        for ax, vec in (("x", [1, 0, 0]), ("y", [0, 1, 0]), ("z", [0, 0, 1])):
            wdot = np.linalg.solve(I, T * np.array(vec, float))     # quasi-static: the whole spacecraft turns together
            eta = -(dl @ wdot) / H["Omega"] ** 2
            u = H["Phi_top"][:3] @ eta
            steps[ax] = {"torque_Nm": T, "tip_peak_m": float(2 * np.linalg.norm(u)), "hub_accel_radps2": float(np.linalg.norm(wdot))}
        out["torque_step"] = steps
        res[name] = out
    json.dump(res, open(OUT / "boom_vibration_frf.json", "w"), indent=1)
    print("frf done")


def step_latch(v_tip=0.01, alt=500.0, T=900.0, n_modes=6):
    res = {"params": PARAMS, "v_tip_mps": v_tip, "alt_km": alt}
    for name, d in DESIGNS.items():
        cfg = cfg_for(**d, alt=alt, enabled=True, mode="dynamic", n_modes=n_modes)
        mm = MassModel(cfg); fe = flex.PantographFE(cfg, mm)
        H = fe.hybrid(n_modes=n_modes)
        H60 = fe.hybrid(n_modes=60)
        assert np.allclose(H60["f_hz"][:n_modes], H["f_hz"]) and np.allclose(H60["Phi"][:, :n_modes], H["Phi"], atol=1e-6)
        dw, etad, h_v = flex.latch_state(H60, fe, v_tip, n_keep=n_modes)
        # rigid comparison: a rigid boom that latches has no modes, so in a free-floating deployment the
        # body's counter-rotation and the field's angular momentum cancel exactly at the latch
        dw_rigid = np.zeros(3)
        common = {"initial.euler321_deg": [0.0, 0.0, 180.0], "initial.rates_rel_lvlh_degps": np.degrees(dw).tolist()}
        P = CircularOrbit(alt, 51.6).period
        for c in (cfg,):
            c["initial"]["euler321_deg"] = common["initial.euler321_deg"]
            c["initial"]["rates_rel_lvlh_degps"] = common["initial.rates_rel_lvlh_degps"]
            c["run"].update(orbits=T / P, output_step_s=0.25, max_step_s=0.25, rtol=1e-8, atol=1e-11)
            c["outcomes"]["eval_delay_orbits"] = 0.0
        cfg["flex"]["init_eta_dot"] = etad.tolist()
        t0 = time.time()
        rf = sim.run(cfg)
        cr = json.loads(json.dumps(cfg)); cr["flex"]["enabled"] = False
        cr["initial"]["rates_rel_lvlh_degps"] = np.degrees(dw_rigid).tolist()
        rr = sim.run(cr)
        fh = rf["flex"]
        jit = np.degrees(rf["hist"]["tilt"] - rr["hist"]["tilt"])
        lat = np.hypot(fh["tip_out_of_plane_m"], fh["tip_in_plane_m"])
        pk = np.max(lat)
        above = np.where(lat > 0.1 * pk)[0]
        res[name] = {
            "design": d, "modes_hz": H["f_hz"].tolist(), "labels": H["labels"], "dw_radps": dw.tolist(), "dw_rigid_radps": dw_rigid.tolist(), "eta_dot0": etad.tolist(),
            "t": rf["t"][::4].tolist(), "tip_oop_m": fh["tip_out_of_plane_m"][::4].tolist(), "tip_ip_m": fh["tip_in_plane_m"][::4].tolist(),
            "tip_axial_m": fh["tip_axial_m"][::4].tolist(), "tilt_flex_deg": np.degrees(rf["hist"]["tilt"][::4]).tolist(),
            "tilt_rigid_deg": np.degrees(rr["hist"]["tilt"][::4]).tolist(), "jitter_deg": jit[::4].tolist(),
            "tip_peak_m": float(pk), "jitter_peak_deg": float(np.max(np.abs(jit))), "tilt_end_flex": float(np.degrees(rf["hist"]["tilt"][-1])),
            "tilt_end_rigid": float(np.degrees(rr["hist"]["tilt"][-1])), "decay_to_10pct_s": float(rf["t"][above[-1]]) if len(above) else 0.0,
            "secs": time.time() - t0,
        }
        print(name, "latch done", round(time.time() - t0), "s")
    json.dump(res, open(OUT / "boom_vibration_latch.json", "w"))


def step_orbit():
    res = {"params": PARAMS}
    for name, d in DESIGNS.items():
        for alt in (400.0, 500.0, 600.0):
            cfg = cfg_for(**d, alt=alt, enabled=True, mode="quasi_static", n_modes=12)
            t0 = time.time()
            r = sim.run(cfg)
            m = r["metrics"]; fh = r["flex"]
            res[f"{name}|{int(alt)}"] = {k: m[k] for k in ("flex_tip_lateral_max_m", "flex_tip_axial_max_m", "flex_boom_bend_angle_max_deg",
                                                           "flex_tip_tilt_max_deg", "tilt_rms_deg", "pointing_fraction")}
            res[f"{name}|{int(alt)}"]["t_orbits"] = (r["t"][::5] / r["model"].orbit.period).tolist()
            res[f"{name}|{int(alt)}"]["tip_oop_um"] = (fh["tip_out_of_plane_m"][::5] * 1e6).tolist()
            res[f"{name}|{int(alt)}"]["tip_ip_um"] = (fh["tip_in_plane_m"][::5] * 1e6).tolist()
            print(name, alt, "orbit done", round(time.time() - t0), "s")
    json.dump(res, open(OUT / "boom_vibration_orbit.json", "w"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", default="all", choices=["all", "modes", "sweeps", "frf", "latch", "orbit"])
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    steps = {"modes": step_modes, "sweeps": step_sweeps, "frf": step_frf, "latch": step_latch, "orbit": step_orbit}
    for k, fn in steps.items():
        if a.step in ("all", k):
            fn()
