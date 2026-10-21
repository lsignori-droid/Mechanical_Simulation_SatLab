"""Side-pocket pantograph study (team design, 6 Oct 2026).

Every number used is in PARAMS below with its source:
  "team"  = given by the boom team,  "spec" = CubeSat Design Specification Rev 14.1,
  "prior" = carried over from the requirements / earlier studies,  "assumed" = my placeholder, to be replaced.

Step 1 (--step stages): sweep the stage count N at nominal masses to pick the boom length.
Step 2 (--step grid):   sweep main-body mass x top-section mass x stack thickness at the SWEEP altitudes (510 and 590 km since 7 Oct 2026).
Pointing is scored with gravity gradient + drag + residual dipole + magnetorquer PD, boom already deployed,
start 21 deg off vertical (Euler 10, 15, 195 deg), averaged over two yaw orientations (scissor plane face-on and edge-on to the flow).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ggsim import config, sim, structures  # noqa: E402
from ggsim.linear import frequencies  # noqa: E402
from ggsim.massprops import MassModel  # noqa: E402
from ggsim.orbit import CircularOrbit  # noqa: E402

PARAMS = {
    # geometry of the satellite
    "envelope_mm": ([100, 100, 227], "spec", "2U envelope"),
    "max_total_kg": (4.0, "spec", "CDS 2.2.10 typical 2U limit"),
    "pocket_mm": ([10, 100, 200], "team", "side pocket depth x width x height"),
    "pocket_face": ("+X", "assumed", "which side face holds the pocket"),
    "top_section_mm": ([100, 100, 20], "assumed", "detached top section footprint and height"),
    "main_body_mm": ([100, 100, 207], "assumed", "2U height minus the top section"),
    # pantograph
    "link_len_mm": (96.0, "assumed", "longest link that fits the 100 mm pocket width with clearance"),
    "link_width_mm": (6.0, "prior", "in-plane width of each link"),
    "stack_minus_links_mm": (1.0, "assumed", "pin heads and washers; link thickness = (stack - 1) / 2"),
    "material": ("Al6061", "prior", "2700 kg/m3, E 68.9 GPa, yield 276 MPa"),
    "pin_mass_g": (0.5, "prior", "per pin, lumped into the links"),
    "pin_d_mm": (2.0, "prior", ""),
    "final_link_angle_deg": (10.0, "prior", "deployed link angle from the extension axis"),
    "stow_rule": ("fill the 200 mm pocket", "assumed", "stowed angle set so N l cos(a) = 200 mm"),
    "clearance_mm": (0.5, "prior", "between same-plane links when stowed"),
    "pantograph_drag_area": ("open lattice: face-on width 2 w / cos(a)", "assumed", "solid strip would double it"),
    # environment, control
    "inclination_deg": (51.6, "prior", ""),
    "density": ("NRLMSIS 2.1 nominal (F10.7 150, Ap 15)", "prior", ""),
    "drag_cd": (2.2, "prior", "flat boxes, no shadowing"),
    "residual_dipole_Am2": (0.01, "requirement", "proposed residual-dipole requirement, along body X (v0.3 studies used 1e-3)"),
    "magnetic_field": ("IGRF-14, epoch 2027-01-01", "model", "v0.3 studies used an 11 deg tilted dipole"),
    "magnetorquer_max_Am2": (0.2, "assumed", "per axis, typical CubeSat rod"),
    "magnetorquer_gains": ("kp = 2n, kd = 4n", "assumed", "highest gains that stayed stable in testing"),
    "target": ("bottom of main body toward Earth", "team", ""),
    "start": ("deployed, 21 deg off vertical (Euler 10, 15, 195 deg), 0.05 deg/s", "assumed", ""),
    "score_window": ("orbits 3 to 8", "assumed", ""),
}

SWEEP = {
    "stages": [4, 8, 12, 16, 20, 24, 28],
    "main_body_kg": [1.5, 2.0, 2.5, 3.0, 3.5],
    "top_kg": [0.2, 0.4, 0.6, 0.8],
    "stack_mm": [2, 4, 6, 8, 10],
    "alt_km": [510, 590],              # team's expected altitude range (7 Oct 2026); v0.3 used 400/500/600
    "yaw_deg": [0.0, 90.0],
}
NOMINAL = {"main_body_kg": 2.5, "top_kg": 0.4, "stack_mm": 6}


def build(N, body_kg, top_kg, stack_mm, alt=550.0, yaw=0.0, deployed=True):
    l, w = PARAMS["link_len_mm"][0] / 1e3, PARAMS["link_width_mm"][0] / 1e3
    t = (stack_mm - PARAMS["stack_minus_links_mm"][0]) / 2 / 1e3
    a_stow = float(np.degrees(np.arccos(min(0.200 / (N * l), 1.0))))
    hb = 0.207
    z_body_c = -0.1135 + hb / 2
    z_root = 0.1135 - 0.020 - 0.200           # bottom of the pocket
    o = {
        "orbit.alt_km": alt, "bus.mass_kg": body_kg, "bus.dims_m": [0.10, 0.10, hb], "bus.cm_offset_m": [0, 0, z_body_c],
        "pantograph.stages": N, "pantograph.link_len_m": l, "pantograph.link_w_m": w, "pantograph.link_t_m": t,
        "pantograph.alpha_stow_deg": a_stow, "pantograph.alpha_final_deg": 10.0,
        "pantograph.mount": "custom", "pantograph.mount_z_m": z_root, "pantograph.mount_offset_m": [0.045, 0.0],
        "pantograph.plane_yaw_deg": 90.0, "pantograph.drag_area": "links",
        "masses.tip_kg": top_kg, "masses.tip_dims_m": [0.10, 0.10, 0.020], "masses.tip_offset_m": [-0.045, 0.0, 0.0],
        "torques.aero": True, "torques.magnetic": True, "environment.density_case": "nominal",
        "environment.residual_dipole_Am2": [PARAMS["residual_dipole_Am2"][0], 0.0, 0.0],
        "environment.field_model": "igrf",
        "control.type": "magnetorquer_pd", "control.target": "boom_up", "control.target_yaw_deg": yaw,
        "control.kp_orbit_mult": 2.0, "control.kd_orbit_mult": 4.0, "control.m_max_Am2": 0.2,
        "deploy.enabled": False,
        "initial.euler321_deg": [10.0 + yaw, 15.0, 195.0], "initial.rates_rel_lvlh_degps": [0.05, -0.05, 0.05],
        "outcomes.eval_delay_orbits": 3.0, "run.orbits": 8.0, "run.rtol": 1e-7, "run.atol": 1e-9,
        "run.output_step_s": 60.0, "run.max_step_s": 60.0,
        "structures.design_tip_load_N": None, "structures.ground_factor": 1.5,
    }
    if not deployed:
        o["pantograph.alpha_final_deg"] = a_stow
    return config.load(overrides=o), a_stow, t


def static(N, body_kg, top_kg, stack_mm):
    cfg, a_stow, t = build(N, body_kg, top_kg, stack_mm)
    mm = MassModel(cfg)
    Pf, Ps = mm.props(mm.a_final), mm.props(mm.a_stow)
    n = CircularOrbit(550, 51.6).n
    wp, _ = frequencies(Pf.I, n)
    st = structures.screen(cfg, mm, wp / (2 * np.pi), 3600.0)
    lam, vec = np.linalg.eigh(Pf.I)
    return {"N": N, "body": body_kg, "top": top_kg, "stack_mm": stack_mm, "link_t_mm": t * 1e3,
            "alpha_stow_deg": a_stow, "rise_m": mm.rise(), "pantograph_kg": mm.pg.mass, "total_kg": mm.total_mass,
            "stow_cg_cm": (Ps.cm * 100).tolist(), "inertia_ratio": float(Pf.I[1, 1] / Ps.I[1, 1]),
            "dI_deployed": float(Pf.I[0, 0] - Pf.I[2, 2]), "axis_tilt_deg": float(np.degrees(np.arccos(abs(vec[2, 0])))),
            "force_ratio_stow": float(N * np.tan(np.radians(a_stow))),
            "max_tip_load_stowed_N": st["max_equivalent_tip_load_N"], "top_weight_N": top_kg * 9.80665,
            "interference_ok": bool(mm.pg.min_stow_gap(mm.a_stow) >= 0.0005)}


def drag_balance(N, body_kg, top_kg, stack_mm, alt=510.0):
    """Height of the deployed CM above the side-view center of pressure (m), averaged over flow along
    body X and Y, and the steady tilt drag alone would cause against gravity gradient (deg, linear)."""
    from ggsim import environment as env
    cfg, _, _ = build(N, body_kg, top_kg, stack_mm, alt)
    mm = MassModel(cfg)
    a = mm.a_final
    P = mm.props(a)
    cps, areas = [], []
    for ax in (0, 1):
        A = np.array([d[1] * d[2] if ax == 0 else d[0] * d[2] for _, d in mm.drag_boxes(a)])
        Z = np.array([c[2] for c, _ in mm.drag_boxes(a)])
        cps.append((A * Z).sum() / A.sum()); areas.append(A.sum())
    cp, A = float(np.mean(cps)), float(np.mean(areas))
    r = 6378.137e3 + alt * 1e3
    n = np.sqrt(3.986004418e14 / r**3)
    q = 0.5 * env.density(alt) * (n * r) ** 2 * 2.2
    dI = 0.5 * (P.I[0, 0] + P.I[1, 1]) - P.I[2, 2]
    dz = float(P.cm[2] - cp)
    return {"cm_z_m": float(P.cm[2]), "cp_z_m": cp, "dz_m": dz,
            "drag_tilt_deg": float(np.degrees(q * A * dz / (3 * n * n * dI)))}


def one(a):
    N, body, top, stack, alt, yaw = a
    cfg, _, _ = build(N, body, top, stack, alt, yaw)
    t0 = time.time()
    m = sim.run(cfg)["metrics"]
    return {"N": N, "body": body, "top": top, "stack_mm": stack, "alt": alt, "yaw": yaw,
            "tilt_rms": m["tilt_rms_deg"], "tilt_max": m["tilt_max_deg"], "frac10": m["pointing_fraction"],
            "captured": m["captured"], "equilibrium": m["equilibrium"], "duty": m.get("magnetorquer_duty_mean"),
            "secs": round(time.time() - t0, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", choices=["stages", "grid", "static"], required=True)
    ap.add_argument("--stages", type=int, default=None, help="stage count for the grid step")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--body", type=float, default=NOMINAL["main_body_kg"])
    ap.add_argument("--top", type=float, default=NOMINAL["top_kg"])
    ap.add_argument("--yaws", type=float, nargs="+", default=SWEEP["yaw_deg"])
    ap.add_argument("--bodies", type=float, nargs="+", default=SWEEP["main_body_kg"])
    ap.add_argument("--tops", type=float, nargs="+", default=SWEEP["top_kg"])
    ap.add_argument("--stacks", type=float, nargs="+", default=SWEEP["stack_mm"])
    ap.add_argument("--name", default="side_pantograph_grid.json")
    a = ap.parse_args()
    out = Path(__file__).resolve().parent / "results"
    out.mkdir(exist_ok=True)
    if a.step == "static":
        rows = [static(N, b, tp, s) for N in SWEEP["stages"] for b in SWEEP["main_body_kg"] for tp in SWEEP["top_kg"] for s in SWEEP["stack_mm"]]
        json.dump({"params": PARAMS, "sweep": SWEEP, "rows": rows}, open(out / "side_pantograph_static.json", "w"))
        print(len(rows), "static rows"); return
    if a.step == "stages":
        jobs = [(N, a.body, a.top, NOMINAL["stack_mm"], alt, yaw)
                for N in SWEEP["stages"] for alt in SWEEP["alt_km"] for yaw in SWEEP["yaw_deg"]]
        name = "side_pantograph_stages.json" if (a.body, a.top) == (NOMINAL["main_body_kg"], NOMINAL["top_kg"]) \
            else f"side_pantograph_stages_b{a.body}_t{a.top}.json"
    else:
        jobs = [(a.stages, b, tp, s, alt, yaw) for alt in SWEEP["alt_km"] for b in a.bodies
                for tp in a.tops for s in a.stacks for yaw in a.yaws]
        name = a.name
    t0 = time.time(); res = []
    with Pool(a.workers) as p:
        for i, r in enumerate(p.imap_unordered(one, jobs, chunksize=2)):
            res.append(r)
            if (i + 1) % 25 == 0:
                print(f"{i+1}/{len(jobs)} {time.time()-t0:.0f}s", flush=True)
                json.dump({"params": PARAMS, "sweep": SWEEP, "rows": res}, open(out / name, "w"))
    json.dump({"params": PARAMS, "sweep": SWEEP, "rows": res}, open(out / name, "w"))
    print("done", len(res), f"{time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
