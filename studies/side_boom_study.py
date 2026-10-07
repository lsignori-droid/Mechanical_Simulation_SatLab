"""Side-plate boom (team sketch, 6 Oct 2026): top section pushed up 18 cm by a 20 x 10 x 1 cm plate,
magnetorquer pointing, gravity gradient, drag and residual dipole. Writes results/side_boom.json."""
import json, sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ggsim import config, sim

P = 5553.6

def case(alt, yaw, deployed, mtq, case="nominal", cap=0.40, plate_w=0.10, plate_kg=0.15):
    o = {"geometry.type": "slide", "orbit.alt_km": alt, "torques.aero": True, "torques.magnetic": True,
         "environment.density_case": case, "slide.cap_kg": cap, "slide.plate_kg": plate_kg,
         "slide.plate_dims_m": [0.01, plate_w, 0.20], "slide.stroke_m": 0.18 if deployed else 0.0,
         "control.type": "magnetorquer_pd" if mtq else "none", "control.target": "boom_up", "control.target_yaw_deg": yaw,
         "deploy.enabled": deployed, "deploy.t_start_s": 600.0, "deploy.duration_s": 60.0,
         "initial.euler321_deg": [10 + yaw, 15, 195], "initial.rates_rel_lvlh_degps": [0.05, -0.05, 0.05],
         "outcomes.eval_delay_orbits": 3.0, "run.orbits": 8.0, "run.rtol": 1e-7, "run.atol": 1e-9,
         "run.output_step_s": 60.0, "run.max_step_s": 60.0}
    return config.load(overrides=o)

def one(a):
    t0 = time.time()
    r = sim.run(case(*a[:4], **a[4])); m = r["metrics"]
    tilt = np.degrees(r["hist"]["tilt"]); t = r["t"]
    keep = ("captured", "equilibrium", "tilt_max_deg", "tilt_rms_deg", "pointing_fraction", "magnetorquer_duty_mean",
            "torque_mean_gg_Nm", "torque_mean_aero_Nm", "torque_mean_residual_dipole_Nm", "torque_mean_magnetorquer_Nm",
            "total_mass_kg", "I_deployed_principal")
    return {"alt": a[0], "yaw": a[1], "deployed": a[2], "mtq": a[3], **a[4], **{k: m.get(k) for k in keep},
            "t_orbits": (t[::5] / P).tolist(), "tilt_deg": tilt[::5].tolist(), "secs": round(time.time() - t0, 1)}

if __name__ == "__main__":
    jobs = []
    for alt in (400, 500, 600):
        for yaw in (0.0, 90.0):
            for deployed in (False, True):
                for mtq in (False, True):
                    jobs.append((alt, yaw, deployed, mtq, {}))
    for case_ in ("low", "high"):
        for deployed in (False, True):
            jobs.append((500, 90.0, deployed, True, {"case": case_}))
    for w in (0.02, 0.05):
        jobs.append((400, 0.0, True, True, {"plate_w": w}))
        jobs.append((500, 0.0, True, True, {"plate_w": w}))
    with Pool(2) as p:
        res = p.map(one, jobs, chunksize=1)
    out = Path(__file__).resolve().parent / "results" / "side_boom.json"
    json.dump(res, open(out, "w"))
    for r in res:
        print(r["alt"], r["yaw"], r["deployed"], r["mtq"], {k: r[k] for k in ("case", "plate_w") if k in r},
              "rms", round(r["tilt_rms_deg"], 1), "max", round(r["tilt_max_deg"], 1), "in10", round(r["pointing_fraction"], 2),
              "duty", None if r["magnetorquer_duty_mean"] is None else round(r["magnetorquer_duty_mean"], 3), r["equilibrium"], r["secs"])
