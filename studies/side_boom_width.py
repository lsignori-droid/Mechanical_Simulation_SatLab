"""Plate width and top-section mass sweep for the side-plate boom (deployed, magnetorquer on).
Also a static torque budget at the aligned attitude. Writes results/side_boom_width.json."""
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import side_boom_study as sb
from ggsim import config, sim, frames as F
from ggsim.dynamics import Model

def one(a):
    alt, w, cap = a
    r = sb.one((alt, 0.0, True, True, {"plate_w": w, "cap": cap}))
    return r

def budget(alt, deployed, w):
    c = sb.case(alt, 0.0, deployed, False, plate_w=w); c["deploy"]["enabled"] = False
    m = Model(c); y = m.initial_state()
    # aligned boom-up attitude, 10 deg tilt in pitch for the GG restoring torque
    r_I, v_I = m.orbit.state(0.0); C_IL = F.lvlh_dcm(r_I, v_I)
    C_BL = F.euler321_to_C_BL(0.0, np.radians(10.0), np.pi)
    C_IB = C_IL @ C_BL.T
    s = m.shape(0.0)
    parts, _ = m.torque_parts(0.0, C_IB, y[4:], s)
    return {k: float(np.linalg.norm(v)) for k, v in parts.items()}

if __name__ == "__main__":
    jobs = [(alt, w, 0.40) for alt in (500, 600) for w in (0.01, 0.02, 0.05)] + [(500, 0.02, cap) for cap in (0.2, 0.6)]
    with Pool(2) as p:
        res = p.map(one, jobs, chunksize=1)
    bud = {}
    for alt in (400, 500, 600):
        for dep, w, lab in ((False, 0.10, "stowed"), (True, 0.10, "deployed, 10 cm plate"), (True, 0.02, "deployed, 2 cm rail")):
            bud[f"{alt}|{lab}"] = budget(alt, dep, w)
    json.dump({"runs": res, "budget": bud}, open(Path(__file__).resolve().parent / "results" / "side_boom_width.json", "w"))
    for r in res:
        print(r["alt"], r.get("plate_w"), r.get("cap"), "rms", round(r["tilt_rms_deg"], 1), "max", round(r["tilt_max_deg"], 1), "in10", round(r["pointing_fraction"], 2), r["equilibrium"])
    for k, v in bud.items(): print(k, {a: f"{b:.2e}" for a, b in v.items()})
