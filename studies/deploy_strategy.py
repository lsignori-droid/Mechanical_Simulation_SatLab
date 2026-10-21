"""Deterministic study: perfectly aligned, zero tumble (relative to LVLH) release.
(a) deployment duration sweep; (b) pitch pre-spin so the deployed boom co-rotates with the orbit."""
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ggsim import config, sim
from ggsim.massprops import MassModel
from ggsim.orbit import CircularOrbit

def tip_side(m): return (m / 8500.0) ** (1 / 3)

def cfg_for(N, m, dur, spin_frac, tilt0=0.0):
    base = {"pantograph.stages": N, "masses.tip_kg": m, "masses.tip_size_m": tip_side(m)}
    mm = MassModel(config.load(overrides=base))
    ratio = mm.props(mm.a_final).I[1, 1] / mm.props(mm.a_stow).I[1, 1]
    n = CircularOrbit(400, 51.6).n
    # rate relative to LVLH about body y that makes the inertial pitch rate = ratio * (orbit rate) before deploy
    wy_rel = -np.degrees(n) * (ratio - 1.0) * spin_frac
    base.update({"deploy.enabled": True, "deploy.t_start_s": 60.0, "deploy.duration_s": dur,
                 "initial.euler321_deg": [0.0, tilt0, 0.0], "initial.rates_rel_lvlh_degps": [0.0, wy_rel, 0.0],
                 "run.orbits": 8.0, "run.rtol": 1e-9, "run.atol": 1e-11, "run.output_step_s": 30.0, "run.max_step_s": 120.0})
    return config.load(overrides=base), ratio, wy_rel

def one(a):
    N, m, dur, frac = a
    cfg, ratio, wy = cfg_for(N, m, dur, frac)
    r = sim.run(cfg); mt = r["metrics"]
    return {"N": N, "m": m, "dur_s": dur, "spin_frac": frac, "prespin_degps": wy, "ratio": ratio,
            "captured": mt["captured"], "equilibrium": mt["equilibrium"], "tilt_max": mt["tilt_max_deg"], "frac10": mt["pointing_fraction"]}

if __name__ == "__main__":
    jobs = [(8, 0.5, d, 0.0) for d in (60, 600, 1800, 3600, 3 * 3600, 6 * 3600, 12 * 3600)]
    jobs += [(8, 0.5, 60, f) for f in (0.25, 0.5, 0.75, 0.9, 1.0, 1.1)]
    jobs += [(N, 0.5, 60, 1.0) for N in (4, 6, 10, 12)] + [(N, 0.5, 60, 0.0) for N in (4, 6, 10, 12)]
    with Pool(2) as p:
        res = p.map(one, jobs)
    out = Path(__file__).resolve().parent / "results" / "deploy_strategy.json"
    json.dump(res, open(out, "w"), indent=1)
    for r in res: print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
