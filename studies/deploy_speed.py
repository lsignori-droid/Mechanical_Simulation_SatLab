"""Deployment duration studies.
(1) aligned, zero tumble: leftover swing vs deployment time for three designs.
(2) random release with tumble: capture and swing, fast (60 s) vs slow (3 h) deployment."""
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ggsim import config, sim
import boom_sizing as bs

def run(over):
    r = sim.run(config.load(overrides=over)); mt = r["metrics"]
    return {k: mt[k] for k in ("captured", "equilibrium", "tilt_max_deg", "pointing_fraction")}

def common(N, m):
    return {"pantograph.stages": N, "masses.tip_kg": m, "masses.tip_size_m": bs.tip_side(m), "deploy.enabled": True,
            "run.orbits": 8.0, "run.rtol": 1e-9, "run.atol": 1e-11, "run.output_step_s": 30.0, "run.max_step_s": 120.0}

def job(a):
    kind = a[0]
    if kind == "dur":
        _, N, m, dur = a
        o = common(N, m); o.update({"deploy.t_start_s": 60.0, "deploy.duration_s": dur})
        return {"kind": kind, "N": N, "m": m, "dur_s": dur, **run(o)}
    _, N, m, dur, rate, k, ic = a
    ypr, w, frac = ic
    o = common(N, m); o.update({"deploy.t_start_s": 60.0 + frac * 5554.0, "deploy.duration_s": dur,
                                "initial.euler321_deg": ypr, "initial.rates_rel_lvlh_degps": w,
                                "run.rtol": 1e-8, "run.atol": 1e-10, "run.output_step_s": 60.0, "run.max_step_s": 240.0})
    return {"kind": kind, "N": N, "m": m, "dur_s": dur, "rate": rate, "k": k, **run(o)}

if __name__ == "__main__":
    jobs = []
    for N, m in ((4, 0.3), (8, 0.5), (12, 0.3)):
        for d in (60, 900, 1800, 3600, 5400, 7200, 10800, 21600):
            jobs.append(("dur", N, m, d))
    for rate in (0.5, 1.0):
        ics = bs.draws(12, seed=23, fixed_rate=rate)
        for dur in (60, 10800):
            for k, ic in enumerate(ics):
                jobs.append(("mc", 8, 0.5, dur, rate, k, ic))
    with Pool(2) as p:
        res = p.map(job, jobs, chunksize=1)
    json.dump(res, open(Path(__file__).resolve().parent / "results" / "deploy_speed.json", "w"), indent=1)
    for r in res:
        if r["kind"] == "dur":
            print(r["N"], r["m"], r["dur_s"], round(r["tilt_max_deg"], 2), r["equilibrium"])
    from collections import defaultdict
    g = defaultdict(list)
    for r in res:
        if r["kind"] == "mc":
            g[(r["rate"], r["dur_s"])].append(r)
    for k, v in sorted(g.items()):
        c = [x["tilt_max_deg"] for x in v if x["captured"]]
        print(k, "cap", np.mean([x["captured"] for x in v]), "median swing", np.median(c) if c else None,
              "within10", np.mean([x["pointing_fraction"] for x in v]))
