"""Sobol sensitivity of the deployment (which inputs drive deploy time, latch speed and strength margin).

Runs the Deployment Lab engine (src/engine.js) through Node in parallel batches, so the numbers are the app's.
  python deploy_lab/studies/sobol_deploy.py --n 64 --jobs 4
Writes deploy_lab/studies/results/sobol_deploy.json and prints first-order (S1) and total (ST) indices.
Inputs and ranges (uniform):
  spring_scale  0.9-1.1 of a 13.6 mN rated spring (tolerance)
  mu            0.20-0.35 sliding friction, pins and slots together (static 15% higher)
  link_E_hi     1.2-3.5 GPa (PLA modulus band; sets the latch stop stiffness)
  top_kg        0.5-0.7 kg top section
  link_su       31.5-38.2 MPa PLA strength, weakest direction
"""
import argparse
import json
import math
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from SALib.analyze import sobol
from SALib.sample import sobol as sobol_sample

HERE = Path(__file__).resolve().parent
RUNNER = HERE.parent / "tools" / "run_cases.js"
PROBLEM = {
    "num_vars": 5,
    "names": ["spring_scale", "mu", "link_E_hi", "top_kg", "link_su"],
    "bounds": [[0.9, 1.1], [0.20, 0.35], [1.2e9, 3.5e9], [0.5, 0.7], [31.5e6, 38.2e6]],
}


def run_batch(rows):
    cases = []
    for s, mu, E, top, su in rows:
        over = {"spring_F": 0.0136, "mu_pin": mu, "mu_slot": mu, "mu_pin_s": 1.15 * mu, "mu_slot_s": 1.15 * mu,
                "link_mat": "Custom", "link_rho": 1240, "link_E": E, "link_E_lo": 1.2e9, "link_E_hi": E,
                "link_sy": su, "link_su": su, "top_kg": top}
        cases.append({"over": over, "Fscale": s})
    with tempfile.TemporaryDirectory() as td:
        i, o = Path(td) / "in.json", Path(td) / "out.json"
        i.write_text(json.dumps(cases))
        subprocess.run(["node", str(RUNNER), str(i), str(o)], check=True)
        return json.loads(o.read_text())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n", type=int, default=64, help="base sample size (power of 2); runs = n * (2 * vars + 2)")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--seed", type=int, default=2026)
    a = ap.parse_args(argv)
    X = sobol_sample.sample(PROBLEM, a.n, calc_second_order=True, seed=a.seed)
    chunks = np.array_split(X, max(1, a.jobs * 4))
    with ThreadPoolExecutor(a.jobs) as ex:
        res = [r for part in ex.map(run_batch, chunks) for r in part]
    T = 1000.0  # not deployed: count as a long time so the index still reflects it
    y = {
        "deploy_time_s": np.array([r["t"] if r["t"] else T for r in res]),
        "latch_speed_cm_s": np.array([(r["v"] or 0) * 100 for r in res]),
        "strength_margin": np.array([max(min(r["margin"], 5), -1) for r in res]),
    }
    out = {"n_runs": len(res), "seed": a.seed, "problem": PROBLEM, "indices": {}}
    print(f"{len(res)} simulations")
    for name, Y in y.items():
        Si = sobol.analyze(PROBLEM, Y, calc_second_order=True, seed=a.seed)
        out["indices"][name] = {k: dict(zip(PROBLEM["names"], np.round(Si[k], 4).tolist())) for k in ("S1", "ST", "S1_conf", "ST_conf")}
        print(f"\n{name}:  mean {Y.mean():.4g}, range {Y.min():.4g} to {Y.max():.4g}")
        for nm, s1, st in zip(PROBLEM["names"], Si["S1"], Si["ST"]):
            print(f"  {nm:13s} S1 {s1:6.3f}   ST {st:6.3f}")
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "sobol_deploy.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    main()
