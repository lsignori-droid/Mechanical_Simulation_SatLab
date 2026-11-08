"""Recommended side-pocket design at the team's expected altitudes (510 to 590 km, 7 Oct 2026).

Design: 12 stages, 96 mm links, 4 mm stack, 2.5 kg main body, 0.6 kg top section (studies/side_pantograph.py).
Physics: gravity gradient, drag (NRLMSIS 2.1 nominal or high), IGRF-14 field, residual dipole,
magnetorquer PD (0.2 A m^2, kp 2n, kd 4n), boom up.

Because single runs are chaotic (diagnostic E02), every case is a spread: the nominal start plus three
randomly perturbed starts (Euler angles +-3 deg, rates +-0.02 deg/s, 1 sigma), each with the scissor
plane face-on and edge-on to the flow. v0.6: 30 starts x 2 yaws = 60 runs per case by default (--seeds), enough
for a 95%-confidence claim of 95% reliability with no failures; 8 runs (the v0.5 spread) only demonstrate 69%.

Residual-dipole cases: 0.01 A m^2 (proposed requirement), 0.05, 0.1 (flight-like, SNAP-1 / RAX-1),
and 0.1 with 80% of it cancelled by the controller (dipole known to 20%).

  python studies/altitude_510_590.py --workers 2      -> results/alt_510_590.json
  python studies/altitude_510_590.py --summary
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent / "src"))
import side_pantograph as SP  # noqa: E402
from ggsim import sim  # noqa: E402
from ggsim.reliability import lower_bound  # noqa: E402

DESIGN = dict(N=12, body=2.5, top=0.6, stack=4)
ALTS = [510.0, 550.0, 590.0]
DENSITY = ["nominal", "high"]
DIPOLE = {"0.01 (requirement)": (0.01, 0.0), "0.05": (0.05, 0.0), "0.1 (flight-like)": (0.1, 0.0),
          "0.1, 80% cancelled": (0.1, 0.08)}
SEEDS = list(range(30))
YAWS = [0.0, 90.0]
OUT = HERE / "results" / "alt_510_590.json"
# --req: what residual dipole the design needs (follow-up, 510 and 590 km only)
REQ = {"0 (none)": (0.0, 0.0), "0.005": (0.005, 0.0), "0.01 (requirement)": (0.01, 0.0), "0.02": (0.02, 0.0)}
OUT_REQ = HERE / "results" / "alt_510_590_dipole_req.json"


def one(job):
    alt, dens, dkey, seed, yaw = job
    cfg, _, _ = SP.build(DESIGN["N"], DESIGN["body"], DESIGN["top"], DESIGN["stack"], alt, yaw)
    res, comp = {**DIPOLE, **REQ}[dkey]
    cfg["environment"]["density_case"] = dens
    cfg["environment"]["residual_dipole_Am2"] = [res, 0.0, 0.0]
    cfg["control"]["dipole_comp_Am2"] = [comp, 0.0, 0.0]
    if seed:
        rng = np.random.default_rng(1000 + seed)
        cfg["initial"]["euler321_deg"] = (np.array(cfg["initial"]["euler321_deg"]) + rng.normal(0, 3.0, 3)).tolist()
        cfg["initial"]["rates_rel_lvlh_degps"] = (np.array(cfg["initial"]["rates_rel_lvlh_degps"]) + rng.normal(0, 0.02, 3)).tolist()
    t0 = time.time()
    m = sim.run(cfg)["metrics"]
    return {"alt": alt, "density": dens, "dipole": dkey, "seed": seed, "yaw": yaw,
            "tilt_rms": m["tilt_rms_deg"], "tilt_max": m["tilt_max_deg"], "frac10": m["pointing_fraction"],
            "compliant": m["pointing_compliant"], "captured": m["captured"], "equilibrium": m["equilibrium"],
            "duty": m.get("magnetorquer_duty_mean"), "secs": round(time.time() - t0, 1)}


def summary(rows):
    g = defaultdict(list)
    for r in rows:
        g[(r["alt"], r["density"], r["dipole"])].append(r)
    out = []
    for (alt, dens, dk), rs in sorted(g.items(), key=lambda kv: (kv[0][0], kv[0][1], list({**REQ, **DIPOLE}).index(kv[0][2]))):
        rms = np.array([r["tilt_rms"] for r in rs]); fr = np.array([r["frac10"] for r in rs])
        out.append({"alt": alt, "density": dens, "dipole": dk, "runs": len(rs),
                    "rms_median": float(np.median(rms)), "rms_min": float(rms.min()), "rms_max": float(rms.max()),
                    "frac10_min": float(fr.min()), "compliant": int(sum(r["compliant"] for r in rs)),
                    "duty_mean": float(np.mean([r["duty"] for r in rs])),
                    "reliability_95": lower_bound(len(rs), int(sum(r["compliant"] for r in rs)))})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--seeds", type=int, default=30, help="random starts per case (x2 yaws)")
    ap.add_argument("--req", action="store_true", help="residual-dipole requirement sweep at 510 and 590 km")
    a = ap.parse_args()
    global SEEDS
    SEEDS = list(range(a.seeds))
    out = OUT_REQ if a.req else OUT
    if a.summary:
        d = json.load(open(out))
        for s in d["summary"]:
            print(f"{s['alt']:.0f} km {s['density']:8s} {s['dipole']:20s} RMS median {s['rms_median']:5.2f} "
                  f"(range {s['rms_min']:.2f}-{s['rms_max']:.2f}) deg, worst time within 10 deg {s['frac10_min']:.0%}, "
                  f"compliant {s['compliant']}/{s['runs']}" + (f" (>= {s['reliability_95']:.0%} at 95% confidence)" if "reliability_95" in s else "") + f", duty {s['duty_mean']:.0%}")
        return
    if a.req:
        jobs = [(alt, dens, dk, seed, yaw) for alt in (510.0, 590.0) for dens in DENSITY for dk in REQ if dk != "0.01 (requirement)"
                for seed in SEEDS for yaw in YAWS]
    else:
        jobs = [(alt, dens, dk, seed, yaw) for alt in ALTS for dens in DENSITY for dk in DIPOLE for seed in SEEDS for yaw in YAWS]
    rows, t0 = [], time.time()
    with Pool(a.workers) as p:
        for i, r in enumerate(p.imap_unordered(one, jobs, chunksize=1)):
            rows.append(r)
            if (i + 1) % 16 == 0:
                print(f"{i+1}/{len(jobs)} {time.time()-t0:.0f}s", flush=True)
                json.dump({"design": DESIGN, "dipole_cases": DIPOLE, "rows": rows, "summary": summary(rows)}, open(out, "w"))
    json.dump({"design": DESIGN, "dipole_cases": DIPOLE, "rows": rows, "summary": summary(rows)}, open(out, "w"), indent=1)
    print("done", len(rows), f"{time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
