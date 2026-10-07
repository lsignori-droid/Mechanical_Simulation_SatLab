"""Boom sizing study (gravity gradient dynamics + screening drag/packaging).

Sweeps: pantograph stage count N (sets boom length, 90 mm links, 10 deg final angle) x tip mass.
Averaged: random initial attitude (uniform), tumble rate (uniform direction, 0-3 deg/s), and
deployment start (uniform over one orbit), Rev C Table 6. The same random draws are reused at every
grid point (common random numbers) so differences come from the design, not the dice.

Run:  python studies/boom_sizing.py --samples 24 --workers 2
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
from ggsim import config, frames as F, sim  # noqa: E402
from ggsim.massprops import MassModel  # noqa: E402
from ggsim.orbit import CircularOrbit  # noqa: E402

TIP_DENSITY = 8500.0          # brass/tungsten-filled tip: cube side = (m/rho)^(1/3)
STAGES = [4, 6, 8, 10, 12, 14, 16]
TIPS = [0.10, 0.20, 0.30, 0.45, 0.60, 0.80]


def tip_side(m):
    return (m / TIP_DENSITY) ** (1 / 3)


def aligned_attitude(rng, cone_deg=20.0):
    """Boom (+Z_B) within cone_deg of the local vertical (either end), random spin about the boom."""
    th = np.arccos(rng.uniform(np.cos(np.radians(cone_deg)), 1.0)); ph = rng.uniform(0, 2 * np.pi)
    b = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]) * rng.choice([-1.0, 1.0])
    t = np.cross(b, [1.0, 0, 0]) if abs(b[0]) < 0.9 else np.cross(b, [0, 1.0, 0])
    x = t / np.linalg.norm(t); y = np.cross(b, x)
    psi = rng.uniform(0, 2 * np.pi)
    x, y = np.cos(psi) * x + np.sin(psi) * y, -np.sin(psi) * x + np.cos(psi) * y
    C_LB = np.column_stack([x, y, b])
    return np.degrees(F.C_BL_to_euler321(C_LB.T))


def draws(n, seed=7, fixed_rate=None, aligned=False):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        ypr = aligned_attitude(rng) if aligned else np.degrees(F.C_BL_to_euler321(F.q_to_dcm(q).T))
        d = rng.normal(size=3); d /= np.linalg.norm(d)
        mag = rng.uniform(0, 3.0)
        rate = d * (fixed_rate if fixed_rate is not None else mag)
        frac = rng.uniform(0, 1)
        out.append((ypr.tolist(), rate.tolist(), frac))
    return out


def case(N, m, ic, alt=400.0):
    ypr, rate, frac = ic
    P = CircularOrbit(alt, 51.6).period
    return config.load(overrides={
        "orbit.alt_km": alt, "pantograph.stages": N, "masses.tip_kg": m, "masses.tip_size_m": tip_side(m),
        "deploy.enabled": True, "deploy.t_start_s": 60.0 + frac * P, "deploy.duration_s": 60.0,
        "initial.euler321_deg": ypr, "initial.rates_rel_lvlh_degps": rate,
        "run.orbits": 8.0, "run.rtol": 1e-8, "run.atol": 1e-10, "run.output_step_s": 60.0, "run.max_step_s": 240.0,
    })


def one(args):
    N, m, k, ic = args
    r = sim.run(case(N, m, ic))
    mt = r["metrics"]
    return {"N": N, "m": m, "k": k, "captured": mt["captured"], "equilibrium": mt["equilibrium"],
            "tilt_max": mt["tilt_max_deg"], "tilt_rms": mt["tilt_rms_deg"], "frac10": mt["pointing_fraction"],
            "rate_before": mt["bus_rate_inertial_before_deploy_degps"], "rate_after": mt["bus_rate_inertial_after_deploy_degps"],
            "boom_m": mt["boom_beyond_face_m"], "mass": mt["total_mass_kg"]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", type=int, default=24)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--rate-study", action="store_true", help="sweep fixed tumble rate x stages at 0.30 kg tip")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.rate_study:
        a.out = a.out or str(Path(__file__).resolve().parent / "results" / "rate_study_mc.json")
        jobs = []
        for att in ("random", "aligned"):
            for rate in (0.25, 0.5, 1.0, 2.0):
                for k, ic in enumerate(draws(a.samples, seed=11, fixed_rate=rate, aligned=(att == "aligned"))):
                    for N in STAGES:
                        jobs.append((N, 0.30, f"{att}:{rate}:{k}", ic))
    else:
        a.out = a.out or str(Path(__file__).resolve().parent / "results" / "boom_sizing_mc.json")
        ics = draws(a.samples)
        jobs = [(N, m, k, ic) for N in STAGES for m in TIPS for k, ic in enumerate(ics)]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time(); res = []
    with Pool(a.workers) as pool:
        for i, r in enumerate(pool.imap_unordered(one, jobs, chunksize=2)):
            res.append(r)
            if (i + 1) % 50 == 0:
                print(f"{i+1}/{len(jobs)}  {time.time()-t0:.0f} s", flush=True)
                json.dump(res, open(a.out, "w"))
    json.dump(res, open(a.out, "w"))
    print("done", len(res), f"{time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
