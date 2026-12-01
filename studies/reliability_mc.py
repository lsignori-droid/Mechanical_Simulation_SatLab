"""Monte Carlo with demonstrated reliability (v0.6).

Independent runs of one config with per-run random inputs; reports how many runs meet the pointing
requirement and the reliability that demonstrates at 95% confidence (59 failure-free runs = 95/95,
299 = 99/95). Every run's seed, residual dipole and the git commit are saved for reproducibility.

  python studies/reliability_mc.py config/prototype_assembly1.yaml --runs 59 --dipole 0.001 0.1
  python studies/reliability_mc.py config/prototype_assembly1.yaml --runs 59 --capture      # random start: inversions
  options: --space-weather low|mid|high|storm, --orbits 8, --jobs 4, --set key=value ...

Checkpoints: every finished run is appended to studies/results/checkpoints/<name>.jsonl straight away. If the
study is interrupted (sleep, shutdown, Ctrl-C), run the same command again and it skips the runs already done.
The checkpoint is only reused when the config, options and ggsim source are unchanged; otherwise it is set
aside and the study starts over. --fresh ignores it. A progress line is printed after every run.
"""
import argparse
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ggsim import config  # noqa: E402
from ggsim.reliability import lower_bound, runs_needed  # noqa: E402


def one(args):
    cfg, seed, capture = args
    from ggsim.sim import run
    c = json.loads(json.dumps(cfg))
    c["run"]["seed"] = int(seed)
    if capture:
        rng = np.random.default_rng(seed)
        # post-deployment state: tilt up to 40 deg in a random direction, any yaw, rates up to 0.1 deg/s
        c["initial"]["euler321_deg"] = [float(rng.uniform(0, 360)), float(rng.uniform(-40, 40)), float(180 + rng.uniform(-40, 40))]
        c["initial"]["rates_rel_lvlh_degps"] = [float(x) for x in rng.uniform(-0.1, 0.1, 3)]
    t0 = time.time()
    try:
        r = run(c)
        m = r["metrics"]
        return {"seed": int(seed), "ok": True, "compliant": bool(m.get("pointing_compliant")), "captured": bool(m.get("captured")),
                "inversions": int(m.get("inversions", 0)), "tilt_rms_deg": m.get("tilt_rms_deg"), "tilt_max_deg": m.get("tilt_max_deg"),
                "pointing_fraction": m.get("pointing_fraction"), "residual_dipole_Am2": r["meta"]["residual_dipole_Am2"],
                "initial": c["initial"], "seconds": time.time() - t0, "git": r["meta"]["git"], "git_dirty": r["meta"]["git_dirty"]}
    except Exception as e:  # a failed run is a failed run, not a crash of the study
        return {"seed": int(seed), "ok": False, "error": str(e)}


def study_key(cfg, a):
    """Fingerprint of everything that changes a run's result: config, options and the ggsim source code."""
    h = hashlib.sha256(json.dumps(cfg, sort_keys=True, default=str).encode())
    h.update(json.dumps([a.capture, a.dipole, a.space_weather, a.orbits, a.set]).encode())
    for f in sorted((ROOT / "src" / "ggsim").glob("*.py")):
        h.update(f.read_bytes())
    return h.hexdigest()[:16]


def load_checkpoint(path, key):
    """Finished runs from an earlier, interrupted attempt with the same key; {} if none or if it does not match."""
    if not path.exists():
        return {}
    done, head = {}, None
    for line in path.read_text().splitlines():
        try:
            row = json.loads(line)
        except json.JSONDecodeError:
            continue  # a line cut short by a power loss
        if head is None:
            head = row
            continue
        if row.get("ok"):
            done[row["seed"]] = row
    if not head or head.get("key") != key:
        old = path.with_suffix(f".stale-{time.strftime('%Y%m%d-%H%M%S')}.jsonl")
        path.rename(old)
        print(f"checkpoint {path.name} was made with a different config or code; moved to {old.name}, starting over", file=sys.stderr)
        return {}
    return done


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("config")
    ap.add_argument("--runs", type=int, default=59)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--orbits", type=float, default=None)
    ap.add_argument("--dipole", nargs=2, type=float, default=None, metavar=("MIN", "MAX"), help="residual dipole range, A m^2")
    ap.add_argument("--space-weather", default=None)
    ap.add_argument("--capture", action="store_true", help="random post-deployment attitude and rates")
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--set", action="append", default=[])
    ap.add_argument("--out", default=None)
    ap.add_argument("--fresh", action="store_true", help="ignore any checkpoint and start over")
    a = ap.parse_args(argv)
    if a.jobs <= 0:
        a.jobs = max(1, (os.cpu_count() or 2) - 1)
    cfg = config.load(a.config, config.parse_set(a.set) if a.set else None)
    if a.orbits:
        cfg["run"]["orbits"] = a.orbits
    if a.dipole:
        cfg["environment"]["residual_dipole_dist"] = {"min_Am2": a.dipole[0], "max_Am2": a.dipole[1]}
    if a.space_weather:
        cfg["environment"]["space_weather"] = a.space_weather
    seeds = list(range(a.seed0, a.seed0 + a.runs))
    out = Path(a.out) if a.out else ROOT / "studies" / "results" / f"reliability_{Path(a.config).stem}_{'capture' if a.capture else 'dipole' if a.dipole else 'mc'}.json"
    ck = out.parent / "checkpoints" / (out.stem + ".jsonl")
    ck.parent.mkdir(parents=True, exist_ok=True)
    key = study_key(cfg, a)
    if a.fresh and ck.exists():
        ck.rename(ck.with_suffix(f".old-{time.strftime('%Y%m%d-%H%M%S')}.jsonl"))
    done = load_checkpoint(ck, key)
    done = {s: r for s, r in done.items() if s in seeds}
    if not ck.exists():
        ck.write_text(json.dumps({"key": key, "config": a.config, "started": time.strftime("%Y-%m-%d %H:%M")}) + "\n")
    todo = [s for s in seeds if s not in done]
    label = out.stem.replace("reliability_", "")
    print(f"{label}: {len(done)} of {len(seeds)} runs already done (checkpoint), {len(todo)} to go, {a.jobs} at a time", file=sys.stderr, flush=True)
    t0 = time.time()
    fresh = []
    if todo:
        with ProcessPoolExecutor(a.jobs) as ex, open(ck, "a") as fh:
            futs = [ex.submit(one, (cfg, s, a.capture)) for s in todo]
            for f in as_completed(futs):
                r = f.result()
                fh.write(json.dumps(r) + "\n"); fh.flush(); os.fsync(fh.fileno())
                fresh.append(r); done[r["seed"]] = r
                k, el = len(fresh), (time.time() - t0) / 60
                left = el / k * (len(todo) - k)
                what = ("met pointing" if r.get("compliant") else "MISSED pointing") if r["ok"] else "ERROR " + r.get("error", "")[:80]
                tilt = f", tilt rms {r['tilt_rms_deg']:.1f} deg" if r.get("tilt_rms_deg") is not None else ""
                print(f"  [{len(done)}/{len(seeds)}] seed {r['seed']}: {what}{tilt}  ({el:.0f} min so far, about {left:.0f} min left)",
                      file=sys.stderr, flush=True)
    rows = [done[s] for s in seeds]
    n = len(rows)
    ok = [r for r in rows if r["ok"]]
    comp = sum(r["compliant"] for r in ok)
    capd = sum(r["captured"] for r in ok)
    inv = sum(1 for r in ok if r["inversions"] > 0)
    tilt = np.array([r["tilt_rms_deg"] for r in ok if r["tilt_rms_deg"] is not None])
    summ = {"config": a.config, "runs": n, "errors": n - len(ok), "compliant": comp, "captured": capd, "runs_with_inversion": inv,
            "reliability_95_compliant": lower_bound(n, comp), "reliability_95_captured": lower_bound(n, capd),
            "runs_needed_99": runs_needed(0.99), "tilt_rms_deg_median": float(np.median(tilt)) if len(tilt) else None,
            "tilt_rms_deg_p95": float(np.percentile(tilt, 95)) if len(tilt) else None,
            "options": {"dipole": a.dipole, "space_weather": cfg["environment"].get("space_weather"), "capture": a.capture,
                        "orbits": cfg["run"]["orbits"], "set": a.set}, "minutes": (time.time() - t0) / 60,
            "resumed_runs": n - len(fresh), "study_key": key}
    print(json.dumps(summ, indent=1))
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"summary": summ, "runs": rows}, indent=1))
    print("saved", out)


if __name__ == "__main__":
    main()
