"""ASME V&V 20 comparison of the Deployment Lab with filmed flat deployments (test 5).

  python testing/vv20_deployment.py --csv runs.csv
Uses testing/measured/friction.json and spring.json if present. Needs Node.js (runs deploy_lab/src/engine.js).
"""
import argparse, csv, json, subprocess, tempfile
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
RUNNER = HERE.parent / "deploy_lab" / "tools" / "run_cases.js"


def run_cases(cases):
    with tempfile.TemporaryDirectory() as td:
        i, o = Path(td) / "i.json", Path(td) / "o.json"
        i.write_text(json.dumps(cases))
        subprocess.run(["node", str(RUNNER), str(i), str(o)], check=True)
        return json.loads(o.read_text())


def base_over(run, fr, sp):
    mu = fr["mu_sliding_mean"] if fr else 0.30
    ratio = fr["static_over_sliding"] if fr else 1.15
    over = {"env": "ground_horizontal", "table_mu": float(run["table_mu"]), "spring_F": float(run["spring_F_mN"]) / 1e3,
            "mu_pin": mu, "mu_slot": mu, "mu_pin_s": mu * ratio, "mu_slot_s": mu * ratio, "spring_tol": 0.0, "t_deploy_max": 2000, "t_max": 2000}
    if sp:
        over["spring_curve"] = [[e / 1e3, f / 1e3] for e, f in sp["curve_in_mm_mN"]]
        over["spring_retract"] = 1.0
    return over


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--csv", default=str(HERE / "templates" / "deployment_runs.csv"))
    a = ap.parse_args(argv)
    fr = json.loads((HERE / "measured" / "friction.json").read_text()) if (HERE / "measured" / "friction.json").exists() else None
    sp = json.loads((HERE / "measured" / "spring.json").read_text()) if (HERE / "measured" / "spring.json").exists() else None
    runs = list(csv.DictReader(open(a.csv)))
    rows = []
    for r in runs:
        ov = base_over(r, fr, sp)
        mu_lo = fr["mu_sliding_p05"] if fr else 0.2
        mu_hi = fr["mu_sliding_p95"] if fr else 0.4
        lo = dict(ov, mu_pin=mu_lo, mu_slot=mu_lo, mu_pin_s=mu_lo * 1.15, mu_slot_s=mu_lo * 1.15)
        hi = dict(ov, mu_pin=mu_hi, mu_slot=mu_hi, mu_pin_s=mu_hi * 1.15, mu_slot_s=mu_hi * 1.15)
        S, Slo, Shi = run_cases([{"over": ov}, {"over": lo}, {"over": hi}])
        D_t, D_v = float(r["deploy_time_s"]), float(r["latch_speed_cm_s"]) / 100
        fps = float(r["fps"])
        out = {"run": r["run_id"]}
        for key, Dv, Ud in (("deploy_time_s", D_t, 1.0 / fps), ("latch_speed_m_s", D_v, 0.05 * D_v)):
            sk = "t" if key.startswith("deploy") else "v"
            s, slo, shi = S[sk], Slo[sk], Shi[sk]
            if s is None:
                out[key] = {"S": None, "D": Dv, "note": "simulation did not latch"}
                continue
            U_in = abs((shi or s) - (slo or s)) / 2          # friction band as the input uncertainty
            U_num = 1e-4 * abs(s)                             # step-size study: < 0.01%
            U_val = float(np.sqrt(U_num**2 + U_in**2 + Ud**2))
            out[key] = {"S": s, "D": Dv, "E": s - Dv, "U_val": U_val, "agrees": bool(abs(s - Dv) <= U_val)}
        # back-fit friction to match the measured time
        mlo, mhi = 0.02, 0.9
        for _ in range(18):
            m = (mlo * mhi) ** 0.5
            t = run_cases([{"over": dict(ov, mu_pin=m, mu_slot=m, mu_pin_s=m * 1.15, mu_slot_s=m * 1.15)}])[0]["t"]
            if t is None or t > D_t:
                mhi = m
            else:
                mlo = m
        out["mu_effective"] = (mlo * mhi) ** 0.5
        rows.append(out)
        print(json.dumps(out))
    mus = [o["mu_effective"] for o in rows]
    summ = {"runs": len(rows), "mu_effective_mean": float(np.mean(mus)), "mu_effective_range": [float(min(mus)), float(max(mus))]}
    print(json.dumps(summ, indent=1))
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "vv20_deployment.json").write_text(json.dumps({"summary": summ, "runs": rows}, indent=1))


if __name__ == "__main__":
    main()
