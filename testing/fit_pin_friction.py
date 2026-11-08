"""Fit pin-joint friction from test 1: python testing/fit_pin_friction.py --csv data.csv"""
import argparse, csv, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default=str(HERE / "templates" / "pin_friction.csv"))
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.csv)))
    mu_s, mu_k, N = [], [], []
    for r in rows:
        n, R, rp = float(r["radial_load_N"]), float(r["pulley_radius_m"]), float(r["pin_radius_m"])
        mu_s.append(float(r["breakaway_force_N"]) * R / (n * rp)); mu_k.append(float(r["sliding_force_N"]) * R / (n * rp)); N.append(n)
    mu_s, mu_k, N = map(np.array, (mu_s, mu_k, N))
    # load dependence: mu = a N^b (polymers often show friction falling with load)
    b, lna = np.polyfit(np.log(N), np.log(mu_k), 1) if len(set(N)) > 1 else (0.0, np.log(mu_k.mean()))
    out = {"n": int(len(rows)), "mu_sliding_mean": float(mu_k.mean()), "mu_sliding_p05": float(np.percentile(mu_k, 5)),
           "mu_sliding_p95": float(np.percentile(mu_k, 95)), "mu_static_mean": float(mu_s.mean()),
           "mu_static_p95": float(np.percentile(mu_s, 95)), "static_over_sliding": float(np.mean(mu_s / mu_k)),
           "load_exponent": float(b), "source_csv": str(a.csv)}
    if any("example row" in (r.get("note") or "") for r in rows):
        out["warning"] = "template example rows: replace with real measurements"
    print(json.dumps(out, indent=1))
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "friction.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
