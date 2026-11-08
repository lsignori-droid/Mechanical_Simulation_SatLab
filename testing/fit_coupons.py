"""Fit PLA coupon results from test 3: python testing/fit_coupons.py --csv data.csv"""
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
K_LOWER = 2.3      # mean - 2.3 sd: roughly a B-basis value for 5-10 specimens (one-sided tolerance factor)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default=str(HERE / "templates" / "pla_coupons.csv"))
    ap.add_argument("--thickness_m", type=float, default=0.005)
    ap.add_argument("--hole_d_m", type=float, default=0.003)
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.csv)))
    g = defaultdict(list)
    for r in rows:
        g[r["test"]].append(float(r["value"]))
    out = {"source_csv": str(a.csv)}
    if "tensile" in g:
        t = np.array(g["tensile"]); out.update(uts_mean_MPa=float(t.mean()), uts_allow_MPa=float(t.mean() - K_LOWER * t.std(ddof=1)) if len(t) > 1 else float(t.min()), uts_n=len(t))
    if "flex_modulus" in g:
        e = np.array(g["flex_modulus"]); out.update(E_mean_GPa=float(e.mean()), E_lo_GPa=float(e.min()), E_hi_GPa=float(e.max()), E_n=len(e))
    if "bearing_load" in g:
        b = np.array(g["bearing_load"]); s = b / (a.thickness_m * a.hole_d_m) / 1e6
        out.update(bearing_strength_mean_MPa=float(s.mean()), bearing_allow_MPa=float(s.mean() - K_LOWER * s.std(ddof=1)) if len(s) > 1 else float(s.min()))
        if "uts_mean_MPa" in out:
            out["bearing_over_uts"] = float(out["bearing_allow_MPa"] / out["uts_allow_MPa"])
    if any("example" in (r.get("note") or "") for r in rows):
        out["warning"] = "template example rows: replace with real measurements"
    print(json.dumps(out, indent=1))
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "pla.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
