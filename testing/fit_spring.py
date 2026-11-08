"""Fit the constant-force spring from test 2: python testing/fit_spring.py --csv data.csv"""
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default=str(HERE / "templates" / "spring_pull.csv"))
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.csv)))
    by = defaultdict(list)
    for r in rows:
        by[(r["spring_id"], r["direction"])].append((float(r["extension_mm"]), float(r["force_mN"])))
    grid = sorted({e for k, v in by.items() if k[1] == "in" for e, _ in v})
    curves_in = [np.interp(grid, *zip(*sorted(v))) for k, v in by.items() if k[1] == "in"]
    curves_out = [np.interp(grid, *zip(*sorted(v))) for k, v in by.items() if k[1] == "out"]
    cin = np.mean(curves_in, axis=0)
    plateau = cin[len(cin) // 3:]
    spread = (np.max([c[len(c) // 3:].mean() for c in curves_in]) - np.min([c[len(c) // 3:].mean() for c in curves_in])) / 2 / plateau.mean() if len(curves_in) > 1 else None
    hyst = float(np.mean(curves_in, axis=0)[len(cin) // 3:].mean() / np.mean(curves_out, axis=0)[len(cin) // 3:].mean()) if curves_out else None
    out = {"curve_in_mm_mN": [[float(e), float(f)] for e, f in zip(grid, cin)], "plateau_in_mN": float(plateau.mean()),
           "tolerance_frac": spread, "in_over_out": hyst, "springs": len(curves_in), "source_csv": str(a.csv)}
    if any("example" in (r.get("note") or "") for r in rows):
        out["warning"] = "template example rows: replace with real measurements"
    print(json.dumps(out, indent=1))
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "spring.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
