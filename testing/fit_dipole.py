"""Fit the spacecraft dipole from test 4 (least squares, point-dipole model): python testing/fit_dipole.py --csv data.csv"""
import argparse, csv, json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
K = 1e-7      # mu0 / (4 pi)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", default=str(HERE / "templates" / "dipole.csv"))
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.csv)))
    A, b = [], []
    for r in rows:
        d = float(r["distance_m"]); u = np.array([float(r["ux"]), float(r["uy"]), float(r["uz"])]); u /= np.linalg.norm(u)
        G = K / d**3 * (3 * np.outer(u, u) - np.eye(3))       # B = G m
        A.append(G); b.append(np.array([float(r["dBx_nT"]), float(r["dBy_nT"]), float(r["dBz_nT"])]) * 1e-9)
    A, b = np.vstack(A), np.concatenate(b)
    m, res, *_ = np.linalg.lstsq(A, b, rcond=None)
    fit = A @ m
    out = {"dipole_Am2": m.tolist(), "magnitude_Am2": float(np.linalg.norm(m)),
           "rms_residual_nT": float(np.sqrt(np.mean((fit - b) ** 2)) * 1e9), "points": len(rows), "source_csv": str(a.csv)}
    if any("example" in (r.get("note") or "") for r in rows):
        out["warning"] = "template example rows: replace with real measurements"
    print(json.dumps(out, indent=1))
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "dipole.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
