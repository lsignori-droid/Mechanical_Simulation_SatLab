"""Export the prescribed-deployment mass-property history for an external check (v0.6).

MATLAB Aerospace Blockset "Spacecraft Dynamics" accepts mass, inertia and inertia rate as inputs
("Custom Variable"); Basilisk's prescribedMotionStateEffector takes the tip motion. Feeding the same history
to either and comparing the body-rate change with ggsim checks the variable-inertia terms (Idot, h).
  python studies/export_inertia_history.py [--config config/prototype_assembly1.yaml] [--duration 218]
Writes studies/results/inertia_history.csv: t, alpha, Ixx..Izz, Ixy, Ixz, Iyz, their rates, h (relative
angular momentum of the moving parts, B frame), CM.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ggsim import config  # noqa: E402
from ggsim.dynamics import Model  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default=str(ROOT / "config" / "prototype_assembly1.yaml"))
    ap.add_argument("--duration", type=float, default=218.0, help="deployment time, s (Deployment Lab nominal)")
    ap.add_argument("--n", type=int, default=400)
    a = ap.parse_args(argv)
    cfg = config.load(a.config)
    cfg["deploy"].update(enabled=True, t_start_s=0.0, duration_s=a.duration)
    cfg["orbit"]["model"] = "circular"
    m = Model(cfg)
    out = ROOT / "studies" / "results" / "inertia_history.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["t_s", "alpha_rad", "Ixx", "Iyy", "Izz", "Ixy", "Ixz", "Iyz", "dIxx", "dIyy", "dIzz", "dIxy", "dIxz", "dIyz",
                    "hx", "hy", "hz", "cm_x", "cm_y", "cm_z", "mass_kg"])
        for t in np.linspace(0, a.duration, a.n):
            s = m.shape(t)
            cm = m.mm.props(s.a).cm
            I, dI = s.I, s.Idot
            w.writerow([f"{t:.4f}", f"{s.a:.8f}"] + [f"{x:.9e}" for x in (I[0, 0], I[1, 1], I[2, 2], I[0, 1], I[0, 2], I[1, 2],
                                                                        dI[0, 0], dI[1, 1], dI[2, 2], dI[0, 1], dI[0, 2], dI[1, 2])]
                       + [f"{x:.9e}" for x in s.h] + [f"{x:.6f}" for x in cm] + [f"{m.mm.total_mass:.6f}"])
    print("wrote", out)


if __name__ == "__main__":
    main()
