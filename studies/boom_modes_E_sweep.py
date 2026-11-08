"""Boom vibration modes of the printed prototype across the PLA modulus band (v0.6).

Published 100%-infill PLA prints measured 1.2-2.5 GPa flexural modulus depending on raster direction, against
3.5 GPa on datasheets. The first modes, the 1 g sag and the latch shock all scale with it.
  python studies/boom_modes_E_sweep.py [--config config/prototype_assembly1.yaml]
"""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ggsim import config  # noqa: E402
from ggsim import config as C  # noqa: E402
from ggsim.flex import summary  # noqa: E402
from ggsim.massprops import MassModel  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--config", default=str(ROOT / "config" / "prototype_assembly1.yaml"))
    ap.add_argument("--E", default="1.2,1.8,2.5,3.5", help="moduli to sweep, GPa")
    a = ap.parse_args(argv)
    rows = []
    for E in [float(x) for x in a.E.split(",")]:
        C.MATERIAL_E["PLA"] = E * 1e9
        cfg = config.load(a.config)
        _, s = summary(cfg, MassModel(cfg), n_modes=4)
        row = {"E_GPa": E, "free_free_hz": [round(f, 3) for f, _ in s["free"]], "cantilever_hz": [round(f, 3) for f, _ in s["cantilever"]],
               "labels_free": [lab for _, lab in s["free"]]}
        rows.append(row)
        print(f"E {E:4.1f} GPa: cantilever {row['cantilever_hz']} Hz, free-free {row['free_free_hz']} Hz ({', '.join(row['labels_free'])})")
    out = ROOT / "studies" / "results" / "boom_modes_E_sweep.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rows, indent=1, default=str))
    print("saved", out)


if __name__ == "__main__":
    main()
