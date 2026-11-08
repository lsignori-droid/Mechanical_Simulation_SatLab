"""The independent Python twin (reference/deploylab_ref.py, one dense simultaneous Newton-Euler system)
must reproduce the JS engine's golden states: python -m pytest deploy_lab/tests/test_golden.py"""
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "reference"))
from deploylab_ref import accel, build, params  # noqa: E402

ROWS = json.loads((HERE / "golden_states.json").read_text())


def test_golden_states_match_python_twin():
    worst_add = worst_F = 0.0
    for r in ROWS:
        p = params(**r["p"])
        bodies = build(p)
        add, forces, _, _ = accel(math.radians(r["adeg"]), r["ad"], p, bodies, {"dir": -1.0}, iters=80)
        frictionless = r["case"].get("mu_pin", 0.3) == 0
        da = abs(add - r["add"]) / max(abs(add), 1e-9)
        Fmax = max(np.linalg.norm(v) for k, v in forces.items() if k not in ("NB", "ND"))
        dF = max(np.linalg.norm(np.array(r["F"][k]) - forces[k]) for k in r["F"] if k in forces) / Fmax
        tol = 1e-9 if frictionless else 1e-4
        assert da < tol, (r["case"], r["adeg"], da)
        assert dF < 10 * tol, (r["case"], r["adeg"], dF)
        worst_add, worst_F = max(worst_add, da), max(worst_F, dF)
    print(f"worst relative difference: alpha_ddot {worst_add:.1e}, pin force {worst_F:.1e}")
