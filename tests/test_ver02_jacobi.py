"""VER-02: with GG only, circular orbit, fixed shape and no damping, the Jacobi integral (eq. 11)
is conserved. The 30-day case is marked slow; the default suite runs 2 days."""
import numpy as np
import pytest

from ggsim import config, sim


def _run(days):
    cfg = config.load(overrides={
        "initial.euler321_deg": [3.0, 5.0, 3.0],
        "initial.rates_rel_lvlh_degps": [0.01, -0.01, 0.005],
        "run.orbits": days * 86400 / 5553.6,
        "run.output_step_s": 120.0,
        "run.max_step_s": 120.0,
    })
    return sim.run(cfg)["metrics"]


def test_ver02_jacobi_2days():
    m = _run(2)
    assert m["jacobi_drift_rel"] < 1e-6, m["jacobi_drift_rel"]


@pytest.mark.slow
def test_ver02_jacobi_30days():
    m = _run(30)
    assert m["jacobi_drift_rel"] < 1e-6, m["jacobi_drift_rel"]
