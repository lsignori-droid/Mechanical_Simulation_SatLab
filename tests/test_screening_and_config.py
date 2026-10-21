import numpy as np
import pytest

from ggsim import config, packaging, screening, structures
from ggsim.massprops import MassModel


def test_stowed_inertia_uses_component_positions():
    c = screening.capture_simple(400.0)
    assert c["ratio"] == pytest.approx(24.3, abs=0.1)          # Rev B quoted 26.1 (homogeneous box)
    assert c["max_predeploy_rate_degps"] == pytest.approx(2.71, abs=0.02)


def test_max_stow_angle_is_contact_condition():
    l, w, cl = 0.09, 0.006, 0.0005
    a = packaging.max_stow_angle(l, w, cl)
    assert l * np.cos(a) * np.sin(a) == pytest.approx(w + cl, rel=1e-12)


def test_structural_checks_scale_linearly_with_load():
    cfg1 = config.load(overrides={"structures.design_tip_load_N": 1.0})
    cfg2 = config.load(overrides={"structures.design_tip_load_N": 2.0})
    s1 = structures.screen(cfg1, MassModel(cfg1), 3e-4, 60.0)
    s2 = structures.screen(cfg2, MassModel(cfg2), 3e-4, 60.0)
    assert s2["checks"]["STR-02_link_stress_MPa"]["value"] == pytest.approx(2 * s1["checks"]["STR-02_link_stress_MPa"]["value"])
    assert s1["max_equivalent_tip_load_N"] == pytest.approx(s2["max_equivalent_tip_load_N"])


def test_config_rejects_unknown_and_unbuilt_features():
    with pytest.raises(KeyError):
        config.load(overrides={"orbit.altitude": 500})
    assert config.load(overrides={"torques.srp": True})["torques"]["srp"] is True    # built in v0.5
    with pytest.raises(NotImplementedError):
        config.load(overrides={"deploy.enabled": True, "deploy.mode": "actuator"})


def test_equilibrium_is_an_equilibrium():
    from ggsim import sim
    res = sim.run(config.load(overrides={"run.orbits": 2.0}))
    assert res["metrics"]["tilt_max_deg"] < 1e-4   # integrator noise only
