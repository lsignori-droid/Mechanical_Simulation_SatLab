"""Fast unit checks for the findings of the 7 Oct 2026 diagnostic campaign (v0.4 fixes).
Each test names the diagnostic it guards. The full campaign is diagnostics/run_diagnostics.py."""
import copy

import numpy as np
import pytest

from ggsim import config, environment as env, flex, frames as F, linear, packaging, screening, structures
from ggsim.control import MagnetorquerPD
from ggsim.massprops import MassModel
from ggsim.orbit import CircularOrbit

SIDE = {"orbit.alt_km": 550.0, "bus.mass_kg": 2.5, "bus.dims_m": [0.10, 0.10, 0.207], "bus.cm_offset_m": [0, 0, -0.01],
        "pantograph.stages": 12, "pantograph.link_len_m": 0.096, "pantograph.link_t_m": 0.0015,
        "pantograph.alpha_stow_deg": 79.998, "pantograph.mount": "custom", "pantograph.mount_z_m": -0.1065,
        "pantograph.mount_offset_m": [0.045, 0.0], "pantograph.plane_yaw_deg": 90.0, "pantograph.drag_area": "links",
        "masses.tip_kg": 0.6, "masses.tip_dims_m": [0.10, 0.10, 0.020], "masses.tip_offset_m": [-0.045, 0.0, 0.0]}


def test_C15_screening_tilt_is_pitch_equilibrium():
    for x in (0.05, 0.2, 0.4, 0.49):
        assert screening.tilt_deg(x, 1.0) == pytest.approx(0.5 * np.degrees(np.arcsin(2 * x)), abs=1e-12)
    assert np.isnan(screening.tilt_deg(0.5, 1.0)) and np.isnan(screening.tilt_deg(0.73, 1.0))


def test_E10_E11_linear_principal_axes_and_unstable_nan():
    I = np.diag([0.5564, 0.5563, 0.0053])                       # Ixx slightly above Iyy (side-mounted boom)
    assert linear.stability(I)["region"] == "Lagrange"
    R = F.rot(2, 0.3); Ir = R @ np.diag([0.4, 0.5, 0.1]) @ R.T     # products of inertia
    assert linear.frequencies(Ir, 1e-3)[0] == pytest.approx(linear.frequencies(np.diag([0.4, 0.5, 0.1]), 1e-3)[0])
    wp, wry = linear.frequencies(np.diag([1.0, 0.5, 0.6]), 1e-3, axes="body")
    assert np.all(np.isnan(wry))


def test_E07_density_range():
    for h in (250, 510, 590, 950):
        assert env.density(h, "nominal") > 0
    for h in (200, 1000):
        with pytest.raises(ValueError):
            env.density(h, "nominal")
    assert env.density(400, "nominal") == pytest.approx(4.710e-12)          # v0.3 entries unchanged


def test_B04_B05_field_models():
    c = config.load()["environment"]
    assert c["field_model"] == "igrf" and c["dipole_tilt_deg"] == pytest.approx(9.21)
    o = CircularOrbit(550, 51.6)
    f_igrf = env.make_field(c, o.r)
    for t in (0.0, 1234.0, 40000.0):
        r, _ = o.state(t)
        B, Bd = f_igrf(r, t), env.b_field_I(r, t)
        assert 15e-6 < np.linalg.norm(B) < 65e-6
        assert np.degrees(np.arccos(B @ Bd / np.linalg.norm(B) / np.linalg.norm(Bd))) < 40.0


def test_B07_corotating_wind_matches_cross_product():
    o = CircularOrbit(510, 51.6); r, v = o.state(777.0)
    assert np.allclose(env.wind_I(r, v), v - np.cross([0.0, 0.0, env.WE], r), rtol=0, atol=1e-9)


def test_B10_residual_dipole_default_is_requirement():
    assert config.load()["environment"]["residual_dipole_Am2"][0] == pytest.approx(0.01)


def test_B13_dipole_compensation_cancels_residual_torque():
    cfg = config.load(); mm = MassModel(cfg); n = CircularOrbit(550, 51.6).n
    c = {**cfg["control"], "m_max_Am2": 1e9, "dipole_comp_Am2": [0.1, 0.0, 0.0]}
    ctrl = MagnetorquerPD(c, mm.props(mm.a_final).I, n)
    ctrl0 = MagnetorquerPD({**c, "dipole_comp_Am2": [0, 0, 0]}, mm.props(mm.a_final).I, n)
    B = np.array([1e-5, 2e-5, -3e-5]); C = np.eye(3); w = np.array([1e-4, 0, 0])
    assert np.allclose(ctrl.dipole(C, w, B) + np.array([0.1, 0, 0]), ctrl0.dipole(C, w, B))


def test_E12_energy_metric_none_with_other_torques():
    from ggsim import sim
    cfg = config.load(overrides={"torques.aero": True, "run.orbits": 1.5, "outcomes.eval_delay_orbits": 0.5,
                                 "initial.euler321_deg": [0, 2, 1]})
    assert sim.run(cfg)["metrics"]["energy_guarantees_capture"] is None


def test_E13_packaging_uses_footprint():
    cfg = config.load(overrides=SIDE)
    pk = packaging.check(cfg, MassModel(cfg))
    assert pk["tip_fits_xy_m"]["value"] == pytest.approx(0.10)


def test_C14_structures_include_vertical_reaction():
    cfg = config.load(overrides=SIDE); mm = MassModel(cfg)
    st = structures.screen(cfg, mm, 1e-3, 1e4)
    P, a = st["design_tip_load_N"], mm.a_final
    Fs = mm.pg.static_squeeze_force(a, P)
    assert st["cases"]["deployed"]["link_axial_N"] == pytest.approx(Fs * np.sin(a) + 0.5 * P * np.cos(a))
    assert st["STR-05_assumed_deploy_time_s"] == 1e4


def test_C13_latch_field_respects_fe_pins():
    cfg = config.load(overrides=SIDE); fe = flex.PantographFE(cfg, MassModel(cfg))
    v = flex.latch_field(fe, 0.01)
    rf, tf = fe.links[0][0][0], fe.links[2 * (fe.N - 1)][0][-1]
    assert np.linalg.norm(v[6 * rf:6 * rf + 3]) < 1e-12
    assert np.allclose(v[6 * fe.top:6 * fe.top + 3], v[6 * tf:6 * tf + 3], atol=1e-12)


def test_F21_joint_stiffness_zero_is_honored_and_flush_root_follows_bus_box():
    cfg = config.load(overrides={**SIDE, "flex.joint_k_rock_Nmprad": 0.0})
    assert flex.PantographFE(cfg, MassModel(cfg)).k_rock == 0.0
    a, b = config.load(overrides={"bus.cm_offset_m": [0, 0, 0.01]}), config.load()
    assert MassModel(a).root[2] - MassModel(b).root[2] == pytest.approx(0.01)


@pytest.mark.parametrize("over", [{"control.target": "boom-up"}, {"control.law": "fullx"}, {"environment.field_model": "wmm"},
                                  {"outcomes.required_end": "up"}, {"deploy.enabled": True, "deploy.duration_s": 0.0},
                                  {"geometry.type": "slide", "bus.mass_kg": 9.0}, {"flex.n_modes": 2, "flex.init_eta": [0, 0, 0]}])
def test_E06_config_rejects(over):
    with pytest.raises((KeyError, ValueError)):
        config.load(overrides=over)


def test_E16_compliance_requires_commanded_end():
    from ggsim import sim
    from ggsim.outcomes import metrics
    cfg = config.load(overrides={"initial.euler321_deg": [0, 2, 1], "run.orbits": 2.0})
    r = sim.run(cfg)
    assert r["metrics"]["equilibrium"] == "tip_nadir" and r["metrics"]["pointing_compliant"]
    c2 = copy.deepcopy(cfg); c2["control"]["type"] = "magnetorquer_pd"
    assert not metrics(r["model"], r["t"], r["Y"], r["hist"], c2)["pointing_compliant"]


def test_A07_A10_rerun_regressions():
    """The v0.4 rerun caught two regressions from the linear.py change; these guard them."""
    wp, wry = linear.frequencies(np.diag([1.0, 1.0, 1e-9]), 1.0)          # thin rod: pitch sqrt(3) n, roll 2 n, yaw neutral
    assert wp == pytest.approx(np.sqrt(3)) and wry[1] == pytest.approx(2.0, rel=1e-6) and wry[0] == pytest.approx(0.0, abs=1e-3)
    st = linear.stability(np.diag([1.0, 0.8, 1.2]), axes="body")           # pitch unstable as mounted
    assert not st["pitch_stable"] and linear.stability(np.diag([1.0, 0.8, 1.2]))["region"] == "Lagrange"


def test_field_table_matches_direct_field():
    from ggsim.dynamics import Model
    cfg = config.load(overrides={**SIDE, "torques.magnetic": True, "run.orbits": 2.0})
    m = Model(cfg)
    for t in np.linspace(0, 2 * m.orbit.period, 37)[1:]:
        r, _ = m.orbit.state(t)
        assert np.linalg.norm(m.field(r, t) - m._Bfun(r, t)) < 1e-3 * np.linalg.norm(m._Bfun(r, t))
    cfg["environment"]["field_table_step_s"] = 0.0
    assert Model(cfg).field is Model(cfg)._Bfun or Model(cfg).field.__name__ == "b_field_I"
