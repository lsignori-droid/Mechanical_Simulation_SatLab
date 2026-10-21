"""v0.5: features merged from Mechanical_Simulation_SatLab (gg_sim.py, boom_sim.ipynb).

Solar radiation pressure with Earth shadow, an idealized viscous damper, a tip crossbar, the planar
pitch model with its static offset, and the disturbance budget."""
import copy

import numpy as np
import pytest

from ggsim import budget, config, environment as env, frames as F, linear
from ggsim.cli import main as cli_main
from ggsim.dynamics import Model
from ggsim.massprops import MassModel
from ggsim.orbit import CircularOrbit
from ggsim.torques import srp_box_forces

SIDE = {"orbit.alt_km": 550.0, "bus.mass_kg": 2.5, "bus.dims_m": [0.10, 0.10, 0.207], "bus.cm_offset_m": [0, 0, -0.01],
        "pantograph.stages": 12, "pantograph.link_len_m": 0.096, "pantograph.link_t_m": 0.0015,
        "pantograph.alpha_stow_deg": 79.998, "pantograph.mount": "custom", "pantograph.mount_z_m": -0.1065,
        "pantograph.mount_offset_m": [0.045, 0.0], "pantograph.plane_yaw_deg": 90.0, "pantograph.drag_area": "links",
        "masses.tip_kg": 0.6, "masses.tip_dims_m": [0.10, 0.10, 0.020], "masses.tip_offset_m": [-0.045, 0.0, 0.0],
        "environment.field_model": "dipole"}


def cfg_with(**kw):
    o = dict(SIDE)
    o.update({k.replace("__", "."): v for k, v in kw.items()})
    return config.load(overrides=o)


# ---- solar radiation pressure ----------------------------------------------------------------------
def test_srp_flat_plate_face_on_matches_formula():
    (c, Fb), = srp_box_forces([(np.zeros(3), np.array([1e-9, 2.0, 0.5]))], np.array([1.0, 0, 0]), 1.0, 0.6, 0.2)
    assert Fb == pytest.approx([-(1.0 * 1.0) * ((1 - 0.6) + 2 * (0.6 + 0.2 / 3)), 0, 0], rel=1e-12)
    assert c[0] == pytest.approx(0.5e-9)


def test_srp_black_plate_is_pure_absorption_and_oblique_cosine():
    s = np.array([np.cos(0.3), np.sin(0.3), 0.0])
    fs = srp_box_forces([(np.zeros(3), np.array([1e-9, 1.0, 1.0]))], s, 1.0, 0.0, 0.0)
    assert len(fs) == 2                           # +x face, and the +y face with ~zero area
    assert fs[0][1] == pytest.approx(-np.cos(0.3) * s, rel=1e-12)
    assert np.linalg.norm(fs[1][1]) < 1e-9


def test_sun_vector_unit_and_dated():
    for ep in ("2027-01-01", "2027-03-20T15:00", "2027-06-21"):
        assert np.linalg.norm(env.sun_I(0.0, ep)) == pytest.approx(1.0)
    assert env.sun_I(0.0, "2027-03-20T15:00") == pytest.approx([1.0, 0.0, 0.0], abs=0.01)   # March equinox
    assert env.sun_I(0.0, "2027-06-21")[2] == pytest.approx(np.sin(np.radians(23.44)), abs=0.002)  # June solstice
    assert env.sun_I(0.0, lambda_deg=90.0) == pytest.approx([0, np.cos(np.radians(23.439)), np.sin(np.radians(23.439))])


def test_shadow_cylinder():
    s = np.array([1.0, 0.0, 0.0])
    assert env.in_shadow(np.array([-7.0e6, 0.0, 0.0]), s)
    assert not env.in_shadow(np.array([7.0e6, 0.0, 0.0]), s)
    assert not env.in_shadow(np.array([-7.0e6, 6.5e6, 0.0]), s)


def test_srp_torque_off_by_default_zero_in_shadow_small_in_sun():
    assert "srp" not in Model(cfg_with()).torque_parts(0.0, np.eye(3), np.zeros(3), Model(cfg_with()).shape(0.0))[0]
    m = Model(cfg_with(torques__srp=True, environment__sun_lambda_deg=0.0))
    s = m.shape(0.0)
    found = {"lit": False, "dark": False}
    for t in np.linspace(0.0, m.orbit.period, 97):
        r_I, _ = m.orbit.state(t)
        T = m.torque_parts(t, np.eye(3), np.zeros(3), s)[0]["srp"]
        dark = env.in_shadow(r_I, env.sun_I(t, lambda_deg=0.0))
        if dark:
            assert np.all(T == 0.0); found["dark"] = True
        else:
            assert 0.0 < np.linalg.norm(T) < 1e-7; found["lit"] = True
    assert found["lit"] and found["dark"]


def test_srp_reflectivity_validation():
    with pytest.raises(ValueError):
        cfg_with(environment__srp_specular=0.9, environment__srp_diffuse=0.2)


# ---- viscous damper ------------------------------------------------------------------------------
def test_viscous_damper_torque_opposes_rate_relative_to_lvlh():
    m = Model(cfg_with(control__type="viscous", control__damping_Nms=2e-3))
    s = m.shape(0.0)
    r_I, v_I = m.orbit.state(0.0)
    C_IB = F.lvlh_dcm(r_I, v_I)                   # body aligned with LVLH
    w_lvlh = np.array([0.0, -m.orbit.n, 0.0])
    assert np.allclose(m.torque_parts(0.0, C_IB, w_lvlh, s)[0]["damper"], 0.0, atol=1e-18)
    dw = np.array([1e-3, -2e-3, 3e-3])
    assert m.torque_parts(0.0, C_IB, w_lvlh + dw, s)[0]["damper"] == pytest.approx(-2e-3 * dw, rel=1e-9)
    assert m.field is None and m.ctrl is None     # no magnetorquer, no field needed without magnetic torque


def test_viscous_damper_removes_libration_energy():
    base = dict(control__type="viscous", control__damping_Nms=5e-3, torques__aero=False, torques__magnetic=False,
                initial__euler321_deg=[0.0, 8.0, 0.0], run__orbits=3.0, run__rtol=1e-8, run__atol=1e-10)
    from ggsim import sim
    r = sim.run(cfg_with(**base))
    tilt = np.degrees(r["hist"]["tilt"])
    n = len(tilt)
    assert tilt[-n // 4:].max() < 0.5 * tilt[: n // 4].max()


# ---- tip crossbar --------------------------------------------------------------------------------
def test_crossbar_adds_m_s2_to_the_two_other_axes_only():
    s = 0.12
    P0 = MassModel(cfg_with()).props(np.radians(10.0))
    m1 = MassModel(cfg_with(masses__tip_spread_m=s, masses__tip_spread_axis="x"))
    P1 = m1.props(np.radians(10.0))
    assert P1.mass == pytest.approx(P0.mass) and P1.cm == pytest.approx(P0.cm)
    dI = P1.I - P0.I
    assert dI == pytest.approx(np.diag([0.0, 0.6 * s * s, 0.6 * s * s]), abs=1e-12)
    # the crossbar's drag box spans both halves
    assert m1.drag_boxes(np.radians(10.0))[1][1] == pytest.approx([0.10 + 2 * s, 0.10, 0.020])


def test_crossbar_gives_yaw_stiffness():
    I0 = MassModel(cfg_with()).props(np.radians(10.0)).I
    I1 = MassModel(cfg_with(masses__tip_spread_m=0.15)).props(np.radians(10.0)).I
    assert linear.sigmas(I1)[2] > 10 * linear.sigmas(I0)[2]


def test_crossbar_refused_with_flex_or_slide():
    with pytest.raises(NotImplementedError):
        cfg_with(masses__tip_spread_m=0.1, flex__enabled=True)
    with pytest.raises(KeyError):
        cfg_with(masses__tip_spread_axis="z")


# ---- planar pitch model and static offset ----------------------------------------------------------
def test_pitch_1dof_period_matches_linear_frequency():
    I = MassModel(cfg_with()).props(np.radians(10.0)).I
    n = CircularOrbit(550.0, 51.6).n
    r = linear.pitch_1dof(I, n, theta0_deg=0.5, t_end=4 * 3600.0, dt_out=5.0)
    th, t = r["theta"], r["t"]
    zc = np.where((th[:-1] > 0) & (th[1:] <= 0))[0]
    T_sim = np.diff(t[zc]).mean()
    wp, _ = linear.frequencies(I, n)
    assert T_sim == pytest.approx(2 * np.pi / wp, rel=2e-3)


def test_static_offset_matches_damped_steady_state():
    I = MassModel(cfg_with()).props(np.radians(10.0)).I
    n = CircularOrbit(550.0, 51.6).n
    T = 2e-7
    r = linear.pitch_1dof(I, n, theta0_deg=0.0, T_const=T, damping=5e-3, t_end=30 * 3600.0, dt_out=60.0)
    assert r["theta"][-1] == pytest.approx(linear.static_offset_deg(I, n, T), abs=0.02)
    assert np.isnan(linear.static_offset_deg(I, n, 2 * linear.gg_pitch_stiffness(I, n)))


# ---- disturbance budget ----------------------------------------------------------------------------
def test_budget_sources_and_ordering():
    b = budget.budget(cfg_with(**{"orbit.alt_km": 510.0}))
    S = b["sources"]
    assert all(v > 0 for v in S.values())
    assert S["aero (high density)"] > S["aero (nominal density)"]
    assert S["residual dipole"] > S["solar radiation pressure"]
    assert 20e-6 < b["B_max_T"] < 60e-6
    assert b["sum_tilt_deg"] > max(v for k, v in b["tilt_deg"].items() if k != "aero (high density)")


def test_budget_cli(capsys):
    cli_main(["budget", "--set", "environment.field_model=dipole"])
    out = capsys.readouterr().out
    assert "disturbance budget" in out and "residual dipole" in out
