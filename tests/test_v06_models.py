"""v0.6 models: J2 orbit, NRLMSIS along the orbit, panel aero, residual-dipole draw, hysteresis rods,
thermal bending, inversion count, reliability bound, LGVI reference."""
import numpy as np
import pytest

from ggsim import config
from ggsim.orbit import CircularOrbit, PropagatedOrbit, make_orbit


def test_j2_node_regression_matches_secular_theory():
    o = PropagatedOrbit(550, 51.6, t_end_s=2 * 86400)
    r0, v0 = o.state(0.0); r1, v1 = o.state(2 * 86400.0)
    node = lambda r, v: np.degrees(np.arctan2(np.cross(r, v)[0], -np.cross(r, v)[1]))
    rate = (node(r1, v1) - node(r0, v0)) / 2.0
    assert rate == pytest.approx(o.node_rate_degpday(), rel=0.01)
    assert rate == pytest.approx(-4.6, abs=0.1)


def test_two_body_matches_circular_orbit():
    c = CircularOrbit(550, 51.6, 10, 20)
    p = make_orbit({"model": "two_body", "alt_km": 550, "inc_deg": 51.6, "raan_deg": 10, "u0_deg": 20}, 3 * c.period)
    for t in (0.0, 1234.5, 2.5 * c.period):
        assert np.allclose(c.state(t)[0], p.state(t)[0], atol=1.0)        # metres


def test_msis_density_varies_with_solar_activity():
    from ggsim.environment import msis_density_table
    o = CircularOrbit(550, 51.6)
    t = np.arange(0, o.period, 120.0)
    lo, _ = msis_density_table(o, t, "2027-06-01", 80, 80, 8)
    hi, alt = msis_density_table(o, t, "2027-06-01", 130, 130, 15)
    assert np.all(lo > 0) and hi.mean() > 2 * lo.mean()
    assert hi.max() / hi.min() > 2.0                     # day-night and latitude variation along one orbit
    assert 540 < alt.min() < alt.max() < 575             # geodetic altitude of a 550 km circular orbit


def test_panel_aero_flat_face_and_shadowing():
    from ggsim.aeropanel import PanelAero
    pa = PanelAero([([0, 0, 0], [1, 1, 1])], sigma=1.0)
    assert pa.force_coefficient(np.array([1.0, 0, 0]), 1.0) == pytest.approx(2 + np.sqrt(np.pi) / pa.s_w, rel=1e-9)
    pb = PanelAero([([0, 0, 0], [1, 1, 1]), ([2, 0, 0], [1, 1, 1])], sigma=1.0)
    assert pb.force_coefficient(np.array([1.0, 0, 0]), 1.0) == pytest.approx(pa.force_coefficient(np.array([1.0, 0, 0]), 1.0))
    # specular reflection (sigma = 0) doubles the normal momentum: Cd = 4 at normal incidence
    pc = PanelAero([([0, 0, 0], [1, 1, 1])], sigma=0.0)
    assert pc.force_coefficient(np.array([1.0, 0, 0]), 1.0) == pytest.approx(4.0, rel=1e-9)


def test_residual_dipole_draw_is_seeded_and_in_range():
    from ggsim.dynamics import Model
    def m(seed):
        c = config.load("config/side_pocket.yaml")
        c["environment"]["residual_dipole_dist"] = {"min_Am2": 0.001, "max_Am2": 0.1}
        c["run"]["seed"] = seed; c["run"]["orbits"] = 0.1
        return Model(c).m_res
    a, b, c2 = m(1), m(1), m(2)
    assert np.allclose(a, b) and not np.allclose(a, c2)
    assert 0.001 <= np.linalg.norm(a) <= 0.1


def test_hysteresis_loop_dissipates_and_saturates():
    from ggsim.hysteresis import loop
    _, B1, E1 = loop(12.0)
    _, B2, E2 = loop(200.0)
    assert E2 > E1 > 0                                     # larger excursion, more loss per cycle
    assert np.max(np.abs(B2)) < 0.025                      # below Bs
    assert np.max(np.abs(B1)) < 0.5 * np.max(np.abs(B2))   # minor loop well inside the major loop


def test_reliability_bound():
    from ggsim.reliability import lower_bound, runs_needed
    assert lower_bound(299, 299) == pytest.approx(0.99, abs=1e-3)
    assert lower_bound(8, 8) == pytest.approx(0.688, abs=1e-3)
    assert runs_needed(0.95) == 59 and runs_needed(0.99) == 299
    assert lower_bound(473, 472) == pytest.approx(0.99, abs=2e-3)


def test_lgvi_matches_dop853_and_conserves_jacobi():
    from ggsim import frames as F
    from ggsim.dynamics import Model, integrate
    from ggsim import lgvi
    c = config.load(None)
    c["initial"]["euler321_deg"] = [5.0, 10.0, 8.0]
    c["run"]["orbits"] = 3
    m = Model(c)
    y0 = m.initial_state()
    T = 3 * m.orbit.period
    t, Y = integrate(m, (0, T), y0, 60.0, 30.0, 1e-11, 1e-13)
    I = m.shape(0.0).I
    tl, Rl, wl = lgvi.integrate(I, F.q_to_dcm(y0[:4]), y0[4:7], m.orbit, T, 2.5)
    J0 = m.jacobi(0.0, y0, I)
    Jl = [m.jacobi(tt, np.concatenate([F.dcm_to_q(R), w]), I) for tt, R, w in zip(tl[::120], Rl[::120], wl[::120])]
    scale = m.orbit.n**2 * np.trace(I)
    assert max(abs(j - J0) for j in Jl) / scale < 1e-5       # bounded energy error (second order in h)
    # same attitude at the end (angle between the two C_IB)
    dR = F.q_to_dcm(Y[-1, :4]).T @ Rl[-1]
    ang = np.degrees(np.arccos(np.clip((np.trace(dR) - 1) / 2, -1, 1)))
    assert ang < 0.05


def test_inversions_counted():
    from ggsim.sim import run
    c = config.load(None)
    c["initial"]["euler321_deg"] = [0.0, 0.0, 0.0]
    c["run"]["orbits"] = 2; c["outcomes"]["eval_delay_orbits"] = 0.5
    m = run(c)["metrics"]
    assert m["inversions"] == 0 and m["inverted_fraction"] == 0.0
