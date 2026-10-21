"""Side-plate (slide) geometry and P3 environment checks."""
import numpy as np

from ggsim import config, environment as env, sim
from ggsim.orbit import CircularOrbit


def test_slide_deployment_conserves_momentum():
    o = {"geometry.type": "slide", "torques.gravity_gradient": False, "deploy.enabled": True,
         "deploy.t_start_s": 0.0, "deploy.duration_s": 60.0, "initial.rates_rel_lvlh_degps": [0.8, -0.5, 0.6],
         "run.orbits": 0.02}
    res = sim.run(config.load(overrides=o))
    H = res["deploy"]["H_I"]
    assert np.max(np.linalg.norm(H - H[0], axis=1)) / np.linalg.norm(H[0]) < 1e-9


def test_dipole_field_magnitude_in_leo():
    o = CircularOrbit(500, 51.6)
    B = [np.linalg.norm(env.b_field_I(o.state(t)[0], t)) for t in np.linspace(0, o.period, 60)]
    assert 1.5e-5 < min(B) and max(B) < 5.5e-5


def test_magnetorquer_dipole_saturates_and_is_perpendicular_to_B():
    from ggsim.control import MagnetorquerPD
    c = config.load(overrides={"control.type": "magnetorquer_pd", "control.kp_orbit_mult": 50.0})
    ctl = MagnetorquerPD(c["control"], np.diag([0.04, 0.04, 0.004]), 1.1e-3)
    from ggsim import frames as F
    B = np.array([2e-5, -1e-5, 1.5e-5])
    m = ctl.dipole(F.euler321_to_C_BL(0.3, 0.4, 2.5), np.zeros(3), B)
    assert np.max(np.abs(m)) <= ctl.m_max + 1e-12
    assert abs(m @ B) / (np.linalg.norm(m) * np.linalg.norm(B)) < 1e-9
