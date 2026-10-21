"""VER-03: total angular momentum (eq. 8) is conserved through a prescribed deployment with no
external torque, including an off-center, misaligned mount and an offset base mass.
Also an energy check on the eq. 16 generalized force (actuator work = kinetic energy change)."""
import numpy as np
import pytest

from ggsim import config, sim
from ggsim.dynamics import Model, integrate

ASYM = {
    "torques.gravity_gradient": False,
    "deploy.enabled": True, "deploy.t_start_s": 0.0, "deploy.duration_s": 60.0,
    "pantograph.mount_offset_m": [0.006, -0.004], "pantograph.mount_tilt_deg": [1.5, -1.0],
    "bus.cm_offset_m": [0.003, -0.002, 0.001],
    "masses.base_kg": 0.05, "masses.base_position": "opposite_face",
    "initial.rates_rel_lvlh_degps": [1.0, -0.6, 0.8],
    "run.orbits": 0.02,
}


def test_ver03_momentum_conserved_asymmetric():
    res = sim.run(config.load(overrides=ASYM))
    H = res["deploy"]["H_I"]
    drift = np.max(np.linalg.norm(H - H[0], axis=1)) / np.linalg.norm(H[0])
    assert drift < 1e-9, drift


def test_ver03_formulation_detects_missing_hs():
    """Control: dropping h_s from eq. 10 must break conservation (proves the check has teeth)."""
    cfg = config.load(overrides=ASYM)
    m = Model(cfg)
    orig = m.shape

    def no_h(t):
        s = orig(t)
        s.h = np.zeros(3); s.hdot = np.zeros(3)
        return s
    m.shape = no_h
    t, Y = integrate(m, (0.0, 60.0), m.initial_state(), 0.3, 0.3, 1e-10, 1e-12)
    H = np.array([m.angular_momentum_inertial(ti, yi) for ti, yi in zip(t, Y)])
    # evaluate H with the true h_s to see the error the wrong model makes
    m.shape = orig
    H = np.array([m.angular_momentum_inertial(ti, yi) for ti, yi in zip(t, Y)])
    drift = np.max(np.linalg.norm(H - H[0], axis=1)) / np.linalg.norm(H[0])
    assert drift > 1e-6, drift


def test_rates_drop_by_inertia_ratio():
    over = dict(ASYM)
    over.update({"pantograph.mount_offset_m": [0, 0], "pantograph.mount_tilt_deg": [0, 0],
                 "bus.cm_offset_m": [0, 0, 0], "masses.base_kg": 0.0,
                 "initial.rates_rel_lvlh_degps": [0.0, 1.0, 0.0]})
    res = sim.run(config.load(overrides=over))
    m = res["model"]
    I0 = m.mm.props(m.mm.a_stow).I[1, 1]; I1 = m.mm.props(m.mm.a_final).I[1, 1]
    w0, w1 = res["metrics"]["bus_rate_inertial_before_deploy_degps"], res["metrics"]["bus_rate_inertial_after_deploy_degps"]
    assert w1 / w0 == pytest.approx(I0 / I1, rel=1e-3)


def test_actuator_work_equals_kinetic_energy_change():
    res = sim.run(config.load(overrides=ASYM))
    m = res["model"]; d = res["deploy"]
    t = d["t"]
    Yd = res["Y"][(res["t"] >= t[0]) & (res["t"] <= t[-1])]
    Q = np.array([m.generalized_force(ti, yi) for ti, yi in zip(t, Yd)])
    ad = np.array([m.profile(ti)[1] for ti in t])
    W = np.trapezoid(Q * ad, t)
    dT = m.kinetic_energy(t[-1], Yd[-1]) - m.kinetic_energy(t[0], Yd[0])
    assert W == pytest.approx(dT, rel=2e-3, abs=1e-12)
