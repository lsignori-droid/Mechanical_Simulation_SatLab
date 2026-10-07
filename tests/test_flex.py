"""VER-08 to VER-12: flexible pantograph boom (flex.py) and its coupling into the attitude equations.

VER-08  frame element: cantilevered uniform beam matches Euler-Bernoulli frequencies.
VER-09  FE mass, CM and inertia match the rigid MassModel of the same boom.
VER-10  hybrid-coordinate equations (hub constrained in rotation) reproduce the free-free modes exactly.
VER-11  modes carry no linear momentum; the coupled equations conserve angular momentum with no torque.
VER-12  quasi-static modal response equals the dynamic one when the forcing is slow.
"""
import numpy as np
import pytest
from scipy.linalg import eigh

from ggsim import config, flex, sim, frames as F
from ggsim.massprops import MassModel

SIDE = {  # 6-stage side-pocket boom, small enough for dense eigen-solves
    "bus.mass_kg": 2.5, "bus.dims_m": [0.10, 0.10, 0.207], "bus.cm_offset_m": [0.0, 0.0, -0.01],
    "pantograph.stages": 6, "pantograph.link_len_m": 0.096, "pantograph.link_t_m": 0.0015,
    "pantograph.alpha_stow_deg": 69.7, "pantograph.alpha_final_deg": 10.0, "pantograph.mount": "custom",
    "pantograph.mount_z_m": -0.1065, "pantograph.mount_offset_m": [0.045, 0.0], "pantograph.plane_yaw_deg": 90.0,
    "masses.tip_kg": 0.6, "masses.tip_dims_m": [0.1, 0.1, 0.02], "masses.tip_offset_m": [-0.045, 0.0, 0.0],
    "flex.elements_per_half_link": 1,
}


def test_ver08_cantilever_beam():
    E, rho, b, t, L, ne = 70e9, 2700.0, 0.01, 0.002, 1.0, 20
    A, Iy, Iz = b * t, b * t**3 / 12, t * b**3 / 12
    G = E / 2.66
    J = flex.rect_torsion_J(b, t)
    n = ne + 1
    K = np.zeros((6 * n, 6 * n)); M = np.zeros((6 * n, 6 * n))
    ke, me = flex.beam_stiffness(E, G, A, Iy, Iz, J, L / ne), flex.beam_mass(rho, A, Iy, Iz, L / ne)
    for e in range(ne):
        d = np.r_[6 * e:6 * e + 12]
        K[np.ix_(d, d)] += ke; M[np.ix_(d, d)] += me
    free = np.r_[6:6 * n]
    lam = eigh(K[np.ix_(free, free)], M[np.ix_(free, free)], eigvals_only=True)
    f = np.sqrt(lam) / (2 * np.pi)
    beta = np.array([1.87510407, 4.69409113, 7.85475744])
    f_weak = beta**2 / (2 * np.pi) * np.sqrt(E * Iy / (rho * A * L**4))       # bending about the weak axis
    f_strong = beta**2 / (2 * np.pi) * np.sqrt(E * Iz / (rho * A * L**4))
    for ref in np.r_[f_weak, f_strong[:1]]:
        assert np.min(np.abs(f - ref)) / ref < 1e-3


def test_ver09_mass_properties_match_rigid_model():
    cfg = config.load(overrides=SIDE)
    mm = MassModel(cfg)
    fe = flex.PantographFE(cfg, mm)
    P = mm.props(mm.a_final)
    assert abs(fe.mass - mm.total_mass) < 1e-9
    assert np.max(np.abs(fe.cm - P.cm)) < 1e-6
    assert np.max(np.abs(fe.I - P.I)) / np.max(np.abs(P.I)) < 2e-3    # FE adds link cross-section inertia


def test_ver10_hybrid_equals_free_free():
    cfg = config.load(overrides=SIDE)
    fe = flex.PantographFE(cfg, MassModel(cfg))
    H = fe.hybrid(n_modes=None, dense=True)
    m = len(H["Omega"])
    Mh = np.block([[H["I"], H["delta"].T], [H["delta"], np.eye(m)]])
    Kh = np.zeros_like(Mh); Kh[3:, 3:] = np.diag(H["Omega"] ** 2)
    fh = np.sqrt(np.clip(eigh(Kh, Mh, eigvals_only=True)[3:], 0, None)) / (2 * np.pi)
    ff, _ = fe.modes("free", n=8)
    assert np.max(np.abs(fh[:8] - ff) / ff) < 1e-6


def test_ver11_momentum():
    cfg = config.load(overrides={**SIDE, "torques.gravity_gradient": False, "flex.enabled": True, "flex.n_modes": 4,
                                 "flex.damping_ratio": 0.0, "flex.init_eta_dot": [2e-3, -1e-3, 1e-3, 5e-4],
                                 "initial.rates_rel_lvlh_degps": [0.5, -0.3, 0.2], "run.orbits": 20.0 / 5553.6,
                                 "run.output_step_s": 0.5, "run.max_step_s": 0.5, "outcomes.eval_delay_orbits": 0.0})
    res = sim.run(cfg)
    H = res["model"].flex
    assert np.max(np.abs(H["lin_mom"])) < 1e-6
    I, m = H["I"], H["m"]          # the inertia the hybrid equations use (FE model)
    h = np.array([F.q_to_dcm(y[:4]) @ (I @ y[4:7] + H["delta"].T @ y[7 + m:]) for y in res["Y"]])
    assert np.max(np.linalg.norm(h - h[0], axis=1)) / np.linalg.norm(h[0]) < 1e-9


def test_ver12_quasi_static_matches_dynamic():
    base = {**SIDE, "torques.aero": True, "flex.enabled": True, "flex.n_modes": 2, "flex.damping_ratio": 0.05,
            "orbit.alt_km": 400.0, "initial.euler321_deg": [10, 15, 195], "run.orbits": 0.05,
            "run.output_step_s": 5.0, "run.max_step_s": 1.0, "run.rtol": 1e-8, "run.atol": 1e-12, "outcomes.eval_delay_orbits": 0.0}
    qs = sim.run(config.load(overrides={**base, "flex.mode": "quasi_static"}))
    eta0 = qs["flex"]["eta"][0]
    dyn = sim.run(config.load(overrides={**base, "flex.mode": "dynamic", "flex.init_eta": eta0.tolist()}))
    a, b = qs["flex"]["tip_out_of_plane_m"], dyn["flex"]["tip_out_of_plane_m"]
    late = slice(len(a) // 3, None)            # after any start-up ringing has decayed
    assert np.max(np.abs(a[late] - b[late])) < 1e-3 * np.max(np.abs(a[late]))
