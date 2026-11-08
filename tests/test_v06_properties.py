"""Property-based (Hypothesis) and units (pint) checks, v0.6."""
import numpy as np
import pint
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from ggsim import frames as F

angles = st.floats(min_value=-np.pi, max_value=np.pi, allow_nan=False)


@settings(max_examples=200, deadline=None)
@given(angles, st.floats(min_value=-1.5, max_value=1.5), angles)
def test_euler_dcm_quaternion_roundtrip(yaw, pitch, roll):
    C = F.euler321_to_C_BL(yaw, pitch, roll)
    assert np.allclose(C @ C.T, np.eye(3), atol=1e-12) and np.linalg.det(C) == pytest.approx(1.0)
    q = F.dcm_to_q(C)
    assert np.linalg.norm(q) == pytest.approx(1.0)
    assert np.allclose(F.q_to_dcm(q), C, atol=1e-12)
    y2, p2, r2 = F.C_BL_to_euler321(C)
    assert np.allclose(F.euler321_to_C_BL(y2, p2, r2), C, atol=1e-10)


@settings(max_examples=200, deadline=None)
@given(st.lists(st.floats(min_value=-1, max_value=1), min_size=4, max_size=4), st.lists(st.floats(min_value=-1, max_value=1), min_size=4, max_size=4))
def test_quaternion_product_matches_dcm_product(a, b):
    qa, qb = np.array(a), np.array(b)
    if np.linalg.norm(qa) < 1e-3 or np.linalg.norm(qb) < 1e-3:
        return
    qa, qb = qa / np.linalg.norm(qa), qb / np.linalg.norm(qb)
    assert np.allclose(F.q_to_dcm(F.qmul(qa, qb)), F.q_to_dcm(qa) @ F.q_to_dcm(qb), atol=1e-12)


@settings(max_examples=100, deadline=None)
@given(st.floats(min_value=0.01, max_value=5.0), st.floats(min_value=0.0, max_value=0.5))
def test_mass_model_inertia_positive_definite(tip_kg, spread):
    from ggsim import config
    from ggsim.massprops import MassModel
    c = config.load("config/prototype_assembly1.yaml")
    c["masses"]["tip_kg"] = tip_kg
    mm = MassModel(c)
    for a in (mm.a_stow, mm.a_final, 0.5 * (mm.a_stow + mm.a_final)):
        I = mm.props(a).I
        lam = np.linalg.eigvalsh(I)
        assert np.allclose(I, I.T) and lam.min() > 0
        assert lam[0] + lam[1] >= lam[2] * (1 - 1e-9)        # triangle inequality of principal moments


ureg = pint.UnitRegistry()
Q_ = ureg.Quantity


def test_units_of_the_torque_formulas():
    mu = Q_(3.986004418e14, "m**3/s**2"); r = Q_(6928e3, "m")
    n = (mu / r**3) ** 0.5
    k_gg = 3 * n**2 * Q_(1.06, "kg*m**2")                      # pitch stiffness 3 n^2 (Ix - Iz)
    assert k_gg.to("N*m").units == ureg.N * ureg.m             # per radian
    m = Q_(0.01, "A*m**2"); B = Q_(30e-6, "T")
    assert (m * B).to("N*m").magnitude == pytest.approx(3e-7)
    P = Q_(4.56e-6, "N/m**2"); A = Q_(0.0227, "m**2")
    assert (P * A).to("N").magnitude == pytest.approx(1.035e-7, rel=1e-3)
    tilt = (m * B / k_gg).to("dimensionless")                    # steady tilt from a residual dipole (rad)
    assert 0.03 < tilt.magnitude < 0.15
