import numpy as np

from ggsim import frames as F


def test_euler_roundtrip():
    rng = np.random.default_rng(1)
    for _ in range(50):
        ypr = rng.uniform([-3, -1.4, -3], [3, 1.4, 3])
        C = F.euler321_to_C_BL(*ypr)
        assert np.allclose(F.C_BL_to_euler321(C), ypr, atol=1e-12)


def test_quaternion_dcm_roundtrip():
    rng = np.random.default_rng(2)
    for _ in range(50):
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        q = q if q[0] >= 0 else -q
        assert np.allclose(F.dcm_to_q(F.q_to_dcm(q)), q, atol=1e-12)
        C = F.q_to_dcm(q)
        assert np.allclose(C @ C.T, np.eye(3), atol=1e-12)


def test_lvlh_axes():
    r = np.array([7e6, 0, 0]); v = np.array([0, 7.5e3, 0])
    C = F.lvlh_dcm(r, v)
    assert np.allclose(C[:, 0], [0, 1, 0]) and np.allclose(C[:, 2], [-1, 0, 0])
    assert np.allclose(C[:, 1], [0, 0, -1])   # negative orbit normal
