"""VER-01: small-angle pitch and roll/yaw frequencies of the nonlinear model match eq. 6-7 within 1%."""
import numpy as np

from ggsim import config
from ggsim import frames as F
from ggsim.dynamics import Model, ShapeState
from ggsim.linear import frequencies


class FixedInertiaModel(Model):
    def __init__(self, cfg, I):
        super().__init__(cfg)
        self.I_fixed = np.array(I, float)

    def shape(self, t):
        z3 = np.zeros(3)
        return ShapeState(0.0, 0.0, 0.0, self.I_fixed, np.zeros((3, 3)), z3, z3)


def lvlh_coords(model, t, y):
    r, v = model.orbit.state(t)
    C_BL = F.q_to_dcm(y[:4]).T @ F.lvlh_dcm(r, v)
    ypr = np.array(F.C_BL_to_euler321(C_BL))
    wr = y[4:] - C_BL @ np.array([0, -model.orbit.n, 0])
    return np.concatenate([ypr, wr])


def state_from_coords(model, t, x):
    r, v = model.orbit.state(t)
    C_BL = F.euler321_to_C_BL(*x[:3])
    C_IB = F.lvlh_dcm(r, v) @ C_BL.T
    return np.concatenate([F.dcm_to_q(C_IB), x[3:] + C_BL @ np.array([0, -model.orbit.n, 0])])


def numerical_freqs(model, tau=600.0, eps=1e-6):
    from scipy.integrate import solve_ivp
    Phi = np.zeros((6, 6))
    for j in range(6):
        cols = []
        for sgn in (+1, -1):
            x0 = np.zeros(6); x0[j] = sgn * eps * (1.0 if j < 3 else model.orbit.n)
            sol = solve_ivp(model.rhs, (0, tau), state_from_coords(model, 0.0, x0), method="DOP853",
                            rtol=1e-12, atol=1e-14)
            cols.append(lvlh_coords(model, tau, sol.y[:, -1]))
        Phi[:, j] = (cols[0] - cols[1]) / (2 * eps * (1.0 if j < 3 else model.orbit.n))
    lam = np.log(np.linalg.eigvals(Phi).astype(complex)) / tau
    w = np.sort(np.abs(lam.imag))
    return w[::2]  # conjugate pairs


def test_ver01_asymmetric_lagrange_body():
    cfg = config.load(overrides={"orbit.alt_km": 400.0})
    I = np.diag([0.40, 0.42, 0.05])
    m = FixedInertiaModel(cfg, I)
    w_num = numerical_freqs(m)
    wp, wry = frequencies(I, m.orbit.n)
    w_lin = np.sort(np.concatenate([[wp], wry]))
    assert np.allclose(w_num, w_lin, rtol=0.01), (w_num, w_lin)


def test_ver01_pitch_on_baseline_boom():
    cfg = config.load()
    m = Model(cfg)
    I = m.shape(0).I
    w_num = numerical_freqs(m)
    wp, wry = frequencies(I, m.orbit.n)
    # pitch is the root closest to n*sqrt(3*sigma2)
    k = np.argmin(np.abs(w_num - wp))
    assert abs(w_num[k] - wp) / wp < 0.01, (w_num, wp)
