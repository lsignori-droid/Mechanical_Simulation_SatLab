"""VER-07: for an ideal frictionless linkage, virtual work on the full geometry reduces to eq. 12."""
import numpy as np
import pytest

from ggsim import config
from ggsim.massprops import MassModel


@pytest.mark.parametrize("deg", [85, 80, 60, 45, 20, 10])
def test_static_force_matches_eq12(deg):
    mm = MassModel(config.load())
    a, h = np.radians(deg), 1e-6
    dz_tip = (mm.props(a + h).tip_pos[2] - mm.props(a - h).tip_pos[2]) / (2 * h)
    F_tip = 2.94
    F_vw = F_tip * (-dz_tip) / mm.pg.dx_act(a)          # virtual work on the geometry
    F_eq12 = mm.pg.N * np.tan(a) * F_tip
    assert F_vw == pytest.approx(F_eq12, rel=1e-6)
    assert mm.pg.static_squeeze_force(a, F_tip) == pytest.approx(F_eq12, rel=1e-12)
