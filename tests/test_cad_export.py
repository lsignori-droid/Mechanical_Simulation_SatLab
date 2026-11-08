"""export-cad / compare-cad: the geometry the Fusion script places must be the sim's geometry, and the
mass-property round trip must pass for a CAD model that matches and flag one that does not."""
import json
from pathlib import Path

import numpy as np
import pytest

from ggsim import cad, cadgeom, cli, config
from ggsim.massprops import MassModel

ROOT = Path(__file__).resolve().parents[1]
SIDE = ROOT / "config" / "side_pocket.yaml"


@pytest.fixture(scope="module")
def setup():
    cfg = config.load(SIDE)
    doc = cad.export_params(cfg, str(SIDE))
    return cfg, MassModel(cfg), doc, cadgeom.params_from_json(json.loads(json.dumps(doc)))


@pytest.mark.parametrize("which", ["a_stow", "a_final"])
def test_link_and_pin_kinematics_match_pantograph(setup, which):
    cfg, mm, doc, p = setup
    a = getattr(mm, which)
    centers, axes, _ = mm.pg.links(a)
    fr = cadgeom.link_frames(p["stages"], p["link_len"], p["link_t"], a)
    assert len(fr) == mm.pg.n_links
    for (o, x, y, z), c, e in zip(fr, centers, axes):
        assert np.allclose(o, c) and np.allclose(x, e)
        assert np.allclose(np.cross(x, y), z)            # right-handed part frame
        assert abs(np.dot(x, y)) < 1e-12 and np.allclose(z, [0, 1, 0])
    pins = np.array(cadgeom.pin_points(p["stages"], p["link_len"], a))
    assert len(pins) == 3 * mm.pg.N + 2
    # every link end and center lands on a pin (projected onto the pantograph plane)
    for o, x, _, _ in fr:
        for s in (-0.5, 0.0, 0.5):
            q = np.array(o) + s * p["link_len"] * np.array(x)
            q[1] = 0.0
            assert np.min(np.linalg.norm(pins - q, axis=1)) < 1e-12


def test_frames_and_tip_match_massmodel(setup):
    cfg, mm, doc, p = setup
    assert np.allclose(p["R_PB"], mm.R)
    for a in (mm.a_stow, mm.a_final, 0.7):
        assert np.allclose(cadgeom.tip_center(p, a), mm.props(a).tip_pos)
    # stowed: the top section sits on the bus (227 mm stack) and the pocket keep-out ends at the bus top
    t = cadgeom.tip_center(p, mm.a_stow)
    assert abs(t[2] - 0.5 * mm.tip_a - (mm.bus_c[2] + 0.5 * mm.dims[2])) < 1e-6
    lo, hi = cadgeom.pocket_box_P(p)
    assert abs(mm.root[2] + hi[2] - (mm.bus_c[2] + 0.5 * mm.dims[2])) < 1e-6


def test_combine_reproduces_massmodel(setup):
    cfg, mm, doc, p = setup
    for pose in ("stowed", "deployed"):
        e = doc["expected_massprops"][pose]
        g = [(v["mass_kg"], v["cm_m"], v["I_cm_kgm2"]) for v in e["groups"].values()]
        M, cm, I = cadgeom.combine(g)
        assert abs(M - e["mass_kg"]) < 1e-12
        assert np.allclose(cm, e["cm_m"], atol=1e-12)
        assert np.allclose(I, e["I_cm_kgm2"], rtol=1e-10, atol=1e-14)


def _fake_fusion_export(expected, cm_shift=(0.0, 0.0, 0.0), mass_scale=1.0):
    """What the Fusion script writes for a CAD model equal to the sim, built the way Fusion reports it:
    principal moments and axes, plus XYZ moments about the world origin with tensor-sign products."""
    poses = {}
    for pose, E in expected.items():
        groups = {}
        for name, g in E["groups"].items():
            m = g["mass_kg"] * mass_scale
            c = np.array(g["cm_m"]) + (np.array(cm_shift) if name == "bus" else 0.0)
            I = np.array(g["I_cm_kgm2"]) * mass_scale
            w, V = np.linalg.eigh(I)
            Io = I + m * (c @ c * np.eye(3) - np.outer(c, c))
            groups[f"GG {name}:1"] = {
                "role": name, "mass_kg": m, "cm_m": c.tolist(),
                "I_cm_kgm2": cadgeom.inertia_from_principal(w.tolist(), V.T.tolist()),
                "principal_moments_kgm2": w.tolist(), "principal_axes": V.T.tolist(),
                "xyz_raw_kgm2": [Io[0, 0], Io[1, 1], Io[2, 2], Io[0, 1], Io[1, 2], Io[0, 2]]}
        poses[pose] = {"alpha_deg": E["alpha_deg"], "groups": groups}
    return {"schema_version": 1, "poses": poses, "expected_massprops": expected}


def test_round_trip_passes_and_flags(setup):
    cfg, mm, doc, p = setup
    exp = doc["expected_massprops"]
    text, ok = cad.compare_report(_fake_fusion_export(exp))
    assert ok, text
    assert "about origin, products as tensor terms" in text
    text, ok = cad.compare_report(_fake_fusion_export(exp, cm_shift=(0.0, 0.004, 0.0)))
    assert not ok and "CM off by" in text
    text, ok = cad.compare_report(_fake_fusion_export(exp, mass_scale=1.05))
    assert not ok and "mass off by" in text


def test_extra_cad_hardware_shows_as_new_group(setup):
    cfg, mm, doc, p = setup
    mp = _fake_fusion_export(doc["expected_massprops"])
    for pose in mp["poses"].values():
        pose["groups"]["Spring:1"] = {"role": "other", "mass_kg": 0.01, "cm_m": [0.04, 0.0, 0.0],
                                      "I_cm_kgm2": [[0.0] * 3 for _ in range(3)]}
    text, ok = cad.compare_report(mp)
    assert "other" in text and "new" in text


def test_parameters_and_units(setup):
    cfg, mm, doc, p = setup
    fp = {d["name"]: d for d in doc["fusion_parameters"]}
    assert fp["link_len"]["expression"] == "96 mm"
    assert fp["stages"]["expression"] == "12" and fp["stages"]["unit"] == ""
    assert fp["alpha_stow"]["expression"] == "80.00216 deg"
    for d in doc["fusion_parameters"]:              # Fusion parameter names: letters, digits, underscore
        assert d["name"].replace("_", "").isalnum() and not d["name"][0].isdigit()
    assert doc["masses"]["n_pins"] == 3 * 12 + 2


def test_cli_export_and_compare(tmp_path, capsys):
    out = tmp_path / "cad_params.json"
    cli.main(["export-cad", str(SIDE), "--out", str(out)])
    doc = json.loads(out.read_text())
    mp_path = tmp_path / "cad_massprops.json"
    mp_path.write_text(json.dumps(_fake_fusion_export(doc["expected_massprops"])))
    cli.main(["compare-cad", str(mp_path), "--strict"])
    assert "PASS" in capsys.readouterr().out
    # against a changed config the same CAD no longer matches
    with pytest.raises(SystemExit):
        cli.main(["compare-cad", str(mp_path), "--config", str(SIDE), "--set", "masses.tip_kg=0.8", "--strict"])


def test_unsupported_geometry_is_refused():
    with pytest.raises(NotImplementedError):
        cad.export_params(config.load(None, {"geometry.type": "slide"}))
