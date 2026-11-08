"""Runs fusion/GGSimBoom against tests/fusion_mock (a stand-in for Fusion's adsk API with analytic
mass properties). This checks the script's logic, frames and the CAD -> sim round trip end to end.
It cannot prove that every call matches the real Fusion API; the first run in Fusion does that."""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
MOCK = Path(__file__).resolve().parent / "fusion_mock"


@pytest.fixture(params=["world", "parent"])
def fusion(monkeypatch, request):
    monkeypatch.syspath_prepend(str(MOCK))
    for k in [k for k in sys.modules if k == "adsk" or k.startswith("adsk.")]:
        monkeypatch.delitem(sys.modules, k)
    import adsk.core
    adsk.core.Application._instance = None
    spec = importlib.util.spec_from_file_location("GGSimBoom_under_test", ROOT / "fusion" / "GGSimBoom" / "GGSimBoom.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    import adsk.fusion
    monkeypatch.setattr(adsk.fusion._OccProxy, "PROXY_MODE", request.param)
    app = adsk.core.Application.get()
    yield mod, app
    adsk.core.Application._instance = None


def _params(tmp_path, overrides=None):
    from ggsim import cad, config
    cfg = config.load(ROOT / "config" / "side_pocket.yaml", overrides or {})
    return cad.write_json(cad.export_params(cfg, "config/side_pocket.yaml"), tmp_path / "cad_params.json")


def _run(mod, app, path, pose="stowed"):
    ui = app.userInterface
    ui.messages.clear()
    ui.next_file = str(path)
    ui.pose_answer = pose
    mod.run(None)
    assert ui.messages, "the script showed nothing"
    assert "failed" not in ui.messages[-1], ui.messages[-1]
    return ui.messages[-1]


def _counts(app):
    root = app.activeProduct.rootComponent
    roles = [o.component.attributes.itemByName("ggsim", "role").value for o in root.occurrences._items]
    return roles.count("link"), roles.count("pin")


def test_build_measure_and_round_trip(fusion, tmp_path):
    from ggsim import cad
    mod, app = fusion
    msg = _run(mod, app, _params(tmp_path))
    assert msg.count("PASS") == 2, msg
    assert _counts(app) == (24, 38)
    mp = json.loads((tmp_path / "cad_massprops.json").read_text())
    text, ok = cad.compare_report(mp)
    assert ok, text
    # every placeholder took its target mass; links only differ from the sim by round ends and holes
    from ggsim import cadgeom
    g = {}
    for role in ("bus", "tip", "pantograph"):
        recs = [r for r in mp["poses"]["stowed"]["groups"].values() if r["role"] == role]
        M, cm, _ = cadgeom.combine([(r["mass_kg"], r["cm_m"], r["I_cm_kgm2"]) for r in recs])
        g[role] = {"mass_kg": M, "cm_m": cm}
    assert abs(g["bus"]["mass_kg"] - 2.5) < 1e-9 and abs(g["tip"]["mass_kg"] - 0.6) < 1e-9
    exp = mp["expected_massprops"]["stowed"]["groups"]
    assert np.allclose(g["bus"]["cm_m"], exp["bus"]["cm_m"], atol=1e-12)
    assert np.allclose(g["tip"]["cm_m"], exp["tip"]["cm_m"], atol=1e-12)
    assert abs(g["pantograph"]["mass_kg"] / exp["pantograph"]["mass_kg"] - 1) < 0.05
    assert np.allclose(g["pantograph"]["cm_m"], exp["pantograph"]["cm_m"], atol=2e-4)
    assert not mp["warnings"]
    dbg = json.loads((tmp_path / "ggsim_debug.json").read_text())
    assert not dbg["errors"] and dbg["steps"]
    final = [s for s in dbg["steps"] if s["label"] == "done"]
    assert final and all(s["links_max_err_mm"] < 1e-6 and s["pins_max_err_mm"] < 1e-6 for s in final)


def test_update_follows_config_and_asks_before_overwriting(fusion, tmp_path):
    mod, app = fusion
    _run(mod, app, _params(tmp_path))
    design = app.activeProduct
    msg = _run(mod, app, _params(tmp_path, {"pantograph.stages": 10, "pantograph.link_len_m": 0.11,
                                            "pantograph.alpha_stow_deg": 79.3}), pose="deployed")
    asked = [m for m in app.userInterface.messages if "will be overwritten" in m]
    assert asked and "link_len" in asked[0] and "stages" in asked[0]
    assert app.activeProduct is design                       # updated in place, not rebuilt
    assert _counts(app) == (20, 32)
    assert msg.count("PASS") == 2, msg
    assert design.userParameters.itemByName("link_len").expression == "110 mm"


def test_declining_the_overwrite_changes_nothing(fusion, tmp_path):
    mod, app = fusion
    _run(mod, app, _params(tmp_path))
    app.userInterface.answer_yes = False
    app.userInterface.messages.clear()
    app.userInterface.next_file = str(_params(tmp_path, {"pantograph.stages": 10}))
    mod.run(None)
    assert _counts(app) == (24, 38)
    assert app.activeProduct.userParameters.itemByName("stages").expression == "12"


def test_part_design_open_builds_in_a_new_hybrid_design(fusion, tmp_path):
    """Fusion's New Design can make a Part design, which holds one component (the first real run hit
    this). The script must leave it alone and build in a new Hybrid design."""
    import adsk.core
    import adsk.fusion
    mod, app = fusion
    app.documents.add(adsk.core.DocumentTypes.FusionDesignDocumentType)
    part = app.activeProduct
    part.designIntent = adsk.fusion.DesignIntentTypes.PartDesignIntentType
    msg = _run(mod, app, _params(tmp_path))
    assert app.activeProduct is not part
    assert app.activeProduct.designIntent == adsk.fusion.DesignIntentTypes.HybridDesignIntentType
    assert "Part design" in msg and msg.count("PASS") == 2, msg
    assert part.rootComponent.occurrences.count == 0


def test_links_and_pins_sit_at_their_real_positions(fusion, tmp_path):
    """Fusion placed parts nested inside another component unreliably (first real runs: links stacked at
    the root, then a displaced scissor). Links and pins must be top-level parts created at their world
    poses, with nothing nested and no position overrides."""
    import math
    from ggsim import cadgeom
    mod, app = fusion
    _run(mod, app, _params(tmp_path), pose="deployed")
    root = app.activeProduct.rootComponent
    assert all(o.component.occurrences.count == 0 for o in root.occurrences._items)
    role = lambda o: o.component.attributes.itemByName("ggsim", "role").value
    links = [o for o in root.occurrences._items if role(o) == "link"]
    p = cadgeom.params_from_json(json.loads((tmp_path / "cad_params.json").read_text()))
    R = np.array(p["R_PB"])
    for occ, (o, x, y, z) in zip(links, cadgeom.link_frames(12, 0.096, 0.0015, math.radians(10.0))):
        assert np.allclose(occ._m[:3, 3], 100 * (np.array(p["root"]) + R @ o)) and np.allclose(occ._m[:3, 0], R @ x)
    dbg = json.loads((tmp_path / "ggsim_debug.json").read_text())
    assert all(s["links_max_err_mm"] < 1e-6 for s in dbg["steps"])


def test_a_part_fusion_will_not_move_is_reported(fusion, tmp_path, monkeypatch):
    """In one real design the bus (grounded in an earlier run) silently ignored every move. The
    script must say so instead of reporting a clean result."""
    import adsk.fusion
    mod, app = fusion
    _run(mod, app, _params(tmp_path))
    bus = [o for o in app.activeProduct.rootComponent.occurrences._items if o.component.name.startswith("GG Bus")][0]
    orig = adsk.fusion.Occurrence.transform2
    monkeypatch.setattr(adsk.fusion.Occurrence, "transform2", property(
        orig.fget, lambda self, M: None if self is bus else orig.fset(self, M)))
    bus._m[:3, 3] = 0.0
    msg = _run(mod, app, _params(tmp_path))
    assert "did not move the bus" in msg and "CHECK" in msg
