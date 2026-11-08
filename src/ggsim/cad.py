"""Bridge to Fusion: `ggsim export-cad` writes cad_params.json for fusion/GGSimBoom, and
`ggsim compare-cad` checks the mass properties that script measures in Fusion against the sim.

The sim stays the source of truth for geometry (link length, angles, mount, envelope); once the CAD
holds real hardware it becomes the better source for mass properties, which compare-cad reports.
"""
from __future__ import annotations

import datetime as _dt
import math
from pathlib import Path

import numpy as np

from . import __version__, cadgeom
from .config import MATERIAL_DENSITY
from .massprops import MassModel


def _mm(x):
    return f"{1e3 * float(x):.10g} mm"


def _group_props(mm: MassModel, a: float) -> dict:
    """Sim mass properties at link angle a: total about the system CM plus bus / pantograph / tip groups."""
    pos, _, m, Iown, _, _ = mm._components(a)
    N2 = mm.pg.n_links
    idx = {"bus": [0], "pantograph": list(range(1, 1 + N2)), "tip": list(range(1 + N2, 1 + N2 + (2 if mm.tip_spread > 0 else 1)))}
    if mm.m_base > 0:
        idx["base_point_mass"] = [len(m) - 1]
    groups = {}
    for name, ii in idx.items():
        g = [(float(m[i]), pos[i].tolist(), Iown[i].tolist()) for i in ii]
        M, cm, I = cadgeom.combine(g)
        groups[name] = {"mass_kg": M, "cm_m": cm, "I_cm_kgm2": I}
    P = mm.props(a)
    return {"alpha_deg": math.degrees(a), "mass_kg": P.mass, "cm_m": P.cm.tolist(), "I_cm_kgm2": P.I.tolist(),
            "tip_center_m": P.tip_pos.tolist(), "groups": groups}


def export_params(cfg: dict, source: str | None = None) -> dict:
    if cfg["geometry"]["type"] != "pantograph":
        raise NotImplementedError("export-cad only builds the pantograph geometry (geometry.type 'pantograph')")
    if cfg["masses"].get("tip_spread_m", 0.0) > 0:
        raise NotImplementedError("export-cad: the tip crossbar (masses.tip_spread_m > 0) is not modelled in CAD yet")
    mm = MassModel(cfg)
    p = cfg["pantograph"]
    pg = mm.pg
    rho = MATERIAL_DENSITY[p["material"]]
    n_pins = 3 * pg.N + 2
    geometry = {
        "stages": pg.N, "link_len_m": pg.l, "link_w_m": pg.w, "link_t_m": pg.t, "pin_d_m": float(p["pin_d_m"]),
        "alpha_stow_deg": float(p["alpha_stow_deg"]), "alpha_final_deg": float(p["alpha_final_deg"]),
        "R_PB": mm.R.tolist(), "root_m": mm.root.tolist(), "plane_yaw_deg": float(p["plane_yaw_deg"]),
        "mount_tilt_deg": [float(x) for x in p["mount_tilt_deg"]],
        "tip_dims_m": mm.tip_dims.tolist(), "tip_offset_m": mm.tip_offset.tolist(),
        "bus_dims_m": mm.dims.tolist(), "bus_center_m": mm.bus_c.tolist(),
        "clearance_m": float(cfg["packaging"]["clearance_m"]), "material": p["material"],
    }
    masses = {
        "bus_kg": mm.m_bus, "tip_kg": mm.m_tip, "pin_kg": float(p["pin_mass_kg"]), "n_pins": n_pins,
        "link_density_kg_m3": rho, "base_point_kg": mm.m_base,
        "sim_link_kg": pg.m_link, "sim_pantograph_kg": pg.mass,
    }
    # Fusion user parameters. Names follow the YAML keys; the script owns them (it overwrites them on
    # every run after showing what changes), so add your own parameters under other names.
    fp = [
        ("stages", str(pg.N), "", "pantograph.stages"),
        ("link_len", _mm(pg.l), "mm", "pantograph.link_len_m, pin to pin"),
        ("link_w", _mm(pg.w), "mm", "pantograph.link_w_m, in-plane width"),
        ("link_t", _mm(pg.t), "mm", "pantograph.link_t_m, out-of-plane thickness"),
        ("pin_d", _mm(p["pin_d_m"]), "mm", "pantograph.pin_d_m"),
        ("alpha_stow", f"{float(p['alpha_stow_deg']):.10g} deg", "deg", "pantograph.alpha_stow_deg, from the extension axis"),
        ("alpha_final", f"{float(p['alpha_final_deg']):.10g} deg", "deg", "pantograph.alpha_final_deg"),
        ("bus_x", _mm(mm.dims[0]), "mm", "bus.dims_m[0]"),
        ("bus_y", _mm(mm.dims[1]), "mm", "bus.dims_m[1]"),
        ("bus_z", _mm(mm.dims[2]), "mm", "bus.dims_m[2]"),
        ("tip_x", _mm(mm.tip_dims[0]), "mm", "masses.tip_dims_m[0] (top section)"),
        ("tip_y", _mm(mm.tip_dims[1]), "mm", "masses.tip_dims_m[1]"),
        ("tip_z", _mm(mm.tip_dims[2]), "mm", "masses.tip_dims_m[2]"),
        ("bus_mass_kg", f"{mm.m_bus:.6g}", "", "bus.mass_kg (sets the placeholder bus density)"),
        ("tip_mass_kg", f"{mm.m_tip:.6g}", "", "masses.tip_kg (sets the placeholder top-section density)"),
        ("pin_mass_kg", f"{float(p['pin_mass_kg']):.6g}", "", "pantograph.pin_mass_kg, pin + heads + washers"),
        ("link_density", f"{rho:.6g}", "", f"kg/m^3, {p['material']}"),
    ]
    notes = []
    if mm.m_base > 0:
        notes.append(f"masses.base_kg = {mm.m_base} kg is a point mass in the sim with no CAD body; "
                     "compare-cad will show it as a missing mass")
    if p["mount"] != "custom":
        notes.append(f"pantograph.mount is '{p['mount']}'; the root position was computed from it")
    return {
        "schema_version": cadgeom.SCHEMA_VERSION,
        "generated_by": f"ggsim {__version__}",
        "generated_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_config": str(source) if source else None,
        "units": "SI (m, kg, kg m^2, deg where the key says _deg); frame B = bus frame = Fusion world",
        "geometry": geometry,
        "masses": masses,
        "fusion_parameters": [{"name": n, "expression": e, "unit": u, "comment": c} for n, e, u, c in fp],
        "expected_massprops": {"stowed": _group_props(mm, mm.a_stow), "deployed": _group_props(mm, mm.a_final)},
        "notes": notes,
    }


def compare_report(massprops: dict, expected: dict | None = None) -> tuple[str, bool]:
    """Text report and an overall pass flag for a cad_massprops.json written by the Fusion script.

    expected defaults to the sim values embedded in the file (the params the CAD was built from);
    pass export_params(cfg)["expected_massprops"] to compare against a newer config instead."""
    exp = expected or massprops["expected_massprops"]
    return cadgeom.summarize_massprops(massprops, exp)


def write_json(doc: dict, path: str | Path) -> Path:
    import json
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(doc, fh, indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else float(o))
    return path
