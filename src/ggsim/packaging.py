"""Stowed packaging, link-interference and CG checks (GEN-02, GEN-06). First-order geometry:
the stowed pantograph is checked as its folded envelope inside the boom allocation."""
from __future__ import annotations

import numpy as np


def max_stow_angle(l, w, clearance):
    """Largest stowed link angle before same-plane links of adjacent stages touch:
    l cos(a) sin(a) >= w + clearance  ->  sin(2a) >= 2 (w + c) / l."""
    x = 2 * (w + clearance) / l
    if x >= 1:
        return float("nan")
    return float(0.5 * (np.pi - np.arcsin(x)))


def check(cfg, mm):
    pk = cfg["packaging"]
    pg = mm.pg
    a = mm.a_stow
    c = pk["clearance_m"]
    box = np.array(pk["allocated_box_m"], float)
    stow_len = pg.length(a)
    stack_h = stow_len + mm.tip_a
    width = pg.l * np.sin(a) + pg.w * np.cos(a)
    thick = 2 * pg.t + c
    a_max = max_stow_angle(pg.l, pg.w, c)
    P = mm.props(a)
    cg = P.cm
    lim = np.array(pk["cg_limits_m"], float)
    tip_xy = float(max(mm.tip_dims[0], mm.tip_dims[1]))
    if cfg["pantograph"]["mount"] == "custom":
        xy_lim = float(min(mm.dims[0], mm.dims[1]))
    else:
        xy_lim = float(min(box[0], box[1]) - 2 * c)
    items = {
        "stowed_stack_height_m": (stack_h, box[2], stack_h <= box[2]),
        "stowed_width_m": (width, box[0] - 2 * c, width <= box[0] - 2 * c),
        "stowed_thickness_m": (thick, box[1] - 2 * c, thick <= box[1] - 2 * c),
        # footprint of the tip / top section (v0.3 compared its height; diagnostic E13). A flush or face
        # mount stows it inside the boom allocation; a custom mount (side pocket) puts it on top of the
        # bus, so the limit is the bus footprint.
        "tip_fits_xy_m": (tip_xy, xy_lim, tip_xy <= xy_lim),
        "link_gap_at_stow_m": (pg.min_stow_gap(a), c, pg.min_stow_gap(a) >= c),
        "stowed_cg_x_m": (abs(cg[0]), lim[0], abs(cg[0]) <= lim[0]),
        "stowed_cg_y_m": (abs(cg[1]), lim[1], abs(cg[1]) <= lim[1]),
        "stowed_cg_z_m": (abs(cg[2]), lim[2], abs(cg[2]) <= lim[2]),
        "total_mass_kg": (mm.total_mass, pk["max_mass_kg"], mm.total_mass <= pk["max_mass_kg"]),
    }
    out = {k: {"value": float(v), "limit": float(l), "pass": bool(ok)} for k, (v, l, ok) in items.items()}
    out["_info"] = {
        "alpha_stow_deg": float(np.degrees(a)),
        "alpha_stow_max_deg": float(np.degrees(a_max)),
        "pantograph_stowed_length_m": float(stow_len),
        "min_stowed_length_at_alpha_max_m": float(pg.length(a_max)) if np.isfinite(a_max) else None,
        "note": "stowed length is roughly N x (link width + clearance), so fewer, longer, narrower links stow shorter",
    }
    out["all_pass"] = all(v["pass"] for k, v in out.items() if not k.startswith("_"))
    return out
