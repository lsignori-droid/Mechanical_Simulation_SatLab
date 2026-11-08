"""Pure-Python geometry shared by ggsim and the Fusion script (fusion/GGSimBoom).

Fusion's bundled Python has no NumPy, so everything here uses lists and the math module only.
The Fusion script imports this file straight from the repo (src/ggsim/cadgeom.py), so the
pantograph kinematics used to place parts in CAD are the same code the tests check against
pantograph.Pantograph and massprops.MassModel.

Frames and units
- B: bus frame, the Fusion world frame. Origin at the bus geometric center, +Z out of the boom face.
- P: pantograph frame. Origin at the root, z = extension axis, x = in-plane lateral, y = out of plane.
- Lengths here are meters, angles radians, masses kg. The Fusion script converts to cm (its
  internal length unit) at the API boundary.
"""
from __future__ import annotations

import math

SCHEMA_VERSION = 1


# ---------------------------------------------------------------- small linear algebra
def matvec(M, v):
    return [M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2],
            M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2],
            M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def transpose(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]


def add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2]]


def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def scale(s, a):
    return [s * a[0], s * a[1], s * a[2]]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def norm(a):
    return math.sqrt(dot(a, a))


def _rot(axis, ang):
    """Same convention as frames.rot: components in the old frame -> the rotated frame."""
    c, s = math.cos(ang), math.sin(ang)
    if axis == 0:
        return [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]]
    if axis == 1:
        return [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]
    return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]


def pantograph_R(plane_yaw_deg, mount_tilt_deg):
    """R maps P components to B (the same matrix as MassModel.R)."""
    yaw = math.radians(plane_yaw_deg)
    tx, ty = (math.radians(x) for x in mount_tilt_deg)
    Rz = [[math.cos(yaw), -math.sin(yaw), 0.0], [math.sin(yaw), math.cos(yaw), 0.0], [0.0, 0.0, 1.0]]
    return matmul(transpose(matmul(_rot(1, ty), _rot(0, tx))), Rz)


# ---------------------------------------------------------------- pantograph kinematics (frame P)
def link_frames(N, l, t, a):
    """Pose of every link in P as (origin, x_axis, y_axis, z_axis), ordered like Pantograph.links:
    even index = "+alpha" link (layer y = +t/2), odd = "-alpha" link (layer y = -t/2).

    Link part frame: x along the link (pin to pin), y = in-plane width, z = thickness (out of plane),
    origin at the center pin."""
    h = l * math.cos(a)
    sa, ca = math.sin(a), math.cos(a)
    out = []
    for k in range(N):
        zc = (k + 0.5) * h
        out.append(([0.0, 0.5 * t, zc], [sa, 0.0, ca], [ca, 0.0, -sa], [0.0, 1.0, 0.0]))
        out.append(([0.0, -0.5 * t, zc], [-sa, 0.0, ca], [ca, 0.0, sa], [0.0, 1.0, 0.0]))
    return out


def pin_points(N, l, a):
    """Pin centers in P: N center pins, then the 2(N + 1) outer pins (3N + 2 in all, as in Pantograph)."""
    h = l * math.cos(a)
    x = 0.5 * l * math.sin(a)
    pts = [[0.0, 0.0, (k + 0.5) * h] for k in range(N)]
    for k in range(N + 1):
        pts.append([x, 0.0, k * h])
        pts.append([-x, 0.0, k * h])
    return pts


def pantograph_length(N, l, a):
    return N * l * math.cos(a)


def tip_center(p, a):
    """Tip (top section) center in B, as MassModel computes tip_pos (no crossbar)."""
    R = p["R_PB"]
    along = matvec(R, [0.0, 0.0, pantograph_length(p["stages"], p["link_len"], a) + 0.5 * p["tip_dims"][2]])
    return add(add(p["root"], along), p["tip_offset"])


def pocket_box_P(p):
    """Stowed pantograph envelope in P as (min corner, max corner): the side-pocket keep-out."""
    a = p["alpha_stow"]
    w = p["link_len"] * math.sin(a) + p["link_w"] * math.cos(a)
    th = 2.0 * p["link_t"] + 2.0 * p["clearance"]
    return [-0.5 * w, -0.5 * th, 0.0], [0.5 * w, 0.5 * th, pantograph_length(p["stages"], p["link_len"], a)]


def box_edges(lo, hi):
    """The 12 edges of an axis-aligned box as point pairs."""
    c = [[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1]) for z in (lo[2], hi[2])]
    pairs = [(0, 1), (2, 3), (4, 5), (6, 7), (0, 2), (1, 3), (4, 6), (5, 7), (0, 4), (1, 5), (2, 6), (3, 7)]
    return [(c[i], c[j]) for i, j in pairs]


# ---------------------------------------------------------------- mass properties
def inertia_from_principal(moments, axes):
    """I = sum_k I_k a_k a_k^T (about the body CM, in the frame the axes are given in)."""
    I = [[0.0] * 3 for _ in range(3)]
    for Ik, ak in zip(moments, axes):
        n = norm(ak)
        u = [x / n for x in ak]
        for i in range(3):
            for j in range(3):
                I[i][j] += Ik * u[i] * u[j]
    return I


def combine(groups):
    """Combine [(mass, cm, I_about_own_cm)] into (mass, cm, I about the combined cm)."""
    M = sum(g[0] for g in groups)
    cm = [sum(g[0] * g[1][i] for g in groups) / M for i in range(3)]
    I = [[0.0] * 3 for _ in range(3)]
    for m, c, Ig in groups:
        r = sub(c, cm)
        r2 = dot(r, r)
        for i in range(3):
            for j in range(3):
                I[i][j] += Ig[i][j] + m * ((r2 if i == j else 0.0) - r[i] * r[j])
    return M, cm, I


def compare(expected, actual):
    """Rows (quantity, sim, cad, diff, rel or None) for mass, CM and the inertia tensor about the CM.

    expected / actual: dicts with mass_kg, cm_m [3], I_cm_kgm2 [3][3]."""
    rows = [("mass [kg]", expected["mass_kg"], actual["mass_kg"])]
    for i, ax in enumerate("xyz"):
        rows.append((f"CM {ax} [mm]", 1e3 * expected["cm_m"][i], 1e3 * actual["cm_m"][i]))
    for i, j in ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)):
        lab = "xyz"[i] + "xyz"[j]
        rows.append((f"I{lab} [kg m^2]", expected["I_cm_kgm2"][i][j], actual["I_cm_kgm2"][i][j]))
    out = []
    for name, s, c in rows:
        # relative difference only where it means something: mass and the principal-like diagonal terms
        diag = name.startswith("I") and name[1] == name[2]
        rel = (c - s) / s if (name.startswith("mass") or diag) and abs(s) > 1e-12 else None
        out.append((name, s, c, c - s, rel))
    return out


def format_compare(rows, title=""):
    lines = [title] if title else []
    lines.append(f"{'quantity':<16}{'sim':>14}{'cad':>14}{'cad - sim':>14}{'rel':>9}")
    for name, s, c, d, rel in rows:
        r = f"{100 * rel:8.2f}%" if rel is not None else ""
        lines.append(f"{name:<16}{s:>14.6g}{c:>14.6g}{d:>14.3g}{r:>9}")
    return "\n".join(lines)


# tolerances for "the CAD matches the sim": loose enough for rounded link ends and pin holes,
# tight enough to catch a wrong frame, a wrong pose or a placeholder density that did not take
TOL = {"mass_rel": 0.02, "cm_mm": 1.0, "I_rel": 0.03}


def xyz_convention(rec):
    """Which reading of Fusion's getXYZMomentsOfInertia matches the principal-axis inertia of a group.

    Returns (label, max abs difference) for the best of: about the CM or the world origin, products of
    inertia as tensor terms (-sum m x y) or as plain integrals (+sum m x y). Diagnostic only."""
    raw = rec.get("xyz_raw_kgm2")
    if not raw:
        return None, None
    xx, yy, zz, xy, yz, xz = raw
    Ipr = rec["I_cm_kgm2"]
    m, c = rec["mass_kg"], rec["cm_m"]
    r2 = dot(c, c)
    shift = [[m * ((r2 if i == j else 0.0) - c[i] * c[j]) for j in range(3)] for i in range(3)]
    best = (None, float("inf"))
    for about in ("cm", "origin"):
        for sign in (1.0, -1.0):
            T = [[xx, sign * xy, sign * xz], [sign * xy, yy, sign * yz], [sign * xz, sign * yz, zz]]
            if about == "origin":
                T = [[T[i][j] - shift[i][j] for j in range(3)] for i in range(3)]
            d = max(abs(T[i][j] - Ipr[i][j]) for i in range(3) for j in range(3))
            lab = f"about {about}, products {'as tensor terms' if sign > 0 else 'negated'}"
            if d < best[1]:
                best = (lab, d)
    return best


def summarize_massprops(mp, expected):
    """Report for a cad_massprops.json document against expected sim mass properties.

    Returns (text, all_pass)."""
    lines, ok_all = [], True
    for pose in ("stowed", "deployed"):
        if pose not in mp.get("poses", {}) or pose not in expected:
            continue
        P, E = mp["poses"][pose], expected[pose]
        recs = list(P["groups"].values())
        M, cm, I = combine([(r["mass_kg"], r["cm_m"], r["I_cm_kgm2"]) for r in recs])
        rows = compare(E, {"mass_kg": M, "cm_m": cm, "I_cm_kgm2": I})
        lines.append(format_compare(rows, f"== {pose}: alpha sim {E['alpha_deg']:.4f} deg, cad {P['alpha_deg']:.4f} deg =="))
        # pass/fail
        fails = []
        if abs(rows[0][4]) > TOL["mass_rel"]:
            fails.append(f"mass off by {100 * rows[0][4]:.2f}% (tol {100 * TOL['mass_rel']:.0f}%)")
        dcm = max(abs(r[3]) for r in rows[1:4])
        if dcm > TOL["cm_mm"]:
            fails.append(f"CM off by {dcm:.2f} mm (tol {TOL['cm_mm']:.1f} mm)")
        Imax = max(abs(E["I_cm_kgm2"][i][i]) for i in range(3))
        for name, s, c, d, rel in rows[4:]:
            if abs(d) > TOL["I_rel"] * Imax:
                fails.append(f"{name.split()[0]} off by {d:.3g} kg m^2 ({100 * d / Imax:.1f}% of the largest moment)")
        if abs(P["alpha_deg"] - E["alpha_deg"]) > 1e-3:
            fails.append("the CAD pose angle differs from the sim's")
        # groups by role
        roles = {}
        for r in recs:
            roles.setdefault(r.get("role", "other"), []).append(r)
        lines.append(f"{'group':<18}{'sim kg':>10}{'cad kg':>10}{'rel':>9}{'  CM shift (mm)'}")
        names = list(E.get("groups", {}).keys()) + [k for k in roles if k not in E.get("groups", {})]
        for g in names:
            eg = E.get("groups", {}).get(g)
            cg = roles.get(g)
            ms = eg["mass_kg"] if eg else 0.0
            if cg:
                Mg, cmg, _ = combine([(r["mass_kg"], r["cm_m"], r["I_cm_kgm2"]) for r in cg])
            else:
                Mg, cmg = 0.0, None
            rel = f"{100 * (Mg - ms) / ms:8.2f}%" if ms > 0 else "     new"
            shift = f"  {1e3 * norm(sub(cmg, eg['cm_m'])):.2f}" if (eg and cmg) else ""
            lines.append(f"{g:<18}{ms:>10.4f}{Mg:>10.4f}{rel:>9}{shift}")
        lines.append("PASS" if not fails else "CHECK: " + "; ".join(fails))
        lines.append("")
        ok_all = ok_all and not fails
        diag = [(r.get("role", "?"), xyz_convention(r)) for r in recs]
        diag = [(n, d) for n, d in diag if d[0] is not None]
        if diag:
            worst = max(d[1] for _, d in diag)
            lab = diag[0][1][0]
            lines.append(f"(Fusion XYZ moments read as {lab}; worst mismatch vs principal axes {worst:.2e} kg m^2)")
            lines.append("")
    if not lines:
        return "no poses in common between the CAD export and the sim values", False
    return "\n".join(lines).rstrip(), ok_all


def params_from_json(doc):
    """Flatten a cad_params.json document into the dict the geometry functions above take."""
    g = doc["geometry"]
    return {
        "stages": int(g["stages"]),
        "link_len": g["link_len_m"], "link_w": g["link_w_m"], "link_t": g["link_t_m"], "pin_d": g["pin_d_m"],
        "alpha_stow": math.radians(g["alpha_stow_deg"]), "alpha_final": math.radians(g["alpha_final_deg"]),
        "R_PB": g["R_PB"], "root": g["root_m"], "tip_dims": g["tip_dims_m"], "tip_offset": g["tip_offset_m"],
        "bus_dims": g["bus_dims_m"], "bus_center": g["bus_center_m"], "clearance": g["clearance_m"],
    }
