"""System mass properties in the bus-fixed frame B as functions of the pantograph angle alpha.

Every component (bus, links, tip, base mass) is included about the instantaneous system CM, so
the relative angular momentum h_s = A(alpha) * alpha_dot (Rev C eq. 8) has no hidden terms.
Frame B: origin at the bus geometric center, axes along the bus edges, +Z out of the boom face.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import MATERIAL_DENSITY
from .frames import cross_rows, rot
from .pantograph import Pantograph

E3 = np.eye(3)


def box_inertia(m, a, b, c):
    return m / 12.0 * np.diag([b * b + c * c, a * a + c * c, a * a + b * b])


def rod_inertia(m, l, e):
    return m * l * l / 12.0 * (E3 - np.outer(e, e))


@dataclass
class Props:
    alpha: float
    mass: float
    cm: np.ndarray        # system CM in B
    I: np.ndarray         # inertia about system CM, in B
    A: np.ndarray         # h_s = A * alpha_dot
    Mss: float            # relative kinetic energy T_rel = 0.5 * Mss * alpha_dot^2
    tip_pos: np.ndarray   # tip-mass center in B


class MassModel:
    def __init__(self, cfg: dict):
        b, p, m = cfg["bus"], cfg["pantograph"], cfg["masses"]
        self.dims = np.array(b["dims_m"], float)
        self.m_bus = float(b["mass_kg"])
        self.bus_c = np.array(b["cm_offset_m"], float)
        self.I_bus = box_inertia(self.m_bus, *self.dims)
        self.pg = Pantograph(p["stages"], p["link_len_m"], p["link_w_m"], p["link_t_m"],
                             MATERIAL_DENSITY[p["material"]], p["pin_mass_kg"])
        self.a_stow = np.radians(p["alpha_stow_deg"])
        self.a_final = np.radians(p["alpha_final_deg"])
        self.m_tip = float(m["tip_kg"])
        if m["tip_dims_m"] is not None:                 # box tip (e.g. the detached top section)
            self.tip_dims = np.array(m["tip_dims_m"], float)
            self.tip_a = float(self.tip_dims[2])
            self.I_tip = box_inertia(self.m_tip, *self.tip_dims)
        else:                                           # cube tip
            self.tip_a = float(m["tip_size_m"])
            self.tip_dims = np.full(3, self.tip_a)
            self.I_tip = self.m_tip * self.tip_a**2 / 6.0 * E3
        self.tip_offset = np.array(m["tip_offset_m"], float)   # tip center relative to the pantograph end, in B
        # crossbar: two halves of the tip at +/- spread along a body axis (v0.5, from gg_sim.py tip_spread)
        self.tip_spread = float(m.get("tip_spread_m", 0.0))
        self.tip_spread_ax = np.eye(3)[{"x": 0, "y": 1}[m.get("tip_spread_axis", "x")]]
        self.m_base = float(m["base_kg"])
        ox, oy = p["mount_offset_m"]
        tx, ty = np.radians(p["mount_tilt_deg"])
        # R maps pantograph-frame components to B: scissor plane yawed about Z, then small misalignment
        yaw = np.radians(p["plane_yaw_deg"])
        Rz = np.array([[np.cos(yaw), -np.sin(yaw), 0.0], [np.sin(yaw), np.cos(yaw), 0.0], [0.0, 0.0, 1.0]])
        self.R = (rot(1, ty) @ rot(0, tx)).T @ Rz
        c = self.dims[2]
        # bus.cm_offset_m is the center of the bus box (and its CM) in B; drag boxes already used it, so
        # flush and face mounts now measure from that box's top face too (v0.3 used z = c/2 regardless).
        zc = float(self.bus_c[2])
        if p["mount"] == "flush":
            z_root = zc + c / 2 - self.pg.length(self.a_stow) - self.tip_a
        elif p["mount"] == "face":
            z_root = zc + c / 2
        elif p["mount"] == "custom":
            z_root = float(p["mount_z_m"])
        else:
            raise ValueError("pantograph.mount must be 'flush', 'face' or 'custom'")
        self.root = np.array([ox, oy, z_root])
        self.drag_area = p.get("drag_area", "box")
        if self.drag_area not in ("box", "links"):
            raise ValueError("pantograph.drag_area must be 'box' or 'links'")
        if m["base_position"] == "root":
            self.base_pos = self.root.copy()
        else:
            self.base_pos = np.array([0.0, 0.0, -c / 2])
        self.total_mass = self.m_bus + self.pg.mass + self.m_tip + self.m_base
        self._cache = {}

    # ------------------------------------------------------------------
    def _components(self, a):
        """Positions, d(position)/d(alpha), own inertias, spin-per-alpha_dot, masses (all in B)."""
        pg, R = self.pg, self.R
        cP, eP, sgn = pg.links(a)
        dcP = pg.link_center_rates(a)
        pos = [self.bus_c[None, :], (self.root + cP @ R.T)]
        dpos = [np.zeros((1, 3)), dcP @ R.T]
        mass = [np.array([self.m_bus]), np.full(pg.n_links, pg.m_link)]
        eB = eP @ R.T
        Iown = [self.I_bus[None], pg.m_link * pg.l**2 / 12.0 * (E3[None] - eB[:, :, None] * eB[:, None, :])]
        spin = [np.zeros((1, 3)), np.outer(sgn, R @ np.array([0.0, 1.0, 0.0]))]
        tip_P = np.array([0.0, 0.0, pg.length(a) + self.tip_a / 2])
        dtip_P = np.array([0.0, 0.0, pg.dlength(a)])
        tipB = self.root + R @ tip_P + self.tip_offset
        if self.tip_spread > 0:
            off = self.tip_spread * self.tip_spread_ax
            pos.append(np.vstack([tipB + off, tipB - off])); dpos.append(np.vstack([R @ dtip_P] * 2))
            mass.append(np.full(2, self.m_tip / 2)); Iown.append(np.stack([self.I_tip / 2] * 2))
            spin.append(np.zeros((2, 3)))
        else:
            pos.append(tipB[None]); dpos.append((R @ dtip_P)[None])
            mass.append(np.array([self.m_tip])); Iown.append(self.I_tip[None]); spin.append(np.zeros((1, 3)))
        if self.m_base > 0:
            pos.append(self.base_pos[None]); dpos.append(np.zeros((1, 3)))
            mass.append(np.array([self.m_base])); Iown.append(np.zeros((1, 3, 3))); spin.append(np.zeros((1, 3)))
        return (np.vstack(pos), np.vstack(dpos), np.concatenate(mass), np.concatenate(Iown),
                np.vstack(spin), tipB)

    def props(self, a: float) -> Props:
        key = round(float(a), 15)
        if key in self._cache:
            return self._cache[key]
        pos, dpos, m, Iown, spin, tip = self._components(a)
        M = m.sum()
        cm = (m[:, None] * pos).sum(0) / M
        dcm = (m[:, None] * dpos).sum(0) / M
        r = pos - cm
        v = dpos - dcm
        r2 = (r * r).sum(1)
        I = Iown.sum(0) + (m[:, None, None] * (r2[:, None, None] * E3 - r[:, :, None] * r[:, None, :])).sum(0)
        A = (m[:, None] * cross_rows(r, v)).sum(0) + np.einsum("nij,nj->i", Iown, spin)
        Mss = float((m * (v * v).sum(1)).sum() + np.einsum("ni,nij,nj->", spin, Iown, spin))
        out = Props(float(a), float(M), cm, I, A, Mss, tip)
        if len(self._cache) >= 4096:          # evict everything except the two end states
            keep = {round(float(self.a_stow), 15), round(float(self.a_final), 15)}
            self._cache = {k: v for k, v in self._cache.items() if k in keep}
        self._cache[key] = out
        return out

    def derivs(self, a: float, h: float = 1e-3):
        """dI/da, dA/da, dMss/da by a 5-point central stencil."""
        P = [self.props(a + k * h) for k in (-2, -1, 1, 2)]
        def d5(f):
            return (f(P[0]) - 8 * f(P[1]) + 8 * f(P[2]) - f(P[3])) / (12 * h)
        return d5(lambda p: p.I), d5(lambda p: p.A), d5(lambda p: p.Mss)

    @property
    def boom_mass(self):
        return self.pg.mass

    def drag_boxes(self, a):
        """(center, dims) of exposed boxes in B: bus, pantograph beyond the +Z face, tip cube."""
        P = self.props(a)
        z0 = self.bus_c[2] + self.dims[2] / 2               # top of the main body
        z1 = P.tip_pos[2] - self.tip_a / 2
        wf = self.pg.l * np.sin(a) + self.pg.w * np.cos(a)
        if self.drag_area == "links":
            # an open scissor: seen face-on, each height dz is crossed by two slanted links of width w
            wf = min(wf, 2.0 * self.pg.w / np.cos(a))
        tip_d = self.tip_dims + 2.0 * self.tip_spread * self.tip_spread_ax    # crossbar: one box spanning both halves
        out = [(self.bus_c, self.dims), (P.tip_pos, tip_d)]
        if z1 > z0:
            dims_B = np.abs(self.R) @ np.array([wf, 2 * self.pg.t, z1 - z0])
            out.append((np.array([self.root[0], self.root[1], 0.5 * (z0 + z1)]), dims_B))
        return out

    # convenience
    def boom_length_beyond_face(self, a):
        return float(self.props(a).tip_pos[2] + self.tip_a / 2 - (self.bus_c[2] + self.dims[2] / 2))

    def rise(self):
        """How far the tip (top section) moves up between stowed and deployed."""
        return float(self.props(self.a_final).tip_pos[2] - self.props(self.a_stow).tip_pos[2])


# ----------------------------------------------------------------------------------------------
class SlideModel:
    """Side-plate boom that pushes the detached top section up along +Z (the team's Oct 2026 sketch).

    Bodies (frame B, origin at the 2U geometric center, +Z up through the top section):
      lower body  : 100 x 100 x (227 - cap_h) mm box, fixed
      top section : 100 x 100 x cap_h box, carries the solar panels, translates +s along Z
      plate (boom): plate_dims = [thickness (x), width (y), length (z)], its outer face on the +X side;
                    moves with the top section when plate_moves, otherwise stays with the lower body.
    Generalized coordinate s = extension (m), 0 when stowed.
    """

    def __init__(self, cfg: dict):
        b, s = cfg["bus"], cfg["slide"]
        self.dims = np.array(b["dims_m"], float)
        a, _, c = self.dims
        self.cap_h = float(s["cap_h_m"])
        self.m_low, self.m_cap, self.m_plate = float(s["lower_kg"]), float(s["cap_kg"]), float(s["plate_kg"])
        t, w, L = s["plate_dims_m"]
        self.plate_dims = np.array([t, w, L], float)
        self.plate_moves = bool(s["plate_moves"])
        self.low_c = np.array([0.0, 0.0, -self.cap_h / 2])
        self.low_dims = np.array([a, a, c - self.cap_h])
        self.cap_c0 = np.array([0.0, 0.0, c / 2 - self.cap_h / 2])
        self.cap_dims = np.array([a, a, self.cap_h])
        x_plate = a / 2 - t / 2 if s["plate_inside_envelope"] else a / 2 + t / 2
        self.plate_c0 = np.array([x_plate, 0.0, c / 2 - L / 2])
        self.a_stow, self.a_final = 0.0, float(s["stroke_m"])
        self.total_mass = self.m_low + self.m_cap + self.m_plate
        self.boom_mass = self.m_plate
        self.pg = None
        self.tip_a = self.cap_h
        self.I_low = box_inertia(self.m_low, *self.low_dims)
        self.I_cap = box_inertia(self.m_cap, *self.cap_dims)
        self.I_plate = box_inertia(self.m_plate, *self.plate_dims)

    def _bodies(self, s):
        ez = np.array([0.0, 0.0, 1.0])
        pm = 1.0 if self.plate_moves else 0.0
        return [(self.m_low, self.low_c, np.zeros(3), self.I_low, self.low_dims),
                (self.m_cap, self.cap_c0 + s * ez, ez, self.I_cap, self.cap_dims),
                (self.m_plate, self.plate_c0 + pm * s * ez, pm * ez, self.I_plate, self.plate_dims)]

    def props(self, s: float) -> Props:
        bd = self._bodies(s)
        m = np.array([x[0] for x in bd]); pos = np.array([x[1] for x in bd]); dpos = np.array([x[2] for x in bd])
        M = m.sum(); cm = (m[:, None] * pos).sum(0) / M; dcm = (m[:, None] * dpos).sum(0) / M
        r, v = pos - cm, dpos - dcm
        I = sum(x[3] for x in bd) + sum(mi * ((ri @ ri) * E3 - np.outer(ri, ri)) for mi, ri in zip(m, r))
        A = (m[:, None] * cross_rows(r, v)).sum(0)
        Mss = float((m * (v * v).sum(1)).sum())
        return Props(float(s), float(M), cm, I, A, Mss, self.cap_c0 + s * np.array([0, 0, 1.0]))

    def derivs(self, s: float, h: float = 1e-4):
        P = [self.props(s + k * h) for k in (-2, -1, 1, 2)]
        d5 = lambda f: (f(P[0]) - 8 * f(P[1]) + 8 * f(P[2]) - f(P[3])) / (12 * h)
        return d5(lambda p: p.I), d5(lambda p: p.A), d5(lambda p: p.Mss)

    def boom_length_beyond_face(self, s):
        return float(s)

    def drag_boxes(self, s):
        """(center, dims) of exposed boxes; the part of a moving plate still inside the guide is hidden."""
        boxes = [(self.low_c, self.low_dims), (self.cap_c0 + s * np.array([0, 0, 1.0]), self.cap_dims)]
        top_low = self.low_c[2] + self.low_dims[2] / 2
        pc = self.plate_c0 + (s if self.plate_moves else 0.0) * np.array([0, 0, 1.0])
        z0, z1 = max(pc[2] - self.plate_dims[2] / 2, top_low), pc[2] + self.plate_dims[2] / 2
        z1 = min(z1, self.cap_c0[2] - self.cap_h / 2 + s)   # gap between lower body and top section
        if z1 > z0:
            boxes.append((np.array([pc[0], 0.0, 0.5 * (z0 + z1)]), np.array([self.plate_dims[0], self.plate_dims[1], z1 - z0])))
        return boxes
