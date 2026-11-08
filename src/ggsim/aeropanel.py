"""Free-molecular panel aerodynamics with self-shadowing (v0.6), the ADBSat approach in Python.

Every face of the exposed boxes (bus, top section, boom strip) is split into sub-panels. For each flow
direction on a 5 deg grid, a sub-panel facing the flow is kept unless a ray from it toward the oncoming
flow hits another box (self-shadowing). Each lit sub-panel gets the Schaaf-Chambre hyperthermal
gas-surface interaction with accommodation sigma (normal and tangential equal):
    C_n = 2 (2 - sigma) g^2 + sigma sqrt(pi) g / s_w,     C_t = 2 sigma g sqrt(1 - g^2)
g = cosine between the flow and the inward normal, s_w = V / sqrt(2 k T_w / m) the wall speed ratio
(atomic oxygen, T_w = 300 K, V = 7.6 km/s gives s_w = 13.6). Forces are per dynamic pressure q = rho V^2 / 2.
The finite-speed-ratio (Sentman) terms this leaves out are a few percent at s ~ 7-8; accommodation is the
larger uncertainty (about 0.8 at 400 km, falling with altitude; 0.85 assumed).
The result is tabulated once per run (fixed, deployed shape) and interpolated bilinearly.
"""
from __future__ import annotations

import numpy as np

_FACES = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
K_B, AMU = 1.380649e-23, 1.66053907e-27


def ray_hits_box(P, d, c, h):
    """P (n,3) ray origins, d (3,) direction, box center c and half-size h: True where the ray (t > eps) hits."""
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = np.where(np.abs(d) > 1e-12, 1.0 / d, np.inf)
        t1 = (c - h - P) * inv
        t2 = (c + h - P) * inv
    tmin = np.where(np.isnan(t1), -np.inf, np.minimum(t1, t2))
    tmax = np.where(np.isnan(t2), np.inf, np.maximum(t1, t2))
    # zero direction components: inside the slab -> (-inf, inf), outside -> miss
    par = np.abs(d) <= 1e-12
    inside = (P >= c - h) & (P <= c + h)
    tmin = np.where(par, np.where(inside, -np.inf, np.inf), tmin)
    tmax = np.where(par, np.where(inside, np.inf, -np.inf), tmax)
    t_in = tmin.max(axis=1); t_out = tmax.min(axis=1)
    return (t_out >= np.maximum(t_in, 1e-9))


class PanelAero:
    def __init__(self, boxes, sigma=0.85, wall_T=300.0, cd_fallback=2.2, v_rel=7600.0, mol_amu=16.0,
                 n_sub=6, step_deg=5.0):
        self.boxes = [(np.asarray(c, float), np.asarray(d, float)) for c, d in boxes]
        self.sigma = float(sigma)
        self.s_w = v_rel / np.sqrt(2 * K_B * wall_T / (mol_amu * AMU))
        self.step = float(step_deg)
        self.az = np.arange(0.0, 360.0 + 1e-9, self.step)
        self.el = np.arange(-90.0, 90.0 + 1e-9, self.step)
        nb = len(self.boxes)
        self.CF = np.zeros((len(self.az), len(self.el), nb, 3))
        self.CT = np.zeros((len(self.az), len(self.el), nb, 3))
        panels = self._panels(n_sub)
        for i, az in enumerate(np.radians(self.az)):
            for j, el in enumerate(np.radians(self.el)):
                vh = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
                F, T = self._evaluate(vh, panels)
                self.CF[i, j], self.CT[i, j] = F, T

    def _panels(self, n):
        out = []          # (box index, points (k,3), normal, area per point)
        for b, (c, d) in enumerate(self.boxes):
            h = d / 2
            for nrm in _FACES:
                ax = int(np.argmax(np.abs(nrm)))
                o = [k for k in range(3) if k != ax]
                u = (np.arange(n) + 0.5) / n - 0.5
                U, V = np.meshgrid(u, u, indexing="ij")
                P = np.zeros((n * n, 3))
                P[:, ax] = c[ax] + nrm[ax] * h[ax]
                P[:, o[0]] = c[o[0]] + U.ravel() * d[o[0]]
                P[:, o[1]] = c[o[1]] + V.ravel() * d[o[1]]
                out.append((b, P, nrm, d[o[0]] * d[o[1]] / (n * n)))
        return out

    def _evaluate(self, vh, panels):
        nb = len(self.boxes)
        F = np.zeros((nb, 3)); T = np.zeros((nb, 3))
        sg = self.sigma
        for b, P, nrm, dA in panels:
            g = float(nrm @ vh)                       # > 0: the face meets the oncoming flow
            if g <= 1e-12:
                continue
            lit = np.ones(len(P), bool)
            for b2, (c2, d2) in enumerate(self.boxes):
                if b2 == b:
                    continue
                lit &= ~ray_hits_box(P + 1e-7 * nrm, vh, c2, d2 / 2)
            if not lit.any():
                continue
            Cn = 2 * (2 - sg) * g * g + sg * np.sqrt(np.pi) * g / self.s_w
            Ct = 2 * sg * g * np.sqrt(max(1 - g * g, 0.0))
            flow = -vh                                 # air velocity relative to the spacecraft (direction)
            tang = flow - (flow @ nrm) * nrm
            tn = np.linalg.norm(tang)
            f = -Cn * nrm + (Ct * tang / tn if tn > 1e-12 else 0.0)
            Pl = P[lit]
            F[b] += f * dA * len(Pl)
            T[b] += np.cross(Pl, f * dA).sum(axis=0)
        return F, T

    def _interp(self, vh):
        el = np.degrees(np.arcsin(np.clip(vh[2], -1, 1)))
        az = np.degrees(np.arctan2(vh[1], vh[0])) % 360.0
        i = min(int(az / self.step), len(self.az) - 2); fi = az / self.step - i
        j = min(int((el + 90.0) / self.step), len(self.el) - 2); fj = (el + 90.0) / self.step - j
        w = [(i, j, (1 - fi) * (1 - fj)), (i + 1, j, fi * (1 - fj)), (i, j + 1, (1 - fi) * fj), (i + 1, j + 1, fi * fj)]
        CF = sum(wk * self.CF[a, b] for a, b, wk in w)
        CT = sum(wk * self.CT[a, b] for a, b, wk in w)
        return CF, CT

    def forces(self, vh, q):
        """Per box (point on the line of action, force) in B, for unit relative velocity vh and dynamic pressure q."""
        CF, CT = self._interp(vh)
        out = []
        for k in range(len(self.boxes)):
            Fk, Tk = q * CF[k], q * CT[k]
            f2 = Fk @ Fk
            p = np.cross(Fk, Tk) / f2 if f2 > 0 else self.boxes[k][0]
            out.append((p, Fk))
        return out

    def force_coefficient(self, vh, ref_area):
        CF, _ = self._interp(vh)
        return float(-(CF.sum(axis=0) @ vh) / ref_area)

    @staticmethod
    def as_boxes(fb, n):
        return fb
