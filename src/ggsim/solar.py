"""Power from solar-cell shards on the pantograph links (v0.6.2).

Cells sit on the outward face of every link: the +alpha layer's faces point along +y of the pantograph frame P,
the -alpha layer's along -y, so whichever side faces the Sun is lit. Each face carries A_face of working cell
(fill x the free area between the hole keep-outs, the Deployment Lab's layout). Power on one face:

    P = S eta (1 + tc (T - 25)) A_face [ max(0, n.s) f_lit + a max(0, s.r) F(n) ]

S = 1361 W/m^2 (AM0), n the face's outward normal, s the Sun direction, f_lit the share of sample points on the
face whose ray toward the Sun misses the body and the top section (ray cast against their boxes), zero inside
Earth's cylindrical shadow. The second term is Earth albedo a (0.30 mean) with the sub-satellite Sun cosine and
F(n) the view factor from a flat plate to the Earth disc, integrated numerically once per altitude. Cell angle
response is taken as the cosine (no cover glass losses at grazing angles), the albedo term is the usual crude
one (Lambertian, uniform, no terminator shape) and is reported separately. Links do not shade each other: lit
faces of one layer are coplanar and the other layer is behind them.
"""
from __future__ import annotations

import numpy as np

from . import environment as env
from . import frames as F
from .aeropanel import ray_hits_box

S_SUN = 1361.0
R_EARTH_MEAN = 6371.0e3

# Same presets as the Deployment Lab (deploy_lab/src/engine.js SOLAR_CELLS): AM0 efficiency at 25 C, power change per C
CELLS = {
    "silicon_scrap": {"eta": 0.155, "tc_per_K": -0.0045,
                      "note": "Broken mono/poly offcuts sold by weight; 0.5-0.6 V per piece; test each piece"},
    "spectrolab_tasc": {"eta": 0.26, "tc_per_K": -0.0022,
                        "note": "Triple junction, 2.277 cm^2 each, 2.19 V / 28 mA at max power (AM0)"},
    "solarbit_kxob25": {"eta": 0.155, "tc_per_K": -0.0045,
                        "note": "ANYSOLAR KXOB25-05X3F, 23 x 8 mm, 30.7 mW at AM1.5"},
}

DEFAULTS = {"cell": "silicon_scrap", "eta": None, "tc_per_K": None, "T_C": 40.0, "fill": 0.6,
            "link_overall_m": None, "keep_d_m": 0.008, "edge_m": 0.0005, "layer_gap_m": 0.007,
            "cell_area_per_face_m2": None, "albedo": 0.30, "shading": True, "points_along": 9, "points_across": 2}


def free_area(L, l, W, keep, edge=0.0005):
    """Free face area between the three hole keep-outs (bands under 3 mm dropped), as in the Lab's shardLayout."""
    cuts = [(-L / 2 + edge, -l / 2 - keep / 2), (-l / 2 + keep / 2, -keep / 2), (keep / 2, l / 2 - keep / 2),
            (l / 2 + keep / 2, L / 2 - edge)]
    return sum(b - a for a, b in cuts if b - a > 0.003) * (W - 2 * edge)


_VF = {}


def view_factor_table(alt_m, n_lam=181, n_th=500, n_ph=720):
    """F(lambda): view factor from a flat plate at altitude alt_m to the Earth, lambda = angle of its normal from nadir."""
    key = round(alt_m, 0)
    if key in _VF:
        return _VF[key]
    H = 1.0 + alt_m / R_EARTH_MEAN
    th_max = np.arccos(1.0 / H)
    th = (np.arange(n_th) + 0.5) * th_max / n_th
    ph = (np.arange(n_ph) + 0.5) * 2 * np.pi / n_ph
    T, P = np.meshgrid(th, ph, indexing="ij")
    p = np.stack([np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)], -1)
    d = p - np.array([0.0, 0.0, H])
    dn = np.linalg.norm(d, axis=-1)
    cos2 = np.einsum("ijk,ijk->ij", p, -d) / dn
    dA = np.sin(T) * (th_max / n_th) * (2 * np.pi / n_ph)
    lams = np.radians(np.linspace(0, 180, n_lam))
    out = np.empty(n_lam)
    for i, lam in enumerate(lams):
        n = np.array([np.sin(lam), 0.0, -np.cos(lam)])
        cos1 = np.clip(np.einsum("ijk,k->ij", d, n) / dn, 0.0, None)
        out[i] = float((cos1 * np.clip(cos2, 0, None) / dn**2 * dA).sum() / np.pi)
    _VF[key] = (lams, out)
    return _VF[key]


class BoomSolar:
    def __init__(self, mm, scfg: dict | None = None, alt_m: float = 550e3):
        c = dict(DEFAULTS)
        c.update(scfg or {})
        cell = CELLS.get(c["cell"], {})
        self.eta = float(c["eta"] if c["eta"] is not None else cell["eta"])
        self.tc = float(c["tc_per_K"] if c["tc_per_K"] is not None else cell["tc_per_K"])
        self.T = float(c["T_C"])
        self.Pd = S_SUN * self.eta * (1 + self.tc * (self.T - 25.0))      # W per m^2 of cell at normal Sun
        self.mm, pg = mm, mm.pg
        self.l, self.w, self.t = pg.l, pg.w, pg.t
        self.L = float(c["link_overall_m"] if c["link_overall_m"] is not None else pg.l + pg.w)
        self.free = free_area(self.L, self.l, self.w, float(c["keep_d_m"]), float(c["edge_m"]))
        self.A_face = float(c["cell_area_per_face_m2"] if c["cell_area_per_face_m2"] is not None else c["fill"] * self.free)
        self.gap = float(c["layer_gap_m"])
        self.albedo = float(c["albedo"])
        self.shading = bool(c["shading"])
        self.na, self.nc = int(c["points_along"]), int(c["points_across"])
        self.vf = view_factor_table(alt_m)
        self.n_faces = 2 * pg.N
        self.cfg = c
        self._geo = {}

    @property
    def area_total(self):
        return self.n_faces * self.A_face

    def faces(self, a):
        """Outward normals (2N,3), sample points (2N, na*nc, 3) in B, and the shading boxes, at link angle a."""
        key = round(float(a), 12)
        if key in self._geo:
            return self._geo[key]
        mm, pg, R = self.mm, self.mm.pg, self.mm.R
        cP, eP, _ = pg.links(a)
        s = np.where(np.arange(pg.n_links) % 2 == 0, 1.0, -1.0)
        cP = cP.copy()
        cP[:, 1] = s * (self.t + self.gap / 2)                          # outward face plane of each layer
        yB = R @ np.array([0.0, 1.0, 0.0])
        n = s[:, None] * yB[None, :]
        e = eP @ R.T
        wdir = np.cross(n, e)
        c = mm.root + cP @ R.T
        u = (np.arange(self.na) + 0.5) / self.na * self.L - self.L / 2
        v = ((np.arange(self.nc) + 0.5) / self.nc - 0.5) * self.w
        U, V = np.meshgrid(u, v, indexing="ij")
        pts = c[:, None, :] + U.ravel()[None, :, None] * e[:, None, :] + V.ravel()[None, :, None] * wdir[:, None, :]
        boxes = [b for b in mm.drag_boxes(a)[:2]]                       # bus and top section (not the boom strip)
        out = (n, pts, [(np.asarray(cb, float), np.asarray(db, float) / 2) for cb, db in boxes])
        if len(self._geo) > 64:
            self._geo.clear()
        self._geo[key] = out
        return out

    def _lam(self, n, nadir_B):
        return np.arccos(np.clip(n @ nadir_B, -1.0, 1.0))

    def power(self, s_B, a, dark=False, nadir_B=None, sun_zenith_cos=0.0):
        """(direct W, albedo W, lit share of the faces turned to the Sun) for the Sun direction s_B in B."""
        n, pts, boxes = self.faces(a)
        cosi = n @ s_B
        on = cosi > 1e-9
        lit = np.zeros(len(n))
        if not dark and on.any():
            lit[on] = 1.0
            if self.shading:
                P = pts[on].reshape(-1, 3)
                hit = np.zeros(len(P), bool)
                for cb, hb in boxes:
                    hit |= ray_hits_box(P, s_B, cb, hb)
                lit[on] = 1.0 - hit.reshape(on.sum(), -1).mean(1)
        direct = 0.0 if dark else float(self.Pd * self.A_face * (np.clip(cosi, 0, None) * lit).sum())
        alb = 0.0
        if self.albedo > 0 and nadir_B is not None and sun_zenith_cos > 0:
            Fv = np.interp(self._lam(n, nadir_B), *self.vf)
            alb = float(self.Pd * self.A_face * self.albedo * sun_zenith_cos * Fv.sum())
        share = float(lit[on].mean()) if (on.any() and not dark) else float("nan")
        return direct, alb, share

    def history(self, model, t, Y, sun=None):
        """Power along a ggsim run. sun(t, r_I, v_I) -> unit Sun vector (inertial); default: the run's ephemeris."""
        if sun is None:
            ep, lam = model._epoch, model.env.get("sun_lambda_deg")
            sun = lambda ti, r, v: env.sun_I(ti, ep, lam)
        out = {k: np.empty(len(t)) for k in ("direct_W", "albedo_W", "lit_share", "dark", "sun_to_face_deg")}
        for i, (ti, yi) in enumerate(zip(t, Y)):
            r_I, v_I = model.orbit.state(ti)
            s_I = sun(ti, r_I, v_I)
            C_IB = F.q_to_dcm(yi[:4])
            s_B = C_IB.T @ s_I
            rh = r_I / np.linalg.norm(r_I)
            dark = env.in_shadow(r_I, s_I)
            d, al, sh = self.power(s_B, model.profile(ti)[0], dark, -(C_IB.T @ rh), float(max(0.0, rh @ s_I)))
            out["direct_W"][i], out["albedo_W"][i], out["lit_share"][i], out["dark"][i] = d, al, sh, dark
            nB = self.faces(model.profile(ti)[0])[0][0]                    # angle between the Sun and the lit side's normal
            out["sun_to_face_deg"][i] = np.degrees(np.arccos(np.clip(abs(nB @ s_B), 0, 1)))
        out["total_W"] = out["direct_W"] + out["albedo_W"]
        return out

    def ideal_orbit(self, beta_deg, yaw_deg, alt_m=550e3, n=720, a=None, shading=None, albedo=None):
        """Orbit with an ideal attitude: boom (+z_B) to zenith, body x (the link face normal for plane_yaw 90)
        yawed yaw_deg from the flight direction toward the orbit normal. Sun at beta_deg from the orbit plane."""
        a = self.mm.a_final if a is None else a
        sh0, al0 = self.shading, self.albedo
        if shading is not None:
            self.shading = shading
        if albedo is not None:
            self.albedo = albedo
        b, y = np.radians(beta_deg), np.radians(yaw_deg)
        s = np.array([np.cos(b), 0.0, np.sin(b)])
        r = 6378.137e3 + alt_m                                         # orbit radius from the equatorial radius, as in orbit.py
        D, A, L = np.empty(n), np.empty(n), np.empty(n)
        for i in range(n):
            u = 2 * np.pi * i / n
            rh = np.array([np.cos(u), np.sin(u), 0.0]); th = np.array([-np.sin(u), np.cos(u), 0.0])
            zB = rh
            xB = np.cos(y) * th + np.sin(y) * np.array([0.0, 0.0, 1.0])
            yB = np.cross(zB, xB)
            C = np.vstack([xB, yB, zB])                                  # rows: body axes in I -> C_BI
            dark = env.in_shadow(r * rh, s)
            D[i], A[i], L[i] = self.power(C @ s, a, dark, C @ -rh, float(max(0.0, rh @ s)))
        self.shading, self.albedo = sh0, al0
        return {"direct_W": D, "albedo_W": A, "total_W": D + A, "lit_share": L,
                "avg_direct_W": float(D.mean()), "avg_total_W": float((D + A).mean()), "peak_W": float((D + A).max())}
