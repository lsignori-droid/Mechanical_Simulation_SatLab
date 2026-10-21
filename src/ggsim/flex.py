"""Flexible pantograph boom: finite-element vibration modes and their coupling into the attitude motion.

Structure model (deployed boom, fixed link angle)
- Every link is a 3D Euler-Bernoulli frame member (axial, two bending planes, torsion), split into
  `elements_per_half_link` elements on each side of its center pin. Section: in-plane width w,
  out-of-plane thickness t (the weak bending axis).
- Every pin is a joint spring between the two link nodes it joins, acting at the pin: stiff in
  translation (pin bending in series with hole bearing), stiff-ish against rocking about the two axes
  perpendicular to the pin (bearing of the pin over the hole length), and free to turn about the pin.
- Root: one pin fixed to the main body, the other on a slider locked by the actuator (spring
  `actuator_k_Npm` along the slide). Top: the top section is a rigid body joined by one fixed pin and
  one slider pin, the mirror of the root.
- Main body and top section are rigid nodes carrying their mass and inertia. Pin masses are lumped at
  the pins.

Coupling into the attitude equations (hybrid coordinates, Likins / JPL TM 33-493)
- Modes are computed with the main body free to translate but not to rotate. For mass-normalized
  modes phi_k with natural frequency Omega_k:
      I w' + delta^T eta'' = T_ext - w x (I w + delta^T eta')
      eta'' + 2 zeta Omega eta' + Omega^2 eta + delta w' = Q
  delta_k = angular momentum about the system CM of mode k at unit modal rate. Q holds the modal
  forces from gravity gradient (tidal field acting on every node, including its small stiffness
  effect) and drag (main body, pantograph strip, top section). Torques applied to the main body
  (magnetorquer, residual dipole) enter only through the first equation.
- With every mode kept, the eigenvalues of this hybrid system equal the free-free elastic modes of the
  whole spacecraft. tests/test_flex.py checks that.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import eigh

from .config import MATERIAL_DENSITY, MATERIAL_E
from .massprops import box_inertia

NU = 0.33  # Poisson ratio for the link material (shear modulus G = E / 2(1 + nu))


# ----------------------------------------------------------------------------- frame element
def beam_stiffness(E, G, A, Iy, Iz, J, L):
    """12x12 local stiffness. DOF order per node: u, v, w, rx, ry, rz. Bending in x-y uses Iz, in x-z uses Iy."""
    k = np.zeros((12, 12))
    a = E * A / L
    k[0, 0] = k[6, 6] = a; k[0, 6] = k[6, 0] = -a
    t = G * J / L
    k[3, 3] = k[9, 9] = t; k[3, 9] = k[9, 3] = -t
    z = E * Iz / L**3                     # v, rz
    idx = [1, 5, 7, 11]
    kz = z * np.array([[12, 6 * L, -12, 6 * L], [6 * L, 4 * L * L, -6 * L, 2 * L * L],
                       [-12, -6 * L, 12, -6 * L], [6 * L, 2 * L * L, -6 * L, 4 * L * L]])
    y = E * Iy / L**3                     # w, ry
    idy = [2, 4, 8, 10]
    ky = y * np.array([[12, -6 * L, -12, -6 * L], [-6 * L, 4 * L * L, 6 * L, 2 * L * L],
                       [-12, 6 * L, 12, 6 * L], [-6 * L, 2 * L * L, 6 * L, 4 * L * L]])
    for M, ids in ((kz, idx), (ky, idy)):
        for i in range(4):
            for j in range(4):
                k[ids[i], ids[j]] += M[i, j]
    return k


def beam_mass(rho, A, Iy, Iz, L):
    """12x12 consistent mass (Przemieniecki), torsional inertia rho*(Iy+Iz)*L."""
    m = rho * A * L
    M = np.zeros((12, 12))
    M[0, 0] = M[6, 6] = m / 3; M[0, 6] = M[6, 0] = m / 6
    jt = rho * (Iy + Iz) * L
    M[3, 3] = M[9, 9] = jt / 3; M[3, 9] = M[9, 3] = jt / 6
    c = m / 420
    mz = c * np.array([[156, 22 * L, 54, -13 * L], [22 * L, 4 * L * L, 13 * L, -3 * L * L],
                       [54, 13 * L, 156, -22 * L], [-13 * L, -3 * L * L, -22 * L, 4 * L * L]])
    my = c * np.array([[156, -22 * L, 54, 13 * L], [-22 * L, 4 * L * L, -13 * L, -3 * L * L],
                       [54, -13 * L, 156, 22 * L], [13 * L, -3 * L * L, 22 * L, 4 * L * L]])
    for Mm, ids in ((mz, [1, 5, 7, 11]), (my, [2, 4, 8, 10])):
        for i in range(4):
            for j in range(4):
                M[ids[i], ids[j]] += Mm[i, j]
    return M


def skew(r):
    return np.array([[0.0, -r[2], r[1]], [r[2], 0.0, -r[0]], [-r[1], r[0], 0.0]])


def rect_torsion_J(b, t):
    """Saint-Venant torsion constant of a b x t rectangle (b >= t), Roark's approximation."""
    b, t = max(b, t), min(b, t)
    return b * t**3 * (1.0 / 3.0 - 0.21 * (t / b) * (1.0 - t**4 / (12.0 * b**4)))


# ----------------------------------------------------------------------------- the boom model
class PantographFE:
    def __init__(self, cfg: dict, mm):
        """mm: the MassModel of the same config (geometry, frame B, deployed link angle)."""
        p, f = cfg["pantograph"], cfg["flex"]
        self.cfg, self.mm = cfg, mm
        pg = mm.pg
        self.N, self.l, self.w, self.t = pg.N, pg.l, pg.w, pg.t
        self.a = mm.a_final
        self.E = MATERIAL_E[p["material"]]
        self.rho = MATERIAL_DENSITY[p["material"]]
        self.G = self.E / (2 * (1 + NU))
        self.ne = int(f["elements_per_half_link"])
        d = p["pin_d_m"]
        self.pin_d = d
        self.m_pin = p["pin_mass_kg"]
        Ep = f["pin_E_Pa"]
        # joint stiffness (first-order; see module docstring)
        Ip = np.pi * d**4 / 64
        k_pin = 12 * Ep * Ip / self.t**3                 # pin as a guided beam across one layer
        k_bear = 0.5 * self.E * self.t                   # linearized pin-in-hole bearing, per hole
        self.k_tr = (1.0 / (1.0 / k_pin + 2.0 / k_bear)) if f["joint_k_trans_Npm"] is None else float(f["joint_k_trans_Npm"])
        k_rock_hole = 0.5 * self.E * self.t**3 / 12.0    # line contact over the hole length
        k_rock0 = k_rock_hole / 2.0 if f["joint_k_rock_Nmprad"] is None else float(f["joint_k_rock_Nmprad"])
        self.k_rock = k_rock0 * f["joint_fit_factor"]
        self.k_act = f["actuator_k_Npm"]
        self.zeta = f["damping_ratio"]
        self.R = mm.R
        self.n_pin = self.R @ np.array([0.0, 1.0, 0.0])     # pin axis = scissor-plane normal
        self.x_slide = self.R @ np.array([1.0, 0.0, 0.0])   # slide direction (in plane, across the boom)
        self._build()

    # ---- geometry -------------------------------------------------------------------------
    def _pos(self, pP):
        return self.mm.root + self.R @ np.asarray(pP, float)

    def node_layout(self, a):
        """Node positions (B) at link angle a: node 0 main body, node 1 top section, then each link's
        nodes bottom to top. Returns (positions list, links as (node ids, axis, layer))."""
        mm, N, l, t = self.mm, self.N, self.l, self.t
        h, xw = l * np.cos(a), l * np.sin(a)
        nodes = [mm.bus_c.copy(), mm.props(a).tip_pos.copy()]
        links = []
        ne2 = 2 * self.ne
        for k in range(N):
            for s_, (x0, x1, yl) in enumerate(((-xw / 2, xw / 2, +t / 2), (xw / 2, -xw / 2, -t / 2))):
                p0 = self._pos([x0, yl, k * h]); p1 = self._pos([x1, yl, (k + 1) * h])
                ids = []
                for j in range(ne2 + 1):
                    nodes.append(p0 + (p1 - p0) * j / ne2); ids.append(len(nodes) - 1)
                links.append((ids, (p1 - p0) / np.linalg.norm(p1 - p0), s_))
        return nodes, links

    def _build(self):
        mm, N, l, a, t, w = self.mm, self.N, self.l, self.a, self.t, self.w
        nodes, links = self.node_layout(a)
        self.hub, self.top = 0, 1
        self.nodes = np.array(nodes)
        self.nn = len(nodes)
        self.ndof = 6 * self.nn
        self.links = links
        K = np.zeros((self.ndof, self.ndof)); M = np.zeros((self.ndof, self.ndof))
        # rigid bodies
        for nid, m, I in ((self.hub, mm.m_bus, mm.I_bus), (self.top, mm.m_tip, mm.I_tip)):
            i = 6 * nid
            M[i:i + 3, i:i + 3] += m * np.eye(3); M[i + 3:i + 6, i + 3:i + 6] += I
        # links
        A, Iy, Iz = w * t, w * t**3 / 12, t * w**3 / 12     # local z = plane normal (weak axis)
        J = rect_torsion_J(w, t)
        ne2 = 2 * self.ne
        Le = l / ne2
        kl, ml = beam_stiffness(self.E, self.G, A, Iy, Iz, J, Le), beam_mass(self.rho, A, Iy, Iz, Le)
        for ids, ex, _ in links:
            ez = self.n_pin
            ey = np.cross(ez, ex)
            lam = np.vstack([ex, ey, ez])
            T = np.kron(np.eye(4), lam)
            kg, mg = T.T @ kl @ T, T.T @ ml @ T
            for j in range(ne2):
                dof = np.r_[6 * ids[j]:6 * ids[j] + 6, 6 * ids[j + 1]:6 * ids[j + 1] + 6]
                K[np.ix_(dof, dof)] += kg; M[np.ix_(dof, dof)] += mg
        # joints
        self.joint_rows = []          # (row vector, stiffness, kind) for the free-play estimate
        def L_(k_, s):   # link k_, layer s (0 = '+alpha' links, 1 = '-alpha')
            return links[2 * k_ + s][0]
        mid = self.ne
        def pin(na, nb, kinds=("fixed",), slide=False, ground_k_slide=0.0):
            pa, pb = self.nodes[na], self.nodes[nb]
            c = 0.5 * (pa + pb) if nb not in (self.hub, self.top) else pa
            dirs_t = [self.n_pin, self.x_slide, np.cross(self.n_pin, self.x_slide)]
            for d in dirs_t:
                k_ = self.k_tr
                kind = "trans_axial" if d is self.n_pin else "trans_radial"
                if slide and d is self.x_slide:
                    k_, kind = ground_k_slide, "slide"
                if k_ > 0:
                    self._spring(K, na, nb, c, d, k_, rot=False, kind=kind)
            for d in (self.x_slide, np.cross(self.n_pin, self.x_slide)):
                self._spring(K, na, nb, c, d, self.k_rock, rot=True, kind="rock")
            for n_ in (na, nb):
                if n_ not in (self.hub, self.top):
                    M[6 * n_:6 * n_ + 3, 6 * n_:6 * n_ + 3] += np.eye(3) * self.m_pin / (2 if nb not in (self.hub, self.top) else 1)
        for k in range(N):
            pin(L_(k, 0)[mid], L_(k, 1)[mid])                               # center pin
            if k < N - 1:
                pin(L_(k, 0)[-1], L_(k + 1, 1)[0])                          # +x side, between stages
                pin(L_(k, 1)[-1], L_(k + 1, 0)[0])                          # -x side
        pin(L_(0, 0)[0], self.hub)                                          # root fixed pin
        pin(L_(0, 1)[0], self.hub, slide=True, ground_k_slide=self.k_act)   # root slider, locked by the actuator
        pin(L_(N - 1, 0)[-1], self.top)                                     # top fixed pin
        pin(L_(N - 1, 1)[-1], self.top, slide=True, ground_k_slide=0.0)     # top slider, free to slide
        self.K, self.M = K, M
        # system CM and rigid-rotation map
        Tr = np.zeros((self.ndof, 3))
        for i in range(self.nn):
            Tr[6 * i:6 * i + 3] = np.eye(3)
        mtot = float(np.trace(Tr.T @ M @ Tr) / 3)
        pos = np.zeros(self.ndof)
        for i in range(self.nn):
            pos[6 * i:6 * i + 3] = self.nodes[i]
        self.cm = (Tr.T @ M @ pos) / mtot
        self.mass = mtot
        G = np.zeros((self.ndof, 3))
        for i in range(self.nn):
            G[6 * i:6 * i + 3] = -skew(self.nodes[i] - self.cm)
            G[6 * i + 3:6 * i + 6] = np.eye(3)
        self.Tr, self.Gr = Tr, G
        self.I = G.T @ M @ G

    def _spring(self, K, na, nb, c, d, k, rot, kind):
        """Spring of stiffness k on the relative motion of nodes na and nb at point c, along unit d."""
        row = np.zeros(self.ndof)
        for n_, sgn in ((na, 1.0), (nb, -1.0)):
            i = 6 * n_
            if rot:
                row[i + 3:i + 6] += sgn * d
            else:
                r = c - self.nodes[n_]
                row[i:i + 3] += sgn * d
                row[i + 3:i + 6] += sgn * (np.cross(r, d))     # d . (theta x r) = theta . (r x d)
        K += k * np.outer(row, row)
        self.joint_rows.append((row, k, kind))

    # ---- modes ---------------------------------------------------------------------------
    def _free_dofs(self, fix):
        fixed = set()
        if fix in ("hub_rotation", "cantilever"):
            fixed |= {6 * self.hub + j for j in (3, 4, 5)}
        if fix == "cantilever":
            fixed |= {6 * self.hub + j for j in (0, 1, 2)}
        return np.array([i for i in range(self.ndof) if i not in fixed])

    def modes(self, fix="hub_rotation", n=30, dense=False):
        """Lowest n elastic modes (rigid-body modes removed). Returns freqs (Hz) and Phi (ndof x n),
        mass-normalized. Shift-invert Lanczos keeps the low frequencies accurate despite the stiff joints;
        dense=True solves the full problem (all modes, used by the verification test)."""
        free = self._free_dofs(fix)
        Kf, Mf = self.K[np.ix_(free, free)], self.M[np.ix_(free, free)]
        n_rigid = {"free": 6, "hub_rotation": 3, "cantilever": 0}[fix]
        if dense or n + n_rigid >= len(free) - 1:
            lam, V = eigh(Kf, Mf)
        else:
            from scipy.sparse import csc_matrix
            from scipy.sparse.linalg import eigsh
            lam, V = eigsh(csc_matrix(Kf), k=n + n_rigid, M=csc_matrix(Mf), sigma=-1.0, which="LM")
            o = np.argsort(lam); lam, V = lam[o], V[:, o]
        R = V[:, :n_rigid]
        lam, V = lam[n_rigid:], V[:, n_rigid:]
        if not dense:
            lam, V = lam[:n], V[:, :n]
        if n_rigid:                                   # remove any rigid-body content, renormalize
            V = V - R @ np.linalg.solve(R.T @ Mf @ R, R.T @ Mf @ V)
            V = V / np.sqrt(np.einsum("ij,ij->j", V, Mf @ V))
        if lam[0] <= 1e-6:
            raise RuntimeError("structure has a zero-stiffness mechanism (check joint and actuator stiffness)")
        V = V * np.sign(V[np.argmax(np.abs(V), axis=0), np.arange(V.shape[1])])   # same sign on every call
        Phi = np.zeros((self.ndof, V.shape[1])); Phi[free] = V
        return np.sqrt(lam) / (2 * np.pi), Phi

    def classify(self, Phi):
        """Label each mode by where its kinetic energy goes: out-of-plane bending (along the pin axis),
        in-plane bending (across the boom in the scissor plane), axial, or torsion (out-of-plane motion
        that flips sign across the boom centerline, plus top-section spin). Repeated kinds get a count."""
        n, x, z = self.n_pin, self.x_slide, np.array([0.0, 0.0, 1.0])
        mdiag = np.array([self.M[6 * j, 6 * j] for j in range(self.nn)])
        s_off = np.array([(p - self.mm.root) @ x for p in self.nodes])
        # the top section is counted at the boom tip (on the pantograph axis), plus its rotation about it
        tipP = self.mm.root + self.R @ np.array([0.0, 0.0, self.N * self.l * np.cos(self.a)])
        d = self.nodes[self.top] - tipP
        Itp = self.mm.I_tip + self.mm.m_tip * (d @ d * np.eye(3) - np.outer(d, d))
        lnk = np.array([j not in (self.hub, self.top) for j in range(self.nn)])
        out, count = [], {}
        for k in range(Phi.shape[1]):
            U = Phi[:, k].reshape(-1, 6)
            th = U[self.top, 3:]
            ut = U[self.top, :3] - np.cross(th, d)            # motion of the tip point
            un, ux, uz = U[:, :3] @ n, U[:, :3] @ x, U[:, 2]
            ml = mdiag * lnk
            En, Ex, Ez = (ml * un**2).sum(), (ml * ux**2).sum(), (ml * uz**2).sum()
            rho = ((ml * un) @ s_off) / np.sqrt((ml * un**2).sum() * (ml * s_off**2).sum() + 1e-30)
            mt = self.mm.m_tip
            E = {"out-of-plane bending": En * (1 - rho**2) + mt * (ut @ n) ** 2 + (x @ Itp @ x) * (th @ x) ** 2,
                 "in-plane bending": Ex + mt * (ut @ x) ** 2 + (n @ Itp @ n) * (th @ n) ** 2,
                 "axial": Ez + mt * ut[2] ** 2,
                 "torsion": En * rho**2 + Itp[2, 2] * th[2] ** 2}
            lab = max(E, key=E.get)
            count[lab] = count.get(lab, 0) + 1
            out.append(f"{lab} {count[lab]}")
        return out

    # ---- hybrid-coordinate coupling ---------------------------------------------------------
    def hybrid(self, n_modes=12, f_max=None, dense=False):
        f, Phi = self.modes("hub_rotation", n=n_modes or 30, dense=dense)
        keep = np.ones(len(f), bool)
        if f_max is not None:
            keep &= f <= f_max
        idx = np.where(keep)[0]
        if n_modes is not None and not dense:
            idx = idx[:n_modes]
        f, Phi = f[idx], Phi[:, idx]
        M = self.M
        delta = Phi.T @ M @ self.Gr                     # m x 3
        lin_mom = Phi.T @ M @ self.Tr                   # m x 3, zero for these modes
        rho = np.zeros(self.ndof)
        for i in range(self.nn):
            rho[6 * i:6 * i + 3] = self.nodes[i] - self.cm
        C = np.zeros((3, 3, len(f))); D = np.zeros((3, 3, len(f), len(f)))
        MPhi = M @ Phi
        for a_ in range(3):
            for b_ in range(3):
                s = np.zeros(self.ndof); E = np.zeros((self.ndof, self.ndof))
                for i in range(self.nn):
                    s[6 * i + a_] = rho[6 * i + b_]
                    E[6 * i + a_, 6 * i + b_] = 1.0
                C[a_, b_] = Phi.T @ (M @ s)
                D[a_, b_] = MPhi.T @ E @ Phi
        link_nodes = [j for j in range(self.nn) if j not in (self.hub, self.top)]
        sel = lambda j: Phi[6 * j:6 * j + 3]            # noqa: E731
        return {
            "f_hz": f, "Omega": 2 * np.pi * f, "Phi": Phi, "labels": self.classify(Phi), "delta": delta, "lin_mom": lin_mom,
            "C_gg": C, "D_gg": D, "Phi_hub": sel(self.hub), "Phi_top": Phi[6 * self.top:6 * self.top + 6],
            "Phi_pg": sum(sel(j) for j in link_nodes) / len(link_nodes), "zeta": self.zeta, "I": self.I, "cm": self.cm,
        }

    # ---- static checks ----------------------------------------------------------------------
    def _cantilever(self):
        free = self._free_dofs("cantilever")
        return free, self.K[np.ix_(free, free)]

    def ground_sag(self, direction, g=9.80665):
        """Top-section deflection (m) of the boom held horizontally in 1 g, main body clamped (linear)."""
        free, Kc = self._cantilever()
        acc = np.zeros(self.ndof)
        for i in range(self.nn):
            acc[6 * i:6 * i + 3] = g * np.asarray(direction, float)
        F = (self.M @ acc)[free]
        u = np.zeros(self.ndof); u[free] = np.linalg.solve(Kc, F)
        return u[6 * self.top:6 * self.top + 3]

    def free_play(self, clearance_m):
        """Top-section free-play from pin clearance (linear influence of a gap at every joint).
        Radial gap +-c/2 in the two radial directions, rocking gap +-c/t about the two rocking axes.
        Returns worst-case (all gaps adding) and RSS (independent, uniform) for translation along the
        pin axis (out of plane), across the boom (in plane), along the boom, and tilt (rad)."""
        free, Kc = self._cantilever()
        rows = [(r, k, kind) for r, k, kind in self.joint_rows if kind in ("trans_radial", "rock")]
        gaps = np.array([clearance_m / 2 if kind == "trans_radial" else clearance_m / self.t for _, _, kind in rows])
        F = np.array([r * k for r, k, _ in rows]).T[free]
        U = np.zeros((self.ndof, len(rows))); U[free] = np.linalg.solve(Kc, F)
        i = 6 * self.top
        resp = {"out_of_plane_m": self.n_pin @ U[i:i + 3], "in_plane_m": self.x_slide @ U[i:i + 3],
                "axial_m": U[i + 2], "tilt_rad": np.linalg.norm(U[i + 3:i + 5], axis=0)}
        out = {}
        for k, v in resp.items():
            out[k + "_worst"] = float(np.sum(np.abs(v) * gaps))
            out[k + "_rss"] = float(np.sqrt(np.sum((v * gaps) ** 2) / 3.0))
        return out


def latch_field(fe, v_tip):
    """Nodal velocity field (B frame, relative to the main body) of the boom still extending at v_tip
    (m/s of top-section rise) at the moment the latch engages."""
    a, da = fe.a, 1e-6
    p1, _ = fe.node_layout(a + da); p0, _ = fe.node_layout(a - da)
    dpos = (np.array(p1) - np.array(p0)) / (2 * da)
    adot = -v_tip / (fe.N * fe.l * np.sin(a))
    v = np.zeros(fe.ndof)
    for i in range(fe.nn):
        if i == fe.hub:
            continue
        v[6 * i:6 * i + 3] = dpos[i] * adot
    # Make the field consistent with the FE's own constraints (v0.3 moved both root pins
    # symmetrically; diagnostic C13): the root fixed pin does not move relative to the main body,
    # and the top section is carried by the top fixed pin (the top slider is free).
    rf = fe.links[0][0][0]                           # root fixed pin node (link 0, layer 0, bottom)
    tf = fe.links[2 * (fe.N - 1)][0][-1]             # top fixed pin node (last stage, layer 0, top)
    v_rf = dpos[rf] * adot
    for i in range(fe.nn):
        if i != fe.hub:
            v[6 * i:6 * i + 3] -= v_rf
    v[6 * fe.top:6 * fe.top + 3] = dpos[tf] * adot - v_rf
    for ids, ex, layer in fe.links:                  # link spin about the pin axis
        sgn = 1.0 if layer == 0 else -1.0
        for j in ids:
            v[6 * j + 3:6 * j + 6] += sgn * adot * fe.n_pin
    return v


def latch_state(H, fe, v_tip, n_keep=None, free_floating=True):
    """Body-rate kick and modal rates right after a latch stops a deployment whose top section
    was still moving out at v_tip (m/s). The extension velocity field is projected onto the locked
    structure (rigid rotation + modes) with the mass matrix, which keeps the angular momentum.
    Pass H with many modes (e.g. 60) so the projection converges; n_keep then returns the modal rates of
    the first n_keep modes and the body rate that keeps the total angular momentum with only those."""
    v = latch_field(fe, v_tip)
    M, G, Phi = fe.M, fe.Gr, H["Phi"]
    m = Phi.shape[1]
    Mh = np.block([[H["I"], H["delta"].T], [H["delta"], np.eye(m)]])
    rhs = np.concatenate([G.T @ M @ v, Phi.T @ M @ v])
    x = np.linalg.solve(Mh, rhs)
    etad = x[3:] if n_keep is None else x[3:3 + n_keep]
    w = np.linalg.solve(H["I"], rhs[:3] - H["delta"][:len(etad)].T @ etad)
    if free_floating:
        # Nothing holds the main body during deployment, so it already counter-rotates with
        # -I^-1 h_v while the boom moves (total angular momentum is conserved). The latch then removes
        # h_v and that counter-rotation together; what is left is the reaction to the modal rates.
        # (v0.3 started from a body held still, which only mattered little because its symmetric field
        # carried almost no angular momentum; diagnostic C13 follow-up.)
        w = w - np.linalg.solve(H["I"], rhs[:3])
    return w, etad, rhs[:3]          # body-rate change at the latch, modal rates, angular momentum of the field


def frf(H, freqs_hz, torque_axis):
    """Frequency response to a sinusoidal torque on the main body (linear, no gyroscopic terms).
    Returns per N m: top-section translation (3, B frame, m) and main-body rotation (3, rad)."""
    m = len(H["Omega"])
    Mh = np.block([[H["I"], H["delta"].T], [H["delta"], np.eye(m)]])
    Kh = np.zeros_like(Mh); Kh[3:, 3:] = np.diag(H["Omega"] ** 2)
    Ch = np.zeros_like(Mh); Ch[3:, 3:] = np.diag(2 * H["zeta"] * H["Omega"])
    f = np.zeros(3 + m); f[:3] = torque_axis
    tip, rot = [], []
    for fr in freqs_hz:
        w = 2 * np.pi * fr
        x = np.linalg.solve(-w * w * Mh + 1j * w * Ch + Kh, f)
        tip.append(H["Phi_top"][:3] @ x[3:]); rot.append(x[:3])
    return np.array(tip), np.array(rot)


def summary(cfg, mm, n_modes=8):
    """Frequencies and labels of the first elastic modes in three boundary conditions."""
    fe = PantographFE(cfg, mm)
    out = {"joint_k_trans_Npm": fe.k_tr, "joint_k_rock_Nmprad": fe.k_rock, "fe_mass_kg": fe.mass}
    for fix in ("cantilever", "hub_rotation", "free"):
        f, Phi = fe.modes(fix, n=n_modes)
        out[fix] = list(zip(f[:n_modes].tolist(), fe.classify(Phi[:, :n_modes])))
    return fe, out
