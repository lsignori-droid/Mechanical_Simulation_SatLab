"""Independent reference model of the pantograph, written without the Lab's code.

Same modelling assumptions as the Lab (stated in deploy_lab/README.md): rigid links, pins lumped half on each
link they join (full on a link whose other end is the slider-free top end D), slider carries pin B, top section
carries pin C and only translates. Everything else (geometry, derivatives, mass properties, Newton-Euler
assembly, free-floating reduction, Coulomb solve) is derived here from first principles.

Coordinates: u across (pin A -> pin B), v along the extension, w out of plane. alpha = link angle from v.
"""
import numpy as np
import sympy as sp

G0 = 9.80665


# ----------------------------------------------------------------------------- geometry by construction
def chain_symbolic(N):
    """Build every joint position from the link-length constraints, starting at A and B.
    Returns sympy expressions in alpha and l, and asserts the crossing-point closure X_P == X_M."""
    a, l = sp.symbols("alpha l", positive=True)
    s, c = sp.sin(a), sp.cos(a)
    eP, eM = sp.Matrix([s, c]), sp.Matrix([-s, c])          # unit vectors of the two link families
    J = {"A": sp.Matrix([0, 0]), "B": sp.Matrix([l * s, 0])}
    links = []
    for k in range(N):
        pb = J["A"] if k == 0 else J[f"L{k}"]
        mb = J["B"] if k == 0 else J[f"R{k}"]
        xP, xM = pb + eP * l / 2, mb + eM * l / 2
        assert sp.simplify(xP - xM) == sp.zeros(2, 1), "crossing points do not close"
        J[f"X{k}"] = xP
        pt, mt = pb + eP * l, mb + eM * l
        J["D" if k == N - 1 else f"R{k + 1}"] = pt
        J["C" if k == N - 1 else f"L{k + 1}"] = mt
        links.append(dict(name=f"P{k}", fam=+1, k=k, bot="A" if k == 0 else f"L{k}", top="D" if k == N - 1 else f"R{k + 1}"))
        links.append(dict(name=f"M{k}", fam=-1, k=k, bot="B" if k == 0 else f"R{k}", top="C" if k == N - 1 else f"L{k + 1}"))
    return a, l, J, links


class Mechanism:
    def __init__(self, p):
        self.p = p
        N = self.N = int(p["N"])
        a, l, J, links = chain_symbolic(N)
        self.links = links
        self.jnames = list(J.keys())
        sub = {l: p["pitch"]}
        self._pos, self._J, self._H = {}, {}, {}
        for n, e in J.items():
            e = e.subs(sub)
            d1, d2 = sp.diff(e, a), sp.diff(e, a, 2)
            self._pos[n] = sp.lambdify(a, e, "numpy")
            self._J[n] = sp.lambdify(a, d1, "numpy")
            self._H[n] = sp.lambdify(a, d2, "numpy")
        # link angle measured from +u: P family atan2(c, s) = pi/2 - alpha, M family pi/2 + alpha
        self.kth = {L["name"]: (-1.0 if L["fam"] > 0 else 1.0) for L in links}
        self._mass_props()

    def joint(self, n, a):
        return np.array(self._pos[n](a), float).ravel()

    def jac(self, n, a):
        return np.array(self._J[n](a), float).ravel()

    def hes(self, n, a):
        return np.array(self._H[n](a), float).ravel()

    # ------------------------------------------------------------------------- mass properties
    def _mass_props(self):
        p = self.p
        L, W, T, d, l, rho = p["link_len"], p["link_w"], p["link_t"], p["hole_d"], p["pitch"], p["link_rho"]
        r = d / 2
        holes = [0.0, -l / 2, l / 2]
        if p.get("end_shape", "rect") != "rect":
            raise NotImplementedError("reference model covers the rectangular link (the default)")
        A = L * W - 3 * np.pi * r * r
        self.plate_m = rho * T * A
        # polar second moment about the plate centre: rectangle minus three discs (own + parallel axis)
        Jz = L * W * (L * L + W * W) / 12 - sum(np.pi * r * r * (r * r / 2 + x * x) for x in holes)
        self.plate_Iz = rho * T * Jz
        self.mp = p["pin_rho"] * np.pi * (p["pin_d"] / 2) ** 2 * p["pin_len"] + p.get("washer_kg", 0.0)
        self.has_top = p["top_kg"] > 0
        self.bodies = {}
        for Lk in self.links:
            pts = [(0.0, self.mp / 2)]                                     # centre pin, half
            if Lk["bot"] not in ("A", "B"):
                pts.append((-l / 2, self.mp / 2))
            if Lk["top"] == "D":
                pts.append((l / 2, self.mp))
            elif Lk["top"] == "C":
                if not self.has_top:
                    pts.append((l / 2, self.mp))
            else:
                pts.append((l / 2, self.mp / 2))
            m = self.plate_m + sum(q for _, q in pts)
            xc = sum(x * q for x, q in pts) / m                           # CM offset along the link from the centre
            I = self.plate_Iz + self.plate_m * xc * xc + sum(q * (x - xc) ** 2 for x, q in pts)
            self.bodies[Lk["name"]] = dict(m=m, xc=xc, I=I, link=Lk)
        self.slider_m = p["slider_kg"] + self.mp + p.get("spring_kg", 0.0)
        self.top_m = p["top_kg"] + self.mp if self.has_top else 0.0

    def link_cm(self, name, a):
        b = self.bodies[name]; Lk = b["link"]
        bot, top = self.joint(Lk["bot"], a), self.joint(Lk["top"], a)
        e = (top - bot) / np.linalg.norm(top - bot)
        return (bot + top) / 2 + b["xc"] * e

    def link_cm_J(self, name, a):
        b = self.bodies[name]; Lk = b["link"]
        jb, jt = self.jac(Lk["bot"], a), self.jac(Lk["top"], a)
        de = (jt - jb) / self.p["pitch"]
        return (jb + jt) / 2 + b["xc"] * de

    def link_cm_H(self, name, a):
        b = self.bodies[name]; Lk = b["link"]
        hb, ht = self.hes(Lk["bot"], a), self.hes(Lk["top"], a)
        return (hb + ht) / 2 + b["xc"] * (ht - hb) / self.p["pitch"]

    def top_cm(self, a):
        return self.joint("C", a) + np.array([self.p["top_off"][0], self.p["top_off"][1]])

    # ------------------------------------------------------------------------- generalized mass, base fixed
    def M_ground(self, a):
        M = 0.0
        for n, b in self.bodies.items():
            Jv = self.link_cm_J(n, a)
            M += b["m"] * Jv @ Jv + b["I"] * self.kth[n] ** 2
        Jb = self.jac("B", a); M += self.slider_m * Jb @ Jb
        if self.has_top:
            Jc = self.jac("C", a); M += self.top_m * Jc @ Jc
        return M

    def dM_ground(self, a):
        dM = 0.0
        for n, b in self.bodies.items():
            dM += 2 * b["m"] * self.link_cm_J(n, a) @ self.link_cm_H(n, a)
        dM += 2 * self.slider_m * self.jac("B", a) @ self.hes("B", a)
        if self.has_top:
            dM += 2 * self.top_m * self.jac("C", a) @ self.hes("C", a)
        return dM

    # ------------------------------------------------------------------------- free floating (orbit)
    def _toB(self, u, v, w):
        m = self.p["mount"]
        return np.array([m[0] + w, m[1] + u, m[2] + v])

    def _parts3d(self, a):
        """Every mass element in body frame B: (m, r, dr/dalpha, I3 (3x3 about own CM, in B), spin rate per alpha_dot about x)."""
        p = self.p
        L, W, T = p["link_len"], p["link_w"], p["link_t"]
        out = []
        for n, b in self.bodies.items():
            Lk = b["link"]
            w = (-1 if Lk["fam"] > 0 else 1) * (p["link_t"] + p["layer_gap"]) / 2
            cm, J = self.link_cm(n, a), self.link_cm_J(n, a)
            s, c = np.sin(a), np.cos(a)
            sg = Lk["fam"]
            e = np.array([0.0, sg * s, c]); nrm = np.array([0.0, -c, sg * s]); z = np.array([1.0, 0, 0])
            # out-of-plane inertias as the Lab states them: holes neglected, pins excluded (point masses on axis)
            Iee = b["m"] * (W * W + T * T) / 12; Ipp = b["m"] * (L * L + T * T) / 12
            Ipp += 0.0
            # Lab: Ipp = plate Ipp + plate m xc^2 + sum pins (x - xc)^2 ; replicate exactly from first principles:
            pl = self.plate_m
            Iee = pl * (W * W + T * T) / 12
            Ipp = pl * (L * L + T * T) / 12 + pl * b["xc"] ** 2
            pts = self._pin_pts(Lk)
            Ipp += sum(q * (x - b["xc"]) ** 2 for x, q in pts)
            I3 = Iee * np.outer(e, e) + Ipp * np.outer(nrm, nrm) + b["I"] * np.outer(z, z)
            out.append((b["m"], self._toB(cm[0], cm[1], w), np.array([0.0, J[0], J[1]]), I3, self.kth[n]))
        jb = self.joint("B", a); Jb = self.jac("B", a)
        out.append((self.slider_m, self._toB(jb[0], jb[1], 0.0), np.array([0.0, Jb[0], Jb[1]]), np.zeros((3, 3)), 0.0))
        if self.has_top:
            ta, tb, tc = p["top_dims"]; m = self.top_m
            box = [m * (tb * tb + tc * tc) / 12, m * (ta * ta + tc * tc) / 12, m * (ta * ta + tb * tb) / 12]
            I3 = np.diag([box[1], box[0], box[2]])
            tcm = self.top_cm(a); Jc = self.jac("C", a)
            out.append((m, self._toB(tcm[0], tcm[1], p["top_off"][2]), np.array([0.0, Jc[0], Jc[1]]), I3, 0.0))
        return out

    def _pin_pts(self, Lk):
        l = self.p["pitch"]; pts = [(0.0, self.mp / 2)]
        if Lk["bot"] not in ("A", "B"):
            pts.append((-l / 2, self.mp / 2))
        if Lk["top"] == "D":
            pts.append((l / 2, self.mp))
        elif Lk["top"] == "C":
            if not self.has_top:
                pts.append((l / 2, self.mp))
        else:
            pts.append((l / 2, self.mp / 2))
        return pts

    def orbit_quadratic(self, a):
        """Kinetic energy for alpha_dot = 1 as 1/2 q^T A q + b^T q + c/2 with q = (V_bus, Omega_bus) in B."""
        p = self.p
        bx, by, bz = p["bus_dims"]; mb = p["base_kg"]
        A = np.zeros((6, 6)); bvec = np.zeros(6); cc = 0.0
        def add_point(m, r, J):
            nonlocal cc
            # velocity = V + Omega x r + J  ->  V + S(r)^T Omega + J with S(r)^T Omega = -r x Omega
            R = np.array([[0, r[2], -r[1]], [-r[2], 0, r[0]], [r[1], -r[0], 0]])   # Omega x r = R Omega
            G = np.hstack([np.eye(3), R])
            A[:] += m * G.T @ G; bvec[:] += m * G.T @ J; cc += m * J @ J
        def add_rot(I3, spin):
            nonlocal cc
            A[3:, 3:] += I3; ex = np.array([spin, 0, 0]); bvec[3:] += I3 @ ex; cc += ex @ I3 @ ex
        add_point(mb, np.zeros(3), np.zeros(3))
        add_rot(np.diag([mb * (by * by + bz * bz) / 12, mb * (bx * bx + bz * bz) / 12, mb * (bx * bx + by * by) / 12]), 0.0)
        for m, r, J, I3, spin in self._parts3d(a):
            add_point(m, r, J); add_rot(I3, spin)
        return A, bvec, cc

    def M_orbit(self, a):
        """Zero-momentum reduction: momenta conjugate to the unconstrained bus velocities vanish, which is the
        minimum of kinetic energy over (V, Omega). M_eff = c - b^T A^-1 b."""
        A, b, c = self.orbit_quadratic(a)
        q = np.linalg.solve(A, -b)
        return c + b @ q, q

    def momentum(self, a, q):
        """Total linear and angular momentum (about the B origin) for alpha_dot = 1 and bus velocities q."""
        V, Om = q[:3], q[3:]
        P = np.zeros(3); H = np.zeros(3)
        p = self.p; bx, by, bz = p["bus_dims"]; mb = p["base_kg"]
        Ib = np.diag([mb * (by * by + bz * bz) / 12, mb * (bx * bx + bz * bz) / 12, mb * (bx * bx + by * by) / 12])
        P += mb * V; H += Ib @ Om
        scale = 0.0
        for m, r, J, I3, spin in self._parts3d(a):
            v = V + np.cross(Om, r) + J
            P += m * v; H += m * np.cross(r, v) + I3 @ (Om + np.array([spin, 0, 0]))
            scale = max(scale, m * np.linalg.norm(J), np.linalg.norm(m * np.cross(r, J)))
        return P, H, scale
