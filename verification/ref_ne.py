"""Independent Newton-Euler model of the whole pantograph on the ground (base fixed), solved as ONE linear system.

Unknowns (125 for N = 20): alpha_ddot, the force on each link at every joint, the slot normal forces at B and D.
Equations: m a = sum F + m g and I theta_ddot = sum r x F + couples for 40 links; the top section (translates
only: 2 forces + zero rotation); the slider (2 forces). Coulomb friction: couple mu_pin r |F| at every pin
opposing the relative rotation, mu_slot |N| at both slots opposing sliding; solved by Newton's method on the full
nonlinear system with continuation in mu (scipy root), independent of the Lab's sweep and Anderson iteration.
"""
import numpy as np
from scipy.optimize import root
from ref_mech import Mechanism, G0


def cross2(r, f):
    return r[0] * f[1] - r[1] * f[0]


class NE:
    def __init__(self, p):
        self.p = p
        self.R = R = Mechanism(p)
        N = self.N = R.N
        self.g = np.array([0.0, -G0]) if p["env"] in ("ground_vertical",) else np.zeros(2)
        # unknown layout
        idx = {"add": 0}; k = 1
        self.joints = ["A", "B"] + [f"X{i}" for i in range(N)] + [f"L{i}" for i in range(1, N)] + [f"R{i}" for i in range(1, N)]
        if R.has_top:
            self.joints += ["C"]
        for j in self.joints:
            idx[j] = k; k += 2
        if R.has_top:
            idx["yD"] = k; k += 1
        idx["NB"] = k; k += 1
        self.idx, self.n = idx, k
        # which link gets +F at each joint (the other gets -F)
        self.owner = {"A": ("P0", None), "B": ("M0", "slider")}
        for i in range(N):
            self.owner[f"X{i}"] = (f"P{i}", f"M{i}")
        for i in range(1, N):
            self.owner[f"L{i}"] = (f"P{i}", f"M{i - 1}")     # on P_i from M_{i-1}
            self.owner[f"R{i}"] = (f"M{i}", f"P{i - 1}")     # on M_i from P_{i-1}
        if R.has_top:
            self.owner["C"] = (f"M{N - 1}", "top")

    def _rate(self, body):
        if body in (None, "slider", "top"):
            return 0.0
        return self.R.kth[body]

    def equations(self, a, ad, tq, fB, fD, extB, sgn):
        """Linear system A x = b for given friction magnitudes (tq per joint, slot forces fB, fD)."""
        R, N, p = self.R, self.N, self.p
        n = self.n; A = np.zeros((n, n)); b = np.zeros(n); row = 0
        names = list(R.bodies.keys())
        eqs = {nm: (row + 3 * i) for i, nm in enumerate(names)}
        row = 3 * len(names)
        if R.has_top:
            eq_top = row; row += 3
        eq_sl = row; row += 2
        # inertial side: m (J add + H ad^2) - m g  on the right; unknown add moved to the left
        for nm, bd in R.bodies.items():
            r0 = eqs[nm]; J = R.link_cm_J(nm, a); H = R.link_cm_H(nm, a)
            A[r0, 0] -= bd["m"] * J[0]; A[r0 + 1, 0] -= bd["m"] * J[1]; A[r0 + 2, 0] -= bd["I"] * R.kth[nm]
            b[r0] += bd["m"] * H[0] * ad * ad - bd["m"] * self.g[0]
            b[r0 + 1] += bd["m"] * H[1] * ad * ad - bd["m"] * self.g[1]
        # joint forces
        def put(body, j, sign, at):
            if body in (None,):
                return
            c = self.idx[j]
            if body == "slider":
                A[eq_sl, c] += sign; A[eq_sl + 1, c + 1] += sign; return
            if body == "top":
                cm = R.top_cm(a); r = at - cm
                A[eq_top, c] += sign; A[eq_top + 1, c + 1] += sign
                A[eq_top + 2, c] += sign * (-r[1]); A[eq_top + 2, c + 1] += sign * r[0]; return
            r0 = eqs[body]; cm = R.link_cm(body, a); r = at - cm
            A[r0, c] += sign; A[r0 + 1, c + 1] += sign
            A[r0 + 2, c] += sign * (-r[1]); A[r0 + 2, c + 1] += sign * r[0]
        for j in self.joints:
            on, other = self.owner[j]
            at = R.joint(j, a)
            put(on, j, +1.0, at); put(other, j, -1.0, at)
        # friction couples at joints: on body i, -tq * sign((w_i - w_j) * sgn)
        for j in self.joints + (["D"] if R.has_top else []):
            t = tq.get(j, 0.0)
            if t == 0.0:
                continue
            if j == "D":
                pair = (f"P{N - 1}", "top")
            else:
                pair = self.owner[j]
            on, other = pair
            w_on, w_other = self._rate(on), self._rate(other)
            s = np.sign((w_on - w_other) * sgn)
            for body, sg in ((on, 1.0), (other, -1.0)):
                if body in (None, "slider"):
                    continue
                cpl = -t * s * sg
                if body == "top":
                    b[eq_top + 2] -= cpl
                else:
                    b[eqs[body] + 2] -= cpl
        # top section and its slot at D (slot along u): force on link P_{N-1} at D = (fu, yD), on top = -(fu, yD)
        if R.has_top:
            m = R.top_m; Jc = R.jac("C", a); Hc = R.hes("C", a)
            A[eq_top, 0] -= m * Jc[0]; A[eq_top + 1, 0] -= m * Jc[1]
            b[eq_top] += m * Hc[0] * ad * ad - m * self.g[0]; b[eq_top + 1] += m * Hc[1] * ad * ad - m * self.g[1]
            uD_rate = R.jac("D", a)[0] * (ad if ad != 0 else sgn)
            fu = -fD * np.sign(uD_rate) if fD else 0.0
            atD = R.joint("D", a); cmL = R.link_cm(f"P{N - 1}", a); rL = atD - cmL; rT = atD - R.top_cm(a)
            cy = self.idx["yD"]; rP = eqs[f"P{N - 1}"]
            A[rP + 1, cy] += 1.0; A[rP + 2, cy] += rL[0]; b[rP] -= fu; b[rP + 2] -= (-rL[1] * fu)
            A[eq_top + 1, cy] -= 1.0; A[eq_top + 2, cy] -= rT[0]; b[eq_top] += fu; b[eq_top + 2] += (-rT[1] * fu)
            # top does not rotate: moment equation already has zero inertia term
        # slider: m (J add + H ad^2) = -F_B + (extB + slot friction, NB) + m g
        m = R.slider_m; JB = R.jac("B", a); HB = R.hes("B", a)
        A[eq_sl, 0] -= m * JB[0]; A[eq_sl + 1, 0] -= m * JB[1]
        uB_rate = JB[0] * (ad if ad != 0 else sgn)
        fslot = -fB * np.sign(uB_rate) if fB else 0.0
        b[eq_sl] += m * HB[0] * ad * ad - m * self.g[0] - extB - fslot
        b[eq_sl + 1] += m * HB[1] * ad * ad - m * self.g[1]
        A[eq_sl + 1, self.idx["NB"]] += 1.0
        assert row == n, (row, n)
        return A, b

    def solve_linear(self, a, ad, tq=None, fB=0.0, fD=0.0, extB=0.0, sgn=-1.0):
        A, b = self.equations(a, ad, tq or {}, fB, fD, extB, sgn)
        x = np.linalg.solve(A, b)
        return x, np.linalg.cond(A)

    def forces(self, x):
        out = {j: x[self.idx[j]:self.idx[j] + 2] for j in self.joints}
        if self.R.has_top:
            out["yD"] = x[self.idx["yD"]]
        out["NB"] = x[self.idx["NB"]]
        return out

    def friction_from(self, x, mu_pin, mu_slot, preload=0.0):
        p = self.p; r = p["pin_d"] / 2; F = self.forces(x)
        tq = {j: mu_pin * (r * np.hypot(*F[j]) + preload * 0.75 * p["pin_d"]) for j in self.joints}
        if self.R.has_top:
            # pin D: the link end pin in the top's slot carries the slot reaction (fu, yD)
            tq["D"] = mu_pin * (r * abs(F["yD"]) * np.hypot(1.0, mu_slot) + preload * 0.75 * p["pin_d"])
        return tq, mu_slot * abs(F["NB"]), (mu_slot * abs(F["yD"]) if self.R.has_top else 0.0)

    def solve_coulomb(self, a, ad, mu_pin, mu_slot, extB, sgn=-1.0, preload=0.0, steps=20):
        """Full nonlinear Coulomb solve: x = A(x)^-1 b(x), by Newton (scipy hybr) with continuation from mu = 0."""
        x, _ = self.solve_linear(a, ad, extB=extB, sgn=sgn)
        for s in np.linspace(0, 1, steps + 1)[1:]:
            def resid(x):
                tq, fB, fD = self.friction_from(x, s * mu_pin, s * mu_slot, preload * (s > 0))
                A, b = self.equations(a, ad, tq, fB, fD, extB, sgn)
                return A @ x - b
            sol = root(resid, x, method="hybr", tol=1e-14)
            x = sol.x
        res = np.max(np.abs(resid(x)))
        return x, res, sol.success
