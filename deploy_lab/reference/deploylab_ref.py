"""Pantograph Deployment Lab: Python reference physics (independent twin of the app's engine).

Planar scissor linkage, N stages, two link layers. Pin A (left root) is fixed to the base; pin B (right
root) slides in a slot on the base and is pulled toward A by a constant-force spring. Optional top
section on pin C (left top, pivot) and pin D (right top, in a slot of the top section).

Frame P (pantograph plane): u across (A -> B), v along the extension, origin at pin A.
Coordinate: alpha = link angle from the extension axis (stowed ~78 deg, deployed ~10 deg).

This module solves the FULL Newton-Euler system of every body each step (all pin forces and alpha_ddot
as unknowns of one linear system). The app engine instead uses Lagrange's equation for alpha_ddot and a
stage-by-stage sweep for the pin forces; agreement between the two is the cross-check.
Units: SI.
"""
from __future__ import annotations

import copy
import json
import math
from dataclasses import dataclass

import numpy as np

G0 = 9.80665

DEFAULTS = {
    # prototype linkage measured from Assembly 1.step (7 Nov 2026)
    "N": 20, "pitch": 0.0773, "link_len": 0.090, "link_w": 0.010, "link_t": 0.005, "hole_d": 0.003,
    "end_shape": "rect",
    "link_rho": 1240.0, "link_E": 3.5e9, "link_sy": 50e6, "bearing_k": 1.0,
    "pin_d": 0.003, "pin_len": 0.012, "pin_rho": 8000.0, "pin_sy": 215e6, "washer_kg": 0.0,
    "alpha_stow_deg": 77.73, "alpha_final_deg": 10.0,
    # loads
    "env": "orbit",                 # orbit | ground_vertical | ground_horizontal | offload
    "top_kg": 0.6, "top_dims": [0.10, 0.10, 0.02], "top_off": [0.0, 0.01],   # CM offset from pin C (u, v)
    "base_kg": 2.5, "slider_kg": 0.002,
    "counterweight_kg": 0.0, "table_mu": 0.0,
    # spring (constant force, drum behind A, strip to B)
    "spring_F": 0.5, "spring_tol": 0.0, "spring_retract": 1.0, "spring_D": 0.010, "drum_off": 0.015,
    # friction
    "mu_pin": 0.3, "mu_pin_s": 0.4, "mu_slot": 0.3, "mu_slot_s": 0.4,
    # end stop / latch
    "stop_k": 1.9e7, "stop_e": 0.3, "latch": True, "damper_c": 0.0,
    "FS": 2.0,
}


def params(**kw):
    p = copy.deepcopy(DEFAULTS)
    p.update(kw)
    return p


# ------------------------------------------------------------------ mass properties of one link plate
def link_plate(p):
    """Mass and in-plane inertia (about the plate centre) of one link with its three holes."""
    L, W, T, d, l = p["link_len"], p["link_w"], p["link_t"], p["hole_d"], p["pitch"]
    rho = p["link_rho"]
    if p["end_shape"] == "rect":
        A = L * W
        I_area = A * (L * L + W * W) / 12.0               # polar second moment of the outline about its centre
    else:                                                 # full round ends: straight part of length L - W
        s = L - W
        A_r = s * W; A_c = math.pi * (W / 2) ** 2
        I_r = A_r * (s * s + W * W) / 12.0
        # full disc split into two halves centred at +/- s/2: polar inertia about own centre + parallel axis
        # each semicircle's centroid sits 4R/(3 pi) outboard of its flat edge (term added with the engine fix)
        I_c = A_c * (W / 2) ** 2 / 2.0 + A_c * (s / 2) ** 2 + 2 * A_c * (s / 2) * 4 * (W / 2) / (3 * math.pi)
        A, I_area = A_r + A_c, I_r + I_c
    a_h = math.pi * (d / 2) ** 2
    I_h = 3 * a_h * (d / 2) ** 2 / 2.0 + 2 * a_h * (l / 2) ** 2
    m = rho * T * (A - 3 * a_h)
    I = rho * T * (I_area - I_h)
    return m, I


def pin_mass(p):
    return p["pin_rho"] * math.pi * (p["pin_d"] / 2) ** 2 * p["pin_len"] + p["washer_kg"]


# ------------------------------------------------------------------ topology and kinematics
@dataclass
class Body:
    name: str
    kind: str           # link+ | link- | slider | top
    k: int              # stage index for links
    m: float
    I: float
    d: np.ndarray       # CM offset from the link centre, in the link's own frame (along, across)
    joints: dict        # joint name -> lumped point mass carried by this body (for bookkeeping)


def build(p):
    """Bodies with lumped pin masses. Returns (bodies, joint list)."""
    N, l = p["N"], p["pitch"]
    mp = pin_mass(p)
    m_pl, I_pl = link_plate(p)
    has_top = p["top_kg"] > 0
    bodies = []
    for k in range(N):
        for sgn in (+1, -1):
            # joints of this link: centre (shared), bottom end, top end
            # + link: bottom = L(k) left, top = R(k+1); - link: bottom = R(k), top = L(k+1)
            bot = ("A" if k == 0 else f"L{k}") if sgn > 0 else ("B" if k == 0 else f"R{k}")
            top = (f"R{k + 1}" if k + 1 < N else "D") if sgn > 0 else (f"L{k + 1}" if k + 1 < N else "C")
            pts = []      # (position along the link from its centre, mass)
            pts.append((0.0, mp / 2))                                   # centre pin, shared
            if bot in ("A", "B"):
                pass                                                    # A on the base, B on the slider
            else:
                pts.append((-l / 2, mp / 2))
            if top == "D":
                pts.append((+l / 2, mp))                                # D pin rides with this link end
            elif top == "C":
                if not has_top:
                    pts.append((+l / 2, mp))
            else:
                pts.append((+l / 2, mp / 2))
            m = m_pl + sum(q for _, q in pts)
            s_along = sum(x * q for x, q in pts) / m
            I = I_pl + m_pl * s_along ** 2 + sum(q * (x - s_along) ** 2 for x, q in pts)
            bodies.append(Body(f"{'P' if sgn > 0 else 'M'}{k}", "link+" if sgn > 0 else "link-", k, m, I,
                               np.array([s_along, 0.0]), {"bot": bot, "top": top}))
    bodies.append(Body("slider", "slider", -1, p["slider_kg"] + mp, 0.0, np.zeros(2), {}))
    if has_top:
        bodies.append(Body("top", "top", -1, p["top_kg"] + mp, 0.0, np.zeros(2), {}))
    return bodies


def link_frame(k, sgn, a, l):
    """Centre, unit direction (bottom->top end) and their alpha-derivatives for stage k link of sign sgn."""
    s, c = math.sin(a), math.cos(a)
    ctr = np.array([l * s / 2, (k + 0.5) * l * c])
    dctr = np.array([l * c / 2, -(k + 0.5) * l * s])
    ddctr = np.array([-l * s / 2, -(k + 0.5) * l * c])
    e = np.array([sgn * s, c])
    de = np.array([sgn * c, -s])
    dde = np.array([-sgn * s, -c])
    return ctr, dctr, ddctr, e, de, dde


def perp(v):
    return np.array([-v[1], v[0]])


def joint_pos(name, a, p):
    l, N = p["pitch"], p["N"]
    s, c = math.sin(a), math.cos(a)
    if name == "A":
        return np.zeros(2)
    if name == "B":
        return np.array([l * s, 0.0])
    if name == "C":
        return np.array([0.0, N * l * c])
    if name == "D":
        return np.array([l * s, N * l * c])
    kind, k = name[0], int(name[1:])
    return np.array([0.0 if kind == "L" else l * s, k * l * c])


def body_kin(b, a, p):
    """CM position, J = d(cm)/d(alpha), H = d2(cm)/d(alpha)2, and dtheta/dalpha of a body."""
    l, N = p["pitch"], p["N"]
    s, c = math.sin(a), math.cos(a)
    if b.kind.startswith("link"):
        sgn = 1 if b.kind == "link+" else -1
        ctr, dctr, ddctr, e, de, dde = link_frame(b.k, sgn, a, l)
        x = b.d[0]
        return ctr + x * e, dctr + x * de, ddctr + x * dde, -sgn
    if b.kind == "slider":
        return np.array([l * s, 0.0]), np.array([l * c, 0.0]), np.array([-l * s, 0.0]), 0
    off = np.array(p["top_off"])
    return (np.array([0.0, N * l * c]) + off, np.array([0.0, -N * l * s]), np.array([0.0, -N * l * c]), 0)


def gen_mass(bodies, a, p):
    M = dM = 0.0
    for b in bodies:
        _, J, H, k = body_kin(b, a, p)
        M += b.m * J @ J + b.I * k * k
        dM += 2 * b.m * J @ H
    if p["env"] == "offload" and p["counterweight_kg"] > 0:
        Jv = -p["N"] * p["pitch"] * math.sin(a)
        M += p["counterweight_kg"] * Jv * Jv
        dM += 2 * p["counterweight_kg"] * Jv * (-p["N"] * p["pitch"] * math.cos(a))
    return M, dM


# ------------------------------------------------------------------ applied forces
def spring_force(u_B, p, retracting=True):
    """Constant-force spring: extension e = u_B + drum offset; full force after 1.25 coil diameters."""
    e = u_B + p["drum_off"]
    ramp_len = 1.25 * p["spring_D"]
    x = min(max(e / ramp_len, 0.0), 1.0)
    ramp = x * x * (3 - 2 * x)
    F = p["spring_F"] * (1 + p["spring_tol"]) * ramp
    return F * (p["spring_retract"] if retracting else 1.0)


def gravity_vec(p):
    if p["env"] in ("ground_vertical", "offload"):
        return np.array([0.0, -G0])
    return np.zeros(2)


def stop_force(a, ad, p, state):
    """End stop on pin B along u (positive pushes B away from A). state: dict with 'latched'."""
    l = p["pitch"]
    af = math.radians(p["alpha_final_deg"])
    pen = l * (math.sin(af) - math.sin(a))          # > 0 when B has passed the stop
    uBd = l * math.cos(a) * ad
    k = p["stop_k"]
    e = max(min(p["stop_e"], 0.999), 1e-3)
    zeta = -math.log(e) / math.sqrt(math.pi ** 2 + math.log(e) ** 2)
    return pen, uBd, k, zeta


# ------------------------------------------------------------------ the full Newton-Euler solve
def solve_step(a, ad, p, bodies=None, fric=None, stop_F=0.0, mu_scale=1.0):
    """Solve all pin forces and alpha_ddot for given state and friction moments.

    fric: dict joint -> friction torque magnitude (N m) and slot friction forces, from the previous
    iteration. Returns (add, forces, residual).
    """
    bodies = bodies or build(p)
    N, l = p["N"], p["pitch"]
    g = gravity_vec(p)
    sgn_ad = np.sign(ad) if abs(ad) > 1e-9 else (fric or {}).get("_dir", 1.0)
    fric = fric or {}
    idx = {}
    def var(name, n):
        idx[name] = (len(idx_order), n); idx_order.extend([name] * n)
    idx_order = []
    # unknown force vectors: force ON the "upper/plus" member FROM the other, per joint
    joints = ["A", "B"] + [f"L{k}" for k in range(1, N)] + [f"R{k}" for k in range(1, N)] + [f"X{k}" for k in range(N)]
    has_top = any(b.kind == "top" for b in bodies)
    if has_top:
        joints += ["C"]
    for j in joints:
        var(j, 2)
    var("NB", 1)
    if has_top:
        var("ND", 1)
    var("add", 1)
    n = len(idx_order)
    rows, rhs = [], []

    def blank():
        return np.zeros(n)

    # joint membership: (body name, sign of the unknown force on that body)
    # convention: unknown F_j is the force on body "first" ; body "second" gets -F_j
    member = {}
    for b in bodies:
        if not b.kind.startswith("link"):
            continue
        member.setdefault(f"X{b.k}", []).append((b.name, +1 if b.kind == "link+" else -1))
        bot, top = b.joints["bot"], b.joints["top"]
        member.setdefault(bot, []).append((b.name, +1))
        if top not in ("C", "D"):
            member.setdefault(top, []).append((b.name, -1))
        elif top == "C" and has_top:
            member.setdefault("C", []).append((b.name, +1))
    # A: on P0 from base (+1). B: on M0 from slider (+1), slider gets -F_B.
    member["B"].append(("slider", -1))
    if has_top:
        member["C"].append(("top", -1))

    s, c = math.sin(a), math.cos(a)
    ad2 = ad * ad
    for b in bodies:
        cm, J, H, kth = body_kin(b, a, p)
        if b.kind.startswith("link"):
            sgn = 1 if b.kind == "link+" else -1
            ctr, _, _, e, _, _ = link_frame(b.k, sgn, a, l)
            jpos = {f"X{b.k}": ctr, b.joints["bot"]: ctr - e * l / 2, b.joints["top"]: ctr + e * l / 2}
        elif b.kind == "slider":
            jpos = {"B": np.array([l * s, 0.0])}
        else:
            jpos = {"C": np.array([0.0, N * l * c])}
        rx, ry, rm = blank(), blank(), blank()
        ext = b.m * g.copy()
        M_ext = 0.0
        # pin forces
        for jn, plist in member.items():
            for bn, sg in plist:
                if bn != b.name:
                    continue
                i0 = idx[jn][0]
                rx[i0] += sg; ry[i0 + 1] += sg
                r = jpos[jn] - cm
                rm[i0] += sg * (-r[1]); rm[i0 + 1] += sg * r[0]
        # D pin on the top section slot: force on the link end is (fD_u, -ND) ; on top (-fD_u, +ND)
        if has_top and b.kind == "link+" and b.joints["top"] == "D":
            r = jpos["D"] - cm
            i0 = idx["ND"][0]
            ry[i0] += -1.0; rm[i0] += -r[0]
            fD = -fric.get("slotD", 0.0) * sgn_ad            # D slides with u_D = l cos(a) a_dot; friction opposes
            ext = ext + np.array([fD, 0.0]); M_ext += -r[1] * fD
        if b.kind == "top":
            r = np.array([p["pitch"] * s, N * l * c]) - cm
            i0 = idx["ND"][0]
            ry[i0] += 1.0; rm[i0] += r[0]
            fD = fric.get("slotD", 0.0) * sgn_ad
            ext = ext + np.array([fD, 0.0]); M_ext += -r[1] * fD
            if p["env"] == "offload" and p["counterweight_kg"] > 0:
                # rope tension = m_cw (g - a_top_v): weight lifts the top, the counterweight's inertia resists
                mcw = p["counterweight_kg"]
                ext = ext + np.array([0.0, mcw * G0 - mcw * H[1] * ad2])
                cw_row_extra = mcw * J[1]
            # pin friction torques reacted by the top section (C with link M, kth +1; D with link P, kth -1)
            M_ext += fric.get("C", 0.0) * sgn_ad - fric.get("D", 0.0) * sgn_ad
        if b.kind == "slider":
            i0 = idx["NB"][0]
            ry[i0] += 1.0
            uB = l * s
            Fs = spring_force(uB, p)
            uBd = l * c * ad
            fslot = -fric.get("slotB", 0.0) * (np.sign(uBd) if abs(uBd) > 1e-12 else -sgn_ad)
            ext = ext + np.array([-Fs + stop_F - p["damper_c"] * uBd + fslot, 0.0])
        # pin friction moments on links (torque opposing relative rotation)
        if b.kind.startswith("link"):
            wrel_sign = kth * sgn_ad       # sign of this link's angular velocity
            for jn in jpos:
                tq = fric.get(jn, 0.0)
                # internal joints: relative rotation 2*alpha_dot; root/top joints: alpha_dot
                M_ext += -tq * wrel_sign
        # table friction on each moving body (ground horizontal), opposing its velocity
        if p["env"] == "ground_horizontal" and p["table_mu"] > 0:
            v = J * ad
            vn = np.linalg.norm(v)
            if vn > 1e-12:
                ext = ext - p["table_mu"] * b.m * G0 * v / vn
        # Newton-Euler: m (J add + H ad^2) = sum F  ->  m J add - sum(unknown F) = ext - m H ad^2
        ia = idx["add"][0]
        for comp, rr in ((0, rx), (1, ry)):
            row = -rr.copy()
            row[ia] = b.m * J[comp]
            if comp == 1 and b.kind == "top" and p["env"] == "offload" and p["counterweight_kg"] > 0:
                row[ia] += p["counterweight_kg"] * J[1]
            rows.append(row); rhs.append(ext[comp] - b.m * H[comp] * ad2)
        if b.kind.startswith("link") or b.kind == "top":
            row = -rm.copy()
            row[ia] = b.I * kth
            rows.append(row); rhs.append(M_ext)
    A = np.array(rows); y = np.array(rhs)
    x, res, rank, _ = np.linalg.lstsq(A, y, rcond=None)
    resid = float(np.linalg.norm(A @ x - y))
    forces = {jn: x[idx[jn][0]: idx[jn][0] + 2] for jn in joints}
    forces["NB"] = float(x[idx["NB"][0]])
    if has_top:
        forces["ND"] = float(x[idx["ND"][0]])
    return float(x[idx["add"][0]]), forces, resid, A.shape


def friction_from_forces(forces, p, mu_pin, mu_slot):
    r = p["pin_d"] / 2
    f = {}
    for jn, F in forces.items():
        if jn in ("NB", "ND"):
            continue
        f[jn] = mu_pin * r * float(np.linalg.norm(F))
    f["slotB"] = mu_slot * abs(forces["NB"])
    if "ND" in forces:
        f["slotD"] = mu_slot * abs(forces["ND"])
    return f


def accel(a, ad, p, bodies, state, iters=6):
    """alpha_ddot with friction iteration and end stop (ground modes; base fixed)."""
    pen, uBd, k, zeta = stop_force(a, ad, p, state)
    stopF = 0.0
    if pen > 0 or (p["latch"] and state.get("latched")):
        Mg, _ = gen_mass(bodies, a, p)
        meff = Mg / (p["pitch"] * math.cos(a)) ** 2
        cst = 2 * zeta * math.sqrt(k * meff)
        stopF = k * pen - cst * uBd
        if not (p["latch"] and state.get("latched")):
            stopF = max(stopF, 0.0)
    fric = dict(state.get("fr", {}))       # carried over from the last call: stays on the same friction branch
    fric["_dir"] = state.get("dir", -1.0)
    def step(fr_in):
        _, forces_, _, _ = solve_step(a, ad, p, bodies, fr_in, stopF)
        out = friction_from_forces(forces_, p, p["mu_pin"], p["mu_slot"])
        out["_dir"] = fric["_dir"]
        return out
    for _ in range(iters):
        fric = step(fric)
    # plain iteration is not a contraction near self-locking angles: finish with a Newton-type root solve on the
    # friction vector (scipy hybr), independent of the JS engine's Anderson scheme
    keys = sorted(k for k in fric if k != "_dir")
    g = step(fric)
    if keys and max(abs(g.get(k, 0.0) - fric.get(k, 0.0)) for k in keys) > 1e-12 * (1 + max(abs(v) for k, v in fric.items() if k != "_dir")):
        from scipy.optimize import root

        def F(x):
            fr_in = dict(zip(keys, x)); fr_in["_dir"] = fric["_dir"]
            o = step(fr_in)
            return np.array([o.get(k, 0.0) for k in keys]) - x

        sol = root(F, np.array([fric[k] for k in keys]), method="hybr", tol=1e-14)
        fric = dict(zip(keys, sol.x)); fric["_dir"] = state.get("dir", -1.0)
    add, forces, resid, _ = solve_step(a, ad, p, bodies, fric, stopF)
    state["fr"] = {k: v for k, v in fric.items() if k != "_dir"}
    return add, forces, resid, stopF


def joint_ratio(jn):
    return 1.0 if jn in ("A", "B", "C", "D") else 2.0


def simulate(p, t_end=60.0, dt=2e-4, record_every=20):
    """Fixed-step RK4 reference run for ground modes (base fixed). Returns history dict."""
    assert p["env"] != "orbit", "the reference twin covers the ground modes; orbit uses the reduced model"
    bodies = build(p)
    a = math.radians(p["alpha_stow_deg"]); ad = 0.0
    state = {"latched": False, "dir": -1.0}
    hist = {"t": [], "a": [], "ad": [], "resid": [], "Fmax": []}
    af = math.radians(p["alpha_final_deg"])
    t = 0.0
    def f(a_, ad_):
        add, forces, resid, _ = accel(a_, ad_, p, bodies, state)
        return ad_, add, forces, resid
    i = 0
    while t < t_end:
        k1 = f(a, ad); k2 = f(a + dt / 2 * k1[0], ad + dt / 2 * k1[1])
        k3 = f(a + dt / 2 * k2[0], ad + dt / 2 * k2[1]); k4 = f(a + dt * k3[0], ad + dt * k3[1])
        a += dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        ad += dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        t += dt
        if a <= af:
            state["latched"] = True
        if i % record_every == 0:
            hist["t"].append(t); hist["a"].append(a); hist["ad"].append(ad); hist["resid"].append(k1[3])
            hist["Fmax"].append(max(float(np.linalg.norm(v)) for kk, v in k1[2].items() if kk not in ("NB", "ND")))
        i += 1
        if state["latched"] and abs(ad) < 1e-4 and t > 0.05:
            break
    return {k: np.array(v) for k, v in hist.items()}
