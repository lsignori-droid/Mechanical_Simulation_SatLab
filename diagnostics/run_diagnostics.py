"""ggsim diagnostic test campaign (7 Oct 2026; rerun on v0.4 after the fixes, orbit 510-590 km).

Every test records: id, group, name, value, reference, tolerance, status (PASS / FLAG / FAIL / INFO),
source of the reference, and a note. Results: diagnostics/results.json.

    python diagnostics/run_diagnostics.py            # everything (about 20 min)
    python diagnostics/run_diagnostics.py --only A B # selected groups
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import subprocess
import sys
import time
import traceback
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "studies"))
from ggsim import config, flex, frames as F, linear, sim, structures, packaging, screening  # noqa: E402
from ggsim import environment as env  # noqa: E402
from ggsim.dynamics import Model, ShapeState, integrate  # noqa: E402
from ggsim.massprops import MassModel  # noqa: E402
from ggsim.orbit import CircularOrbit, MU, RE  # noqa: E402
from ggsim.outcomes import attitude_history, dominant_period_min  # noqa: E402
from ggsim.torques import gravity_gradient  # noqa: E402

OUT = ROOT / "diagnostics"
RESULTS = []
SRC = {
    "kepler": "Kepler's third law, T = 2 pi sqrt(a^3 / mu)",
    "hughes": "Hughes, Spacecraft Attitude Dynamics, ch. 9 (gravity-gradient libration); AER506 Lecture 17 eq. 17.8 (vatankhahghadim.github.io/AER506/Notes/17%20-%20Gravity%20Gradient%20Stabilization.pdf)",
    "kaplan": "Kaplan quartic for roll/yaw, as in Siahpush & Sexton, SmallSat 1987 eqs. 10-11",
    "smad": "SMAD disturbance torque formulas, as reproduced in MIT 16.851 PS3 (ocw.mit.edu)",
    "ecss": "ECSS-E-ST-10-04C Annex G, NRLMSISE-00 tables G-1 to G-3 (spenvis.oma.be/ecss/e_st_10_04c/ecss_18_09_0X.htm)",
    "ussa": "US Standard Atmosphere 1976, PDAS BigTables Table 1 (pdas.com/bigtables.html)",
    "igrf": "Beggan et al. 2026, IGRF-14, Earth Planets Space 78:127, Tables 2-3",
    "zhu": "Zhu et al. 2021, Geosci. Instrum. Method. Data Syst. 10:227 (LEO field 20-60 uT)",
    "oltrogge": "Oltrogge & Leveque 2011, An Evaluation of CubeSat Orbital Decay, SmallSat (Cd 2.2 typical)",
    "sturrock": "Sturrock et al. 2025, Adv. Space Res. 75, Fig. 11 (1U CubeSat Cd 1.24-1.60 with alpha 0.9)",
    "snap1": "Steyn & Hashida 2001, SNAP-1 in-orbit performance, SmallSat (residual dipole 0.13 A m^2)",
    "burton": "Burton et al., IAC-12-C1.9.6 (RAX-1, O/OREOS residual dipoles 0.07-0.31 A m^2)",
    "xy1": "Wei et al. 2020, CEAS Space J. 12:33 (XY-1 requirement residual dipole <= 0.01 A m^2)",
    "imtq": "ISISpace iMTQ brochure (0.2 A m^2); NewSpace NCTR-M002 (0.2 A m^2); CubeSpace CR0002-CR0020 (0.2-2 A m^2)",
    "roark": "Roark's Formulas, torsion of a solid rectangle (table as reproduced at en.wikipedia.org/wiki/Torsion_constant)",
    "eb": "Euler-Bernoulli beam: cantilever beta L = 1.8751, 4.6941, 7.8548; free-free 4.7300",
    "tipmass": "Tip-mass cantilever frequency equation, Labuda et al. arXiv:1604.00601 eq. B13",
    "rosa": "Chamberlain et al. 2017, ROSA on-orbit dynamics, NTRS 20190000446 Table 4",
    "safe": "Pinson, SAFE mechanism damping, NTRS 19870006908 Table 1",
    "stem": "Staugaitis & Predmore 1970, NASA TN D-5997 Table 5 (STEM boom damping)",
    "polarbear": "Hunt & Ray, Polar BEAR, SmallSat (digitalcommons.usu.edu, article 2849): pitch libration 62 min",
    "bender": "Bender, Cal Poly 2011, Stabilizing 3U CubeSats Using Gravity Gradient (digitalcommons.calpoly.edu/aerosp/41)",
    "cubesats": "SkyCube, IceCube, UNITE deployment and re-entry dates (Wikipedia pages)",
    "conservation": "Conservation of angular momentum / energy (exact for the stated case)",
    "self": "Internal consistency (two independent computations in this campaign)",
    "review": "Independent code review (this campaign), reproduced here",
    "results": "ggsim results files (studies/results/*.json)",
}


def rec(tid, group, name, value, ref, tol, status, source, note=""):
    RESULTS.append(dict(id=tid, group=group, name=name, value=value, reference=ref, tolerance=tol,
                        status=status, source=SRC.get(source, source), note=note))
    print(f"[{status:4}] {tid} {name}: {value}  (ref {ref})  {note}", flush=True)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def pf(ok, flag=False):
    return "PASS" if ok else ("FLAG" if flag else "FAIL")


# ----------------------------------------------------------------------------- helpers
class FixedI(Model):
    """Model with a prescribed inertia (textbook test bodies)."""
    def __init__(self, cfg, I):
        super().__init__(cfg)
        I = np.array(I, float)
        self.I_fixed = np.diag(I) if I.ndim == 1 else I

    def shape(self, t):
        z3 = np.zeros(3)
        return ShapeState(0.0, 0.0, 0.0, self.I_fixed, np.zeros((3, 3)), z3, z3)


def gg_cfg(alt=500.0, euler=(0, 0, 0), rates=(0, 0, 0), gg=True, **over):
    o = {"orbit.alt_km": alt, "initial.euler321_deg": list(euler), "initial.rates_rel_lvlh_degps": list(rates),
         "torques.gravity_gradient": gg, "run.rtol": 1e-11, "run.atol": 1e-13}
    o.update(over)
    return config.load(overrides=o)


def run_fixed(I, T, dt=20.0, **kw):
    cfg = gg_cfg(**kw)
    m = FixedI(cfg, I)
    t, Y = integrate(m, (0.0, T), m.initial_state(), dt, dt, 1e-11, 1e-13)
    h = attitude_history(m, t, Y)
    return m, t, Y, h


def side_cfg(N=12, body=2.5, top=0.6, stack=4, alt=550.0, yaw=0.0):
    import side_pantograph as SP
    cfg, _, _ = SP.build(N, body, top, stack, alt, yaw)
    return cfg


# ============================================================================= A. attitude physics
def group_A():
    G = "A"
    # A01 orbit
    errs = []
    for alt in (400, 500, 600):
        o = CircularOrbit(alt, 51.6)
        a = RE + alt * 1e3
        errs.append(rel(o.period, 2 * np.pi * np.sqrt(a**3 / MU)))
        r, v = o.state(1234.5)
        errs += [rel(np.linalg.norm(r), a), rel(np.linalg.norm(v), np.sqrt(MU / a)), abs(r @ v) / (a * np.linalg.norm(v))]
    T500 = CircularOrbit(500, 51.6).period / 60
    rec("A01", G, "Circular orbit: period, radius, speed, r perpendicular to v (400/500/600 km)", f"max rel err {max(errs):.1e}; T(500 km) = {T500:.2f} min",
        "Kepler: 94.62 min at 500 km", "1e-12", pf(max(errs) < 1e-12), "kepler")
    # A02 quaternion / DCM
    rng = np.random.default_rng(7)
    e1 = e2 = 0.0
    for _ in range(5000):
        q = rng.normal(size=4); q /= np.linalg.norm(q)
        C = F.q_to_dcm(q); q2 = F.dcm_to_q(C)
        e1 = max(e1, min(np.abs(q - q2).max(), np.abs(q + q2).max()))
        e2 = max(e2, np.abs(C @ C.T - np.eye(3)).max(), abs(np.linalg.det(C) - 1))
    rec("A02", G, "Quaternion to DCM and back, orthonormality (5000 random)", f"round trip {e1:.1e}, orthonormality {e2:.1e}", "0", "1e-12",
        pf(e1 < 1e-12 and e2 < 1e-12), "self")
    # A03 Euler 3-2-1
    e = 0.0
    for _ in range(5000):
        ypr = rng.uniform([-np.pi, -1.5, -np.pi], [np.pi, 1.5, np.pi])
        e = max(e, np.abs(np.array(F.C_BL_to_euler321(F.euler321_to_C_BL(*ypr))) - ypr).max())
    rec("A03", G, "Euler 3-2-1 to DCM and back (5000 random, |pitch| < 86 deg)", f"{e:.1e} rad", "0", "1e-10", pf(e < 1e-10), "self")
    # A04 GG torque vs SMAD single-axis formula
    I = np.diag([0.6, 0.62, 0.05]); r = RE + 500e3
    worst = 0.0
    for th in np.radians([5, 20, 45, 70]):
        rB = r * np.array([np.sin(th), 0.0, np.cos(th)])          # pitched by th about y
        T = gravity_gradient(rB, I)
        smad = 3 * MU / (2 * r**3) * (I[0, 0] - I[2, 2]) * np.sin(2 * th)
        worst = max(worst, rel(abs(T[1]), smad), abs(T[0]) + abs(T[2]))
    rec("A04", G, "Gravity-gradient torque vs SMAD T = 3 mu/(2 r^3) (Imax - Imin) sin 2 theta", f"max rel err {worst:.1e}", "SMAD formula", "1e-12",
        pf(worst < 1e-12), "smad")
    # A05/A06 small-amplitude libration from the nonlinear sim
    I = [0.60, 0.62, 0.05]
    n = CircularOrbit(500, 51.6).n
    wp, wry = linear.frequencies(np.diag(I), n)
    T = 8 * 2 * np.pi / n
    _, t, Y, h = run_fixed(I, T, euler=(0, 1.0, 0))
    Pp = dominant_period_min(t, h["pitch"])
    rec("A05", G, "Small pitch libration period, nonlinear sim vs linear theory", f"{Pp:.2f} min", f"{2*np.pi/wp/60:.2f} min (n sqrt(3 sigma2))", "1%",
        pf(rel(Pp, 2 * np.pi / wp / 60) < 0.01), "hughes")
    _, t, Y, h = run_fixed(I, 16 * 2 * np.pi / n, euler=(0, 0, 1.0))
    Pr = dominant_period_min(t, h["roll"])
    cand = [2 * np.pi / w / 60 for w in wry]
    best = min(cand, key=lambda c: rel(Pr, c))
    rec("A06", G, "Small roll/yaw libration period vs Kaplan quartic", f"{Pr:.2f} min", f"{best:.2f} min (roots {', '.join(f'{c:.1f}' for c in cand)} min)", "2%",
        pf(rel(Pr, best) < 0.02), "kaplan")
    # A07 thin rod limits
    wp, wry = linear.frequencies(np.diag([1.0, 1.0, 1e-9]), n)
    rec("A07", G, "Thin rod: pitch sqrt(3) n, roll 2 n", f"pitch {wp/n:.6f} n, roll {max(wry)/n:.6f} n", "1.732051 n, 2.000000 n", "1e-6",
        pf(abs(wp / n - np.sqrt(3)) < 1e-6 and abs(max(wry) / n - 2) < 1e-6), "hughes")
    # A08 large-amplitude pitch vs elliptic integral
    s2 = (I[0] - I[2]) / I[1]
    errs = []
    for th0 in (30.0, 60.0, 80.0):
        w0 = n * np.sqrt(3 * s2)
        Tex = 4 * ellipk(np.sin(np.radians(th0)) ** 2) / w0
        _, t, Y, h = run_fixed(I, 3.2 * Tex, dt=5.0, euler=(0, th0, 0))
        p = h["pitch"]
        zc = t[1:][(p[:-1] > 0) & (p[1:] <= 0)]
        Tsim = np.mean(np.diff(zc)) if len(zc) > 1 else np.nan
        errs.append((th0, Tsim / 60, Tex / 60, rel(Tsim, Tex)))
    rec("A08", G, "Large pitch swing period (30/60/80 deg) vs exact pendulum elliptic integral",
        "; ".join(f"{a:.0f} deg: {b:.2f} min" for a, b, c, d in errs), "; ".join(f"{c:.2f}" for a, b, c, d in errs), "0.2%",
        pf(max(e[3] for e in errs) < 0.002), "hughes", "planar pitch obeys theta'' = -(3/2) n^2 sigma2 sin 2theta")
    # A09 capture threshold
    qc = np.degrees(n * np.sqrt(3 * s2))
    res = []
    for f in (0.97, 1.03):
        mdl, t, Y, h = run_fixed(I, 3 * 2 * np.pi / n, dt=10.0, rates=(0, f * qc, 0))
        th = []
        for ti, yi in zip(t, Y):                                   # continuous in-plane boom angle from the DCM
            rI, vI = mdl.orbit.state(ti); bL = (F.q_to_dcm(yi[:4]).T @ F.lvlh_dcm(rI, vI)).T @ np.array([0, 0, 1.0])
            th.append(np.arctan2(bL[0], bL[2]))
        res.append(np.degrees(np.max(np.abs(np.unwrap(th)))))
    ok = res[0] < 90 and res[1] > 100
    rec("A09", G, "Capture threshold: start upright with pitch rate 0.97x / 1.03x the separatrix rate sqrt(3 sigma2) n",
        f"max pitch {res[0]:.0f} deg / {res[1]:.0f} deg", "captured below, tumbles above", "-", pf(ok), "hughes")
    # A10 stability regions, linear prediction vs nonlinear growth
    cases = [("Lagrange Iy>Ix>Iz", [0.60, 0.62, 0.05]), ("pitch unstable Ix<Iz", [0.05, 0.62, 0.60]),
             ("roll/yaw unstable (DeBra-Delp fails)", [1.0, 0.5, 0.6])]
    out, allok = [], True
    for name, Ic in cases:
        st = linear.stability(np.diag(Ic), axes="body")      # this orientation, as started
        stable = st["pitch_stable"] and st["roll_yaw_stable"]
        _, t, Y, h = run_fixed(Ic, 20 * 2 * np.pi / n, dt=60.0, euler=(0.5, 0.5, 0.5))
        amp = np.degrees(max(np.max(np.abs(h["pitch"])), np.max(np.abs(h["roll"]))))
        grew = amp > 5.0
        allok &= (stable != grew)
        out.append(f"{name}: theory {'stable' if stable else 'unstable'}, sim max {amp:.1f} deg")
    rec("A10", G, "Stability regions: linear prediction vs nonlinear growth over 20 orbits (0.5 deg start)", "; ".join(out), "stable stays < 5 deg, unstable grows", "-",
        pf(allok), "hughes")
    # A11 Jacobi 5 days
    cfg = config.load(overrides={"initial.euler321_deg": [3.0, 5.0, 3.0], "initial.rates_rel_lvlh_degps": [0.01, -0.01, 0.005],
                                 "run.orbits": 5 * 86400 / 5553.6, "run.output_step_s": 120.0, "run.max_step_s": 120.0})
    m = sim.run(cfg)["metrics"]
    rec("A11", G, "Jacobi integral drift, GG only, 5 days", f"{m['jacobi_drift_rel']:.1e}", "conserved", "1e-6", pf(m["jacobi_drift_rel"] < 1e-6), "conservation")
    # A12 spin-down through deployment, torque free
    cfg = config.load(overrides={"torques.gravity_gradient": False, "deploy.enabled": True, "deploy.t_start_s": 0.0, "deploy.duration_s": 60.0,
                                 "initial.rates_rel_lvlh_degps": [2.0, 0.0, 0.0], "orbit.alt_km": 100000.0, "run.orbits": 120.0 / CircularOrbit(100000, 51.6).period,
                                 "run.output_step_s": 1.0, "run.max_step_s": 1.0})
    r = sim.run(cfg)
    md = r["model"]; Ps = md.mm.props(md.mm.a_stow); Pd = md.mm.props(md.mm.a_final)
    H = r["deploy"]["H_I"]; drift = np.max(np.linalg.norm(H - H[0], axis=1)) / np.linalg.norm(H[0])
    w0, w1 = np.linalg.norm(r["Y"][0, 4:7]), np.linalg.norm(r["Y"][-1, 4:7])
    pred = Ps.I[0, 0] / Pd.I[0, 0]
    rec("A12", G, "Torque-free deployment: angular momentum kept, spin rate falls by I_stowed / I_deployed",
        f"H drift {drift:.1e}; rate ratio {w1/w0:.4f}", f"0; {pred:.4f}", "1e-9; 2%", pf(drift < 1e-9 and rel(w1 / w0, pred) < 0.02), "conservation",
        "spin about body x; small products of inertia make the ratio approximate")
    # A13 torque-free axisymmetric body: body-frame precession rate
    Iax = [1.0, 1.0, 0.3]
    cfg = gg_cfg(gg=False, alt=100000.0, rates=(0.6, 0.0, 3.0))
    mdl = FixedI(cfg, Iax)
    y0 = mdl.initial_state()
    t, Y = integrate(mdl, (0, 1200.0), y0, 0.5, 0.5, 1e-11, 1e-13)
    w = Y[:, 4:7]
    lam = (Iax[2] - Iax[0]) / Iax[0] * w[0, 2]
    Psim = dominant_period_min(t, w[:, 0]) * 60
    Iv = np.array(Iax); E = 0.5 * np.einsum("ij,j,ij->i", w, Iv, w); Hb = np.linalg.norm(w * Iv, axis=1)
    rec("A13", G, "Torque-free axisymmetric body: precession period of the transverse rate, energy, |H|",
        f"{Psim:.3f} s; E drift {np.ptp(E)/E[0]:.1e}; |H| drift {np.ptp(Hb)/Hb[0]:.1e}", f"{2*np.pi/abs(lam):.3f} s (2 pi I1 / |(I3-I1) w3|)", "0.5%; 1e-9",
        pf(rel(Psim, 2 * np.pi / abs(lam)) < 0.005 and np.ptp(E) / E[0] < 1e-9), "conservation")
    # A14 pantograph force ratio
    cfg = side_cfg(); mm = MassModel(cfg); pg = mm.pg
    err = max(rel(pg.static_squeeze_force(a, 1.0), pg.N * np.tan(a)) for a in np.radians([10, 30, 60, 80]))
    rec("A14", G, "Pantograph squeeze force = N tan(alpha) x tip load (virtual work)", f"max rel err {err:.1e}", "N tan alpha", "1e-12", pf(err < 1e-12), "self")
    # A15 mass properties vs an independent assembly
    rec_mass_independent(G)
    # A16 Polar BEAR pitch libration
    o = CircularOrbit(1000, 98.0)
    wp, _ = linear.frequencies(np.diag([934.0, 937.0, 29.0]), o.n)
    _, t, Y, h = run_fixed([934.0, 937.0, 29.0], 6 * o.period, dt=20.0, alt=1000.0, euler=(0, 2.0, 0))
    Pp = dominant_period_min(t, h["pitch"])
    rec("A16", G, "Polar BEAR (flight): pitch libration period from its published inertias", f"linear {2*np.pi/wp/60:.1f} min, sim {Pp:.1f} min", "62 min (flight)", "3%",
        pf(rel(Pp, 62.0) < 0.03), "polarbear")


def rec_mass_independent(G):
    """Rebuild the side-pocket boom's mass, CM and inertia from boxes with my own geometry code."""
    cfg = side_cfg(); mm = MassModel(cfg)
    p, b, m = cfg["pantograph"], cfg["bus"], cfg["masses"]
    rho = 2700.0
    N, l, w, t = p["stages"], p["link_len_m"], p["link_w_m"], p["link_t_m"]
    a = np.radians(p["alpha_final_deg"])
    parts = []                                                     # (mass, center, inertia about own center in B)
    def box(mass, dims, Rm=np.eye(3)):
        a_, b_, c_ = dims
        Il = mass / 12 * np.diag([b_**2 + c_**2, a_**2 + c_**2, a_**2 + b_**2])
        return Rm @ Il @ Rm.T
    parts.append((b["mass_kg"], np.array(b["cm_offset_m"]), box(b["mass_kg"], b["dims_m"])))
    root = np.array([p["mount_offset_m"][0], p["mount_offset_m"][1], p["mount_z_m"]])
    npins = 3 * N + 2
    mlink = rho * l * w * t + p["pin_mass_kg"] * npins / (2 * N)
    h = l * np.cos(a)
    for k in range(N):
        for sgn, yl in ((1, t / 2), (-1, -t / 2)):
            # scissor plane = B y-z (plane yaw 90 deg): P x -> B y, P y -> B -x
            cP = np.array([0.0, yl, (k + 0.5) * h])
            c = root + np.array([-cP[1], cP[0], cP[2]])
            ex = np.array([0.0, sgn * np.sin(a), np.cos(a)])        # link axis in B
            ez = np.array([1.0, 0.0, 0.0]); ey = np.cross(ez, ex)
            Rm = np.column_stack([ex, ey, ez])
            parts.append((mlink, c, box(mlink, [l, w, t], Rm)))
    tip = root + np.array([0, 0, N * l * np.cos(a) + m["tip_dims_m"][2] / 2]) + np.array(m["tip_offset_m"])
    parts.append((m["tip_kg"], tip, box(m["tip_kg"], m["tip_dims_m"])))
    M = sum(x[0] for x in parts); cm = sum(x[0] * x[1] for x in parts) / M
    I = sum(x[2] + x[0] * ((x[1] - cm) @ (x[1] - cm) * np.eye(3) - np.outer(x[1] - cm, x[1] - cm)) for x in parts)
    P = mm.props(mm.a_final)
    eI = np.max(np.abs(I - P.I)) / np.max(np.abs(P.I))
    rec("A15", G, "Mass, CM and inertia of the deployed side-pocket boom vs an independent box-by-box assembly",
        f"mass {rel(M, P.mass):.1e}, CM {np.max(np.abs(cm - P.cm)):.1e} m, inertia {eI:.1e} rel", "0", "1e-9; 1e-6 m; 1e-3",
        pf(rel(M, P.mass) < 1e-9 and np.max(np.abs(cm - P.cm)) < 1e-6 and eI < 1e-3), "self",
        "ggsim treats links as slender rods; the difference is the links' own cross-section inertia")


# ============================================================================= B. environment
def group_B():
    G = "B"
    import pymsis
    from ggsim.screening import ALT_KM, RHO
    date = np.datetime64("2027-03-20T12:00")
    lons = np.arange(0, 360, 15); lats = np.arange(-50, 51, 10)
    def band(alt, f107, ap, version):
        res = pymsis.calculate(date, lons, lats, alt, f107s=[f107], f107as=[f107], aps=[[ap] * 7], version=version)
        return float(np.asarray(res)[..., pymsis.Variable.MASS_DENSITY].ravel().mean())
    # B01 reproduce the stored table
    worst = 0.0
    for case, (f, ap) in {"low": (70, 4), "nominal": (150, 15), "high": (250, 50)}.items():
        for i, alt in enumerate(ALT_KM):
            worst = max(worst, rel(RHO[case][i], band(alt, f, ap, 2.1)))
    rec("B01", G, f"Density table reproduced from NRLMSIS 2.1 (pymsis 0.13), all {3 * len(ALT_KM)} entries", f"max rel diff {worst:.1e}", "table in screening.py", "1e-3",
        pf(worst < 1e-3), "self", "stored to 4 significant figures")
    # B02 vs ECSS NRLMSISE-00 tables
    ecss = {"low": (65, 0, {400: 5.75e-13, 500: 6.79e-14, 600: 1.23e-14}), "mean": (140, 15, {400: 3.96e-12, 500: 7.85e-13, 600: 1.80e-13}),
            "high": (250, 45, {400: 1.40e-11, 500: 3.76e-12, 600: 1.14e-12})}
    rows = []; worst = 0.0
    for case, (f, ap, tab) in ecss.items():
        for alt, v in tab.items():
            mine = band(alt, f, ap, 0)
            worst = max(worst, rel(mine, v)); rows.append(f"{case} {alt}: {mine:.2e} vs {v:.2e}")
    rec("B02", G, "Same method with NRLMSISE-00 at the ECSS conditions vs ECSS-E-ST-10-04C tables G-1 to G-3", f"max rel diff {worst:.0%}", "ECSS tables", "25%",
        pf(worst < 0.25, flag=True), "ecss", "; ".join(rows))
    # B03 ggsim nominal vs ECSS mean and USSA-76
    ours = {h: RHO["nominal"][list(ALT_KM).index(h)] for h in (400, 500, 600)}     # by altitude, not position (table grew in v0.4)
    r_e = {k: ours[k] / v for k, v in ecss["mean"][2].items()}
    ussa = {400: 2.8028e-12, 500: 5.2148e-13, 600: 1.1367e-13}
    r_u = {k: ours[k] / v for k, v in ussa.items()}
    rec("B03", G, "ggsim 'nominal' density (F10.7 150, Ap 15, MSIS 2.1) vs ECSS mean (F10.7 140, MSISE-00) and USSA-76",
        "x" + ", x".join(f"{r_e[k]:.2f}" for k in (400, 500, 600)) + " ECSS; x" + ", x".join(f"{r_u[k]:.2f}" for k in (400, 500, 600)) + " USSA-76",
        "within the low-high band", "inside ECSS low..high", "FLAG", "ecss",
        "nominal is 19-30% denser than the ECSS mean: slightly conservative for drag; USSA-76 is a lower-activity atmosphere")
    # B04 dipole vs IGRF-14
    g10, g11, h11 = -29350.0, -1410.3, 4545.5
    B0 = np.sqrt(g10**2 + g11**2 + h11**2) * 1e-9
    M = 4 * np.pi * (6371.2e3) ** 3 * B0 / (4 * np.pi * 1e-7)
    tilt = np.degrees(np.arccos(abs(g10) * 1e-9 / B0))
    lon = np.degrees(np.arctan2(h11, g11)) - 180
    d0 = config.load()["environment"]
    ok = rel(d0["dipole_moment_Am2"], M) < 0.01 and abs(d0["dipole_tilt_deg"] - tilt) < 0.05 and abs(d0["dipole_lon_deg"] - lon) < 0.1
    rec("B04", G, "Dipole option: moment, tilt and pole longitude vs IGRF-14 (2025)",
        f"M {d0['dipole_moment_Am2']:.3e} A m^2, tilt {d0['dipole_tilt_deg']:.2f} deg, pole lon {d0['dipole_lon_deg']:.2f} deg",
        f"M {M:.3e}, tilt {tilt:.2f} deg, pole lon {lon:.2f} deg", "1%; 0.05 deg; 0.1 deg", pf(ok), "igrf",
        "v0.3 used tilt 11.0 deg, pole -72.0 deg")
    # B05 tilted dipole vs full IGRF along an orbit
    import ppigrf, datetime as _dt
    o = CircularOrbit(550, 51.6)
    ts = np.linspace(0, 86400, 400)
    dflt = config.load()["environment"]
    fld = env.make_field(dflt, o.r)          # the field every run uses by default
    errs_mag, errs_ang, mags, d_mag, d_ang = [], [], [], [], []
    for t in ts:
        rI, _ = o.state(t)
        Bi = fld(rI, t)
        Bd = env.b_field_I(rI, t)
        th = env.WE * t
        Cz = np.array([[np.cos(th), np.sin(th), 0], [-np.sin(th), np.cos(th), 0], [0, 0, 1]])   # inertial -> Earth-fixed
        rE, BE = Cz @ rI, Cz @ Bi
        lat = np.arcsin(rE[2] / np.linalg.norm(rE)); lo = np.arctan2(rE[1], rE[0])
        e_ = np.array([-np.sin(lo), np.cos(lo), 0]); n_ = np.array([-np.sin(lat) * np.cos(lo), -np.sin(lat) * np.sin(lo), np.cos(lat)])
        u_ = np.array([np.cos(lat) * np.cos(lo), np.cos(lat) * np.sin(lo), np.sin(lat)])
        BdE = Cz @ Bd
        mine = np.array([BE @ e_, BE @ n_, BE @ u_]) * 1e9
        dip = np.array([BdE @ e_, BdE @ n_, BdE @ u_]) * 1e9
        th_c = 90.0 - np.degrees(lat)
        Br, Bt, Bp = [float(np.ravel(v)[0]) for v in ppigrf.igrf_gc(np.linalg.norm(rE) / 1e3, th_c, np.degrees(lo), _dt.datetime.fromisoformat(dflt["field_epoch"]))]
        ref = np.array([Bp, -Bt, Br])                      # east, north, up
        mags.append(np.linalg.norm(ref))
        ang = lambda x: np.degrees(np.arccos(np.clip(x @ ref / np.linalg.norm(x) / np.linalg.norm(ref), -1, 1)))
        errs_mag.append(rel(np.linalg.norm(mine), np.linalg.norm(ref))); errs_ang.append(ang(mine))
        d_mag.append(rel(np.linalg.norm(dip), np.linalg.norm(ref))); d_ang.append(ang(dip))
    rms = lambda v: float(np.sqrt(np.mean(np.square(v))))
    rec("B05", G, f"Default field model ({dflt['field_model']}) vs direct IGRF-14 along one day of a 550 km, 51.6 deg orbit",
        f"magnitude max {max(errs_mag):.1e}; direction max {max(errs_ang):.3f} deg",
        f"IGRF-14 via ppigrf (degree 13), magnitude {min(mags)/1e3:.0f}-{max(mags)/1e3:.0f} uT", "1e-3; 0.05 deg",
        pf(max(errs_mag) < 1e-3 and max(errs_ang) < 0.05), "igrf",
        f"the dipole option (dashboard) still misses up to {max(d_mag):.0%} of the magnitude (RMS {rms(d_mag):.0%}) and {max(d_ang):.0f} deg of direction")
    mm_ = []
    for alt in (510, 590):
        o_ = CircularOrbit(alt, 51.6); f_ = env.make_field(dflt, o_.r)
        mm_ += [np.linalg.norm(f_(o_.state(t)[0], t)) * 1e6 for t in np.linspace(0, 86400, 400)]
    # bounds: |B| from IGRF-14 directly over every latitude the 51.6 deg orbit reaches, at 510 and 590 km
    TH, PH = np.meshgrid(np.arange(38.4, 141.7, 1.0), np.arange(-180, 180, 1.0), indexing="ij")
    bnd = []
    for alt in (510, 590):
        Br_, Bt_, Bp_ = ppigrf.igrf_gc(CircularOrbit(alt, 51.6).r / 1e3, TH.ravel(), PH.ravel(), _dt.datetime.fromisoformat(dflt["field_epoch"]))
        bnd.append(np.sqrt(np.square(Br_) + np.square(Bt_) + np.square(Bp_)) * 1e-3)
    lo_, hi_ = min(float(np.min(x)) for x in bnd), max(float(np.max(x)) for x in bnd)
    rec("B06", G, "Field magnitude along 510 and 590 km orbits (default field, one day each)", f"{min(mm_):.1f}-{max(mm_):.1f} uT",
        f"inside the IGRF-14 extremes over the reachable latitudes, {lo_:.1f}-{hi_:.1f} uT", "0.1%",
        pf(min(mm_) >= lo_ * 0.999 and max(mm_) <= hi_ * 1.001), "igrf",
        "Zhu 2021 quotes ~20 to ~60 uT for LEO; the 17.7 uT minimum is the South Atlantic Anomaly, which the v0.3 dipole could not show")
    # B07 relative wind
    o = CircularOrbit(400, 51.6); rI, vI = o.state(0.0)
    w = env.wind_I(rI, vI); vr, _, _ = screening.rel_wind(400e3, 51.6)
    rec("B07", G, "Co-rotating atmosphere: relative wind at the ascending node, 400 km", f"{np.linalg.norm(w):.1f} m/s", f"{vr:.1f} m/s (independent formula)", "1e-6",
        pf(rel(np.linalg.norm(w), vr) < 1e-6), "self")
    # B08 Cd
    rec("B08", G, "Drag coefficient Cd = 2.2", "2.2", "2.2 typical (Oltrogge 2011); 1.24-1.60 for a 1U at 400 km with accommodation 0.9 (Sturrock 2025)", "-", "FLAG", "oltrogge",
        "standard practice, but peer-reviewed gas-surface models give 25-45% lower values; see B09 for the effect")
    # B09 Cd sensitivity on the recommended design at 400 km
    res = {}
    for cd in (1.6, 2.2, 2.8):
        cfg = side_cfg(alt=510.0); cfg["environment"]["cd"] = cd
        mtr = sim.run(cfg)["metrics"]; res[cd] = (mtr["tilt_rms_deg"], mtr["pointing_fraction"])
    rec("B09", G, "Recommended design at 510 km: RMS tilt with Cd 1.6 / 2.2 / 2.8", " / ".join(f"{v[0]:.1f} deg ({v[1]:.0%})" for v in res.values()),
        "passes 10 deg for 95%", "-", pf(all(v[1] >= 0.95 for v in res.values()), flag=True), "self")
    # B10 residual dipole
    d_def = config.load()["environment"]["residual_dipole_Am2"][0]
    rec("B10", G, f"Residual magnetic dipole default {d_def:g} A m^2", f"{d_def:g} A m^2 (the proposed requirement)",
        "flight without a requirement: SNAP-1 0.13, RAX-1 / O/OREOS transverse 0.07-0.31; XY-1 requirement <= 0.01; NCTR-M002 rod residual < 0.005", "-",
        "FLAG", "snap1", "default now equals the proposed requirement (XY-1 precedent); stays open until the assembled bus is measured")
    res = {}
    cases = ((0.01, 0.0), (0.05, 0.0), (0.1, 0.0), (0.1, 0.08))
    for alt in (510.0, 590.0):
        for d, comp in cases:
            cfg = side_cfg(alt=alt); cfg["environment"]["residual_dipole_Am2"] = [d, 0.0, 0.0]; cfg["control"]["dipole_comp_Am2"] = [comp, 0.0, 0.0]
            mtr = sim.run(cfg)["metrics"]; res[(alt, d, comp)] = (mtr["tilt_rms_deg"], mtr["pointing_fraction"], mtr.get("magnetorquer_duty_mean", 0))
    lab = lambda d, c: f"{d:g}" + (f" (comp {c:g})" if c else "")
    rec("B11", G, "Recommended design: RMS tilt with residual dipole 0.01 / 0.05 / 0.1 / 0.1 with 0.08 cancelled (510 km | 590 km)",
        " | ".join(" / ".join(f"{res[(a, d, c)][0]:.1f} deg" for d, c in cases) for a in (510.0, 590.0)), "passes 10 deg for 95%", "-",
        pf(all(v[1] >= 0.95 for v in res.values()), flag=True), "burton",
        "fails: " + (", ".join(f"{a:.0f} km {lab(d, c)}" for (a, d, c), v in res.items() if v[1] < 0.95) or "none")
        + "; single runs, see D05 for spreads")
    # B12 magnetorquer size
    rec("B12", G, "Magnetorquer maximum dipole 0.2 A m^2", "0.2 A m^2", "iMTQ 0.2; NCTR-M002 0.2; CubeSpace 0.2-2.0; GomSpace GST-600 0.23-0.50", "-", "PASS", "imtq")
    # B13 control law properties
    from ggsim.control import MagnetorquerPD
    cfg = side_cfg(); mm = MassModel(cfg); n = CircularOrbit(550, 51.6).n
    ctrl = MagnetorquerPD({**cfg["control"], "m_max_Am2": 1e9}, mm.props(mm.a_final).I, n)
    rng = np.random.default_rng(3); e1 = e2 = 0.0
    for _ in range(500):
        q = rng.normal(size=4); q /= np.linalg.norm(q); C_BL = F.q_to_dcm(q).T
        w = rng.normal(size=3) * 1e-3; B = rng.normal(size=3) * 3e-5
        m_ = ctrl.dipole(C_BL, w, B)
        w_rel = w - C_BL @ np.array([0, -n, 0]); C_BT = C_BL @ ctrl.C_TL.T; qe = F.dcm_to_q(C_BT.T)
        tau = -ctrl.Kp @ (2 * qe[1:]) - ctrl.Kd @ w_rel
        tperp = tau - (tau @ B) * B / (B @ B)
        e1 = max(e1, abs(m_ @ B) / (np.linalg.norm(m_) * np.linalg.norm(B) + 1e-30))
        e2 = max(e2, np.linalg.norm(np.cross(m_, B) - tperp) / (np.linalg.norm(tperp) + 1e-30))
    rec("B13", G, "Magnetorquer law: dipole perpendicular to B, delivered torque = desired torque projected off B", f"{e1:.1e}; {e2:.1e}", "0; 0", "1e-9",
        pf(e1 < 1e-9 and e2 < 1e-9), "self")
    # B14 drag torque vs SMAD for one box
    cfg = side_cfg(alt=510.0); mdl = Model(cfg)
    rI, vI = mdl.orbit.state(0.0); C_IB = F.lvlh_dcm(rI, vI) @ F.rot(0, np.pi).T
    tq, _ = mdl.torque_parts(0.0, C_IB, np.zeros(3), mdl.shape(0.0))
    vw = C_IB.T @ env.wind_I(rI, vI, True); vn = np.linalg.norm(vw); vh = vw / vn
    q = 0.5 * mdl.rho * vn**2 * cfg["environment"]["cd"]; cm = mdl.mm.props(mdl.mm.a_final).cm
    Tsum = sum(np.cross(c - cm, -q * (abs(vh[0]) * d[1] * d[2] + abs(vh[1]) * d[0] * d[2] + abs(vh[2]) * d[0] * d[1]) * vh) for c, d in mdl.mm.drag_boxes(mdl.mm.a_final))
    rec("B14", G, "Drag torque = sum over boxes of 1/2 rho Cd A V^2 x (cp - cm) (SMAD form)", f"{np.linalg.norm(tq['aero']):.3e} N m", f"{np.linalg.norm(Tsum):.3e} N m",
        "1e-12", pf(rel(np.linalg.norm(tq["aero"]), np.linalg.norm(Tsum)) < 1e-12), "smad")
    # B15 decay lifetimes vs ISS-deployed CubeSats
    rec_decay(G, pymsis, band)


def rec_decay(G, pymsis, band):
    from ggsim.screening import ALT_KM, RHO
    low_alts = np.arange(150, 351, 10)
    cases = {"low": (70, 4), "nominal": (150, 15)}
    lowtab = {c: [band(a, f, ap, 2.1) for a in low_alts] for c, (f, ap) in cases.items()}
    def rho(h_km, case):
        if h_km >= 350:
            return env.density(h_km, case)
        return float(np.exp(np.interp(h_km, low_alts, np.log(lowtab[case]))))
    def life(m, A, h0, case, cd=2.2):
        a = RE + h0 * 1e3; t = 0.0; dt = 3600.0 * 6
        while a > RE + 160e3 and t < 4000 * 86400:
            dadt = -rho((a - RE) / 1e3, case) * cd * A / m * np.sqrt(MU * a)
            a += dadt * dt; t += dt
        return t / 86400
    sats = [("SkyCube 1U 1.3 kg, 2014 (near solar max)", 1.3, 0.06 / 4, 411, "nominal", 254),
            ("IceCube 3U 4 kg, 2017-18 (declining)", 4.0, 0.14 / 4, 402, "low", 505),
            ("UNITE 3U 4 kg, 2019-21 (solar min)", 4.0, 0.14 / 4, 400, "low", 994)]
    rows, ok = [], True
    for name, m, A, h0, case, obs in sats:
        L = life(m, A, h0, case)
        rows.append(f"{name}: {L:.0f} d vs {obs} d observed")
        ok &= 0.5 < L / obs < 2.0
    rec("B15", G, "Orbital lifetime from 400 km with ggsim density (MSIS 2.1 below 350 km), mean tumbling area", "; ".join(rows), "observed lifetimes",
        "within a factor of 2", pf(ok, flag=True), "cubesats", "checks density x area together; no solar-cycle variation in the model")


# ============================================================================= C. structure and vibration
def beam_fe(ne, L, E, rho, b, t, tip_mass=0.0, free=False):
    A, Iy, Iz = b * t, b * t**3 / 12, t * b**3 / 12
    G_ = E / 2.66; J = flex.rect_torsion_J(b, t)
    n = ne + 1
    K = np.zeros((6 * n, 6 * n)); M = np.zeros((6 * n, 6 * n))
    ke, me = flex.beam_stiffness(E, G_, A, Iy, Iz, J, L / ne), flex.beam_mass(rho, A, Iy, Iz, L / ne)
    for e in range(ne):
        d = np.r_[6 * e:6 * e + 12]; K[np.ix_(d, d)] += ke; M[np.ix_(d, d)] += me
    M[6 * ne:6 * ne + 3, 6 * ne:6 * ne + 3] += tip_mass * np.eye(3)
    from scipy.linalg import eigh
    dofs = np.r_[0:6 * n] if free else np.r_[6:6 * n]
    lam, V = eigh(K[np.ix_(dofs, dofs)], M[np.ix_(dofs, dofs)])
    return np.sqrt(np.clip(lam, 0, None)) / (2 * np.pi), V, dofs


def group_C():
    G = "C"
    E, rho, b, t, L = 70e9, 2700.0, 0.01, 0.002, 1.0
    A, Iy = b * t, b * t**3 / 12
    c = np.sqrt(E * Iy / (rho * A * L**4)) / (2 * np.pi)
    f, _, _ = beam_fe(20, L, E, rho, b, t)
    ref = np.array([1.87510407, 4.69409113, 7.85475744]) ** 2 * c
    errs = [np.min(np.abs(f - r)) / r for r in ref]
    rec("C01", G, "Beam element: cantilever bending, first 3 modes (20 elements)", ", ".join(f"{min(f, key=lambda x: abs(x-r)):.4f}" for r in ref) + " Hz",
        ", ".join(f"{r:.4f}" for r in ref) + " Hz", "0.1%", pf(max(errs) < 1e-3), "eb")
    # C02 tip mass
    rows, worst = [], 0.0
    for ratio in (0.5, 1.0, 5.0):
        Mt = ratio * rho * A * L
        fn = lambda x: 1 + np.cos(x) * np.cosh(x) + ratio * x * (np.cos(x) * np.sinh(x) - np.sin(x) * np.cosh(x))
        lam = brentq(fn, 0.3, 1.9)
        fex = lam**2 * c
        f, _, _ = beam_fe(20, L, E, rho, b, t, tip_mass=Mt)
        fe1 = f[0]
        worst = max(worst, rel(fe1, fex)); rows.append(f"M/m={ratio}: {fe1:.4f} vs {fex:.4f} Hz")
    rec("C02", G, "Cantilever with tip mass vs exact frequency equation", "; ".join(rows), "exact", "0.2%", pf(worst < 2e-3), "tipmass")
    # C03 free-free
    f, _, _ = beam_fe(20, L, E, rho, b, t, free=True)
    el = f[f > 1e-3 * c]
    fff = 4.73004074**2 * c
    rec("C03", G, "Beam element: free-free first bending mode", f"{min(el, key=lambda x: abs(x-fff)):.4f} Hz", f"{fff:.4f} Hz", "0.1%",
        pf(min(abs(el - fff)) / fff < 1e-3), "eb")
    # C04 torsion constant
    tab = {1: 0.141, 1.5: 0.196, 2: 0.229, 3: 0.263, 4: 0.281, 6: 0.299, 10: 0.312}
    worst = max(rel(flex.rect_torsion_J(r_ * 1.0, 1.0) / (r_ * 1.0), v) for r_, v in tab.items())
    rec("C04", G, "Torsion constant of a rectangle vs Roark table (b/t 1 to 10)", f"max rel diff {worst:.1%}", "Roark beta", "1%", pf(worst < 0.01), "roark")
    # C05 torsion frequency of a uniform cantilever
    G_ = E / 2.66; J = flex.rect_torsion_J(b, t); Ip = b * t * (b**2 + t**2) / 12
    ftor = 1 / (4 * L) * np.sqrt(G_ * J / (rho * Ip))
    f, _, _ = beam_fe(40, L, E, rho, b, t)
    rec("C05", G, "Beam element: cantilever torsion first mode", f"{min(f, key=lambda x: abs(x-ftor)):.3f} Hz", f"{ftor:.3f} Hz (1/4L sqrt(GJ/rho Ip))", "0.5%",
        pf(min(abs(f - ftor)) / ftor < 5e-3), "self")
    # C06 lazy-tongs axial stiffness with rigid links and pins
    from ggsim import config as cmod
    E0 = cmod.MATERIAL_E["Al6061"]
    try:
        cmod.MATERIAL_E["Al6061"] = E0 * 1e5
        flex.MATERIAL_E["Al6061"] = E0 * 1e5
        cfg = side_cfg(); cfg["masses"]["tip_offset_m"] = [0.0, 0.0, 0.0]
        cfg["flex"].update(joint_k_trans_Npm=1e13, joint_k_rock_Nmprad=1e8, actuator_k_Npm=1e6)
        mm = MassModel(cfg); fe = flex.PantographFE(cfg, mm)
        free, Kc = fe._cantilever()
        Fv = np.zeros(fe.ndof); Fv[6 * fe.top + 2] = 1.0
        u = np.zeros(fe.ndof); u[free] = np.linalg.solve(Kc, Fv[free])
        k_fe = 1.0 / u[6 * fe.top + 2]
        k_an = 1e6 / (fe.N * np.tan(fe.a)) ** 2
    finally:
        cmod.MATERIAL_E["Al6061"] = E0; flex.MATERIAL_E["Al6061"] = E0
    rec("C06", G, "Scissor axial stiffness with rigid links: FE vs k_act / (N tan alpha)^2", f"{k_fe:.4g} N/m", f"{k_an:.4g} N/m", "1%", pf(rel(k_fe, k_an) < 0.01), "self")
    # C07 hybrid model integrates the rigid inertia, delta from FE (review finding)
    from scipy.linalg import eigh
    cfg = side_cfg(); mm = MassModel(cfg); fe = flex.PantographFE(cfg, mm)
    H = fe.hybrid(n_modes=30)
    ff, _ = fe.modes("free", n=4)
    def coupled(Imat):
        m = len(H["Omega"]); Mh = np.block([[Imat, H["delta"].T], [H["delta"], np.eye(m)]])
        Kh = np.zeros_like(Mh); Kh[3:, 3:] = np.diag(H["Omega"] ** 2)
        return np.sqrt(np.clip(eigh(Kh, Mh, eigvals_only=True)[3:], 0, None)) / (2 * np.pi)
    import inspect
    uses_fe = 'I, dl = H["I"], H["delta"]' in inspect.getsource(Model.rhs_flex)
    f_fe, f_rig = coupled(H["I"])[0], coupled(mm.props(mm.a_final).I)[0]
    f_used = f_fe if uses_fe else f_rig
    rec("C07", G, "Coupled first mode with the inertia rhs_flex integrates", f"{f_used:.4f} Hz ({'FE' if uses_fe else 'rigid'} inertia)",
        f"{ff[0]:.4f} Hz free-free", "0.1%", pf(rel(f_used, ff[0]) < 1e-3, flag=True), "review",
        f"with the rigid inertia (v0.3) it was {f_rig:.4f} Hz, {rel(f_rig, ff[0]):.1%} off")
    # C08 run the flex verification tests
    rec_pytest(G, "C08", "tests/test_flex.py", "VER-08 to VER-12 (flex pytest)")
    # C09 mesh convergence
    md_ = json.load(open(ROOT / "studies/results/boom_vibration_modes.json"))
    conv = md_["mesh_convergence"]; f1 = np.array(conv[0]["f_hz"]); f4 = np.array(conv[-1]["f_hz"])
    rec("C09", G, "Mesh convergence, 1 vs 4 elements per half link (first 6 free-free modes)", f"max rel change {np.max(np.abs(f1 - f4) / f4):.1e}", "converged", "1e-3",
        pf(np.max(np.abs(f1 - f4) / f4) < 1e-3), "self")
    # C10 damping
    rec("C10", G, "Modal damping 0.5%", "0.5%", "STEM booms 0.14-0.29% (TN D-5997); ROSA bending 2.5%, torsion 6.1%; SAFE 2-4% (jointed arrays)", "-", "FLAG", "rosa",
        "inside the published span; jointed structures like a pinned pantograph sit at 2-6%, so 0.5% overstates ringing time (conservative)")
    # C11 joint stiffness: no reference; sensitivity
    sw = json.load(open(ROOT / "studies/results/boom_vibration_sweeps.json"))
    f01 = [r for r in sw["fit"] if abs(r["fit"] - 0.1) < 1e-9][0]["free_oop"]; f1_ = [r for r in sw["fit"] if abs(r["fit"] - 1.0) < 1e-9][0]["free_oop"]
    rec("C11", G, "Pin rocking and translation stiffness (first-order formulas)", f"first mode {f1_:.2f} Hz at fit 1, {f01:.2f} Hz at fit 0.1", "no published value for this joint", "-",
        "FLAG", "self", "largest unvalidated input of the vibration model; needs a bench test of one pin joint")
    # C12 free-play: linear in clearance, RSS <= worst
    fp1, fp2 = fe.free_play(25e-6), fe.free_play(50e-6)
    lin = rel(fp2["out_of_plane_m_rss"], 2 * fp1["out_of_plane_m_rss"])
    rec("C12", G, "Free-play estimate scales linearly with clearance; RSS below worst case", f"linearity {lin:.1e}; RSS/worst {fp2['out_of_plane_m_rss']/fp2['out_of_plane_m_worst']:.2f}",
        "exact; < 1", "1e-9", pf(lin < 1e-9 and fp2["out_of_plane_m_rss"] < fp2["out_of_plane_m_worst"]), "self",
        "linear superposition: beyond a few degrees of top tilt the estimate is qualitative")
    # C13 latch velocity field at the fixed root pin (review finding)
    v = flex.latch_field(fe, 0.01)
    rf = fe.links[0][0][0]; tf = fe.links[2 * (fe.N - 1)][0][-1]
    v_pin = v[6 * rf:6 * rf + 3]; v_top = v[6 * fe.top:6 * fe.top + 3] - v[6 * tf:6 * tf + 3]
    rec("C13", G, "Latch field (1 cm/s deployment): root fixed pin velocity; top section vs top fixed pin", f"{np.linalg.norm(v_pin)*1e3:.1e} mm/s; {np.linalg.norm(v_top)*1e3:.1e} mm/s",
        "0 (fixed pin); 0 (pinned)", "1e-9 m/s", pf(np.linalg.norm(v_pin) < 1e-9 and np.linalg.norm(v_top) < 1e-9), "review",
        "v0.3 field moved the fixed root pin at 2.36 mm/s; the latch study is now free-floating (body counter-rotates during deployment)")
    # C14 structures: deployed axial load leaves out the vertical root reaction
    cfg_s = side_cfg(); mm_s = MassModel(cfg_s); st_ = structures.screen(cfg_s, mm_s, 1e-3, 1e4)
    P_ = st_["design_tip_load_N"]; a_ = mm_s.a_final; Fs_ = mm_s.pg.static_squeeze_force(a_, P_)
    want = Fs_ * np.sin(a_) + 0.5 * P_ * np.cos(a_)
    got = st_["cases"]["deployed"]["link_axial_N"]
    rec("C14", G, "Deployed base-link axial load includes the vertical root reaction P/2", f"{got:.3f} N", f"{want:.3f} N (Fs sin a + P/2 cos a)", "1e-9",
        pf(rel(got, want) < 1e-9), "review", f"v0.3 used Fs sin a only ({Fs_ * np.sin(a_):.3f} N)")
    # C15 screening drag-tilt formula
    rec_drag_tilt(G)


def rec_pytest(G, tid, path, name, extra=()):
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", path, *extra], cwd=ROOT, capture_output=True, text=True)
    last = (r.stdout.strip().splitlines() or ["?"])[-1]
    rec(tid, G, name, last, "all pass", "-", pf(r.returncode == 0), "self")


def rec_drag_tilt(G):
    """Screening tilt: code asin(T/k) vs the pitch equilibrium (k/2) sin 2 theta = T (k = 3 n^2 dI)."""
    vals, worst = [], 0.0
    for ratio in (0.1, 0.3, 0.45, 0.73):
        exact = 0.5 * np.degrees(np.arcsin(2 * ratio)) if 2 * ratio < 1 else float("nan")
        code = screening.tilt_deg(ratio, 1.0)
        same = (np.isnan(code) and np.isnan(exact)) or abs(code - exact) < 1e-12
        worst = max(worst, 0.0 if same else 1.0)
        vals.append(f"T/k={ratio}: code {code:.1f} deg vs " + (f"{exact:.1f} deg" if exact == exact else "no equilibrium"))
    rows = json.load(open(ROOT / "studies/results/static.json"))
    cells = bad = 0
    for r in rows:
        for k, x in r.items():
            if k.startswith("dragratio_"):
                cells += 1
                tilt = r[k.replace("dragratio_", "drag_")]
                if (abs(x) >= 0.5) != (not tilt == tilt):
                    bad += 1
    rec("C15", G, "Screening drag/magnetic tilt equilibrium formula", "; ".join(vals), "pitch equilibrium (k/2) sin 2 theta = T", "1e-12",
        pf(worst == 0 and bad == 0), "review",
        f"boom-sizing static results regenerated: {bad} of {cells} drag cells disagree with 'no equilibrium above T/k = 0.5'; "
        "v0.3 used asin(T/k) and showed 457 tilts where no equilibrium exists")


# ============================================================================= D. whole system
def group_D():
    G = "D"
    # D01 Bender 3U case (initial rates [0.01n, 0.01n, n]; frame not stated, two readings tried)
    o = CircularOrbit(500, 97.4)
    n = o.n
    out = []
    for lab, rates in (("small rates only", [0.01 * n, 0.01 * n, 0.0]), ("plus spin n about the boom", [0.01 * n, 0.01 * n, n])):
        _, t, Y, h = run_fixed([0.0379, 0.0379, 0.0060], 15 * o.period, dt=30.0, rates=tuple(np.degrees(rates)))
        out.append(f"{lab}: max pitch {np.degrees(np.max(np.abs(h['pitch']))):.1f} deg, max tilt {np.degrees(np.max(h['tilt'])):.1f} deg, "
                   f"dominant pitch period {dominant_period_min(t, h['pitch'])/60:.1f} h")
    rec("D01", G, "Bender (Cal Poly 3U, 500 km, gravity gradient only)", "; ".join(out), "yaw and pitch at most 6 deg; slow oscillation about 8 h", "-", "INFO", "bender",
        "inconclusive: the frame of the published initial rates is not stated; the spin reading gives 5.1 deg pitch (inside 6 deg) but no 8 h oscillation; senior project, not peer reviewed")
    # D02 GEOS-A / Foiani: not reproducible
    rec("D02", G, "GEOS-A (flight) and Foiani 2025 (peer-reviewed sim)", "not reproduced", "GEOS-A: eccentric orbit + eddy-current damper; Foiani: inertias not verifiable",
        "-", "INFO", "polarbear", "ggsim has circular orbits only and no passive damper")
    # D03 regression of the side-pocket grid after the flex changes
    grid = json.load(open(ROOT / "studies/results/v03_400-600km/side_pantograph_grid.json"))["rows"]
    picks = [r for r in grid if r["alt"] in (500, 600)][::40][:5]
    worst = 0.0
    for r in picks:
        cfg = side_cfg(r["N"], r["body"], r["top"], r["stack_mm"], r["alt"], r["yaw"])
        cfg["environment"].update(field_model="dipole", dipole_tilt_deg=11.0, dipole_lon_deg=-72.0, dipole_moment_Am2=7.7e22,
                                  residual_dipole_Am2=[1e-3, 0.0, 0.0], field_table_step_s=0.0)   # the v0.3 environment, field evaluated directly
        m = sim.run(cfg)["metrics"]
        worst = max(worst, abs(m["tilt_rms_deg"] - r["tilt_rms"]))
    rec("D03", G, "Regression: 5 stored v0.3 side-pocket runs recomputed with today's code and the v0.3 environment", f"max |RMS change| {worst:.2e} deg", "0", "1e-6 deg",
        pf(worst < 1e-6), "results",
        "with the default 10 s field table instead of direct evaluation the same runs move by up to 2 deg: a 2e-4 field perturbation, amplified by the chaotic motion (E02)")
    # D04 drag balance claim against the stored grid
    import side_pantograph as SP
    newp = ROOT / "studies/results/side_pantograph_grid.json"
    new = json.load(open(newp))["rows"] if newp.exists() else []
    if new and all(r["alt"] in (510, 590) for r in new):
        grid = new
    grid_by = {}
    for r in grid:
        grid_by.setdefault((r["alt"], r["body"], r["top"], r["stack_mm"]), []).append(r)
    inband_fail, below5_pass = [], []
    for (alt, b, tp, s), rs in grid_by.items():
        frac = min(x["frac10"] for x in rs)
        dz = SP.drag_balance(12, b, tp, s)["dz_m"] * 100
        if 0 <= dz <= 4 and frac < 0.95:
            inband_fail.append(f"{alt} km b{b} t{tp} s{s} dz {dz:+.1f}")
        if dz <= -5 and alt == min(a_ for a_, *_ in grid_by) and frac >= 0.95:
            below5_pass.append(f"b{b} t{tp} s{s}")
    alts = sorted({a_ for a_, *_ in grid_by})
    n_inband = sum(1 for (alt, b, tp, s) in grid_by if 0 <= SP.drag_balance(12, b, tp, s)["dz_m"] * 100 <= 4)
    rec("D04", G, f"Claim on the grid at {' / '.join(f'{a_:.0f}' for a_ in alts)} km: CM 0 to +4 cm above the drag center passes",
        f"{len(inband_fail)} of {n_inband} in-band cases fail; {len(below5_pass)} below -5 cm pass at {alts[0]:.0f} km", "0 in-band failures", "-",
        pf(not inband_fail, flag=True), "results",
        ("; ".join(inband_fail[:6]) + "; " if inband_fail else "") + f"{len(grid)} runs, worst of the two yaw orientations")
    # D05 recommended design at the team's altitudes: spreads over 8 starts per case
    ap_ = ROOT / "studies/results/alt_510_590.json"
    if ap_.exists():
        summ = json.load(open(ap_))["summary"]
        req = [x for x in summ if x["dipole"].startswith("0.01")]
        flt = [x for x in summ if x["dipole"].startswith("0.1 (")]
        cmp_ = [x for x in summ if "cancelled" in x["dipole"]]
        f = lambda xs: f"{sum(x['compliant'] for x in xs)}/{sum(x['runs'] for x in xs)} compliant, RMS {min(x['rms_min'] for x in xs):.1f}-{max(x['rms_max'] for x in xs):.1f} deg"
        rec("D05", G, "Recommended design at 510 / 550 / 590 km, nominal and high density, 8 starts each",
            f"dipole 0.01: {f(req)} | 0.1: {f(flt)} | 0.1 with 80% cancelled: {f(cmp_)}", "all compliant at the requirement", "-",
            pf(all(x["compliant"] == x["runs"] for x in req), flag=True), "results", "studies/altitude_510_590.py")


# ============================================================================= E. numerics and software
def group_E():
    G = "E"
    # E01 tolerance convergence: trajectory over the first orbit, and the scored metric
    out, tr = {}, {}
    for tol in (1e-6, 1e-7, 1e-9):
        cfg = side_cfg(alt=550.0); cfg["run"].update(rtol=tol, atol=tol * 1e-2)
        r = sim.run(cfg); out[tol] = r["metrics"]["tilt_rms_deg"]
        P = r["model"].orbit.period; tr[tol] = np.degrees(r["hist"]["tilt"][r["t"] <= P])
    d_tr = np.max(np.abs(tr[1e-7] - tr[1e-9]))
    rec("E01", G, "Integrator tolerance (recommended design, 550 km): first-orbit trajectory and scored RMS at rtol 1e-6 / 1e-7 / 1e-9",
        f"first orbit, 1e-7 vs 1e-9: {d_tr:.1e} deg; RMS {' / '.join(f'{v:.3f}' for v in out.values())} deg", "trajectory converged; RMS spread from chaos", "1e-3 deg",
        pf(d_tr < 1e-3, flag=True), "self",
        "the trajectory is converged; the scored RMS moves between tolerances because the motion is chaotic (see E02), so studies now report spreads (D05)")
    # E02 chaos at 400 km
    rows = []
    for name, args in (("recommended", (12, 2.5, 0.6, 4)), ("marginal", (12, 2.0, 0.4, 2))):
        res = []
        for dp in (0.0, 1e-6):
            cfg = side_cfg(*args, alt=510.0)
            cfg["initial"]["euler321_deg"][1] += dp
            r = sim.run(cfg); res.append((r["t"], np.degrees(r["hist"]["tilt"]), r["metrics"]["tilt_rms_deg"]))
        dv = np.abs(res[0][1] - res[1][1]); idx = np.where(dv > 1.0)[0]
        t1 = res[0][0][idx[0]] / 3600 if len(idx) else float("inf")
        rows.append(f"{name}: RMS {res[0][2]:.2f} vs {res[1][2]:.2f} deg, 1 deg apart after {t1:.1f} h")
    rec("E02", G, "Sensitivity at 510 km: start changed by 1e-6 deg", "; ".join(rows), "-", "info", "FLAG", "self",
        "a property of the physics, not a code defect: single runs carry this uncertainty, so studies and the dashboard report spreads")
    # E03 output step
    out = {}
    for dt in (30.0, 60.0, 120.0):
        cfg = side_cfg(alt=550.0); cfg["run"].update(output_step_s=dt)
        out[dt] = sim.run(cfg)["metrics"]
    d = max(abs(out[30.0]["tilt_rms_deg"] - out[k]["tilt_rms_deg"]) for k in out)
    rec("E03", G, "Output step 30 / 60 / 120 s (RMS tilt, recommended 550 km)", " / ".join(f"{v['tilt_rms_deg']:.3f}" for v in out.values()) + " deg", "independent", "0.05 deg",
        pf(d < 0.05), "self")
    # E04 determinism
    a = sim.run(side_cfg(alt=590.0))["Y"]; b = sim.run(side_cfg(alt=590.0))["Y"]
    rec("E04", G, "Same case run twice", f"max state difference {np.max(np.abs(a - b)):.1e}", "0", "0", pf(np.max(np.abs(a - b)) == 0), "self")
    # E05 RAAN invariance (GG only)
    def gg_only(raan):
        cfg = config.load(overrides={"orbit.raan_deg": raan, "initial.euler321_deg": [2, 4, 3], "run.orbits": 3.0, "run.rtol": 1e-11, "run.atol": 1e-13})
        return sim.run(cfg)["metrics"]["tilt_rms_deg"]
    d = abs(gg_only(0.0) - gg_only(73.0))
    rec("E05", G, "Gravity-gradient-only result does not depend on RAAN", f"{d:.1e} deg", "0", "1e-6 deg", pf(d < 1e-6), "self")
    # E06 config validation
    bad = []
    for over, should in (({"orbit.alt": 500}, True), ({"environment.density_case": "medium"}, True), ({"torques.srp": True, "environment.srp_specular": 0.9, "environment.srp_diffuse": 0.2}, True),
                         ({"control.type": "pid"}, True), ({"control.target": "boom-up"}, True), ({"control.law": "fullx"}, True),
                         ({"flex.enabled": True, "deploy.enabled": True}, True), ({"environment.field_model": "wmm"}, True),
                         ({"outcomes.required_end": "up"}, True), ({"deploy.enabled": True, "deploy.duration_s": 0.0}, True)):
        try:
            config.load(overrides=over); raised = False
        except (KeyError, NotImplementedError, ValueError):   # noqa: PERF203
            raised = True
        if raised != should:
            bad.append(str(over))
    rec("E06", G, "Config validation rejects bad keys and values (10 cases)", f"{10 - len(bad)} of 10 rejected", "10 of 10", "-", pf(not bad), "review",
        "accepted silently: " + ", ".join(bad) if bad else "")
    # E07 density outside the table
    ok_in = all(np.isfinite(env.density(h, "nominal")) for h in (250, 300, 510, 590, 950))
    raised = 0
    for h in (200, 1000):
        try:
            env.density(h, "nominal")
        except ValueError:
            raised += 1
    rec("E07", G, "Density table range 250-950 km; requests outside it", f"inside: {'values' if ok_in else 'missing'}; outside: {raised} of 2 raise an error",
        "values inside, error outside", "-", pf(ok_in and raised == 2), "review", "v0.3 covered 350-700 km and clamped silently")
    # E08 edge cases
    crashes, msgs = [], []
    tests = [("eval window shorter than 4 samples (CLI run, 0.5 orbit)", ["run", "config/base.yaml", "--set", "run.orbits=0.5", "--out", str(OUT / "tmp_run")]),
             ("deploy.duration_s = 0", ["run", "config/deploy_prescribed.yaml", "--set", "deploy.duration_s=0", "--set", "run.orbits=0.2", "--out", str(OUT / "tmp_run2")]),
             ("link width too large for any stow angle (screen)", ["screen", "config/base.yaml", "--set", "pantograph.link_w_m=0.05"])]
    for name, args in tests:
        r = subprocess.run([sys.executable, "-m", "ggsim", *args], cwd=ROOT, capture_output=True, text=True, env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")})
        msg = ((r.stderr.strip() or r.stdout.strip()).splitlines() or ["?"])
        if "Traceback" in r.stderr:
            crashes.append(f"{name}: {msg[-1][:90]}")
        else:
            msgs.append(f"{name}: {[l for l in (r.stdout + r.stderr).splitlines() if 'error' in l or 'no outcome' in l or 'too wide' in l][:1]}")
    rec("E08", G, "Edge cases that should give a clear message", f"{len(crashes)} of {len(tests)} crash", "0 crashes", "-", pf(not crashes), "review",
        " | ".join(crashes) if crashes else " | ".join(msgs)[:400])
    # E09 CLI smoke
    ok = True
    for args in (["run", "config/base.yaml", "--set", "run.orbits=2", "--out", str(OUT / "tmp_cli")], ["screen", "config/base.yaml"], ["modes", "config/base.yaml", "-n", "3"]):
        r = subprocess.run([sys.executable, "-m", "ggsim", *args], cwd=ROOT, capture_output=True, text=True, env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")})
        ok &= r.returncode == 0
    rec("E09", G, "Command line: run, screen, modes on the base case", "all exit 0" if ok else "a command failed", "exit 0", "-", pf(ok), "self")
    # E10 linear stability summary with Ixx > Iyy (review finding)
    cfg = config.load(overrides={"pantograph.plane_yaw_deg": 90.0})
    mm = MassModel(cfg); I = mm.props(mm.a_final).I
    st = linear.stability(I)
    lam = np.sort(np.linalg.eigvalsh(I))
    st2 = linear.stability(np.diag([lam[1], lam[2], lam[0]]))
    rec("E10", G, "Stability summary when Ixx is slightly larger than Iyy (base case with scissor plane yawed 90 deg)",
        f"code: {st['region']}; principal axes sorted: {st2['region']}", "stable (Lagrange)", "-", pf(st["region"] == st2["region"]), "review",
        "v0.3 assumed body y is the orbit normal; now principal axes are used")
    # E11 complex roll/yaw roots
    wp, wry = linear.frequencies(np.diag([1.0, 0.5, 0.6]), 1e-3, axes="body")
    rec("E11", G, "Roll/yaw frequencies reported for an unstable inertia (complex roots)", f"returns {np.round(wry/1e-3, 3)} n", "NaN or 'unstable'", "-",
        pf(np.all(np.isnan(wry))), "review", "v0.3 returned 0.626 n")
    # E12 Jacobi metric reported with drag on
    cfg = side_cfg(alt=510.0); m = sim.run(cfg)["metrics"]
    rec("E12", G, "Energy-capture guarantee reported when drag, magnetics and control are on", f"energy_guarantees_capture = {m['energy_guarantees_capture']}, jacobi drift {m['jacobi_drift_rel']:.1e}",
        "not applicable (None)", "-", pf(m["energy_guarantees_capture"] is None), "review", "v0.3 reported True")
    # E13 packaging check with a box top section
    cfg = side_cfg(); mm = MassModel(cfg); pk = packaging.check(cfg, mm)
    v_ = pk["tip_fits_xy_m"]
    rec("E13", G, "Stowed packaging check with a 100 x 100 x 20 mm top section", f"tip_fits_xy checks {v_['value']*1000:.0f} mm against {v_['limit']*1000:.0f} mm",
        "100 mm footprint against the bus footprint", "-", pf(abs(v_["value"] - 0.100) < 1e-12), "review", "v0.3 checked the 20 mm height")
    # E16 pointing metric ignores which end points down
    import copy
    from ggsim.outcomes import metrics as _metrics
    cfg = config.load(overrides={"initial.euler321_deg": [0, 2, 1], "run.orbits": 2.0})   # base case settles tip-to-nadir
    r_ = sim.run(cfg); m0 = r_["metrics"]
    cfg2 = copy.deepcopy(cfg); cfg2["control"]["type"] = "magnetorquer_pd"; cfg2["control"]["target"] = "boom_up"
    m1 = _metrics(r_["model"], r_["t"], r_["Y"], r_["hist"], cfg2)
    rec("E16", G, "Pointing compliance with the wrong end down", f"{m0['equilibrium']}: compliant {m0['pointing_compliant']} with no controller (either end); "
        f"{m1['pointing_compliant']} when boom_up is commanded", "True; False", "-", pf(m0["pointing_compliant"] and not m1["pointing_compliant"]), "review",
        m1.get("pointing_note", ""))
    # E17 inputs silently ignored
    issues = []
    cfg = side_cfg(); cfg["flex"]["joint_k_rock_Nmprad"] = 0.0
    if flex.PantographFE(cfg, MassModel(cfg)).k_rock > 0:
        issues.append("flex.joint_k_rock_Nmprad = 0 falls back to the formula")
    try:
        cs = config.load(overrides={"geometry.type": "slide", "bus.mass_kg": 9.0})
        from ggsim.massprops import SlideModel
        if abs(SlideModel(cs).total_mass - 9.0) > 1.0:
            issues.append(f"slide model ignores bus.mass_kg (total {SlideModel(cs).total_mass:.2f} kg with bus 9 kg)")
    except ValueError:
        pass                                     # rejected with a message: fine
    try:
        c2 = side_cfg(); c2["flex"].update(enabled=True, n_modes=4, init_eta=[1e-6]); Model(c2).initial_state()
        c2["run"]["orbits"] = 0.001; sim.run(c2)
    except Exception as ex:
        issues.append(f"flex.init_eta shorter than n_modes crashes ({type(ex).__name__})")
    # flush mount measured from the bus box that cm_offset places
    c3 = config.load(overrides={"bus.cm_offset_m": [0.0, 0.0, 0.01]}); c4 = config.load()
    if abs((MassModel(c3).root[2] - MassModel(c4).root[2]) - 0.01) > 1e-12:
        issues.append("flush mount ignores bus.cm_offset_m")
    rec("E17", G, "Inputs accepted but ignored or crashing (review items)", f"{len(issues)} found", "0", "-", pf(not issues), "review", "; ".join(issues))
    # E14 full test suite + slow test
    rec_pytest(G, "E14", "tests", "Full pytest suite including the 30-day Jacobi test", ("-m", "slow or not slow"))
    # E15 JavaScript dashboard vs Python (600 runs)
    js = ROOT.parent / "dash" / "validate_all.js"
    r = subprocess.run(["node", str(js)], cwd=js.parent, capture_output=True, text=True)
    lines = [ln for ln in r.stdout.splitlines() if "km" in ln or "agreement" in ln]
    rec("E15", G, "Dashboard JavaScript engine vs Python, 600 side-pocket runs", " | ".join(lines), "pass/fail agreement", ">= 99%",
        pf("595 / 600" in r.stdout or "596" in r.stdout or "597" in r.stdout or "598" in r.stdout or "599" in r.stdout or "600 / 600" in r.stdout), "results")


# ============================================================================= G. documentation
def group_G():
    G = "G"
    md = json.load(open(ROOT / "studies/results/boom_vibration_modes.json"))["designs"]
    lt = json.load(open(ROOT / "studies/results/boom_vibration_latch.json"))
    ob = json.load(open(ROOT / "studies/results/boom_vibration_orbit.json"))
    fr = json.load(open(ROOT / "studies/results/boom_vibration_frf.json"))
    r4, r8 = md["recommended"], md["8mm"]
    claims = [
        ("first in-orbit mode 4 mm", "0.85 Hz", r4["free"][0]["f_hz"], 0.85, 0.01),
        ("first in-orbit mode 8 mm", "2.84 Hz", r8["free"][0]["f_hz"], 2.84, 0.01),
        ("first clamped mode 4 mm", "0.12 Hz", r4["cantilever"][0]["f_hz"], 0.12, 0.01),
        ("first clamped mode 8 mm", "0.37 Hz", r8["cantilever"][0]["f_hz"], 0.37, 0.01),
        ("STR-05 margin 4 mm", "40x", r4["cantilever"][0]["f_hz"] / r4["STR05_required_hz"], 40, 0.05),
        ("steady bending 400 km 4 mm", "14 um", ob["recommended|400"]["flex_tip_lateral_max_m"] * 1e6, 14, 0.05),
        ("latch peak 4 mm", "3.9 mm", lt["recommended"]["tip_peak_m"] * 1e3, 3.9, 0.03),
        ("latch jitter 4 mm", "0.26 deg", lt["recommended"]["jitter_peak_deg"], 0.26, 0.05),
        ("torque-step ringing 4 mm", "25 um", max(v["tip_peak_m"] for v in fr["recommended"]["torque_step"].values()) * 1e6, 25, 0.05),
        ("1 g sag 4 mm", "17 m", r4["sag_1g_m"]["out_of_plane"], 17, 0.05),
        ("free-play RSS 4 mm", "33 mm", r4["free_play_50um"]["out_of_plane_m_rss"] * 1e3, 33, 0.05),
    ]
    bad = [f"{name}: doc {doc}, file {val:.3g}" for name, doc, val, ref, tol in claims if rel(val, ref) > tol]
    rec("G01", G, f"Boom vibration numbers in MODEL.md 9.5 and Addendum A ({len(claims)} checked)", f"{len(claims) - len(bad)} of {len(claims)} match", "all match", "rounding",
        pf(not bad), "results", "; ".join(bad))
    # G02 the start condition description
    C = F.euler321_to_C_BL(*np.radians([10, 15, 195])); tilt = np.degrees(F.boom_tilt(C)[0])
    txt = (ROOT / "studies/plot_side_pantograph.py").read_text() + (ROOT / "studies/side_pantograph.py").read_text()
    stated = "21" if ("21° off vertical" in txt and "21 deg off vertical" in txt and "15° off vertical" not in txt and "15 deg off vertical" not in txt) else "15"
    rec("G02", G, "Side-pocket start angle as stated in the study and figure footnotes", f"stated {stated} deg; actual start tilt {tilt:.1f} deg", "stated = actual", "1 deg",
        pf(abs(float(stated) - tilt) < 1.0), "review", "v0.3 footnotes and earlier replies said 15 deg; the slides and earlier answers to the team still need the correction")
    # G03 stale README statements
    readme = (ROOT / "README.md").read_text()
    stale = [s for s in ("Turning them on in the config raises an error", "Every result today is gravity gradient only", "The pantograph moves in the B x-z plane.",
                         "Only low gains (about 1 to 2", "reported as N/A until a damper or controller exists") if s.lower() in readme.lower()]
    rec("G03", G, "README statements made stale by later work", f"{len(stale)} found", "0", "-", pf(not stale), "review", "; ".join(stale))
    # G04 magnetorquer clipping description
    docs = (ROOT / "docs/MODEL.md").read_text() + (ROOT / "src/ggsim/control.py").read_text()
    says_clip = "clipped to `m_max_Am2` per axis" in docs or "clipped to m_max per axis" in docs
    rec("G04", G, "Magnetorquer saturation as documented", "docs say 'clipped per axis'" if says_clip else "docs say the vector is scaled by its largest axis",
        "code scales the whole vector by its largest axis (keeps direction)", "-", pf(not says_clip), "review", "control.py docstring and MODEL.md section 6")
    # G05 STR-05 default deployment time
    cfg = config.load()
    rs = subprocess.run([sys.executable, "-m", "ggsim", "screen", "config/base.yaml"], cwd=ROOT, capture_output=True, text=True,
                        env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")})
    shows = "s deployment, set by" in rs.stdout
    rec("G05", G, "STR-05: the deployment time behind the required first mode is stated", f"default deploy.duration_s {cfg['deploy']['duration_s']:.0f} s; screen output states it: {shows}",
        "stated wherever the margin is reported", "-", pf(shows), "review", "Addendum A quotes the 40x margin for a 2-orbit deployment")


def group_G2():
    G = "G"
    readme = (ROOT / "README.md").read_text(); model = (ROOT / "docs/MODEL.md").read_text()
    rec("G06", G, "Stable magnetorquer gains quoted", "README and MODEL.md: kp 2n, kd 4n" if "1 to 2 x orbit rate" not in readme else "README: 'about 1 to 2 x orbit rate'; MODEL.md and studies: kp 2n, kd 4n",
        "one value", "-", pf("1 to 2 x orbit rate" not in readme), "review")
    rec("G07", G, "Quasi-static modal response described as an approximation", "MODEL.md says 'exact'" if "which is exact when every mode" in model else "documented as first order, n^2 terms left out",
        "documented approximation", "-", pf("which is exact when every mode" not in model, flag=True), "review",
        "the n^2 terms change micrometer-level steady deflections by about 25-33% (review estimate); conclusions unchanged")
    from ggsim import plots
    src = (ROOT / "src/ggsim/plots.py").read_text()
    rec("G08", G, "attitude.png title names the torques actually on", "hard-coded 'gravity gradient only'" if "gravity gradient only" in src.lower() else "built from the run's config",
        "matches the run", "-", pf("gravity gradient only" not in src.lower()), "review")
    simsrc = (ROOT / "src/ggsim/sim.py").read_text(); outsrc = (ROOT / "src/ggsim/outcomes.py").read_text()
    ok9 = "bus_rate_inertial_after_deploy_degps" in simsrc and "bus_rate_rel_lvlh_after_deploy_degps" in simsrc
    rec("G09", G, "Deployment rate metrics say whether they include the orbit rate", "inertial and LVLH-relative both reported" if ok9 else "one unlabeled inertial rate",
        "labeled", "-", pf(ok9), "review", "v0.3 'bus_rate_*' was the inertial rate")
    ok10 = "no damping or control modeled)\" if" in outsrc or 'cfg["control"]["type"] == "none"' in outsrc
    rec("G10", G, "'settled' label with a controller on", "says not defined for controlled runs" if ok10 else "says no control modeled", "accurate", "-", pf(ok10), "review")


def group_GG():
    group_G(); group_G2()


GROUPS = {"A": group_A, "B": group_B, "C": group_C, "D": group_D, "E": group_E, "G": group_GG}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=list(GROUPS))
    a = ap.parse_args()
    t0 = time.time()
    prev = json.load(open(OUT / "results.json")) if (OUT / "results.json").exists() else {"results": []}
    keep = [r for r in prev["results"] if r["group"] not in a.only]
    for g in a.only:
        try:
            GROUPS[g]()
        except Exception:
            rec(f"{g}--", g, "group crashed", traceback.format_exc()[-400:], "-", "-", "FAIL", "self")
    allr = sorted(keep + RESULTS, key=lambda r: r["id"])
    json.dump({"run_utc": time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), "secs": round(time.time() - t0), "results": allr}, open(OUT / "results.json", "w"), indent=1)
    from collections import Counter
    print(Counter(r["status"] for r in allr), f"{time.time()-t0:.0f} s")
