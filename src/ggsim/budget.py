"""Disturbance-torque budget (v0.5, after the worst_case_torques check in
Mechanical_Simulation_SatLab/gg_sim.py, extended with the steady tilt each torque would cause).

For the deployed shape it finds the largest torque each source can make, then the steady pitch tilt
that torque alone would hold against gravity gradient (linear.static_offset_deg). These are worst-case
bounds for sizing and comparison, not a simulation: real torques change direction around the orbit,
so the simulated RMS tilt is usually lower than the "all at once" sum, and the dynamic swing can add
to it. Run `ggsim run` for the real answer.

- aero: flow along each horizontal body direction (+/-x, +/-y, the boom vertical), configured density
  case and the case "high", co-rotating wind speed at the orbit.
- srp: Sun from 26 directions (cube faces, edges, corners), flat-plate reflectivities from config.
- residual dipole: |m_res| x the largest |B| sampled along one day of the orbit (field model from config).
- gravity gradient restoring torque at the pointing limit theta_req, for reference.
"""
from __future__ import annotations

import itertools

import numpy as np

from . import environment as env
from . import frames as F
from .linear import gg_pitch_stiffness, static_offset_deg
from .orbit import CircularOrbit
from .massprops import MassModel, SlideModel
from .torques import srp_box_forces


def _torque(forces, cm):
    T = np.zeros(3)
    for c, Fb in forces:
        T += F.cross3(np.asarray(c) - cm, Fb)
    return T


def budget(cfg: dict) -> dict:
    o, e = cfg["orbit"], cfg["environment"]
    mm = SlideModel(cfg) if cfg["geometry"]["type"] == "slide" else MassModel(cfg)
    a = mm.a_final
    P = mm.props(a)
    orb = CircularOrbit(o["alt_km"], o["inc_deg"], o["raan_deg"], o["u0_deg"])
    n = orb.n
    boxes = mm.drag_boxes(a)
    r0, v0 = orb.state(0.0)
    vw = np.linalg.norm(env.wind_I(r0, v0, e["corotation"]))
    out = {"alt_km": o["alt_km"], "theta_req_deg": cfg["outcomes"]["theta_req_deg"], "sources": {}}

    def aero_max(case):
        q = 0.5 * env.density(o["alt_km"], case) * vw * vw * e["cd"]
        best = 0.0
        for d in (np.array([1.0, 0, 0]), np.array([-1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, -1.0, 0])):
            fs = []
            for c, dm in boxes:
                area = abs(d[0]) * dm[1] * dm[2] + abs(d[1]) * dm[0] * dm[2] + abs(d[2]) * dm[0] * dm[1]
                fs.append((c, -q * area * d))
            best = max(best, float(np.linalg.norm(_torque(fs, P.cm))))
        return best

    out["sources"][f"aero ({e['density_case']} density)"] = aero_max(e["density_case"])
    if e["density_case"] != "high":
        out["sources"]["aero (high density)"] = aero_max("high")

    dirs = [np.array(v, float) / np.linalg.norm(v) for v in itertools.product((-1, 0, 1), repeat=3) if any(v)]
    srp = max(float(np.linalg.norm(_torque(srp_box_forces(boxes, s, env.P_SUN, e["srp_specular"], e["srp_diffuse"]), P.cm)))
              for s in dirs)
    out["sources"]["solar radiation pressure"] = srp

    fld = env.make_field(e, orb.r)
    ts = np.linspace(0.0, 86400.0, 1441)
    Bmax = max(float(np.linalg.norm(fld(orb.state(t)[0], t))) for t in ts)
    m_res = float(np.linalg.norm(e["residual_dipole_Am2"]))
    out["sources"]["residual dipole"] = m_res * Bmax
    out["B_max_T"] = Bmax
    out["residual_dipole_Am2"] = m_res

    k = gg_pitch_stiffness(P.I, n)
    th = np.radians(out["theta_req_deg"])
    out["gg_restoring_at_limit_Nm"] = float(k * np.sin(2 * th))
    out["tilt_deg"] = {s: static_offset_deg(P.I, n, T) for s, T in out["sources"].items()}
    worst = [T for s, T in out["sources"].items() if s != "aero (high density)" or e["density_case"] == "high"]
    out["sum_Nm"] = float(sum(worst))
    out["sum_tilt_deg"] = static_offset_deg(P.I, n, out["sum_Nm"])
    return out


def format_budget(b: dict) -> str:
    L = [f"disturbance budget at {b['alt_km']:.0f} km (worst-case magnitudes, deployed boom)",
         f"{'source':32s} {'torque (N m)':>13s} {'steady tilt (deg)':>18s}"]
    for s, T in b["sources"].items():
        L.append(f"{s:32s} {T:13.2e} {b['tilt_deg'][s]:18.2f}")
    L.append(f"{'all at once (nominal density)':32s} {b['sum_Nm']:13.2e} {b['sum_tilt_deg']:18.2f}")
    L.append(f"gravity-gradient restoring torque at the {b['theta_req_deg']:.0f} deg limit: {b['gg_restoring_at_limit_Nm']:.2e} N m")
    L.append(f"residual dipole {b['residual_dipole_Am2']:.3g} A m^2 against a peak field of {b['B_max_T'] * 1e6:.1f} uT")
    L.append("bounds for sizing only: the simulated tilt (ggsim run) is the answer")
    return "\n".join(L)
