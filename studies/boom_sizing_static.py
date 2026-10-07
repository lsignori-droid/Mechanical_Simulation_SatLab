"""Static (no time integration) side of the boom sizing study, on a fine grid:
drag and magnetic screening tilt with the full pantograph geometry, stowed stack height,
inertia ratio and the pre-deploy tumble limit for capture. Writes results/static.json."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ggsim import config, packaging, screening  # noqa: E402
from ggsim.linear import frequencies  # noqa: E402
from ggsim.massprops import MassModel  # noqa: E402
from ggsim.orbit import MU, RE  # noqa: E402

TIP_DENSITY = 8500.0
Cd = 2.2
B_FIELD = 3e-5


def tip_side(m):
    return (m / TIP_DENSITY) ** (1 / 3)


def drag_tilt(mm, alt_km, case, cd=Cd):
    """Screening pitch tilt from drag: fixed areas, boom on the local vertical, flow on a bus side face.
    Exposed parts: bus side, pantograph beyond the bus face (frontal width l sin(a)+w cos(a)), tip cube."""
    P = mm.props(mm.a_final)
    h = alt_km * 1e3
    n = np.sqrt(MU / (RE + h) ** 3)
    k = 3 * n * n * (P.I[0, 0] - P.I[2, 2])
    v, _, _ = screening.rel_wind(h, 51.6)
    q = 0.5 * screening.rho(h, case) * v * v
    c = mm.dims[2]
    a, b = mm.dims[0], mm.dims[2]
    face = c / 2
    tip_z = P.tip_pos[2]
    z0, z1 = face, tip_z - mm.tip_a / 2
    wf = mm.pg.l * np.sin(mm.a_final) + mm.pg.w * np.cos(mm.a_final)
    parts = [(a * b, 0.0), (wf * max(z1 - z0, 0), 0.5 * (z0 + z1)), (mm.tip_a**2, tip_z)]
    A = sum(p[0] for p in parts)
    zcp = sum(p[0] * p[1] for p in parts) / A
    T = q * cd * A * (zcp - P.cm[2])
    x = T / k          # sign: + tip pushed aft, - bus pushed aft (CP on the bus side of the CM)
    return float(np.degrees(np.arcsin(abs(x)))) if abs(x) < 1 else float("nan"), float(x)


def mag_tilt(mm, alt_km, dipole):
    P = mm.props(mm.a_final)
    n = np.sqrt(MU / (RE + alt_km * 1e3) ** 3)
    x = dipole * B_FIELD / (3 * n * n * (P.I[0, 0] - P.I[2, 2]))
    return float(np.degrees(np.arcsin(x))) if x < 1 else float("nan")


def main():
    Ns = list(range(3, 19))
    ms = [round(x, 3) for x in np.linspace(0.05, 1.0, 20)]
    out = []
    for N in Ns:
        for m in ms:
            cfg = config.load(overrides={"pantograph.stages": N, "masses.tip_kg": m, "masses.tip_size_m": tip_side(m)})
            mm = MassModel(cfg)
            Pf, Ps = mm.props(mm.a_final), mm.props(mm.a_stow)
            wp, _ = frequencies(Pf.I, np.sqrt(MU / (RE + 400e3) ** 3))
            ratio = Pf.I[1, 1] / Ps.I[1, 1]
            pk = packaging.check(cfg, mm)
            r = {"N": N, "m": m, "boom_m": mm.boom_length_beyond_face(mm.a_final), "total_kg": mm.total_mass,
                 "boom_system_kg": mm.pg.mass + m, "stack_h_m": pk["stowed_stack_height_m"]["value"],
                 "cg_z_m": pk["stowed_cg_z_m"]["value"], "inertia_ratio": ratio,
                 "predeploy_limit_degps": float(np.degrees(wp) * ratio)}
            for alt in (400, 450, 500, 550, 600):
                for case in ("low", "nominal", "high"):
                    r[f"drag_{alt}_{case}"], r[f"dragratio_{alt}_{case}"] = drag_tilt(mm, alt, case)
                r[f"mag_{alt}_1e-3"] = mag_tilt(mm, alt, 1e-3)
            out.append(r)
    p = Path(__file__).resolve().parent / "results" / "static.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(p, "w"), indent=0)
    for r in out:
        if r["m"] in (0.3,) or (r["N"] in (8, 12) and r["m"] in (0.15, 0.6)):
            pass
    sel = [r for r in out if abs(r["m"] - 0.3) < 0.03]
    for r in sel:
        print(r["N"], round(r["boom_m"], 2), round(r["stack_h_m"] * 100, 1), round(r["inertia_ratio"], 1),
              round(r["predeploy_limit_degps"], 2), r["m"],
              [round(r[f"drag_{a}_nominal"], 1) for a in (400, 500, 600)])


if __name__ == "__main__":
    main()
