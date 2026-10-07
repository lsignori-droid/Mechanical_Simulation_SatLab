"""P0 screening calculator (numpy + matplotlib only; no scipy).

Two mass models are reported side by side:
- "simple": the Rev B Section 5 placeholder (2.4 kg bus, 0.10 kg rod boom, 0.30 kg point tip), kept so
  the drag / magnetic table stays comparable across revisions. Rev C fixes its stowed inertia: the
  stowed pantograph and tip now sit at z = +8 cm and +10 cm, the same positions used for the CG.
- "full": the ggsim MassModel built from the actual pantograph geometry in the config.
Densities: NRLMSIS 2.1 (pymsis 0.13) band means, see RHO below.
"""
from __future__ import annotations

import numpy as np

from .linear import frequencies
from .massprops import MassModel
from .orbit import MU, RE, CircularOrbit
from . import packaging, structures

WE = 7.2921159e-5
G0 = 9.80665
ALT_KM = np.array([350, 400, 450, 500, 550, 600, 650, 700])
RHO = {
    "low":     np.array([2.300e-12, 7.322e-13, 2.506e-13, 9.278e-14, 3.812e-14, 1.794e-14, 9.843e-15, 6.196e-15]),
    "nominal": np.array([1.104e-11, 4.710e-12, 2.112e-12, 9.837e-13, 4.732e-13, 2.349e-13, 1.207e-13, 6.454e-14]),
    "high":    np.array([3.075e-11, 1.524e-11, 7.875e-12, 4.202e-12, 2.300e-12, 1.286e-12, 7.334e-13, 4.261e-13]),
}
SPACE_WEATHER = {"low": "F10.7 70, Ap 4", "nominal": "F10.7 150, Ap 15", "high": "F10.7 250, Ap 50"}


def rho(h_m, case):
    return float(np.exp(np.interp(h_m / 1e3, ALT_KM, np.log(RHO[case]))))


def rel_wind(h, inc_deg):
    v = np.sqrt(MU / (RE + h)); va = WE * (RE + h); i = np.radians(inc_deg)
    return float(np.hypot(v - va * np.cos(i), va * np.sin(i))), float(np.degrees(np.arctan2(va * np.sin(i), v - va * np.cos(i)))), float(v)


# ---------------- simple (Rev B placeholder) model ----------------
def simple_props(L, m_bus=2.4, m_boom=0.10, m_tip=0.30, a=0.10, c=0.227, stowed=False):
    """Return (zcm, Ix, Iz). Stowed: pantograph lumped at z=+0.08 m, tip at z=+0.10 m (Rev C fix)."""
    M = m_bus + m_boom + m_tip
    Ibx, Ibz = m_bus * (a * a + c * c) / 12, m_bus * 2 * a * a / 12
    if stowed:
        zs = [(m_boom, 0.08), (m_tip, 0.10)]
        zcm = sum(m * z for m, z in zs) / M
        Ix = Ibx + m_bus * zcm**2 + sum(m * (z - zcm) ** 2 for m, z in zs)
        return zcm, Ix, Ibz
    zr = c / 2
    zb, zt = zr + L / 2, zr + L
    zcm = (m_boom * zb + m_tip * zt) / M
    Ix = Ibx + m_bus * zcm**2 + m_boom * L * L / 12 + m_boom * (zb - zcm) ** 2 + m_tip * (zt - zcm) ** 2
    return zcm, Ix, Ibz


def simple_aero_torque(L, h, zcm, case, inc_deg=51.6, Cd=2.2, a=0.10, c=0.227, w_boom=0.02, tip_side=0.04):
    v, _, _ = rel_wind(h, inc_deg)
    q = 0.5 * rho(h, case) * v * v
    parts = [(a * c, 0.0), (w_boom * L, c / 2 + L / 2), (tip_side**2, c / 2 + L)]
    A = sum(p[0] for p in parts)
    zcp = sum(p[0] * p[1] for p in parts) / A
    return q * Cd * A * (zcp - zcm)


def tilt_deg(T, k):
    x = T / k
    return float("nan") if x >= 1 else float(np.degrees(np.arcsin(x)))


def drag_table(inc_deg=51.6):
    rows = []
    for L in (0.5, 1.0, 1.5, 2.0):
        zcm, Ix, Iz = simple_props(L)
        for h in (400e3, 500e3, 600e3):
            n = np.sqrt(MU / (RE + h) ** 3)
            k = 3 * n * n * (Ix - Iz)
            r = {"L_m": L, "alt_km": h / 1e3, "Ix": Ix, "k_pitch": k}
            for case in RHO:
                r[f"tilt_{case}_deg"] = tilt_deg(simple_aero_torque(L, h, zcm, case, inc_deg), k)
            for cd in (2.0, 2.6):
                r[f"tilt_nominal_cd{cd}_deg"] = tilt_deg(simple_aero_torque(L, h, zcm, "nominal", inc_deg, cd), k)
            for mdip in (1e-3, 1e-2):
                r[f"mag_tilt_{mdip:g}_deg"] = tilt_deg(mdip * 3e-5, k)
            rows.append(r)
    return rows


def capture_simple(alt_km=400.0):
    n = np.sqrt(MU / (RE + alt_km * 1e3) ** 3)
    _, Ix0, _ = simple_props(0, stowed=True)
    _, Ix1, Iz1 = simple_props(1.0)
    sep = np.degrees(np.sqrt(3 * (Ix1 - Iz1) / Ix1) * n)
    return {"Ix_stowed": Ix0, "Ix_deployed": Ix1, "ratio": Ix1 / Ix0, "sep_rate_degps": sep,
            "max_predeploy_rate_degps": sep * Ix1 / Ix0}


# ---------------- full-geometry checks ----------------
def report(cfg):
    mm = MassModel(cfg)
    orb = CircularOrbit(cfg["orbit"]["alt_km"], cfg["orbit"]["inc_deg"])
    Pf, Ps = mm.props(mm.a_final), mm.props(mm.a_stow)
    wp, _ = frequencies(Pf.I, orb.n)
    sep = np.degrees(wp)                      # pitch libration-capture rate, n*sqrt(3 sigma2)
    ratio = Pf.I[1, 1] / Ps.I[1, 1]
    pg = mm.pg
    rep = {
        "simple_model": {"capture_400km": capture_simple(400.0), "drag_table": drag_table(cfg["orbit"]["inc_deg"]),
                         "stowed_cg_z_cm": 100 * (0.10 * 0.08 + 0.30 * 0.10) / 2.8},
        "full_model": {
            "total_mass_kg": mm.total_mass, "pantograph_mass_kg": pg.mass, "stages": pg.N,
            "boom_beyond_face_m": mm.boom_length_beyond_face(mm.a_final),
            "Iyy_stowed": float(Ps.I[1, 1]), "Iyy_deployed": float(Pf.I[1, 1]), "inertia_ratio_pitch": float(ratio),
            "pitch_capture_rate_degps": float(sep), "max_predeploy_pitch_rate_degps": float(sep * ratio),
            "cm_shift_on_deploy_m": float(Pf.cm[2] - Ps.cm[2]),
        },
        "pantograph_force_ratio": {f"alpha_{a}": float(pg.N * np.tan(np.radians(a))) for a in (75, 80, 85)}
        | {"alpha_stow_config": float(pg.N * np.tan(mm.a_stow))},
        "packaging": packaging.check(cfg, mm),
        "structures": structures.screen(cfg, mm, wp / (2 * np.pi), cfg["deploy"]["duration_s"]),
        "wind_400km": dict(zip(("v_rel", "cross_flow_deg", "v_orbit"), rel_wind(400e3, cfg["orbit"]["inc_deg"]))),
    }
    return rep


def format_report(rep):
    L = []
    s = rep["simple_model"]["capture_400km"]
    L.append("== Simple model (Rev B placeholder masses) ==")
    L.append(f"stowed Ix {s['Ix_stowed']:.4f}, deployed Ix {s['Ix_deployed']:.3f} kg m^2, ratio {s['ratio']:.1f}x; "
             f"capture rate {s['sep_rate_degps']:.3f} deg/s; pre-deploy limit ~{s['max_predeploy_rate_degps']:.2f} deg/s")
    L.append("drag tilt deg (low / nominal / high), 'nan' = drag exceeds GG:")
    for r in rep["simple_model"]["drag_table"]:
        L.append(f"  L={r['L_m']:.1f} m  {r['alt_km']:.0f} km: {r['tilt_low_deg']:.1f} / {r['tilt_nominal_deg']:.1f} / "
                 f"{r['tilt_high_deg']:.1f}   mag 1e-3/1e-2: {r['mag_tilt_0.001_deg']:.1f} / {r['mag_tilt_0.01_deg']:.1f}")
    f = rep["full_model"]
    L.append("== Full geometry model (config) ==")
    L.append(f"mass {f['total_mass_kg']:.3f} kg (pantograph {f['pantograph_mass_kg']*1e3:.0f} g, {f['stages']} stages); "
             f"boom beyond face {f['boom_beyond_face_m']:.3f} m; Iyy ratio {f['inertia_ratio_pitch']:.1f}x; "
             f"pre-deploy pitch-rate limit ~{f['max_predeploy_pitch_rate_degps']:.2f} deg/s")
    L.append("== Packaging (GEN-02, GEN-06) ==")
    for k, v in rep["packaging"].items():
        if k.startswith("_") or k == "all_pass":
            continue
        L.append(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}: {v['value']:.4g} (limit {v['limit']:.4g})")
    i = rep["packaging"]["_info"]
    L.append(f"  stow angle {i['alpha_stow_deg']:.2f} deg; interference limit {i['alpha_stow_max_deg']:.2f} deg; "
             f"stowed length {i['pantograph_stowed_length_m']*100:.1f} cm (min {i['min_stowed_length_at_alpha_max_m']*100:.1f} cm)")
    st = rep["structures"]
    L.append(f"== Structures (STR), load case: {st['load_case']}, P = {st['design_tip_load_N']:.2f} N ==")
    for k, v in st["checks"].items():
        L.append(f"  {'PASS' if v['pass'] else 'FAIL'}  {k}: {v['value']:.4g} (limit {v['limit']:.4g})")
    L.append(f"  stowed squeeze force {st['cases']['stowed']['squeeze_force_N']:.1f} N; "
             f"largest equivalent tip load the linkage tolerates: {st['max_equivalent_tip_load_N']:.2f} N")
    f1 = st["checks"]["STR-05_first_mode_Hz"]["value"] if "STR-05_first_mode_Hz" in st.get("checks", {}) else st.get("STR-05_first_mode_Hz")
    f1s = f"{f1:.3f} Hz" if isinstance(f1, float) else str(f1)
    L.append(f"  STR-05 first mode: {f1s} {st.get('STR-05_first_mode_source', '')} (needs >= {st['STR-05_required_first_mode_Hz']:.3f} Hz"
             + (f", i.e. EI_eq >= {st['STR-05_min_EI_eq_Nm2']:.3f} N m^2)" if 'STR-05_min_EI_eq_Nm2' in st else ")"))
    sag = st["STR-06_ground_sag_horizontal_m"]
    sags = ", ".join(f"{k.replace('_', ' ')} {v:.3g} m" for k, v in sag.items()) if isinstance(sag, dict) else str(sag)
    L.append(f"  STR-06 1 g sag, boom held horizontal (linear): {sags}; STR-07 launch lock {st['STR-07_launch_lock_force_N']:.1f} N")
    return "\n".join(L)
