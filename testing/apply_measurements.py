"""Turn testing/measured/*.json into inputs for both simulations.

  python testing/apply_measurements.py [--approved]
--approved: the friction data come from an approved test procedure (ECSS 4.7.5.3.1c), so the motorization check
may use the measured factor (1.5 instead of 3). Writes testing/measured/deploy_lab_params.json (load it in the
Deployment Lab Design view) and config/measured.yaml (ggsim overrides).
"""
import argparse, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def load(name):
    p = HERE / "measured" / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--approved", action="store_true")
    a = ap.parse_args(argv)
    lab, gg, used = {}, {}, []
    fr = load("friction")
    if fr:
        mu, rs = fr["mu_sliding_mean"], fr.get("static_over_sliding", 1.15)
        lab.update(mu_pin=mu, mu_slot=mu, mu_pin_s=mu * rs, mu_slot_s=mu * rs, mu_lo=fr["mu_sliding_p05"], mu_hi=max(fr["mu_sliding_p95"], fr.get("mu_static_p95", 0) / rs))
        if a.approved:
            lab["fric_measured"] = True
        used.append("friction")
    vv = load("vv20_deployment")
    if vv:      # friction back-fitted from whole deployments overrides the joint rig (it includes everything)
        s = vv["summary"]
        lab.update(mu_pin=s["mu_effective_mean"], mu_slot=s["mu_effective_mean"], mu_lo=s["mu_effective_range"][0], mu_hi=s["mu_effective_range"][1])
        used.append("vv20_deployment (effective friction)")
    sp = load("spring")
    if sp:
        lab["spring_curve"] = [[e / 1e3, f / 1e3] for e, f in sp["curve_in_mm_mN"]]
        lab["spring_retract"] = 1.0
        lab["spring_F"] = sp["plateau_in_mN"] / 1e3
        if sp.get("tolerance_frac"):
            lab["spring_tol"] = max(sp["tolerance_frac"], 0.02)
        used.append("spring")
    pla = load("pla")
    if pla:
        lab["link_mat"] = "Custom"; lab["link_rho"] = 1240
        if "uts_allow_MPa" in pla:
            lab["link_sy"] = lab["link_su"] = pla["uts_allow_MPa"] * 1e6
        if "E_mean_GPa" in pla:
            lab.update(link_E=pla["E_mean_GPa"] * 1e9, link_E_lo=pla["E_lo_GPa"] * 1e9, link_E_hi=pla["E_hi_GPa"] * 1e9)
        if "bearing_over_uts" in pla:
            lab["bearing_k"] = pla["bearing_over_uts"]
        used.append("pla")
    la = load("latch")
    if la:
        lab["stop_k"] = la["k_pinB_N_m"]
        if la.get("restitution") is not None:
            lab["stop_e"] = la["restitution"]
        used.append("latch")
    dp = load("dipole")
    if dp:
        gg.setdefault("environment", {})["residual_dipole_Am2"] = dp["dipole_Am2"]
        gg["environment"]["residual_dipole_dist"] = None
        used.append("dipole")
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "deploy_lab_params.json").write_text(json.dumps(lab, indent=1))
    lines = ["# Measured inputs (written by testing/apply_measurements.py). Merge into a case config or use --set."]
    for sec, d in gg.items():
        lines.append(f"{sec}:")
        for k, v in d.items():
            lines.append(f"  {k}: {json.dumps(v)}")
    (ROOT / "config" / "measured.yaml").write_text("\n".join(lines) + "\n")
    warn = [n for n in ("friction", "spring", "pla", "dipole", "latch") if (load(n) or {}).get("warning")]
    print("used:", ", ".join(used) or "nothing (run the fit scripts first)")
    if warn:
        print("WARNING: still template example data in:", ", ".join(warn))
    print("wrote", HERE / "measured" / "deploy_lab_params.json", "and", ROOT / "config" / "measured.yaml")


if __name__ == "__main__":
    main()
