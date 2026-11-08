"""Latch stop stiffness and restitution from an accelerometer pulse (test 6).

  python testing/fit_latch.py --csv pulse.csv --v_in 0.031 [--v_out 0.004]
Effective mass and lever come from the Deployment Lab engine at the latched angle (needs Node.js).
"""
import argparse, csv, json, subprocess
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parent / "deploy_lab" / "src" / "engine.js"


def lab_numbers():
    js = f"""const D=require({json.dumps(str(ENGINE))}); const p=D.params({{env:'ground_horizontal'}});
const S=D.makeModel(p); const a=p.alpha_final_deg*Math.PI/180; const g=D.genMass(S.bodies,a,p,S);
console.log(JSON.stringify({{M:g.M, N:p.N, l:p.pitch, a:a, k_model:p.stop_k}}));"""
    return json.loads(subprocess.run(["node", "-e", js], capture_output=True, text=True, check=True).stdout)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--csv", default=str(HERE / "templates" / "latch_accel.csv"))
    ap.add_argument("--v_in", type=float, required=False, default=0.031, help="top-section speed before the latch, m/s")
    ap.add_argument("--v_out", type=float, default=None, help="rebound speed after the latch, m/s")
    a = ap.parse_args(argv)
    rows = list(csv.DictReader(open(a.csv)))
    t = np.array([float(r["time_ms"]) for r in rows]) / 1e3
    acc = np.abs(np.array([float(r["accel_m_s2"]) for r in rows]))
    thr = 0.1 * acc.max()
    on = np.where(acc > thr)[0]
    tau = (t[on[-1]] - t[on[0]]) * (1 / 0.8)      # 10%-to-10% width of a half sine is about 0.8 of its duration
    L = lab_numbers()
    m_top = L["M"] / (L["N"] * L["l"] * np.sin(L["a"])) ** 2          # effective mass along the boom
    k_top = m_top * (np.pi / tau) ** 2
    lever = L["N"] * np.tan(L["a"])
    k_B = k_top * lever**2
    dv = np.trapezoid(acc, t) if hasattr(np, "trapezoid") else np.trapz(acc, t)
    e = (a.v_out / a.v_in) if a.v_out is not None else dv / a.v_in - 1.0
    e_note = None
    if not (0.0 <= e <= 1.0):
        e_note = f"restitution {e:.2f} is outside 0-1: check v_in and the accelerometer axis/scale; not used"
        e = None
    out = {"pulse_ms": tau * 1e3, "peak_m_s2": float(acc.max()), "m_eff_top_kg": m_top, "k_top_N_m": k_top,
           "k_pinB_N_m": k_B, "k_model_pinB_N_m": L["k_model"], "restitution": e, "source_csv": str(a.csv)}
    if e_note:
        out["restitution_note"] = e_note
    if any("example" in (r.get("note") or "") for r in rows):
        out["warning"] = "template example pulse: replace with a recorded one"
    print(json.dumps(out, indent=1))
    (HERE / "measured").mkdir(exist_ok=True)
    (HERE / "measured" / "latch.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
