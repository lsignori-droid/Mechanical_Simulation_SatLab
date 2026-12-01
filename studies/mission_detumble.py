"""Release to capture: tip-off tumble, B-dot detumble with the boom stowed, rate-triggered deployment, PD capture
(ggsim.mission), prototype configuration. Magnetorquers on all three axes.

(A) Nominal: 10 deg/s tip-off about a random axis; full time history, replay data for the 3D page.
(B) Monte Carlo: tip-off rate uniform 1-10 deg/s, random axis and attitude, 16 runs.
(C) Dipole per axis 0.05 / 0.1 / 0.2 / 0.4 A m^2, and B-dot gain 0.5-8 x the Avanzini-Giulietti value: time to
    detumble from 10 deg/s.
(D) Deploy while still tumbling (60 s after release, 10 deg/s), PD from then on.
(E) Nominal again without boom-axis damping (control.kd_boom_axis_mult None, the v0.6.2 default): the PD
    spins the craft about the boom during capture and the spin never dies out. The prototype config now uses 0.1.
Writes studies/results/mission_detumble.json, studies/results/mission_replay.json, studies/figures/mission_fig*.png.
Usage: python studies/mission_detumble.py [--quick]
"""
import json, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ggsim import config
from ggsim import frames as F
from ggsim.mission import Mission, summary

HERE = Path(__file__).resolve().parent
CFG = HERE.parent / "config" / "prototype_assembly1.yaml"
QUICK = "--quick" in sys.argv


def go(args):
    name, over = args
    cfg = config.load(CFG)
    over = dict(over)
    if "kd_boom_axis_mult" in over:
        cfg["control"]["kd_boom_axis_mult"] = over.pop("kd_boom_axis_mult")
    if QUICK:
        over = dict(over, t_max_orbits=min(over.get("t_max_orbits", 10.0), 3.0))
    M = Mission(cfg, over)
    r = M.run(with_power=name in ("nominal", "tumbling_deploy", "undamped"))
    out = {"name": name, "over": over, **summary(r)}
    out["over"] = dict(over, kd_boom_axis_mult=cfg["control"].get("kd_boom_axis_mult"))
    wz = np.degrees(np.abs(np.array(r["w"])[:, 2]))
    post = wz[r["t"] > r["t_deployed_s"]] if r["t_deployed_s"] is not None else wz[:0]
    out["max_boom_axis_rate_after_deploy_degps"] = float(post.max()) if post.size else None
    if name in ("nominal", "tumbling_deploy", "undamped"):
        out["replay"] = replay(M, r)
        out["trace"] = {"t_orb": (r["t"] / r["period_s"]).tolist()[::5], "rate": r["rate"].tolist()[::5],
                        "tilt": r["tilt"].tolist()[::5], "power": r["power"].tolist()[::5],
                        "m": np.linalg.norm(r["m"], axis=1).tolist()[::5], "phase": r["phase"].tolist()[::5]}
    return out


def replay(M, r):
    """Frames for the 3D page: attitude relative to LVLH, Sun / field / dipole in body axes. Every 2 s record
    while the body turns faster than 1 deg/s or the boom moves, every 10 s otherwise."""
    fr = []
    ph = {"detumble": 0, "deploy": 1, "capture": 2}
    keep = [i for i in range(len(r["t"])) if r["rate"][i] > 1.0 or r["phase"][i] == "deploy" or i % 5 == 0]
    for i in keep:
        t = r["t"][i]
        rI, vI = M.model.orbit.state(t)
        C_LB = F.lvlh_dcm(rI, vI).T @ F.q_to_dcm(r["q"][i])
        q = F.dcm_to_q(C_LB)
        B = r["B_B"][i]
        fr.append([round(float(t), 1), *[round(float(x), 5) for x in q], round(float(np.degrees(r["alpha"][i])), 3), ph[r["phase"][i]],
                   round(float(r["rate"][i]), 4), round(float(r["tilt"][i]), 2), round(float(r["power"][i]), 4) if len(r["power"]) else 0,
                   int(r["dark"][i]), *[round(float(x), 4) for x in r["s_B"][i]], *[round(float(x), 4) for x in B / np.linalg.norm(B)],
                   round(float(np.linalg.norm(B) * 1e6), 2), *[round(float(x), 4) for x in r["m"][i]],
                   *[round(float(np.degrees(x)), 4) for x in r["w"][i]]])
    g = M.cfg
    return {"cols": ["t", "qw", "qx", "qy", "qz", "alpha_deg", "phase", "rate_degps", "tilt_deg", "power_W", "dark",
                     "sx", "sy", "sz", "bx", "by", "bz", "B_uT", "mx", "my", "mz", "wx_degps", "wy_degps", "wz_degps"],
            "frames": fr, "period_s": r["period_s"], "t_deploy_s": r["t_deploy_s"], "t_deployed_s": r["t_deployed_s"],
            "t_capture_s": r["t_capture_s"], "m_max": M.c["m_max_Am2"],
            "geom": {"N": g["pantograph"]["stages"], "l": g["pantograph"]["link_len_m"], "w": g["pantograph"]["link_w_m"],
                     "t": g["pantograph"]["link_t_m"], "L": (g.get("solar") or {}).get("link_overall_m") or 0.09,
                     "gap": (g.get("solar") or {}).get("layer_gap_m", 0.007), "root": M.model.mm.root.tolist(),
                     "R": M.model.mm.R.tolist(), "bus": g["bus"]["dims_m"], "tip": g["masses"]["tip_dims_m"],
                     "tip_offset": g["masses"]["tip_offset_m"]},
            "settings": {k: v for k, v in M.c.items() if not isinstance(v, (list, dict)) or v is None}}


def jobs():
    J = [("nominal", {"tipoff_rate_degps": 10.0, "seed": 0, "record_s": 2.0})]
    rng = np.random.default_rng(42)
    for k in range(4 if QUICK else 16):
        J.append((f"mc{k}", {"tipoff_rate_degps": float(rng.uniform(1, 10)), "seed": 100 + k, "random_attitude": True}))
    for mm in (0.05, 0.1, 0.2, 0.4):
        J.append((f"dipole{mm}", {"tipoff_rate_degps": 10.0, "seed": 0, "m_max_Am2": mm, "stop_after": "deploy", "t_max_orbits": 12.0}))
    for g in (0.5, 2.0, 4.0, 8.0):
        J.append((f"gain{g}", {"tipoff_rate_degps": 10.0, "seed": 0, "bdot_gain_mult": g, "stop_after": "deploy", "t_max_orbits": 12.0}))
    J.append(("undamped", {"tipoff_rate_degps": 10.0, "seed": 0, "record_s": 2.0, "kd_boom_axis_mult": None}))
    J.append(("tumbling_deploy", {"tipoff_rate_degps": 10.0, "seed": 0, "deploy_at_s": 60.0, "record_s": 2.0}))
    return J


def figures(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = {"detumble": "#e0663a", "deploy": "#7a52c7", "capture": "#2a6fdb"}
    for name, fn in (("nominal", "mission_fig1_nominal.png"), ("tumbling_deploy", "mission_fig2_deploy_while_tumbling.png"),
                     ("undamped", "mission_fig4_boom_axis_damping.png")):
        r = next(x for x in res if x["name"] == name)["trace"]
        t = np.array(r["t_orb"]); ph = np.array(r["phase"])
        fig, ax = plt.subplots(4, 1, figsize=(7.4, 7.6), sharex=True)
        for key, a, lab in (("rate", ax[0], "body rate (°/s)"), ("tilt", ax[1], "boom from zenith (°)"),
                            ("m", ax[2], "dipole |m| (A m²)"), ("power", ax[3], "boom solar (W)")):
            v = np.array(r[key])
            for p, c in cols.items():
                a.plot(np.where(ph == p, t, np.nan), v, color=c, lw=0.9, label=p)
            a.set_ylabel(lab, fontsize=8); a.grid(alpha=0.3)
        ax[0].set_yscale("log"); ax[0].legend(fontsize=8, frameon=False, ncol=3)
        ax[1].axhline(10, color="k", lw=0.6, ls="--")
        ax[3].set_xlabel("orbits since release")
        ax[0].set_title({"nominal": "Release, detumble, deployment, capture", "tumbling_deploy": "Deploying 60 s after release, still tumbling",
                         "undamped": "As nominal, without damping about the boom (old controller)"}[name], fontsize=10)
        fig.tight_layout(); fig.savefig(HERE / "figures" / fn, dpi=180); plt.close(fig)
    mc = [x for x in res if x["name"].startswith("mc")]
    fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
    rates = [x["over"]["tipoff_rate_degps"] for x in mc]
    ax[0].scatter(rates, [x["detumble_min"] or np.nan for x in mc], color="#e0663a")
    ax[0].set_xlabel("tip-off rate (°/s)"); ax[0].set_ylabel("detumble to deploy trigger (min)"); ax[0].grid(alpha=0.3)
    dp = [x for x in res if x["name"].startswith("dipole")]
    ax[1].plot([x["over"]["m_max_Am2"] for x in dp], [x["detumble_min"] or np.nan for x in dp], "o-", color="#2a6fdb", label="vs dipole (gain 1)")
    gn = sorted([x for x in res if x["name"].startswith("gain")] + [next(x for x in res if x["name"] == "dipole0.2")], key=lambda x: x["over"].get("bdot_gain_mult", 1.0))
    a2 = ax[1].twiny()
    a2.plot([x["over"].get("bdot_gain_mult", 1.0) for x in gn], [x["detumble_min"] or np.nan for x in gn], "s--", color="#2e9e6a", label="vs gain (0.2 A m²)")
    a2.set_xscale("log", base=2); a2.set_xlabel("B-dot gain multiple", fontsize=8, color="#2e9e6a")
    ax[1].set_xlabel("dipole per axis (A m²)", color="#2a6fdb"); ax[1].set_ylabel("detumble from 10 °/s (min)"); ax[1].grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(HERE / "figures" / "mission_fig3_detumble_time.png", dpi=180); plt.close(fig)


if __name__ == "__main__":
    with Pool(2) as p:
        res = p.map(go, jobs(), chunksize=1)
    rep = {x["name"]: x.pop("replay") for x in res if "replay" in x}
    json.dump(rep, open(HERE / "results" / "mission_replay.json", "w"), separators=(",", ":"))
    figures(res)
    for x in res:
        x.pop("trace", None)
    json.dump(res, open(HERE / "results" / "mission_detumble.json", "w"), indent=1)
    for x in res:
        print(x["name"], {k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items() if k not in ("name", "over")})
