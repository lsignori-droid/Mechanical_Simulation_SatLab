"""Solar power from cell shards on the boom links (ggsim.solar), prototype configuration.

(1) Cell area and power at normal Sun for the three cell presets.
(2) Orbit-average power vs Sun angle beta (0-80 deg) and yaw of the link faces (0, 30, 60, 90 deg from the flight
    direction), ideal attitude (boom to zenith), with shading by the body and top section, and Earth albedo.
(3) The same at the attitude ggsim simulates (prototype config: magnetorquer PD, boom up, target yaw 0), for
    beta 0, 30, 60 and 75 deg: the Sun is placed at beta from the run's orbit plane so the result does not
    depend on the launch date. Averages from orbit 3 on (after capture).
Writes studies/results/solar_boom.json and studies/figures/solar_fig1..3.png.
Usage: python studies/solar_boom.py [--quick]
"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from ggsim import config, sim
from ggsim.solar import BoomSolar, CELLS

HERE = Path(__file__).resolve().parent
CFG = HERE.parent / "config" / "prototype_assembly1.yaml"


def sun_at_beta(model, beta_deg):
    r0, v0 = model.orbit.state(0.0)
    h = np.cross(r0, v0); h /= np.linalg.norm(h); e1 = r0 / np.linalg.norm(r0)
    b = np.radians(beta_deg)
    s = np.cos(b) * e1 + np.sin(b) * h
    return lambda t, r, v: s


def main(quick=False):
    cfg = config.load(CFG)
    if quick:
        cfg["run"]["orbits"] = 4.0
    alt = cfg["orbit"]["alt_km"] * 1e3
    out = {"config": str(CFG.name), "solar": cfg["solar"]}
    from ggsim.massprops import MassModel
    mm = MassModel(cfg)
    # (1) cells
    out["cells"] = {}
    for name in CELLS:
        b = BoomSolar(mm, {**cfg["solar"], "cell": name}, alt)
        out["cells"][name] = {"eta": b.eta, "W_per_m2_at_T": b.Pd, "A_face_mm2": b.A_face * 1e6, "free_mm2": b.free * 1e6,
                              "A_total_cm2": b.area_total * 1e4, "P_normal_one_side_W": b.Pd * b.A_face * b.n_faces / 2}
    bs = BoomSolar(mm, cfg["solar"], alt)
    # (2) ideal attitude sweep
    betas = list(range(0, 81, 5 if not quick else 20)); yaws = [0, 30, 60, 90]
    sweep = []
    for y in yaws:
        for be in betas:
            r = bs.ideal_orbit(be, y, alt)
            r0 = bs.ideal_orbit(be, y, alt, shading=False, albedo=0.0)
            sweep.append({"beta": be, "yaw": y, "direct_W": r["avg_direct_W"], "total_W": r["avg_total_W"],
                          "peak_W": r["peak_W"], "no_shading_direct_W": r0["avg_direct_W"]})
    out["ideal_sweep"] = sweep
    out["best_yaw"] = [max((r for r in sweep if r["beta"] == be), key=lambda r: r["total_W"]) for be in betas]
    # (3) simulated attitude
    res = sim.run(cfg)
    model, t, Y = res["model"], res["t"], res["Y"]
    P = model.orbit.period
    m = t >= cfg["outcomes"]["eval_delay_orbits"] * P
    out["run"] = {"orbits": cfg["run"]["orbits"], "pointing_fraction": res["metrics"]["pointing_fraction"],
                  "tilt_max_deg": res["metrics"]["tilt_max_deg"], "yaw_spinning": res["metrics"]["yaw_spinning"],
                  "yaw_mean_rate_degps": res["metrics"]["yaw_mean_rate_degps"], "cases": []}
    hist = {}
    for be in (0, 30, 60, 75):
        h = bs.history(model, t, Y, sun_at_beta(model, be))
        hist[be] = h
        ideal = bs.ideal_orbit(be, 0, alt)
        out["run"]["cases"].append({"beta": be, "direct_W": float(h["direct_W"][m].mean()), "total_W": float(h["total_W"][m].mean()),
                                    "albedo_W": float(h["albedo_W"][m].mean()), "min_lit_share": float(h["lit_share"][m][h["direct_W"][m] > 0].min()) if (h["direct_W"][m] > 0).any() else None,
                                    "ideal_yaw0_total_W": ideal["avg_total_W"]})
    (HERE / "results").mkdir(exist_ok=True)
    json.dump(out, open(HERE / "results" / "solar_boom.json", "w"), indent=1)
    figures(out, t / P, hist, bs)
    return out


def figures(out, orb, hist, bs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cols = ["#2a6fdb", "#e0663a", "#2e9e6a", "#7a52c7"]
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    for c, y in zip(cols, (0, 30, 60, 90)):
        s = [r for r in out["ideal_sweep"] if r["yaw"] == y]
        ax.plot([r["beta"] for r in s], [r["total_W"] for r in s], color=c, lw=2, label=f"yaw {y}°, with albedo")
        ax.plot([r["beta"] for r in s], [r["direct_W"] for r in s], color=c, lw=1, ls="--")
    ax.scatter([c["beta"] for c in out["run"]["cases"]], [c["total_W"] for c in out["run"]["cases"]], color="k", zorder=5,
               label="simulated attitude (yaw not held)")
    ax.set_xlabel("Sun angle to the orbit plane, beta (°)"); ax.set_ylabel("orbit-average power (W)")
    ax.set_title("Boom cells: orbit average (dashed: direct Sun only)", fontsize=10)
    ax.grid(alpha=0.3); ax.legend(fontsize=8, frameon=False); ax.set_ylim(bottom=0)
    fig.tight_layout(); fig.savefig(HERE / "figures" / "solar_fig1_orbit_average.png", dpi=180); plt.close(fig)
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.2), sharex=True)
    for c, (be, h) in zip(cols, hist.items()):
        ax[0].plot(orb, h["total_W"], color=c, lw=1, label=f"beta {be}°")
        ax[1].plot(orb, h["lit_share"], color=c, lw=1)
    ax[0].set_ylabel("power (W)"); ax[0].legend(fontsize=8, frameon=False, ncol=4); ax[0].grid(alpha=0.3)
    ax[1].set_ylabel("share of lit faces\nnot shaded"); ax[1].set_xlabel("orbits"); ax[1].grid(alpha=0.3); ax[1].set_ylim(0, 1.05)
    ax[0].set_title("Simulated attitude (prototype, magnetorquer PD; yaw wanders)", fontsize=10)
    fig.tight_layout(); fig.savefig(HERE / "figures" / "solar_fig2_simulated_attitude.png", dpi=180); plt.close(fig)
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    names = list(out["cells"]); v = [out["cells"][n]["P_normal_one_side_W"] for n in names]
    ax.barh(names, v, color="#2a6fdb"); ax.set_xlabel("W with the Sun normal to one side")
    for i, x in enumerate(v):
        ax.text(x, i, f" {x:.2f} W", va="center", fontsize=8)
    ax.set_title(f"Cell types on {out['cells'][names[0]]['A_total_cm2']:.0f} cm² of boom", fontsize=10)
    fig.tight_layout(); fig.savefig(HERE / "figures" / "solar_fig3_cell_types.png", dpi=180); plt.close(fig)


if __name__ == "__main__":
    o = main("--quick" in sys.argv)
    for k, v in o["cells"].items():
        print(k, {a: round(b, 3) for a, b in v.items()})
    print({k: v for k, v in o["run"].items() if k != "cases"})
    for c in o["run"]["cases"]:
        print(c)
    for r in o["best_yaw"]:
        print("best", r["beta"], r["yaw"], round(r["total_W"], 3))
