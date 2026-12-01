"""Inject mission_replay.json and per-case notes into the replay template."""
import json, sys, pathlib
S = pathlib.Path(__file__).resolve().parent
R = S.parent / "results"
rep = json.loads((R / "mission_replay.json").read_text())
res = {x["name"]: x for x in json.loads((R / "mission_detumble.json").read_text())}
rep["nominal"]["label"] = "Detumble, then deploy"
rep["tumbling_deploy"]["label"] = "Deploy while tumbling"
rep["damped"]["label"] = "With damping about the boom"
rep = {k: rep[k] for k in ("nominal", "damped", "tumbling_deploy")}
f = lambda v, d=1: "n/a" if v is None else f"{v:.{d}f}"
def notes(name):
    r, d = res[name], rep[name]
    s = d["settings"]
    common = [("What you are seeing", f"Tip-off at {s['tipoff_rate_degps']:.0f} °/s about a random axis. Magnetorquers on all three axes, up to {s['m_max_Am2']} A·m² each, switched off for {s['meas_frac']*100:.0f}% of every {s['control_period_s']:.0f} s cycle while the magnetometer reads. The red arrow is the dipole being driven; its torque is the dipole crossed with the blue field arrow, so it can never push about the field line.")]
    if name == "nominal":
        return common + [
            ("Detumble", f"B-dot with the boom stowed brings the rate under {s['deploy_rate_degps']} °/s; the deploy trigger needs it to stay there for {s['trigger_hold_s']/60:.0f} min. That took {f(r['detumble_min'],0)} min here."),
            ("Deploy and capture", f"The boom opens over {s['deploy_duration_s']:.0f} s. The pointing controller then pulls the boom to zenith. It was inside 10° from {f(r['capture_orbits_after_deploy'],2)} orbits after the boom latched and stayed there for the next full orbit."),
            ("Spin about the boom", f"While the controller pulls the boom up, the torque it cannot aim exactly spins the craft about the boom, up to {f(r['max_boom_axis_rate_after_deploy_degps'],1)} °/s here, because that axis has about 1/175 of the inertia of the other two. It settles within the next orbit. The second case adds damping about the boom.")]
    if name == "damped":
        return common + [
            ("What changed", "Rate damping about the boom raised to a tenth of the damping on the other two axes (control.kd_boom_axis_mult 0.1). Everything else matches the first case."),
            ("Result", f"Spin about the boom peaks at {f(r['max_boom_axis_rate_after_deploy_degps'],1)} °/s instead of {f(res['nominal']['max_boom_axis_rate_after_deploy_degps'],1)} °/s. Capture takes {f(r['capture_orbits_after_deploy'],2)} orbits after latching instead of {f(res['nominal']['capture_orbits_after_deploy'],2)}."),
            ("Trade", "More damping about the boom stops the spin but slows capture: 0.3 gave 0.5 °/s and 1.9 orbits, 1.0 gave 0.4 °/s and 2.3 orbits.")]
    return common + [
        ("Deploying early", "The boom opens 60 s after release with the spacecraft still turning at about 9 °/s. Momentum is kept, so spreading the mass slows the turning across the boom."),
        ("Outcome", ("Captured " + f(r['capture_orbits_after_deploy'],2) + " orbits after the boom latched, with only the pointing controller working.") if r["captured"] else "Not captured within the simulated time."),
        ("Why detumble first anyway", "The rate across the boom drops about 26 times as it opens, but the spin about the boom stays (about 9 °/s here) and the boom latches while the craft turns. The Lab's deployment and latch loads assume a still spacecraft, so those loads are not checked for this case. One run only.")]
NOTES = {k: notes(k) for k in rep}
t = (S / "template.html").read_text()
t = t.replace("/*DATA*/null", json.dumps(rep, separators=(",", ":"))).replace("/*NOTES*/null", json.dumps(NOTES))
(S.parent / "Boom Tumble Replay.html").write_text(t)
print("tumble_replay.html", len(t) // 1024, "KB")
