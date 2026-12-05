"""Inject mission_replay.json and per-case notes into the replay template."""
import json, sys, pathlib
S = pathlib.Path(__file__).resolve().parent
R = S.parent / "results"
rep = json.loads((R / "mission_replay.json").read_text())
res = {x["name"]: x for x in json.loads((R / "mission_detumble.json").read_text())}
rep["nominal"]["label"] = "Detumble, then deploy"
rep["tumbling_deploy"]["label"] = "Deploy while tumbling"
rep["undamped"]["label"] = "Old controller (no boom-axis damping)"
rep = {k: rep[k] for k in ("nominal", "undamped", "tumbling_deploy")}
f = lambda v, d=1: "n/a" if v is None else f"{v:.{d}f}"
def notes(name):
    r, d = res[name], rep[name]
    s = d["settings"]
    common = [("What you are seeing", f"Tip-off at {s['tipoff_rate_degps']:.0f} °/s about a random axis. Magnetorquers on all three axes, up to {s['m_max_Am2']} A·m² each, switched off for {s['meas_frac']*100:.0f}% of every {s['control_period_s']:.0f} s cycle while the magnetometer reads. The red arrow is the dipole being driven; its torque is the dipole crossed with the blue field arrow, so it can never push about the field line.")]
    if name == "nominal":
        return common + [
            ("Detumble", f"B-dot with the boom stowed brings the rate under {s['deploy_rate_degps']} °/s; the deploy trigger needs it to stay there for {s['trigger_hold_s']/60:.0f} min. That took {f(r['detumble_min'],0)} min here."),
            ("Deploy and capture", f"The boom opens over {s['deploy_duration_s']:.0f} s. The pointing controller then pulls the boom to zenith. It was inside 10° from {f(r['capture_orbits_after_deploy'],2)} orbits after the boom latched and stayed there for the next full orbit."),
            ("Spin about the boom", f"The torque the magnetorquers cannot aim exactly tends to spin the craft about the boom, which has far less inertia than the other two axes. The controller damps that axis at a tenth of the others' damping (control.kd_boom_axis_mult 0.1), so the spin peaks at {f(r['max_boom_axis_rate_after_deploy_degps'],1)} °/s and dies out. The second case shows the old controller.")]
    if name == "undamped":
        return common + [
            ("What changed", "The controller damps the spin about the boom only in proportion to that axis's own tiny inertia (control.kd_boom_axis_mult None, the setting until 30 Nov). Everything else matches the first case."),
            ("Result", f"Spin about the boom peaks at {f(r['max_boom_axis_rate_after_deploy_degps'],1)} °/s instead of {f(res['nominal']['max_boom_axis_rate_after_deploy_degps'],1)} °/s. Capture takes {f(r['capture_orbits_after_deploy'],2)} orbits after latching instead of {f(res['nominal']['capture_orbits_after_deploy'],2)}, and the worst tilt in the last simulated orbit is {_post('undamped')['last_tilt']:.1f}° instead of {_post('nominal')['last_tilt']:.1f}°."),
            ("Why the default changed", "With the earlier 20-stage boom the spin about the boom never died out with this controller (0.67 °/s after 7 orbits), so boom-axis damping was added on 30 Nov. With 10 stages the damped controller still captures sooner and holds the boom closer to zenith.")]
    return common + [
        ("Deploying early", f"The boom opens 60 s after release with the spacecraft still turning at {f(r['rate_at_deploy_degps'])} °/s. Momentum is kept, so spreading the mass slows the turning across the boom."),
        ("Outcome", ("Captured " + f(r['capture_orbits_after_deploy'],2) + " orbits after the boom latched, with only the pointing controller working.") if r["captured"] else "Not captured within the simulated time."),
        ("Why detumble first anyway", f"The rate across the boom drops about {_post(name)['drop']:.0f} times as it opens, but the spin about the boom stays ({_post(name)['wz0']:.1f} °/s here) and the boom latches while the craft turns. The Lab adds the energy a turning spacecraft puts into the latch (Design tab, 'Body turning when deployment starts') but not the sideways forces, so this case is not fully checked. One run only.")]
def _post(name):
    d = rep[name]; c = {k: i for i, k in enumerate(d["cols"])}; F = d["frames"]
    last = max(x[c["tilt_deg"]] for x in F if x[0] > F[-1][0] - d["period_s"])
    td = d["t_deploy_s"]; tl = d["t_deployed_s"]
    tr = lambda x: (x[c["wx_degps"]] ** 2 + x[c["wy_degps"]] ** 2) ** 0.5
    pre = [x for x in F if x[0] <= td][-1]; aft = [x for x in F if x[0] >= tl][0]
    return {"last_tilt": last, "drop": tr(pre) / max(tr(aft), 1e-9), "wz0": abs(pre[c["wz_degps"]])}
NOTES = {k: notes(k) for k in rep}


def answers(name):
    """Questions the strips answer, with a verdict and the numbers behind it."""
    d = rep[name]; c = {k: i for i, k in enumerate(d["cols"])}; Fr = d["frames"]; st = d["settings"]; P = d["period_s"]
    t = [x[0] for x in Fr]
    at = lambda T: min(range(len(t)), key=lambda i: abs(t[i] - T))
    out = []
    td, tl, tc = d["t_deploy_s"], d["t_deployed_s"], d["t_capture_s"]
    rate_d = Fr[at(td)][c["rate_degps"]] if td is not None else None
    if st.get("deploy_at_s") is None and td is not None:
        out.append(["good", "Does it stop tumbling?", f"<b>Yes.</b> B-dot brings {st['tipoff_rate_degps']:.0f} °/s down under {st['deploy_rate_degps']} °/s; after holding there {st['trigger_hold_s']/60:.0f} min the boom opens at {td/60:.0f} min ({rate_d:.2f} °/s)."])
    elif td is not None:
        out.append(["warn", "Does it stop tumbling?", f"<b>Not before deploying.</b> The boom opens at {td/60:.0f} min while the craft still turns at {rate_d:.1f} °/s."])
    out.append(["good" if tl is not None else "bad", "Does the boom open and latch?", f"<b>Yes.</b> Latched {(tl - td):.0f} s after it starts opening, at {tl/60:.0f} min." if tl is not None else "<b>No.</b> It never latches in this run."])
    if tc is not None:
        after = [x for x in Fr if x[0] >= tc]
        out.append(["good", "Does the boom stand up?", f"<b>Yes.</b> Within {st['capture_tilt_deg']:.0f}° of zenith from {(tc - tl)/P:.2f} orbits after latching and it stays there (worst {max(x[c['tilt_deg']] for x in after):.1f}°)."])
    else:
        out.append(["bad", "Does the boom stand up?", "<b>No.</b> Not captured within the simulated time."])
    if "wz_degps" in c and tl is not None:
        post = [x for x in Fr if x[0] >= tl]
        mz = max(abs(x[c["wz_degps"]]) for x in post); endz = abs(Fr[-1][c["wz_degps"]])
        why = ("kept from the tumble: opening the boom does not slow a spin about its own axis" if st.get("deploy_at_s") is not None
               else "while the controller pulls the boom up (the boom axis has far less inertia than the others)")
        out.append(["warn" if mz > 2 else "good", "Does it spin about the boom?", (f"<b>Yes, up to {mz:.1f} °/s</b>, {why}. {endz:.2f} °/s at the end." if mz > 2 else f"<b>Only a little:</b> at most {mz:.1f} °/s after latching, {endz:.2f} °/s at the end.")])
    dt = [t[i + 1] - t[i] for i in range(len(t) - 1)] + [0.0]        # frames are unevenly spaced: weight by time
    def tavg(vals, mask):
        w = sum(dt[i] for i in range(len(t)) if mask[i]); return sum(vals[i] * dt[i] for i in range(len(t)) if mask[i]) / w if w > 0 else None
    m_max = d["m_max"]; sat = tavg([1.0 if max(abs(x[c['mx']]), abs(x[c['my']]), abs(x[c['mz']])) >= 0.95 * m_max else 0.0 for x in Fr], [True] * len(t))
    out.append(["info", "Are the magnetorquers big enough?", f"Within 5% of their {m_max} A·m² limit {sat*100:.0f}% of the time. The detumble time is set by the B-dot gain, not the torquer size (0.2 and 0.4 A·m² give the same time)."])
    pw = [x[c["power_W"]] for x in Fr]
    pa = tavg(pw, [tc is not None and x[0] >= tc for x in Fr]); pd = tavg(pw, [x[c["phase"]] == 0 for x in Fr])
    out.append(["info", "How much power do the boom cells give?", (f"{pa:.2f} W on average once captured" if pa is not None else "") + (f", {pd:.2f} W while tumbling stowed." if pd is not None else ".")])
    return out


for k in rep:
    rep[k]["answers"] = answers(k)
t = (S / "template.html").read_text()
t = t.replace("/*DATA*/null", json.dumps(rep, separators=(",", ":"))).replace("/*NOTES*/null", json.dumps(NOTES))
(S.parent / "Boom Tumble Replay.html").write_text(t)
print("tumble_replay.html", len(t) // 1024, "KB")
