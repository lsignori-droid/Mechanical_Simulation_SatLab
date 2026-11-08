"""Post-processing: LVLH Euler angles, boom tilt, and the Rev B Section 4.3 outcome metrics."""
from __future__ import annotations

import numpy as np

from . import frames as F


def attitude_history(model, t, Y):
    n = len(t)
    out = {k: np.empty(n) for k in ("yaw", "pitch", "roll", "tilt", "azimuth", "boom_inplane", "boom_crosstrack",
                                       "wx", "wy", "wz", "alpha")}
    out["tip_nadir"] = np.empty(n, dtype=bool)
    nvec = np.array([0.0, -model.orbit.n, 0.0])
    for i, (ti, yi) in enumerate(zip(t, Y)):
        r_I, v_I = model.orbit.state(ti)
        C_BL = F.q_to_dcm(yi[:4]).T @ F.lvlh_dcm(r_I, v_I)
        out["yaw"][i], out["pitch"][i], out["roll"][i] = F.C_BL_to_euler321(C_BL)
        out["tilt"][i], out["azimuth"][i], out["tip_nadir"][i] = F.boom_tilt(C_BL)
        out["boom_inplane"][i], out["boom_crosstrack"][i] = F.boom_components(C_BL)
        wr = yi[4:7] - C_BL @ nvec
        out["wx"][i], out["wy"][i], out["wz"][i] = wr
        out["alpha"][i] = model.profile(ti)[0]
    return out


def libration_angles(model, t, Y, flip=False):
    """3-2-1 angles of B relative to the equilibrium frame E (E = LVLH, or LVLH rolled 180 deg)."""
    C_EL = F.rot(0, np.pi) if flip else np.eye(3)
    out = {k: np.empty(len(t)) for k in ("yaw", "pitch", "roll")}
    for i, (ti, yi) in enumerate(zip(t, Y)):
        r_I, v_I = model.orbit.state(ti)
        C_BE = F.q_to_dcm(yi[:4]).T @ F.lvlh_dcm(r_I, v_I) @ C_EL.T
        out["yaw"][i], out["pitch"][i], out["roll"][i] = F.C_BL_to_euler321(C_BE)
    return out


def separatrix(I, n):
    """Lowest gravity-gradient critical-point potential the boom (min-inertia axis) must cross to leave
    the vertical well, and the potential at the stable minimum (eq. 11 potential term)."""
    lam = np.linalg.eigvalsh(I)       # ascending; index 0 = boom axis
    V = lambda a, b: 0.5 * n * n * (3 * lam[a] - lam[b])
    v_min = V(0, 2)
    v_sep = min(V(a, b) for a in (1, 2) for b in range(3) if b != a)
    return v_min, v_sep


def dominant_period_min(t, x):
    """Dominant oscillation period (minutes) from a zero-padded, Hann-windowed FFT."""
    t = np.asarray(t); x = np.asarray(x)
    if len(x) < 16 or np.allclose(x, x[0]):
        return float("nan")
    x = x - np.polyval(np.polyfit(t, x, 1), t)
    dt = t[1] - t[0]
    nfft = 16 * len(x)
    X = np.abs(np.fft.rfft(x * np.hanning(len(x)), nfft))
    f = np.fft.rfftfreq(nfft, dt)
    kmin = max(1, int(np.searchsorted(f, 3.0 / (t[-1] - t[0]))))   # need >= 3 cycles in the window
    k = int(np.argmax(X[kmin:])) + kmin
    if 1 <= k < len(X) - 1:   # parabolic refinement
        a, b, c = X[k - 1], X[k], X[k + 1]
        k = k + 0.5 * (a - c) / (a - 2 * b + c)
    return float(1.0 / (k * (f[1] - f[0])) / 60.0)


def metrics(model, t, Y, hist, cfg):
    oc = cfg["outcomes"]
    t_end_dep = model.t_dep1 if model.t_dep1 is not None else 0.0
    t_eval0 = t_end_dep + oc["eval_delay_orbits"] * model.orbit.period
    m = t >= t_eval0
    out = {"eval_window_s": [float(t_eval0), float(t[-1])]}
    if m.sum() < 4:
        out["error"] = "evaluation window too short"
        return out
    tilt = np.degrees(hist["tilt"][m])
    nadir = hist["tip_nadir"][m]
    out["captured"] = bool(nadir.all() or (~nadir).all())
    out["equilibrium"] = ("tip_nadir" if nadir[0] else "tip_zenith") if out["captured"] else "none"
    frac = float((tilt <= oc["theta_req_deg"]).mean())
    req = oc.get("required_end", "auto")
    if req == "auto":
        c = cfg["control"]
        req = "either" if c["type"] in ("none", "viscous") else ("zenith" if c["target"] == "boom_up" else "nadir")
    end_ok = req == "either" or out["equilibrium"] == f"tip_{req}"
    out["required_end"] = req
    out["pointing_fraction"] = frac
    out["pointing_compliant"] = bool(frac >= oc["p_req"] and out["captured"] and end_ok)
    if out["captured"] and not end_ok:
        out["pointing_note"] = f"captured with the tip {out['equilibrium'][4:]}, but {req} is required"
    out["settled"] = ("N/A (no damping or control modeled)" if cfg["control"]["type"] == "none"
                      else "N/A (settling metric not defined for controlled runs yet)")
    # libration angles about the captured equilibrium (tip-zenith equilibrium = LVLH rolled 180 deg)
    lib = libration_angles(model, t[m], Y[m], flip=(out["equilibrium"] == "tip_zenith"))
    for k in ("pitch", "roll"):
        a = np.degrees(np.unwrap(lib[k]))
        out[f"{k}_max_abs_deg"] = float(np.max(np.abs(a)))
        out[f"{k}_rms_deg"] = float(np.sqrt(np.mean(a * a)))
    yaw = np.degrees(np.unwrap(lib["yaw"]))
    slope = np.polyfit(t[m], yaw, 1)[0]
    out["yaw_mean_rate_degps"] = float(slope)
    out["yaw_spinning"] = bool(abs(yaw[-1] - yaw[0]) > 360.0)
    out["yaw_max_abs_deg"] = None if out["yaw_spinning"] else float(np.max(np.abs(yaw)))
    for k in ("boom_inplane", "boom_crosstrack"):
        a = np.degrees(hist[k][m])
        out[f"{k}_max_abs_deg"] = float(np.max(np.abs(a)))
        out[f"{k}_rms_deg"] = float(np.sqrt(np.mean(a * a)))
    # inversions (v0.6): flips between tip-up and tip-down after the evaluation start, the main flight anomaly of
    # gravity-gradient satellites (OV1-10, NRL 163/164, Polar BEAR)
    flips = int(np.count_nonzero(nadir[1:] != nadir[:-1]))
    out["inversions"] = flips
    out["inverted_fraction"] = float(np.mean(nadir != nadir[0]))
    out["tilt_max_deg"] = float(tilt.max())
    out["tilt_rms_deg"] = float(np.sqrt(np.mean(tilt**2)))
    tt = t[m]
    out["boom_inplane_period_min"] = dominant_period_min(tt, hist["boom_inplane"][m])
    out["boom_crosstrack_period_min"] = dominant_period_min(tt, hist["boom_crosstrack"][m])
    # energy view after deployment (fixed shape)
    I = model.shape(t[-1]).I
    J = np.array([model.jacobi(ti, yi, I) for ti, yi in zip(tt, Y[m])])
    v_min, v_sep = separatrix(I, model.orbit.n)
    out["jacobi_J"] = float(J[0])
    out["jacobi_separatrix"] = float(v_sep)
    out["jacobi_drift_rel"] = float(np.max(np.abs(J - J[0])) / (model.orbit.n**2 * np.trace(I)))
    # The Jacobi integral is conserved only for gravity gradient alone (circular orbit, fixed shape).
    # With drag, magnetics or control the energy test says nothing, so it is reported as None.
    gg_only = (model.gg_on and not (model.aero_on or model.mag_on or model.ctrl is not None)
               and getattr(model.orbit, "kind", "circular") == "circular" and getattr(model, "rods", None) is None
               and getattr(model, "thermal", None) is None)
    out["energy_guarantees_capture"] = bool(J[0] < v_sep) if gg_only else None
    return out
