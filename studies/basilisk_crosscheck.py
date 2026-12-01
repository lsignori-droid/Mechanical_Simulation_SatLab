"""Independent cross-check of ggsim's attitude dynamics with Basilisk (AVS Lab, CU Boulder), v0.6.

Scenario 1, gravity-gradient libration: the deployed prototype as one rigid body (ggsim's inertia about the
CM), 550 km circular orbit, gravity gradient only, started 8 deg off in pitch, 6 deg in roll, 4 deg in yaw.
Both codes integrate the same physics with different machinery (Basilisk: spacecraft hub + GravityGradientEffector,
RK4 at 0.5 s; ggsim: quaternion + DOP853); the LVLH 3-2-1 angles must agree.

Scenario 2, residual dipole: the same, plus a constant 0.01 A m^2 body dipole in a centred-dipole field
(Basilisk magneticFieldCenteredDipole, axial dipole with ggsim's IGRF-14 2025 moment; dipole torque applied through
MtbEffector with one rod held at a constant command).

  pip install bsk        (Basilisk 2.12, pure pip wheels for Linux, Windows and Apple-silicon macOS)
  python studies/basilisk_crosscheck.py [--orbits 5]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ggsim import config, frames as F  # noqa: E402
from ggsim.dynamics import Model, integrate  # noqa: E402
from ggsim.environment import M_EARTH, DIPOLE_TILT_DEG, DIPOLE_LON_DEG  # noqa: E402

MU = 3.986004418e14


def ggsim_run(cfg, T, dt):
    m = Model(cfg)
    y0 = m.initial_state()
    t, Y = integrate(m, (0, T), y0, dt, 30.0, 1e-11, 1e-13)
    return m, y0, t, Y


def euler_lvlh(C_BN, r, v):
    C_BL = C_BN @ F.lvlh_dcm(r, v)
    return np.degrees(F.C_BL_to_euler321(C_BL))


def basilisk_run(m, y0, T, dt, dipole=None, step=0.5, gg=True):
    from Basilisk.simulation import spacecraft, GravityGradientEffector
    from Basilisk.utilities import SimulationBaseClass, macros, simIncludeGravBody, RigidBodyKinematics as rbk
    sim = SimulationBaseClass.SimBaseClass()
    proc = sim.CreateNewProcess("p")
    pass
    proc.addTask(sim.CreateNewTask("t", macros.sec2nano(step)))
    sc = spacecraft.Spacecraft(); sc.ModelTag = "sc"
    I = m.shape(0.0).I
    sc.hub.mHub = float(m.mm.total_mass)
    sc.hub.r_BcB_B = [[0.0], [0.0], [0.0]]
    sc.hub.IHubPntBc_B = I.tolist()
    grav = simIncludeGravBody.gravBodyFactory()
    earth = grav.createEarth(); earth.isCentralBody = True; earth.mu = MU
    grav.addBodiesTo(sc)
    sim.AddModelToTask("t", sc)
    if gg:
        gge = GravityGradientEffector.GravityGradientEffector(); gge.ModelTag = "gg"
        gge.addPlanetName(earth.planetName)
        sc.addDynamicEffector(gge)
        sim.AddModelToTask("t", gge)
    r0, v0 = m.orbit.state(0.0)
    sc.hub.r_CN_NInit = r0.tolist(); sc.hub.v_CN_NInit = v0.tolist()
    C_BN = F.q_to_dcm(y0[:4]).T
    sc.hub.sigma_BNInit = [[x] for x in rbk.C2MRP(C_BN)]
    sc.hub.omega_BN_BInit = [[x] for x in y0[4:7]]
    if dipole is not None:
        from Basilisk.simulation import magneticFieldCenteredDipole, MtbEffector
        from Basilisk.architecture import messaging
        mag = magneticFieldCenteredDipole.MagneticFieldCenteredDipole(); mag.ModelTag = "mag"
        # g10, g11, h11 (T) of the dipole ggsim uses: moment M_EARTH, pole colatitude and longitude
        # axial dipole (no tilt): without SPICE Basilisk's Earth does not rotate, so a tilted dipole would
        # sweep differently in the two codes; the axial field is the same in both frames (checked to 1e-9)
        Bref = 1e-7 * M_EARTH / (6371.2e3) ** 3
        mag.g10, mag.g11, mag.h11 = -Bref, 0.0, 0.0
        mag.planetRadius = 6371.2e3
        mag.addSpacecraftToModel(sc.scStateOutMsg)
        sim.AddModelToTask("t", mag)
        mtb = MtbEffector.MtbEffector(); mtb.ModelTag = "mtb"
        cfg = messaging.MTBArrayConfigMsgPayload()
        cfg.numMTB = 1
        u = np.asarray(dipole, float); mmax = float(np.linalg.norm(u))
        cfg.GtMatrix_B = [u[0] / mmax, u[1] / mmax, u[2] / mmax]
        cfg.maxMtbDipoles = [mmax * 10]
        cfgMsg = messaging.MTBArrayConfigMsg().write(cfg)
        cmd = messaging.MTBCmdMsgPayload(); cmd.mtbDipoleCmds = [mmax]
        cmdMsg = messaging.MTBCmdMsg().write(cmd)
        mtb.mtbCmdInMsg.subscribeTo(cmdMsg); mtb.mtbParamsInMsg.subscribeTo(cfgMsg)
        mtb.magInMsg.subscribeTo(mag.envOutMsgs[0])
        sc.addDynamicEffector(mtb)
        sim.AddModelToTask("t", mtb)
        sim._keep = (cfgMsg, cmdMsg)
    rec = sc.scStateOutMsg.recorder(int(round(dt * 1e9)))
    sim.AddModelToTask("t", rec)
    sim.InitializeSimulation()
    sim.ConfigureStopTime(int(round(T * 1e9)))
    sim.ExecuteSimulation()
    t = rec.times() * 1e-9
    E = np.array([euler_lvlh(rbk.MRP2C(s), r, v) for s, r, v in zip(rec.sigma_BN, rec.r_BN_N, rec.v_BN_N)])
    basilisk_run.last = {"C_BN": [rbk.MRP2C(s) for s in rec.sigma_BN], "w": np.array(rec.omega_BN_B), "t": t}
    return t, E


def compare(name, cfg, T, dt, dipole=None, step=0.5):
    # Both codes must be sampled at the same instants: ggsim's output grid is linspace(0, T, n), so T is made a
    # whole number of output steps (before this fix the grids drifted apart by up to 2 s over 3 orbits, which
    # showed up as a false attitude difference on a spinning body; verification G10).
    T = dt * np.floor(T / dt + 1e-9)
    m, y0, tg, Y = ggsim_run(cfg, T, dt)
    Eg = np.array([euler_lvlh(F.q_to_dcm(y[:4]).T, *m.orbit.state(ti)) for ti, y in zip(tg, Y)])
    tb, Eb = basilisk_run(m, y0, T, dt, dipole, step=step)
    n = min(len(tg), len(tb))
    assert np.allclose(tg[:n], tb[:n], atol=1e-6), "sample times differ"
    d = Eb[:n] - Eg[:n]
    d = (d + 180) % 360 - 180
    out = {"scenario": name, "orbits": T / m.orbit.period, "samples": int(n), "basilisk_step_s": step,
           "max_abs_diff_deg": {k: float(np.max(np.abs(d[:, i]))) for i, k in enumerate(("yaw", "pitch", "roll"))},
           "amplitude_deg": {k: float(np.max(np.abs(Eg[:n, i]))) for i, k in enumerate(("yaw", "pitch", "roll"))}}
    print(json.dumps(out, indent=1))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--orbits", type=float, default=3.0)
    a = ap.parse_args(argv)
    cfg = config.load(str(ROOT / "config" / "prototype_assembly1.yaml"))
    cfg["orbit"]["model"] = "circular"; cfg["orbit"]["ecc"] = 0.0
    for k in ("aero", "magnetic", "srp"):
        cfg["torques"][k] = False
    cfg["control"]["type"] = "none"
    cfg["initial"]["euler321_deg"] = [4.0, 8.0, 6.0]
    cfg["initial"]["rates_rel_lvlh_degps"] = [0.0, 0.0, 0.0]
    cfg["run"]["orbits"] = a.orbits
    T = a.orbits * 2 * np.pi * np.sqrt((6378.137e3 + 550e3) ** 3 / MU)
    res = [compare("gravity gradient, rigid deployed prototype", cfg, T, 60.0)]
    c2 = json.loads(json.dumps(cfg))
    c2["torques"]["magnetic"] = True
    c2["environment"]["field_model"] = "dipole"
    c2["environment"]["dipole_tilt_deg"] = 0.0
    c2["environment"]["residual_dipole_Am2"] = [0.0, 0.01, 0.0]
    try:
        # Basilisk updates the field message once per task step (first-order coupling error, verified to shrink in
        # proportion to the step: 0.54 deg at 0.05 s, 0.11 at 0.01 s, 0.02 at 0.002 s), so this scenario runs at 2 ms
        res.append(compare("gravity gradient + 0.01 A m^2 residual dipole, centred dipole field", c2, T, 60.0, dipole=[0.0, 0.01, 0.0], step=0.002))
    except Exception as e:
        print("scenario 2 not run:", e)
    out = ROOT / "studies" / "results" / "basilisk_crosscheck.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=1))
    print("saved", out)


if __name__ == "__main__":
    main()
