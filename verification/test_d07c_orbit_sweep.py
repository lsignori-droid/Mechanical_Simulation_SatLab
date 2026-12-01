"""D7c: size of the forces the Lab's planar orbit sweep leaves out (bus rotation: Euler, centrifugal, Coriolis)."""
import json, math
import numpy as np
from vlib import js, record
from ref_mech import Mechanism

DEG = math.pi / 180


def run():
    L = js("""const p = D.params({}); const r = D.simulate(p, {record: 2, hmax: 0.25});
      const S = D.makeModel(p); const rows = [];
      for (let i = 1; i < r.H.t.length - 1; i += 3) { const a = r.H.a[i], ad = r.H.ad[i]; S.fr = null;
        const q = D.accel(S, a, ad, false, 1); let mx = 0; for (const j of S.joints) { const f = q.res.F[j]; if (f) mx = Math.max(mx, Math.hypot(f[0], f[1])); }
        rows.push({t: r.H.t[i], a, ad, add: q.add, maxPin: mx}); }
      return {p, rows};""")
    p = L["p"]; R = Mechanism(p)
    worst = 0.0; at = None
    for row in L["rows"]:
        a, ad, add = row["a"], row["ad"], row["add"]
        _, q0 = R.M_orbit(a)
        h = 1e-6; dq = (R.M_orbit(a + h)[1] - R.M_orbit(a - h)[1]) / (2 * h)
        Om = q0[3:] * ad; Omd = q0[3:] * add + dq[3:] * ad * ad
        f = 0.0
        for m, r, J, I3, spin in R._parts3d(a):
            v_rel = J * ad
            af = np.cross(Omd, r) + np.cross(Om, np.cross(Om, r)) + 2 * np.cross(Om, v_rel)
            f = max(f, m * np.linalg.norm(af[1:]))            # in-plane (u, v) part, the part the sweep would carry
        ratio = f / row["maxPin"]
        if ratio > worst:
            worst, at = ratio, (row["t"], a / DEG)
    return [record("D7c", "Orbit: forces the planar sweep leaves out (bus rotation terms)", worst, 1e-2,
                   note=f"largest omitted inertial force on any part / largest pin load = {worst:.1e} (at t = {at[0]:.0f} s, alpha {at[1]:.1f} deg); "
                        "the equation of motion itself is exact (D3, D6); only the pin loads that set friction carry this approximation",
                   level=1, detail={"ratio": worst})]


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
