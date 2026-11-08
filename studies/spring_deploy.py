"""Constant-force spring deployment of the side-pocket pantograph.

Pin A is a fixed pivot; a constant-force spring pulls pin B toward A along the line between them.
B moves x(a) = l sin(a): from 94.54 mm folded (a = 80 deg) to 16.67 mm deployed (a = 10 deg).
The linkage turns the squeeze into extension with leverage N tan(a): the force reaching the top
section is F / (N tan a), so 1/68 of F at the start and 1/2.1 of F at the end.

Resistances the spring must beat:
  F_fric  constant drag felt at pin B (slot, pins, harness), the number you measure on a test rig
  P_tip   a constant load on the top section along the boom (weight in a vertical 1 g test; 0 in orbit
          and in a horizontal, supported test)

It deploys all the way when the spring's work stays ahead of the losses at every angle. The start is
the hard part because the leverage is worst there, so the minimum is
  F_min = F_fric + P_tip * N tan(a_stow)
Above that, the leftover energy turns into speed (bus and top section move apart, free-floating, with
ggsim's relative kinetic energy 0.5 Mss(a) adot^2), which sets the deploy time and the speed at the latch.

  python studies/spring_deploy.py                     # orbit, table for a range of spring forces
  python studies/spring_deploy.py --fric 0.05         # with a measured 0.05 N friction at B
  python studies/spring_deploy.py --tip-load 6.25     # vertical 1 g ground test (0.6 kg top + half boom)
  python studies/spring_deploy.py --plot              # also save studies/figures/spring_deploy.png
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ggsim import config                     # noqa: E402
from ggsim.massprops import MassModel        # noqa: E402


def model(cfg_path):
    mm = MassModel(config.load(cfg_path))
    a = np.linspace(mm.a_stow, mm.a_final, 3001)
    Mss = np.array([mm.props(x).Mss for x in a])
    return mm, a, Mss


def deploy(mm, a, Mss, F, fric=0.0, tip=0.0):
    """Time to deploy (s), relative speed at the latch (m/s), energy at the latch (J); None if it stalls."""
    N, l = mm.pg.N, mm.pg.l
    x = l * np.sin(a)
    L = N * l * np.cos(a)
    E = (F - fric) * (x[0] - x) - tip * (L - L[0])            # kinetic energy left at each angle
    if np.any(E[1:] <= 0.0):
        return None
    adot = np.sqrt(2.0 * E / Mss)
    # first step from rest: constant angular acceleration from the starting generalized force
    Q0 = (F - fric) * l * math.cos(a[0]) - tip * N * l * math.sin(a[0])
    t = math.sqrt(2.0 * abs(a[1] - a[0]) * Mss[0] / Q0)
    t += float(np.sum(np.abs(np.diff(a))[1:] / (0.5 * (adot[1:-1] + adot[2:]))))
    v = N * l * math.sin(a[-1]) * adot[-1]
    return t, v, E[-1]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--config", default=str(ROOT / "config" / "side_pocket.yaml"))
    p.add_argument("--fric", type=float, default=0.0, help="constant friction felt at pin B, N")
    p.add_argument("--tip-load", type=float, default=0.0, help="constant load on the top section along the boom, N")
    p.add_argument("--forces", default="0.01,0.02,0.05,0.1,0.2,0.5,1,2", help="spring forces to tabulate, N")
    p.add_argument("--plot", action="store_true")
    a_ = p.parse_args(argv)

    mm, a, Mss = model(a_.config)
    N, l = mm.pg.N, mm.pg.l
    a0, a1 = mm.a_stow, mm.a_final
    stroke = l * (math.sin(a0) - math.sin(a1))
    F_min = a_.fric + a_.tip_load * N * math.tan(a0)
    print(f"Pantograph: {N} stages, {l * 1e3:.1f} mm links, {math.degrees(a0):.2f} -> {math.degrees(a1):.1f} deg")
    print(f"Pin B stroke {stroke * 1e3:.2f} mm; top section rises {N * l * (math.cos(a1) - math.cos(a0)) * 1e3:.1f} mm")
    print(f"Leverage N tan(a): {N * math.tan(a0):.1f} folded, {N * math.tan(a1):.2f} deployed")
    print(f"Friction at B {a_.fric:g} N, tip load {a_.tip_load:g} N  ->  minimum spring force {F_min:.3g} N")
    print()
    print(f"{'spring F (N)':>12} {'top-section push (N)':>22} {'deploy time (s)':>16} {'speed at latch (cm/s)':>22} {'energy at latch (mJ)':>21}")
    rows = []
    for F in [float(s) for s in a_.forces.split(",")]:
        push = f"{F / (N * math.tan(a0)):.4f} -> {F / (N * math.tan(a1)):.3f}"
        r = deploy(mm, a, Mss, F, a_.fric, a_.tip_load)
        if r is None:
            print(f"{F:12g} {push:>22} {'stalls':>16}")
            continue
        t, v, E = r
        rows.append((F, t, v))
        print(f"{F:12g} {push:>22} {t:16.1f} {v * 100:22.1f} {E * 1e3:21.2f}")
    print()
    if a_.tip_load > 0:
        print("Ground case: only the minimum force is meaningful. Times and speeds assume a free-floating")
        print("body and top section, as in orbit, so they do not describe a test on the bench.")
    print("Every N*mm of spring work above the losses ends up as speed at the latch. The latch shock")
    print("already simulated was 1 cm/s; faster than a few cm/s needs a damper on B or a new latch check.")

    if a_.plot and rows:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        Fs, ts, vs = zip(*rows)
        fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
        ax[0].loglog(Fs, ts, "o-"); ax[0].set(xlabel="spring force (N)", ylabel="deploy time (s)")
        ax[1].loglog(Fs, np.array(vs) * 100, "o-"); ax[1].axhline(1.0, ls="--", c="k", lw=0.8)
        ax[1].set(xlabel="spring force (N)", ylabel="speed at latch (cm/s)")
        for x in ax:
            x.grid(True, which="both", alpha=0.3)
        fig.suptitle(f"Constant-force spring deployment (friction {a_.fric:g} N, tip load {a_.tip_load:g} N)")
        out = ROOT / "studies" / "figures" / "spring_deploy.png"
        out.parent.mkdir(parents=True, exist_ok=True)
        fig.tight_layout(); fig.savefig(out, dpi=130)
        print(f"saved {out}")


if __name__ == "__main__":
    main()
