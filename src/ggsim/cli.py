"""Command line: `ggsim run CONFIG [--set key=value ...] [--out DIR]`, `ggsim screen [CONFIG]`,
`ggsim modes [CONFIG]`, `ggsim budget [CONFIG]`, `ggsim export-cad [CONFIG]` and
`ggsim compare-cad CAD_MASSPROPS`."""
from __future__ import annotations

import argparse
import sys
import csv
import json
from pathlib import Path

import numpy as np

from . import config


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.bool_):
        return bool(o)
    return str(o)


def cmd_run(args):
    from . import plots, sim
    cfg = config.load(args.config, config.parse_set(args.set))
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    res = sim.run(cfg)
    h, t = res["hist"], res["t"]
    with open(out / "timeseries.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t_s", "pitch_deg", "roll_deg", "yaw_deg", "tilt_deg", "azimuth_deg", "boom_inplane_deg", "boom_crosstrack_deg", "tip_nadir",
                    "wx_rel_degps", "wy_rel_degps", "wz_rel_degps", "alpha_deg"])
        for i in range(len(t)):
            w.writerow([f"{t[i]:.3f}"] + [f"{np.degrees(h[k][i]):.6f}" for k in
                       ("pitch", "roll", "yaw", "tilt", "azimuth", "boom_inplane", "boom_crosstrack")] + [int(h["tip_nadir"][i])] +
                       [f"{np.degrees(h[k][i]):.6e}" for k in ("wx", "wy", "wz")] + [f"{np.degrees(h['alpha'][i]):.4f}"])
    with open(out / "metrics.json", "w") as fh:
        json.dump(res["metrics"], fh, indent=1, default=_jsonable)
    with open(out / "config_used.json", "w") as fh:
        json.dump(cfg, fh, indent=1)
    plots.attitude(res, out / "attitude.png", cfg["outcomes"]["theta_req_deg"])
    if "deploy" in res:
        plots.deployment(res, out / "deployment.png")
    m = res["metrics"]
    if "error" in m:
        print(f"no outcome metrics: {m['error']} (evaluation starts {cfg['outcomes']['eval_delay_orbits']} orbit(s) "
              f"after deployment; raise run.orbits or lower outcomes.eval_delay_orbits)")
        print(f"wrote {out}/")
        return
    print(f"captured={m['captured']} ({m['equilibrium']})  pointing_compliant={m['pointing_compliant']} "
          f"({m['pointing_fraction']:.1%} within {cfg['outcomes']['theta_req_deg']} deg)  "
          f"tilt_max={m['tilt_max_deg']:.2f} deg  settled={m['settled']}")
    print(f"wrote {out}/")


def cmd_screen(args):
    from . import screening
    cfg = config.load(args.config, config.parse_set(args.set))
    rep = screening.report(cfg)
    print(screening.format_report(rep))
    if args.out:
        Path(args.out).mkdir(parents=True, exist_ok=True)
        with open(Path(args.out) / "screening.json", "w") as fh:
            json.dump(rep, fh, indent=1, default=_jsonable)


def cmd_modes(args):
    from . import flex
    from .massprops import MassModel
    cfg = config.load(args.config, config.parse_set(args.set))
    mm = MassModel(cfg)
    fe, out = flex.summary(cfg, mm, n_modes=args.n)
    print(f"joint stiffness: translation {fe.k_tr:.3g} N/m, rocking {fe.k_rock:.3g} N m/rad; FE mass {fe.mass:.4f} kg")
    names = {"cantilever": "main body clamped (ground test stand)", "hub_rotation": "main body fixed in rotation (coupling basis)",
             "free": "free-free (in orbit)"}
    for fix in ("free", "cantilever", "hub_rotation"):
        print(f"{names[fix]}:")
        for f, lab in out[fix]:
            print(f"  {f:9.3f} Hz  {lab}")
    fp = fe.free_play(cfg["flex"]["pin_clearance_m"])
    print(f"free-play with {cfg['flex']['pin_clearance_m'] * 1e6:.0f} um pin clearance (RSS / worst case): "
          f"out of plane {fp['out_of_plane_m_rss'] * 1e3:.2f} / {fp['out_of_plane_m_worst'] * 1e3:.1f} mm, "
          f"in plane {fp['in_plane_m_rss'] * 1e3:.2f} / {fp['in_plane_m_worst'] * 1e3:.1f} mm, "
          f"top tilt {np.degrees(fp['tilt_rad_rss']):.2f} / {np.degrees(fp['tilt_rad_worst']):.1f} deg")
    for k, d in (("out of plane", fe.n_pin), ("in plane", fe.x_slide)):
        print(f"1 g sag, boom horizontal, bending {k}: {np.linalg.norm(fe.ground_sag(d)):.3g} m (linear)")


def cmd_budget(args):
    from . import budget
    cfg = config.load(args.config, config.parse_set(args.set))
    b = budget.budget(cfg)
    print(budget.format_budget(b))
    if args.out:
        Path(args.out).mkdir(parents=True, exist_ok=True)
        with open(Path(args.out) / "budget.json", "w") as fh:
            json.dump(b, fh, indent=1, default=_jsonable)


def cmd_export_cad(args):
    from . import cad
    cfg = config.load(args.config, config.parse_set(args.set))
    doc = cad.export_params(cfg, args.config)
    path = cad.write_json(doc, args.out)
    g, e = doc["geometry"], doc["expected_massprops"]
    print(f"{g['stages']} stages, {1e3 * g['link_len_m']:.4g} mm links, alpha {g['alpha_stow_deg']:.4g} deg stowed / "
          f"{g['alpha_final_deg']:.4g} deg deployed; total {e['stowed']['mass_kg']:.4f} kg")
    for n in doc["notes"]:
        print(f"note: {n}")
    print(f"wrote {path}  (run fusion/GGSimBoom in Fusion and pick this file)")


def cmd_compare_cad(args):
    import json
    from . import cad
    with open(args.massprops) as fh:
        mp = json.load(fh)
    expected = None
    if args.config:
        cfg = config.load(args.config, config.parse_set(args.set))
        expected = cad.export_params(cfg, args.config)["expected_massprops"]
    text, ok = cad.compare_report(mp, expected)
    src = args.config or mp.get("params_file") or "the params the CAD was built from"
    print(f"Fusion mass properties ({args.massprops}) vs sim ({src})\n")
    print(text)
    if args.strict and not ok:
        raise SystemExit(1)


def main(argv=None):
    p = argparse.ArgumentParser(prog="ggsim")
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="simulate one case")
    r.add_argument("config", nargs="?", default=None)
    r.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    r.add_argument("--out", default="runs/latest")
    r.set_defaults(func=cmd_run)
    s = sub.add_parser("screen", help="P0 screening: packaging, CG, structures, drag/capture table")
    s.add_argument("config", nargs="?", default=None)
    s.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    s.add_argument("--out", default=None)
    s.set_defaults(func=cmd_screen)
    m = sub.add_parser("modes", help="boom vibration modes, free-play and 1 g sag (flex FE model)")
    m.add_argument("config", nargs="?", default=None)
    m.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    m.add_argument("-n", type=int, default=8, help="modes to list per boundary condition")
    m.set_defaults(func=cmd_modes)
    b = sub.add_parser("budget", help="worst-case disturbance torques and the steady tilt each would cause")
    b.add_argument("config", nargs="?", default=None)
    b.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    b.add_argument("--out", default=None)
    b.set_defaults(func=cmd_budget)
    x = sub.add_parser("export-cad", help="write cad_params.json for the Fusion script (fusion/GGSimBoom)")
    x.add_argument("config", nargs="?", default=None)
    x.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    x.add_argument("--out", default="cad/cad_params.json")
    x.set_defaults(func=cmd_export_cad)
    c = sub.add_parser("compare-cad", help="compare Fusion mass properties (cad_massprops.json) with the sim")
    c.add_argument("massprops")
    c.add_argument("--config", default=None, help="compare against this config instead of the one the CAD was built from")
    c.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    c.add_argument("--strict", action="store_true", help="exit 1 when outside tolerance")
    c.set_defaults(func=cmd_compare_cad)
    a = p.parse_args(argv)
    try:
        a.func(a)
    except (KeyError, ValueError, NotImplementedError) as ex:      # bad config: say what, no traceback
        msg = ex.args[0] if ex.args else str(ex)
        print(f"ggsim {a.cmd}: error: {msg}", file=sys.stderr)
        raise SystemExit(2)


if __name__ == "__main__":
    main()
