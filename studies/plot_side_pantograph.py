"""Plots for the side-pocket pantograph study (results/side_pantograph_{stages,grid,static}.json)."""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
FIG.mkdir(exist_ok=True)
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
ALT_C = {400: CAT[1], 500: CAT[0], 600: CAT[2], 510: CAT[1], 550: CAT[0], 590: CAT[2]}
INK, MUTED, GRID, LIMIT = "#1f2328", "#6b6f76", "#dde1e5", "#9a5a00"
SRC_C = {"team": "#1baf7a", "spec": "#2a78d6", "prior": "#6b6f76", "assumed": "#eb6834"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
import sys
sys.path.insert(0, str(HERE))
from side_pantograph import drag_balance  # noqa: E402
G0 = 9.80665
GROUND = 1.5


def style(ax):
    ax.grid(True, color=GRID, lw=0.7); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def save(fig, name, note, y=-0.03):
    fig.text(0.01, y, note, fontsize=7.6, color=MUTED, ha="left", va="top")
    fig.savefig(FIG / name, dpi=180, bbox_inches="tight"); plt.close(fig)


stages = json.load(open(RES / "side_pantograph_stages.json"))
static = json.load(open(RES / "side_pantograph_static.json"))["rows"]
grid_path = RES / "side_pantograph_grid.json"
grid = json.load(open(grid_path)) if grid_path.exists() else None
PARAMS, SWEEP = stages["params"], stages["sweep"]
NOM = {"body": 2.5, "top": 0.4, "stack_mm": 6}


def yaw_avg(rows, key):
    """Average a metric over the yaw orientations of otherwise identical runs."""
    g = defaultdict(list)
    for r in rows:
        g[tuple(r[k] for k in key)].append(r)
    out = {}
    for k, rs in g.items():
        out[k] = {m: float(np.mean([r[m] for r in rs])) for m in ("tilt_rms", "tilt_max", "frac10", "duty")}
        out[k]["tilt_max"] = float(max(r["tilt_max"] for r in rs))
        out[k]["n"] = len(rs)
    return out


def st(N, body, top, stack):
    for r in static:
        if r["N"] == N and r["body"] == body and r["top"] == top and r["stack_mm"] == stack:
            return r
    raise KeyError((N, body, top, stack))


NOTE_SIM = ("Pointing: gravity gradient + drag (NRLMSIS 2.1 nominal, Cd 2.2, flat boxes, open-lattice pantograph) + residual dipole "
            f"{PARAMS['residual_dipole_Am2'][0]:g} A·m² in the IGRF-14 field + "
            "magnetorquer PD (0.2 A·m², kp 2n, kd 4n).\nStarts deployed, 21° off vertical (Euler 10°, 15°, 195°), 0.05 °/s; scored over orbits 3 to 8; "
            "each point is one deterministic run per yaw orientation (scissor plane face-on and edge-on to the flow), averaged.")

# ---------------------------------------------------------------- fig 1: parameter table
rows = [(k, v[0], v[1], v[2]) for k, v in PARAMS.items()]
rows += [("swept: stages N", SWEEP["stages"], "study", "step 1"),
         ("swept: main body mass (kg)", SWEEP["main_body_kg"], "study", "step 2"),
         ("swept: top section mass (kg)", SWEEP["top_kg"], "study", "step 2"),
         ("swept: stack thickness (mm)", SWEEP["stack_mm"], "study", "step 2, link thickness = (stack - 1) / 2"),
         ("swept: altitude (km)", SWEEP["alt_km"], "study", "every step")]
fig, ax = plt.subplots(figsize=(11.5, 0.27 * len(rows) + 0.9))
ax.axis("off")
y = 1.0
dy = 1.0 / (len(rows) + 1)
for x, h in ((0.0, "parameter"), (0.26, "value"), (0.55, "source"), (0.63, "note")):
    ax.text(x, y, h, fontsize=9, fontweight="bold", color=INK, va="top", transform=ax.transAxes)
for i, (k, v, s, n) in enumerate(rows):
    yy = y - (i + 1) * dy
    if i % 2 == 0:
        ax.add_patch(plt.Rectangle((-0.005, yy - dy * 0.8), 1.0, dy, color="#f3f4f6", transform=ax.transAxes, lw=0))
    ax.text(0.0, yy, k.replace("_", " "), fontsize=8.2, color=INK, va="top", transform=ax.transAxes)
    ax.text(0.26, yy, str(v), fontsize=8.2, color=INK, va="top", transform=ax.transAxes)
    ax.text(0.55, yy, s, fontsize=8.2, color=SRC_C.get(s, INK), fontweight="bold", va="top", transform=ax.transAxes)
    ax.text(0.63, yy, n, fontsize=8.0, color=MUTED, va="top", transform=ax.transAxes)
ax.set_title("Every input to the side-pocket pantograph study and where it came from", loc="left")
fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.03)
save(fig, "sidepg_fig0_parameters.png",
     "team = given by the boom team; spec = CubeSat Design Specification Rev 14.1; prior = carried over from the requirements doc / earlier studies; "
     "assumed = placeholder chosen for this study, replace with the real value.", y=0.02)

# ---------------------------------------------------------------- fig 2: stage count
sa = yaw_avg(stages["rows"], ("N", "alt"))
Ns = SWEEP["stages"]
rise = {N: st(N, *NOM.values())["rise_m"] for N in Ns}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.0, 4.2), gridspec_kw={"wspace": 0.28})
bal_path = RES / "side_pantograph_stages_b2.5_t0.6.json"
sb = yaw_avg(json.load(open(bal_path))["rows"], ("N", "alt")) if bal_path.exists() else None
for alt in SWEEP["alt_km"]:
    ys = [sa[(N, alt)]["tilt_rms"] for N in Ns]
    a1.plot(Ns, ys, "--", marker="o", color=ALT_C[alt], lw=1.2, ms=3.5, alpha=0.7,
            label=f"{alt} km, top 0.4 kg (CM below drag center)")
    if sb:
        a1.plot(Ns, [sb[(N, alt)]["tilt_rms"] for N in Ns], "-o", color=ALT_C[alt], lw=2.2, ms=5,
                label=f"{alt} km, top 0.6 kg (CM level with drag center at N=12)")
a1.axhline(10, color=LIMIT, ls="--", lw=1.2); a1.text(Ns[0], 11.0, "10° requirement", color=LIMIT, fontsize=8, ha="left")
a1.set_yscale("log"); a1.set_ylim(0.3, 100)
a1.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100], ["0.5", "1", "2", "5", "10", "20", "50", "100"])
a1.set_xlabel("pantograph stages N"); a1.set_ylabel("RMS boom tilt off vertical (deg, log)")
a1.set_xticks(Ns, [f"{N}\n{rise[N]:.2f} m" for N in Ns])
a1.set_title("Pointing vs stage count\n(tick labels: N and how far the top section rises)", loc="left")
style(a1); a1.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
for stack, c in zip((2, 6, 10), (CAT[3], CAT[0], CAT[4])):
    a2.plot(Ns, [st(N, 2.5, 0.4, stack)["max_tip_load_stowed_N"] for N in Ns], "-o", color=c, lw=2, ms=5, label=f"{stack} mm stack: linkage capacity")
for top, ls in ((0.2, ":"), (0.4, "--"), (0.6, "-.")):
    need = GROUND * top * G0
    a2.axhline(need, color=LIMIT, ls=ls, lw=1.2)
    a2.text(Ns[-1], need * 1.08, f"needed to lift a {top} kg top in 1 g (x{GROUND})", color=LIMIT, fontsize=7.8, ha="right")
a2.set_yscale("log"); a2.set_ylim(0.05, 30)
a2.set_xticks(Ns)
a2.set_xlabel("pantograph stages N"); a2.set_ylabel("weight the stowed linkage can lift (N)")
a2.set_title("Ground deployment in 1 g:\nmore stages = weaker start of stroke", loc="left")
style(a2); a2.legend(frameon=False, fontsize=8, loc="lower left")
save(fig, "sidepg_fig1_stage_count.png",
     NOTE_SIM + "\nLeft: main body 2.5 kg, 6 mm stack; dashed top 0.4 kg, solid top 0.6 kg (CM level with the drag center at 12 stages). At 510 to 590 km drag is weak, so longer booms keep improving pointing (at 400 km, v0.3, the curves rose again past 12 stages). Right (top 0.4 kg): first-order link stress, pin shear, bearing and buckling with FOS 2 "
     "at the stowed angle, which fills the 200 mm pocket;\nin orbit the linkage only carries the small inertial load, so this limit is about ground testing without an offload rig.", y=-0.17)

# ---------------------------------------------------------------- fig 3+: grid
if grid is not None:
    Ng = grid["rows"][0]["N"]
    ga = yaw_avg(grid["rows"], ("alt", "body", "top", "stack_mm"))
    bodies, tops, stacks = SWEEP["main_body_kg"], SWEEP["top_kg"], SWEEP["stack_mm"]
    cmap = LinearSegmentedColormap.from_list("t", ["#1baf7a", "#f2e7a0", "#eb6834", "#7a1f12"])
    alts = [a for a in SWEEP["alt_km"] if any(k[0] == a for k in ga)]

    def heat(stack, fname, title):
        fig, axs = plt.subplots(1, len(alts), figsize=(4.0 * len(alts), 3.9), gridspec_kw={"wspace": 0.12})
        axs = np.atleast_1d(axs)
        for ax, alt in zip(axs, alts):
            M = np.full((len(tops), len(bodies)), np.nan)
            for i, tp in enumerate(tops):
                for j, b in enumerate(bodies):
                    r = ga.get((alt, b, tp, stack))
                    if r:
                        M[i, j] = r["tilt_rms"]
            im = ax.imshow(np.log10(np.clip(M, 0.5, 90)), cmap=cmap, vmin=np.log10(0.5), vmax=np.log10(60), origin="lower", aspect="auto")
            for i, tp in enumerate(tops):
                for j, b in enumerate(bodies):
                    r = ga.get((alt, b, tp, stack))
                    if not r:
                        continue
                    tot = st(Ng, b, tp, stack)["total_kg"]
                    dz = DZ[(b, tp, stack)]
                    txt = f"{r['tilt_rms']:.1f}°  {r['frac10']*100:.0f}%\n{dz*100:+.0f} cm"
                    ax.text(j, i, txt, ha="center", va="center", fontsize=6.9, color="white" if r["tilt_rms"] > 15 else INK)
                    if tot > 4.0:
                        ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, hatch="////", ec="#444", lw=0))
            ax.set_xticks(range(len(bodies)), [f"{b}" for b in bodies]); ax.set_yticks(range(len(tops)), [f"{t}" for t in tops])
            ax.set_xlabel("main body mass (kg)")
            if ax is axs[0]:
                ax.set_ylabel("top section mass (kg)")
            ax.set_title(f"{alt} km", loc="left")
        fig.suptitle(title, x=0.01, ha="left", fontsize=10.5, y=1.02)
        save(fig, fname, NOTE_SIM + f"\n{Ng} stages (rise {static_rise:.2f} m). Cell text: RMS tilt, and % of time within 10°. "
             "Hatched: total mass over 4.0 kg (CDS 2.2.10).\n"
             "Bottom line in each cell: height of the deployed CM above the drag center of pressure (side view). Best cells sit at about 0 to +4 cm.", y=-0.02)

    static_rise = st(Ng, *NOM.values())["rise_m"]
    DZ = {(b, tp, s_): drag_balance(Ng, b, tp, s_)["dz_m"] for b in bodies for tp in tops for s_ in stacks}
    heat(6, "sidepg_fig2_body_vs_top_6mm.png", f"Body mass vs top-section mass, {Ng} stages, 6 mm stack")

    # thickness
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.0, 4.0), gridspec_kw={"wspace": 0.28})
    for alt in alts:
        for tp, ls in ((0.2, ":"), (0.4, "--"), (0.6, "-")):
            ys = [ga[(alt, 2.5, tp, s)]["tilt_rms"] if (alt, 2.5, tp, s) in ga else np.nan for s in stacks]
            a1.plot(stacks, ys, ls, marker="o", color=ALT_C[alt], lw=1.8, ms=4, label=f"{alt} km, top {tp} kg")
    a1.axhline(10, color=LIMIT, ls="--", lw=1.2)
    a1.set_yscale("log"); a1.set_ylim(0.2, 100); a1.set_yticks([0.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"])
    a1.set_xlabel("pantograph stack thickness (mm)"); a1.set_ylabel("RMS boom tilt (deg, log)")
    a1.set_title("Thickness moves pointing less than the masses do\n(main body 2.5 kg)", loc="left")
    style(a1); a1.legend(frameon=False, fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16))
    cap = [st(Ng, 2.5, 0.4, s)["max_tip_load_stowed_N"] for s in stacks]
    a2.plot(stacks, cap, "-o", color=CAT[0], lw=2, ms=5, label="stowed linkage capacity (N)")
    for tp, ls in zip(tops, (":", "--", "-.", (0, (1, 3)))):
        a2.axhline(GROUND * tp * G0, color=LIMIT, ls=ls, lw=1.1)
        a2.text(stacks[0], GROUND * tp * G0 * 1.04, f"lift {tp} kg top in 1 g", color=LIMIT, fontsize=7.5)
    tw = a2.twinx()
    tw.plot(stacks, [st(Ng, 2.5, 0.4, s)["pantograph_kg"] * 1e3 for s in stacks], "-s", color=CAT[3], lw=1.6, ms=4, label="pantograph mass (g)")
    tw.set_ylabel("pantograph mass (g)", color=CAT[3]); tw.spines["top"].set_visible(False)
    a2.set_xlabel("pantograph stack thickness (mm)"); a2.set_ylabel("force (N)")
    a2.set_title("Thickness buys ground strength\nuntil the 2 mm base pin limits it", loc="left")
    style(a2); a2.set_ylim(0, 13)
    h1, l1 = a2.get_legend_handles_labels(); h2, l2 = tw.get_legend_handles_labels()
    a2.legend(h1 + h2, l1 + l2, frameon=False, fontsize=8, loc="center right", bbox_to_anchor=(1.0, 0.62))
    save(fig, "sidepg_fig3_thickness.png", NOTE_SIM + f"\n{Ng} stages. Right panel: link thickness = (stack - 1 mm) / 2, Al6061, FOS 2, "
         "2 mm pins; above about 8 mm the base pin in shear sets the limit, not the links.", y=-0.2)

    # mass budget
    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    for tp, c in zip(tops, CAT):
        ax.plot(bodies, [st(Ng, b, tp, 6)["total_kg"] for b in bodies], "-o", color=c, lw=2, ms=5, label=f"top {tp} kg")
    ax.axhline(4.0, color=LIMIT, ls="--", lw=1.2); ax.text(bodies[-1], 3.93, "CDS 2U limit 4.0 kg", color=LIMIT, fontsize=8, ha="right", va="top")
    ax.set_xlabel("main body mass (kg)"); ax.set_ylabel("total satellite mass (kg)")
    ax.set_title(f"Mass budget ({Ng} stages, 6 mm stack)", loc="left")
    style(ax); ax.legend(frameon=False, fontsize=8, loc="lower right")
    sN = [r for r in static if r["N"] == Ng]
    cgx = max(abs(r["stow_cg_cm"][0]) for r in sN); cgz = max(abs(r["stow_cg_cm"][2]) for r in sN)
    save(fig, "sidepg_fig4_mass_budget.png", "Total = main body + top section + pantograph (links and pins). Stowed CG stays within "
         f"{cgx:.1f} cm of center in X/Y and {cgz:.1f} cm in Z\nfor every swept case (CDS 2.2.11 limits 2 / 2 / 4.5 cm), with the main body's own CG assumed at its geometric center.")
    # drag balance collapse
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    for alt in alts:
        xs, ys = [], []
        for (a_, b, tp, s_), r in ga.items():
            if a_ == alt:
                xs.append(DZ[(b, tp, s_)] * 100); ys.append(r["tilt_rms"])
        ax.scatter(xs, ys, s=16, color=ALT_C[alt], alpha=0.75, lw=0, label=f"{alt} km")
    ax.axhline(10, color=LIMIT, ls="--", lw=1.2)
    ax.axvspan(0, 4, color=CAT[2], alpha=0.10, lw=0); ax.text(2, 70, "aim here", ha="center", fontsize=8.5, color=CAT[2])
    ax.set_yscale("log"); ax.set_ylim(0.2, 100); ax.set_yticks([0.5, 1, 2, 5, 10, 20, 50], ["0.5", "1", "2", "5", "10", "20", "50"])
    ax.set_xlabel("deployed CM height above the drag center of pressure (cm)")
    ax.set_ylabel("RMS boom tilt (deg, log)")
    ax.set_title(f"Pointing vs where the CM sits relative to the drag center ({' and '.join(str(a) for a in alts)} km)", loc="left")
    style(ax); ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    save(fig, "sidepg_fig5_drag_balance.png", NOTE_SIM + f"\nAll {len(ga)} grid points ({Ng} stages; {grid.get('note', 'every body mass, top mass and stack thickness')}). "
         "Center of pressure = area-weighted height of the main body, open pantograph and top section seen from the side.\n"
         "At 510 to 590 km drag is weak: a CM from about -5 to +10 cm stays under 10 deg, and the residual dipole sets the floor (3 to 5 deg at 0.01 A·m²). "
         "At 400 km (v0.3) the 0 to +4 cm band mattered much more.", y=-0.03)
print("ok")
