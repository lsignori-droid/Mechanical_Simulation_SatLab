"""Plots for the boom vibration study (results/boom_vibration_*.json)."""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
FIG.mkdir(exist_ok=True)
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#4a3aa7"]
INK, MUTED, GRID, LIMIT = "#1f2328", "#6b6f76", "#dde1e5", "#9a5a00"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
ALT_C = {400: CAT[1], 500: CAT[0], 600: CAT[2]}


def style(ax):
    ax.grid(True, color=GRID, lw=0.7); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def save(fig, name, note, y=-0.03):
    fig.text(0.01, y, note, fontsize=7.6, color=MUTED, ha="left", va="top")
    fig.savefig(FIG / name, dpi=180, bbox_inches="tight"); plt.close(fig)


md = json.load(open(RES / "boom_vibration_modes.json"))
sw = json.load(open(RES / "boom_vibration_sweeps.json"))
fr = json.load(open(RES / "boom_vibration_frf.json"))
rec, thick = md["designs"]["recommended"], md["designs"]["8mm"]
DESC = {"recommended": "12 stages, 4 mm stack, 2.5 kg body, 0.6 kg top", "8mm": "12 stages, 8 mm stack, 2.5 kg body, 0.8 kg top"}
BASE = ("Finite-element linkage model: every link a 3D beam (Al6061, 6 mm wide), pins as springs that turn freely about the pin axis, "
        "tight-fit rocking stiffness, root slider locked by the actuator.")

# ---------------------------------------------------------------- fig 1: mode shapes
fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True, gridspec_kw={"wspace": 0.08})
def centerline(z, u, nb=48):
    """Average the two sides of the scissor at each height: the boom's centerline deflection."""
    edges = np.linspace(z.min(), z.max() + 1e-9, nb + 1)
    k = np.digitize(z, edges) - 1
    zc = np.array([z[k == i].mean() for i in range(nb) if np.any(k == i)])
    uc = np.array([u[k == i].mean() for i in range(nb) if np.any(k == i)])
    return zc, uc


for k, sh in enumerate(rec["free_shapes"][:5]):
    z0 = np.array(sh["z"])
    z, uo = centerline(z0, np.array(sh["out_of_plane"])); _, ui = centerline(z0, np.array(sh["in_plane"]))
    s = max(np.max(np.abs(uo)), np.max(np.abs(ui)), 1e-12)
    lab = f"{rec['free'][k]['f_hz']:.2f} Hz  {rec['free'][k]['label']}"
    axs[0].plot(uo / s, z, color=CAT[k], lw=1.6, label=lab)
    axs[1].plot(ui / s, z, color=CAT[k], lw=1.6)
for ax, t in zip(axs, ("out of plane (along the pin axis)", "in plane (across the boom)")):
    ax.axvline(0, color=MUTED, lw=0.8); ax.set_xlim(-1.1, 1.1); ax.set_xlabel(f"normalized deflection, {t}"); style(ax)
axs[0].set_ylabel("height in the satellite frame (m)")
axs[0].set_title("First five modes in orbit (free-free), recommended design", loc="left")
axs[0].legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(1.05, -0.14), ncol=3)
save(fig, "vib_fig1_mode_shapes.png", BASE + "\n" + DESC["recommended"] + ". Each mode scaled to its own largest deflection. "
     "Boom centerline (both sides of the scissor averaged); torsion shows as little centerline motion.\nThe pocket floor is at -0.11 m and the top section at about 1.04 m; the main body hangs below and swings opposite to the boom.", y=-0.2)

# ---------------------------------------------------------------- fig 2: frequency map
fig, ax = plt.subplots(figsize=(10.5, 4.8))
n = 1 / (2 * np.pi) * np.sqrt(3.986e14 / (6878.137e3) ** 3)
rows = [
    ("Orbit and environment", [(n, "orbit rate"), (2 * n, "Earth field, 2 per orbit")], CAT[3]),
    ("Attitude motion", [(rec["f_pitch_hz"], "pitch libration")] + [(f, "roll/yaw") for f in rec["f_rollyaw_hz"] if f > 0] +
     [(2 * n, "magnetorquer loop")], CAT[1]),
    ("Deployment", [(1 / (2 * 5677), "2-orbit deployment")], CAT[4]),
    ("Magnetorquer commands", [(1.0, "1 Hz command update")], CAT[5]),
    ("Boom, in orbit: 4 mm stack", [(m["f_hz"], m["label"]) for m in rec["free"][:6]], CAT[0]),
    ("Boom, in orbit: 8 mm stack", [(m["f_hz"], m["label"]) for m in thick["free"][:6]], CAT[0]),
    ("Boom, clamped on the ground: 4 mm", [(m["f_hz"], m["label"]) for m in rec["cantilever"][:6]], CAT[2]),
]
for i, (name, pts, c) in enumerate(rows):
    y = len(rows) - 1 - i
    for j, (f, lab) in enumerate(pts):
        ax.plot([f, f], [y - 0.28, y + 0.28], color=c, lw=2.2, solid_capstyle="round")
        if i < 4 or j == 0:
            up = (j % 2 == 0)
            ax.text(f, y + (0.34 if up else -0.36), lab, fontsize=7.0, color=INK, ha="center", va="bottom" if up else "top")
ax.axvline(rec["STR05_required_hz"], color=LIMIT, ls="--", lw=1.3)
ax.text(rec["STR05_required_hz"] * 1.12, len(rows) - 0.55, f"STR-05: boom modes must be above {rec['STR05_required_hz']:.3f} Hz\n(10 x the faster of libration and deployment)",
        color=LIMIT, fontsize=7.8, va="top")
f_att = max(2 * n, rec["f_pitch_hz"], *rec["f_rollyaw_hz"])
f_boom = rec["free"][0]["f_hz"]
ax.axvspan(f_att, f_boom, color="#e9f5ee", lw=0, zorder=0)
gap_dec = np.log10(f_boom / f_att)
ax.set_xscale("log"); ax.set_xlim(5e-5, 80)
ax.set_yticks(range(len(rows)), [r[0] for r in rows][::-1]); ax.set_ylim(-0.6, len(rows) - 0.2)
ax.set_xlabel("frequency (Hz), log scale")
ax.set_title("Where the boom's vibration sits relative to everything that can shake it", loc="left")
style(ax); ax.grid(axis="y", visible=False)
save(fig, "vib_fig2_frequency_map.png", BASE + f"\nGreen band: {gap_dec:.1f} decades between the fastest attitude motion and the slowest in-orbit boom mode (4 mm stack). "
     "Attitude lines at 500 km. Thermal snap at eclipse entry and exit (a known cause\nof boom ringing on gravity-gradient satellites) is a sudden step, so it reaches all boom modes; it is not modeled yet.", y=-0.04)

# ---------------------------------------------------------------- fig 3: sweeps
fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.0), gridspec_kw={"wspace": 0.3})
st = sw["stack"]
x = [r["stack_mm"] for r in st]
for key, lab, c, ls in (("free_oop", "in orbit: out-of-plane bending", CAT[0], "-"), ("free_tor", "in orbit: torsion", CAT[4], "-"),
                        ("cant_oop", "clamped: out-of-plane bending", CAT[0], "--"), ("cant_ip", "clamped: in-plane bending", CAT[1], "--")):
    axs[0].plot(x, [r[key] for r in st], ls, marker="o", ms=4, color=c, lw=1.8, label=lab)
axs[0].set_xlabel("stack thickness (mm)"); axs[0].set_title("Stack thickness (12 stages)", loc="left")
for data, c, lab in ((sw["fit"], CAT[0], "4 mm stack"), (sw["fit_8mm"], CAT[1], "8 mm stack")):
    xs = [r["fit"] for r in data]
    axs[1].plot(xs, [r["free_oop"] for r in data], "-o", ms=4, color=c, lw=1.8, label=f"{lab}, in orbit")
    axs[1].plot(xs, [r["cant_oop"] for r in data], "--o", ms=4, color=c, lw=1.4, label=f"{lab}, clamped")
axs[1].set_xscale("log"); axs[1].axvline(1, color=MUTED, lw=0.8)
axs[1].text(1.1, 0.03, "tight fit", fontsize=7.6, color=MUTED)
axs[1].set_xlabel("pin rocking stiffness, multiple of the tight-fit value"); axs[1].set_title("How well the pins are clamped", loc="left")
sg = sw["stages"]
xs = [r["stages"] for r in sg]
for key, lab, c, ls in (("free_oop", "in orbit: out-of-plane", CAT[0], "-"), ("cant_oop", "clamped: out-of-plane", CAT[0], "--"), ("cant_ip", "clamped: in-plane", CAT[1], "--")):
    axs[2].plot(xs, [r[key] for r in sg], ls, marker="o", ms=4, color=c, lw=1.8, label=lab)
axs[2].set_xlabel("stages"); axs[2].set_title("Stage count (4 mm stack)", loc="left")
for ax in axs:
    ax.set_yscale("log"); ax.set_ylim(0.002, 30); ax.axhline(rec["STR05_required_hz"], color=LIMIT, ls="--", lw=1.1); style(ax)
    ax.legend(frameon=False, fontsize=7.4, loc="upper left")
axs[0].set_ylabel("first frequency of each kind (Hz)")
axs[0].text(2, rec["STR05_required_hz"] * 1.25, "STR-05 limit", color=LIMIT, fontsize=7.6)
save(fig, "vib_fig3_sweeps.png", BASE + "\nIn orbit = free-free (the main body swings too), clamped = main body held fixed, as on a test stand. "
     "Pin rocking stiffness is the least certain input: loose or unclamped pins make the out-of-plane modes much softer.")

# ---------------------------------------------------------------- fig 4: frequency response
fig, ax = plt.subplots(figsize=(9.6, 4.0))
f = np.array(fr["recommended"]["f_hz"])
for name, c in (("recommended", CAT[0]), ("8mm", CAT[1])):
    for axn, ls in (("y", "-"), ("x", "--")):
        ax.plot(f, np.array(fr[name][f"tip_lateral_per_Nm_{axn}"]) * 1e-6 * 1e3, ls, color=c, lw=1.5,
                label=f"{'4 mm' if name == 'recommended' else '8 mm'} stack, torque about body {axn}")
for fx, lab in ((n, "orbit rate"), (2 * n, "Earth field"), (1.0, "1 Hz command update")):
    ax.axvline(fx, color=CAT[3], lw=1.0, ls=":")
    ax.text(fx * 1.1, 2e-8, lab, rotation=90, fontsize=7.4, color=INK, va="bottom")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-4, 100); ax.set_ylim(1e-8, 1)
ax.set_xlabel("frequency of a sinusoidal torque on the main body (Hz)"); ax.set_ylabel("top-section sideways motion (mm per µN·m)")
ax.set_title("Response of the boom tip to a torque on the main body", loc="left")
style(ax); ax.legend(frameon=False, fontsize=7.8, loc="upper right")
ts = fr["recommended"]["torque_step"]
save(fig, "vib_fig4_frf.png", BASE + "\nBelow the first mode the boom just lags the turning spacecraft by a fixed bend per unit torque (flat line); the peaks are the boom modes "
     f"(damping 0.5%). A 1 Hz magnetorquer update sits next to the 4 mm boom's\nfirst mode, so keep command and PWM rates away from 0.5 to 3 Hz. A sudden step of the full magnetorquer torque (0.2 A·m² in 30 µT) "
     f"rings the top section by at most {max(v['tip_peak_m'] for v in ts.values()) * 1e6:.0f} µm on the 4 mm boom.")

# ---------------------------------------------------------------- fig 5: latch shock
lt_path = RES / "boom_vibration_latch.json"
if lt_path.exists():
    lt = json.load(open(lt_path))
    names = [k for k in ("recommended", "8mm") if k in lt]
    fig, axs = plt.subplots(2, len(names), figsize=(11.5, 5.9), gridspec_kw={"hspace": 0.42, "wspace": 0.22}, squeeze=False)
    for j, name in enumerate(names):
        r = lt[name]; t = np.array(r["t"])
        axs[0, j].plot(t, np.array(r["tip_oop_m"]) * 1e3, color=CAT[0], lw=0.9, label="out of plane")
        axs[0, j].plot(t, np.array(r["tip_ip_m"]) * 1e3, color=CAT[1], lw=0.9, label="in plane")
        axs[0, j].set_title(f"{DESC[name]}\npeak {r['tip_peak_m'] * 1e3:.1f} mm, down to 10% after {r['decay_to_10pct_s']:.0f} s", loc="left", fontsize=9.2)
        axs[1, j].plot(t, r["tilt_flex_deg"], color=CAT[0], lw=1.4, label="flexible boom")
        axs[1, j].plot(t, r["tilt_rigid_deg"], color=MUTED, lw=1.2, ls="--", label="rigid boom")
        axs[1, j].set_xlabel("time after the latch catches (s)"); axs[0, j].set_xlim(0, 60); axs[0, j].set_xlabel("time, first 60 s (s)")
        for ax in axs[:, j]:
            style(ax)
        axs[0, j].legend(frameon=False, fontsize=7.8, loc="upper right"); axs[1, j].legend(frameon=False, fontsize=7.8, loc="upper right")
    axs[0, 0].set_ylabel("top-section deflection (mm)"); axs[1, 0].set_ylabel("boom tilt off vertical (deg)")
    save(fig, "vib_fig5_latch.png", BASE + f"\nThe latch stops a deployment whose top section was still moving out at {lt['v_tip_mps'] * 100:.0f} cm/s; deflections scale "
         f"linearly with that speed. {lt['alt_km']:.0f} km, gravity gradient, drag, magnetorquer on, boom started upright.\nCoupled hybrid-coordinate "
         "simulation with the first 6 modes; the rigid run gets the same angular momentum from the latch. Top row: first 60 s; bottom row: 15 minutes.", y=-0.01)

# ---------------------------------------------------------------- fig 6: ground handling and free-play
fig, axs = plt.subplots(1, 3, figsize=(12.5, 3.9), gridspec_kw={"wspace": 0.32})
x = [r["stack_mm"] for r in st]
L = rec["boom_length_m"]
axs[0].plot(x, [r["sag_oop_m"] for r in st], "-o", ms=4, color=CAT[0], lw=1.8)
axs[0].axhline(0.1 * L, color=LIMIT, ls="--", lw=1.1); axs[0].text(2, 0.1 * L * 1.25, "10% of the boom length", color=LIMIT, fontsize=7.6)
axs[0].set_yscale("log"); axs[0].set_xlabel("stack thickness (mm)"); axs[0].set_ylabel("droop of the top section (m, linear estimate)")
axs[0].set_title("Boom held out sideways in 1 g", loc="left"); style(axs[0])
cl = sw["clearance"]
for s_, c in ((4, CAT[0]), (8, CAT[1])):
    rr = [r for r in cl if r["stack_mm"] == s_]
    cx = [r["clearance_um"] for r in rr]
    axs[1].plot(cx, [r["out_of_plane_m_rss"] * 1e3 for r in rr], "-o", ms=4, color=c, lw=1.8, label=f"{s_} mm stack")
    axs[2].plot(cx, [np.degrees(r["tilt_rad_rss"]) for r in rr], "-o", ms=4, color=c, lw=1.8, label=f"{s_} mm stack")
axs[1].set_ylabel("top section sideways, out of plane (mm)"); axs[2].set_ylabel("top-section tilt (deg)")
axs[1].set_title("Wander from loose pins: position", loc="left"); axs[2].set_title("Wander from loose pins: tilt", loc="left")
for ax in axs[1:]:
    ax.set_xlabel("diametral pin clearance (µm)"); style(ax); ax.legend(frameon=False, fontsize=7.8, loc="upper left"); ax.set_ylim(bottom=0)
save(fig, "vib_fig6_ground_and_play.png", BASE + "\nLeft: main body clamped; above the line the boom folds over instead of drooping, so ground deployment needs an offload rig. "
     "Middle and right: each pin may shift by half its clearance and rock by\nclearance / link thickness; typical value = RSS of independent, uniformly random gaps at all 38 pins. Preloaded pins (spring washers) remove most of this.")

# ---------------------------------------------------------------- fig 7: orbit quasi-static
ob_path = RES / "boom_vibration_orbit.json"
if ob_path.exists():
    ob = json.load(open(ob_path))
    fig, ax = plt.subplots(figsize=(9.0, 3.4))
    for alt in (400, 500, 600):
        r = ob.get(f"recommended|{alt}")
        if r:
            ax.plot(r["t_orbits"], np.hypot(r["tip_oop_um"], r["tip_ip_um"]), color=ALT_C[alt], lw=1.2, label=f"{alt} km (max {r['flex_tip_lateral_max_m'] * 1e6:.0f} µm in the scored window)")
    ax.set_xlabel("time (orbits)"); ax.set_ylabel("top-section deflection (µm)")
    ax.set_title("Steady boom bending in orbit from gravity gradient and drag (4 mm stack)", loc="left")
    style(ax); ax.legend(frameon=False, fontsize=8)
    save(fig, "vib_fig7_orbit_deflection.png", BASE + "\nQuasi-static modal response over 8 orbits with the same start, drag and magnetorquer as the pointing study. "
         "The first orbits include the initial swing.")
print("ok")
