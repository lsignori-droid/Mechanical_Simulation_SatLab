"""Plots for the side-plate boom study (results/side_boom.json, results/side_boom_width.json)."""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES, FIG = HERE / "results", HERE / "figures"
FIG.mkdir(exist_ok=True)
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
INK, MUTED, GRID, LIMIT = "#1f2328", "#6b6f76", "#dde1e5", "#9a5a00"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
NOTE = ("Side-plate boom: 0.40 kg top section pushed up 18 cm, 20 x 10 x 1 cm plate (0.15 kg, hollow), 2.0 kg lower body. "
        "Gravity gradient, drag (NRLMSIS nominal, flat boxes, no shadowing),\nresidual dipole 1e-3 A·m², magnetorquer PD (0.2 A·m², stable low gains). "
        "One release per bar: 15° off vertical, 0.05 °/s tumble. Scored from 3 orbits after deployment to 8 orbits.")


def style(ax):
    ax.grid(True, color=GRID, lw=0.7); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def save(fig, name, note, y=-0.03):
    fig.text(0.01, y, note, fontsize=7.6, color=MUTED, ha="left", va="top")
    fig.savefig(FIG / name, dpi=180, bbox_inches="tight"); plt.close(fig)


main = json.load(open(RES / "side_boom.json"))
wid = json.load(open(RES / "side_boom_width.json"))
runs_w = wid["runs"]


def pick(alt, deployed, mtq, yaw=0.0, **kw):
    for r in main:
        if r["alt"] == alt and r["yaw"] == yaw and r["deployed"] == deployed and r["mtq"] == mtq and \
                all(r.get(k) == v for k, v in kw.items()) and not any(k in r for k in ("case", "plate_w") if k not in kw):
            return r
    return None


def pick_w(alt, w, cap=0.40):
    for r in runs_w:
        if r["alt"] == alt and abs(r.get("plate_w", 0.1) - w) < 1e-9 and abs(r.get("cap", 0.4) - cap) < 1e-9:
            return r
    return None


# ---- fig 1: pointing by altitude and configuration
alts = [400, 500, 600]
series = [("stowed, no magnetorquer", lambda a: pick(a, False, False)),
          ("stowed + magnetorquer", lambda a: pick(a, False, True)),
          ("deployed 10 cm plate, no magnetorquer", lambda a: pick(a, True, False)),
          ("deployed 10 cm plate + magnetorquer", lambda a: pick(a, True, True)),
          ("deployed 2 cm rail + magnetorquer", lambda a: pick_w(a, 0.02))]
fig, ax = plt.subplots(figsize=(9.0, 4.2))
w = 0.16
for i, (lab, f) in enumerate(series):
    xs, ys, fr = [], [], []
    for j, a in enumerate(alts):
        r = f(a)
        if r is None:
            continue
        xs.append(j + (i - 2) * w); ys.append(r["tilt_rms_deg"]); fr.append(r["pointing_fraction"])
    ax.bar(xs, ys, width=w - 0.02, color=CAT[i], label=lab)
    for x_, y_, f_ in zip(xs, ys, fr):
        ax.text(x_, y_ + 1.2, f"{f_*100:.0f}%", ha="center", fontsize=7.2, color=INK)
ax.axhline(10, color=LIMIT, ls="--", lw=1.2)
ax.set_xticks(range(len(alts)), [f"{a} km" for a in alts])
ax.set_ylabel("RMS boom tilt off vertical (deg)"); ax.set_ylim(0, 90)
ax.set_title("Which setup keeps the bottom pointed at Earth? (labels: % of time within 10°)", loc="left")
style(ax); ax.grid(axis="x", visible=False)
ax.legend(frameon=False, fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.09))
save(fig, "side_fig1_pointing_by_altitude.png", NOTE, y=-0.12)

# ---- fig 2: plate width
fig, ax = plt.subplots(figsize=(7.2, 4.0))
for c, a in zip(CAT, (500, 600)):
    ws = [0.01, 0.02, 0.05, 0.10]
    ys = []
    for wv in ws:
        r = pick_w(a, wv) if wv < 0.1 else pick(a, True, True)
        ys.append(r["tilt_rms_deg"] if r else np.nan)
    ax.plot([x * 100 for x in ws], ys, "-o", color=c, lw=2, ms=6, label=f"{a} km, deployed + magnetorquer")
    st = pick(a, False, True)
    ax.axhline(st["tilt_rms_deg"], color=c, ls=":", lw=1.3)
    ax.text(10.4, st["tilt_rms_deg"] + 0.6, f"stowed, {a} km", color=c, fontsize=8, va="bottom")
ax.axhline(10, color=LIMIT, ls="--", lw=1.2)
ax.set_xlabel("boom plate width facing the flow (cm)"); ax.set_ylabel("RMS boom tilt (deg)")
ax.set_xlim(0, 12.5); ax.set_ylim(0, 35)
ax.set_title("A 10 cm wide plate is a drag sail; a 1 to 2 cm rail works better", loc="left")
style(ax); ax.legend(frameon=False, fontsize=8.3, loc="upper left")
save(fig, "side_fig2_plate_width.png", NOTE)

# ---- fig 3: time history at 500 km
fig, ax = plt.subplots(figsize=(9.0, 3.8))
for c, lab, r in ((CAT[1], "stowed + magnetorquer", pick(500, False, True)),
                  (CAT[3], "deployed 10 cm plate + magnetorquer", pick(500, True, True)),
                  (CAT[4], "deployed 2 cm rail + magnetorquer", pick_w(500, 0.02))):
    ax.plot(r["t_orbits"], r["tilt_deg"], color=c, lw=1.4, label=lab)
ax.axvspan(600 / 5553.6, 660 / 5553.6, color=MUTED, alpha=0.3, lw=0)
ax.axhline(10, color=LIMIT, ls="--", lw=1.2)
ax.set_xlabel("time (orbits)"); ax.set_ylabel("boom tilt off vertical (deg)"); ax.set_ylim(0, 90)
ax.set_title("500 km: same start, three setups (deployment at 0.1 orbit)", loc="left")
style(ax); ax.legend(frameon=False, fontsize=8.3, loc="upper right")
save(fig, "side_fig3_time_history_500km.png", NOTE)

# ---- fig 4: torque budget at 500 km
b = wid["budget"]
n = np.sqrt(3.986e14 / (6378.137e3 + 500e3) ** 3)
I_dep = 0.0414
mtq_stable = I_dep * (2 * n) ** 2 * np.radians(10) * (2 / 3)
rows = [("gravity gradient restoring at 10°, stowed", b["500|stowed"]["gg"], CAT[0]),
        ("gravity gradient restoring at 10°, deployed 18 cm", b["500|deployed, 10 cm plate"]["gg"], CAT[0]),
        ("drag, stowed", b["500|stowed"]["aero"], CAT[1]),
        ("drag, deployed 10 cm plate", b["500|deployed, 10 cm plate"]["aero"], CAT[1]),
        ("drag, deployed 2 cm rail", b["500|deployed, 2 cm rail"]["aero"], CAT[1]),
        ("residual magnetic dipole 1e-3 A·m²", b["500|stowed"]["residual_dipole"], CAT[3]),
        ("magnetorquer, stable gains, at 10° error", mtq_stable, CAT[2]),
        ("magnetorquer maximum (0.2 A·m² × 30 µT)", 0.2 * 3e-5, CAT[2])]
fig, ax = plt.subplots(figsize=(8.6, 4.0))
ys = np.arange(len(rows))[::-1]
for y_, (lab, v, c) in zip(ys, rows):
    ax.barh(y_, v, color=c, height=0.62)
    ax.text(v * 1.15, y_, f"{v:.1e}", va="center", fontsize=8, color=INK)
ax.set_yticks(ys, [r[0] for r in rows]); ax.set_xscale("log"); ax.set_xlim(1e-10, 3e-5)
ax.set_xlabel("torque (N·m), log scale")
ax.set_title("500 km torque budget: what pushes the boom and what holds it", loc="left")
style(ax); ax.grid(axis="y", visible=False)
save(fig, "side_fig4_torque_budget_500km.png",
     "Aligned boom-up attitude, plate face-on to the flow, NRLMSIS nominal. 'Stable gains' = the proportional gain at which the magnetorquer loop stays stable\n"
     "(about 2x orbit rate); higher gains made the loop oscillate in testing, so most of the 0.2 A·m² capacity cannot be used for pointing.")
print("ok")
