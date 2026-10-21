"""Plots for the boom sizing study. Reads results/*.json, writes figures/*.png."""
from __future__ import annotations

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

CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
INK, MUTED, GRID, LIMIT = "#1f2328", "#6b6f76", "#dde1e5", "#9a5a00"
BLUES = LinearSegmentedColormap.from_list("blues", ["#eef5fd", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9.5, "axes.titlesize": 10.5,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED})
NOTE = "Gravity gradient dynamics only (no drag, no damper). 400 km, 51.6°."


def style(ax):
    ax.grid(True, color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def save(fig, name, note=None, y=-0.02):
    if note:
        fig.text(0.01, y, note, fontsize=7.8, color=MUTED, ha="left", va="top", wrap=True)
    fig.savefig(FIG / name, dpi=180, bbox_inches="tight")
    plt.close(fig)


def load_mc(name):
    p = RES / name
    return json.load(open(p)) if p.exists() else []


def agg(rows, keyf):
    g = defaultdict(list)
    for r in rows:
        g[keyf(r)].append(r)
    return g


static = json.load(open(RES / "static.json"))
boom_of_N = {r["N"]: r["boom_m"] for r in static if abs(r["m"] - 0.3) < 0.03}

# ---------------------------------------------------------------- Monte Carlo grid
mc = load_mc("boom_sizing_mc.json")
if mc:
    g = agg(mc, lambda r: (r["N"], r["m"]))
    Ns = sorted({k[0] for k in g}); ms = sorted({k[1] for k in g})
    cap = np.full((len(ms), len(Ns)), np.nan); f10 = cap.copy(); amp = cap.copy(); nadir = cap.copy(); cnt = cap.copy()
    for (N, m), rs in g.items():
        i, j = ms.index(m), Ns.index(N)
        c = np.array([r["captured"] for r in rs])
        cap[i, j] = c.mean() * 100
        f10[i, j] = np.mean([r["frac10"] for r in rs]) * 100
        a = [r["tilt_max"] for r in rs if r["captured"]]
        amp[i, j] = np.median(a) if a else np.nan
        nadir[i, j] = np.mean([r["equilibrium"] == "tip_nadir" for r in rs if r["captured"]]) * 100 if a else np.nan
        cnt[i, j] = len(rs)
    nsamp = int(np.nanmin(cnt))
    xl = [f"{boom_of_N[N]:.2f}" for N in Ns]

    # Fig 1: capture probability heatmap
    for arr, name, title, cbl in [
        (cap, "fig1_capture_random_release.png", "Random release: chance gravity captures the boom after deployment", "captured (% of random releases)"),
    ]:
        fig, ax = plt.subplots(figsize=(7.4, 4.3))
        im = ax.imshow(arr, origin="lower", aspect="auto", cmap=BLUES, vmin=0, vmax=100)
        for i in range(len(ms)):
            for j in range(len(Ns)):
                v = arr[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8.5,
                            color="white" if v > 55 else INK)
        ax.set_xticks(range(len(Ns)), [f"{x}\n({N} st)" for x, N in zip(xl, Ns)])
        ax.set_yticks(range(len(ms)), [f"{m:.2f}" for m in ms])
        ax.set_xlabel("boom length past the bus face (m), (pantograph stages)")
        ax.set_ylabel("tip mass (kg)")
        ax.set_title(title, loc="left")
        cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label(cbl); cb.outline.set_visible(False)
        for s in ax.spines.values():
            s.set_visible(False)
        save(fig, name, f"{NOTE} Each cell averages {nsamp} random releases: attitude uniform, tumble 0 to 3 °/s, deploy time random over one orbit.\nAcross all cells the boom spent only 2 to 4% of the time within 10° of vertical: without a damper, nothing in this range points well from a random release.", y=-0.07)


# ---------------------------------------------------------------- tumble-rate study
rs_ = load_mc("rate_study_mc.json")
if rs_:
    def key(r):
        att, rate, _ = str(r["k"]).split(":")
        return att, float(rate), r["N"]
    g = agg(rs_, key)
    atts = ["random"]   # the "aligned" runs lost alignment during the random pre-deploy coast; see deploy_speed.py instead
    rates = sorted({k[1] for k in g}); Ns2 = sorted({k[2] for k in g})
    fig, axs = plt.subplots(1, len(atts), figsize=(7.2, 4.0), sharey=True, squeeze=False)
    titles = {"random": "Random release: capture vs boom length at a fixed tumble rate (tip 0.30 kg)"}
    for ax, att in zip(axs[0], atts):
        for c, rate in zip(CAT, rates):
            x = [boom_of_N[N] for N in Ns2]
            y = [np.mean([r["captured"] for r in g[(att, rate, N)]]) * 100 if (att, rate, N) in g else np.nan for N in Ns2]
            ax.plot(x, y, "-o", color=c, lw=2, ms=5.5, label=f"{rate:g} °/s")
        ax.set_title(titles[att], loc="left"); ax.set_xlabel("boom length past the bus face (m)")
        ax.set_ylim(-3, 103); style(ax)
    axs[0][0].set_ylabel("captured (% of releases)")
    axs[0][-1].legend(frameon=False, fontsize=8.5, title="tumble at deployment", title_fontsize=8.5, loc="center right")
    n = min(len(v) for v in g.values())
    save(fig, "fig2_capture_vs_tumble_rate.png", f"{NOTE} {n} releases per point; tumble direction random, magnitude fixed; deploy time random over one orbit.\nWith 12 releases per point each value carries about ±14% sampling noise.")


# ---------------------------------------------------------------- deployment speed
dsp = load_mc("deploy_speed.json")
if dsp:
    fig, axs = plt.subplots(1, 2, figsize=(10.0, 4.0), gridspec_kw={"width_ratios": [1.5, 1]})
    ax = axs[0]
    labels = {(4, 0.3): "0.32 m boom, 0.30 kg tip", (8, 0.5): "0.65 m boom, 0.50 kg tip", (12, 0.3): "0.97 m boom, 0.30 kg tip"}
    for c, key in zip(CAT, labels):
        rows = sorted([r for r in dsp if r["kind"] == "dur" and (r["N"], r["m"]) == key], key=lambda r: r["dur_s"])
        ax.plot([r["dur_s"] / 3600 for r in rows], [r["tilt_max_deg"] for r in rows], "-o", color=c, lw=2, ms=5.5, label=labels[key])
    P = 92.56 / 60
    for k in (1, 2, 3):
        ax.axvline(k * P, color=GRID, lw=1.2, zorder=0)
        ax.text(k * P, 44, f"{k} orbit{'s' if k > 1 else ''}", color=MUTED, fontsize=8, ha="center",
                bbox=dict(fc="white", ec="none", pad=1))
    ax.axhline(10, color=LIMIT, ls="--", lw=1.2)
    ax.set_xlabel("deployment duration (hours)"); ax.set_ylabel("peak tilt after deployment (deg)")
    ax.set_title("Perfect start (vertical, no tumble): deploy slowly", loc="left", fontsize=10)
    ax.set_ylim(0, 47); ax.set_xlim(0, 6.2); style(ax); ax.legend(frameon=False, fontsize=8.3, loc="center right")
    ax = axs[1]
    from collections import defaultdict as dd
    gg = dd(list)
    for r in dsp:
        if r["kind"] == "mc":
            gg[(r["rate"], r["dur_s"])].append(r["captured"])
    rates_ = sorted({k[0] for k in gg}); w = 0.36
    for i, (dur, lab, c) in enumerate(((60, "60 s deploy", CAT[1]), (10800, "3 h deploy", CAT[0]))):
        vals = [np.mean(gg[(rt, dur)]) * 100 for rt in rates_]
        xs = np.arange(len(rates_)) + (i - 0.5) * w
        bars = ax.bar(xs, vals, width=w - 0.04, color=c, label=lab)
        for x_, v in zip(xs, vals):
            ax.text(x_, v + 2, f"{v:.0f}%", ha="center", fontsize=8.5, color=INK)
    ax.set_xticks(range(len(rates_)), [f"{r:g} °/s tumble" for r in rates_])
    ax.set_ylim(0, 100); ax.set_ylabel("captured (% of random releases)")
    ax.set_title("Random release, 0.65 m / 0.50 kg", loc="left", fontsize=10); style(ax); ax.grid(axis="x", visible=False)
    ax.legend(frameon=False, fontsize=8.3, loc="upper right")
    n = len(next(iter(gg.values())))
    save(fig, "fig3_deployment_speed.png", f"{NOTE} Left: deterministic runs. Right: {n} random releases per bar (random attitude, tumble direction and deploy time).\nFast deployment leaves ~30° of swing even from a perfect start: the bus keeps its angular momentum and stops turning with the orbit.")

# ---------------------------------------------------------------- static: drag tilt
sg = agg(static, lambda r: r["m"])
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.9), sharey=True)
for ax, alt in zip(axs, (500, 600)):
    for c, m in zip(CAT, (0.15, 0.30, 0.50, 0.75, 1.0)):
        rows = sorted(sg[m], key=lambda r: r["N"])
        x = [r["boom_m"] for r in rows]
        y = [r[f"drag_{alt}_nominal"] if np.isfinite(r[f"drag_{alt}_nominal"]) else 90 for r in rows]
        ax.plot(x, y, "-", color=c, lw=2, label=f"tip {m:.2f} kg")
    ax.axhline(10, color=LIMIT, ls="--", lw=1.2)
    ax.set_title(f"{alt} km, nominal solar activity", loc="left")
    ax.set_xlabel("boom length past the bus face (m)")
    ax.set_ylim(0, 60); style(ax)
axs[0].set_ylabel("steady tilt from drag (deg)")
axs[1].legend(frameon=False, fontsize=8.5, loc="upper right")
fig.suptitle("Drag pushes the boom off vertical; a heavier tip helps more than a longer boom", x=0.01, ha="left", fontsize=10.5)
save(fig, "fig4_drag_tilt.png", "Screening estimate: fixed projected areas, NRLMSIS 2.1 nominal density (F10.7 150), Cd 2.2, co-rotating atmosphere. Low solar activity is ~10x better, high ~4x worse. Pitch equilibrium (1/2) asin(2T/k), at most 45°; a line leaving the top means drag beats gravity gradient (no equilibrium). Corrected 7 Oct 2026.")

# ---------------------------------------------------------------- static: packaging + capture limit
fig, axs = plt.subplots(1, 2, figsize=(9.2, 3.9))
ax = axs[0]
for c, m in zip(CAT, (0.15, 0.30, 0.50, 0.75, 1.0)):
    rows = sorted(sg[m], key=lambda r: r["N"])
    ax.plot([r["boom_m"] for r in rows], [r["stack_h_m"] * 100 for r in rows], "-", color=c, lw=2, label=f"tip {m:.2f} kg")
ax.axhline(10, color=LIMIT, ls="--", lw=1.2); ax.text(0.22, 10.4, "10 cm allocation (placeholder)", color=LIMIT, fontsize=8)
ax.set_xlabel("boom length past the bus face (m)"); ax.set_ylabel("stowed stack height (cm)")
ax.set_title("Does it fit stowed? (90 mm links, 85° stow)", loc="left"); style(ax)
ax = axs[1]
for c, m in zip(CAT, (0.15, 0.30, 0.50, 0.75, 1.0)):
    rows = sorted(sg[m], key=lambda r: r["N"])
    ax.plot([r["boom_m"] for r in rows], [r["predeploy_limit_degps"] for r in rows], "-", color=c, lw=2, label=f"tip {m:.2f} kg")
ax.set_xlabel("boom length past the bus face (m)"); ax.set_ylabel("max pre-deploy pitch rate (°/s)")
ax.set_title("Tumble the boom can absorb (single-axis upper bound)", loc="left"); style(ax)
ax.legend(frameon=False, fontsize=8.5, loc="upper left")
save(fig, "fig5_packaging_and_tumble_limit.png", "Right: single-axis estimate, inertia ratio x capture rate at 400 km. Packaging: stack = pantograph + tip cube (8500 kg/m³), flush with the +Z face.")
# ---------------------------------------------------------------- design map
Nsg = sorted({r["N"] for r in static}); msg = sorted({r["m"] for r in static})
X = np.array([[next(r["boom_m"] for r in static if r["N"] == N and r["m"] == m) for N in Nsg] for m in msg])
Y = np.array([[m for N in Nsg] for m in msg])
def grid(key):
    return np.array([[next(r[key] for r in static if r["N"] == N and r["m"] == m) for N in Nsg] for m in msg], float)
stack = grid("stack_h_m") * 100; lim = grid("predeploy_limit_degps"); tot = grid("total_kg")
fig, axs = plt.subplots(1, 2, figsize=(9.6, 4.2), sharey=True)
for ax, alt in zip(axs, (500, 600)):
    drag = np.nan_to_num(grid(f"drag_{alt}_nominal"), nan=90.0)
    margin = np.minimum.reduce([(10 - stack) / 10, (10 - drag) / 10, (lim - 1.0) / 1.0, (4.0 - tot) / 4.0])
    ax.contourf(X, Y, margin, levels=[0, 1e9], colors=["#cde2fb"])
    c1 = ax.contour(X, Y, stack, levels=[10], colors=[CAT[1]], linewidths=2)
    c2 = ax.contour(X, Y, drag, levels=[10], colors=[CAT[0]], linewidths=2, linestyles="-")
    c3 = ax.contour(X, Y, lim, levels=[1.0], colors=[CAT[2]], linewidths=2, linestyles="--")
    ax.set_title(f"{alt} km, nominal solar activity", loc="left")
    ax.set_xlabel("boom length past the bus face (m)")
    style(ax); ax.grid(False)
axs[0].set_ylabel("tip mass (kg)")
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
handles = [Patch(color="#cde2fb", label="meets all three"), Line2D([], [], color=CAT[1], lw=2, label="stowed stack = 10 cm (left is OK)"),
           Line2D([], [], color=CAT[0], lw=2, label="drag tilt = 10° (heavier side is OK)"),
           Line2D([], [], color=CAT[2], lw=2, ls="--", label="absorbs 1 °/s tumble (right is OK)")]
fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=8.3, bbox_to_anchor=(0.5, 1.04))
save(fig, "fig6_design_window.png", "Screening limits only: 90 mm links stowed at 85° in a 10 cm allocation, drag tilt with fixed areas (NRLMSIS nominal), single-axis tumble limit at 400 km.\nDoes not include the swing left by deployment: that needs a slow (2 to 3 orbit) deployment or a damper, whatever the size.")
print("figures in", FIG)
