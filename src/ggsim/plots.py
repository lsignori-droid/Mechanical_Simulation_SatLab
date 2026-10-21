"""Standard plots (static PNG). Palette: categorical slots 1-3 of the reference palette."""
from __future__ import annotations

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C1, C2, C3 = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#1f2328", "#6b6f76", "#d9dce0"


def _style(ax):
    ax.grid(True, color=GRID, lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.yaxis.label.set_color(INK); ax.xaxis.label.set_color(INK)


def attitude(res, path, theta_req_deg=None):
    m, t, h = res["model"], res["t"], res["hist"]
    x = t / m.orbit.period
    fig, axs = plt.subplots(3, 1, figsize=(7.2, 6.0), sharex=True)
    ax = axs[0]
    ax.plot(x, np.degrees(h["boom_inplane"]), color=C1, lw=1.2, label="in orbit plane (pitch)")
    ax.plot(x, np.degrees(h["boom_crosstrack"]), color=C2, lw=1.2, label="cross-track (roll)")
    ax.set_ylabel("boom tilt parts (deg)"); ax.legend(frameon=False, fontsize=8, loc="upper right", labelcolor=INK)
    ax = axs[1]
    ax.plot(x, np.degrees(np.unwrap(h["yaw"])), color=C3, lw=1.4)
    ax.set_ylabel("yaw ψ, spin about boom (deg)")
    ax = axs[2]
    ax.plot(x, np.degrees(h["tilt"]), color=C1, lw=1.4)
    if theta_req_deg is not None:
        ax.axhline(theta_req_deg, color=MUTED, ls=":", lw=1)
        ax.text(x[0], theta_req_deg, f"θ_req {theta_req_deg:g}°", color=MUTED, fontsize=7, va="bottom", ha="left")
    ax.set_ylabel("boom tilt (deg)"); ax.set_xlabel("time (orbits)")
    if m.t_dep0 is not None:
        for a in axs:
            a.axvspan(m.t_dep0 / m.orbit.period, m.t_dep1 / m.orbit.period, color=MUTED, alpha=0.15, lw=0)
    for a in axs:
        _style(a)
    tq = res.get("config", {}).get("torques", {})
    ctl = res.get("config", {}).get("control", {}).get("type", "none")
    srcs = ["gravity gradient"] + (["drag"] if tq.get("aero") else []) + (["residual dipole"] if tq.get("magnetic") else []) \
        + (["magnetorquer"] if ctl != "none" else [])
    fig.suptitle(f"Attitude relative to LVLH ({', '.join(srcs)})", fontsize=9.5, color=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def deployment(res, path):
    d, m = res["deploy"], res["model"]
    t = d["t"] - d["t"][0]
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 4.0), sharex=True)
    axs[0].plot(t, np.degrees(d["alpha"]), color=C1, lw=1.6)
    axs[0].set_ylabel("link angle α (deg)")
    axs[1].plot(t, d["squeeze_N"] * 1e3, color=C2, lw=1.6)
    axs[1].set_ylabel("ideal squeeze force (mN)")
    axs[1].set_xlabel("time since deployment start (s)")
    for a in axs:
        _style(a)
    fig.suptitle("Prescribed deployment: frictionless inertial actuator load (eq. 16)", fontsize=9.5, color=INK)
    fig.tight_layout()
    fig.savefig(path, dpi=180)
    plt.close(fig)
