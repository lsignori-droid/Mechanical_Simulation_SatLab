# legacy: the original Mechanical_Simulation_SatLab simulator

These files are the team's first simulator (commit 3f99c8b, "Add gravity-gradient boom attitude
simulation"), kept unchanged for reference. `README_original.md` is its original README.

- `gg_sim.py`: rigid-rod boom with a point tip mass, gravity gradient, drag, SRP, tilted-dipole magnetic
  torque, viscous damper, planar pitch model and linear stability.
- `boom_sim.ipynb`: runs it with the old sizing (2.6 m boom, 1.0 kg tip, 2.0 kg bus, 400 km).
- `figures/`: its outputs.

Everything here now lives in ggsim (v0.5), applied to the current side-pocket pantograph design:

| gg_sim.py | ggsim |
|---|---|
| `srp_torque`, `in_eclipse` | `torques.srp_box_forces`, `environment.sun_I`, `environment.in_shadow` (`torques.srp: true`) |
| viscous `damping` | `control.type: viscous`, `control.damping_Nms` |
| `tip_spread` crossbar | `masses.tip_spread_m`, `masses.tip_spread_axis` |
| `pitch_1dof`, `static_offset_deg` | `linear.pitch_1dof`, `linear.static_offset_deg` |
| `linear_stability` | `linear.stability`, `linear.frequencies` (analytic, with the stability region) |
| `worst_case_torques` | `ggsim budget CONFIG` (`budget.py`), with the steady tilt each torque causes |
| `aero_torque`, `mag_torque` | drag on the real pantograph geometry with NRLMSIS density; IGRF-14 field |
| `boom_sim.ipynb` | `notebooks/boom_sim.ipynb` |

The old numbers (2.6 m rigid boom, 400 km, constant density) describe a different design and are not
comparable with the current results. To run the old code: `pip install -r legacy/requirements.txt`,
then `cd legacy && jupyter lab boom_sim.ipynb`.
