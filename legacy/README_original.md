# Mechanical_Simulation_SatLab
CubeSat gravity-gradient boom simulation: attitude dynamics and stability analysis for 18-873.

## Contents
- `gg_sim.py` - physics: mass properties, orbit, disturbance torques, 3-DOF attitude integrator, 1-DOF pitch model, linear stability
- `boom_sim.ipynb` - runs the sim: stability vs tip crossbar width, Level 1 pitch, Level 2 3-DOF with tip-off and damper
- `requirements.txt` - `pip install -r requirements.txt`

## Run
```
pip install -r requirements.txt
jupyter lab boom_sim.ipynb
```
Edit the `Params(...)` block at the top of the notebook (marked `EDIT`) for your spacecraft.

## Model notes
- Body +z is the boom axis, pointing to nadir. x = roll, y = pitch, z = yaw.
- Damper is a placeholder (viscous, relative to LVLH rate), not a hysteresis-rod model.
- No self-shadowing between panels, constant density, fixed sun direction, tilted-dipole magnetic field.
