# ggsim: gravity-gradient boom simulator

Attitude simulator for a 2U CubeSat that deploys a tip mass on a pantograph boom (CMU 18-873,
boom team). It implements the requirements in `GG_Boom_Sim_Requirements_RevC.pdf`.
**How the model works, its equations, verification and limits: [`docs/MODEL.md`](docs/MODEL.md).**

## Getting started

| What | How to get it | Needs |
|---|---|---|
| **Deployment Lab** (spring-driven deployment, strength, ECSS/NASA motorization margins) | Double-click `deploy_lab/Deployment Lab.html` (Chrome, Edge, Firefox or Safari). Set link material, pin material and joint type in the right-hand panel; every other input is under **Design**. | Nothing to install; works offline. |
| **ggsim** (attitude simulator) | Mac: double-click `Run ggsim.command` (first run builds `.venv`, a few minutes, needs internet), then pick from the menu. Any OS: commands below. | Python 3.10 or newer |
| **Bench tests** | `testing/README.md`: procedures 01-06, CSV templates and fit scripts. `python testing/apply_measurements.py` writes `testing/measured/deploy_lab_params.json` (load it in the Lab under Design, "Load measured parameters") and `config/measured.yaml` for ggsim. | Same Python environment |

Command line (Mac or Linux):

```bash
git clone https://github.com/lsignori-droid/Mechanical_Simulation_SatLab.git
cd Mechanical_Simulation_SatLab
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
ggsim run config/prototype_assembly1.yaml      # results in runs/latest/ (8 orbits, about 30 s)
pytest -q                                      # about 100 tests, under a minute
```

Windows (PowerShell): `py -m venv .venv`, then `.venv\Scripts\Activate.ps1`, then the same `pip install` and `ggsim` lines.
Other commands: `ggsim --help` (`screen`, `modes`, `budget`, `export-cad`, `compare-cad`). Engine checks for the Lab: `node deploy_lab/tests/check_engine.js`.

The Lab's material and friction defaults are placeholders (printed PLA links, stainless 304 pins, steel pin in a printed hole, dry). Set them to the hardware you built before reading the margins.

This is also the home of the team repository `Mechanical_Simulation_SatLab`: since v0.5 ggsim replaces
the earlier `gg_sim.py` simulator, whose features were merged in (see "Added 8 Oct 2026" below). The
original files are kept unchanged in [`legacy/`](legacy/). Easiest way to run it on a Mac: double-click `Run ggsim.command` in Finder (first run sets up
Python in `.venv`, then a menu offers the dashboard, a simulation, the spring-force study, the
disturbance budget, the notebook and the tests). Quick start for a first look:
`jupyter lab notebooks/boom_sim.ipynb`, or open `dashboard/pantograph-boom-simulator.html` in a browser.

## Status (v0.5, 8 Oct 2026)

| Phase | What works | Verification |
|---|---|---|
| P0 screening | drag/magnetic table, capture estimate, packaging + link interference, stowed CG, first-order structures (STR-01 to STR-07) | `tests/test_screening_and_config.py` |
| P1 | bus-fixed frame, LVLH, full inertia tensor, nonlinear gravity-gradient torque, quaternion propagation, pitch/roll/yaw, boom tilt, captured / pointing-compliant outcomes, Jacobi integral | VER-01, VER-02 |
| P2 (prescribed only) | pantograph kinematics in link angle alpha, prescribed alpha(t), eq. 8-10 with h_s, ideal actuator force from eq. 16 | VER-03, VER-07, energy check |
| P3 | drag (NRLMSIS tables, flat boxes), IGRF-14 field (or tilted dipole), residual dipole, solar radiation pressure with Earth shadow, magnetorquer PD with residual-dipole compensation, ideal viscous damper | diagnostics groups B, E; `tests/test_v05_merge.py` |
| Flex | boom vibration: FE linkage model, modes, hybrid-coordinate coupling to attitude, latch shock, frequency response, pin free-play, 1 g sag, FE-based STR-05/06 | VER-08 to VER-12 |

Not built yet, on purpose:

- Actuator-driven deployment inside ggsim (spring law as input, alpha(t) as output): the spring-driven deployment
  is simulated in the Deployment Lab (`deploy_lab/`), whose deploy time feeds ggsim's prescribed profile.
- Sensor noise in the controller; counter-boom base mass (P4).

## Added 7 Nov 2026 (v0.6): accuracy upgrades from the simulation-stack review

From the review in the project ("Simulation stack accuracy review"). Every new model is off by default in
`config/base.yaml` so the verification cases stay as they were; `config/prototype_assembly1.yaml` (the printed
prototype, 20 stages, PLA) turns them on.

| What | Config | Why |
|---|---|---|
| J2 orbit, eccentricity, SGP4/TLE | `orbit.model: j2` (+ `ecc`, `argp_deg`) or `tle` | node drift -4.6 deg/day at 550 km; eccentricity forces pitch by about e rad |
| NRLMSIS 2.1 along the orbit | `environment.density_model: msis`, `space_weather: low/mid/high/storm` | day-night and latitude variation; the v0.5 "nominal" table is about 5x the 2027-28 mid-activity density |
| Panel aerodynamics with self-shadowing | `environment.aero_model: panel`, `aero_accommodation` | Schaaf-Chambre gas-surface model on sub-panels, shadowing by ray casting (ADBSat approach), `src/ggsim/aeropanel.py` |
| Residual dipole drawn per run | `environment.residual_dipole_dist: {min_Am2, max_Am2}` + `run.seed` | the most influential single input; log-uniform magnitude, random direction |
| Per-surface SRP optical properties | `environment.srp_surfaces` | 0.6 specular everywhere overstated SRP for a cell-covered bus |
| Hysteresis rods (Flatley-Henretty) | `rods.enabled` | a real passive damper instead of the ideal viscous placeholder; one state per rod, minor loops traced |
| Thermal bending of the boom | `thermal.enabled`, `dT_K`, `alpha_per_K`, `tau_s` | quasi-static bound with a thermal lag; the top anomaly of flown gravity-gradient booms |
| Inversion count | metrics `inversions`, `inverted_fraction` | flips were the main flight failure (OV1-10, NRL 163/164, Polar BEAR) |
| Reproducibility record | `res["meta"]`: seed, dipole used, git commit, models | NASA-STD-7009B |
| PLA material | `pantograph.material: PLA` | 1240 kg/m^3, E 2.5 GPa (sweep 1.2-3.5), 31.5 MPa weakest direction |

Studies and checks added:

- `studies/reliability_mc.py`: 59+ independent runs with demonstrated reliability at 95% confidence
  (`--dipole 0.001 0.1`, `--capture` for random post-deployment states and inversions). 8 failure-free runs only
  demonstrate 69%; 59 demonstrate 95%; 299 demonstrate 99%. `studies/altitude_510_590.py` now runs 60 per case.
- `studies/basilisk_crosscheck.py`: the same case in Basilisk 2.12 (`pip install bsk`). Gravity-gradient
  libration of the rigid deployed prototype agrees to 0.05 deg over 3 orbits.
- `studies/boom_modes_E_sweep.py`: boom modes across the PLA modulus band (first cantilever mode 0.07-0.12 Hz).
- `studies/export_inertia_history.py`: mass-property history of the deployment for MATLAB's Spacecraft Dynamics
  block or Basilisk's prescribed-motion effector.
- `src/ggsim/lgvi.py`: Lie group variational integrator as a reference for the conservative case.
- Tests: `tests/test_v06_models.py` (J2 node rate, MSIS, panel aero, dipole draw, hysteresis loop, reliability,
  LGVI vs DOP853), `tests/test_v06_properties.py` (Hypothesis properties, pint units).
- `testing/`: the six ground tests (friction, spring, PLA coupons, residual dipole, flat deployment with V&V 20
  comparison, latch accelerometer), with templates and scripts that feed both simulations.

## Added 21 Oct 2026: Fusion model from the sim

`ggsim export-cad CONFIG` writes `cad/cad_params.json`; the Fusion script `fusion/GGSimBoom` builds
(or updates) the bus, top section and pantograph from it, with the sim's numbers as Fusion User
Parameters and the links placed by the sim's own kinematics (`src/ggsim/cadgeom.py`). It measures the
model at the stowed and deployed angles and writes `cad/cad_massprops.json`; `ggsim compare-cad`
checks those mass properties against the sim. Setup and details: [`fusion/README.md`](fusion/README.md).
Tests: `tests/test_cad_export.py`.

## Added 8 Oct 2026 (v0.5): merged Mechanical_Simulation_SatLab

The team's earlier simulator (`gg_sim.py` and `boom_sim.ipynb`, kept unchanged in `legacy/`) had a few
features ggsim did not. They are now part of ggsim; everything else ggsim already did more fully
(IGRF field, NRLMSIS density, pantograph mass model, flex, magnetorquer control, deployment), so the
merge favors ggsim and the old code is kept only for reference.

| From gg_sim.py | Now in ggsim | Use |
|---|---|---|
| SRP flat-plate torque | `torques.srp_box_forces`, Sun from the date (`environment.sun_I`), cylindrical shadow | `--set torques.srp=true`; reflectivities `environment.srp_specular` / `srp_diffuse` (0.6 / 0.2, assumed) |
| Viscous damper | `control.type: viscous`, torque -c (w - w_LVLH) | `--set control.type=viscous --set control.damping_Nms=1e-3` |
| Tip crossbar (`tip_spread`) | tip mass split into two halves at +/- `masses.tip_spread_m` | yaw stiffness; not with `flex.enabled` |
| Level 1 pitch, static offset | `linear.pitch_1dof`, `linear.static_offset_deg` | quick checks |
| `worst_case_torques` budget | `ggsim budget CONFIG`: each source's worst torque and the steady tilt it alone would hold | sizing bounds, not a simulation |
| `boom_sim.ipynb` | `notebooks/boom_sim.ipynb`, rewritten on ggsim with the current design (`config/side_pocket.yaml`) | `jupyter lab notebooks/boom_sim.ipynb` |

What the merged features show for the current design (`config/side_pocket.yaml`, 550 km, one start each,
so treat single numbers as examples):

- Solar radiation pressure is small: about 1.3e-8 N m worst case, 0.4 deg of steady tilt, against
  5e-7 N m from a 0.01 A m^2 residual dipole (`ggsim budget`). Turning it on moves RMS tilt by run-to-run noise.
- Damping is essential: with no damping the boom does not capture (49 deg RMS); an ideal 1e-3 N m s
  viscous damper captures but misses the requirement (7.7 deg RMS, 80% within 10 deg); the magnetorquers
  pass (4.4 deg, 100%).
- The boom has almost no yaw stiffness (sigma3 = 0.03). A 15 cm crossbar raises it to 0.73 but does not
  help boom tilt; it only matters if something must face a fixed direction around the boom.

## Changed 7 Oct 2026: fixes from the diagnostic campaign, orbit 510 to 590 km

The diagnostic campaign (`diagnostics/run_diagnostics.py`, report in the project) found 24 issues; this
version fixes the ones software can fix. What changed for a user:

- **Orbit:** the team now expects 510 to 590 km. Defaults and `config/base.yaml` use 550 km; the
  side-pocket study runs 510 and 590 km; `studies/altitude_510_590.py` scores the recommended design
  at 510 / 550 / 590 km with spreads of 8 runs per case. v0.3 results (400 / 500 / 600 km) are kept
  in `studies/results/v03_400-600km/` and `studies/figures/v03_400-600km/`.
- **Residual dipole default 0.01 A m^2** (was 0.001): the proposed requirement. Flight CubeSats without
  a requirement measured 0.07 to 0.31. `control.dipole_comp_Am2` lets the controller cancel a known dipole.
- **Magnetic field:** IGRF-14 by default (`environment.field_model: igrf`); the dipole option now uses
  the IGRF-14 2025.0 tilt (9.21 deg, was 11) and pole longitude.
- **Density table:** 250 to 950 km (was 350 to 700, clamped silently); outside it is an error.
- **Screening tilt** uses the pitch equilibrium (1/2) asin(2T/k) and reports no equilibrium above T = k/2
  (v0.3 used asin(T/k)). Boom-sizing figures 4 and 6 were regenerated.
- **Metrics:** `energy_guarantees_capture` is null unless gravity gradient is the only torque;
  `pointing_compliant` also requires capture with the required end up (`outcomes.required_end`);
  deployment rates are reported both inertial and relative to LVLH.
- **Linear summaries** work in principal axes and return NaN for unstable motion.
- **Flex:** latch-shock field matches the FE's fixed root pin; the hybrid equations use the FE inertia;
  `joint_k_* = 0` is honored.
- **Structures:** STR-01 to STR-03 include the vertical root reaction; `ggsim screen` prints the
  deployment time STR-05 assumes; the packaging check uses the top section's footprint.
- **Inputs:** control target and law, field model, required end and deployment time are validated;
  bad inputs give a one-line error instead of a traceback; `flex.init_eta` may be shorter than n_modes.

## Added 6 Oct 2026: side-plate boom, drag, magnetic field, magnetorquer

- `geometry.type: slide` models the team's side-plate design: the top section (`slide.cap_kg`, `cap_h_m`)
  is pushed up `slide.stroke_m` by a plate (`slide.plate_dims_m` = thickness, width, length) on the +X side.
- `torques.aero: true` adds drag on flat boxes (no shadowing) with NRLMSIS low / nominal / high density
  (`environment.density_case`) and a co-rotating atmosphere.
- `torques.magnetic: true` adds the residual dipole (`environment.residual_dipole_Am2`) in the IGRF-14 field
  (a tilted dipole before 7 Oct 2026).
- `control.type: magnetorquer_pd` adds a cross-product magnetorquer controller (`m_max_Am2`, gains as
  multiples of orbit rate, `target: boom_up | boom_down`). The studies use kp = 2n and kd = 4n, the
  highest gains that stayed stable in testing.
- Study: `studies/side_boom_study.py`, `studies/side_boom_width.py`, plots in `studies/plot_side_boom.py`.

## Added 6 Oct 2026 (later): side-pocket pantograph study

- New config keys: `pantograph.mount: custom` with `mount_z_m` (root height), `pantograph.plane_yaw_deg`
  (90 puts the scissor plane in a side face), `pantograph.drag_area: links` (open-lattice drag area
  instead of a solid strip), `masses.tip_dims_m` (box top section) and `masses.tip_offset_m`.
- `studies/side_pantograph.py`: every input is in `PARAMS` with its source (team / spec / prior / assumed).
  `--step stages` sweeps the stage count, `--step grid --stages 12` sweeps main-body mass x top mass x
  stack thickness at the SWEEP altitudes (510 and 590 km since v0.4; `--bodies`, `--tops`, `--stacks` and `--name` select a subset), `--step static` writes mass, CG, force ratio and 1 g linkage capacity.
  Plots: `studies/plot_side_pantograph.py` -> `studies/figures/sidepg_fig*.png`.
- v0.3 finding (400 / 500 / 600 km, residual dipole 1e-3): once the boom is long enough (8 to 12 stages),
  pointing is set by where the deployed CM sits relative to the drag center of pressure
  (`drag_balance()` in the study). 0 to +4 cm above it passed at all three; 5 cm or more below failed at 400 km.
- v0.4 finding (510 / 590 km, residual dipole 0.01, IGRF-14): drag matters less up there and the residual
  dipole sets the pointing. With 12 stages and a 4 mm stack (two runs per case, both yaw orientations), a
  0.6 kg top on a 2.0 to 3.5 kg main body, or 0.8 kg on 2.5 to 3.5 kg, passes at both altitudes
  (RMS 3 to 5 deg); 2.0 kg with 0.8 kg is marginal at 510 km; a 1.5 kg body or a top of 0.4 kg or less
  fails at 510 km whatever the CM position. Thickness barely matters (4.3 to 4.6 deg RMS at 510 km across 2 to 10 mm).
  `studies/altitude_510_590.py` (8 starts per case) gives the recommended design 44 of 48 compliant
  runs at 0.01 A m^2 (all 24 at nominal solar activity; 20 of 24 at high), 0 of 48 at 0.1 A m^2.

## Added 6 Oct 2026 (latest): boom vibration

- `src/ggsim/flex.py`: every link a 3D beam, every pin a joint spring that turns freely about the pin
  axis, root slider locked by the actuator, rigid main body and top section. Gives clamped, free-free
  and coupling-basis modes, latch-shock initial conditions, frequency response, pin free-play and 1 g sag.
- `flex.enabled: true` couples the modes into the attitude equations (hybrid coordinates). Use
  `flex.mode: quasi_static` for orbit-length runs and `dynamic` for short transients.
- `structures.fe_modes: true` (default) makes `ggsim screen` report STR-05 and STR-06 from the FE model.
- `ggsim modes CONFIG` prints the modes, free-play and sag.
- Study: `studies/boom_vibration.py --step all`, plots `studies/plot_boom_vibration.py` (vib_fig1 to 7).
- Result in one line: vibration does not hurt pointing in orbit (modes about 3 decades above the attitude
  motion), but the deployed boom cannot hold itself up in 1 g and loose pins let it wander; see
  docs/MODEL.md section 9.5.

## Install

Python 3.11 or newer.

```bash
cd ggsim
python3 -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements-lock.txt   # exact versions the tests passed with
python -m pip install -e .
python -m pip install -e ".[notebook]"         # optional: Jupyter for notebooks/boom_sim.ipynb
```

## Run

```bash
ggsim run config/base.yaml --out runs/base                       # already-deployed boom, small offset
ggsim run config/deploy_prescribed.yaml --out runs/deploy        # tumble, deploy, 20 orbits
ggsim run config/base.yaml --set orbit.alt_km=550 --set masses.tip_kg=0.5 --out runs/test
ggsim screen config/base.yaml                                    # P0 screening report
ggsim modes config/base.yaml -n 6                                # boom vibration modes, free-play, 1 g sag
ggsim budget config/side_pocket.yaml                             # worst-case disturbance torques and tilts
ggsim run config/side_pocket.yaml --out runs/side_pocket         # current design, all torques, magnetorquers
ggsim export-cad config/side_pocket.yaml                         # cad/cad_params.json for fusion/GGSimBoom
ggsim compare-cad cad/cad_massprops.json                         # Fusion mass properties vs the sim
python -m pytest                     # fast suite (~25 s)
python -m pytest -m slow             # 30-day Jacobi run (~30 s)
python diagnostics/run_diagnostics.py                            # full diagnostic campaign (~25 min)
python studies/altitude_510_590.py --workers 2                   # recommended design at 510-590 km
python dashboard/build.py && node dashboard/validate.js         # rebuild the dashboard, check it against Python
```

Each `run` writes `timeseries.csv`, `metrics.json`, `config_used.json`, `attitude.png` and, with
deployment, `deployment.png`.

## Conventions

- Frame B is fixed to the bus: origin at the bus geometric center, axes along the bus edges, +Z out
  of the face the boom deploys from. The pantograph moves in the B x-z plane by default;
  `pantograph.plane_yaw_deg: 90` puts it in the y-z plane (a side face).
- LVLH: x along velocity, z to nadir, y = z × x (negative orbit normal).
- Euler 3-2-1 (yaw, pitch, roll) of B relative to LVLH. Because a square 2U has almost no stiffness
  about the boom, the bus can spin about the boom (yaw), which mixes body pitch and roll. For that
  reason the plots and metrics also give the **boom tilt split into in-orbit-plane and cross-track
  parts**, which does not depend on that spin. Those two are the "pitch and yaw of the boom".
- Quaternions are scalar first. SI units inside; degrees only in outputs.

## Outcome metrics (Rev B Section 4.3)

- `captured`: the tip stays in one hemisphere (nadir or zenith) for the whole evaluation window.
  `energy_guarantees_capture` is the stronger Jacobi-integral test (eq. 11), valid for gravity gradient
  alone; it is null when drag, magnetics or control are on.
- `pointing_compliant`: boom tilt ≤ `theta_req_deg` for at least `p_req` of the window, captured, with
  the required end up (`outcomes.required_end`).
- `settled`: not defined yet (N/A).

## Layout

```
src/ggsim/
  config.py      defaults, YAML loading, --set overrides, guards for unbuilt features
  budget.py      worst-case disturbance budget and steady tilts (v0.5)
  frames.py      quaternions, DCMs, LVLH, Euler 3-2-1, boom tilt
  orbit.py       circular two-body orbit
  pantograph.py  link geometry vs alpha, ideal force (eq. 12), quintic deployment profile
  massprops.py   I(alpha), CM, h_s = A(alpha) alpha_dot over every component, derivatives
  torques.py     gravity gradient (eq. 1) and its shape derivative, SRP on flat boxes (v0.5)
  dynamics.py    eq. 8-10 right-hand side, eq. 16 generalized force, Jacobi integral
  linear.py      sigma values, eq. 6-7 frequencies, stability region, planar pitch model (v0.5)
  outcomes.py    angles, tilt, libration about the captured equilibrium, metrics
  packaging.py   stowed envelope, link interference, CG
  structures.py  STR-01..07 screening (STR-05/06 from the FE model)
  flex.py        boom vibration: FE linkage model, modes, hybrid-coordinate coupling, free-play, sag
  screening.py   P0 report
  cad.py         export-cad (params for Fusion) and compare-cad (Fusion mass properties vs the sim)
  cadgeom.py     pure-Python kinematics and mass-property math shared with the Fusion script
  sim.py, cli.py, plots.py
tests/           VER-01, VER-02 (fast + slow), VER-03, VER-07, VER-08..12 (flex), energy, screening, frames
docs/MODEL.md    how the model works
diagnostics/     run_diagnostics.py: the diagnostic test campaign (results.json, results_v0.3_baseline.json)
notebooks/       boom_sim.ipynb: quick-look notebook (stability, pitch checks, budget, damping comparison)
config/          base.yaml, deploy_prescribed.yaml, side_pocket.yaml (the current design)
legacy/          gg_sim.py and boom_sim.ipynb from Mechanical_Simulation_SatLab, unchanged, for reference
dashboard/       browser simulator (JavaScript port of the model), build.py and validate.js
fusion/          GGSimBoom Fusion script (builds the CAD from cad/cad_params.json) and its README
cad/             cad_params.json from export-cad, cad_massprops.json from the Fusion script
```

## Verification results (6 Oct 2026)

| Test | Requirement | Result |
|---|---|---|
| VER-01 | linear frequencies within 1% | error ≤ 5e-10 (asymmetric body), ≤ 1e-9 (baseline boom) |
| VER-02 | Jacobi drift < 1e-6 over 30 days | 6.5e-11 |
| VER-03 | H drift < 1e-9 during deployment, off-center and misaligned mount | 2.0e-12; control run without h_s fails as it should |
| Energy | actuator work = kinetic energy change | agrees to 5e-7 |
| VER-07 | full-geometry virtual work = eq. 12 | agrees to 1e-6 |
| VER-08 | frame element vs Euler-Bernoulli cantilever | < 0.1% |
| VER-09 | FE mass, CM, inertia vs rigid mass model | CM 1e-6 m, inertia 0.2% |
| VER-10 | hybrid-coordinate equations vs free-free modes | 1e-6 |
| VER-11 | modal linear momentum zero; angular momentum conserved | 1e-9 |
| VER-12 | quasi-static vs dynamic modal response | 2.4e-5 |

## Deployment Lab

`deploy_lab/Deployment Lab.html` simulates the pantograph deploying under a constant-force spring (pin friction, link masses, latch impact, spring sizer). Open it directly or choose 7 in `Run ggsim.command`. See `deploy_lab/README.md`.
