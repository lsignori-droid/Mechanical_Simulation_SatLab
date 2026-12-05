# Developer notes

Read this before you change code. If you only want to try a different design, you do not need to change
code: use the Lab's Design tab or `config/prototype_assembly1.yaml` (see [GUIDE.md](GUIDE.md)).

## Layout of the repository

```
START_HERE.md            first page for a new person
README.md                ggsim overview and install
config/                  ggsim inputs (YAML)
src/ggsim/               ggsim source (Python package)
studies/                 study scripts, results/ (JSON), figures/, replay builder
tests/                   pytest unit and regression tests
verification/            independent verification suite (46 tests)
deploy_lab/              the Deployment Lab (browser app)
testing/                 ground-test procedures and fitting scripts
fusion/                  Fusion 360 script that builds the CAD from ggsim parameters
cad/                     CAD parameter files and mass-property exports
docs/                    this documentation, MODEL.md (ggsim equations), findings/
```

## ggsim (Python)

### What each module does

| Module | Job |
|---|---|
| `cli.py` | The `ggsim` command: run, screen, modes, budget, export-cad, compare-cad |
| `config.py` | Default values, YAML loading, `--set key=value` overrides. Every new input needs a default here |
| `sim.py` | One case: coast with the boom folded, prescribed deployment, evaluation after deployment |
| `mission.py` | Release to capture: tumble, B-dot detumble, deploy on a rate trigger, capture. Has its own DEFAULTS |
| `dynamics.py` | Attitude equations with a changing shape (Requirements Rev C, eqs. 8 to 10) |
| `lgvi.py` | Lie group variational integrator, used as an energy-conserving check on the main integrator |
| `linear.py` | Linearized gravity-gradient model; libration frequencies |
| `pantograph.py` | Linkage geometry as a function of the link angle α |
| `massprops.py` | Mass, centre of mass and inertia of the whole spacecraft as functions of α |
| `control.py` | Magnetorquer pointing law (cross-product PD), saturation, boom-axis damping |
| `environment.py` | Magnetic field (IGRF via ppigrf, or a dipole), atmosphere (NRLMSIS via pymsis), Sun position |
| `torques.py` | Gravity-gradient and solar radiation pressure torques |
| `aeropanel.py` | Aerodynamic torque from panels with self-shadowing |
| `hysteresis.py` | Hysteresis-rod model (not used in the current design) |
| `flex.py` | Boom vibration modes and their coupling into the attitude |
| `solar.py` | Power from the cells on the links, with shading by the body and the top section, and albedo |
| `outcomes.py` | Tilt, pointing fraction and the other requirement metrics |
| `reliability.py` | Clopper-Pearson bounds and run counts |
| `screening.py`, `structures.py`, `packaging.py`, `budget.py` | Quick first-order checks used by `ggsim screen` and `ggsim budget` |
| `cad.py`, `cadgeom.py` | Bridge to the Fusion script and geometry shared with it |
| `plots.py` | Standard figures |

The equations are in [MODEL.md](MODEL.md).

### Adding an input

1. Add the key and its default to `DEFAULTS` in `config.py` (or in `mission.py` for mission inputs).
2. Read it where it is used. Do not hard-code numbers in the physics.
3. If the default changes any existing result, it will break a verification test. Prefer a default that
   reproduces the old behaviour and set the new value in `config/prototype_assembly1.yaml`.
4. Add a test in `tests/` or `verification/test_n_new_features.py`.

### Adding a study

Copy the shape of `studies/solar_boom.py`: load a config, loop over cases (use
`concurrent.futures.ProcessPoolExecutor` for slow cases), write one JSON to `studies/results/` that records the
git commit and the inputs, and save figures to `studies/figures/`. Put a docstring at the top saying what
question the study answers.

## The Deployment Lab (JavaScript)

### Files

| File | Job |
|---|---|
| `src/engine.js` | All the physics. No browser code, so it also runs in Node (tests, `tools/`). DEFAULTS, PRESETS, materials and every calculation |
| `src/app/head.html` | Styles (colour tokens for light and dark, layout, phone rules) |
| `src/app/body.html` | Page markup |
| `src/app/app1.js` | Helpers, the background worker pool, `runBundle` (runs a design and its checks) |
| `src/app/app2.js` | 3D scene: building and posing the spacecraft (three.js) |
| `src/app/app3.js` | Charts (`makeChart`, `drawChart`, `setWhy`) |
| `src/app/app4.js` | Deploy view: banner, live readout, jump buttons, result list, chart answers |
| `src/app/app5.js` | Spring sizer and Monte Carlo |
| `src/app/app6.js` | Mass, Solar and Design tabs, input checking |
| `src/app/app7.js` | Present tour and the tab router |
| `build.py` | Joins everything into the single file `Deployment Lab.html` |
| `tests/check_engine.js` | 14 engine checks |
| `tests/test_golden.py`, `golden_states.json`, `make_golden.js` | An independent Python twin must reproduce saved engine states |
| `tools/run_cases.js` | Batch runner so Python can drive the engine |
| `tools/export_mbd.js` | Exports the linkage for a multibody code (Adams, Simscape, Chrono) |
| `vendor/` | three.js r128 and OrbitControls, inlined so the page works offline |

### Main engine functions

- `params(over)`: DEFAULTS plus your overrides, checked and completed (`finalize`).
- `makeModel(p)`: bodies, joints, mass and inertia tables along the stroke.
- `simulate(p, opts)`: the full deployment. Returns the time history, latch time and speed, the weakest part
  and its margin, friction, the spin result and the outcome.
- `sweep`, `drive`, `accel`, `frictionQ`, `solveFriction`: Newton-Euler force sweep and friction.
- `impact`, `strength`, `deriveLatchLimit`: latch impact and part strength.
- `motorization`: the ECSS and NASA spring margins.
- `sizer`, `monteCarlo`: Spring Sizer and reliability.
- `spinState`: effect of the spacecraft turning while it deploys.
- `stowLength`, `stowInfo`: folded length and the tightest fold.
- `shardLayout`, `solarEstimate`: solar cell pieces and power.

Units inside the engine are SI (m, kg, s, N, rad). The page converts to mm, g and degrees for display.

### Changing the Lab

1. Edit files in `deploy_lab/src/`. **Never edit `Deployment Lab.html` by hand**: it is overwritten by the build.
2. `python deploy_lab/build.py`
3. `node deploy_lab/tests/check_engine.js` and `pytest deploy_lab/tests/test_golden.py`
4. Open the page and check the banner, one play-through and the Design tab, in both light and dark mode and
   at phone width.
5. If you changed the physics on purpose, regenerate the golden states with `node deploy_lab/tests/make_golden.js`
   and say why in the commit message.

To add a design input: add it to `DEFAULTS` in `engine.js`, use it in the physics, add a field for it in the
Design tab (`app6.js`), and add a check for bad values there.

## The Boom Tumble Replay

`studies/replay_src/template.html` is the page, `build_replay.py` fills it with the frames recorded by
`studies/mission_detumble.py` (cases nominal, undamped, tumbling_deploy) and writes
`studies/Boom Tumble Replay.html`. Run the study first, then the builder.

## Tests to run

| Command | When | Time |
|---|---|---|
| `pytest` | Any ggsim change | 2 to 5 min |
| `node deploy_lab/tests/check_engine.js` | Any Lab change | seconds |
| `pytest deploy_lab/tests/test_golden.py` | Any engine change | seconds |
| `python verification/run_all.py` | Before committing a physics change | about 10 min |

`verification/run_all.py` writes `verification/results.json` and updates the tables in
`verification/README.md` (through `_update_docs.py`).

## Rules

1. **Keep the two tools in step.** The Lab and ggsim each have their own copy of the geometry and masses. If
   you change one, change the other, and check with `ggsim compare-cad` and the Lab's Mass tab.
2. **Do not change `config/base.yaml` or the "Assembly 1" preset** to try a design. The verification tests use
   them as fixed references.
3. **Every number shown to a user needs a source**: an input, a calculation, or a cited reference.
4. **Record the commit in results.** Commit before long runs.
5. **Write for the next student.** Plain words, units on every number, no unexplained abbreviations.
