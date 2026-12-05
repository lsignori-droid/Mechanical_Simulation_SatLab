# User guide

This guide explains the boom, the two simulation tools, what they have found, and how to keep the work
going. It assumes you have read [START_HERE.md](../START_HERE.md). Words in **bold** the first time are
explained in [GLOSSARY.md](GLOSSARY.md).

Contents

1. The spacecraft and the boom
2. How the deployment works physically
3. How pointing works after deployment
4. The Deployment Lab, tab by tab
5. The Boom Tumble Replay
6. Running ggsim
7. The studies
8. Current status in detail
9. Inputs that are still guesses
10. What to do when the hardware changes
11. How we know the simulations are right
12. What the simulations do not cover
13. Known problems and next steps
14. Troubleshooting

---

## 1. The spacecraft and the boom

| Part | Current value | Where it is set |
|---|---|---|
| Body | 2U, 10 × 10 × 22.7 cm, 2.5 kg | Lab: Design. ggsim: `bus` in the config |
| Boom | 10 scissor stages (20 links) | Lab: Design, "Stages". ggsim: `pantograph.stages` |
| Links | 3D-printed PLA, 90 × 10 × 5 mm, 77.3 mm between pin holes | Lab: Design. ggsim: `pantograph` |
| Pins | PTFE, 3.5 mm, held in PLA caps (6 mm outside, 4 mm long) inside the links | Lab: Design, "Pins" and "Caps" |
| Gap between the two link layers | 7 mm (estimated 5 to 9 mm) | Lab: Design, "Layer gap" |
| Top section | 600 g, 10 × 10 × 2 cm | Lab: Design. ggsim: `masses` |
| Spring | Constant-force spring, 13.6 mN, pulling the bottom slider pin (pin B) toward the fixed pin (pin A) | Lab: quick panel and Design |
| Folded angle | Links at 77.73° from the boom axis | Lab: quick panel |
| Open angle | Links at 10° from the boom axis, where the latch catches | Lab: Design |
| Magnetorquers | Three axes, 0.2 A·m² each (assumed, CubeSpace CR0002 class) | ggsim: `control.m_max_Am2` |
| Solar cells | Silicon scrap pieces on the outer face of every link, 60% of the free area | Lab: Design, "Solar shards" |
| Orbit | 550 km, 51.6° inclination (assumed) | ggsim: `orbit` |

The boom opens from 209 mm to about 760 mm (10 stages × 77.3 mm × cos 10°, plus the end pieces).

## 2. How the deployment works physically

The boom is two layers of parallel links joined by pins, like a folding gate. Pulling the two bottom pins
together (pin B slides toward pin A) makes every X in the stack open at once, and the top section rises.

Three things decide whether it works:

- **The spring has to beat friction everywhere.** Each pin rubs as it turns, and the slider rubs in its slot.
  Friction is worst at the start, when the links are nearly flat and the spring has little leverage. The
  chart "Does the spring always beat friction?" in the Lab shows the push and the friction along the whole
  stroke.
- **The boom speeds up as it opens.** The spring's leverage grows as the links swing upright, so the top
  section moves fastest at the very end, when it reaches the latch.
- **The latch impact is the hardest moment for the parts.** Everything moving stops in a fraction of a
  millisecond. The force depends on the speed and on how stiff the latch stop is. With PTFE pins the pin
  bending is the weak point.

The standards used for the spring margin are ECSS-E-ST-33-01C (European) and NASA-STD-5017B. Both demand
that the spring beat the worst-case friction by a large factor, because friction in space mechanisms is
notoriously uncertain.

## 3. How pointing works after deployment

Once the boom is open, the spacecraft is long and thin. Gravity pulls slightly harder on the end nearer the
Earth, which turns the long axis toward vertical. Left alone, the boom would swing back and forth around
vertical (this swinging is called **libration**) for a long time. The magnetorquers damp the swinging.

The sequence after release from the launcher:

1. **Tumbling.** The spacecraft leaves the launcher turning at up to 10 °/s.
2. **Detumble.** The magnetorquers run the **B-dot** law, which pushes against any rotation the magnetometer
   sees. With the boom folded this takes about 1 to 3 hours.
3. **Deploy.** Once the rate stays under 0.5 °/s for 10 minutes, the boom is released.
4. **Capture.** The magnetorquers switch to a pointing controller that pulls the boom up to vertical and
   damps the swinging.
5. **Pointing.** The requirement is to stay within 10° of straight up 95% of the time, judged from the third
   orbit on.

The biggest threat to pointing is the spacecraft's own leftover magnetism (**residual dipole**). Electronics
and batteries make the spacecraft a weak magnet, and the Earth's field twists it. A short boom is less stiff,
so it is more sensitive to this.

## 4. The Deployment Lab, tab by tab

Open `deploy_lab/Deployment Lab.html` in any browser. It needs no internet. The status dot at the top
right says "ready" once every check has finished, which takes 5 to 20 seconds depending on the computer.

### Deploy

The main view.

- **Banner** at the top right (above the 3D view on a phone): the overall verdict and the reason. The
  "Why: ..." buttons jump to the chart that explains it.
- **3D view**: the boom opening. Pins are coloured by load. Drag to turn the camera. "View" lets you
  switch labels, forces and the camera mode.
- **Live readout** (top left of the 3D view): the stage (Opening, Latched), time, extension, top speed
  (red when faster than the latch can take), the spring's push against friction at pin B, and the most
  loaded pin as a percentage of what it can take.
- **Play bar and "Jump to"**: play at different speeds, or jump straight to the start, half open, the moment
  of most friction, just before the latch, or latched.
- **Quick panel**: the inputs you change most: spring force, friction, joint type, link and pin material,
  caps, folded angle, kickoff spring, top mass, environment. A wrong value gets a message under the panel
  and is not applied.
- **Results list**: failed checks first. The rows that are information only are folded under "Latch
  impact, pin bending and other results".
- **Six charts**, each answering a question with yes or no and the numbers behind it:
  - Does the spring always beat friction?
  - Does it open fully, in time?
  - Does it reach the latch gently?
  - Do the pins hold?
  - Where does the spring's energy go?
  - Does the spacecraft stay steady?

### Spring sizer

Finds the range of spring forces that works at both ends of the uncertainty. The weakest spring with the
highest friction must still open the boom; the strongest spring with the lowest friction must not break
anything at the latch. If no spring passes both, it suggests how much softer the latch stop would need to
be. It also runs a Monte Carlo (300 random combinations) and states a reliability.

### Mass & inertia

Centre of mass and inertia of the whole spacecraft, folded and open, and every point mass in the model.
Use it to check the model against the CAD.

### Solar

Where the cell pieces sit on one link (a drawing), the cell area, the power in full Sun, and the
orbit-average power for different Sun angles and orientations. The numbers here assume an ideal attitude;
ggsim's solar study gives the numbers for the simulated attitude.

### Design

Every variable in the model, grouped (linkage, materials, pins, caps, spring, kickoff spring, latch,
friction, solar, environment, test setup). "Apply" checks the values and runs the design. "Load measured
parameters" loads the file the ground-test scripts produce (`testing/measured/deploy_lab_params.json`).

### Validation

How the Lab has been checked: energy balance, comparison with the CAD, the independent Python twin.

### Present

A guided tour of the design, for presenting. It was written for the 20-stage design and has not been updated for the current one.

### Presets

Two designs are stored in `deploy_lab/src/engine.js` under `PRESETS`:

- **"PTFE pins in caps (18 Nov 2026)"**: the current design (the page's default, now with 10 stages).
- **"Assembly 1 (7 Nov 2026)"**: the earlier 20-stage design with steel pins pressed into the links. The
  verification tests use it so their reference values stay fixed.

There is no button for presets in the page yet. To try the old design, set its values in the Design tab.

## 5. The Boom Tumble Replay

`studies/Boom Tumble Replay.html` replays three ggsim runs in 3D, seen from the orbit frame (up is away from
the Earth, right is the direction of flight):

- **Detumble, then deploy**: the planned sequence.
- **Old controller (no boom-axis damping)**: the same, with the controller used until 30 November. It shows
  why the damping was added.
- **Deploy while tumbling**: the boom opens 60 seconds after release, without detumbling first.

The six cards answer: does it stop tumbling, does the boom open, does it stand up, does it spin about the
boom, are the magnetorquers big enough, how much power. The four strips below show the rotation rate,
the boom's angle from vertical, the magnetorquer strength and the solar power, with the thresholds drawn
in. Click a strip to jump to that moment.

Arrows in the 3D view: yellow is the Sun, blue is the magnetic field, red is the magnetorquer dipole, green
is straight up.

The replay is rebuilt from the study results with `python studies/replay_src/build_replay.py` (after running
`studies/mission_detumble.py`).

## 6. Running ggsim

### Setting up (once)

The easy way on a Mac: double-click `Run ggsim.command` in Finder. It sets up Python the first time and then
shows a menu.

By hand:

```bash
cd Mechanical_Simulation_SatLab
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
python -c "import ggsim; print(ggsim.__version__)"
```

You need Python 3.10 or newer. Use one Python version per `.venv`. If you change Python versions, delete
`.venv` and make it again.

### Commands

| Command | What it does |
|---|---|
| `ggsim run config/prototype_assembly1.yaml` | One simulation, 8 orbits (about 30 s to a few minutes). Writes plots and a summary to `runs/` |
| `ggsim run CONFIG --set control.kp_orbit_mult=4` | Same, with one value changed without editing the file |
| `ggsim screen CONFIG` | Quick checks: packaging, centre of mass, structure, drag and capture table |
| `ggsim modes CONFIG` | Boom vibration modes, free play, sag under 1 g |
| `ggsim budget CONFIG` | Worst-case disturbance torques and the tilt each would cause |
| `ggsim export-cad CONFIG` | Writes `cad/cad_params.json` for the Fusion script in `fusion/` |
| `ggsim compare-cad CONFIG` | Compares the Fusion model's mass properties with the simulation |

### Configs

| File | What it is |
|---|---|
| `config/prototype_assembly1.yaml` | **The current design.** Use this one |
| `config/base.yaml` | Defaults that every other config builds on. The verification tests depend on it: do not change it to try a design |
| `config/measured.yaml` | Written by `testing/apply_measurements.py` from ground-test data |
| `config/side_pocket.yaml`, `config/deploy_prescribed.yaml` | Older design studies |

## 7. The studies

Each study is a script in `studies/` that writes JSON to `studies/results/` and figures to `studies/figures/`.
Times are for a recent laptop with 4 workers. They can be several times longer on a slower machine.

| Script | Question | Time |
|---|---|---|
| `solar_boom.py` | How much power do the link cells give, by Sun angle, orientation and cell type? | 1 min |
| `mission_detumble.py` | Release to capture: detumble time, deploy, capture, Monte Carlo of 16 releases, magnetorquer size and gain sweeps | 15 to 30 min on a laptop |
| `reliability_mc.py CONFIG --runs 59 --capture` | Demonstrated reliability of capture from random post-deployment states | 30 to 60 min |
| `reliability_mc.py CONFIG --runs 59 --dipole 0.001 0.1` | Demonstrated reliability of pointing across the range of residual magnetism | 30 to 60 min |
| `basilisk_crosscheck.py` | Same case in NASA's Basilisk (needs `pip install bsk`) | a few min |
| `deploy_speed.py`, `spring_deploy.py`, `deploy_strategy.py` | Earlier deployment-speed studies | not timed |
| `boom_vibration.py`, `boom_modes_E_sweep.py` | Boom vibration and modes across the PLA stiffness range | not timed |
| `altitude_510_590.py` | Pointing at 510 to 590 km | long (60 runs per case) |
| `export_inertia_history.py` | Mass properties during deployment, for MATLAB or Basilisk | seconds |
| `side_*.py`, `boom_sizing*.py` | Earlier side-pocket and sizing studies | not timed |

**Why 59 runs?** If 59 runs in a row succeed, you can say the design works at least 95% of the time with
95% confidence. 299 runs are needed for 99%.

The reliability scripts print nothing until they finish. To check that they are working:

```bash
ps aux | grep -E "spawn_main|reliability_mc" | grep -v grep | awk '{print $3"% CPU"}'
```

Several lines near 100% means it is working.

## 8. Current status in detail

These are the results for the current 10-stage design on 1 December 2026. The 20-stage numbers are in
[HISTORY.md](HISTORY.md) and [findings/](findings/).

### Mechanism (Deployment Lab)

| Check | Result |
|---|---|
| Folded length | 209 mm at 77.73°; 150 mm at the tightest possible fold (82.12°, where the links touch). The space available is 227 mm |
| Deploy time | 44.7 s (requirement: under 300 s) |
| Speed at the latch | 4.85 cm/s. The weakest part (pin bending) allows 0.66 cm/s |
| Strength margin | -86% at the latch impact (pin bending) |
| Spring margin, ECSS | -79% at the folded angle |
| Spring margin, NASA | -46% at the folded angle |
| Friction share at the start | up to 62% of the spring's push at the worst-case friction |

### Attitude (ggsim)

| Check | Result |
|---|---|
| Boom stiffness | The open boom's stabilizing effect is 4.7 times weaker than with 20 stages |
| Pointing, standard 8-orbit run | Within 10° 97% of the time (required 95%), worst tilt 11.4°. This needed the controller gains doubled on 1 Dec 2026; before that it was 49% |
| Effect of residual magnetism | With no residual magnetism the tilt stays under 2.1°. With 0.01 A·m² and the old gains it failed. Keep the spacecraft's residual dipole as low as possible and measure it (`testing/04_residual_dipole.md`) |
| Detumble | 63 min from 10 °/s in the standard case; 44 to 99 min (median 80) across 16 random releases at 1 to 10 °/s (B-dot, 0.2 A·m²). Doubling the B-dot gain cuts the standard case to 45 min; more gain does not help. A bigger magnetorquer does not help either (0.2 and 0.4 A·m² give the same time) |
| Capture after deployment | All 16 random releases captured, 0.1 to 2.8 orbits (median 1.5) after the boom latched. Standard case 1.1 orbits. Spin about the boom stays under 3.5 °/s |
| Deploying while still tumbling | One run, boom opened 60 s after release at 8.5 °/s: captured 2.3 orbits after latching. Spin about the boom up to 6.2 °/s |
| Reliability studies | **Pending**: being rerun for 10 stages. Results go in `studies/results/reliability_prototype_assembly1_*.json` |

### Solar (both tools)

| Check | Result |
|---|---|
| Cell area | 66 cm² (20 faces × 331 mm²) |
| Full Sun on one side | 0.65 W (silicon scrap cells at 15.5% and 40 °C) |
| Orbit average, simulated attitude | 0.14 W (Sun in the orbit plane) to 0.47 W (Sun 75° off it) |

### What the two failures mean

- **Latch too fast.** Options, roughly from cheapest:
  - a softer latch stop (a rubber or spring bumper);
  - a weaker spring, which the Spring Sizer can find;
  - stiffer pins (PEEK was close at 20 stages; steel moves the weak point to the links);
  - a smaller gap between the caps (a shorter pin span bends less).
- **Spring margin by the standards.** The standards assume friction is badly uncertain. Measuring the real
  friction (`testing/01_pin_friction.md`) lets you use the smaller factors the standards allow for measured
  values. Two springs (redundancy) and a small kickoff spring also help.

## 9. Inputs that are still guesses

These numbers drive the results and nobody has measured them yet. Measuring them is the most valuable thing
the next team can do.

| Input | Value used now | Why it matters | How to measure |
|---|---|---|---|
| Pin and slot friction | PTFE in cap, μ 0.10 (band 0.04 to 0.20) | Decides the spring margin and deploy time | `testing/01_pin_friction.md` |
| Spring force curve | 13.6 mN rated, ±10% | Decides deploy time and latch speed | `testing/02_spring_pull.md` |
| PLA strength and stiffness | 31.5 MPa, 1.2 to 3.5 GPa | Decides link strength and latch stiffness | `testing/03_pla_coupons.md` |
| Residual magnetism of the spacecraft | 0.01 A·m² (studies sweep 0.001 to 0.1) | Decides pointing | `testing/04_residual_dipole.md` |
| Latch stop stiffness | worked out from pin bending | Decides the latch impact force | `testing/06_latch_accel.md` |
| Layer gap | 7 mm (estimate 5 to 9 mm) | Pin bending at the latch | Measure on the build |
| Cap material and size | PLA, 6 mm × 4 mm | Pin support and friction | Decide, then set in Design |
| Magnetorquer strength | 0.2 A·m² per axis | Detumble and pointing | Avionics datasheet |
| Working solar pieces | 60% of the free face | Power | Count and test the pieces |
| Orbit and launch date | 550 km, 51.6° | Sun angle, drag, magnetic field | Launch provider |
| Attitude knowledge | Perfect (no sensor noise) | Pointing accuracy | Avionics sensor list and datasheets |

After a ground test, run its fitting script, then `python testing/apply_measurements.py`. That writes
`testing/measured/deploy_lab_params.json` (load it in the Lab's Design tab) and `config/measured.yaml`
(for ggsim).

## 10. What to do when the hardware changes

1. **Commit** the current state: `git add -A && git commit -m "before <change>"`.
2. **Lab:** open the Design tab, change the values, press Apply. Read the banner and the charts.
3. **ggsim:** change the same values in `config/prototype_assembly1.yaml`. Keep a comment saying what
   changed and when.
4. **Run the quick check:** `ggsim run config/prototype_assembly1.yaml` and look at the pointing fraction and
   the worst tilt.
5. **Rerun the affected studies:** usually `solar_boom.py`, `mission_detumble.py` and both reliability runs.
   Rebuild the replay with `python studies/replay_src/build_replay.py`.
6. **Update the numbers** in this guide (section 8) and in `START_HERE.md`.
7. **Commit** the results with a message that names the change.

If you change the stage count or the boom length, expect the pointing to change a lot: the stabilizing
effect grows roughly with the square of the length. Check the controller gains (`control.kp_orbit_mult`,
`control.kd_orbit_mult`) as well.

## 11. How we know the simulations are right

Three levels of checking, all repeatable:

1. **Verification suite** (`python verification/run_all.py`, 46 tests, about 10 minutes). Each test compares
   the code with a reference that shares no code with it. Examples:
   - the linkage geometry derived separately in SymPy;
   - a 125-equation force balance of every link;
   - the gravity-gradient torque summed in 40-digit arithmetic;
   - NASA's Basilisk simulator;
   - the IGRF magnetic field model and the NRLMSIS atmosphere model;
   - closed-form solutions.

   All 46 pass. See [verification/README.md](../verification/README.md) and `verification/results.json`.
2. **Comparison with published results** (30 Nov 2026):
   - libration frequencies match the textbook values to 0.3%;
   - detumble time and the rate it settles to match published CubeSat studies;
   - deployment-time scaling and eclipse fraction match the formulas exactly.

   See [findings/test_batch_30nov.md](findings/test_batch_30nov.md).
3. **Unit and regression tests**:
   - `pytest` (about 100 tests);
   - `node deploy_lab/tests/check_engine.js` (14 checks);
   - `deploy_lab/tests/test_golden.py`, an independent Python twin of the Lab that must reproduce saved states.

**What this proves and what it does not.** The tests show the code solves its equations correctly and that
the equations match physics and reference models. They do not show the inputs match the hardware. A
perfectly solved simulation of the wrong friction is still wrong. Section 9 lists what to measure.

## 12. What the simulations do not cover

- **Sensor noise and attitude estimation.** ggsim's controller knows the true attitude and rate.
- **Deployment while the spacecraft spins**, in detail:
  - the Lab includes the spin's energy (Design, "Body turning when deployment starts");
  - it does not include the sideways forces on the boom from the spin;
  - ggsim treats the deployment as a fixed motion.
- **Flexible links during deployment.** The Lab treats links as rigid. ggsim has a separate vibration
  model for the open boom.
- **Cover-glass losses on the solar cells** at grazing Sun angles, and an accurate Earth-albedo model.
- **Wear, temperature effects on friction, vacuum cold welding.**
- **The launcher's release mechanism.** The tip-off rate is an input (10 °/s, a typical upper bound).

## 13. Known problems and next steps

In rough order of importance:

1. **Latch impact too fast for PTFE pins** (section 8). Design change needed.
2. **Spring margin below the standards.** Measure friction, consider two springs and a kickoff spring.
3. **Pointing depends strongly on residual magnetism** with 10 stages. Measure the spacecraft's dipole
   early. If it is above about 0.01 A·m², raise the controller gains further or add compensation.
4. **Reliability studies for 10 stages** are pending (being run on 1 Dec 2026).
5. **The Present tour** in the Lab still describes the 20-stage design.
6. **The two tools have separate geometry.** If you change link sizes, change them in both. Also: ggsim's mission model opens the boom over a fixed 110 s (`mission.py`, `deploy_duration_s`), from the 20-stage design; the Lab says 45 s for 10 stages. Set it to 45 before the next mission study. The effect on capture is expected to be small
7. **Sensor noise** is not modelled. Add it once avionics confirms the sensors.

## 14. Troubleshooting

| Problem | Cause | Fix |
|---|---|---|
| Every reliability run fails with `No module named 'pymsis'` | The worker processes use a different Python than the one you installed into, often because `.venv` mixes two Python versions | Delete `.venv`, make it again with one Python, and set `PYTHONPATH` to the venv's site-packages (see `run_reliability.sh` in the project folder for an example) |
| A long study seems stuck, nothing prints | The reliability scripts print only at the end | Check CPU with the `ps` command in section 7 |
| A long run stopped when the laptop closed | Sleep pauses everything | Keep the lid open and use `caffeinate -i` |
| Pasting a block of commands garbles them | The terminal mixes the pasted lines | Put the commands in a `.sh` file and run `bash file.sh` |
| A failed run overwrote result files | The scripts save even when every run failed | `git checkout -- studies/results/` puts them back |
| The Lab's 3D view is blank | Very old browser or WebGL turned off | Use a current Chrome, Safari or Firefox |
| The Lab says "Working out" for a while | The spring-margin and restart checks run in the background | Wait about 20 s; slower on older laptops |
