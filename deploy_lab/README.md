# Pantograph Deployment Lab

Browser app that simulates the side-pocket pantograph boom (prototype `Assembly 1.step`) deploying under a
constant-force spring on the bottom pins. Open `Deployment Lab.html` (works offline), or choose 7 in
`Run ggsim.command`.

Views: **Deploy** (3D animation, pin loads, synced charts, verdicts), **Spring sizer** (window of spring
forces that pass at both ends of the spring tolerance and friction uncertainty, strip calculator, Monte
Carlo), **Mass & inertia** (CM, inertia tensors, every point mass), **Design** (every variable),
**Validation**, **Present** (7-scene walkthrough).

## Model
- One coordinate, the link angle α. Lagrange's equation with the exact generalized mass of all 40 links,
  62 pins, slider and top section. Orbit: free-floating with zero momentum (bus rotates in reaction).
- Pin forces: top-down Newton-Euler sweep. Coulomb friction μ·r·|R| at every pin (relative rotation
  counted) and μ·N in the slots at B and D, solved together with α̈ (Anderson-accelerated iteration).
  Static friction start test at rest.
- Constant-force spring behind pin A, ramping to full force over 1.25 drum diameters, ±tolerance.
- Latch as an impact on a stop of stiffness k (default: pin B bending in series with chain stretch).
- Strength at FS 2 on yield: pin shear, pin bending, hole bearing, link bending + axial on the net section,
  Euler buckling of half-links. Adaptive Dormand-Prince 5(4) integration.

- Motorization margins (v0.6): ECSS-E-ST-33-01C Rev.2 4.7.5.3.1d in full (factor 2 on the factored resistances,
  friction/hysteresis/harness x3, or x1.5 with approved measurements; spring derated x0.8) and NASA-STD-5017B
  Eq. 4-1 with its Table 1 factors, along the whole stroke, friction at the high end of the band, kinetic
  energy not counted, gravity only in ground-test environments.
- Strength (v0.6): links on the weakest-direction ultimate strength / 2.0 at holes (NASA-STD-5001B, non-metals),
  hole bearing and shear-out, buckling at the low end of the modulus band, latch stiffness at the high end.
- Friction (v0.6): band mu 0.2-0.5 for sizing and Monte Carlo; options for worn pins (4/pi), a pin-bending term
  and axial preload; jams reported as their own outcome; branch connected to mu = 0 selected at cold starts.

## Files
- `src/engine.js` physics engine (browser, Web Worker and Node). `src/app/` UI. `build.py` rebuilds the HTML.
- `reference/deploylab_ref.py` independent Python implementation (one simultaneous Newton-Euler system with its
  own Newton-type friction solve) used to cross-check the engine.
- `tests/check_engine.js` quick checks (CAD mass, force and energy balance, golden states, integrator order,
  margins, reliability bound): `node deploy_lab/tests/check_engine.js`.
- `tests/test_golden.py` the Python twin must reproduce `tests/golden_states.json` (`make_golden.js` rewrites it).
- `tools/run_cases.js` batch runner so Python studies drive the same engine; `tools/export_mbd.js` exports the
  linkage (bodies, joints, spring, friction, expected results) for MotionSolve, Adams, Simscape or Chrono.
- `studies/sobol_deploy.py` Sobol sensitivity (SALib) of deploy time, latch speed and strength margin.

## Measured inputs
`testing/` at the repo root has the six ground tests, their CSV templates and fitting scripts.
`python testing/apply_measurements.py` writes `testing/measured/deploy_lab_params.json`; load it with
"Load measured parameters" in the Design view.

## Assumptions to confirm
Link material PLA (31.5 MPa weakest direction, 1.2-3.5 GPa), friction band mu 0.2-0.5, 600 g top section,
2.5 kg body, latch stop stiffness 1.73 MN/m (analysis).
