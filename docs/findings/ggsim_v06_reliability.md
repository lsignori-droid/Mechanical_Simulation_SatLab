# ggsim v0.6 reliability results (7 Nov 2026)

> Copied from the project notes on 1 Dec 2026. **Superseded**: these runs used the 20-stage design and the
> controller before 30 Nov (no boom-axis damping, single gains). The 10-stage reruns are pending; when they
> finish, their results are in `studies/results/reliability_prototype_assembly1_{capture,dipole}.json` and in
> [GUIDE.md](../GUIDE.md), section 8. Kept for the method and as a comparison.

Config: config/prototype_assembly1.yaml (20 stages, PLA, J2 orbit ecc 0.001, NRLMSIS mid activity, panel aero,
per-surface SRP, magnetorquer PD). 8 orbits per run, requirement tilt within 10 deg, evaluated after 3 orbits.

## Capture / inversion (random initial attitude and rates), 59 runs
- 59/59 captured and compliant, 0 inversions. Tilt RMS median 2.21 deg, p95 2.47 deg.
- Demonstrated: 95% reliability at 95% confidence. 99/95 needs 299 failure-free runs.

## Residual dipole sweep 0.001-0.1 A m^2, 59 runs
- All 59 captured; 42/59 compliant.
- Every run at or below 0.0288 A m^2 compliant (tilt RMS <= 6.1 deg); every run at or above 0.0295 A m^2
  failed, rising to 28 deg RMS near 0.09 A m^2.
- Residual dipole budget for this design: about 0.025 A m^2 with margin. Measure it
  (`testing/04_residual_dipole.md`, `fit_dipole.py`) before the magnetic design is frozen.
