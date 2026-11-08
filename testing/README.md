# Ground tests that feed the simulations

The simulations are only as good as five inputs nobody has measured yet. Each test below has a procedure,
a CSV template to fill in, and a fitting script that writes a small JSON file to `testing/measured/`.
`python testing/apply_measurements.py` then turns everything in `measured/` into:

- `testing/measured/deploy_lab_params.json`: load it in the Deployment Lab (Design view, "Load measured
  parameters"); it narrows the friction band, replaces the rated spring with the measured curve, and sets the
  PLA strength, modulus and latch stiffness.
- `config/measured.yaml`: overrides for ggsim (`ggsim run config/prototype_assembly1.yaml --set ...` or merge it).

| # | Test | Template | Script | Replaces |
|---|---|---|---|---|
| 1 | Pin-joint friction, static and sliding | `pin_friction.csv` | `fit_pin_friction.py` | friction band mu 0.2-0.5 (assumed) |
| 2 | Constant-force spring pull, both directions | `spring_pull.csv` | `fit_spring.py` | rated force +/-10%, ramp model |
| 3 | PLA coupons from the flight printer | `pla_coupons.csv` | `fit_coupons.py` | 31.5 MPa, 1.2-3.5 GPa (literature) |
| 4 | Residual dipole of the assembled spacecraft | `dipole.csv` | `fit_dipole.py` | 0.001-0.1 A m^2 sweep |
| 5 | Flat deployment, filmed (5-10 runs) | `deployment_runs.csv` | `vv20_deployment.py` | nothing: this is the validation |
| 6 | Latch accelerometer, during test 5 | `latch_accel.csv` | `fit_latch.py` | stop stiffness 1.73 MN/m (analysis) |

Order: 1, 2 and 3 first (cheap, a day each). 5 and 6 together once the boom is built. 4 when the bus is assembled.
All scripts take `--csv` (default: the template) and print what they fitted. They need Python 3.10+, numpy, scipy;
`vv20_deployment.py` also needs Node.js (it runs the Deployment Lab engine).

Standards these follow: ECSS-E-ST-33-01C Rev.2 4.7.5.3.1c (friction "measured" only from an approved test
procedure, which this folder is the start of), ASME V&V 20 (validation comparison), NASA-STD-7009B (input pedigree).
