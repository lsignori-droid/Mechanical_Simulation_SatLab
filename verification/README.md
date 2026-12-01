# Verification suite

```bash
python verification/run_all.py          # about 11 minutes, writes verification/results.json
```

Each test checks the Deployment Lab (`deploy_lab/src/engine.js`, called through `bridge.js`) or ggsim against a reference
that does not share code with it. Tolerances are fixed in the test files and were set before the first run.

| File | Tests | Reference |
|---|---|---|
| `ref_mech.py` | | Pantograph built from the link-length constraints in SymPy; generalized mass by kinetic energy; free-floating mass by minimising kinetic energy over the bus velocities (zero momentum) |
| `ref_ne.py` | | All 125 Newton-Euler equations solved at once; Coulomb friction by Newton's method with continuation in mu |
| `test_d01_d06_mechanics.py` | D1-D6 | Joint positions, Jacobians, M(alpha) and dM/dalpha, SciPy integration of the Lagrangian, energy quadrature for deploy time and latch speed, total momentum |
| `test_d03c_link_shape.py` | D3c | Link area and polar inertia by integrating the outline (both end shapes) |
| `test_d07_d11_forces_friction.py` | D7-D11 | Pin forces, friction by virtual work, Coulomb solve, breakaway (limit equilibrium), friction share and self-locking |
| `test_d07c_orbit_sweep.py` | D7c | Size of the bus-rotation forces the planar orbit sweep leaves out |
| `test_d12_d17_latch_strength_numerics.py` | D12-D17 | Contact ODE for the latch, lever law, strength formulas by hand, convergence, ECSS and NASA-STD-5017B margins, Clopper-Pearson and sampling |
| `test_n_new_features.py` | N1-N10 | Stow contact by polygon search and stowed length by outline extent; pin bending by a beam finite-element model; kickoff threshold by full simulation; shard areas by rasterising; boom power vs closed forms and Lab vs ggsim; shading by hand geometry; albedo view factor vs closed forms; B-dot momentum along the field; mission RK4 vs DOP853; momentum through a deployment that starts while tumbling; latch time, speed and rotation energy when deploying while turning, vs energy quadrature with the reference inertia |
| `test_g_ggsim.py` | G1-G12 | Exact gravity-gradient sum (40-digit), closed-form librations, Jacobi integral, torque-free solutions, quaternion kinematics, momentum during deployment, orbit invariants and J2, IGRF-14 / NRLMSIS 2.1 / flat-plate formulas, LGVI, Basilisk, Euler-Bernoulli, Flatley-Henretty |

G10 reads `studies/results/basilisk_crosscheck.json`; regenerate it with `python studies/basilisk_crosscheck.py` (needs `pip install bsk`).

Needs: node, numpy, scipy, sympy, mpmath, pymsis, ppigrf (`pip install -e ".[dev]"`).

What this proves and what it does not: the tests show that the code solves its stated equations correctly and that
those equations reproduce classical mechanics and reference models. They do not show that friction, spring force,
latch stiffness or material strength match your hardware; those are inputs, measured with the procedures in `testing/`.
