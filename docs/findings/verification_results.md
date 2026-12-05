# Verification of the Deployment Lab and ggsim (8 Nov 2026, v0.6.1)

> Copied from the project notes on 1 Dec 2026. At that point the suite had 36 tests; the N1 to N10 tests for
> later features bring it to 46, all passing. Numbers quoted are for the 8 Nov design (20 stages, PLA links,
> steel pins). The live record is `verification/results.json` and `verification/README.md`.

Suite: `verification/run_all.py` (writes `verification/results.json`).

## Result
36/36 pass after 8 fixes. No equation of motion was wrong; all fixes were numerical or bookkeeping, and no
headline number moved by more than 0.12 deg (ggsim max tilt 4.62 -> 4.51 deg; Lab 218.013 s, 3.440 cm/s,
ECSS -86.6%, NASA -66.5%, link margin -18.1% unchanged to 1e-6).

## Evidence (levels)
- Derivation: SymPy re-derivation of geometry, Jacobians, M(alpha) base-fixed and free-floating (1e-15);
  125-equation Newton-Euler = Lagrange (1e-14); friction generalized force by virtual work (1e-13); exact
  gravity-gradient sum in 40-digit arithmetic (dropped term O(size/r) only).
- Code: energy quadrature deploy time/latch speed (3e-8), SciPy Lagrangian integration (1e-10 rad), Coulomb
  full Newton solve (5e-9), breakaway limit equilibrium (1e-13), latch contact ODE (1e-6), lever law, strength
  by hand, ECSS/NASA-STD-5017B (Table 1 factors confirmed in the approved standard), Clopper-Pearson; ggsim
  librations, Jacobi 7e-14, torque-free closed form 4e-12, momentum through deployment 3e-10, LGVI order 2.00,
  Euler-Bernoulli 2e-6, hysteresis loop 8e-9.
- References: Basilisk 2.12 4e-12 deg (GG) and 0.02 deg (GG + 0.01 A m^2 dipole, limited by Basilisk's
  once-per-step field update; shrinks with its step); IGRF-14 0.001 nT; NRLMSIS 2.1 0.005%.

## Fixes
1. Lab orbit mass table linear -> 4th-order interpolation (3e-6 -> 9e-13).
2. Lab friction iteration tolerance 1e-8 -> 1e-9 (pin forces 3e-6 -> 5e-9).
3. Rounded-link polar inertia missing semicircle-centroid term (2.3%; not the default shape); also in the
   Python twin; golden states regenerated.
4. params(): explicit link/pin properties were silently replaced by the material preset; now mean Custom.
5. ggsim field table linear -> cubic (7e-5 -> 6e-9); moved a near-separatrix spinning case 3 deg in 3 orbits.
6. IGRF shell bilinear -> bicubic (6 nT -> 0.001 nT).
7. NRLMSIS: exact geodetic altitude (was 23 m off) and log-cubic interpolation (0.28% -> 0.005%).
8. Basilisk comparison compared samples up to 2 s apart; this, plus 5 and Basilisk's step, was the whole
   2.5% "dipole gap".

## Correction to an earlier statement
The old static-friction check was not wrong for this design: in orbit with no pin clamping, sticking at rest is
impossible for static mu below about 1.4, so static mu had no effect under either check. The new
limit-equilibrium check differs only where both stick and slip are possible (it picks stick).

## Not proven (needs hardware)
Pin/slot friction (dominant), pin clamping preload (2 mN/pin needs a 394 mN spring), spring curve, link
material and latch stiffness, Coulomb law at mN loads, rigid-link assumption, flight residual dipole. Orbit
force sweep omits bus rotation: 0.16% of pin loads (D7c).
