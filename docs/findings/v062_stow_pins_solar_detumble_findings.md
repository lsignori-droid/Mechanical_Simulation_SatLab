# v0.6.2 findings: stowing, PTFE pins in caps, solar shards, tumbling and detumble (18 Nov 2026)

> Copied from the project notes on 1 Dec 2026. Written for the **20-stage** design; the current design has 10 stages (see [GUIDE.md](../GUIDE.md), section 8). The methods still apply; the numbers are for 20 stages.

Answers the 9 Nov team notes (see `team_feedback_2026-11-09.md`). Lab = Pantograph Deployment Lab, defaults now the
"PTFE pins in caps (18 Nov 2026)" design; the "Assembly 1 (7 Nov 2026)" preset keeps the old configuration.

## 1. Stowing closed (fit in 2U, 227 mm)
- Same-layer links of neighbouring stages are l sin a cos a apart. With 77.3 mm pitch, 10 mm links and 0.5 mm clearance they touch at 82.12 deg.
- At that limit 20 stages stow to 256 mm (links, end overhang, top section, base bar). That is 29 mm over 2U. 17 stages fit.
- At the old 77.73 deg the stack is 374 mm.
- Stowing that closed needs a kickoff spring at pin B, because the main spring's turning force goes as cos a. Sized at the weakest spring and highest friction: 2.99 mN over 5 mm.
- Lab: quick panel "Stowed link angle", "Stow at the limit", "Size kickoff spring"; verdict row "Fits when stowed".

## 2. PTFE pins in caps
- Inputs: pin 3.5 mm PTFE; caps of variable OD, length and material (default PLA 6 x 4 mm); layer gap 7 mm (range given 5-9 mm).
- Model: the pin spans the gap between caps as a fixed-guided beam: deflection F L^3 / (12 E I), end moment F L / 2, stiffness 12 E I / L^3.
- At a 7 mm gap: 7.76 um per N, 1.29e5 N/m.
- The latch impact fails pin bending with PTFE: margin -82%, allowed arrival 0.82 cm/s vs 4.5 cm/s.
- PEEK pins are close (-16%). Stainless pins move the weak point to link stress (-35%).
- ECSS -85% and NASA -62% with PTFE friction (mu 0.10, band 0.04-0.20).

## 3. Solar shards on the outer link faces
- Shards: silicon scrap cells (broken mono/poly offcuts sold by weight, 0.5-0.6 V per piece, test each). Defaults: 15.5% AM0, -0.45%/C, 40 C.
- Alternative cells in both programs: Spectrolab TASC (2.277 cm2, 27% AM1.5) and SolarBIT KXOB25-05X3F.
- Placement: 60% of the free face between 8 mm hole keep-outs, about 331-345 mm2 per face, 40 faces, 132-138 cm2. One side faces the Sun at a time: 1.30-1.36 W in full Sun (2.27 W with TASC).
- Orbit average at 550 km, with body and top-section shading and albedo, ideal attitude (boom to zenith):

| beta | yaw 0 | yaw 30 | yaw 60 | yaw 90 |
|---|---|---|---|---|
| 0 | 0.59 | 0.52 | 0.33 | 0.06 |
| 30 | 0.53 | 0.50 | 0.42 | 0.48 |
| 60 | 0.37 | 0.48 | 0.80 | 0.92 |
| 75 | 0.22 | 0.65 | 1.11 | 1.27 |

- Simulated attitude (magnetorquer PD): the yaw is not held and wanders, giving 0.40 / 0.44 / 0.56 / 0.71 W at beta 0 / 30 / 60 / 75.
- If the controller can hold yaw: 0 deg below beta 35, 90 deg above.
- The body shades the lower links: about 8% loss at yaw 0. Albedo adds about 0.05 W.
- Lab: Solar tab plus shards drawn on the links in 3D. ggsim: `ggsim.solar`, `studies/solar_boom.py`.

## 4. Tumbling, detumble, deployment, capture
- Magnetorquers on all three axes, 0.2 A m2 per axis default (CubeSpace CR0002 class).
- B-dot reads the magnetometer with the torquers off for 0.2 s of every 1 s.
- Tip-off up to 10 deg/s (EXOpod bound).
- Deploy trigger: rate under 0.5 deg/s for 10 min.
- Nominal case (10 deg/s): 94 min to the trigger. The boom latches 110 s later and is captured (inside 10 deg for a full orbit) 0.55 orbits after that.
- Monte Carlo, 16 runs (1-10 deg/s, random axis and attitude): all captured.
  - Detumble: 64-194 min (median 148).
  - Capture: 0.22-1.19 orbits after latching.
- The B-dot gain sets the detumble time, not the dipole size: 0.2 and 0.4 A m2 give the same 94 min at the textbook gain.
  - Gain x2: 52 min. Gain x4: 43 min.
  - A 0.05 A m2 torquer: 122 min.
- Spin about the boom: while capturing, the PD spins the craft about the boom up to 8.6 deg/s, because that axis has 1/175 of the inertia of the others.
  - `control.kd_boom_axis_mult` 0.1 cuts the spin to 2.0 deg/s; capture then takes 0.87 orbits instead of 0.55.
  - 0.3: 0.5 deg/s and 1.9 orbits. 1.0: 0.4 deg/s and 2.3 orbits.
- Deploying 60 s after release while still turning: one run, captured 0.66 orbits after latching.
  - The rate across the boom drops about 26 times as it opens; the 9 deg/s spin about the boom stays.
  - Latch loads under spin are not modelled in the Lab.
- 3D replay page: "Boom Tumble Replay" artifact. ggsim: `ggsim.mission`, `studies/mission_detumble.py`.

## 5. Deploying while the craft turns (added 28 Nov)
- Lab inputs: body rate when deployment starts (°/s) and its axis (x: end over end in the boom's plane, y: end over end across it, z: about the boom). Orbit only; the turn axis is held fixed in the body (no nutation).
- The rotation slows as the boom opens and gives its energy to the mechanism (amended potential 1/2 H^T IL^-1 H).
- At 10 °/s end over end: latch 4.52 -> 6.44 cm/s, deploy 109 -> 28 s, latch impact 11.2 -> 15.9 N, 0.59 mJ from the rotation (77% of the spring's work). At 2 °/s: +2% latch speed. About the boom: no effect.
- Sideways (Coriolis) force not modelled: about 9 mN on the top at 10 °/s, about 0.2 MPa in the root links.
- Verified by N10 (energy quadrature with the reference inertia, 4e-8). Full suite 46/46.

## 6. Spin about the boom (30 Nov)
- With the v0.6.2 controller the spin about the boom never dies (0.67 deg/s after 7 orbits).
- Prototype config now uses control.kd_boom_axis_mult 0.1: peak 2.0 deg/s, 0.04 deg/s after 7 orbits, tilt under 9.5 deg; capture 0.87 orbits after latching (was 0.55). Monte Carlo 16/16 captured, 0.48-1.91 orbits.
- Test batch and UI fixes: `test_batch_30nov.md`. Verification 46/46 after the change.

## Verification
- `verification/test_n_new_features.py` (N1-N10), all pass. Run together with D1-D17 and G1-G12 by `run_all.py`.
- The checks and their references:
  - Stow contact by polygon search (1e-13).
  - Pin bending by beam FE (2e-10).
  - Kickoff threshold by full simulation (+3% deploys, -3% stalls).
  - Shard areas by raster (3e-4); no overlaps.
  - Power vs closed forms (1.3e-3, from the 720-point orbit) and Lab = ggsim (7e-15).
  - Shading vs hand geometry (exact).
  - Albedo view factor vs closed forms (9e-6).
  - B-dot momentum along B conserved (1.4e-9).
  - Mission RK4 vs DOP853 (1e-7).
  - Momentum through a deployment while tumbling (4.7e-10).
- Fixed during verification: shard cut lines overlapped (each piece bent its shared cut differently) and the first piece could reach into a hole keep-out.

## Open
- Hardware inputs: cap material and size, real gap, shard yield, magnetorquer dipole, flight B-dot gain, whether yaw is controlled.
