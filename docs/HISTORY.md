# History and decisions

Why the design and the tools are the way they are, in order. The full reports are in [findings/](findings/).

## Before November 2026

ggsim versions up to 0.5 modelled a rigid boom deployed by a prescribed motion, the orbit environment (IGRF
field, NRLMSIS atmosphere, solar pressure) and a magnetorquer PD controller, checked against the requirements
document `GG_Boom_Sim_Requirements_RevC.pdf`. A side-pocket boom layout was also studied
(`config/side_pocket.yaml`, `studies/side_*.py`).

## 7 November: Assembly 1

The first built prototype: 20 stages of 90 × 10 × 5 mm links with 3 mm stainless steel pins in the link holes.
The Lab's "Assembly 1 (7 Nov 2026)" preset records it.

## 7 and 8 November: ggsim 0.6 and the verification suite

- Added the flexible boom model, panel aerodynamics, hysteresis rods and the reliability tools.
- Built the verification suite against independent references (SymPy, Basilisk, 40-digit arithmetic):
  36 tests, all passing after 8 numerical fixes. Later features added 10 more (46 now). See [findings/verification_results.md](findings/verification_results.md).
- Reliability with 20 stages: 59/59 captures, median tilt 2.2°. See
  [findings/ggsim_v06_reliability.md](findings/ggsim_v06_reliability.md).

## 9 November: team feedback

The team asked for: the stowed length, PTFE pins, solar cells on the links, and what happens after release
from the launcher. These became the 18 November work.

## 18 November: PTFE pins in caps, stowing, solar, detumble (v0.6.2)

- **Pins changed to PTFE in PLA caps** to reduce friction. This became the Lab's default design. The cost: PTFE
  bends easily, so pin bending at the latch became the weakest point.
- **Stowed length** worked out from the link geometry. 20 stages folded to 374 mm, too long for 2U.
- **Solar cell pieces** on the links: layout, shading and orbit-average power, in both tools.
- **Mission model** in ggsim: tumble, B-dot detumble, deploy on a rate trigger, capture.

See [findings/v062_stow_pins_solar_detumble_findings.md](findings/v062_stow_pins_solar_detumble_findings.md).

## 28 November: spin at deployment

The Lab assumed the spacecraft was still while the boom opened. Added the energy a slowly turning spacecraft
puts into the latch (Design, "Body turning when deployment starts"). Sideways forces from the spin are still
not modelled.

## 30 November: display rework, literature tests, boom-axis damping

- Rebuilt the Lab's display around six questions with yes or no answers, a live readout, jump buttons and
  "Why" links from the banner to the chart that explains it.
- Built the Boom Tumble Replay.
- Ran a test batch against published results and a usability review. Physics matched; the usability
  problems found were fixed. See [findings/test_batch_30nov.md](findings/test_batch_30nov.md).
- **Found the boom spinning about its own axis** after deployment with the old controller. Added boom-axis
  damping (`kd_boom_axis_mult: 0.1`). Capture then took 0.5 to 1.9 orbits in all 16 random releases.
- The 8 November reliability results were made with the old controller, so they were marked stale.

## 1 December: 10 stages

- **Changed from 20 stages to 10** so the boom fits in 2U: 209 mm folded instead of 374 mm.
- The boom is half as long, so the gravity-gradient stabilization is 4.7 times weaker. With the old gains,
  pointing fell to 49% because of the residual dipole.
- **Doubled the controller gains** (`kp_orbit_mult 4`, `kd_orbit_mult 8`): pointing back to 97%.
- Deploys faster (45 s instead of 109 s) and arrives at the latch slightly faster (4.85 instead of 4.52 cm/s).
- Mission study rerun for 10 stages: detumble 44 to 99 min, all 16 random releases captured 0.1 to 2.8 orbits
  after latching. Replay rebuilt.
- Reliability studies started for the 10-stage design.

## Decisions still open

- How to slow the latch impact (softer stop, weaker spring, stiffer pins, smaller layer gap).
- Whether to accept the spring margin after measuring friction, or add a second spring.
- What residual dipole the spacecraft really has, and whether the gains need to go higher.
