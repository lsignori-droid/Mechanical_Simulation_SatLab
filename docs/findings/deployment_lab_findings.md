# Pantograph Deployment Lab: findings (8 Nov 2026, v4)

> Copied from the project notes on 1 Dec 2026. **Superseded in part**: written for Assembly 1 (20 stages,
> steel pins in printed holes) before the PTFE pins in caps (18 Nov) and the 10-stage design (1 Dec). Still
> useful for the friction bands per joint type, the Sobol sensitivity results and the list of what has to
> change, which is still current.

Prototype: Assembly 1.step, 20 stages, 90 x 10 x 5 mm links (pitch 77.3 mm, 3 mm holes), stowed 77.73 deg,
latched 10 deg, 600 g top section, 2.5 kg body, spring on the bottom pins (B pulled toward A).

## v4: materials and joint are inputs
- Deploy panel selectors: link material (PLA, PETG, acrylic, carbon plate, Al 6061/5052/7075, stainless 304,
  mild steel 1018, brass C360, Ti-6Al-4V), pin material (stainless 304/316, hardened 416/420 and steel dowels,
  mild steel, brass, Ti, Al 7075), joint type.
- Joint type sets the friction value and band (typical handbook ranges): steel pin in printed hole dry
  0.20-0.50; metal in metal dry 0.35-0.80; greased 0.06-0.20; PTFE bushing 0.04-0.20; oil-impregnated bronze
  0.08-0.20; MoS2 film 0.03-0.15; miniature ball bearing 0.002-0.02. Typing a mu makes it Custom; importing
  measured friction makes it Custom.
- Factor on ultimate is automatic: 2.0 non-metals (NASA-STD-5001B, discontinuities), 1.4 metals; can be
  overridden under Design.
- Example (13.6 mN, orbit): Al 6061 links + stainless 304 pins + PTFE bushing latches in 107 s but at 4.3 cm/s
  against a 1.19 cm/s limit (margin -73%, pin bending at the stage 1 centre pin). Stiff metal links make the
  latch stop stiffer, so the latch bumper matters even more with metal links.

## v3 results with PLA links (nominal 13.6 mN, orbit)
- Deploys in 218 s at 3.44 cm/s; latch limit 2.82 cm/s, link 1+ at latch impact margin -18%.
- Motorization: ECSS -86% (passes only below mu 0.020); NASA -65%.
- Any motion from stowed needs mu < 0.615. No spring works over the whole 0.20-0.50 band.
- Sobol sensitivity: mu drives deploy time (S1 0.98) and latch speed (S1 0.73); link E_hi drives the strength
  margin (S1 0.59).

## Model
- Strength: link allowable = min(yield/FS, UTS/FS_u); buckling at E_lo; stop stiffness at E_hi; hole
  shear-out check.
- Friction: Coulomb at every pin and both slots; continuation in mu, plain iterations, then Anderson;
  optional pin bending term, preload, worn-pin factor.
- Motorization: ECSS-E-ST-33-01C Rev.2 and NASA-STD-5017B Eq. 4-1, both at worst-case mu.
- Sizer: weak end at mu_hi, strong end at mu_lo. Monte Carlo 300 runs with Clopper-Pearson reliability.
  Measured spring curve and parameter import.

## What has to change
1. Low-friction joints (bushings, PTFE, MoS2), then measure mu (`testing/01_pin_friction.md`).
2. A latch bumper so latch impact is not the limit.
3. Redundant constant-force springs (ECSS 4.7.5.3.2f) and a kickoff spring (NASA DDMR 59).
4. Measure and import: pin friction, spring curve, link coupons if printed, latch acceleration, air-table
   deployment runs.

## Validation
Link volume and inertia match CAD; bench energy balance 0.08%; Python twin agrees via golden vectors; engine
checks pass (incl. material and joint presets); offline build verified in headless Chromium with network
blocked. Fresh-clone check 8 Nov: clean venv install, 100 pytest pass, `ggsim run
config/prototype_assembly1.yaml` 23 s, `Run ggsim.command` sets up from scratch.
