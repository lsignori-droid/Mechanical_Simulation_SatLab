# How ggsim works

Model guide for the gravity-gradient boom simulator (CMU 18-873 boom team). It describes what each part
of the code computes, the equations it uses, how it was checked, and what it leaves out. The
requirements it implements are in `GG_Boom_Sim_Requirements_RevC.pdf`; this guide records where the
code has moved past Rev C (drag, magnetic field, magnetorquer, side-pocket geometry, boom vibration).

Updated 6 Oct 2026.

## 1. What the simulator answers

- Does the boom pull the satellite into a stable, Earth-pointing attitude, and how well does it point
  (pitch, roll, yaw, boom tilt split into in-plane and cross-track parts)?
- How do boom length, tip (top section) mass, main body mass and pantograph size change that?
- What force does the actuator need, and is the linkage strong and stiff enough?
- Since 6 Oct 2026: how does the extended boom vibrate, what can shake it, and does that vibration
  disturb the pointing?

## 2. Frames and conventions

- **B (body):** fixed to the main body. Origin at the geometric center of the 2U envelope, axes along
  its edges, +Z toward the end the boom extends from. For the side-pocket design the pocket is on the
  +X face and the scissor plane is the B y-z plane (`pantograph.plane_yaw_deg: 90`), so the pin axis
  (out of the scissor plane) is along B x.
- **LVLH (L):** x along velocity, z toward nadir, y = z x x (negative orbit normal).
- **Attitude:** quaternion q_IB, scalar first. Reported as Euler 3-2-1 (yaw, pitch, roll) of B relative
  to LVLH, and as boom tilt off vertical. Boom tilt does not depend on spin about the boom, which a
  nearly square 2U body barely resists.
- SI units inside the code; degrees only in outputs. Config keys ending in `_deg`, `_km`, `_degps` say so.

## 3. Geometry and mass properties (`pantograph.py`, `massprops.py`)

- **Pantograph:** N stages, each two links of length l crossing at their centers, at +alpha and -alpha
  from the extension axis. Length along the axis L = N l cos(alpha). The two link families sit in two
  parallel layers one link thickness apart. Link mass includes its share of the 3N + 2 pins.
- **Actuation:** the root pins are squeezed together. Ideal force ratio at the actuator
  F_act = N tan(alpha) F_tip, so a nearly flat stowed linkage (alpha about 80 deg) needs a large push.
- **Mass model:** main body (box), every link (slender rod), top section (box, or cube for the older
  tip-mass layout), optional base mass. Inertia about the instantaneous system CM, plus the terms the
  shape change adds to angular momentum: h_s = A(alpha) alpha_dot (Rev C eq. 8).
- **Side-pocket layout:** `pantograph.mount: custom` puts the root at the pocket floor (`mount_z_m`),
  `masses.tip_dims_m` and `tip_offset_m` describe the detached top section centered on the body.
- **Slide layout** (`geometry.type: slide`): the earlier side-plate sketch, a plate pushing the top
  section straight up by a stroke s.

## 4. Attitude equations (`dynamics.py`)

Rigid main body with a prescribed shape change alpha(t) (quintic profile during deployment, fixed
afterwards):

    I w' = T_ext - I' w - h_s' - w x (I w + h_s)          (Rev C eq. 10)
    q'   = 1/2 q (x) [0, w]

- `generalized_force` gives the actuator load on alpha from Rev C eq. 16 (inertia, Coriolis-type terms
  and the gravity-gradient potential), and `squeeze_force` turns it into the root-pin force.
- The Jacobi integral (Rev C eq. 11) is the energy check for a fixed shape in a circular orbit, and the
  separatrix test says whether the energy alone guarantees capture. Both hold only for gravity gradient
  alone: with drag, magnetics or control on, `energy_guarantees_capture` is reported as null.
- `linear.py` gives the small-angle libration frequencies and the stability region. By default it works
  in principal axes, with the largest moment on the orbit normal and the smallest on the vertical (the
  equilibrium a passive satellite settles into), so products of inertia and side-mounted booms are
  handled; `axes="body"` uses the body diagonal as given. Unstable motion is returned as NaN.
- Integration: SciPy DOP853, tolerances in `run`. At 400 to 600 km the controlled motion is chaotic: a
  1e-6 deg change in the start moves a single run's RMS tilt by up to a few degrees near the limit, so
  studies report spreads over several starts (`studies/altitude_510_590.py`).

## 5. Environment and torques (`torques.py`, `environment.py`)

| Torque | Model | Switch |
|---|---|---|
| Gravity gradient | T = 3 mu / r^3 rhat x (I rhat) | `torques.gravity_gradient` |
| Drag | Flat boxes (main body, pantograph strip, top section), Cd 2.2, co-rotating atmosphere, no shadowing. Pantograph seen as an open lattice (`pantograph.drag_area: links`) or a solid strip (`box`) | `torques.aero` |
| Density | NRLMSIS 2.1 band means, low / nominal / high solar activity, 250 to 950 km (an error outside) | `environment.density_case` |
| Magnetic field | IGRF-14 at `environment.field_epoch` (default), tabulated on the orbit's sphere; or a tilted dipole with the IGRF-14 2025.0 moment (7.69e22 A m^2), tilt 9.21 deg and pole longitude -72.76 deg (`field_model: dipole`, used by the dashboard) | `environment.field_model` |
| Residual dipole | m x B with `environment.residual_dipole_Am2`, default 0.01 A m^2 = the proposed requirement (flight values without a requirement: 0.07 to 0.31) | `torques.magnetic` |
| Solar pressure (v0.5) | Flat plates on every face of the same boxes as drag: F = -P A cos(th) [(1 - rho_s) s + 2 (rho_s cos(th) + rho_d / 3) n], P = 4.56e-6 N/m^2, rho_s 0.6 and rho_d 0.2 (assumed, from gg_sim.py). Sun from a low-precision ephemeris at `field_epoch` + t (or fixed by `sun_lambda_deg`), cylindrical Earth shadow, no self-shadowing between boxes, not applied to the flex modes | `torques.srp` |
| Viscous damper (v0.5) | Ideal passive damper, T = -c (w - w_LVLH), `control.type: viscous`, `control.damping_Nms`. A placeholder: a real damper (hysteresis rods, fluid ring) is internal and nonlinear | `control.type` |

Tip crossbar (v0.5): `masses.tip_spread_m` splits the tip mass into two halves at +/- that distance along
body `tip_spread_axis` (each half keeps half the tip box inertia), which adds m s^2 to the two other axes
and gives the boom yaw stiffness. Its drag and SRP box spans both halves. Not available with the flex model.

Disturbance budget (v0.5, `budget.py`, `ggsim budget`): the largest torque each source can make on the
deployed shape (drag along each horizontal body axis at the configured and high density, SRP from 26 Sun
directions, residual dipole times the peak field along one day of the orbit) and the steady pitch tilt
it alone would hold, from 1.5 n^2 (Ix - Iz) sin 2 theta = T. A bound for sizing, not a simulation.

## 6. Magnetorquer control (`control.py`)

Cross-product PD law: desired torque tau = -Kp e - Kd w_rel toward the target frame (bottom of the main
body toward Earth), commanded dipole m = (B x tau) / |B|^2 minus the residual-dipole estimate
`control.dipole_comp_Am2`. If any axis exceeds `m_max_Am2`, the whole vector is scaled so the largest
axis equals it (direction kept). Gains are multiples of orbit rate n; the studies use kp = 2n and
kd = 4n, the highest that stayed stable in testing, so the magnetorquers mostly damp and gravity
gradient supplies the stiffness.

## 7. Outcomes (`outcomes.py`, `sim.py`)

Scored after `outcomes.eval_delay_orbits`:

- **captured:** the boom stays in one hemisphere (tip up or tip down) for the whole window.
- **pointing:** fraction of time with tilt <= `theta_req_deg` (10 deg), compliant if >= `p_req` (95%),
  the boom is captured, and the required end is up (`outcomes.required_end`; `auto` = the controller's
  target, or either end without a controller).
- **settled:** not defined yet (reported as N/A).
- RMS and maximum tilt, libration angles about the captured equilibrium, dominant periods, Jacobi drift,
  mean torque by source and magnetorquer duty.

## 8. Packaging and structure checks (`packaging.py`, `structures.py`)

- Stowed envelope, link interference (l cos(a) sin(a) >= w + clearance), stowed CG against CDS limits.
- STR-01 to STR-04: first-order link stress, pin shear, bearing and buckling for a tip load (by default
  the top section's weight x 1.5 in a vertical 1 g test), with factor of safety 2.
- **STR-05 (first mode) and STR-06 (1 g sag) now come from the finite-element linkage model** in
  section 9 (`structures.fe_modes: true`, the default). STR-05 requires the clamped first mode to be at
  least 10 x the faster of the pitch libration frequency and 1 / deployment time.
- STR-01 to STR-03 include the vertical root reaction (half the tip load) as well as the squeeze force.
- STR-07: launch lock load.
- `ggsim screen` prints the deployment time STR-05 assumed (`deploy.duration_s`, default 60 s, which
  needs a 0.167 Hz first mode; the side-pocket margin of 40x is quoted for a 2-orbit deployment).

## 9. Boom vibration (`flex.py`, added 6 Oct 2026)

### 9.1 Structure model

| Part | Model |
|---|---|
| Link | 3D Euler-Bernoulli frame member: axial, bending in the scissor plane (width w), bending out of the plane (thickness t, the weak axis), Saint-Venant torsion. 2 elements per half link (mesh converged: 1 to 4 elements change the first six frequencies by < 1e-4). Consistent mass. |
| Pin joint | Spring between the two link nodes it joins, acting at the pin. Free to turn about the pin axis. Translation: pin bending across one layer in series with two hole bearings, about 2.5e7 N/m for a 2 mm steel pin in 1.5 mm aluminium links. Rocking about the two axes perpendicular to the pin: bearing of the pin over the hole length, two holes in series, k = E t^3 / 48 per joint (4.8 N m/rad for 1.5 mm links). `flex.joint_fit_factor` scales the rocking stiffness (below 1 = looser fit). |
| Root | One pin fixed to the main body, the other on a slider locked by the actuator (`flex.actuator_k_Npm`, along the slide). With one fixed root pin the top section also moves sideways while the boom extends; the latch-shock field (`latch_state`) follows this, the rigid deployment model assumes a symmetric linkage. |
| Top section | Rigid body joined by one fixed pin and one slider pin (the mirror of the root). |
| Main body | Rigid body with its mass and inertia. |

The FE mass, CM and inertia agree with the rigid mass model (VER-09).

### 9.2 Three sets of modes

- **Clamped** (main body held fixed): the ground test stand case, used for STR-05 and STR-06.
- **Free-free:** the satellite in orbit; the main body swings opposite the boom, so frequencies are
  higher than clamped.
- **Main body fixed in rotation, free in translation:** the basis for coupling into the attitude
  equations (hybrid coordinates, Likins; JPL TM 33-493).

Modes are labeled by where their kinetic energy goes: out-of-plane bending, in-plane bending, axial or
torsion. Low modes come from a shift-invert Lanczos solve so the stiff joints do not spoil their accuracy.

### 9.3 Coupling to the attitude

With mass-normalized modes phi_k, natural frequencies Omega_k and damping zeta (`flex.damping_ratio`,
default 0.5%):

    I w' + delta^T eta'' = T_ext - w x (I w + delta^T eta')
    eta'' + 2 zeta Omega eta' + Omega^2 eta + delta w' = Q

- delta_k is the angular momentum about the system CM of mode k at unit modal rate.
- Q holds the modal forces: the tidal (gravity-gradient) field acting on every node, including its small
  stiffness effect, and drag on the main body, the pantograph strip (spread over the link nodes) and the
  top section.
- Torques on the main body (magnetorquer, residual dipole) enter the first equation only; the
  controller measures the main body, so it sees the boom only through the body's motion.
- `flex.mode: dynamic` integrates the modal coordinates (use short windows, the modes are fast).
  `flex.mode: quasi_static` uses eta = Omega^-2 (Q - delta w'). It is a first-order approximation:
  valid when every mode is far faster than the forcing, which holds in orbit (section 9.5, VER-12),
  but it and the dynamic equations leave out the modal centrifugal and Coriolis terms of order n^2.
  The review estimates those change the micrometer-level steady deflections by 25 to 33%; no
  conclusion depends on them.
- The hybrid equations use the FE model's inertia (the one the modes were built with).
- Fixed shape only: modes are for the deployed boom, and flex cannot run during deployment.

### 9.4 Other outputs

- **Latch shock** (`flex.latch_state`): a deployment that is still moving when the latch catches. The
  extension velocity field is projected onto the locked structure with the mass matrix (keeps angular
  momentum), using 60 modes so the projection converges, then truncated for the dynamic run.
- **Frequency response** (`flex.frf`): top-section motion and body rotation per N m of sinusoidal torque
  on the main body.
- **Free-play** (`free_play`): every pin may shift by half its diametral clearance and rock by
  clearance / link thickness; linear influence on the top section, worst case and RSS.
- **1 g sag** (`ground_sag`): linear deflection with the main body clamped.

### 9.5 Results for the side-pocket design (studies/boom_vibration.py)

Design: 12 stages, 96 mm links, 6 mm wide. "4 mm" = the recommended 4 mm stack, 2.5 kg body, 0.6 kg
top; "8 mm" = 8 mm stack, 0.8 kg top.

| | 4 mm stack | 8 mm stack |
|---|---|---|
| First mode, in orbit (free-free) | 0.85 Hz out-of-plane bending | 2.84 Hz out-of-plane bending |
| First mode, clamped | 0.12 Hz out-of-plane bending | 0.37 Hz out-of-plane bending |
| First in-plane mode, clamped | 0.69 Hz | 0.92 Hz |
| STR-05 (2-orbit deployment needs >= 0.003 Hz) | pass, 40 x margin | pass, 120 x margin |
| Steady bending in orbit (gravity gradient + drag, 400 km) | 14 um at the top section | 1.6 um |
| Latch at 1 cm/s: peak top-section ringing | 3.9 mm, down to 10% in 13 s | 0.7 mm, 4 s |
| Latch: extra body tilt during ringing | 0.26 deg peak, then matches the rigid model within 0.01 deg | 0.05 deg |
| Full magnetorquer torque step | 25 um ringing | 2 um |
| 1 g, boom held out sideways | folds over (linear droop 17 m) | folds over (1.4 m) |
| Loose pins, 50 um clearance (RSS) | 33 mm sideways, 2.8 deg top tilt | 14 mm, 1.3 deg |

What this means:

1. **Vibration does not threaten pointing in orbit.** The slowest boom mode is about 3 decades above
   the fastest attitude motion, the boom bends by micrometers under gravity gradient and drag, and
   latch or torque-step ringing dies out in seconds without changing where the boom ends up.
2. **Keep magnetorquer command and PWM rates away from the first boom modes** (0.5 to 3 Hz for the
   4 mm stack). A 1 Hz update sits next to the 0.85 Hz mode; the steps are tiny, but there is no reason
   to put them on a resonance.
3. **Out-of-plane bending is the weak direction.** The links bend the thin way and the pins rock, so
   pin clamping matters as much as link thickness: a fit factor of 0.1 (loose pins) drops the first mode
   by about 40%.
4. **On the ground the boom cannot hold itself up** at any stack thickness up to 10 mm. Ground
   deployment and handling need an offload rig (this agrees with the earlier 1 g lift check).
5. **Pin free-play is the largest real effect.** With 50 um clearance and thin links each joint can rock
   about 2 deg, which lets the top section sit several centimeters off the boom axis and tilt by
   degrees. That shifts the boom's mass line, so it biases pointing slightly. Preloaded pins (spring or
   wave washers) or tight fits (about 10 um) remove most of it.

Figures: `studies/figures/vib_fig1_mode_shapes.png` to `vib_fig7_orbit_deflection.png`.

### 9.6 Not modeled yet

- **Thermal bending and "thermal twang":** sudden boom bending at eclipse entry and exit. It caused
  anomalous motion on early gravity-gradient satellites (NRL, 1969) and excites all boom modes at once.
  Needs a thermal model of the links.
- Pin free-play as a nonlinear (dead-band) element in the time simulation; it is only a static estimate.
- Friction damping in the joints (amplitude dependent); damping is one constant ratio.
- Vibration during deployment, and the stowed boom's launch vibration modes.

## 10. Verification

| Test | What it checks | Result |
|---|---|---|
| VER-01 | linear libration frequencies vs Rev C eq. 6 and 7 | error <= 1e-9 |
| VER-02 | Jacobi integral over 30 days, GG only | drift 6.5e-11 |
| VER-03 | angular momentum through an asymmetric deployment | drift 2e-12; fails without h_s, as it should |
| Energy | actuator work = kinetic energy change | 5e-7 |
| VER-07 | eq. 12 force ratio by virtual work on the full geometry | 1e-6 |
| VER-08 | frame element: cantilevered beam vs Euler-Bernoulli, both bending planes | < 0.1% |
| VER-09 | FE mass, CM, inertia vs the rigid mass model | mass exact, CM 1e-6 m, inertia within 0.2% |
| VER-10 | hybrid-coordinate equations reproduce the free-free modes | 1e-6 (dense, all modes) |
| VER-11 | modes carry no linear momentum; coupled equations conserve angular momentum | 1e-9 |
| VER-12 | quasi-static modal response vs dynamic, slow forcing | 2.4e-5 relative |
| Dashboard | JavaScript port vs Python on the 600 side-pocket runs | pass/fail agrees on 595 of 600 |

Run `python -m pytest` (fast suite, about 20 s) and `python -m pytest -m slow` (30-day Jacobi run).

## 11. How to run

```bash
ggsim run config/base.yaml --out runs/base                    # attitude run
ggsim screen config/base.yaml                                 # packaging, CG, structures (STR-05/06 from FE)
ggsim modes config/base.yaml -n 6                             # boom modes, free-play, 1 g sag
ggsim run config/base.yaml --set flex.enabled=true --set flex.mode=quasi_static --out runs/flex
python studies/side_pantograph.py --step grid --stages 12     # side-pocket sizing study
python studies/boom_vibration.py --step all                   # vibration study, then plot_boom_vibration.py
```

Flex config keys (`flex.*`): `enabled`, `mode` (dynamic | quasi_static), `n_modes`, `f_max_hz`,
`damping_ratio`, `elements_per_half_link`, `pin_E_Pa`, `joint_k_trans_Npm` and `joint_k_rock_Nmprad`
(null = formula), `joint_fit_factor`, `actuator_k_Npm`, `pin_clearance_m`, `init_eta`, `init_eta_dot`.
Set `run.method` to change the integrator.

## 12. References

- Likins, P. W., hybrid-coordinate method; JPL Technical Memorandum 33-493, "Flexible Spacecraft Control
  System Design Procedures Utilizing Hybrid Coordinates" (1971): https://ntrs.nasa.gov/api/citations/19710028021/downloads/19710028021.pdf
- "Analysis of Gravity Gradient Satellite Anomalies" (NRL satellites, thermal distortion and thermal
  twang), NASA NTRS 19720005210: https://ntrs.nasa.gov/api/citations/19720005210/downloads/19720005210.pdf
- "Nonlinear and Distributed Parameter Models of the Mini-MAST Truss" (damping of deployable truss
  modes, 0.45% with a tip mass): https://ntrs.nasa.gov/api/citations/19900011754/downloads/19900011754.pdf
- "Experimental Dynamic Characterization of a Reconfigurable Adaptive Precision Truss" (pin-clevis joint
  free-play about 15 um, amplitude-dependent damping): https://ntrs.nasa.gov/api/citations/19970001684/downloads/19970001684.pdf
- Scissor structures with pivots modeled as zero-bending-stiffness connections (Hiroshima University):
  https://hiroshima.repo.nii.ac.jp/records/2006548
- CubeSat Design Specification Rev 14.1 (mass, CG, envelope limits).

## v0.6 models (7 Nov 2026)

**Orbit.** `orbit.model: j2` integrates r'' = -mu r / r^3 + a_J2 once per run (DOP853, rtol 1e-11) and serves r(t),
v(t) from dense output; LVLH, the field table and the density table all follow it. Check: node drift -4.64 deg/day
against the secular formula -4.63 (550 km, 51.6 deg). The Jacobi integral is not conserved with J2 or eccentricity,
so `energy_guarantees_capture` is reported only for the circular orbit. `tle` uses SGP4 (TEME treated as inertial).

**Density.** `density_model: msis` evaluates NRLMSIS 2.1 (pymsis) at the geodetic position every 60 s along the
orbit, with F10.7, its 81-day mean and Ap from `space_weather` (low 80, mid 100, high 130, storm 130 with Ap 200)
or explicit numbers, and interpolates linearly in time.

**Panel aerodynamics.** Each box face is split into 6 x 6 sub-panels. For each flow direction on a 5 deg grid,
a sub-panel facing the flow is lit unless a ray toward the oncoming flow hits another box. Lit sub-panels get the
Schaaf-Chambre hyperthermal model with accommodation sigma: C_n = 2 (2 - sigma) g^2 + sigma sqrt(pi) g / s_w,
C_t = 2 sigma g sqrt(1 - g^2), s_w = V / sqrt(2 k T_w / m). Per-box force and moment tables are interpolated
bilinearly; used for the fixed (deployed) shape, flat boxes during deployment.

**Hysteresis rods.** Flatley-Henretty: B_lim = (2 Bs / pi) atan(k (H -/+ Hc)), k = tan(pi Br / (2 Bs)) / Hc,
dB/dH = ((B - B_other) / (B_this - B_other))^2 dB_this/dH, H = (B_body . rod axis) / mu0,
dH/dt from dB_I/dt along the orbit and -omega x B_B. One state per rod; torque (B V / mu0) axis x B_B.

**Thermal bending.** In sunlight the boom curves away from the Sun with curvature alpha dT / d, d the boom depth
in the Sun direction (scissor width l sin alpha in plane, two link thicknesses out of plane); the tip mass moves
kappa L^2 / 2 sin(Sun-boom angle), which changes the inertia used for the gravity-gradient torque and the
dynamics. A first-order lag (tau) smooths eclipse transitions. This is a bound: dT is an input.

**Reliability.** Clopper-Pearson one-sided lower bound on the pass fraction (scipy beta); 59 / 299 failure-free
independent runs demonstrate 95% / 99% at 95% confidence.

**Verification added.** LGVI reference (Lee, Leok, McClamroch 2005) agrees with DOP853 to 0.05 deg over 3 orbits
with bounded Jacobi error; Basilisk 2.12 agrees to 0.05 deg in gravity-gradient libration of the rigid deployed
prototype over 3 orbits. With a residual dipole in an axial-dipole field, pitch and roll agree to 0.15 deg over
0.05 orbit but the yaw spin (yaw inertia only 0.006 kg m^2) differs by about 2.5%; the cause is not found yet.

## Verification (8 Nov 2026, v0.6.1)

`verification/run_all.py`: 36 tests, each against a reference that shares no code with the program. Deployment Lab:
geometry, Jacobians and generalized mass (base fixed and free floating) vs a SymPy derivation (1e-15); pin forces vs a
125-equation Newton-Euler solve (1e-14); Coulomb friction vs a full Newton solve (5e-9); deploy time and latch speed
vs energy quadrature (3e-8); breakaway, friction share, latch impact, lever law, strength and ECSS/NASA margins vs
independent or hand calculations. ggsim: gravity-gradient torque vs a 40-digit point-mass sum, librations vs the
closed form, Jacobi integral (7e-14), torque-free solutions, momentum through deployment (3e-10), orbit invariants,
IGRF-14 (0.001 nT), NRLMSIS 2.1 (0.005%), LGVI, Basilisk (4e-12 deg gravity gradient, 0.02 deg with a residual dipole,
the latter limited by Basilisk's step), Euler-Bernoulli beam modes, Flatley-Henretty loop.
Fixed in v0.6.1: 4th-order interpolation of the Lab's orbit mass table and ggsim's field table, Lab friction tolerance
1e-9, rounded-link inertia term, explicit material properties no longer overwritten by the preset, bicubic IGRF,
exact geodetic altitude and log-cubic interpolation for NRLMSIS, time alignment in the Basilisk comparison.

## v0.6.2 (18 Nov 2026): solar shards, release to capture, PTFE pins in caps

`ggsim.solar`: cell shards on the outward face of every link (both layers). Per face A = fill x free area between the
hole keep-outs (the Lab's layout); P = S eta (1 + tc (T - 25)) A [max(0, n.s) f_lit + a max(0, s.r) F(n)], with f_lit
from rays toward the Sun cast against the body and top-section boxes, Earth's cylindrical shadow, albedo a = 0.30 and
F the plate-to-Earth view factor integrated numerically. Config section `solar` (cell preset, eta, tc, T, fill,
keep-out, layer gap, albedo, shading). Study `studies/solar_boom.py`.

`ggsim.mission`: tip-off tumble (rate and axis set or random), B-dot detumble with the boom stowed (Avanzini-Giulietti
gain, magnetometer read with the torquers off for part of every control period, zero-order hold), deployment
triggered when the rate stays under a threshold, then the cross-product PD. Fixed-step RK4 on the same rigid-body
equations as `ggsim.dynamics`. `control.kd_boom_axis_mult` sets the rate damping about the boom as a multiple of the
transverse damping (None keeps the old gain): with the old gain the PD spins the craft about the boom during capture.
Study `studies/mission_detumble.py`.

Deployment Lab: PTFE pins held in caps (cap size and material are inputs), pin bending across the gap between caps
(fixed-guided beam), closest stow angle and stowed length against the envelope, kickoff spring sizing, Solar tab.
The "Assembly 1 (7 Nov 2026)" preset keeps the earlier configuration that the CAD checks and D1-D17 use.
Verification N1-N9 (`verification/test_n_new_features.py`).

30 Nov 2026: the prototype config now sets `control.kd_boom_axis_mult: 0.1`. Without it the spin about the boom
peaks at 8.6 deg/s during capture and never dies out (0.67 deg/s after 7 orbits); with it the peak is 2.0 deg/s and
it ends near 0.04 deg/s, at the cost of a slower capture (0.87 instead of 0.55 orbits after latching).
`control.kd_boom_axis_mult_near` (damping only within `near_tilt_deg` of the target) was tested and is not used.
