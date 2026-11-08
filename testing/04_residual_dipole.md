# Test 4: residual magnetic dipole of the assembled spacecraft

**Why:** a 0.01 A m^2 dipole alone forces about 4-5 deg of libration; flown CubeSats without a requirement
measured 0.07-0.31 A m^2. The steel constant-force spring and pins are likely contributors.

**Method (no Helmholtz cage needed):** a 3-axis magnetometer (for example an RM3100 or a phone's sensor, logged)
fixed on a non-magnetic stand. Place the spacecraft (flight configuration, powered as in orbit if possible) on a
non-magnetic turntable at distance d (0.3-0.5 m) from the sensor, centre to sensor. Record the field with the
spacecraft removed (background), then at 8 rotation angles for each of the three body axes pointing up.

**Fit:** `python testing/fit_dipole.py --csv data.csv` fits the dipole vector m from the field differences with the
point-dipole model B = mu0/(4 pi d^3) [3 (m.u) u - m] and writes `measured/dipole.json` (vector, magnitude,
residual). Repeat with the spring stowed and deployed.
