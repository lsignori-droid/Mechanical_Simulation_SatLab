# Test 6: latch shock, accelerometer on the top section (with test 5)

**Why:** the latch impact sets the upper limit of the spring. Its force goes as the square root of the stop
stiffness, which is only analysed (1.73 MN/m at pin B from pin bending and chain stretch); printed-hole bearing,
the latch part and clearance all make the real stop softer.

**Rig:** a small accelerometer (at least 1 kHz sampling, for example an ADXL375 or a phone taped flat) on the top
section, axis along the boom. Record during each deployment of test 5.

**Record:** the deceleration pulse at the latch (time and acceleration), and from video the speed just before
and just after the latch (rebound). Fill `templates/latch_accel.csv` (one pulse per file is fine).

**Fit:** `python testing/fit_latch.py --csv pulse.csv --v_in 0.031` fits a half-sine to the pulse: duration tau
gives the stiffness seen at the top section k_top = m_eff (pi / tau)^2, converted to pin B through the linkage
lever (N tan alpha)^2; the rebound gives the coefficient of restitution. Writes `measured/latch.json`.
