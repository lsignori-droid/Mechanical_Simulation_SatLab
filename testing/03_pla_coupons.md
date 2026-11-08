# Test 3: PLA coupons from the flight printer

**Why:** strength and stiffness of printed PLA depend on the printer, settings and raster direction; published
100%-infill values are 31.5-38.2 MPa UTS and 1.2-2.5 GPa flexural modulus, against 50 MPa / 3.5 GPa on datasheets.
The strength sets every link and hole margin; the modulus sets the latch stiffness and the boom modes.

**Coupons:** same printer, filament lot, layer height, infill and orientation as the links. At least 5 per test:
- tensile, ASTM D638 type IV, in the link's weakest direction (across layers if the links are printed flat and
  loaded across raster lines);
- 3-point flexure (ASTM D790) for the modulus, in the link's bending direction;
- pin bearing / shear-out: a 10 x 5 mm strip with a 3 mm hole 6.35 mm from the end (the link end), pulled by a
  3 mm pin until failure; record the failure mode (bearing, shear-out, net tension).

**Fit:** `python testing/fit_coupons.py --csv data.csv` writes `measured/pla.json` with mean and a lower
allowable (mean minus 2.3 standard deviations for 5-10 coupons, a B-basis-like value) and the modulus range.
