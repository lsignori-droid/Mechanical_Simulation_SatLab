# Test 2: constant-force spring, force against extension

**Why:** the spring's ramp-up sits at the stowed end, exactly where friction takes most of the drive, and the
rated force has a +/-10% tolerance. Hysteresis (force while winding in is lower than while pulling out) is unknown.

**Rig:** spring on its flight drum (or the same diameter), drum fixed, strip end on a force gauge on a linear
stage or a ruler. Pull out slowly to the full deployment extension plus 10 mm, then let it wind back slowly.

**Record:** extension (mm) and force (mN) every 2 mm, both directions, 3 springs from the batch if possible.

**Fit:** `python testing/fit_spring.py --csv data.csv` writes `measured/spring.json`: the winding-in curve (the
deployment direction) averaged over springs, the spread between springs (becomes the tolerance), and the
hysteresis ratio. The Deployment Lab uses the curve directly instead of the rated force and ramp.
