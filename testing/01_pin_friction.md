# Test 1: pin-joint friction (static and sliding)

**Why:** friction takes up to 94% of the spring's work near the stowed angle and decides whether the boom moves
at all. The simulations assume a band of mu 0.2-0.5 (published PLA-on-steel data at much higher loads).

**Rig:** two printed links from the flight batch on one 3 mm steel pin (same washers or clips as the flight
joint). Clamp link 1. Hang a known weight from link 2 at a known distance so the pin carries a radial load N;
use loads that cover the deployment range: 0.05, 0.1, 0.2, 0.5, 1, 2 N (pin loads during deployment are
millinewtons to about 1 N; latch impact is higher). Wrap a thread around a pulley of radius R fixed to link 2 and
pull with a force gauge (or add small weights) until link 2 turns.

**Record:** for each load, 10 repetitions: the force at breakaway (first motion, static) and the steady force
while it turns slowly (sliding). Pin radius r = 1.5 mm. mu = F_gauge R / (N r).
Also note print orientation, hole finish (as printed or reamed), lubricant, temperature.

**Fit:** `python testing/fit_pin_friction.py --csv my_data.csv` writes `measured/friction.json` with the mean,
the 5th and 95th percentile of mu (sliding and static), and the static/sliding ratio. The 5-95% range becomes the
friction band in the Deployment Lab sizer and Monte Carlo.

**Vacuum note:** dry polymer-on-steel friction can rise in vacuum. If a vacuum chamber is available, repeat 3 loads.
