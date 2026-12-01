"""One-off: add the verification suite (v0.6.1) and the v0.6.2 features to README.md, docs/MODEL.md, pyproject.toml
and the package version. Safe to run twice."""
import pathlib, re

ROOT = pathlib.Path(__file__).resolve().parents[1]

readme = ROOT / "README.md"
s = readme.read_text()
if "verification/run_all.py" not in s:
    anchor = "Other commands: `ggsim --help`"
    line = ("Verification: `python verification/run_all.py` runs 46 tests of both programs against independent references "
            "(about 11 minutes; see `verification/README.md`).\n"
            "Solar shards on the boom: `python studies/solar_boom.py`. Release to capture (tumble, B-dot detumble, "
            "deployment, capture): `python studies/mission_detumble.py`.\n")
    if anchor in s:
        s = s.replace(anchor, line + anchor, 1)
    else:
        s += "\n" + line
    readme.write_text(s)

model = ROOT / "docs" / "MODEL.md"
m = model.read_text()
if "## Verification (8 Nov 2026" not in m:
    m += """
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
"""
    model.write_text(m)
m = model.read_text()
if "## v0.6.2 (18 Nov 2026" not in m:
    m += """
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
Verification N1-N10 (`verification/test_n_new_features.py`).
"""
    model.write_text(m)

pp = ROOT / "pyproject.toml"
t = pp.read_text()
t = re.sub(r'^version = "0\.6\.[01]"', 'version = "0.6.2"', t, flags=re.M)
if '"sympy' not in t:
    t = t.replace('dev = ["pytest>=8.0",', 'dev = ["pytest>=8.0", "sympy>=1.12", "mpmath>=1.3",', 1)
pp.write_text(t)

init = ROOT / "src" / "ggsim" / "__init__.py"
i = init.read_text()
init.write_text(i.replace('__version__ = "0.6.0"', '__version__ = "0.6.2"').replace('__version__ = "0.6.1"', '__version__ = "0.6.2"'))
print("updated README.md, docs/MODEL.md, pyproject.toml, src/ggsim/__init__.py (0.6.2)")
