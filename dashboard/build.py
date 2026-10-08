"""Rebuild pantograph-boom-simulator.html: template.html with engine.js inlined at /*__ENGINE__*/.

    python dashboard/build.py          # then open pantograph-boom-simulator.html in a browser
    node dashboard/validate.js         # JS engine vs the Python side-pocket grid (510 and 590 km)
"""
from pathlib import Path

here = Path(__file__).resolve().parent
t = (here / "template.html").read_text()
e = (here / "engine.js").read_text()
assert t.count("/*__ENGINE__*/") == 1
(here / "pantograph-boom-simulator.html").write_text(t.replace("/*__ENGINE__*/", e))
print("wrote", here / "pantograph-boom-simulator.html")
