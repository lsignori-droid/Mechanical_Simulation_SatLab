"""D3c: link plate area and in-plane polar inertia for both end shapes, by direct integration of the outline."""
import math
from scipy.integrate import quad
from vlib import js, record, rel


def run():
    out = []
    for shape in ["rect", "round"]:
        p = js(f"return D.params({{end_shape: '{shape}', link_mat: 'Custom', link_rho: 1}});")
        lab = js(f"return D.linkPlate(D.params({{end_shape: '{shape}', link_mat: 'Custom', link_rho: 1}}));")
        L, W, d, l, T = p["link_len"], p["link_w"], p["hole_d"], p["pitch"], p["link_t"]
        R, s = W / 2, L - W
        ymax = (lambda x: W / 2) if shape == "rect" else (lambda x: W / 2 if abs(x) <= s / 2 else math.sqrt(max(R * R - (abs(x) - s / 2) ** 2, 0)))
        brk = None if shape == "rect" else [-s / 2, s / 2]
        A = 2 * quad(lambda x: ymax(x), -L / 2, L / 2, points=brk, epsabs=0, epsrel=1e-13, limit=200)[0]
        Jz = quad(lambda x: 2 * (x * x * ymax(x) + ymax(x) ** 3 / 3), -L / 2, L / 2, points=brk, epsabs=0, epsrel=1e-13, limit=200)[0]
        r = d / 2
        for xh in (0.0, -l / 2, l / 2):                      # holes: disc area and polar moment about the plate centre
            A -= math.pi * r * r; Jz -= math.pi * r * r * (r * r / 2 + xh * xh)
        out.append((shape, rel(lab["area"], A), rel(lab["Iww"] / T, Jz)))
    worst = max(max(a, b) for _, a, b in out)
    return [record("D3c", "Link plate area and polar inertia, both end shapes, by integrating the outline", worst, 1e-9,
                   note="; ".join(f"{sh}: area {a:.1e}, inertia {b:.1e}" for sh, a, b in out) +
                        ". Rounded ends were off by 2.3% before the fix (semicircle centroid term missing)", detail={"rows": out})]


if __name__ == "__main__":
    for r in run():
        print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], f"{r['measured']:.3e} / {r['tolerance']:.0e}", "|", r["note"])
