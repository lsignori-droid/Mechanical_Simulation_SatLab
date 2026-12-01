"""Run the whole verification suite and write verification/results.json.

    python verification/run_all.py            (about 12 minutes; needs node, numpy, scipy, sympy, mpmath, pymsis, ppigrf)

Each test compares the Lab or ggsim against something written independently of it (closed-form solutions,
conservation laws, a separate Newton-Euler model, SymPy derivations, Basilisk, IGRF-14, NRLMSIS 2.1). Tolerances
are fixed in the test files. G10 reads studies/results/basilisk_crosscheck.json (regenerate it with
studies/basilisk_crosscheck.py when Basilisk is installed: pip install bsk).
"""
import json, sys, time, pathlib, platform, subprocess
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

MODULES = ["test_d01_d06_mechanics", "test_d03c_link_shape", "test_d07_d11_forces_friction", "test_d07c_orbit_sweep",
           "test_d12_d17_latch_strength_numerics", "test_g_ggsim", "test_n_new_features"]


def main():
    out, t0 = [], time.time()
    for name in MODULES:
        mod = __import__(name)
        t1 = time.time()
        for r in mod.run():
            out.append(r)
            print(("PASS" if r["pass"] else "FAIL"), r["id"], r["name"], "|", r["note"][:160], flush=True)
        print(f"   ({name}: {time.time() - t1:.0f} s)", flush=True)
    order = lambda r: (r["id"][0], int("".join(c for c in r["id"][1:] if c.isdigit())), r["id"])
    out.sort(key=order)
    try:
        sha = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=HERE.parent, capture_output=True, text=True).stdout.strip()
    except Exception:
        sha = ""
    summary = {"passed": sum(r["pass"] for r in out), "total": len(out), "seconds": round(time.time() - t0),
               "python": platform.python_version(), "git": sha, "results": out}
    (HERE / "results.json").write_text(json.dumps(summary, indent=1, default=float))
    print(f"\n{summary['passed']}/{summary['total']} passed in {summary['seconds']} s -> verification/results.json")
    return 0 if summary["passed"] == summary["total"] else 1


if __name__ == "__main__":
    sys.exit(main())
