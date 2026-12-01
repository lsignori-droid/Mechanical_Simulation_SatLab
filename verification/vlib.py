"""Shared helpers for the verification suite: the Node bridge to the Lab engine and result records."""
import json, subprocess, pathlib, math

HERE = pathlib.Path(__file__).resolve().parent


def js(code: str, defaults: bool = False):
    """Run a JS snippet (body of a function of D, must `return` a JSON-able value) against engine.js.
    By default D.params starts from the Assembly 1 preset (what D1-D17 model); defaults=True uses the current design."""
    r = subprocess.run(["node", str(HERE / "bridge.js")], input=json.dumps({"code": code, "defaults": defaults}),
                       capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    return json.loads(r.stdout)


def params(over=None):
    return js(f"return D.params({json.dumps(over or {})});")


def record(tid, name, measured, tol, ok=None, note="", level=2, detail=None):
    """measured and tol are numbers (error and its limit) unless ok is given explicitly."""
    if ok is None:
        ok = bool(measured <= tol)
    return {"id": tid, "name": name, "measured": measured, "tolerance": tol, "pass": bool(ok),
            "level": level, "note": note, "detail": detail or {}}


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)
