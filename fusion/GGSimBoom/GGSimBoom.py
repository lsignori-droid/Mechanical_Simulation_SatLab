"""GGSimBoom: build or update the gravity-gradient boom model in Fusion from ggsim's cad_params.json.

Run it from Utilities > Add-Ins > Scripts and Add-Ins (add this folder with the + button first).

What it does
1. Asks for a cad_params.json (made by `ggsim export-cad CONFIG`).
2. Writes the sim's numbers into Fusion User Parameters (stages, link_len, link_w, link_t, pin_d,
   alpha_stow, alpha_final, bus_*, tip_*). Before overwriting a value someone changed in Fusion it
   lists the changes and asks.
3. First run: builds the components. Later runs: updates the same components in place (found by a
   "ggsim" attribute, so renaming them is fine) and keeps anything else you added to the design.
     GG Bus (placeholder)          box, density set so its mass = bus.mass_kg
     GG Top section (placeholder)  box, density set so its mass = masses.tip_kg
     GG Link (2N top-level parts)  one part, placed by the sim's kinematics; sketch driven by link_len,
                                   link_w, pin_d
     GG Pin (3N + 2 parts)         one part; density set so each = pin_mass_kg
     GG Reference                  sketch only (no mass): side-pocket keep-out and the stowed envelope
4. Poses the boom at alpha stowed and deployed, measures mass, CM and inertia of every top-level
   component at both, and writes cad_massprops.json next to the params file for
   `ggsim compare-cad cad/cad_massprops.json`. It also shows that comparison right away.
5. Leaves the boom in the pose you pick (stowed, deployed or any angle) and captures the position.

Detail the team adds (real link ends, washers, spring, release) goes in these components or new
ones; anything with mass is picked up by the next run's measurement.
"""
import adsk.core
import adsk.fusion
import datetime
import importlib.util
import json
import math
import os
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, "..", ".."))
ATTR = "ggsim"
CM = 100.0          # Fusion's internal length unit is the centimeter
TITLE = "GGSimBoom"

ROLE_BUS, ROLE_TIP, ROLE_PANTO, ROLE_REF = "bus", "tip", "pantograph", "reference"
ROLE_LINK, ROLE_PIN = "link", "pin"

_warnings = []
_notes = []


# ------------------------------------------------------------------------------------------ helpers
def _load_cadgeom():
    """Import src/ggsim/cadgeom.py from the repo by path (fresh every run, no NumPy needed)."""
    for path in (os.path.join(REPO, "src", "ggsim", "cadgeom.py"), os.path.join(HERE, "cadgeom.py")):
        if os.path.isfile(path):
            spec = importlib.util.spec_from_file_location("ggsim_cadgeom", path)
            mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(mod)
            return mod
    raise RuntimeError("cannot find src/ggsim/cadgeom.py. Keep this script at fusion/GGSimBoom inside the "
                       "ggsim repo (or copy cadgeom.py next to it).")


def _pt(v, s=CM):
    return adsk.core.Point3D.create(s * v[0], s * v[1], s * v[2])


def _vec(v):
    return adsk.core.Vector3D.create(v[0], v[1], v[2])


def _matrix(origin_m, x, y, z):
    m = adsk.core.Matrix3D.create()
    m.setWithCoordinateSystem(_pt(origin_m), _vec(x), _vec(y), _vec(z))
    return m


def _set_transform(occ, m):
    if hasattr(occ, "transform2"):
        occ.transform2 = m
    else:
        occ.transform = m


def _replace_occurrences(cg, root, comp, frames_world):
    """Re-create every instance of comp at the root at the given world poses, then delete the old
    instances (the part definition survives because the new instances use it).

    Links and pins are top-level parts on purpose. Fusion's API placed parts nested inside another
    component unreliably (moved positions became overrides that were measured but not drawn, and
    created positions did not follow the matrix given), while top-level positions behave."""
    old = _occs_of(root, _role(comp))
    new = []
    for o, x, y, z in frames_world:
        occ = root.occurrences.addExistingComponent(comp, _matrix(o, x, y, z))
        _tag(occ, ROLE_PANTO)              # measured and compared as the pantograph group
        new.append(occ)
    for occ in old:
        occ.deleteMe()
    if not getattr(comp, "isValid", True):
        raise RuntimeError(f"Fusion removed the {comp.name} part when its old instances were deleted. "
                           "Run GGSimBoom again: it rebuilds the part from the parameters.")
    return new


def _role(entity):
    try:
        a = entity.attributes.itemByName(ATTR, "role")
        return a.value if a else None
    except Exception:
        return None


def _tag(entity, role):
    a = entity.attributes.itemByName(ATTR, "role")
    if a:
        a.value = role
    else:
        entity.attributes.add(ATTR, "role", role)


def _find_occ(comp, role):
    for i in range(comp.occurrences.count):
        o = comp.occurrences.item(i)
        if _role(o) == role:
            return o
    return None


def _occs_of(comp, role):
    out = []
    for i in range(comp.occurrences.count):
        o = comp.occurrences.item(i)
        if _role(o.component) == role:
            out.append(o)
    return out


def _tagged_body(comp, role):
    for i in range(comp.bRepBodies.count):
        b = comp.bRepBodies.item(i)
        if _role(b) == role:
            return b
    return comp.bRepBodies.item(0) if comp.bRepBodies.count else None


def _new_component(parent, name, role):
    occ = parent.occurrences.addNewComponent(adsk.core.Matrix3D.create())
    comp = occ.component
    comp.name = name
    _tag(occ, role)
    _tag(comp, role)
    return occ


def _dim(sk, expr, dim):
    dim.parameter.expression = expr
    return dim


def _is_hv(line):
    for i in range(line.geometricConstraints.count):
        t = line.geometricConstraints.item(i).objectType
        if t.endswith("HorizontalConstraint") or t.endswith("VerticalConstraint"):
            return True
    return False


def _extrude_symmetric(comp, prof, expr, body_name, role):
    ext = comp.features.extrudeFeatures
    inp = ext.createInput(prof, adsk.fusion.FeatureOperations.NewBodyFeatureOperation)
    inp.setSymmetricExtent(adsk.core.ValueInput.createByString(expr), True)
    feat = ext.add(inp)
    body = feat.bodies.item(0)
    body.name = body_name
    _tag(body, role)
    return body


# ------------------------------------------------------------------------------------------ parts
def _build_box(comp, px, py, pz, body_name, role):
    """Centered box driven by user parameters px, py, pz."""
    sk = comp.sketches.add(comp.xYConstructionPlane)
    sk.name = body_name + " profile"
    lines = sk.sketchCurves.sketchLines
    rect = lines.addTwoPointRectangle(adsk.core.Point3D.create(-1, -1, 0), adsk.core.Point3D.create(1, 1, 0))
    gc, dims = sk.geometricConstraints, sk.sketchDimensions
    for i in range(rect.count):
        ln = rect.item(i)
        if not _is_hv(ln):
            s, e = ln.startSketchPoint.geometry, ln.endSketchPoint.geometry
            (gc.addHorizontal if abs(e.x - s.x) > abs(e.y - s.y) else gc.addVertical)(ln)
    # center the rectangle on the component origin with a construction diagonal
    corners = [rect.item(0).startSketchPoint, rect.item(2).startSketchPoint]
    diag = lines.addByTwoPoints(corners[0], corners[1])
    diag.isConstruction = True
    gc.addMidPoint(sk.originPoint, diag)
    hx = vy = None
    for i in range(rect.count):
        ln = rect.item(i)
        s, e = ln.startSketchPoint.geometry, ln.endSketchPoint.geometry
        if hx is None and abs(e.x - s.x) > abs(e.y - s.y):
            hx = ln
        elif vy is None and abs(e.y - s.y) > abs(e.x - s.x):
            vy = ln
    _dim(sk, px, dims.addDistanceDimension(hx.startSketchPoint, hx.endSketchPoint,
                                           adsk.fusion.DimensionOrientations.HorizontalDimensionOrientation,
                                           adsk.core.Point3D.create(0, -1.5, 0)))
    _dim(sk, py, dims.addDistanceDimension(vy.startSketchPoint, vy.endSketchPoint,
                                           adsk.fusion.DimensionOrientations.VerticalDimensionOrientation,
                                           adsk.core.Point3D.create(1.5, 0, 0)))
    return _extrude_symmetric(comp, sk.profiles.item(0), pz, body_name, role)


def _build_link(comp, p):
    """One link in its own frame: slot (pin-to-pin link_len, width link_w, round ends) with three pin
    holes, extruded link_t symmetric about z = 0. Origin at the center pin, x along the link."""
    L, r, rp = CM * p["link_len"], 0.5 * CM * p["link_w"], 0.5 * CM * p["pin_d"]
    sk = comp.sketches.add(comp.xYConstructionPlane)
    sk.name = "link profile"
    arcs, lines, circles = sk.sketchCurves.sketchArcs, sk.sketchCurves.sketchLines, sk.sketchCurves.sketchCircles
    P = adsk.core.Point3D.create
    a1 = arcs.addByCenterStartSweep(P(-L / 2, 0, 0), P(-L / 2, r, 0), math.pi)      # left end
    a2 = arcs.addByCenterStartSweep(P(L / 2, 0, 0), P(L / 2, -r, 0), math.pi)       # right end

    def ends(arc):
        pts = sorted([arc.startSketchPoint, arc.endSketchPoint], key=lambda q: -q.geometry.y)
        return pts[0], pts[1]        # (upper, lower)
    a1u, a1l = ends(a1)
    a2u, a2l = ends(a2)
    top = lines.addByTwoPoints(a2u, a1u)
    bot = lines.addByTwoPoints(a1l, a2l)
    axis = lines.addByTwoPoints(a1.centerSketchPoint, a2.centerSketchPoint)
    axis.isConstruction = True
    gc, dims = sk.geometricConstraints, sk.sketchDimensions
    gc.addMidPoint(sk.originPoint, axis)
    gc.addHorizontal(axis)
    for ln in (top, bot):
        for arc in (a1, a2):
            gc.addTangent(ln, arc)
    gc.addEqual(a1, a2)
    _dim(sk, "link_len", dims.addDistanceDimension(a1.centerSketchPoint, a2.centerSketchPoint,
                                                   adsk.fusion.DimensionOrientations.AlignedDimensionOrientation,
                                                   P(0, -3 * r, 0)))
    _dim(sk, "link_w / 2", dims.addRadialDimension(a1, P(-L / 2 - 2 * r, 2 * r, 0)))
    for k, c in enumerate((a1.centerSketchPoint, sk.originPoint, a2.centerSketchPoint)):
        circ = circles.addByCenterRadius(c, rp)
        _dim(sk, "pin_d", dims.addDiameterDimension(circ, P((k - 1) * L / 2 + r, 2 * r, 0)))
    prof = max((sk.profiles.item(i) for i in range(sk.profiles.count)), key=lambda q: q.profileLoops.count)
    return _extrude_symmetric(comp, prof, "link_t", "link", ROLE_LINK)


def _build_pin(comp, p):
    """Plain pin through the two-link stack: diameter pin_d, length 2 link_t, axis = part z."""
    sk = comp.sketches.add(comp.xYConstructionPlane)
    sk.name = "pin profile"
    circ = sk.sketchCurves.sketchCircles.addByCenterRadius(sk.originPoint, 0.5 * CM * p["pin_d"])
    _dim(sk, "pin_d", sk.sketchDimensions.addDiameterDimension(circ, adsk.core.Point3D.create(CM * p["pin_d"], 0, 0)))
    return _extrude_symmetric(comp, sk.profiles.item(0), "2 * link_t", "pin", ROLE_PIN)


# ------------------------------------------------------------------------------------------ materials
def _density_prop(mat):
    props = mat.materialProperties
    prop = props.itemById("structural_Density")
    if prop is None:
        for i in range(props.count):
            if props.item(i).name.lower() == "density":
                prop = props.item(i)
                break
    return adsk.core.FloatProperty.cast(prop) if prop else None


def _set_density(design, body, mat_name, rho_kg_m3):
    """Give body its own copy of a material with density rho (kg/m^3). The property's units are not
    documented, so it is scaled until Fusion reports the right density (kg/cm^3) for the body."""
    try:
        mats = design.materials
        mat = mats.itemByName(mat_name)
        if mat is None:
            mat = mats.addByCopy(body.material, mat_name)
        if body.material.name != mat.name:
            body.material = mat
        prop = _density_prop(mat)
        if prop is None:
            raise RuntimeError("no density property on the material")
        target = rho_kg_m3 * 1e-6
        for _ in range(4):
            adsk.doEvents()
            cur = body.physicalProperties.density
            if cur > 0 and abs(cur - target) <= 1e-7 * target:
                return
            prop.value = prop.value * (target / cur)
        cur = body.physicalProperties.density
        if abs(cur - target) > 1e-4 * target:
            raise RuntimeError(f"density is {cur * 1e6:.6g} kg/m^3, wanted {rho_kg_m3:.6g}")
    except Exception as ex:
        _warnings.append(f"could not set the density of '{body.name}' ({mat_name}): {ex}. Its mass will be wrong; "
                         "set it by hand (Physical Material) or check the comparison.")


# ------------------------------------------------------------------------------------------ parameters
def _sync_parameters(design, specs, ui):
    up = design.userParameters
    changes, edits = [], []
    for s in specs:
        prm = up.itemByName(s["name"])
        if prm is None:
            changes.append(s)
        elif prm.expression.replace(" ", "") != s["expression"].replace(" ", ""):
            changes.append(s)
            edits.append(f"  {s['name']}: {prm.expression}  ->  {s['expression']}")
    if edits:
        msg = ("These Fusion parameters differ from the sim and will be overwritten:\n\n" + "\n".join(edits) +
               "\n\nThe sim is the source of truth for them. Continue?")
        r = ui.messageBox(msg, TITLE, adsk.core.MessageBoxButtonTypes.YesNoButtonType,
                          adsk.core.MessageBoxIconTypes.QuestionIconType)
        if r != adsk.core.DialogResults.DialogYes:
            return False
    for s in changes:
        prm = up.itemByName(s["name"])
        if prm is None:
            up.add(s["name"], adsk.core.ValueInput.createByString(s["expression"]), s["unit"], s["comment"])
        else:
            prm.expression = s["expression"]
            prm.comment = s["comment"]
    return True


# ------------------------------------------------------------------------------------------ assembly
def _ensure_structure(design, p, masses):
    root = design.rootComponent
    built = []
    # models from earlier versions of this script kept links and pins inside a GG Pantograph component
    containers = [root.occurrences.item(i) for i in range(root.occurrences.count)
                  if _role(root.occurrences.item(i).component) == ROLE_PANTO]
    for old in containers:
        old.deleteMe()
        _notes.append("Removed the old GG Pantograph component (links and pins are now top-level parts).")
    bus = _find_occ(root, ROLE_BUS)
    if bus is None:
        bus = _new_component(root, "GG Bus (placeholder)", ROLE_BUS)
        _build_box(bus.component, "bus_x", "bus_y", "bus_z", "bus placeholder", ROLE_BUS)
        built.append("bus")
    tip = _find_occ(root, ROLE_TIP)
    if tip is None:
        tip = _new_component(root, "GG Top section (placeholder)", ROLE_TIP)
        _build_box(tip.component, "tip_x", "tip_y", "tip_z", "top section placeholder", ROLE_TIP)
        built.append("top section")
    links = _occs_of(root, ROLE_LINK)
    if not links:
        o = _new_component(root, "GG Link", ROLE_LINK)
        _tag(o, ROLE_PANTO)
        _build_link(o.component, p)
        links = [o]
        built.append("links")
    pins = _occs_of(root, ROLE_PIN)
    if not pins:
        o = _new_component(root, "GG Pin", ROLE_PIN)
        _tag(o, ROLE_PANTO)
        _build_pin(o.component, p)
        pins = [o]
        built.append("pins")
    # instances (2N links, 3N + 2 pins) are re-created at their poses by _pose
    adsk.doEvents()
    # densities: links get the sim material; placeholders get whatever density makes the sim mass
    _set_density(design, _tagged_body(links[0].component, ROLE_LINK), f"ggsim link {masses['material']}",
                 masses["link_density_kg_m3"])
    for occ, role, mass, name in ((bus, ROLE_BUS, masses["bus_kg"], "ggsim bus placeholder"),
                                  (tip, ROLE_TIP, masses["tip_kg"], "ggsim top section placeholder"),
                                  (pins[0], ROLE_PIN, masses["pin_kg"], "ggsim pin placeholder")):
        body = _tagged_body(occ.component, role)
        vol_m3 = body.physicalProperties.volume * 1e-6
        _set_density(design, body, name, mass / vol_m3)
    return root, bus, tip, links, pins, built


def _capture(design):
    """Capture moved positions into the timeline. In a parametric design Fusion can undo uncaptured
    moves when the timeline recomputes (creating the link instances does that)."""
    try:
        if design.snapshots.hasPendingSnapshot:
            design.snapshots.add()
    except Exception as ex:
        _debug["errors"].append(f"capture: {ex}")
    adsk.doEvents()


def _move(occ, m, what):
    """Set a top-level occurrence's position and confirm Fusion took it."""
    if occ.isGrounded:
        occ.isGrounded = False
    _set_transform(occ, m)
    got = occ.transform2 if hasattr(occ, "transform2") else occ.transform
    if not _close(got, m):
        try:                                   # older API path, in case transform2 was ignored
            occ.transform = m
        except Exception:
            pass
        got = occ.transform2 if hasattr(occ, "transform2") else occ.transform
        if not _close(got, m):
            _warnings.append(f"Fusion did not move {what} ({occ.name}); it stayed at "
                             f"{[round(10 * v, 2) for v in (got.asArray()[3], got.asArray()[7], got.asArray()[11])]} mm. "
                             "If it was ever grounded, build in a new design.")


def _close(a, b, tol=1e-6):
    return all(abs(x - y) <= tol for x, y in zip(a.asArray(), b.asArray()))


def _world_frames(cg, p, frames_P):
    R = p["R_PB"]
    return [(cg.add(p["root"], cg.matvec(R, o)), cg.matvec(R, x), cg.matvec(R, y), cg.matvec(R, z))
            for o, x, y, z in frames_P]


def _pose(cg, p, design, bus, tip, links, pins, a):
    """Place everything for link angle a (rad). Positions come from cadgeom, the sim's kinematics.
    Returns the new link and pin occurrences (they are re-created on every pose)."""
    root = design.rootComponent
    _move(bus, _matrix(p["bus_center"], [1, 0, 0], [0, 1, 0], [0, 0, 1]), "the bus")
    _move(tip, _matrix(cg.tip_center(p, a), [1, 0, 0], [0, 1, 0], [0, 0, 1]), "the top section")
    _capture(design)
    links = _replace_occurrences(cg, root, links[0].component,
                                 _world_frames(cg, p, cg.link_frames(p["stages"], p["link_len"], p["link_t"], a)))
    pin_P = [(c, [1, 0, 0], [0, 0, -1], [0, 1, 0]) for c in cg.pin_points(p["stages"], p["link_len"], a)]
    pins = _replace_occurrences(cg, root, pins[0].component, _world_frames(cg, p, pin_P))
    _capture(design)
    _check(cg, p, root, links, pins, a, "done", final=True)
    return links, pins


_debug = {"steps": [], "errors": []}


def _check(cg, p, root, links, pins, a, label, final=False):
    """Record where every part really is (center of mass) against where the sim puts it, into
    cad/ggsim_debug.json; on the final check of a pose, warn about anything more than 0.5 mm off."""
    acc = adsk.fusion.CalculationAccuracy.LowCalculationAccuracy
    mm = lambda pt: [10.0 * pt.x, 10.0 * pt.y, 10.0 * pt.z]
    R = p["R_PB"]
    to_world_mm = lambda v: [1e3 * x for x in cg.add(p["root"], cg.matvec(R, v))]
    rec = {"label": label, "alpha_deg": math.degrees(a), "root": {}, "links": [], "pins": []}
    worst = []
    expect = {ROLE_BUS: [1e3 * x for x in p["bus_center"]], ROLE_TIP: [1e3 * x for x in cg.tip_center(p, a)]}
    frames = {"links": [f[0] for f in cg.link_frames(p["stages"], p["link_len"], p["link_t"], a)],
              "pins": cg.pin_points(p["stages"], p["link_len"], a)}
    for i in range(root.occurrences.count):
        occ = root.occurrences.item(i)
        role = _role(occ)
        if role not in expect:
            continue
        try:
            got = mm(occ.getPhysicalProperties(acc).centerOfMass)
            err = max(abs(u - v) for u, v in zip(got, expect[role]))
            rec["root"][occ.name] = {"role": role, "com_mm": got, "expected_mm": expect[role], "err_mm": err}
            if err > 0.5:
                worst.append(f"{occ.name} is {err:.1f} mm from its place")
        except Exception as ex:
            _debug["errors"].append(f"{label} {occ.name}: {ex}")
    for kind, occs in (("links", links), ("pins", pins)):
        errs = []
        for k, (occ, o) in enumerate(zip(occs, frames[kind])):
            try:
                got = mm(occ.getPhysicalProperties(acc).centerOfMass)
                exp = to_world_mm(o)
                err = max(abs(u - v) for u, v in zip(got, exp))
                errs.append(err)
                if k < 3:
                    rec[kind].append({"name": occ.name, "com_mm": got, "expected_mm": exp, "err_mm": err})
            except Exception as ex:
                _debug["errors"].append(f"{label} {kind} {k}: {ex}")
                break
        if errs:
            rec[kind + "_max_err_mm"] = max(errs)
            bad = sum(e > 0.5 for e in errs)
            if bad:
                worst.append(f"{bad} of {len(errs)} {kind} are up to {max(errs):.1f} mm from their place")
    _debug["steps"].append(rec)
    if final and worst:
        _warnings.append(f"at {math.degrees(a):.4g} deg: " + "; ".join(worst))


def _reference_sketch(cg, root, p):
    """Mass-free reference geometry: the side-pocket keep-out and the stowed 2U envelope."""
    ref = _find_occ(root, ROLE_REF)
    if ref is None:
        ref = _new_component(root, "GG Reference", ROLE_REF)
    comp = ref.component
    for i in range(comp.sketches.count - 1, -1, -1):
        if comp.sketches.item(i).name.startswith("ggsim"):
            comp.sketches.item(i).deleteMe()
    R = p["R_PB"]
    lo, hi = cg.pocket_box_P(p)
    sk = comp.sketches.add(comp.xYConstructionPlane)
    sk.name = "ggsim side-pocket keep-out"
    for a, b in cg.box_edges(lo, hi):
        A = cg.add(p["root"], cg.matvec(R, a))
        B = cg.add(p["root"], cg.matvec(R, b))
        sk.sketchCurves.sketchLines.addByTwoPoints(sk.modelToSketchSpace(_pt(A)), sk.modelToSketchSpace(_pt(B)))
    # stowed envelope: bus box plus the top section at the stowed pose
    tc = cg.tip_center(p, p["alpha_stow"])
    blo = [p["bus_center"][i] - 0.5 * p["bus_dims"][i] for i in range(3)]
    bhi = [p["bus_center"][i] + 0.5 * p["bus_dims"][i] for i in range(3)]
    tlo = [tc[i] - 0.5 * p["tip_dims"][i] for i in range(3)]
    thi = [tc[i] + 0.5 * p["tip_dims"][i] for i in range(3)]
    elo = [min(blo[i], tlo[i]) for i in range(3)]
    ehi = [max(bhi[i], thi[i]) for i in range(3)]
    sk2 = comp.sketches.add(comp.xYConstructionPlane)
    sk2.name = "ggsim stowed envelope"
    for a, b in cg.box_edges(elo, ehi):
        sk2.sketchCurves.sketchLines.addByTwoPoints(sk2.modelToSketchSpace(_pt(a)), sk2.modelToSketchSpace(_pt(b)))
    return [ehi[i] - elo[i] for i in range(3)]


def _measure(cg, root, alpha_deg):
    """Mass, CM and inertia (about each group's own CM, frame B, SI) of every top-level component."""
    acc = adsk.fusion.CalculationAccuracy.HighCalculationAccuracy
    groups = {}
    for i in range(root.occurrences.count):
        occ = root.occurrences.item(i)
        pr = occ.getPhysicalProperties(acc)
        if pr.mass <= 0:
            continue
        c = pr.centerOfMass
        _, i1, i2, i3 = pr.getPrincipalMomentsOfInertia()
        _, ax, ay, az = pr.getPrincipalAxes()
        _, xx, yy, zz, xy, yz, xz = pr.getXYZMomentsOfInertia()
        moments = [1e-4 * i1, 1e-4 * i2, 1e-4 * i3]
        axes = [[ax.x, ax.y, ax.z], [ay.x, ay.y, ay.z], [az.x, az.y, az.z]]
        key = occ.name if occ.name not in groups else f"{occ.name} #{i}"
        groups[key] = {
            "role": _role(occ) or "other",
            "mass_kg": pr.mass,
            "cm_m": [c.x / CM, c.y / CM, c.z / CM],
            "I_cm_kgm2": cg.inertia_from_principal(moments, axes),
            "principal_moments_kgm2": moments,
            "principal_axes": axes,
            "xyz_raw_kgm2": [1e-4 * v for v in (xx, yy, zz, xy, yz, xz)],
        }
    return {"alpha_deg": alpha_deg, "groups": groups}


def _ask_pose(ui, p):
    s, d = math.degrees(p["alpha_stow"]), math.degrees(p["alpha_final"])
    ret = ui.inputBox(f"Leave the boom in which pose?\n\nType stowed ({s:.4g} deg), deployed ({d:.4g} deg) "
                      "or a link angle in degrees.", TITLE, "stowed")
    value, cancelled = (ret[0], ret[1]) if isinstance(ret, (list, tuple)) else (ret, False)
    if cancelled:
        return None
    v = str(value).strip().lower()
    if v in ("s", "stow", "stowed", ""):
        return p["alpha_stow"]
    if v in ("d", "deploy", "deployed"):
        return p["alpha_final"]
    a = math.radians(float(v.replace("deg", "")))
    if not (0.0 < a < math.pi / 2):
        raise ValueError("the link angle must be between 0 and 90 deg")
    return a


def _intent_name(design):
    """'part', 'assembly' or 'hybrid'. Fusion versions before design intent count as hybrid."""
    try:
        di = design.designIntent
    except AttributeError:
        return "hybrid"
    T = adsk.fusion.DesignIntentTypes
    return {T.PartDesignIntentType: "part", T.AssemblyDesignIntentType: "assembly"}.get(di, "hybrid")


def _get_design(app, ui):
    """The design to build in. The boom needs several internal components, which only a Hybrid design
    allows (a Part design holds one component, an Assembly only external ones), so a Part or Assembly
    design is left alone and the boom goes in a new design (Documents.add makes a Hybrid one)."""
    design = adsk.fusion.Design.cast(app.activeProduct)
    if design is not None and _intent_name(design) != "hybrid":
        _notes.append(f"The open design is a {_intent_name(design).capitalize()} design, which cannot hold the "
                      "boom's components, so the boom was built in a new Hybrid design.")
        design = None
    if design is not None:
        root = design.rootComponent
        ours = any(_role(root.occurrences.item(i)) for i in range(root.occurrences.count))
        if not ours and (root.occurrences.count or root.bRepBodies.count):
            r = ui.messageBox("The active design has other content and no ggsim boom.\n\nYes: build the boom here\n"
                              "No: build it in a new design", TITLE,
                              adsk.core.MessageBoxButtonTypes.YesNoCancelButtonType)
            if r == adsk.core.DialogResults.DialogCancel:
                return None
            if r == adsk.core.DialogResults.DialogNo:
                design = None
    if design is None:
        app.documents.add(adsk.core.DocumentTypes.FusionDesignDocumentType)
        design = adsk.fusion.Design.cast(app.activeProduct)
        if _intent_name(design) != "hybrid":
            design.designIntent = adsk.fusion.DesignIntentTypes.HybridDesignIntentType
        design.fusionUnitsManager.distanceDisplayUnits = adsk.fusion.DistanceUnits.MillimeterDistanceUnits
    if design.designType != adsk.fusion.DesignTypes.ParametricDesignType:
        design.designType = adsk.fusion.DesignTypes.ParametricDesignType
    return design


def _pick_file(ui):
    dlg = ui.createFileDialog()
    dlg.title = "Pick cad_params.json (from ggsim export-cad)"
    dlg.filter = "ggsim CAD parameters (*.json)"
    cad_dir = os.path.join(REPO, "cad")
    if os.path.isdir(cad_dir):
        dlg.initialDirectory = cad_dir
    if dlg.showOpen() != adsk.core.DialogResults.DialogOK:
        return None
    return dlg.filename


# ------------------------------------------------------------------------------------------ entry
def run(context):
    ui = None
    del _warnings[:]
    del _notes[:]
    _debug["steps"], _debug["errors"] = [], []
    path = None
    try:
        app = adsk.core.Application.get()
        ui = app.userInterface
        cg = _load_cadgeom()
        path = _pick_file(ui)
        if not path:
            return
        with open(path) as fh:
            doc = json.load(fh)
        if doc.get("schema_version") != cg.SCHEMA_VERSION:
            ui.messageBox(f"{os.path.basename(path)} has schema_version {doc.get('schema_version')}, this script "
                          f"reads {cg.SCHEMA_VERSION}. Re-run ggsim export-cad with the same repo version.", TITLE)
            return
        p = cg.params_from_json(doc)
        masses = dict(doc["masses"], material=doc["geometry"]["material"])
        a_final_pose = _ask_pose(ui, p)
        if a_final_pose is None:
            return
        design = _get_design(app, ui)
        if design is None:
            return
        if not _sync_parameters(design, doc["fusion_parameters"], ui):
            return
        adsk.doEvents()
        root, bus, tip, links, pins, built = _ensure_structure(design, p, masses)
        env = _reference_sketch(cg, root, p)

        poses = {}
        for name, a in (("stowed", p["alpha_stow"]), ("deployed", p["alpha_final"])):
            links, pins = _pose(cg, p, design, bus, tip, links, pins, a)
            poses[name] = _measure(cg, root, math.degrees(a))
        links, pins = _pose(cg, p, design, bus, tip, links, pins, a_final_pose)
        out = {
            "schema_version": cg.SCHEMA_VERSION,
            "generated_by": "fusion/GGSimBoom",
            "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "fusion_document": app.activeDocument.name,
            "params_file": os.path.basename(path),   # same folder as this file; no local absolute path
            "source_config": doc.get("source_config"),
            "inertia_source": "principal moments and axes from Fusion (about each group's CM)",
            "poses": poses,
            "expected_massprops": doc["expected_massprops"],
            "warnings": list(_warnings),
        }
        out_path = os.path.join(os.path.dirname(path), "cad_massprops.json")
        with open(out_path, "w") as fh:
            json.dump(out, fh, indent=1)
        text, ok = cg.summarize_massprops(out, doc["expected_massprops"])
        try:
            app.activeViewport.fit()
        except Exception:
            pass
        head = (f"{'Built ' + ', '.join(built) if built else 'Updated the existing model'}: {p['stages']} stages, "
                f"{2 * p['stages']} links, {3 * p['stages'] + 2} pins. Pose {math.degrees(a_final_pose):.4g} deg.\n"
                f"Stowed envelope {1e3 * env[0]:.1f} x {1e3 * env[1]:.1f} x {1e3 * env[2]:.1f} mm.\n"
                f"Wrote {out_path}\n\n")
        warn = ("\n\nWarnings:\n- " + "\n- ".join(_warnings)) if _warnings else ""
        if _notes:
            head = "\n".join(_notes) + "\n\n" + head
        try:
            app.log(head + text + warn)
        except Exception:
            pass
        ui.messageBox(head + text + warn + "\n\n(Full text is also in the Text Commands window.)", TITLE)
    except Exception:
        _debug["errors"].append(traceback.format_exc())
        if ui:
            ui.messageBox("GGSimBoom failed:\n\n" + traceback.format_exc(), TITLE)
    finally:
        if path:
            try:
                with open(os.path.join(os.path.dirname(path), "ggsim_debug.json"), "w") as fh:
                    json.dump(_debug, fh, indent=1)
            except Exception:
                pass
