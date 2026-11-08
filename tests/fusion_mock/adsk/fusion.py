import functools
import math
import re

import numpy as np

from .core import _List, Attributes, FloatProperty, Point3D, Vector3D, Matrix3D


class FeatureOperations:
    NewBodyFeatureOperation = 0


class DimensionOrientations:
    AlignedDimensionOrientation, HorizontalDimensionOrientation, VerticalDimensionOrientation = range(3)


class DesignTypes:
    DirectDesignType, ParametricDesignType = range(2)


class DesignIntentTypes:
    PartDesignIntentType, AssemblyDesignIntentType, HybridDesignIntentType = range(3)


class DistanceUnits:
    MillimeterDistanceUnits = 0


class CalculationAccuracy:
    LowCalculationAccuracy, MediumCalculationAccuracy, HighCalculationAccuracy, VeryHighCalculationAccuracy = range(4)


# ---------------------------------------------------------------- parameters and expressions
class _Param:
    def __init__(self, design, name, expression, unit="", comment=""):
        self.design, self.name, self.expression, self.unit, self.comment = design, name, expression, unit, comment

    @property
    def value(self):
        return self.design._eval(self.expression)


class UserParameters(_List):
    def __init__(self, design):
        super().__init__()
        self.design = design

    def add(self, name, value_input, units, comment):
        assert re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name), name
        assert self.itemByName(name) is None, f"parameter {name} exists"
        p = _Param(self.design, name, value_input.expression, units, comment)
        p.value                       # must evaluate
        self._items.append(p)
        return p

    def itemByName(self, name):
        for p in self._items:
            if p.name == name:
                return p
        return None


# ---------------------------------------------------------------- materials
class Material:
    def __init__(self, name, density_g_cm3):
        self.name = name
        self.materialProperties = _MatProps([FloatProperty("Density", density_g_cm3, "structural_Density")])

    @property
    def density_kg_cm3(self):
        return self.materialProperties.itemById("structural_Density").value * 1e-3


class _MatProps(_List):
    def itemById(self, pid):
        for p in self._items:
            if p.id == pid:
                return p
        return None


class Materials(_List):
    def itemByName(self, name):
        for m in self._items:
            if m.name == name:
                return m
        return None

    def addByCopy(self, mat, name):
        m = Material(name, mat.materialProperties.itemById("structural_Density").value)
        self._items.append(m)
        return m


# ---------------------------------------------------------------- mass properties
class _MP:
    """mass, CM (cm), inertia about CM (kg cm^2)."""

    def __init__(self, m=0.0, c=None, I=None, volume=0.0):
        self.m, self.c = m, np.zeros(3) if c is None else np.asarray(c, float)
        self.I = np.zeros((3, 3)) if I is None else np.asarray(I, float)
        self.volume = volume

    def transformed(self, M):
        R, t = M[:3, :3], M[:3, 3]
        return _MP(self.m, R @ self.c + t, R @ self.I @ R.T, self.volume)

    @staticmethod
    def combine(parts):
        parts = [p for p in parts if p.m > 0]
        if not parts:
            return _MP()
        M = sum(p.m for p in parts)
        c = sum(p.m * p.c for p in parts) / M
        I = np.zeros((3, 3))
        for p in parts:
            r = p.c - c
            I += p.I + p.m * (r @ r * np.eye(3) - np.outer(r, r))
        return _MP(M, c, I, sum(p.volume for p in parts))


class PhysicalProperties:
    def __init__(self, mp, density=0.0):
        self._mp = mp
        self.mass = mp.m
        self.volume = mp.volume
        self.density = density
        self.centerOfMass = Point3D(*mp.c)

    def getPrincipalMomentsOfInertia(self):
        w, _ = np.linalg.eigh(self._mp.I)
        return (True, float(w[0]), float(w[1]), float(w[2]))

    def getPrincipalAxes(self):
        _, V = np.linalg.eigh(self._mp.I)
        return (True,) + tuple(Vector3D(*V[:, k]) for k in range(3))

    def getXYZMomentsOfInertia(self):
        c = self._mp.c
        Io = self._mp.I + self._mp.m * (c @ c * np.eye(3) - np.outer(c, c))
        return (True, Io[0, 0], Io[1, 1], Io[2, 2], Io[0, 1], Io[1, 2], Io[0, 2])


@functools.lru_cache(maxsize=64)
def _slot_section(L, r, d, n=1601, m=201):
    """Area moments of a round-ended slot (pin to pin L, radius r) with three holes of diameter d,
    by a midpoint grid. Returns area, int x^2, int y^2 (centroid at the origin by symmetry)."""
    xs = np.linspace(-L / 2 - r, L / 2 + r, n + 1)
    ys = np.linspace(-r, r, m + 1)
    X, Y = np.meshgrid(0.5 * (xs[1:] + xs[:-1]), 0.5 * (ys[1:] + ys[:-1]))
    dA = (xs[1] - xs[0]) * (ys[1] - ys[0])
    inside = (np.abs(X) <= L / 2) | ((X + L / 2) ** 2 + Y ** 2 <= r * r) | ((X - L / 2) ** 2 + Y ** 2 <= r * r)
    for hx in (-L / 2, 0.0, L / 2):
        inside &= (X - hx) ** 2 + Y ** 2 > (d / 2) ** 2
    A = inside.sum() * dA
    return A, (X ** 2 * inside).sum() * dA, (Y ** 2 * inside).sum() * dA


# ---------------------------------------------------------------- sketches
class SketchPoint:
    def __init__(self, p):
        self.geometry = Point3D(p.x, p.y, p.z)


class _Constraint:
    def __init__(self, kind):
        self.objectType = f"adsk::fusion::{kind}Constraint"


class SketchLine:
    def __init__(self, a, b):
        self.startSketchPoint, self.endSketchPoint = a, b
        self.isConstruction = False
        self.geometricConstraints = _List()


class SketchArc:
    def __init__(self, c, s, e):
        self.centerSketchPoint, self.startSketchPoint, self.endSketchPoint = c, s, e
        self.geometricConstraints = _List()


class SketchCircle:
    def __init__(self, c, r):
        self.centerSketchPoint, self.radius = c, r
        self.geometricConstraints = _List()


def _sp(p):
    return p if isinstance(p, SketchPoint) else SketchPoint(p)


class SketchLines(_List):
    def addByTwoPoints(self, a, b):
        ln = SketchLine(_sp(a), _sp(b))
        self._items.append(ln)
        return ln

    def addTwoPointRectangle(self, p1, p2):
        pts = [SketchPoint(Point3D(p1.x, p1.y, 0)), SketchPoint(Point3D(p2.x, p1.y, 0)),
               SketchPoint(Point3D(p2.x, p2.y, 0)), SketchPoint(Point3D(p1.x, p2.y, 0))]
        lines = [SketchLine(pts[i], pts[(i + 1) % 4]) for i in range(4)]
        self._items.extend(lines)
        return _List(lines)


class SketchArcs(_List):
    def addByCenterStartSweep(self, center, start, sweep):
        r = math.hypot(start.x - center.x, start.y - center.y)
        a0 = math.atan2(start.y - center.y, start.x - center.x)
        end = Point3D(center.x + r * math.cos(a0 + sweep), center.y + r * math.sin(a0 + sweep), 0)
        arc = SketchArc(_sp(center), SketchPoint(start), SketchPoint(end))
        self._items.append(arc)
        return arc


class SketchCircles(_List):
    def addByCenterRadius(self, center, r):
        c = SketchCircle(_sp(center), r)
        self._items.append(c)
        return c


class _Curves:
    def __init__(self):
        self.sketchLines, self.sketchArcs, self.sketchCircles = SketchLines(), SketchArcs(), SketchCircles()


class GeometricConstraints(_List):
    def _add(self, kind, *ents):
        for e in ents:
            if hasattr(e, "geometricConstraints"):
                if kind in ("Horizontal", "Vertical") and any(
                        c.objectType.endswith(("HorizontalConstraint", "VerticalConstraint"))
                        for c in e.geometricConstraints._items):
                    raise RuntimeError("over-constrained: line is already horizontal/vertical")
                e.geometricConstraints._items.append(_Constraint(kind))
        c = _Constraint(kind)
        self._items.append(c)
        return c

    def addHorizontal(self, line):
        return self._add("Horizontal", line)

    def addVertical(self, line):
        return self._add("Vertical", line)

    def addMidPoint(self, point, line):
        return self._add("MidPoint", line)

    def addTangent(self, a, b):
        return self._add("Tangent", a, b)

    def addEqual(self, a, b):
        return self._add("Equal", a, b)


class _Dim:
    def __init__(self, sketch, kind, orientation=None):
        self.kind, self.orientation = kind, orientation
        self.parameter = _Param(sketch.comp.design, "d", "1 cm")


class SketchDimensions(_List):
    def __init__(self, sketch):
        super().__init__()
        self.sketch = sketch

    def addDistanceDimension(self, p1, p2, orientation, text_point):
        d = _Dim(self.sketch, "distance", orientation)
        self._items.append(d)
        return d

    def addRadialDimension(self, arc, text_point):
        d = _Dim(self.sketch, "radial")
        self._items.append(d)
        return d

    def addDiameterDimension(self, circle, text_point):
        d = _Dim(self.sketch, "diameter")
        self._items.append(d)
        return d


class Profile:
    def __init__(self, sketch, kind, loops):
        self.sketch, self.kind = sketch, kind
        self.profileLoops = _List([object()] * loops)


class Sketch:
    def __init__(self, comp):
        self.comp = comp
        self.name = "Sketch"
        self.sketchCurves = _Curves()
        self.geometricConstraints = GeometricConstraints()
        self.sketchDimensions = SketchDimensions(self)
        self.originPoint = SketchPoint(Point3D(0, 0, 0))

    @property
    def profiles(self):
        nc = self.sketchCurves.sketchCircles.count
        if self.sketchCurves.sketchArcs.count:
            return _List([Profile(self, "slot", 1 + nc)] + [Profile(self, "circle", 1) for _ in range(nc)])
        if nc:
            return _List([Profile(self, "circle", 1)])
        return _List([Profile(self, "rect", 1)])

    def modelToSketchSpace(self, p):
        return p

    def deleteMe(self):
        self.comp.sketches._items.remove(self)
        return True

    def dims(self, kind, orientation=None):
        return [d.parameter.value for d in self.sketchDimensions._items
                if d.kind == kind and (orientation is None or d.orientation == orientation)]


class Sketches(_List):
    def __init__(self, comp):
        super().__init__()
        self.comp = comp

    def add(self, plane):
        s = Sketch(self.comp)
        self._items.append(s)
        return s


# ---------------------------------------------------------------- bodies and features
class BRepBody:
    def __init__(self, comp, profile, depth_expr):
        self.comp, self.profile, self.depth_expr = comp, profile, depth_expr
        self.name = "Body"
        self.attributes = Attributes()
        self.material = comp.design.materials.itemByName("Steel")

    def _mp(self):
        sk, D = self.profile.sketch, self.comp.design
        t = D._eval(self.depth_expr)
        rho = self.material.density_kg_cm3
        if self.profile.kind == "rect":
            a = sk.dims("distance", DimensionOrientations.HorizontalDimensionOrientation)[0]
            b = sk.dims("distance", DimensionOrientations.VerticalDimensionOrientation)[0]
            V = a * b * t
            m = rho * V
            I = m / 12 * np.diag([b * b + t * t, a * a + t * t, a * a + b * b])
        elif self.profile.kind == "slot":
            L = sk.dims("distance")[0]
            r = sk.dims("radial")[0]
            dh = sk.dims("diameter")[0]
            A, Ixx_a, Iyy_a = _slot_section(L, r, dh)
            V = A * t
            m = rho * V
            I = np.diag([rho * t * Iyy_a + m * t * t / 12, rho * t * Ixx_a + m * t * t / 12, rho * t * (Ixx_a + Iyy_a)])
        else:
            d = sk.dims("diameter")[0]
            r = d / 2
            V = math.pi * r * r * t
            m = rho * V
            I = np.diag([m * (3 * r * r + t * t) / 12, m * (3 * r * r + t * t) / 12, m * r * r / 2])
        return _MP(m, np.zeros(3), I, V)

    @property
    def physicalProperties(self):
        return PhysicalProperties(self._mp(), self.material.density_kg_cm3)


class _ExtrudeInput:
    def __init__(self, profile, op):
        self.profile, self.op, self.expr = profile, op, None

    def setSymmetricExtent(self, value_input, is_full_length, *a):
        assert is_full_length
        self.expr = value_input.expression
        return True


class _Feature:
    def __init__(self, body):
        self.bodies = _List([body])


class ExtrudeFeatures(_List):
    def __init__(self, comp):
        super().__init__()
        self.comp = comp

    def createInput(self, profile, op):
        return _ExtrudeInput(profile, op)

    def add(self, inp):
        assert inp.expr is not None
        b = BRepBody(self.comp, inp.profile, inp.expr)
        self.comp.bRepBodies._items.append(b)
        f = _Feature(b)
        self._items.append(f)
        return f


class _Features:
    def __init__(self, comp):
        self.extrudeFeatures = ExtrudeFeatures(comp)


# ---------------------------------------------------------------- components and occurrences
class Component:
    def __init__(self, design, name="Component"):
        self.design, self.name = design, name
        self.attributes = Attributes()
        self.occurrences = Occurrences(self)
        self.sketches = Sketches(self)
        self.features = _Features(self)
        self.bRepBodies = _List()
        self.xYConstructionPlane = object()

    @property
    def parentDesign(self):
        return self.design

    def _mp(self):
        parts = [b._mp() for b in self.bRepBodies._items]
        parts += [o.component._mp().transformed(o._eff()) for o in self.occurrences._items]
        return _MP.combine(parts)


class Occurrence:
    def __init__(self, parent, comp, m):
        self.parent, self.component = parent, comp
        self._m = m.m.copy()
        self._ov = None          # position override set through a root-context proxy
        self.attributes = Attributes()
        self.isGrounded = False

    @property
    def name(self):
        same = [o for o in self.parent.occurrences._items if o.component is self.component]
        return f"{self.component.name}:{same.index(self) + 1 if self in same else len(same) + 1}"

    @property
    def transform2(self):
        M = Matrix3D()
        M.m = self._m.copy()
        return M

    @transform2.setter
    def transform2(self, M):
        assert not self.isGrounded, "cannot move a grounded occurrence"
        if self.parent is not self.parent.design.rootComponent:
            raise RuntimeError("3 : transform overrides can only be set on Occurrence proxy from root component")
        self._m = M.m.copy()

    def createForAssemblyContext(self, ctx):
        assert ctx.parent is ctx.parent.design.rootComponent and ctx.component is self.parent
        return _OccProxy(self, ctx)

    def _eff(self):
        return self._m if self._ov is None else self._ov

    def deleteMe(self):
        self.parent.occurrences._items.remove(self)
        return True

    def getPhysicalProperties(self, accuracy):
        return PhysicalProperties(self.component._mp().transformed(self._m))


class _OccProxy:
    """Proxy of a nested occurrence in the root context. PROXY_MODE says how its transform2 is read:
    "world" (full transform in root coordinates) or "parent" (relative to the parent component). The
    real Fusion behaviour is not documented, so the tests run the script against both."""
    PROXY_MODE = "world"

    def __init__(self, native, ctx):
        self.native, self.ctx = native, ctx

    @property
    def transform2(self):
        M = Matrix3D()
        M.m = self.ctx._m @ self.native._eff() if self.PROXY_MODE == "world" else self.native._eff().copy()
        return M

    @transform2.setter
    def transform2(self, M):
        # Fusion keeps this as an override in the root context; the native matrix is unchanged
        self.native._ov = np.linalg.inv(self.ctx._m) @ M.m if self.PROXY_MODE == "world" else M.m.copy()

    def getPhysicalProperties(self, accuracy):
        return PhysicalProperties(self.native.component._mp().transformed(self.ctx._m @ self.native._eff()))


class Occurrences(_List):
    def __init__(self, comp):
        super().__init__()
        self.comp = comp

    def addNewComponent(self, m):
        intent = self.comp.design.designIntent
        if intent == DesignIntentTypes.PartDesignIntentType:
            raise RuntimeError("3 : Failed to create component: Part Design documents can only contain one component, "
                               "please add this Part to an Assembly to add multiple components.")
        if intent == DesignIntentTypes.AssemblyDesignIntentType:
            raise RuntimeError("3 : Failed to create component: Assembly documents only take external components")
        c = Component(self.comp.design)
        o = Occurrence(self.comp, c, m)
        self._items.append(o)
        return o

    def addExistingComponent(self, comp, m):
        o = Occurrence(self.comp, comp, m)
        self._items.append(o)
        return o


class _Snapshots:
    hasPendingSnapshot = True

    def add(self):
        return True


class _Units:
    distanceDisplayUnits = None


class Design:
    def __init__(self):
        self.materials = Materials([Material("Steel", 7.85)])
        self.userParameters = UserParameters(self)
        self.rootComponent = Component(self, "root")
        self.designType = DesignTypes.DirectDesignType
        self.designIntent = DesignIntentTypes.HybridDesignIntentType     # what Documents.add creates
        self.fusionUnitsManager = _Units()
        self.snapshots = _Snapshots()

    @staticmethod
    def cast(x):
        return x if isinstance(x, Design) else None

    def _eval(self, expr):
        """Length expressions in cm, angles in rad, plain numbers as is."""
        s = expr

        def repl(mo):
            name = mo.group(0)
            if name in ("mm", "cm", "deg", "pi"):
                return name
            p = self.userParameters.itemByName(name)
            if p is None:
                raise NameError(f"unknown parameter {name} in '{expr}'")
            return f"({p.value!r})"
        s = re.sub(r"[A-Za-z_][A-Za-z0-9_]*", repl, s)
        s = re.sub(r"\bmm\b", "*0.1", s)
        s = re.sub(r"\bcm\b", "*1.0", s)
        s = re.sub(r"\bdeg\b", f"*{math.pi / 180!r}", s)
        return float(eval(s, {"__builtins__": {}}, {"pi": math.pi}))
