import numpy as np


class _Enum:
    pass


class DialogResults(_Enum):
    DialogOK, DialogCancel, DialogYes, DialogNo, DialogError = range(5)


class MessageBoxButtonTypes(_Enum):
    OKButtonType, OKCancelButtonType, RetryCancelButtonType, YesNoButtonType, YesNoCancelButtonType = range(5)


class MessageBoxIconTypes(_Enum):
    NoIconIconType, QuestionIconType, InformationIconType, WarningIconType, CriticalIconType = range(5)


class DocumentTypes(_Enum):
    FusionDesignDocumentType = 0


class Point3D:
    def __init__(self, x, y, z):
        self.x, self.y, self.z = float(x), float(y), float(z)

    @staticmethod
    def create(x=0.0, y=0.0, z=0.0):
        return Point3D(x, y, z)

    def asArray(self):
        return [self.x, self.y, self.z]


class Vector3D(Point3D):
    @staticmethod
    def create(x=0.0, y=0.0, z=0.0):
        return Vector3D(x, y, z)


class Matrix3D:
    def __init__(self):
        self.m = np.eye(4)

    @staticmethod
    def create():
        return Matrix3D()

    def setWithCoordinateSystem(self, origin, x, y, z):
        cols = [np.array(v.asArray()) for v in (x, y, z)]
        for c in cols:
            assert abs(np.linalg.norm(c) - 1) < 1e-9, "axes must be unit vectors"
        R = np.column_stack(cols)
        assert np.allclose(R.T @ R, np.eye(3), atol=1e-9) and np.linalg.det(R) > 0, "axes must be right-handed"
        self.m = np.eye(4)
        self.m[:3, :3] = R
        self.m[:3, 3] = origin.asArray()
        return True

    def asArray(self):
        return [float(v) for v in self.m.flatten()]


class ValueInput:
    def __init__(self, s):
        self.expression = s

    @staticmethod
    def createByString(s):
        return ValueInput(s)


class FloatProperty:
    def __init__(self, name, value, pid):
        self.name, self.value, self.id = name, value, pid

    @staticmethod
    def cast(x):
        return x


class _List:
    def __init__(self, items=None):
        self._items = list(items or [])

    @property
    def count(self):
        return len(self._items)

    def item(self, i):
        return self._items[i]


class Attribute:
    def __init__(self, group, name, value):
        self.groupName, self.name, self.value = group, name, value


class Attributes(_List):
    def add(self, group, name, value):
        a = Attribute(group, name, value)
        self._items.append(a)
        return a

    def itemByName(self, group, name):
        for a in self._items:
            if a.groupName == group and a.name == name:
                return a
        return None


class _FileDialog:
    def __init__(self, ui):
        self.ui = ui
        self.title = self.filter = self.initialDirectory = ""
        self.filename = None

    def showOpen(self):
        self.filename = self.ui.next_file
        return DialogResults.DialogOK


class UserInterface:
    def __init__(self):
        self.messages = []
        self.next_file = None
        self.pose_answer = "stowed"
        self.answer_yes = True

    def createFileDialog(self):
        return _FileDialog(self)

    def inputBox(self, prompt, title="", default=""):
        return [self.pose_answer, False]

    def messageBox(self, text, title="", buttons=None, icon=None):
        self.messages.append(text)
        return DialogResults.DialogYes if self.answer_yes else DialogResults.DialogNo


class _Viewport:
    def fit(self):
        return True


class _Document:
    def __init__(self, design):
        self.design = design
        self.name = "Untitled"


class _Documents:
    def __init__(self, app):
        self.app = app

    def add(self, doc_type):
        from .fusion import Design
        d = Design()
        self.app._doc = _Document(d)
        return self.app._doc


class Application:
    _instance = None

    def __init__(self):
        self.userInterface = UserInterface()
        self.documents = _Documents(self)
        self.activeViewport = _Viewport()
        self._doc = None
        self.logs = []

    @staticmethod
    def get():
        if Application._instance is None:
            Application._instance = Application()
        return Application._instance

    @property
    def activeProduct(self):
        return self._doc.design if self._doc else None

    @property
    def activeDocument(self):
        return self._doc

    def log(self, msg, *a):
        self.logs.append(msg)
