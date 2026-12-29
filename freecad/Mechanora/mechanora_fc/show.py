"""Results on the part: the surface of the mesh, moved and coloured, with a scale beside it. Everything that is drawn
comes from ``surface.json``; nothing is calculated here but colours."""
import json
import math
from pathlib import Path

import FreeCAD as App
import FreeCADGui as Gui
from pivy import coin

ICONS = Path(__file__).resolve().parents[1] / "resources"
# the map viridis at nine places: dark to light, readable without colour vision
MAP = [(0.267, 0.005, 0.329), (0.283, 0.141, 0.458), (0.254, 0.265, 0.530), (0.207, 0.372, 0.553),
       (0.164, 0.471, 0.558), (0.128, 0.567, 0.551), (0.267, 0.749, 0.441), (0.622, 0.854, 0.226),
       (0.993, 0.906, 0.144)]
CACHE = {}


def colour(t):
    x = max(0.0, min(1.0, t)) * (len(MAP) - 1)
    i = min(int(x), len(MAP) - 2)
    return tuple(a + (x - i) * (b - a) for a, b in zip(MAP[i], MAP[i + 1], strict=True))


def surface(folder):
    """The file ``surface.json`` of a folder, or None when it is gone."""
    f = Path(folder) / "surface.json"
    if not folder or not f.is_file():
        return None
    key = str(f), f.stat().st_mtime_ns
    if key not in CACHE:
        CACHE.clear()
        CACHE[key] = json.loads(f.read_text(encoding="utf-8"))
    return CACHE[key]


def values_of(state):
    """What the colours of a state say: von Mises stress, or the size of the displacement of a shape."""
    if "von_mises" in state:
        return state["von_mises"], "von Mises stress"
    return [math.sqrt(sum(c * c for c in u)) for u in state["displacement"]], "displacement (shape, no size)"


def largest(data, state):
    v, what = values_of(state)
    k = max(range(len(v)), key=v.__getitem__)
    return v[k], data["points"][k], what


class Plain:
    """View of the objects that only stand in the tree."""

    def __init__(self, view, kind):
        self.kind = kind
        view.Proxy = self

    def getIcon(self):
        f = ICONS / f"{self.kind.lower()}.svg"
        return str(f if f.is_file() else ICONS / "mechanora.svg")

    def attach(self, view):
        return None

    def dumps(self):
        return self.kind

    def loads(self, state):
        self.kind = state


class ResultView(Plain):
    """View of a result: triangles with a colour at every corner, and a scale at the left side of the window."""

    def attach(self, view):
        self.root, self.obj = coin.SoSeparator(), view.Object
        view.addDisplayMode(self.root, "Result")
        self.draw(view.Object)

    def getDisplayModes(self, view):
        return ["Result"]

    def getDefaultDisplayMode(self):
        return "Result"

    def setDisplayMode(self, mode):
        return mode

    def updateData(self, obj, name):
        if name in ("Shown", "Scale", "Folder") and getattr(self, "root", None) is not None:
            self.draw(obj)

    def draw(self, obj):
        self.root.removeAllChildren()
        if "Shown" not in obj.PropertiesList:
            return
        data = surface(obj.Folder)
        state = next((s for s in data["states"] if s["name"] == obj.Shown), None) if data else None
        if state is None:
            return
        v, what = values_of(state)
        top, low = max(v), min(v)
        span = top - low if top - low > 1e-6 * max(abs(top), abs(low)) else math.inf               # the same everywhere
        P, U = data["points"], state["displacement"]
        most = max(math.sqrt(sum(c * c for c in u)) for u in U) or 1.0
        size = math.dist([min(p[i] for p in P) for i in range(3)], [max(p[i] for p in P) for i in range(3)])
        scale = obj.Scale if obj.Scale > 0 else 0.05 * size / most
        at = coin.SoCoordinate3()
        at.point.setValues(0, len(P), [[a + scale * b for a, b in zip(p, u, strict=True)]
                                       for p, u in zip(P, U, strict=True)])
        paint, bind = coin.SoMaterial(), coin.SoMaterialBinding()
        paint.diffuseColor.setValues(0, len(v), [colour((x - low) / span) for x in v])
        bind.value = coin.SoMaterialBinding.PER_VERTEX_INDEXED
        faces, order = coin.SoIndexedFaceSet(), []
        for t in data["triangles"]:
            order += [*t, -1]
        faces.coordIndex.setValues(0, len(order), order)
        hints = coin.SoShapeHints()
        hints.vertexOrdering, hints.creaseAngle = coin.SoShapeHints.COUNTERCLOCKWISE, 0.5
        for node in (hints, at, bind, paint, faces, self.legend(obj, state, what, low, top, scale, data["units"])):
            self.root.addChild(node)

    @staticmethod
    def legend(obj, state, what, low, top, scale, units):
        """A strip with its numbers, drawn in the plane of the window."""
        out, cam = coin.SoAnnotation(), coin.SoOrthographicCamera()
        cam.height, cam.viewportMapping = 2.0, coin.SoCamera.LEAVE_ALONE
        cam.position, cam.nearDistance, cam.farDistance = (0.0, 0.0, 1.0), 0.0, 2.0
        light = coin.SoLightModel()
        light.model = coin.SoLightModel.BASE_COLOR
        out.addChild(cam)
        out.addChild(light)
        x0, x1, y0, y1, n = -0.95, -0.90, -0.6, 0.6, 32
        X = [(x, y0 + (y1 - y0) * k / n, 0.0) for k in range(n + 1) for x in (x0, x1)]
        at, paint, bind, strip = coin.SoCoordinate3(), coin.SoMaterial(), coin.SoMaterialBinding(), coin.SoQuadMesh()
        at.point.setValues(0, len(X), X)
        paint.diffuseColor.setValues(0, len(X), [colour(k / n) for k in range(n + 1) for _ in range(2)])
        bind.value = coin.SoMaterialBinding.PER_VERTEX
        strip.verticesPerRow, strip.verticesPerColumn = 2, n + 1
        for node in (at, bind, paint, strip):
            out.addChild(node)
        unit = f"{units.get('force', 'N')}/{units.get('length', 'mm')}²" if what.startswith("von") else ""
        unit = "MPa" if unit == "N/mm²" else unit
        more = f"{state['frequency']:.4g} Hz" if "frequency" in state else \
            f"factor {state['factor']:.4g}" if "factor" in state else ""
        old = ", OUT OF DATE" if getattr(obj.Proxy, "old", False) else ""
        texts = [(x0, y1 + 0.10, f"{state['name']}{old}  {more}"),
                 (x0, y1 + 0.04, f"{what} {unit}  (moved x {scale:.3g})")]
        texts += [(x1 + 0.02, y0 + (y1 - y0) * k / 4 - 0.01, f"{low + (top - low) * k / 4:.4g}") for k in range(5)]
        ink, bound = coin.SoMaterial(), coin.SoMaterialBinding()
        ink.diffuseColor, bound.value = (0.1, 0.1, 0.1), coin.SoMaterialBinding.OVERALL
        font = coin.SoFont()
        font.size = 14.0
        for node in (bound, ink, font):
            out.addChild(node)
        for x, y, words in texts:
            one, move, text = coin.SoSeparator(), coin.SoTranslation(), coin.SoText2()
            move.translation, text.string = (x, y, 0.1), words
            one.addChild(move)
            one.addChild(text)
            out.addChild(one)
        return out


def dress(obj, kind):
    """Give a new object its view."""
    if obj.ViewObject is not None:
        (ResultView if kind == "Result" else Plain)(obj.ViewObject, kind)


def show(study):
    """The result object of a study, made or brought up to date. A result that belongs to another state of the study
    says so in its name."""
    from mechanora_fc import objects
    from mechanora_fc.study import current
    data = surface(study.Folder)
    if data is None:
        return None
    r = next(iter(objects.parts_of(study, "Result")), None) or objects.add("Result", study)
    r.Proxy.old = current(study) != study.Digest
    r.Label = f"Result of {study.Label}" + (" (out of date)" if r.Proxy.old else "")
    names, was = [s["name"] for s in data["states"]], r.Shown
    r.Shown = names
    r.Shown = was if was in names else names[0]
    r.Folder, r.Digest = study.Folder, study.Digest
    state = next(s for s in data["states"] if s["name"] == r.Shown)
    top, at, what = largest(data, state)
    r.Largest = f"{what} {top:.6g} at ({', '.join(f'{c:.4g}' for c in at)})"
    if study.Part is not None and study.Part.ViewObject is not None:
        study.Part.ViewObject.Visibility = False
    r.ViewObject.Visibility = True
    App.ActiveDocument.recompute()
    Gui.SendMsgToActiveView("ViewFit")
    return r
