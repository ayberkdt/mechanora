"""Runs inside FreeCAD on a virtual screen: draws parts, sets up studies by the commands of the workbench, solves, stops
and looks at what is shown. Writes one JSON file with everything that the tests ask for (record GP_G3_workbench).

    FreeCAD -M freecad/Mechanora tests/toporlogy/_workbench_drive.py        with MECHANORA_DRIVE = a JSON request"""
import json
import os
import time
import traceback
from pathlib import Path

import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtWidgets

ASK = json.loads(Path(os.environ["MECHANORA_DRIVE"]).read_text())
OUT = Path(ASK["out"])
got = {"version": App.Version()[:3], "steps": []}


def wait(until, most=300.0):
    """Turn the event loop until something holds; the times between two beats of a clock show whether the window goes on
    answering."""
    beats, clock = [time.perf_counter()], QtCore.QTimer()
    clock.timeout.connect(lambda: beats.append(time.perf_counter()))
    clock.start(20)
    t = time.perf_counter()
    while not until() and time.perf_counter() - t < most:
        QtWidgets.QApplication.processEvents(QtCore.QEventLoop.AllEvents, 20)
        time.sleep(0.002)
    clock.stop()
    gaps = [b - a for a, b in zip(beats, beats[1:])]
    return {"seconds": time.perf_counter() - t, "beats": len(beats), "longest gap": max(gaps, default=0.0)}


def run(name):
    Gui.runCommand(f"Mechanora_{name}")


def pick(obj, *faces):
    Gui.Selection.clearSelection()
    if not faces:
        Gui.Selection.addSelection(obj.Document.Name, obj.Name)
    for f in faces:
        Gui.Selection.addSelection(obj.Document.Name, obj.Name, f)


def face_at(obj, axis, value):
    return next(f"Face{i + 1}" for i, f in enumerate(obj.Shape.Faces)
                if abs(f.CenterOfMass[axis] - value) < 1e-6 and f.normalAt(0, 0)[axis] ** 2 > 0.99)


def picture(name):
    Gui.ActiveDocument.ActiveView.viewIsometric()
    Gui.SendMsgToActiveView("ViewFit")
    QtWidgets.QApplication.processEvents()
    Gui.ActiveDocument.ActiveView.saveImage(str(OUT / name), 1000, 700, "White")


def alive(pid):
    return pid > 0 and Path(f"/proc/{pid}").exists() and "Z" not in Path(f"/proc/{pid}/stat").read_text().split(")")[-1].split()[0]


def cantilever():
    from mechanora_fc import objects, runner, show
    doc = App.newDocument("bar")
    base, tool = doc.addObject("Part::Box", "Bar"), doc.addObject("Part::Cylinder", "Drill")
    base.Length, base.Width, base.Height = 100, 20, 10
    tool.Radius, tool.Height, tool.Placement.Base = 4, 30, App.Vector(70, 10, -10)
    part = doc.addObject("Part::Cut", "Plate")
    part.Base, part.Tool = base, tool
    doc.recompute()
    pick(part)
    run("NewStudy")
    s = objects.studies(doc)[0]
    got["study"] = {"part": s.Part.Name, "size": s.Size.Value, "group": [objects.kind_of(o) for o in s.Group]}
    run("Check")
    got["steps"].append(s.State)
    pick(part, face_at(part, 0, 0.0))
    run("Support")
    pick(part, face_at(part, 0, 100.0))
    run("Force")
    load = objects.parts_of(s, "Load")[0]
    got["force along the inner normal"] = [load.X.getValueAs("N").Value, load.Y.getValueAs("N").Value, load.Z.getValueAs("N").Value]
    load.X, load.Y, load.Z, load.Case = "0 N", "0 N", "-0.2 kN", "bend"
    pick(part, face_at(part, 0, 100.0))
    run("Force")
    push = objects.parts_of(s, "Load")[1]
    push.Case = "push"
    pick(part, "Face1")
    run("Weight")
    objects.parts_of(s, "Load")[2].Case = "weight"
    pick(part, *(f"Face{i + 1}" for i, f in enumerate(part.Shape.Faces) if "Cylinder" in type(f.Surface).__name__))
    run("Group")
    run("MeshSize")
    s.Size, s.Modes, s.Buckling = 6.0, 2, "push"
    objects.parts_of(s, "Material")[0].E = "200 GPa"
    run("Check")
    got["steps"].append(s.State)
    run("Solve")
    r = runner.running(s)
    got["solve"] = {"pid": int(r.process.processId()), "stop is offered": Gui.isCommandActive("Mechanora_Stop"),
                    "solve is not": not Gui.isCommandActive("Mechanora_Solve")}
    got["solve"] |= wait(lambda: runner.running(s) is None)
    got["steps"].append(s.State)
    got["folder"], got["digest"] = s.Folder, s.Digest
    got["spec"] = json.loads((Path(s.Folder).parent / "study.yaml").read_text())
    res = objects.parts_of(s, "Result")
    got["shown"] = {"n": len(res), "states": res[0].getEnumerationsOfProperty("Shown"), "largest": res[0].Largest,
                    "label": res[0].Label, "part is hidden": not part.ViewObject.Visibility}
    picture("bend.png")
    pts = res[0].ViewObject.RootNode
    got["shown"]["children"] = pts.getNumChildren()
    # the points and colours that the window holds, read back from the scene
    from pivy import coin
    find = coin.SoSearchAction()
    find.setType(coin.SoCoordinate3.getClassTypeId())
    find.setInterest(coin.SoSearchAction.FIRST)
    find.apply(res[0].ViewObject.Proxy.root)
    P = find.getPath().getTail().point
    data = show.surface(s.Folder)
    state = next(q for q in data["states"] if q["name"] == res[0].Shown)
    k = max(range(P.getNum()), key=lambda i: sum((a - b) ** 2 for a, b in zip(P[i].getValue(), data["points"][i])))
    move = [a - b for a, b in zip(P[k].getValue(), data["points"][k])]
    got["shown"]["scene"] = {"points": P.getNum(), "of": len(data["points"]),
                             "move over displacement": [a / b for a, b in zip(move, state["displacement"][k]) if abs(b) > 1e-6]}
    res[0].Shown = "mode 1"
    picture("mode.png")
    res[0].Shown = "buckling of push, 1"
    picture("buckling.png")
    # a change makes the result old
    load.Z = "-0.4 kN"
    run("Show")
    run("Show")
    got["old"] = {"label": objects.parts_of(s, "Result")[0].Label}
    picture("old.png")
    load.Z = "-0.2 kN"
    # a wrong material
    m = objects.parts_of(s, "Material")[0]
    m.Nu = 0.6
    run("Solve")
    wait(lambda: runner.running(s) is None)
    got["steps"].append(s.State)
    m.Nu = 0.3
    # stopping
    s.Size = 1.2
    run("Solve")
    r = runner.running(s)
    wait(lambda: any("cells" in q or "mesh" in q for q in r.lines), 20.0)
    pid = int(r.process.processId())
    was = alive(pid)
    t = time.perf_counter()
    run("Stop")
    wait(lambda: runner.running(s) is None, 20.0)
    got["stop"] = {"was alive": was, "is alive": alive(pid), "seconds": time.perf_counter() - t, "state": s.State,
                   "results kept": s.Folder == got["folder"]}
    # a Python that is not there
    p = App.ParamGet(runner.PREFERENCES)
    own = p.GetString("Python")
    p.SetString("Python", "/nowhere/python")
    run("Solve")
    wait(lambda: runner.running(s) is None, 20.0)
    got["steps"].append(s.State)
    p.SetString("Python", own)
    s.Size = 6.0
    doc.saveAs(str(OUT / "bar.FCStd"))
    log = doc.getObject("Study_log")
    got["log"] = log.Text if log else ""


def stack():
    """Two blocks that touch, pressed together."""
    from mechanora_fc import objects, runner
    doc = App.newDocument("stack")
    a, b = doc.addObject("Part::Box", "Low"), doc.addObject("Part::Box", "High")
    for o, z in ((a, 0.0), (b, 10.0)):
        o.Length, o.Width, o.Height, o.Placement.Base = 20, 20, 10, App.Vector(0, 0, z)
    both = doc.addObject("Part::Compound", "Both")
    both.Links = [a, b]
    doc.recompute()
    pick(both)
    run("NewStudy")
    s = objects.studies(doc)[0]
    F = both.Shape.Faces
    of = [i for i, f in enumerate(F) if abs(f.normalAt(0, 0).z) > 0.99]
    at = {(round(F[i].CenterOfMass.z, 6), F[i].normalAt(0, 0).z > 0): f"Face{i + 1}" for i in of}
    pick(both, at[0.0, False])
    run("Support")
    objects.parts_of(s, "Support")[0].Kind = "Roller"
    for axis, i in ((0, 1), (1, 2)):
        pick(both, *(f"Face{k + 1}" for k, f in enumerate(F) if abs(f.CenterOfMass[axis]) < 1e-6 and f.normalAt(0, 0)[axis] ** 2 > 0.99))
        run("Support")
        objects.parts_of(s, "Support")[i].Kind = "Roller"
    pick(both, at[20.0, True])
    run("Pressure")
    objects.parts_of(s, "Load")[0].Pressure = "50 MPa"
    pick(both, at[10.0, True], at[10.0, False])
    run("Contact")
    s.Size = 7.0
    run("Solve")
    wait(lambda: runner.running(s) is None)
    got["stack"] = {"state": s.State, "folder": s.Folder, "spec": json.loads((Path(s.Folder).parent / "study.yaml").read_text())} \
        if s.Folder else {"state": s.State}
    picture("stack.png")


def main():
    try:
        from mechanora_fc import runner
        p = App.ParamGet(runner.PREFERENCES)
        p.SetString("Python", ASK["python"])
        p.SetString("PythonPath", ASK["pythonpath"])
        Gui.activateWorkbench("MechanoraWorkbench")
        got["workbench"] = Gui.activeWorkbench().MenuText
        got["commands"] = [c for c in Gui.listCommands() if c.startswith("Mechanora_")]
        for step in (cantilever, stack):
            step()
    except Exception:
        got["error"] = traceback.format_exc()
    (OUT / "drive.json").write_text(json.dumps(got, indent=1, default=str))
    os._exit(0)


QtCore.QTimer.singleShot(300, main)
