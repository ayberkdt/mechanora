"""The solver as a process of its own. FreeCAD's window goes on answering, the lines of the solver are shown while they
come, and it can be ended at any time."""
import json
import tempfile
from pathlib import Path

import FreeCAD as App
from PySide import QtCore

from mechanora_fc import study as studies

PREFERENCES = "User parameter:BaseApp/Preferences/Mod/Mechanora"
RUNNING = {}


def python():
    """The Python that has toporlogy: the preference ``Python``, or ``python3`` in the path."""
    return App.ParamGet(PREFERENCES).GetString("Python", "python3")


class Run(QtCore.QObject):
    """One calculation. ``finished`` is emitted with True or False when it has ended."""

    ended = QtCore.Signal(bool)

    def __init__(self, study):
        super().__init__()
        self.document, self.name = study.Document.Name, study.Name
        self.folder = Path(tempfile.mkdtemp(prefix="mechanora_"))
        self.digest = studies.write(study, self.folder)
        self.lines, self.said, self.rest, self.stopped = [], {}, "", False
        p = self.process = QtCore.QProcess(self)
        env = QtCore.QProcessEnvironment.systemEnvironment()
        for name in ("PYTHONHOME", "PYTHONPATH", "LD_LIBRARY_PATH", "QT_PLUGIN_PATH"):      # those of FreeCAD
            env.remove(name)
        own = App.ParamGet(PREFERENCES).GetString("PythonPath", "")
        if own:
            env.insert("PYTHONPATH", own)
        p.setProcessEnvironment(env)
        p.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        p.setWorkingDirectory(str(self.folder))
        p.readyReadStandardOutput.connect(self.read)
        p.finished.connect(self.finish)
        p.errorOccurred.connect(self.failed_to_start)

    @property
    def study(self):
        doc = App.listDocuments().get(self.document)
        return doc.getObject(self.name) if doc else None

    def start(self):
        self.tell("running")
        self.process.start(python(), ["-m", "toporlogy.execution.surface_results", "study.yaml", "results"])

    def tell(self, text):
        s = self.study
        if s is not None:
            s.State = text

    def read(self):
        text = self.rest + bytes(self.process.readAllStandardOutput()).decode("utf-8", "replace")
        *lines, self.rest = text.split("\n")
        for line in lines:
            if line.startswith("@@ "):
                self.said.update(json.loads(line[3:]))
            elif line.strip():
                self.lines.append(line)
                App.Console.PrintLog(f"Mechanora: {line}\n")
                self.tell("running: " + line[:120])

    def stop(self):
        """End the solver: asked first, and killed when it has not ended after two seconds."""
        self.stopped = True
        self.process.terminate()
        QtCore.QTimer.singleShot(2000, self.kill)

    def kill(self):
        if self.process.state() != QtCore.QProcess.NotRunning:
            self.process.kill()

    def failed_to_start(self, error):
        if error == QtCore.QProcess.FailedToStart:
            self.said["failed"] = [["", f"{python()} could not be started; the preference Python of Mechanora names "
                                        "the Python that has toporlogy"]]
            self.finish(-1)

    def finish(self, code, *_):
        if self.name not in RUNNING.get(self.document, {}):
            return
        del RUNNING[self.document][self.name]
        self.read()
        s = self.study
        ok = not self.stopped and "done" in self.said
        if s is not None:
            if ok:
                s.State = "calculated" + ("" if self.said.get("status") == "ok" else
                                          "; the results have notes, see the report")
                s.Digest, s.Folder = self.digest, str(self.folder / "results")
            elif self.stopped:
                s.State = "stopped by the user"
            else:
                why = self.said.get("failed") or [["", self.lines[-1] if self.lines else f"ended with code {code}"]]
                s.State = "failed: " + "; ".join(f"{a}: {b}" if a else b for a, b in why)
            log = s.Document.getObject(f"{s.Name}_log") or s.Document.addObject("App::TextDocument", f"{s.Name}_log")
            log.Label, log.Text = f"Log of {s.Label}", "\n".join([*self.lines, s.State])
            if s not in log.InList:
                s.addObject(log)
        self.ended.emit(ok)


def solve(study):
    """Start the calculation of a study; one at a time for each."""
    mine = RUNNING.setdefault(study.Document.Name, {})
    if study.Name in mine:
        raise studies.StudyError(f"{study.Label} is being calculated already")
    run = Run(study)
    mine[study.Name] = run
    run.start()
    return run


def running(study):
    return RUNNING.get(study.Document.Name, {}).get(study.Name)
