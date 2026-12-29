"""The workbench Mechanora for FreeCAD: a study of a part, solved by Mechanora in a process of its own."""
import FreeCADGui as Gui


class MechanoraWorkbench(Gui.Workbench):
    MenuText = "Mechanora"
    ToolTip = "Stress, vibration and buckling of a part"

    def __init__(self):
        from pathlib import Path

        import mechanora_fc
        self.__class__.Icon = str(Path(mechanora_fc.__file__).resolve().parents[1] / "resources" / "mechanora.svg")

    def Initialize(self):
        from mechanora_fc import commands
        names = commands.register()
        self.appendToolbar("Mechanora", names)
        self.appendMenu("Mechanora", names)

    def GetClassName(self):
        return "Gui::PythonWorkbench"


Gui.addWorkbench(MechanoraWorkbench())
