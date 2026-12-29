"""The names of OpenCASCADE that this package uses, in one place. Imported by :func:`toporlogy.cad.kernel.occ` when a
call needs them, never before: loading them takes most of a second."""
# ruff: noqa: F401 - this module only gathers names
from __future__ import annotations

from OCP.BinTools import BinTools
from OCP.Bnd import Bnd_Box, Bnd_OBB
from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepAlgoAPI import (
    BRepAlgoAPI_BuilderAlgo,
    BRepAlgoAPI_Common,
    BRepAlgoAPI_Cut,
    BRepAlgoAPI_Defeaturing,
    BRepAlgoAPI_Fuse,
    BRepAlgoAPI_Section,
    BRepAlgoAPI_Splitter,
)
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_Copy,
    BRepBuilderAPI_GTransform,
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeSolid,
    BRepBuilderAPI_MakeVertex,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_NurbsConvert,
    BRepBuilderAPI_Sewing,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer, BRepCheck_Status
from OCP.BRepClass import BRepClass_FaceClassifier
from OCP.BRepClass3d import BRepClass3d, BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape, BRepExtrema_SupportType
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepLib import BRepLib
from OCP.BRepLProp import BRepLProp_CLProps, BRepLProp_SLProps
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid, BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakePrism,
    BRepPrimAPI_MakeRevol,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.BRepTools import BRepTools, BRepTools_ReShape, BRepTools_WireExplorer
from OCP.GC import GC_MakeArcOfCircle, GC_MakeArcOfEllipse
from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.Geom import (
    Geom_BezierSurface,
    Geom_BSplineSurface,
    Geom_CylindricalSurface,
    Geom_Plane,
    Geom_RectangularTrimmedSurface,
)
from OCP.GeomAbs import GeomAbs_CurveType, GeomAbs_Shape, GeomAbs_SurfaceType
from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve, GeomAPI_ProjectPointOnSurf
from OCP.gp import (
    gp_Ax1,
    gp_Ax2,
    gp_Ax3,
    gp_Circ,
    gp_Cone,
    gp_Cylinder,
    gp_Dir,
    gp_Elips,
    gp_GTrsf,
    gp_Lin,
    gp_Mat,
    gp_Pln,
    gp_Pnt,
    gp_Pnt2d,
    gp_Quaternion,
    gp_Sphere,
    gp_Torus,
    gp_Trsf,
    gp_Vec,
    gp_Vec2d,
    gp_XYZ,
)
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_ReturnStatus
from OCP.IGESCAFControl import IGESCAFControl_Reader, IGESCAFControl_Writer
from OCP.IGESControl import IGESControl_Controller
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
from OCP.Interface import Interface_Static
from OCP.Message import Message, Message_Gravity
from OCP.Precision import Precision
from OCP.Quantity import Quantity_Color, Quantity_TypeOfColor
from OCP.ShapeAnalysis import ShapeAnalysis_Edge, ShapeAnalysis_FreeBounds, ShapeAnalysis_Surface
from OCP.ShapeFix import ShapeFix_Shape, ShapeFix_Shell, ShapeFix_Solid, ShapeFix_Wireframe
from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideAngle, ShapeUpgrade_UnifySameDomain
from OCP.STEPCAFControl import STEPCAFControl_Reader, STEPCAFControl_Writer
from OCP.STEPControl import STEPControl_StepModelType
from OCP.TCollection import TCollection_AsciiString, TCollection_ExtendedString, TCollection_HAsciiString
from OCP.TDataStd import TDataStd_Name, TDataStd_TreeNode
from OCP.TDF import TDF_AttributeIterator, TDF_Label, TDF_Tool
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_Orientation, TopAbs_ShapeEnum, TopAbs_State
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import (
    TopoDS,
    TopoDS_Builder,
    TopoDS_Compound,
    TopoDS_Iterator,
    TopoDS_Shape,
    TopoDS_Shell,
    TopoDS_Solid,
)

from OCP.XCAFApp import XCAFApp_Application
from OCP.XCAFDoc import XCAFDoc, XCAFDoc_ColorType, XCAFDoc_DocumentTool, XCAFDoc_Material, XCAFDoc_ShapeTool


def label_sequence() -> object:
    """An empty list of labels; the binding keeps the class in another place since OpenCASCADE 8."""
    import importlib
    try:
        return importlib.import_module("OCP.collections").Sequence_TDF_Label()
    except (ImportError, AttributeError):
        return importlib.import_module("OCP.TDF").TDF_LabelSequence()


def shape_list(shapes: object) -> object:
    """The kernel's own list of shapes, whose class has moved too."""
    import importlib
    try:
        out = importlib.import_module("OCP.collections").List_TopoDS_Shape()
    except (ImportError, AttributeError):
        out = importlib.import_module("OCP.TopTools").TopTools_ListOfShape()
    for s in shapes:  # type: ignore[attr-defined]
        out.Append(s)
    return out


def point_grid(points: object) -> object:
    """The kernel's own array of points from (n, m, 3) numbers, whose class has moved too."""
    import importlib
    try:
        make = importlib.import_module("OCP.collections").Array2_gp_Pnt
    except (ImportError, AttributeError):
        make = importlib.import_module("OCP.TColgp").TColgp_Array2OfPnt
    rows = [[tuple(map(float, p)) for p in r] for r in points]  # type: ignore[attr-defined]
    out = make(1, len(rows), 1, len(rows[0]))
    for i, r in enumerate(rows, 1):
        for j, p in enumerate(r, 1):
            out.SetValue(i, j, gp_Pnt(*p))
    return out


def _cast(name: str) -> object:
    """From a general shape to its kind; bindings of OpenCASCADE 7 end static names in ``_s``."""
    return getattr(TopoDS, name) if hasattr(TopoDS, name) else getattr(TopoDS, name + "_s")


as_vertex, as_edge, as_wire = _cast("Vertex"), _cast("Edge"), _cast("Wire")
as_face, as_shell, as_solid = _cast("Face"), _cast("Shell"), _cast("Solid")

__all__ = [n for n in dir() if n[0].isalpha() and n not in ("annotations",)]
