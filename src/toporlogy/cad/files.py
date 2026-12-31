"""CAD files in and out: STEP (AP203, AP214, AP242), IGES and OpenCASCADE's BREP.

    whole = read_cad("machine.step")            # CadAssembly: parts, tree, places, names, colours, materials
    whole.source.unit, whole.source.left_out    # the file's own unit; what of it was not taken over
    write_cad(whole, "again.step")

**What is read.** Solids, shells and faces with their exact surfaces; the tree of an assembly with the places and names
of all uses, a part that is used often only once; names of faces and solids; colours; materials with their density.
Lengths come out in millimetres whatever the file's unit is.

**What is not read** stands in :attr:`CadSource.left_out`, by kind and number: tolerances and dimensions, notes,
kinematics, meshes of AP209, views, and every entity that this library does not know by name. Two counts are held
against the text of a STEP file, which is read a second time without the kernel (:mod:`toporlogy.cad.step_text`): the
faces and the solids. If the kernel dropped one, ``left_out`` says so.

**Nothing is repaired.** Shapes are as the kernel read them; the kernel's reader may enlarge tolerances and rebuild
curves on surfaces, which it does for every file. What is wrong with a shape is found by
:func:`toporlogy.cad.findings.examine`.

STEP, IGES and BREP files hold no code. A damaged file can crash the kernel, and with it the process that reads, or
keep it reading for ever: ``read_cad(path, limit=60)`` has it read in a process of its own first."""
from __future__ import annotations

import re
from collections.abc import Iterator, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.cad._trial import trouble
from toporlogy.cad.assembly import CadAssembly, CadNode
from toporlogy.cad.kernel import brep_shape, cad_kernel, occ
from toporlogy.cad.model import CadPart, _trsf, cad_part, placement_error
from toporlogy.cad.step_text import StepError, StepText
from toporlogy.core.digest import file_digest

__all__ = ["CadFileError", "CadSource", "LeftOut", "read_cad", "write_cad"]

KINDS = {".step": "STEP", ".stp": "STEP", ".p21": "STEP", ".igs": "IGES", ".iges": "IGES", ".brep": "BREP",
         ".brp": "BREP"}
SCHEMAS = {"AP203": "AP203", "AP214": "AP214IS", "AP242": "AP242DIS"}
UNITS = {"mm": "MM", "m": "M", "cm": "CM", "um": "UM", "inch": "INCH", "ft": "FT"}

#: entities of a STEP file that hold something which is not taken over, by what they are
NOT_TAKEN = {
    "geometric tolerances": r".*_TOLERANCE|TOLERANCE_ZONE.*|DATUM.*|GEOMETRIC_TOLERANCE.*",
    "dimensions": r"DIMENSIONAL_(?!EXPONENTS).*|ANGULAR_(LOCATION|SIZE)|PLUS_MINUS_TOLERANCE|LIMITS_AND_FITS",
    "notes and drawings": r"DRAUGHTING_.*|ANNOTATION_.*|TEXT_LITERAL.*|LEADER_.*|.*_CALLOUT.*",
    "saved views": r"CAMERA_MODEL.*|VIEW_VOLUME|PRESENTATION_VIEW",
    "motion and joints": r"KINEMATIC_.*|.*_PAIR(_.*)?|MECHANISM.*",
    "finite element models": r"FEA_.*|NODE|ELEMENT_.*|.*_ELEMENT_.*|NODAL_.*",
    "triangles": r"TESSELLATED_.*|TRIANGULATED_.*|COMPLEX_TRIANGULATED_.*|COORDINATES_LIST",
    "composite layers": r"PLY_.*|COMPOSITE_.*(?<!CURVE)(?<!SEGMENT)(?<!CURVE_ON_SURFACE)$|LAMINATE_.*",
}
#: entities whose content arrives, or that only tie others together
TAKEN = re.compile(
    r".*(POINT|DIRECTION|VECTOR|PLACEMENT.*|LINE|CIRCLE|ELLIPSE|HYPERBOLA|PARABOLA|CURVE.*|POLYLINE|PLANE|SURFACE.*|"
    r"KNOTS|BEZIER.*|FACE.*|EDGE.*|LOOP|SHELL|BREP.*|VERTEX.*|VOIDS|SOLID.*|SPHERE|TORUS|BLOCK|CONE|CYLINDER|"
    r"REPRESENTATION.*|PRODUCT.*|APPLICATION_.*|UNIT.*|MEASURE.*|COLOUR.*|STYLE.*|STYLED_ITEM|LAYER.*|CONTEXT.*|"
    r"TRANSFORMATION.*|MAPPED_ITEM|USAGE_OCCURRENCE.*|DATE.*|TIME.*|PERSON.*|ORGANIZATION.*|APPROVAL.*|SECURITY.*|"
    r"DOCUMENT.*|PROPERTY_DEFINITION.*|DEFINITION.*|SHAPE_ASPECT.*|DIMENSIONAL_EXPONENTS|EXPONENTS|MATERIAL.*|"
    r"DESCRIPTIVE_.*|ROLE|ASSIGNMENT|CERTIFICATION.*|CONTRACT.*|DESIGN_.*|MECHANICAL_.*|GENERAL_PROPERTY.*|FILL_AREA.*|"
    r"EXTERNALLY_.*|EXTERNAL.*|CLOSED_SHELL|OPEN_SHELL|GEOMETRIC_.*SET|SEAM_CURVE|PCURVE|REPARAMETRIZED.*|OUTER_.*|"
    r"RATIONAL_.*|QUASI_.*|UNIFORM_.*|TRIMMED_CURVE|DEGENERATE_.*|SWEPT_.*|OFFSET_.*|CSG_.*|BOOLEAN_.*|HALF_SPACE.*|"
    r"NAME_ASSIGNMENT|IDENTIFICATION.*|ID_ATTRIBUTE|DESCRIPTION_ATTRIBUTE|NAME_ATTRIBUTE|OVER_RIDING.*|INVISIBILITY)$")
LEFT_WORDS = {"STYLED_ITEM"}


class CadFileError(ValueError):
    """The file is no CAD file, is of a kind that is not read, or the kernel could not read it."""


@dataclass(frozen=True)
class LeftOut:
    """Something in the file that did not arrive. ``what``: kind; ``number``: how many entities; ``entities``: their
    names in the file; ``level``: "note" (nothing for a calculation), "warning" (look at it), "error" (a shape is
    missing)."""

    what: str
    number: int
    entities: tuple[str, ...]
    level: str

    def __str__(self) -> str:
        return f"{self.level}: {self.number} × {self.what} ({', '.join(self.entities[:4])})"


@dataclass(frozen=True)
class CadSource:
    """Where an assembly came from. ``digest``: of the file; ``unit``: name of the file's unit of length and its size in
    millimetres; ``declared``: volumes, areas and centres that the file itself states for its parts, if it does."""

    path: str
    digest: str
    kind: str
    schema: str
    program: str
    unit: str
    unit_mm: float
    kernel: str
    left_out: tuple[LeftOut, ...] = ()
    declared: Mapping[str, dict[str, Any]] = field(default_factory=dict)

    @property
    def complete(self) -> bool:
        """No shape is missing."""
        return not any(x.level == "error" for x in self.left_out)


def _document() -> Any:
    K = occ()
    app = K.XCAFApp_Application.GetApplication_s()
    doc = K.TDocStd_Document(K.TCollection_ExtendedString("MDTV-XCAF"))
    app.NewDocument(K.TCollection_ExtendedString("MDTV-XCAF"), doc)
    return doc


def read_cad(path: str | Path, unit: str | None = None, limit: float | None = None) -> CadAssembly:
    """The parts of a CAD file and how they stand together. ``unit``: for a file that states none (BREP), what its
    numbers mean: "mm" (taken when nothing is said), "m", "cm", "um", "inch", "ft".

    ``limit``: seconds. The file is then read in a process of its own first, and one on which the kernel crashes or
    does not come to an end is a :class:`CadFileError` here and no more; it takes twice the time."""
    p = Path(path)
    kind = KINDS.get(p.suffix.lower())
    if kind is None:
        raise CadFileError(f"{p.name}: .step, .stp, .iges, .igs or .brep; triangles are read by "
                           "toporlogy.cad.triangle_files, .FCStd by toporlogy.cad.freecad")
    if not p.is_file():
        raise CadFileError(f"there is no file {p}")
    if unit is not None and (kind != "BREP" or unit not in UNITS):
        raise CadFileError(f"{p.name}: the file states its own unit" if kind != "BREP" else
                           f"unit: one of {', '.join(UNITS)}")
    why = None if limit is None else trouble(p, limit)
    if why is not None:
        raise CadFileError(why if p.name in why else f"{p.name}: {why}")
    try:
        return _read_brep(p, unit or "mm") if kind == "BREP" else _read_document(p, kind)
    except StepError as e:
        raise CadFileError(str(e) if p.name in str(e) else f"{p.name}: {e}") from e


def _read_document(p: Path, kind: str) -> CadAssembly:
    K = occ()
    text = StepText.read(p) if kind == "STEP" else None
    if text is not None and text.missing:                                     # the kernel follows a pointer to nothing
        raise CadFileError(f"{p.name} is damaged: it names {len(text.missing)} entities that it does not hold, "
                           f"#{text.missing[0]} is the first")
    K.Interface_Static.SetCVal_s("xstep.cascade.unit", "MM")
    before = K.Interface_Static.IVal_s("read.stepcaf.subshapes.name")
    K.Interface_Static.SetIVal_s("read.stepcaf.subshapes.name", 1)
    try:
        r = K.STEPCAFControl_Reader() if kind == "STEP" else K.IGESCAFControl_Reader()
        for mode in ("SetNameMode", "SetColorMode", "SetLayerMode", "SetPropsMode", "SetMatMode"):
            if hasattr(r, mode):
                getattr(r, mode)(True)
        if r.ReadFile(str(p)) != K.IFSelect_ReturnStatus.IFSelect_RetDone:
            raise CadFileError(f"{p.name}: the kernel cannot read this {kind} file")
        doc = _document()
        if not r.Transfer(doc):
            raise CadFileError(f"{p.name}: nothing in this file became a shape")
    finally:
        K.Interface_Static.SetIVal_s("read.stepcaf.subshapes.name", before)
    parts, root = _Tree(doc).read(p.stem)
    unit, size, schema, program = _facts(p, text)
    source = CadSource(str(p), file_digest(p), kind, schema, program, unit, size, cad_kernel().version,
                       _left_out(text, parts) if text is not None else (), _declared(text) if text is not None else {})
    return CadAssembly(parts, root, source)


def _facts(p: Path, text: StepText | None) -> tuple[str, float, str, str]:
    if text is not None:
        name, metres = text.length_unit
        return name or "unknown", metres * 1000.0 if name else float("nan"), text.schema, text.program
    # the global section of an IGES file: parameter 14 is the flag of the unit, 15 its name, 3 and 5 name the program
    lines = [s[:72] for s in p.read_text(encoding="latin-1").splitlines() if len(s) > 72 and s[72] == "G"]
    v = _iges_parameters("".join(lines))
    names = {1: ("inch", 25.4), 2: ("millimetre", 1.0), 4: ("foot", 304.8), 6: ("metre", 1000.0),
             8: ("mil", 0.0254), 9: ("micrometre", 1e-3), 10: ("centimetre", 10.0)}
    flag = int(v[13]) if len(v) > 13 and v[13].strip().isdigit() else 0
    name, size = names.get(flag, ("unknown", float("nan")))
    return name, size, "IGES", " / ".join(x for x in v[2:5:2] if x)


def _iges_parameters(s: str) -> list[str]:
    out, i, sep = [], 0, ","
    while i < len(s):
        m = re.match(r"\s*(\d+)H", s[i:])
        if m:
            a = i + m.end()
            out.append(s[a:a + int(m.group(1))])
            i = a + int(m.group(1)) + 1
            if len(out) == 1 and out[0]:
                sep = out[0]
            continue
        ends = [k for k in (s.find(sep, i), s.find(";", i)) if k >= 0]
        k = min(ends, default=len(s))
        out.append(s[i:k].strip())
        if k >= len(s) or s[k] == ";":
            break
        i = k + 1
    return out


class _Tree:
    """The document of the kernel turned into parts and nodes."""

    def __init__(self, doc: Any) -> None:
        K = occ()
        self.doc = doc
        self.shapes = K.XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
        self.colours = K.XCAFDoc_DocumentTool.ColorTool_s(doc.Main())
        self.parts: dict[str, CadPart] = {}
        self.key: dict[str, str] = {}

    def read(self, stem: str) -> tuple[dict[str, CadPart], CadNode]:
        labels = occ().label_sequence()
        self.shapes.GetFreeShapes(labels)
        nodes = [n for n in (self.node(labels.Value(i), 0) for i in range(1, labels.Length() + 1)) if n is not None]
        if not nodes:
            raise CadFileError(f"{stem}: there is no shape in this file")
        root = nodes[0] if len(nodes) == 1 else CadNode(stem, children=tuple(nodes))
        return self.parts, root

    def node(self, label: Any, depth: int) -> CadNode | None:
        K, T = occ(), np.eye(4)
        S, own, name = K.XCAFDoc_ShapeTool, label, _name(label)
        if depth > 64:
            raise CadFileError("an assembly contains itself")
        if S.IsReference_s(label):
            T = _place(S.GetLocation_s(label))
            own = K.TDF_Label()
            S.GetReferredShape_s(label, own)
        colour = self.colour(label) if own is not label else None
        if S.IsAssembly_s(own):
            seq = K.label_sequence()
            S.GetComponents_s(own, seq)
            children = [self.node(seq.Value(i), depth + 1) for i in range(1, seq.Length() + 1)]
            kept = tuple(c for c in children if c is not None)
            return CadNode(name or _name(own) or "group", T, children=kept, colour=colour) if kept else None
        key = self.part(own)
        return None if key is None else CadNode(name or key, T, key, colour=colour)

    def part(self, label: Any) -> str | None:
        K = occ()
        entry = K.TCollection_AsciiString()
        K.TDF_Tool.Entry_s(label, entry)
        where = entry.ToCString()
        if where in self.key:
            return self.key[where]
        shape = K.XCAFDoc_ShapeTool.GetShape_s(label)
        if shape is None or shape.IsNull() or not _has_faces(shape):
            return None
        name = _name(label) or "part"
        key, k = name, 1
        while key in self.parts:
            k += 1
            key = f"{name}({k})"
        p = cad_part(shape, key)
        faces: dict[int, dict[str, Any]] = {}
        solids: dict[int, str] = {}
        face_no = {hash(s): i for i, s in enumerate(p.parts_of_shape["faces"])}
        solid_no = {hash(s): i for i, s in enumerate(p.parts_of_shape["solids"])}
        for sub, text, colour in self.inner(label):
            h = hash(sub)
            if h in face_no:
                faces[face_no[h]] = {**({"name": text} if text else {}), **({"colour": colour} if colour else {})}
            elif h in solid_no and text:
                solids[solid_no[h]] = text
        material, density = self.material(label)
        self.parts[key] = replace(
            p, faces=tuple(replace(f, **faces.get(f.id, {})) for f in p.faces),
            solids=tuple(replace(s, name=solids.get(s.id)) for s in p.solids),
            colour=self.colour(label), material=material, density=density)
        self.key[where] = key
        return key

    def inner(self, label: Any) -> Iterator[tuple[Any, str, Any]]:
        """Faces and solids of a part that have a name or a colour of their own."""
        K = occ()
        seq = K.label_sequence()
        if K.XCAFDoc_ShapeTool.GetSubShapes_s(label, seq):
            for i in range(1, seq.Length() + 1):
                yield K.XCAFDoc_ShapeTool.GetShape_s(seq.Value(i)), _name(seq.Value(i)), self.colour(seq.Value(i))

    def colour(self, label: Any) -> tuple[float, float, float] | None:
        K = occ()
        c, T = K.Quantity_Color(), K.XCAFDoc_ColorType
        for kind in (T.XCAFDoc_ColorSurf, T.XCAFDoc_ColorGen):
            if self.colours.GetColor_s(label, kind, c):
                r, g, b = (float(f"{x:.6g}") for x in _srgb(c))
                return (r, g, b)
        return None

    def material(self, label: Any) -> tuple[str | None, float | None]:
        """Name and density in kg/m³."""
        link = occ().XCAFDoc.MaterialRefGUID_s()
        if not label.IsAttribute(link):
            return None, None
        nodes = (a for a in _attributes(label) if isinstance(a, occ().TDataStd_TreeNode))
        node = next((a for a in nodes if a.ID().IsSame(link)), None)
        if node is None or not node.HasFather():
            return None, None
        m = next((a for a in _attributes(node.Father().Label()) if isinstance(a, occ().XCAFDoc_Material)), None)
        if m is None:
            return None, None
        name = m.GetName()
        text = name.ToCString() if name is not None else ""
        d = float(m.GetDensity())
        return text or None, d * 1000.0 if d > 0.0 else None                        # the kernel keeps g/cm³


def _attributes(label: Any) -> Iterator[Any]:
    it = occ().TDF_AttributeIterator(label)
    while it.More():
        yield it.Value()
        it.Next()


def _srgb(c: Any) -> tuple[float, float, float]:
    K = occ()
    v = c.Values(K.Quantity_TypeOfColor.Quantity_TOC_sRGB)
    return (float(v[0]), float(v[1]), float(v[2]))


def _name(label: Any) -> str:
    K = occ()
    a = next((x for x in _attributes(label) if isinstance(x, K.TDataStd_Name)), None)
    if a is None:
        return ""
    text = a.Get().ToExtString().strip()
    return "" if re.fullmatch(r"=>\[[\d:]+\]|(SOLID|COMPOUND|SHELL|FACE|SHAPE)", text) else text


def _has_faces(shape: Any) -> bool:
    K = occ()
    return bool(K.TopExp_Explorer(shape, K.TopAbs_ShapeEnum.TopAbs_FACE).More())


def _place(location: Any) -> np.ndarray:
    t = location.Transformation()
    T = np.eye(4)
    T[:3] = [[t.Value(i, j) for j in (1, 2, 3, 4)] for i in (1, 2, 3)]
    if placement_error(T) > 1e-6:
        raise CadFileError("a part is placed by a mirror or a scale; that is no rigid motion")
    U, _, V = np.linalg.svd(T[:3, :3])                                        # digits lost in the file
    T[:3, :3] = U @ V
    return T


def _left_out(text: StepText, parts: Mapping[str, CadPart]) -> tuple[LeftOut, ...]:
    out = []
    kinds = text.kinds
    known: set[str] = set()
    for what, pattern in NOT_TAKEN.items():
        names = tuple(sorted(k for k in kinds if re.fullmatch(pattern, k) and k not in LEFT_WORDS))
        if names:
            out.append(LeftOut(what, sum(kinds[n] for n in names), names, "note"))
            known |= set(names)
    strange = tuple(sorted(k for k in kinds if k not in known and not TAKEN.match(k)))
    if strange:
        out.append(LeftOut("entities that this library does not know", sum(kinds[n] for n in strange), strange,
                           "warning"))
    for what, names, got in (("faces", ("ADVANCED_FACE", "FACE_SURFACE"), sum(len(p.faces) for p in parts.values())),
                             ("solids", ("MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS", "FACETED_BREP"),
                              sum(len(p.solids) for p in parts.values()))):
        there = _reached(text, names)
        if there > got:
            out.append(LeftOut(f"{what} that did not arrive as {what}", there - got, names, "error"))
    if len(text.length_units) > 1:
        out.append(LeftOut("units of length in one file", len(text.length_units), tuple(text.length_units), "warning"))
    return tuple(out)


def _reached(text: StepText, names: tuple[str, ...]) -> int:
    """Entities of these types; one that is several types at once (a brep with voids is also a solid) counts once."""
    pattern = re.compile("|".join(rf"\b{n}\s*\(" for n in names))
    return sum(bool(pattern.search(s)) for s in text.raw.values())


def _declared(text: StepText) -> dict[str, dict[str, Any]]:
    """Volume (mm³), area (mm²) and centre (mm) that the file states about its parts."""
    out: dict[str, dict[str, Any]] = {}
    mm = text.length_unit[1] * 1000.0
    names = {"geometric validation property", "volume measure", "surface area measure", "centre point"}
    for _, v in text.of("PROPERTY_DEFINITION_REPRESENTATION"):
        prop = text[v[0]].get("PROPERTY_DEFINITION")
        if prop is None or str(prop[0]).lower() not in names or not isinstance(prop[2], int):
            continue
        of = text[prop[2]].get("PRODUCT_DEFINITION_SHAPE")
        part = text.products.get(of[2]) if of is not None and isinstance(of[2], int) else None
        if part is None:
            continue
        for i in next(iter(text[v[1]].values()))[1]:
            e = text[i]
            if "MEASURE_REPRESENTATION_ITEM" in e:
                m = e["MEASURE_REPRESENTATION_ITEM"][1]
                if isinstance(m, tuple) and m[0] in ("VOLUME_MEASURE", "AREA_MEASURE"):
                    what, power = ("volume", 3) if m[0] == "VOLUME_MEASURE" else ("area", 2)
                    out.setdefault(part, {})[what] = float(m[1][0]) * mm ** power
            elif "CARTESIAN_POINT" in e and str(e["CARTESIAN_POINT"][0]).lower().startswith("cent"):
                out.setdefault(part, {})["centre"] = tuple(float(x) * mm for x in e["CARTESIAN_POINT"][1])
    return out


def _read_brep(p: Path, unit: str) -> CadAssembly:
    K = occ()
    shape = brep_shape(p.read_bytes())
    if shape is None:
        raise CadFileError(f"{p.name}: the kernel cannot read this BREP file")
    size = {"mm": 1.0, "m": 1000.0, "cm": 10.0, "um": 1e-3, "inch": 25.4, "ft": 304.8}[unit]
    if size != 1.0:
        t = K.gp_Trsf()
        t.SetScaleFactor(size)
        shape = K.BRepBuilderAPI_Transform(shape, t, True).Shape()
    part = cad_part(shape, p.stem)
    source = CadSource(str(p), file_digest(p), "BREP", "OpenCASCADE BREP", "", f"{unit} (not stated in the file)", size,
                       cad_kernel().version)
    return CadAssembly({p.stem: part}, CadNode(p.stem, part=p.stem), source)


# ------------------------------------------------------------------------------------------------ writing
def write_cad(what: CadPart | CadAssembly, path: str | Path, unit: str = "mm", schema: str = "AP242") -> Path:
    """A part or an assembly as STEP, IGES or BREP. STEP keeps the tree, places, names of parts, uses and faces, colours
    and materials; IGES keeps faces, names and colours without the tree; BREP keeps the shapes only (assemblies: put
    together in their places). ``schema``: "AP203", "AP214" or "AP242"; ``unit``: that of the numbers in the file."""
    p = Path(path)
    kind = KINDS.get(p.suffix.lower())
    if kind is None:
        raise CadFileError(f"{p.name}: .step, .stp, .iges, .igs or .brep")
    if unit not in UNITS or schema not in SCHEMAS:
        raise CadFileError(f"unit: one of {', '.join(UNITS)}; schema: one of {', '.join(SCHEMAS)}")
    whole = what if isinstance(what, CadAssembly) else \
        CadAssembly({what.name: what}, CadNode(what.name, part=what.name))
    p.parent.mkdir(parents=True, exist_ok=True)
    K = occ()
    if kind == "BREP":
        if unit != "mm":
            raise CadFileError("a BREP file does not state its unit; it is written in mm")
        ok = K.BRepTools.Write_s(_together(whole), str(p))
    else:
        doc = _written(whole)
        if kind == "STEP":
            K.STEPCAFControl_Writer()                                       # makes the names of its parameters known
            K.Interface_Static.SetCVal_s("write.step.schema", SCHEMAS[schema])
            K.Interface_Static.SetCVal_s("write.step.unit", UNITS[unit])
            K.Interface_Static.SetIVal_s("write.stepcaf.subshapes.name", 1)
            w = K.STEPCAFControl_Writer()
            for mode in ("SetNameMode", "SetColorMode", "SetLayerMode", "SetPropsMode", "SetMaterialMode"):
                if hasattr(w, mode):
                    getattr(w, mode)(True)
            ok = w.Transfer(doc, K.STEPControl_StepModelType.STEPControl_AsIs) and \
                w.Write(str(p)) == K.IFSelect_ReturnStatus.IFSelect_RetDone
        else:
            K.IGESControl_Controller.Init_s()
            K.Interface_Static.SetCVal_s("write.iges.unit", UNITS[unit])
            K.Interface_Static.SetIVal_s("write.iges.brep.mode", 1)         # solids as solids, not as loose faces
            w = K.IGESCAFControl_Writer()
            w.SetNameMode(True)
            w.SetColorMode(True)
            ok = w.Transfer(doc) and w.Write(str(p))
    if not ok:
        raise CadFileError(f"{p.name}: the kernel could not write it")
    return p


def _together(whole: CadAssembly) -> Any:
    if len(whole.instances) == 1:
        return whole.one().shape
    K = occ()
    out, b = K.TopoDS_Compound(), K.TopoDS_Builder()
    b.MakeCompound(out)
    for i in whole.instances:
        b.Add(out, whole.parts[i.part].shape.Moved(K.TopLoc_Location(_trsf(i.place))))
    return out


def _written(whole: CadAssembly) -> Any:
    """The document of the kernel for an assembly."""
    K = occ()
    doc = _document()
    shapes = K.XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    colours = K.XCAFDoc_DocumentTool.ColorTool_s(doc.Main())
    materials = K.XCAFDoc_DocumentTool.MaterialTool_s(doc.Main())

    def call(label: Any, name: str) -> None:
        K.TDataStd_Name.Set_s(label, K.TCollection_ExtendedString(name, True))

    def paint(label: Any, colour: Any) -> None:
        if colour is not None:
            c = K.Quantity_Color(*(float(x) for x in colour), K.Quantity_TypeOfColor.Quantity_TOC_sRGB)
            colours.SetColor(label, c, K.XCAFDoc_ColorType.XCAFDoc_ColorSurf)
    label_of = {}
    for key in dict.fromkeys(i.part for i in whole.instances):
        p = whole.parts[key]
        at = shapes.AddShape(p.shape, False)
        call(at, key)
        paint(at, p.colour)
        for kind, entities in (("faces", p.faces), ("solids", p.solids)):
            for e in entities:
                colour = getattr(e, "colour", None)
                if e.name or colour:
                    sub = shapes.AddSubShape(at, p.parts_of_shape[kind][e.id])
                    if not sub.IsNull():
                        if e.name:
                            call(sub, e.name)
                        paint(sub, colour)
        if p.material:
            h = K.TCollection_HAsciiString
            materials.SetMaterial(at, h(p.material), h(""), float(p.density or 0.0) / 1000.0, h("density measure"),
                                  h("POSITIVE_RATIO_MEASURE"))
        label_of[key] = at

    def put(node: CadNode) -> Any:
        if node.part is not None:
            return label_of[node.part]
        group = shapes.NewShape()
        call(group, node.name)
        for c in node.children:
            at = shapes.AddComponent(group, put(c), K.TopLoc_Location(_trsf(c.place)))
            call(at, c.name)
            paint(at, c.colour)
        return group
    root = whole.root
    if root.part is None:
        if not np.array_equal(root.place, np.eye(4)):
            raise CadFileError("the top of an assembly cannot be moved; move the nodes below it")
        put(root)
    elif not np.array_equal(root.place, np.eye(4)):
        raise CadFileError(f"{root.name}: a single part is written where it was drawn; use CadPart.moved")
    shapes.UpdateAssemblies()
    return doc

