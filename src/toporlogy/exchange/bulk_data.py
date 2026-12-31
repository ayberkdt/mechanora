"""The cards of a file with bulk data, and what is known about them (:mod:`toporlogy.exchange.nastran`).

A card has a name and fields. There are three ways to write one: fields of 8 characters, eight to a line; fields of 16,
four to a line, with a star behind the name; fields between commas. Lines that begin with an empty field, a plus or a
star go on with the card before. Numbers may leave out the E of their exponent.
"""
from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.fem.mesh.cells import cell_kind

__all__ = ["ELASTIC_CARDS", "KNOWN_ONLY", "NASTRAN_CELLS", "OUTPUT_REQUESTS", "PARAMETERS", "RIGID_IN_SHEAR",
           "SHELL_CARDS",
           "SILENT_CARDS", "SOLUTIONS", "BulkDataError", "Card", "bulk_cards", "component_digits", "nastran_order",
           "numbers_of_rectangles", "real_number", "real_text", "section_rectangles"]


class BulkDataError(ValueError):
    """A file that cannot be read as it is, with the line."""


# ------------------------------------------------------------------------------------------------ the cards of a file
@dataclass(frozen=True)
class Card:
    """``fields``: the texts behind the name, eight for each line of 8 characters each, without the marks of
    continuation."""

    name: str
    fields: tuple[str, ...]
    line: int

    def text(self, i: int) -> str:
        """Field i of the card as the manuals count them: 1 is the name, 2 the first behind it."""
        k = i - 2 - 2 * ((i - 1) // 10) if i > 10 else i - 2
        return self.fields[k] if 0 <= k < len(self.fields) else ""

    def get(self, k: int, default: Any = None, kind: Callable[[str], Any] = float) -> Any:
        """Entry k, counted from 0 behind the name; ``default`` where it is empty, an error where there is none."""
        t = self.fields[k] if k < len(self.fields) else ""
        if not t:
            if default is None:
                raise BulkDataError(f"line {self.line}: {self.name} needs its entry {k + 1}")
            return default
        try:
            return real_number(t) if kind is float else kind(t)
        except ValueError:
            raise BulkDataError(f"line {self.line}: {self.name}, entry {k + 1}: {t!r} is no "
                                f"{'number' if kind is float else 'whole number'}") from None

    def whole(self, k: int, default: int | None = None) -> int:
        return int(self.get(k, default, int))

    def reals(self, first: int, n: int, default: float = 0.0) -> np.ndarray:
        return np.array([self.get(first + i, default) for i in range(n)])


def real_number(text: str) -> float:
    """A number of Nastran: 1.5, 1.5E3, 1.5D3, 1.5+3."""
    t = text.strip().upper().replace("D", "E")
    if "E" not in t:
        t = re.sub(r"(?<=[0-9.])([+-])(?=\d+$)", r"E\1", t)
    if not re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)(E[+-]?\d+)?", t):
        raise ValueError(f"not a number: {text!r}")
    return float(t)


def bulk_cards(lines: Sequence[tuple[int, str]]) -> Iterator[Card]:
    """The cards of numbered lines. A continuation is a line whose first field is empty or begins with + or *; if both
    ends of it have marks, they have to be the same."""
    name, start, mark = "", 0, ""
    got: list[str] = []
    for number, raw in lines:
        text = raw.split("$")[0].rstrip()
        if not text.strip():
            continue
        if "," in text:
            parts = [p.strip() for p in text.split(",")]
            first, rest = parts[0], parts[1:]
            size = 4 if "*" in first else 8
            end, more, rest = (rest[size] if len(rest) > size else ""), rest[size + 1:], rest[:size]
            if any(more) or re.match(r"[-.\d]", end):
                raise BulkDataError(f"line {number}: more than {size} entries between commas; the rest belongs on a "
                                    "line that begins with a comma")
        else:
            text = text.expandtabs(8)
            first, wide = text[:8].strip(), "*" in text[:8]
            size = 4 if wide else 8
            step = 16 if wide else 8
            rest = [text[8 + step * i:8 + step * (i + 1)].strip() for i in range(size)]
            end = text[72:80].strip()
        rest += [""] * (size - len(rest))
        if not first or first[0] in "+*":
            if not name:
                raise BulkDataError(f"line {number}: a continuation without a card")
            own = first.strip("+* ")
            if own and mark and own != mark:
                raise BulkDataError(f"line {number}: the continuation {own!r} does not belong to the line before it, "
                                    f"which ends with {mark!r}")
            got += rest
        else:
            if name:
                yield Card(name, _short(got), start)
            name, got, start = first.rstrip("*").strip().upper(), list(rest), number
            if not re.fullmatch(r"[A-Z][A-Z0-9]*", name):
                raise BulkDataError(f"line {number}: {first!r} is no name of a card")
        mark = end.strip("+* ")
    if name:
        yield Card(name, _short(got), start)


def _short(fields: list[str]) -> tuple[str, ...]:
    while fields and not fields[-1]:
        fields.pop()
    return tuple(fields)


def real_text(v: float, width: int) -> str:
    """The number in at most ``width`` characters with as many digits as fit, with a point, as Nastran wants it."""
    v = float(v)
    if v == 0.0:
        return "0."
    best, off = "", math.inf
    for n in range(16, -1, -1):
        a = f"{v:.{n}E}"
        m, e = a.split("E")
        m = m.rstrip("0") if "." in m else m + "."
        texts = [f"{m}{int(e):+d}" if int(e) else m]
        b = f"{v:.{n}f}"
        b = b.rstrip("0") if "." in b else b + "."
        texts += [b, b.replace("0.", ".", 1) if b.lstrip("-").startswith("0.") else b]
        for t in texts:
            if len(t) <= width and t not in (".", "-."):
                d = abs(real_number(t) - v)
                if d < off or d == off and len(t) < len(best):
                    best, off = t, d
        if off == 0.0:
            break
    if not best or off > abs(v) * 1e-2:
        raise ValueError(f"{v!r} does not fit into {width} characters")
    return best


# ------------------------------------------------------------------------------------------------ what is known
NASTRAN_CELLS: dict[str, dict[int, str]] = {
    "CTETRA": {4: "T4", 10: "T10"}, "CPENTA": {6: "W6", 15: "W15"}, "CHEXA": {8: "H8", 20: "H20"},
    "CPYRAM": {5: "P5", 13: "P13"}, "CQUAD4": {4: "Q4"}, "CQUADR": {4: "Q4"}, "CTRIA3": {3: "T3"}, "CTRIAR": {3: "T3"},
    "CQUAD8": {8: "Q8"}, "CTRIA6": {6: "T6"}}
"""{card: {number of nodes: kind of cell}}."""
_MIDDLES = {"T10": ((0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)),
            "W15": ((0, 1), (1, 2), (0, 2), (0, 3), (1, 4), (2, 5), (3, 4), (4, 5), (3, 5)),
            "H20": ((0, 1), (1, 2), (2, 3), (0, 3), (0, 4), (1, 5), (2, 6), (3, 7), (4, 5), (5, 6), (6, 7), (4, 7)),
            "P13": ((0, 1), (1, 2), (2, 3), (0, 3), (0, 4), (1, 4), (2, 4), (3, 4))}
"""Edges of the middle nodes in the order of Nastran."""


def nastran_order(kind: str) -> np.ndarray:
    """Place, in a card of Nastran, of every node of a cell of this library."""
    e = cell_kind(kind)
    n = e.n_vertices
    if kind not in _MIDDLES:
        return np.arange(e.n_nodes)
    out = list(range(n))
    for x in e.nodes[n:]:
        both = [j for j, (a, b) in enumerate(_MIDDLES[kind]) if np.allclose(x, 0.5 * (e.nodes[a] + e.nodes[b]))]
        out.append(n + both[0])
    return np.array(out)


ELASTIC_CARDS = ("MAT1", "MAT8", "MAT9")
SHELL_CARDS = ("CQUAD4", "CQUADR", "CTRIA3", "CTRIAR", "CQUAD8", "CTRIA6")
KNOWN_ONLY = {
    "ACMODL": "sound", "AERO": "air loads", "AEROS": "air loads", "BCBDPRP": "contact", "BCONECT": "contact",
    "BCONPRG": "contact", "BCONPRP": "contact", "BCPARA": "contact", "BCRPARA": "contact", "BCSURF": "contact",
    "BCTABL1": "contact", "BCTABLE": "contact", "BCTPARM": "contact", "BCTSET": "contact", "BSURF": "contact",
    "BSURFS": "contact", "BCBODY": "contact", "CDAMP1": "damping", "CDAMP2": "damping", "CDAMP3": "damping",
    "CDAMP4": "damping", "CVISC": "damping", "CBUSH1D": "damping", "CELAS3": "scalar points", "CELAS4": "scalar points",
    "SPOINT": "scalar points", "EPOINT": "scalar points", "CMASS1": "mass between two components",
    "CMASS2": "mass between two components", "CMASS3": "scalar points", "CMASS4": "scalar points",
    "PMASS": "mass between two components", "CONM1": "a full matrix of mass",
    "CSHEAR": "a panel that carries shear alone",
    "PSHEAR": "a panel that carries shear alone", "CFAST": "a fastener", "PFAST": "a fastener", "CWELD": "a weld",
    "PWELD": "a weld", "CBEND": "a bent beam", "PBEND": "a bent beam", "CGAP": "a gap", "PGAP": "a gap",
    "CTRIAX": "a body of revolution", "CTRIAX6": "a body of revolution", "CQUADX": "a body of revolution",
    "CQUADX4": "a body of revolution", "CQUADX8": "a body of revolution", "CTRAX3": "a body of revolution",
    "CTRAX6": "a body of revolution", "CHBDYE": "heat", "CHBDYG": "heat", "CHBDYP": "heat", "CONV": "heat",
    "PCONV": "heat", "RADBC": "heat", "RADM": "heat", "QBDY3": "heat", "QVOL": "heat", "TEMPBC": "heat", "MAT4": "heat",
    "MAT5": "heat", "PHBDY": "heat", "MAT2": "a wall with coupled stretching and bending",
    "MAT3": "a body of revolution",
    "MAT10": "sound", "MATS1": "yielding or a curve of stress", "MATT1": "values that change with the temperature",
    "MATT8": "values that change with the temperature", "MATT9": "values that change with the temperature",
    "MATHP": "large strain", "MATHE": "large strain", "MATEP": "yielding or a curve of stress", "MATORT":
    "an orthotropic material of the nonlinear solution", "MATF": "failure", "TABLED1": "tables", "TABLED2": "tables",
    "TABLED3": "tables", "TABLED4": "tables", "TABLEM1": "tables", "TABLEM2": "tables", "TABLEM3": "tables",
    "TABLEM4": "tables", "TABLES1": "tables", "TABLEST": "tables", "TABDMP1": "damping", "TABRND1": "random loads",
    "TABRNDG": "random loads", "RANDPS": "random loads", "RANDT1": "random loads", "PDAMP": "damping", "PDAMPT":
    "damping", "PVISC": "damping", "PELAST": "tables", "PBUSHT": "tables", "PBUSH1D": "damping", "DAREA":
    "loads over time or frequency", "DELAY": "loads over time or frequency", "DLOAD": "loads over time or frequency",
    "DPHASE": "loads over time or frequency", "RLOAD1": "loads over time or frequency", "RLOAD2":
    "loads over time or frequency", "TLOAD1": "loads over time or frequency", "TLOAD2": "loads over time or frequency",
    "LSEQ": "loads over time or frequency", "TF": "loads over time or frequency", "TIC": "loads over time or frequency",
    "FREQ": "loads over time or frequency", "FREQ1": "loads over time or frequency", "FREQ2":
    "loads over time or frequency", "FREQ3": "loads over time or frequency", "FREQ4": "loads over time or frequency",
    "FREQ5": "loads over time or frequency", "TSTEP": "loads over time or frequency", "TSTEPNL":
    "the nonlinear solution", "NLPARM": "the nonlinear solution", "NLSTEP": "the nonlinear solution", "NLCNTL":
    "the nonlinear solution", "NLCNTLG": "the nonlinear solution", "NLPCI": "the nonlinear solution", "NOLIN1":
    "the nonlinear solution", "NOLIN2": "the nonlinear solution", "NOLIN3": "the nonlinear solution", "NOLIN4":
    "the nonlinear solution", "NLRGAP": "the nonlinear solution", "EIGC": "complex eigenvalues", "DESVAR": "design",
    "DVPREL1": "design", "DVPREL2": "design", "DVMREL1": "design", "DRESP1": "design", "DRESP2": "design", "DCONSTR":
    "design", "DOPTPRM": "design", "DEQATN": "design", "TOPVAR": "design", "SLOAD": "scalar points", "PLOAD":
    "a pressure between nodes, without an element", "PLOADX1": "a body of revolution", "ACCEL": "uneven accelerations",
    "ACCEL1": "uneven accelerations", "DEFORM": "loads by a change of length", "BOLT": "pretension", "BOLTFOR":
    "pretension", "BOLTLD": "pretension", "RBE1": "a rigid element of several leaders", "RROD": "a rigid rod",
    "RSPLINE":
    "a spline between nodes", "RTRPLT": "a rigid triangle", "RSSCON": "a joint of a shell to a solid", "SUPORT":
    "a structure without supports", "SUPORT1": "a structure without supports", "ASET": "condensation", "ASET1":
    "condensation", "BSET": "condensation", "BSET1": "condensation", "CSET": "condensation", "CSET1": "condensation",
    "OMIT": "condensation", "OMIT1": "condensation", "QSET": "condensation", "QSET1": "condensation", "SESET":
    "superelements", "SECSET1": "superelements", "SEBSET1": "superelements", "SEQSET1": "superelements", "DMIG":
    "matrices", "DMI": "matrices", "DMIAX": "matrices", "GENEL": "a stiffness given as a matrix", "PLSOLID":
    "large strain", "PLPLANE": "large strain", "PSHLN1": "the nonlinear solution", "PSLDN1": "the nonlinear solution",
    "PCOMPS": "a solid of plies", "PCOMPLS": "a solid of plies", "CTETRAC": "a cohesive layer", "CHEXCZ":
    "a cohesive layer", "TEMPP1": "temperatures of elements", "TEMPRB": "temperatures of elements", "TEMPN1":
    "temperatures of elements", "BGSET": "glued faces", "BGPARM": "glued faces", "BGADD": "glued faces", "ABSNMVS":
    "superelements"}
"""Cards that are known by name only, and what they are about."""
SILENT_CARDS = {"PLOTEL": "drawing lines", "CBARAO": "places along bars for the output",
           "MDLPRM": "a parameter of the program", "USET": "a set for the output", "USET1":
           "a set for the output", "SET1": "a set for the output", "SET3": "a set for the output", "ASETI": "output",
           "ECHOON": "output", "ECHOOFF": "output", "ENDDATA": "", "ABSTRCT": "a title", "PLOTEL3": "drawing lines",
           "PLOTEL4": "drawing lines"}
PARAMETERS = {"POST", "PRTMAXIM", "GRDPNT", "AUTOSPC", "MAXRATIO", "BAILOUT", "K6ROT", "COUPMASS", "SNORM", "PRGPST",
               "OGEOM", "NOCOMPS", "TINY", "USETPRT", "PRTPCOMP", "OUGCORD", "OEE", "OES", "OEF", "OPG", "OQG", "OUG",
               "NEWSEQ", "SRCOMPS", "RESVEC", "POSTEXT", "PATVER", "OPTEXIT", "CURV", "BUILDUP", "OUTOPT", "DBALL",
               "EXTOUT", "ERROR", "SKINOUT", "NASPRT", "OMID", "OELMSET", "OGRDSET", "LANGLE", "HFREQ", "LFREQ",
               "LMODES", "G", "W3", "W4", "SPCGEN", "PRINT", "XYUNIT", "GPECT", "OUGSPLIT", "DBCCONV", "ENFMETH",
               "MESHG", "CHECKOUT", "DDRMM", "TESTNEG", "AUTOMSET", "SECOMB", "SOLADJC", "ACSYM", "ALPHA1", "ALPHA2",
               "SEP1XOVR", "BEAMBEA", "ESLFSAV", "XYUNITS", "SHLDAMP", "EIGRFO", "F56", "OLDSEQ", "UNITSYS",
               "RSPECTRA", "OIBULK", "OMACHPR"}
SOLUTIONS = {"SESTATIC": 101, "SESTATICS": 101, "SEMODES": 103, "SEBUCKL": 105, "SEDFREQ": 108, "SEDTRAN": 109,
              "SEMFREQ": 111, "SEMTRAN": 112, "NLSTATIC": 106}
OUTPUT_REQUESTS = {"DISPLACEMENT", "DISP", "DISPLACEMENTS", "VECTOR", "PRESSURE", "STRESS", "ELSTRESS", "STRAIN",
                   "FORCE",
           "ELFORCE", "SPCFORCES", "SPCFORCE", "SPCF", "OLOAD", "GPFORCE", "ESE", "EKE", "EDE", "GPKE", "GPSTRESS",
           "MPCFORCES", "MPCFORCE", "ECHO", "SET", "OUTPUT", "OUTPUT2", "GPSTRAIN", "TITLE", "LINE", "MAXLINES",
           "VELOCITY", "ACCELERATION", "SVECTOR", "XYPLOT", "XYPRINT", "XYPUNCH", "YTITLE", "XTITLE", "PLOTID",
           "SURFACE", "VOLUME", "MEFFMASS", "ELSUM", "CMETHOD", "ELSDCON", "GPSDCON", "STRFIELD", "DATAREC", "RIGID",
           "BCRESULTS", "GVECTOR", "AUTOSPC", "SDISPLACEMENT", "PAGE", "SKIP", "GROUNDCHECK", "WEIGHTCHECK",
           "MODALKE", "MODALSE", "MODCON", "PARTN", "RESVEC", "TCURVE", "XGRID", "YGRID", "CSCALE", "XAXIS", "YAXIS",
           "SCALE", "FIND", "PLOT", "PTITLE", "ELFOR", "SEFINAL", "GPRSORT", "BOUTPUT", "SHELLTHICKNESS", "THICKNESS",
           "FLUX", "THERMAL", "ENTHALPY", "HDOT", "HOUTPUT", "MAXMIN", "DSAPRT", "LABEL", "SUBTITLE", "XMIN", "XMAX",
           "YMIN", "YMAX", "ELSTRN", "OTEMP", "PLSTRN", "THSTRN", "NOUTPUT", "NLSTRESS", "XLOG", "YLOG", "PLOTTER",
           "CAMERA", "AXES", "VIEW"}


def section_rectangles(kind: str, d: Sequence[float]) -> list[tuple[float, float, float, float]]:
    """The rectangles (y0, y1, z0, z1) of a section of PBARL that is made of them; empty if it is none."""
    if kind == "I":                                                  # height, widths below and above, web, flanges
        h, a, b, w, s, t = d[:6]
        return [(-h / 2, -h / 2 + s, -a / 2, a / 2), (h / 2 - t, h / 2, -b / 2, b / 2),
                (-h / 2 + s, h / 2 - t, -w / 2, w / 2)]
    if kind == "I1":                                              # both flanges beside the web, web, height inside, all
        f, w, i, h = d[:4]
        s = (h - i) / 2
        return [(-h / 2, -h / 2 + s, -f / 2 - w / 2, f / 2 + w / 2), (h / 2 - s, h / 2, -f / 2 - w / 2, f / 2 + w / 2),
                (-i / 2, i / 2, -w / 2, w / 2)]
    if kind == "T":                                                  # width, height, flange, web
        b, h, t, w = d[:4]
        return [(h - t, h, -b / 2, b / 2), (0.0, h - t, -w / 2, w / 2)]
    if kind == "CHAN":                                               # flange, height, web, flanges' thickness
        b, h, w, t = d[:4]
        return [(-h / 2, h / 2, 0.0, w), (-h / 2, -h / 2 + t, w, b), (h / 2 - t, h / 2, w, b)]
    if kind == "Z":                                                  # flange beside the web, web, height inside, all
        f, w, i, h = d[:4]
        s = (h - i) / 2
        return [(-h / 2, h / 2, -w / 2, w / 2), (-h / 2, -h / 2 + s, -w / 2 - f, -w / 2), (h / 2 - s, h / 2, w / 2,
                                                                                           w / 2 + f)]
    if kind == "L":                                                  # width, height, thickness below, of the web
        b, h, t, w = d[:4]
        return [(0.0, t, 0.0, b), (t, h, 0.0, w)]
    return []


def numbers_of_rectangles(q: list[tuple[float, float, float, float]]) -> dict[str, float]:
    a = np.array(q)
    dy, dz = a[:, 1] - a[:, 0], a[:, 3] - a[:, 2]
    A, y, z = dy * dz, a[:, :2].mean(axis=1), a[:, 2:].mean(axis=1)
    if min(dy.min(), dz.min()) <= 0.0:
        raise ValueError("dimensions that do not fit together")
    cy, cz = float(A @ y / A.sum()), float(A @ z / A.sum())
    return {"A": float(A.sum()), "Iz": float(A @ (dy ** 2 / 12 + (y - cy) ** 2)),
            "Iy": float(A @ (dz ** 2 / 12 + (z - cz) ** 2)), "Iyz": float(A @ ((y - cy) * (z - cz))),
            "J": float((np.maximum(dy, dz) * np.minimum(dy, dz) ** 3).sum() / 3.0)}


def component_digits(text: str, c: Card) -> tuple[int, ...]:
    if not re.fullmatch(r"[1-6]*|0", text):
        raise BulkDataError(f"line {c.line}: {c.name}: components are digits from 1 to 6, got {text!r}")
    return tuple(sorted({int(v) - 1 for v in text if v != "0"}))


RIGID_IN_SHEAR = 1e8
"""Shear area over the area of a bar whose card has none: Nastran leaves its shear strain out."""
