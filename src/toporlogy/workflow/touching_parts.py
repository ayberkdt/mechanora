"""Parts of a drawing that touch, and bolts that are tightened: one elastic model of an assembly.

    found = contact_candidates(assembly, within=0.6)                             # what the drawing shows
    bolts = {f"bolt {i + 1}": p for i, p in enumerate(pin_candidates(assembly, found))}
    t = touching_parts(assembly, {"base": AL, "angle": STEEL, "bolt": STEEL}, {"base": 6.0, "angle": 6.0, "bolt": 3.0},
                       touch={"seam": found[3], "head": found[0]}, bolts=bolts, friction={"seam": 0.3, "head": 0.15})
    t.model.fix(t.face("joint/base", "foot"))
    t.tighten("bolt 1", 25e3)                                                    # N, in the load case "tighten"
    t.model.force(t.face("joint/angle", "edge"), (0, 0, 9e3), case="pull")
    s = t.model.solve().combined({"pulled": {"tighten": 1, "pull": 1}})               # one after the other
    s.bolt("bolt 1", "pulled")["tension"], s.touch["pulled"]["seam"].closed

**Nothing touches that was not named.** ``touch`` and ``glued`` take candidates of
:func:`~toporlogy.cad.contacts.contact_candidates`. Candidates that were found and not named are in ``left`` and in
``notes``: there the parts go through each other without resistance.

**A bolt** is a candidate of :func:`~toporlogy.cad.contacts.pin_candidates` with seats at both ends. Its solid is cut
across the shank in the middle between the seats, both halves are meshed with one common face, and that face is opened
(:func:`~toporlogy.fem.mesh.model.cut_open`), so that it can be tightened. Threads are not in it: head, shank and nut
are what the drawing has.

A part that stands in several places is meshed once. The finer of two faces follows the other one (slave). Small
rotations; faces keep the partners that they have in the drawing."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np

from toporlogy.cad.assembly import CadAssembly
from toporlogy.cad.contacts import ContactCandidate, PinCandidate
from toporlogy.cad.kernel import occ
from toporlogy.cad.model import CadPart, cad_part
from toporlogy.cad.pieces import cut_into_pieces
from toporlogy.fem.mesh.mesh import Mesh
from toporlogy.fem.mesh.model import Elastic, ElasticModel, cut_open
from toporlogy.workflow.meshing import PartMesh, SizeRule, mesh_part

__all__ = ["TouchingParts", "touching_parts"]


@dataclass(frozen=True, eq=False)
class TouchingParts:
    """``model`` on the ``mesh`` of all parts, whose facet sets are called "path.face 3" and "path.name"; ``contacts``
    and ``glued``: candidates by name; ``bolts``; ``left``: candidates that nobody named; ``meshes`` of the parts."""

    assembly: CadAssembly
    meshes: dict[str, PartMesh]
    mesh: Mesh
    model: ElasticModel
    contacts: dict[str, ContactCandidate]
    glued: dict[str, ContactCandidate]
    bolts: dict[str, PinCandidate]
    left: tuple[ContactCandidate, ...]

    def face(self, path: str, face: int | str) -> str:
        """The name of a face of an instance in the mesh and the model."""
        part = self.assembly.parts[self.assembly.instance(path).part]
        return f"{path}.face {part.face(face).id}"

    def tighten(self, bolt: str, force: float, case: str = "tighten") -> TouchingParts:
        """The tension of a bolt in a load case; in all others it keeps its length."""
        if bolt not in self.bolts:
            raise ValueError(f"no bolt {bolt!r}; there are {', '.join(self.bolts) or 'none'}")
        self.model.pretension(bolt, force=force, case=case)
        return self

    @property
    def notes(self) -> tuple[str, ...]:
        """What the drawing shows and this model leaves out."""
        loose = [b for b in self.bolts if not self.model._is_bolt(b)]
        return tuple([f"not decided, the parts do not feel each other here: {c}" for c in self.left]
                     + [f"{b} is not tightened and is no bolt but two halves" for b in loose])


def _halves(part: CadPart, pin: PinCandidate) -> tuple[CadPart, dict[int, tuple[int, ...]], int]:
    """The bolt as two solids with one common face, where its faces have gone, and the common face."""
    if len(pin.head) < 2:
        raise ValueError(f"{pin.pin}: a bolt needs a seat at both ends to be tightened, it has {len(pin.head)}")
    shank = next(f for f in part.faces if f.kind == "cylinder" and f.inside is True and
                 abs((f.form.radius or 0.0) - pin.radius) < 1e-9 * max(1.0, pin.radius))
    a, o = np.asarray(shank.form.axis), np.asarray(shank.form.origin)
    along = [float((np.asarray(part.faces[i].centre) - o) @ a) for i in pin.head]
    cut = cut_into_pieces(part, [(o + 0.5 * (min(along) + max(along)) * a, a)])
    if len(cut.pieces) != 2 or len(cut.cuts) != 1:
        raise ValueError(f"{pin.pin}: the cut across the shank gave {len(cut.pieces)} pieces")
    K = occ()
    both, b = K.TopoDS_Compound(), K.TopoDS_Builder()
    b.MakeCompound(both)
    for p in cut.pieces:
        b.Add(both, p.shape)
    out = cad_part(both, part.name)
    number = {hash(s): i for i, s in enumerate(out.parts_of_shape["faces"])}
    own = [[number[hash(s)] for s in p.parts_of_shape["faces"]] for p in cut.pieces]
    i, k, _, _ = cut.cuts[0]
    return out, {f: tuple(own[p][q] for p, q in at) for f, at in enumerate(cut.images)}, own[i][k]


def _placed(pm: PartMesh, path: str, place: np.ndarray, images: Mapping[int, tuple[int, ...]] | None,
            opened: tuple[int, str] | None, part: CadPart) -> Mesh:
    """The mesh of a part at one of its places, its faces named after the instance and numbered as in the part."""
    m = pm.mesh
    of = images or {f.id: (f.id,) for f in part.faces}
    sets = {f"{path}.face {k}": np.concatenate([m.facet_sets[f"face {i}"] for i in to]) for k, to in of.items()}
    names: dict[str, list[np.ndarray]] = {}
    for f in part.faces:
        if f.name is not None:
            names.setdefault(f"{path}.{f.name}", []).append(sets[f"{path}.face {f.id}"])
    X = m.points @ place[:3, :3].T + place[:3, 3]
    q = Mesh(X, m.cells, m.element, np.zeros(m.n_cells, np.int64), sets | {k: np.concatenate(v) for k, v in
                                                                           names.items()}, {}, {path: 0})
    return q if opened is None else cut_open(q, m.facet_sets[f"face {opened[0]}"], opened[1])


def _together(meshes: Sequence[Mesh]) -> Mesh:
    """Meshes side by side in one, nothing joined; their sets and regions have different names."""
    if len({m.element for m in meshes}) != 1:
        raise ValueError("the parts have cells of several kinds")
    n = np.cumsum([0, *(m.n_nodes for m in meshes)])
    c = np.cumsum([0, *(m.n_cells for m in meshes)])
    return Mesh(np.vstack([m.points for m in meshes]), np.vstack([m.cells + n[i] for i, m in enumerate(meshes)]),
                meshes[0].element, np.concatenate([np.full(m.n_cells, i) for i, m in enumerate(meshes)]),
                {k: v + [c[i], 0] for i, m in enumerate(meshes) for k, v in m.facet_sets.items()},
                {k: v + n[i] for i, m in enumerate(meshes) for k, v in m.node_sets.items()},
                {k: i for i, m in enumerate(meshes) for k in m.regions})


def touching_parts(assembly: CadAssembly, materials: Elastic | Mapping[str, Elastic],
                   sizes: float | Mapping[str, float], touch: Mapping[str, ContactCandidate],
                   bolts: Mapping[str, PinCandidate] | None = None, friction: float | Mapping[str, float] = 0.0,
                   glued: Mapping[str, ContactCandidate] | None = None, found: Sequence[ContactCandidate] = (),
                   element: str = "T10", plans: Mapping[str, Sequence[SizeRule]] | None = None) -> TouchingParts:
    """The model of an assembly (notes of the module). ``materials`` and ``sizes`` for every part by its name;
    ``friction`` for all contacts or by their names; ``found``: all candidates of the drawing, to tell what was left;
    ``plans``: smaller cells at faces of a part, by its name (:func:`~toporlogy.workflow.meshing.mesh_part`), but not of
    a bolt, whose faces are cut."""
    bolts, glued = dict(bolts or {}), dict(glued or {})
    if set(touch) & set(glued) or set(bolts) & (set(touch) | set(glued)):
        raise ValueError("a name is given twice")
    mu = {k: friction if isinstance(friction, (int, float)) else friction.get(k) for k in touch}
    lost = [k for k, v in mu.items() if v is None]
    if lost:
        raise ValueError(f"no friction for {', '.join(lost)}")
    plans = dict(plans or {})
    if set(plans) - set(assembly.parts):
        raise ValueError(f"a plan for {', '.join(sorted(set(plans) - set(assembly.parts)))}, which is no part")
    cut_of: dict[str, tuple[str, PinCandidate]] = {}
    for name, p in bolts.items():
        if p.pin in cut_of:
            raise ValueError(f"{name}: {p.pin} is a bolt already")
        cut_of[p.pin] = name, p
    meshes: dict[str, PartMesh] = {}
    halves: dict[str, tuple[CadPart, dict[int, tuple[int, ...]], int]] = {}
    placed: list[Mesh] = []
    mats: dict[str, Elastic] = {}
    for i in assembly.instances:
        n, part = i.part, assembly.parts[i.part]
        size = sizes if isinstance(sizes, (int, float)) else sizes.get(n)
        mat = materials if isinstance(materials, Elastic) else materials.get(n)
        if size is None or mat is None:
            raise ValueError(f"no {'size' if size is None else 'material'} for the part {n!r}")
        mats[i.path] = mat
        bolt = cut_of.get(i.path)
        key = f"{n} (cut)" if bolt else n
        if bolt and plans.get(n):
            raise ValueError(f"{n!r} is cut as a bolt: a plan for its faces does not fit it")
        if bolt and n not in halves:
            halves[n] = _halves(part, bolt[1])
        if key not in meshes:
            meshes[key] = mesh_part(halves[n][0] if bolt else part, float(size), element, plans.get(n, ()))
        placed.append(_placed(meshes[key], i.path, i.place, halves[n][1] if bolt else None,
                              (halves[n][2], bolt[0]) if bolt else None, part))
    unknown = set(cut_of) - set(mats)
    if unknown:
        raise ValueError(f"no part at {', '.join(sorted(unknown))}")
    mesh = _together(placed)
    model = ElasticModel(mesh, mats)

    def sides(c: ContactCandidate) -> tuple[str, str]:
        """The finer face first."""
        a, b = (f"{p}.face {f}" for p, f in zip(c.parts, c.faces, strict=True))
        area = [model.problem.facet_geometry(mesh.facet_sets[k])[0].dS.sum(axis=1).mean() for k in (a, b)]
        return (a, b) if area[0] <= area[1] else (b, a)
    for name, c in touch.items():
        one, other = sides(c)
        far = 2.5 * c.gap if c.gap > 0.0 else None
        size = float(np.sqrt(model.problem.facet_geometry(mesh.facet_sets[one])[0].dS.sum(axis=1).max()))
        model.contact(one, other, friction=float(mu[name] or 0.0), name=name,
                      within=far if far is not None and far > size else None)
    for name, c in glued.items():
        one, other = sides(c)
        model.tie(one, other, label=name)
    done = {frozenset(zip(c.parts, c.faces, strict=True)) for c in (*touch.values(), *glued.values())}
    left = tuple(c for c in found if frozenset(zip(c.parts, c.faces, strict=True)) not in done)
    return TouchingParts(assembly, meshes, mesh, model, dict(touch), glued, bolts, left)
