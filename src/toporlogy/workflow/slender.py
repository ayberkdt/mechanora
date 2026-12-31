"""A long part as a beam: its axis, the constants of its sections, and a frame that has both.

    b = beam_of(part, Elastic(E=210e3, nu=0.3), members=12)
    b.frame.fix(0).force(b.end, (0, 0, -500.0))
    b.frame.solve().displacement()[b.end]

The axis joins the centroids of the sections (:func:`toporlogy.cad.cross_sections.part_axis`). Every member is straight
between two stations and has the section of its middle, with area, second moments, torsion constant, shear areas and
shear centre from solutions on a mesh of that section (:mod:`toporlogy.fem.mesh.cross_section`), whatever its outline
is. The number of members decides how well a curved axis and a taper are followed.

``notes`` says where a beam is a poor model of the part: a length below ten times the size of the section, an axis with
a radius below ten times its height, an open thin section, whose stresses from held warping are not in those of the
frame, sections that do not add up to the volume. These are rules of thumb; how large the error is,
:mod:`toporlogy.workflow.idealize` asks."""
from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from toporlogy.cad.cross_sections import PartAxis, part_axis, struts_of
from toporlogy.cad.model import CadPart
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.mesh.cross_section import CrossSection, section_of
from toporlogy.fem.mesh.model import Elastic

__all__ = ["BeamOfPart", "beam_of", "truss_of"]


@dataclass(frozen=True, eq=False)
class BeamOfPart:
    """``frame``: points 0 (the first cap) to ``end`` (the other one); ``sections``: one for each member (the same
    object where nothing changes); ``notes``: where the model is doubtful."""

    axis: PartAxis
    frame: Frame
    sections: tuple[CrossSection, ...]
    notes: tuple[str, ...]

    @property
    def end(self) -> int:
        return len(self.frame.X) - 1


def beam_of(part: CadPart, material: Elastic, members: int = 12, caps: tuple[int | str, int | str] | None = None,
            up: Sequence[float] | None = None, rtol: float = 1e-3) -> BeamOfPart:
    """A part as a row of beams (notes of the module). ``rtol``: of the torsion constants."""
    if members < 1:
        raise ValueError("one member at least")
    line = part_axis(part, 2 * members + 1, caps, up)
    points, middle = line.points[::2], range(1, 2 * members, 2)
    found: list[CrossSection] = []
    keys: list[np.ndarray] = []
    chosen: list[int] = []
    for k in middle:
        c = line.cuts[k]
        P = np.concatenate([[q.a for q in loop.sides] for loop in c.outlines[0].loops]) - c.centres[0]
        key = np.concatenate([[c.areas[0]], P.ravel()])
        same = next((i for i, q in enumerate(keys) if len(q) == len(key) and np.abs(q - key).max() < 1e-6 * np.abs(
            key[1:]).max()), None)
        if same is None:
            found.append(section_of(c.outlines[0], rtol))
            keys.append(key)
            same = len(found) - 1
        chosen.append(same)
    # a section stands where its cut was made: its coordinates start at the axis of the member
    sections = []
    for i, k in enumerate(middle):
        s, c = found[chosen[i]], line.cuts[k]
        sections.append((s, c.axes[1]))
    frame = Frame(points, np.stack([np.arange(members), np.arange(1, members + 1)], axis=1), [s.section for s in found],
                  material, section_of=chosen, up=np.array([y for _, y in sections]))
    return BeamOfPart(line, frame, tuple(s for s, _ in sections), _doubts(line, found))


def _doubts(line: PartAxis, sections: Sequence[CrossSection]) -> tuple[str, ...]:
    out = []
    share = sum(line.cuts[k].areas[0] * (line.way[k + 1] - line.way[k - 1]) for k in range(1, len(line.way), 2)
                ) / line.part.volume
    if abs(share - 1.0) > 0.02:
        out.append(f"the sections along the axis make up {share:.1%} of the volume: steps between the stations, or an "
                   "arm that is not in the beam")
    if line.slenderness < 10.0:
        out.append(f"the part is {line.slenderness:.3g} times as long as its section is large; below ten the ends "
                   "count, where a beam does not know the stresses")
    turn = np.arccos(np.clip(np.einsum("ni,ni->n", line.tangents[:-1], line.tangents[1:]), -1.0, 1.0))
    bend = float(np.max(turn / np.diff(line.way)))
    size = line.length / line.slenderness
    if bend * size > 0.1:
        out.append(f"the axis has a radius of {1.0 / bend:.4g}, {1.0 / (bend * size):.3g} times the size of the "
                   "section; the stresses are not those of a straight beam")
    for s in sections:
        thin = s.section.J / s.polar
        reach = math.sqrt(2.6 * s.Cw * (1.0 / s.section.J + 1.0 / s.section.Js)) if s.section.Js else 0.0  # nu = 0.3
        if thin < 0.1 and reach > 0.1 * line.length:
            out.append(f"the section is open and thin (torsion constant {thin:.2g} of the polar moment): over about "
                       f"{reach:.3g} from where its warping is held a torque also makes normal stress, which "
                       "FrameSolution.warping knows and stress does not")
            break
    return tuple(out)


def truss_of(part: CadPart, material: Elastic, bars: bool = False) -> Frame:
    """A truss or a lattice of round rods and tubes as a frame with stiff joints, or with ``bars`` that only pull and
    push. The points are those of :func:`toporlogy.cad.cross_sections.struts_of`."""
    s = struts_of(part)
    sizes = sorted({(round(float(r), 9), round(float(h), 9)) for r, h in zip(s.radius, s.hole, strict=True)})
    sections = [Section.tube(2.0 * r, None if h == 0.0 else r - h) for r, h in sizes]
    which = [sizes.index((round(float(r), 9), round(float(h), 9))) for r, h in zip(s.radius, s.hole, strict=True)]
    return Frame(s.nodes, s.members, sections, material, section_of=which, bars=range(len(s.members)) if bars else ())
