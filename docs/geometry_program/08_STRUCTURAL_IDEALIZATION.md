# Beams, shells and solids from one part

Records: [GP_G6_sections](../foundations/prereg/GP_G6_sections.md), [GP_G6b_middle_surfaces](../foundations/prereg/GP_G6b_middle_surfaces.md), [GP_G6c_joined](../foundations/prereg/GP_G6c_joined.md), [GP_G6d_idealization](../foundations/prereg/GP_G6d_idealization.md). Code: `cad.cross_sections`, `cad.middle`, `cad.pieces`, `fem.mesh.cross_section`, `fem.joined`, `workflow.slender`, `workflow.thin`, `workflow.mixed`, `workflow.idealize`.

## A beam

```python
from toporlogy.workflow.slender import beam_of

b = beam_of(part, steel, members=12)       # axis from sections, properties of each section by finite elements
b.frame.fix(0).force(b.end, (0, 0, -100.0))
b.sections[0].J, b.sections[0].Cw           # torsion constant and warping constant, never the polar moment
```

A, I, the shear areas, the torsion constant with two bounds, the shear centre and the warping constant come from the drawn section itself: 13 sections against closed forms to 1.6e-4, six against `sectionproperties` within its own mesh error. A section leaves its plane when it is twisted, an open thin one most of all. Each end of a member has a seventh motion for that, the size of the warping, and the member is the exact solution of Vlasov's equation with the shear that a changing warping needs (closed forms to 2e-7; bars twice as long as they are large within 3.3 % of solids); `fix(node, warping=False)` holds an end that may still warp. Without it a Z bar of 900 mm that is held at one end twists 69 % too far in its middle (SC7b).

## A shell

```python
from toporlogy.cad.middle import middle_of
from toporlogy.workflow.thin import shell_of

m = middle_of(part)                         # walls, the sheet in their middles, m.notes: what is not thin
s = shell_of(part, steel, size=4.0)         # quadrilaterals with the thickness and the offset of each place
s.fix("root"); s.press("inside", 0.8); s.push("tip", (0, 0, -50.0))
```

Middle surfaces are formulas: the plane, cylinder, cone, ball or ring between two of them, cut by the kernel, equal to closed forms to 1e-10 for eighteen parts. Loads act on the faces of the solid and arrive with their moment. Seven parts against converged solids: deflections and frequencies within 0.1 to 2.4 %. Two answers are further off, and the reason is the model: the axial stiffness of a flanged pipe (+5.3 %: beside the flange the wall of the pipe bends over 3.5 of its thicknesses only) and a force on the end wall of a panel with pockets (+15.7 %: round corners of 2.5 thicknesses that a middle surface does not have). What two walls share where they meet is counted once.

Of 100 parts from the FreeCAD library ([foreign_sheets.json](foreign_sheets.json)) 49 are not thin anywhere, 28 partly, 21 are explained by their walls to 5 %; 23 became quadrilaterals. One part failed with a message, for one the mesh was refused. One part explains 1.053 of its volume, above the limit of 1.05 that was set for all.

## All three in one model

```python
from toporlogy.cad.pieces import cut_into_pieces
from toporlogy.workflow.mixed import MixedPart

pieces = cut_into_pieces(part, [plane_1, plane_2])
m = MixedPart(pieces, steel, kinds={0: "solid", 1: "shell", 2: "beam"}, sizes={0: 4.0, 1: 5.0})
```

Edges of shells on faces of solids, beams on sections of walls, rigid links, hinges, springs and masses are equations that do no work: forces, moments and work pass to 1e-10, patches of constant stress to 1e-8. Warping passes from a beam to walls and solids. Mixed models of five parts are within 0.9 % of solids, the twisting modes of an I section among them.

## The simplest model that is good enough

```python
from toporlogy.workflow.idealize import Question, simplest

q = Question(held=("root",), loads={"tip": [("tip", (0, 0, -100.0))]}, modes=2)
c = simplest(part, steel, q, tolerance=0.05, size=4.0)
c.kind, c.answer.values, c.answer.within, c.tried
```

The doubt is read off the solution of the simple model: how much of its strain energy sits where such models fail. The reasons are added with weights that were fitted to 40 parts and judged on 28 others (392 answers): 91 to 97 % of the values lie in their range, and of the answers accepted within 2, 5 and 10 % one was wrong, 2.1 % where 2 % were allowed. Within 5 % a beam or shell was chosen for all 28 parts, none of them wrong.

The first round of this comparison failed for a reason that is worth knowing: solids of T10 cells, one cell through the wall of a tube, were 8 % too stiff in the first modes across the tube, and the shell was right.

## Limits

One held end, a load over the other end, no holes: elsewhere the doubt is a hint. It says nothing about stresses, and near joints a shell has no stress of the part over about one thickness.
