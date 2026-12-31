# Assemblies

Records: [GP_G8a_candidates](../foundations/prereg/GP_G8a_candidates.md), [GP_G8b_assembly_model](../foundations/prereg/GP_G8b_assembly_model.md). Code: `cad.assembly`, `cad.nearness`, `cad.contacts`, `workflow.assembly_model`, `fem.component_modes`.

## Parts and places

`CadAssembly` is a tree of places over parts that are stored once. `mass(density)` takes one density or one for each part; twenty assemblies by lot with three levels give mass, centre and inertia of the closed forms to 1e-9.

## What may touch

```python
from toporlogy.cad.contacts import contact_candidates, pin_candidates

found = contact_candidates(assembly, within=0.2)
for c in found: print(c)
    # shaft in bore: 'joint/low' face 6, 'joint/bolt' face 0, gap 0.5 mm over 150.8 mm2; may be: hinge, bearing, bolt in its hole, ...
pin_candidates(assembly, found)          # round parts through the bores of others
```

A candidate has the two faces, the gap along the normal (negative where the drawing overlaps), the area over which the faces look at each other, the volume that the parts share, and the words for what engineers build like this. It is not a condition. Two plates with the gap 0 can be glued, screwed or just lying there.

## From the drawing to frequencies

```python
from toporlogy.workflow.assembly_model import AssemblyModel

m = AssemblyModel(assembly, {"spar": al, "rib": al}, sizes={"spar": 14.0, "rib": 12.0})
for c in m.candidates(within=0.1): m.glue(c)          # the decision is this line
m.fix("box/front", "root")
v = m.vibration(band=600.0)                             # Hz
v.low, v.high, v.shape(0, "box/rib 2"), v.notes         # notes: candidates for which nobody decided
```

Each distinct part is meshed and reduced once, with the faces that are joined in any of its places. The frequencies of the unreduced system lie between `low` and `high`; both include what rounding can change. A mesh with common nodes agrees to 0.6 %.

## Limits

Joints are glued or held. Contact, friction and bolts that are tightened exist for one mesh (`fem.mesh.touching`), not here. The unknowns at the joints are not reduced, so that a small assembly is solved faster whole. Areas other than of planes are counted at 200 places.
