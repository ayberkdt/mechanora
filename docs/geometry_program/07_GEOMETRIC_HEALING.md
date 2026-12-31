# Repairs, and details that are left out

Records: [GP_G5_repairs](../foundations/prereg/GP_G5_repairs.md), [GP_G5b_details](../foundations/prereg/GP_G5b_details.md). Code: `cad.findings`, `cad.healing`, `cad.simplify`, `workflow.details`.

## Repairs

Nothing is repaired unless it is asked for by name, with the largest distance that a surface may move:

```python
from toporlogy.cad.healing import repair

done = repair(part, most=0.05, sew=0.03, lids=True)
for s in done.steps: print(s)          # what was done, how many places, how far surfaces moved, volume and area before and after
done.left                              # what is still wrong
```

Ten wishes: `sew` gaps, `lids` on plane openings, `turn` faces that look the wrong way, `doubles`, `fins`, `loose` faces, `unify` faces of one surface, `short_edges`, `slivers`, `join` bodies. A repair that moves a surface farther than allowed, or that makes a new error, is refused and the part stays as it was. Sewing closes a gap in the topology and not in space; the report says so.

## Details that are left out

```python
from toporlogy.cad.simplify import pick_features, simplify
from toporlogy.workflow.details import BucklingOf, ModeOf, detail_budget, worth

bare = simplify(found, pick_features(found, "through hole", "fillet", below=8.0), protect=["seat"])
... a mesh and a solution of bare.part ...
for w in worth(found, bare, solution, goals): print(w)
    # feature 3 (through hole): tip +0.65%, f1 +0.89%, f2 +0.83%, buckling -0.81%; stress 24.55 at it
```

A detail is worth what it does to the numbers that the calculation is made for. A block around it is exchanged: the bare part's piece out, the real one in, by conjugate gradients with the factors that are there already. The whole part with the detail is never meshed. The answer has the change of each goal, the doubt, the stress at the detail, and `small(change, stress)` for the decision. The fillet at the corner where a part breaks is kept, however small it is.

Eleven details of six parts, four goals each, against models of the whole part with the detail:

| | Error |
|:---|:---|
| ten details, 36 changes above 0.2 % of the value | median 0.9 % of the change; 33 of 36 below 5 %; largest 26 % (0.16 % instead of 0.22 % of a buckling factor) |
| a fillet in a corner that the bare mesh does not resolve | up to 18 % of the change |
| stress at five details without a sharp inner edge, same cells | 1.6 % of the stress |

At a sharp inner edge (the floor of a pocket, the foot of a boss without a radius) an elastic stress has no largest value. The answer says that, and the criterion keeps such a detail unless the caller says that its stress shall not count.

`detail_budget` puts the sum of the changes into the error budget of a result as its share `geometry`, beside the share of the mesh.

## What it does not do

Repairs of foreign files were not judged; nobody knows what they should have been. Details at loads, under weight, in parts of several materials, with plasticity or contact have no estimate, and the answer says why.
