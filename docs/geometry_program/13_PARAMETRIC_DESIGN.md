# Dimensions as variables

Records: [GP_G11a](../foundations/prereg/GP_G11a_parameters.md), [GP_G11b](../foundations/prereg/GP_G11b_derivatives_by_dimensions.md), [GP_G11c](../foundations/prereg/GP_G11c_parts_by_dimensions.md); documents of FreeCAD: [page 05](05_FREECAD_INTEGRATION.md). Code: `cad.parameters`, `workflow.cad_motion`, `optimization.shape_modes`, `workflow.part_study`.

```python
from toporlogy.cad.freecad import FreeCadDesign
from toporlogy.workflow.part_study import PartStudy
from toporlogy.workflow.reshape import Duty

design = FreeCadDesign("bracket.FCStd", {"wall": ("Sizes.wall_t", 2.5, 9.0), "corner": ("Sizes.corner", 2.0, 8.0)})
duty = Duty(held=("bolt",), cases={"up": (("bore", (0.0, 0.0, 900.0)),)}, material=aluminium)
r = PartStudy(design, duty, size=6.0, limits={"stress": 110.0, "frequency": 400.0}).run()
r.values, r.part, r.checked.used, r.checked.notes, r.why                 # the drawing's own dimensions
design.make(r.values, save="bracket_final.FCStd")                        # back into the document
```

## The way of a round

1. **Draw.** A template in Python or a document of FreeCAD gives a part, or the reasons why there is none. 40 random sets of values of four templates give the same part in another process; of 60 sets with far too wide bounds every refused one has a reason and no exception ends the study.
2. **Move.** `motions` compares the faces of the part drawn with a little more and a little less of a dimension and tells every node its speed. Faces that come or go within the step are an error with the name of the dimension: there is no derivative there.
3. **Improve on one mesh.** Compliance, volume, stress, natural frequencies and buckling factors with one adjoint each; a few steps of GCMMA within a trust.
4. **Draw again, mesh again, judge.** No number of a mesh that was pulled along is believed. The largest stress is looked for on meshes that are made finer where it is, until it stays. Parts of thin walls go two to four times as fast with `solver="direct"` (108 663 unknowns: 5.3 s and 19.1 s).

## Derivatives

Orders of the Taylor remainders of five responses on four parts: at least 1.9, errors of the slope below 1e-5. Speeds of nodes against a drawing board: 1.7e-8. One check stays missed: for the rib of a bracket the reference by five meshes scatters more than the rib changes (strict expected failure).

## Five parts

| | Part | Mass at the start → end | What limits it | Netgen and NGSolve on the final STEP file |
|---|---|---|---|---|
| A | aluminium hanger, two loads | 95.5 g → 74.9 g | stress 0.980 of the limit | stress 0.983 |
| B | aluminium bracket with a rib | 110.4 g → 51.6 g | first frequency 0.145, stress 0.185 of the limit | first frequency 0.147, stress 0.184 |
| C | steel column | 1055.0 g → 611.5 g | buckling 0.999, stress 1.001 of the limit | buckling 1.000, stress 1.001 |
| D | steel journal, ten million turns | 875.7 g → 388.4 g | stress 0.956 of the limit | stress 0.969 |
| E | aluminium strip with a steel cover | 58.9 g → 40.8 g | stress 0.998 of the limit | compliance 0.624, stress 0.984 |

Four of the five end at a limit. The column weighs 1.7 % more than the least that equilibrium allows (ϱ L F/σ), and its buckling factor is that of Euler's formula within 1.6 %. A lottery of 40 designs came within 1 % of the hanger and stayed 47 % above the column. The bracket is limited by the bounds of its dimensions and not by its loads: its rounds were used up while the walls became thinner.

## What the first run believed

The first run of these five ended with parts that were too light: the judge had one mesh, and twelve quadratic cells around a hole show four fifths of the stress there. Netgen and NGSolve said 1.25, 1.19 and 1.26 times the limit for three of the five. That is why the judge makes its mesh finer now until the largest stress stays, and names the place when it does not, as at a sharp corner between two materials.

## Limits

* One topology: nothing here opens or closes a hole (research direction R5).
* Local minima. A lottery of forty designs was never better; that is no proof.
* The kernel of FreeCAD hands on no names of faces through STEP; roles are found again by form and place.
