# Models of other programs

Records: [GP_G9a_triangle_shell](../foundations/prereg/GP_G9a_triangle_shell.md), [GP_G9b_input_files](../foundations/prereg/GP_G9b_input_files.md), [GP_G9c_nastran](../foundations/prereg/GP_G9c_nastran.md), [GP_G9d_fields](../foundations/prereg/GP_G9d_fields.md). Code: `exchange.model`, `exchange.compatibility`, `exchange.abaqus`, `exchange.nastran`, `exchange.nastran_write`, `exchange.bulk_data`, `exchange.solving`, `exchange.fields`.

```python
from toporlogy.exchange.abaqus import read_inp, write_inp
from toporlogy.exchange.nastran import read_bdf
from toporlogy.exchange.nastran_write import write_bdf
from toporlogy.exchange.solving import solve_step
from toporlogy.exchange.fields import fields_of, write_fields

m, said = read_bdf("wing.bdf")           # the model, and what of the file was understood
print("\n".join(said.lines()))           # one line for every card
a = solve_step(m, said, step=0)              # stops where the report has something that nobody accepted
write_inp("wing.inp", m)                 # the same model for CalculiX or Abaqus
write_fields("wing.xdmf", fields_of(m, a))
```

## The report

Every keyword or card of a file has a line with one of five words: *supported*, *approximate* (with the difference), *unsupported* (known, not taken in), *unknown*, *decision* (only the user can say, such as the units). `solve_step` refuses a model with one of the last three until the word is named in `accept`. **Each format is a part of the language of its program, not all of it.**

| | Abaqus, CalculiX `.inp` | Nastran `.bdf` |
|---|---|---|
| known | 227 keywords, of which 46 make the model; the others are output, kept as text or reported | 71 cards make the model, 199 more are known by name |
| cells | solids, plane parts, shells with 3, 4, 6, 8 nodes, beams, bars, springs, masses | the same without plane parts |
| written | both dialects | fields of 8, of 16, between commas |
| steps | statics, modes (also under load), buckling | SOL 101, 103, 105 |

## What was compared with whom

| Statement | with | result |
|---|---|---|
| solids, plane strain, fibres, warmth | CalculiX 2.21 | 6.6e-8 to 4.4e-7; frequencies 2.6e-7 |
| 90 of 387 files from CalculiX and FreeCAD, solved here and there | CalculiX | 59 steps of the same formulation: at worst 2.2e-3, most to seven digits |
| shells, layers | CalculiX, whose shells are solids inside | 0.05 to 1.5 % |
| tetrahedra, bars, rods, bushes in files of others | results of MSC and NX Nastran | 1e-9 to 2e-7 |
| sums of forces and moments at the supports, 80 subcases | MSC and NX | 1.3e-7 |
| shells, plies and bricks on their meshes | MSC and NX | 8e-4 to 1.8 % |
| the same model after a round trip | pyNastran 1.4.1 on 77 files | no difference |
| fields in `.xdmf`, `.h5`, `.vtu` | VTK, meshio | bit by bit |

Mistakes of other programs that were met: CalculiX's S3 locks (31 %), its beams with corners twist 13 to 22 % too much, its B31R example is 80 times too soft; pyNastran fills an empty P2 of PLOAD1 with P1, where MSC takes zero.

## Limits

Abaqus, Nastran, Code_Aster and ParaView are not at hand: that they read the files written here is **not verified**. With its mass at the nodes as in Nastran (`solve_step(like="nastran")`) a bar that twists has the printed frequencies within 0.4 %, a model with one cell of each kind within 1 %; with the consistent mass of here they are 26 and 14 % apart. A single prism of the first degree is 5 to 75 % away from Nastran's, which has more terms against locking: take the second degree or smaller cells. Contact, plasticity, large displacements, heat and dynamics are reported and not calculated from a foreign model. Membranes and warm shells are read but not solved. Rotations at nodes that only solids have are left out, with a note.
