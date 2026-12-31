# GP_G13a — One place for results

## Need

Results were in JSON, `.vtu` and `.npz`: whole arrays that must fit into the memory, load cases as names in front of field names, no frequencies, no complex values, no way back from a number to the CAD part.

## Method

`exchange.result_store`: one HDF5 file. A field is a table over steps × rows × components in chunks of about a megabyte, written step by step or in pieces of a step, read as far as it is asked for. It names its mesh, its list of steps and its unit; the mesh has a digest of its own and the digest of the geometry that it was made from, with the names of the CAD faces; the file has the digest of the model, material, solver settings, assumptions, tolerances, warnings, status and versions of programs. `index()` writes an `.xdmf` that points into the same file for ParaView, `series()` gives fields to the older writers. `execution.stored_results` and `output: {store: true}` write the file for an analysis file.

Complex values are two real numbers at the end of a row, since XDMF has no complex numbers and the compound type of h5py is known to few readers. Pickled objects are not used.

## Sources

HDF5 and XDMF 3 as documented; hyperslabs of XDMF from its model page, from memory, checked by reading with VTK.

## Known before this commit

Nothing was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| RS1 | every place (node, cell, point, face, part, model) with real and complex values, single and double precision, one and three components and a matrix: what is read by step, by rows, by history and by pieces against what was written | the same bits | storage |
| RS2 | a process that may take 350 MB more than it has after its imports writes a field of 1.6 GB in pieces, reads histories of three nodes, one step in part and the largest value of all: values against the formula they were made from; its largest resident memory | equal; below 700 MB in all; the same field in one array is refused by the system | the accept of G13.1 |
| RS3 | `index()` of a file with several steps, a mixed mesh, vectors, tensors and complex fields: VTK reads the `.xdmf` | the same bits in the order of VTK | another program finds the numbers in our file |
| RS4 | origin: a file asked for another model, geometry or mesh; a mesh whose points were changed in the file; a field put on another mesh; writing that was killed in the middle, by an exception and by the system | refused or named, each by its own words | traceable to the exact model |
| RS5 | a CAD part through static cases, modes, buckling and a frequency response: from the file alone the resultant force on a named face from the stresses at the points, the largest stress, the frequencies | 1e-12 against the solution in memory; force within 3 % of the load | the numbers and their places belong together |
| RS6 | the largest value over the whole file against NumPy, with NaN and with a function of the row | equal | |
| RS7 | wrong shapes, rows left out or twice, steps with another time, fields twice, unknown places | errors with the name of the field | |
| RS8 | an analysis file with `store: true`, linear with two cases and a history with plastic strain: against `points.npz`, `fields.vtu` and `results.json` | the same bits | |

## Falsifiers

A field that cannot say its mesh; a bit that differs.

## What the tests can show

That numbers come back, with their origin. The digests tell models apart; they are no protection against somebody who wants to deceive.

## After the first run

`docs/olcumler/GP_G13a_ilk_kosu.txt`: 5 passed, 4 failed.

* **RS7 found a fault**: a step that was refused stayed in the field as a step of zeros, and its time stayed in the list. Nothing of a wrong step is kept now, and the test looks at that.
* **RS3**: VTK did not find tensors whose rows were written as 3 × 3; they are written as nine numbers in a row. Complex and scalar fields were read.
* **RS2**: on this machine a process that asks for too much is stopped and gets no error, so the whole array is asked for in a process of its own.
* **RS5**: the force through the held face was first estimated from the mean stresses of the cells beside it: 1.8 % off for the pull and 5.1 % for the side load, more than the limit, at a clamped face where the stress is singular. The test takes the virtual work of the stresses in the file now, which is what the force at a node is; it gives the load to 2e-14. The limit stays 3 %.

## Result

**Second run (`docs/olcumler/GP_G13a_ikinci_kosu.txt`): 9 passed.** All limits are met. 72 fields of all places and kinds come back bit by bit. A field of 1.90 GB was written and read by a process that had taken 654 MB for its imports (torch comes with the package) and grew by 25 MB; the same process is stopped when it asks for the whole field at once. Its largest memory was 680 MB, below the limit of 700; since the start depends on the build of torch, the test holds the growth below 350 MB and the whole below half of the file. VTK reads the index of the file with three kinds of cells, tensors and complex values bit by bit. A mesh with one coordinate changed by one unit in the last place, a field put on another mesh, and files whose writer was stopped or killed are named by `check()`.

**Not verified:** ParaView itself and the FEM workbench of FreeCAD (the build here has no module `Fem`); both read `.vtu`, which VTK reads here.
