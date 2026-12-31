# GP_G9d — Results for ParaView, meshes for Code_Aster

## Need

A solved foreign model could only be looked at through the arrays of `Answer`. There was no file with several steps or modes, none with solids, shells and beams together, and nothing for Code_Aster.

## Method

`exchange.fields`: one mesh of any cells with fields for many steps; XDMF 3 with HDF5 or with the numbers in the XML, `.vtu`, `.pvd`. `write_mail`: the text format of Code_Aster with groups, sides as cells of their own.

## Sources

XDMF: the numbers of the cells from memory, compared with those in meshio 5.3.5. Code_Aster: U3.01.00 (revision of 2016) for names, lines and subfiles, and R3.01.01 for the order of nodes; both read through a tool that gives their text, on 29 December 2026.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| FL1 | a mesh with 18 kinds of cells, scalars, vectors and tensors at nodes and cells, three steps: `.xdmf` with `.h5`, `.xdmf` alone and `.pvd` with `.vtu`, read by VTK; one step read by meshio | equal bit by bit | the numbers are written to the last digit |
| FL2 | VTK's own edges of each quadratic cell have their middle node in the middle, and its volumes are those of the cells | 1e-12 | the order of the nodes, by the other program |
| FL3 | a solved model with solids, shells and a beam: displacements and stresses in the file are those of the answer; modes with their frequencies as times; no stress is NaN, not zero | equal bit by bit | what is not known is not zero |
| FL4 | `.mail` read back by the rules of U3.01.00 with the table of nodes of R3.01.01: places, cells with a positive volume in the shape functions of the manual, sides with the right area, groups | equal; 1e-12 | the manual is the only witness |
| FL5 | wrong sizes, unknown suffixes, several steps in one `.vtu`, no h5py, cells that a format does not have | an error that says what to do | no file that only looks right |

## Falsifiers

A field that another program shows at another place or with another number.

## What the tests can show

That VTK, and so ParaView's older reader, sees these numbers. **Not verified:** Code_Aster, which is not at hand, and ParaView itself.

## After the first run

`docs/olcumler/GP_G9d_ilk_kosu.txt`: 3 failed, 15 passed. VTK read everything at once. The three:

- **meshio** stops at a grid alone that has a time, reads mixed meshes of the first degree only, takes single points without the count that XDMF asks for, and has no number of nodes for W15 and P13 (version 5.3.5). A single step is written without a time now, and a mesh with one kind of cells by the name of that kind. FL1 asks meshio for 16 kinds one by one and for a mixture of the first degree; the mixture of all 18 is read by VTK alone.
- The place of the fields at nodes in the HDF5 file was called "node" and is called "point", as the test said.

## Result

**Second run (`docs/olcumler/GP_G9d_ikinci_kosu.txt`): 50 passed.** All limits are met: VTK 9.7.3 reads points, cells and all fields of 18 kinds of cells in three steps bit by bit from `.xdmf` with `.h5`, from `.xdmf` alone and from `.vtu`; the middle nodes and volumes are right in its own cells; meshio reads single steps with 16 kinds. The `.mail` files keep the rules of the manual and its order of nodes.

**Not verified:** Code_Aster and ParaView, neither is at hand.
