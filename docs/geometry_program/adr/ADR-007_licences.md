# ADR-007: Optional packages and their licences

29 December 2026 · accepted for development; one question is open and belongs to the owner

This is a list of facts read in the packages themselves, not legal advice.

## The library

Proprietary, all rights reserved (`LICENSE`). Nothing of it may be mixed with code under a licence that asks for the source of the whole, unless the owner decides so.

## What is used, and how

| Package | Licence as its files say | How it is used | In this repository |
|:---|:---|:---|:---|
| numpy, scipy, torch, pyyaml | BSD-3-Clause, BSD, BSD-style, MIT | imported, required | not copied |
| `cadquery-ocp-novtk` 8.0.1.2 (extra `cad`) | binding Apache-2.0; OpenCASCADE LGPL-2.1 with the OCCT exception | imported when needed | not copied |
| gmsh 5.0.0 (extra `mesh`) | **the files contradict each other**: `LICENSE.txt` in the wheel says GPL version 2 or later with an exception for a few named libraries, the metadata of the same wheel say AGPL version 3 or later | in a process of its own, started by a small script of ours that imports it | not copied |
| FreeCAD 1.1 and 26.3 | LGPL-2.1 or later | a process of its own; the addon runs inside FreeCAD and starts ours as a process | not copied |
| CalculiX 2.21 | GPL version 2 | a process of its own, files in and out | not copied |
| pyNastran, meshio | BSD-3-Clause, MIT | tests only | not copied |
| h5py (extra `results`) | BSD-3-Clause | imported when needed | not copied |
| NGSolve, Netgen | LGPL-2.1 | imported when a second opinion is asked for (`execution.second_opinion`), and in tests | not copied |
| FreeCAD-library (parts) | CC-BY 3.0, authors in its commits | parts are read in tests outside the repository | none copied; the list of files is in `docs/geometry_program/corpus.json` |

## Decision

* Only packages with permissive licences or the LGPL are imported into the process of the library. Programs under the GPL run in their own process and exchange files.
* No source of another project is copied. Methods are written from papers, documentation and the file formats' descriptions.
* A minimal installation needs none of the optional packages; each has one extra and one sentence that names it when it is absent.

## Open, for the owner

`fem/mesh/cad_worker.py` and `post/_gmsh_worker.py` import gmsh. They run in their own process, but they are files of this proprietary library written for gmsh's Python interface. Whether that is permitted when the library is **distributed** depends on which of gmsh's two statements holds and on how the interface is seen; one of its authors compared the use of its interface from closed programs with linking. This was so before this programme. It does not matter as long as the library is not passed on; before it is, somebody who knows the law should look at it. A way out that needs no advice is to write the mesh commands into a `.geo` file and call the program `gmsh`.
