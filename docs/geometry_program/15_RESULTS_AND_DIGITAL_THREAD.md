# Results that keep their origin

Records: [GP_G13a](../foundations/prereg/GP_G13a_result_store.md), [GP_G14a](../foundations/prereg/GP_G14a_thread.md), [GP_G14b](../foundations/prereg/GP_G14b_part_thread.md). Code: `exchange.result_store`, `execution.stored_results`, `core.code_digest`, `workflow.thread`, `workflow.part_thread`.

## One file for all results

```yaml
output: {store: true}                       # in an analysis file: results.h5 and results.xdmf beside the report
```

```python
from toporlogy.exchange.result_store import ResultFile

with ResultFile("results.h5") as f:
    f.check()                               # what does not belong together
    u = f.field("displacement")
    u.read(0), u.history([17, 18])          # one step, or some rows over all steps, without the rest of the file
```

An HDF5 file with meshes, steps and fields in chunks: displacements, stresses, temperatures, modes with their frequencies, buckling, complex responses. Every field names its mesh, every mesh the digest of the geometry that it was made from and the faces of the CAD part. A field of 1.9 GB was written and read by a process that grew by 25 MB. The index beside it is XDMF, and VTK reads it bit by bit; `.vtu` can still be written.

## What is still true after a change

```python
from toporlogy.workflow.part_thread import part_thread

t = part_thread("store", "clip.step", roles, duty, size=2.0)          # 14 steps from the file to the report
t.run("report")                                                       # calculates what is not in the store, and nothing else
t.state()                                                             # after a change of the drawing: which steps are not true any more, and why
t.record()                                                            # digests, repairs, features, mesh, loads, solver, results, checks
```

A step is known by the SHA-256 of its inputs and of its code: the function, all modules that it imports, workers and tables beside them, versions of installed packages. A result is used again only for the same key, and a step whose new result equals the old one leaves what follows true. Nothing is stored as a pickled object, and an entry that names something foreign is refused.

**Measured.** 400 changes in 40 random graphs: exactly the steps after a change were called untrue, and exactly these were calculated. On a CAD part with 14 steps ten kinds of changes (size of the cells, a load, the modulus, the number of modes, a dimension in the STEP file, a line of code in one module, …) gave reports with the digests of a fresh run, in 173 s instead of 408 s, and in 82 s instead of 165 s when less ran beside it. Of 30 entries that were damaged on purpose all were noticed.

## Limits

* What a digest cannot see: environment variables, the clock, programs outside of Python, files that a step opens by itself. A step can be told to run again.
* The digests tell results apart. They are no protection against somebody who wants to deceive.
* ParaView itself and the FEM workbench of FreeCAD were not run here; VTK read the files.
