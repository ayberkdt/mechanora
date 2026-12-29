# GP_G10d — A reconstruction judged and corrected by its mechanics

## Need

A solid can have the volume and the topology of a design and still do less: rounded joints, members a little thinner, holes that cut where the field was grey. Until now nothing told the reconstruction. The programme asks for the loss of performance with and without a feedback, by another mesher and another solver, on at least five designs, and forbids to call a design good before that.

## Method

`workflow.reshape`. `mechanics_of` meshes the CAD solid with T10 cells, holds and loads the exact faces, and gives compliance, the von Mises stress that a thousandth of the volume exceeds, the first frequency and the buckling factor; `mechanics_of_field` does the same on the surface of the finished density. `corrected`: the free surface moves by σ:ε over its mean minus one, cut off at ±1, times a step, at equal volume; the solid is built and calculated again; a step without a gain is taken back and halved. The second opinion: STEP file, Netgen's own mesh, NGSolve with quadratic (and, for one design, cubic) functions, loads and supports on faces that are found again by place and area.

The rule is that of fully stressed surfaces and of the first shape derivatives of the compliance. It is not new; what is measured is how much of a design a reconstruction loses and gives back.

## Sources

The derivative of the compliance for a free surface: from memory (any book on shape optimization), checked by MJ1.

## Known before this commit

Trials on the cantilever: compliance 45.84, 45.71, 45.91 and 45.87 with patches of 4, 3, 2 and 1.5 mm at equal volume, so that the patches cost less than half a per cent. The triangles of the field, meshed with cells of 2.5, 1.7 and 1.3 mm, have 48.33, 47.25 and 47.11 with volumes that are 1.6, 1.0 and 0.7 % too small. The correction in steps of 0.6 mm: 45.66, 42.90, 41.23, 40.42. Netgen and NGSolve on the uncorrected solid: 45.62 and 45.67 (quadratic), 45.75 (cubic), first frequency 1911 and 1907 Hz against 1909.5. The other four designs have been rebuilt, none was calculated.

The five designs were calculated once with an earlier state of the code to see that the chain runs. The cantilever was complete: compliance 16.016 on the triangles of the field, 15.208 without and 12.944 with the correction, Netgen and NGSolve 15.203 and 12.943. The other four stopped, none for its numbers: too little memory for our own frequencies and buckling after the mesh of the others, for which every stage has a process of its own now; one handle too many for the bracket; and no mesh for the crank with patches of 2 mm (both in GP_G10c). All five are calculated again for the first run that counts.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MJ1 | the change of the compliance of the crank for a small motion of its free surface against −∫ σ:ε v dS | within 10 % | the direction of the correction is a derivative |
| MJ2 | five designs without the correction, patches of 3 mm: compliance times volume against patches of 2 mm (the limit of the field), and against the triangles of the field with cells of 1.5 mm | within 2 %; within 4 % | what the size of the patches costs; the triangles are chords |
| MJ3 | five designs with at most five rounds: compliance with the correction over that without, volume; the same quotient from Netgen and NGSolve | ≤ 0.99; within 3e-3; ≤ 0.99, and both programs within 1 % of each other on every compliance | the feedback has to give something, and others have to see it |
| MJ4 | first frequency by both programs on all ten solids; stress and buckling are reported before and after | within 1 % | the same solid for both |
| MJ5 | the corrected solids: sound, one body, the right handles, every protected face as in GP_G10c | equal; 1e-9 | exact faces do not move |
| MJ6 | cantilever and crank with patches of 4, 3 and 2 mm: faces, compliance times volume against 2 mm | within 2 % | the cost in patches |

## Falsifiers

A correction that only this library's mesh can see. A corrected part whose bore has moved.

## What the tests can show

That these five reconstructions carry their loads as well as the designs they come from, or by how much they do not. Nothing about other designs, other objectives, or strength: a peak of the stress in a corner depends on the mesh.
