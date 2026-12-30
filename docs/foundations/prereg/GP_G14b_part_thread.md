# GP_G14b — A CAD part from its drawing to its numbers, with all that was done on the way

## Need

The programme asks that every study records the hash of the CAD file, dimensions, repairs, features, what was left out, sizes and quality of the mesh, material, loads and where they are, solver, results and checks, and that a change of the drawing shows which of them are no longer true.

## Method

`workflow.part_thread` builds the usual chain of the functions that are there (`read_cad`, `examine`, `remember`, `repair`, `find_features`, `simplify`, `find_again`, `mesh_part`, `ElasticModel`, `recover_stress`) as a `DigitalThread` of 14 steps.

## Known before this commit

One run on the hanger.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| PT1 | a STEP file of a part with holes, small fillets and a divided face; ten changes: size, load, modulus, number of modes, limit for small features, repairs, a dimension in the file, places of the roles, element, the text of one module of the library: steps that are not true against those that follow in the graph; report and answers after the change against a fresh run in an empty store | the same sets; the same digests | the accept of G14.1 and G14.2 |
| PT2 | the file written again by the kernel at another time | the step `part` runs, nothing behind it | the header of a STEP file has a date |
| PT3 | time of the ten changes with and without the store, on one machine | measured; less than 70 % | it is worth it |
| PT4 | the record: everything that the programme lists for a study that this chain has; readable as JSON; digests of two runs in two folders equal | all there; equal | reproducible |
| PT5 | a dimension so that a face with a load is gone; a point for a role between two faces | `FacesLost` with the name of the role, nothing calculated behind it | no load on another face |

## Falsifiers

A report that is not that of a fresh run.

## What the tests can show

One kind of chain on parts of this repository; other steps can be added by whoever uses it.

## After the first run

PT1 and PT4 failed in the first run: the test asked for features of a kind "hole", which are called "through hole" and "round", so nothing was left out; and the list of features was a step that no report needed, so it was never made. The report counts the features by kind now.

## Result

Second run `docs/olcumler/GP_G14ab_ikinci_kosu.txt`: all checks met (third run after the change of the store in GP_G14a: `docs/olcumler/GP_G14ab_ucuncu_kosu.txt`).

| | Found |
|---|---|
| PT1 | ten changes; steps that are calculated again: size of the cells 6, load, modulus and number of modes 4 each, limit for small features 9, repairs 12 allowed and one needed (its result was the same), dimension in the file 15, places of the roles 10 allowed and one needed, element 6, a line of code in one module 15; report and answers have the digests of a fresh run. Reports that differ from those of a fresh run: 0 |
| PT2 | a file written again at another time: one step runs, nothing behind it |
| PT3 | the ten changes take 173 s with the store and 408 s without, 42 %, on two shared cores; in the third run 82 and 165 s, 49 % |
| PT4, PT5 | everything of the list of the programme is in the record; digests of two folders agree; a lost face stops the chain with the name of its role |
