# GP_G14a — What depends on what, and which results are still true

## Need

Digests of models and studies were there, and a checkpoint of another model was refused. Nobody could say which results a changed dimension, a new version of the mesher or an edited line of code makes wrong, and nothing calculated once was used again in another run.

## Method

`workflow.thread`: sources and steps with a graph. The key of a step is the SHA-256 of the digests of its inputs and of its code. `core.code_digest` finds the code: from the function on through all import statements of the source files, workers and tables beside a module included; installed packages count by their version, functions of a script by their compiled code, what they name and the plain values that they take from around them as they are at that moment. A value that has no digest is an error. Results are kept by key as JSON with arrays, exact CAD shapes and files, never as pickled objects. A step gets what the store gives back also in the first run.

A step whose new result equals the old one keeps what follows true, since the key is made of digests of values and not of names.

## Sources

The idea of a build system that hashes inputs is common knowledge; no program was copied.

## Known before this commit

The chain of a CAD part (GP_G14b) ran once by hand: 9 s the first time, 0.03 s the second.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| DT1 | 40 random graphs of 6 to 24 steps, 10 changes in each: a source, a value around a function, a value in a list, another function, the function that a function calls | the steps that are not true are exactly those that follow the change in the graph (known from the construction); exactly these are calculated; the results equal those of a run without a store | the accept of G14.1 |
| DT2 | a step that gives the same result again after a change of its input | nothing behind it is calculated | |
| DT3 | values that are nearly the same: 3, 3.0, True, "3"; list and tuple; float32 and float64; 0.0 and −0.0; one unit in the last place; NaN | all digests differ, equal values have equal digests | what a function may tell apart |
| DT4 | kinds of values: tables, arrays, complex, sparse, files, meshes, results of this library, five CAD parts with named faces | equal after storing; areas, places and names of faces bit by bit | |
| DT5 | code: modules a → b → c, a worker and a table beside them, a module that nobody imports; two functions in one line; a changed comment; an edited file while the process runs | the key changes with a, b, c, the worker, the table; not with the others | |
| DT6 | an object without a digest around a function; a function with random numbers | an error that names it; `again` says no | |
| DT7 | 30 damaged entries: a changed byte, a missing file, a cut file, other text | noticed, calculated again, the right value | |
| DT8 | a file with another date, another folder, another name, one changed byte | true, true, not, not | |
| DT9 | four processes that calculate the same graph in one store at the same time | all right, the store in order | |
| DT10 | a hostile store: an entry that names a class outside of this library, a function, a pickled array | refused, nothing is executed | a store can come from somebody else |

## Falsifiers

One result that is used and not true.

## What the tests can show

That the changes which the notes of the module name are seen. What they say cannot be seen stays unseen: the environment, the clock, programs outside of Python, files that a step opens by itself.

## After the first run

`docs/olcumler/GP_G14ab_ilk_kosu.txt`: 13 passed, 5 failed (three here, two in GP_G14b).

* **DT1**: a helper function was changed to and fro between two, so a graph came back to a state that the store still had, and it said so. The changes are new ones every time now; that a value may be set back is what the store is for.
* **DT4**: the test wanted another object for bytes, which nobody can change.
* **DT5**: the function of the test stands in a module outside of this library, where its compiled code counts and not the text of its module; so a comment changes nothing and the module `numpy`, which it does not name, is not in its key. The record above said "with a"; the test changes the code in `a` and, for the comment, wants the same key. A file edited within some milliseconds after the start was not seen, since the clocks of file systems are coarse: two seconds are allowed for now, on the safe side.

