# GP_G5a: repairs that are written down, and features that are left out

Geometry programme, tasks G5.1 and G5.2 (the part that needs no analysis; what a detail is worth to a calculation is GP_G5b). Branch `geometry/program`. Code: `toporlogy.cad.healing`, `toporlogy.cad.simplify`.

## Need

A part that arrives with a gap cannot be meshed, and a part with every engraved letter need not be. Both are changed by programs without a word in most tool chains. Here every change is asked for by name, measured and reported, and refused when it goes too far.

## Method

* `healing.py`: ten wishes, each one small step with the kernel's tools (sewing, reversal of faces, defeaturing, union of faces on one surface). After each step the largest distance between the old and the new surfaces is measured at places on all faces that are not identical, together with the change of volume and area; a new error refuses the whole repair.
* `simplify.py`: the faces of a feature with its blends go, the faces around it are extended (kernel's defeaturing). The volume must change by what the measures of the feature say; the result must be a sound solid; protected faces must not change.

## Sources

`BRepAlgoAPI_Defeaturing`, `BRepBuilderAPI_Sewing`, `ShapeUpgrade_UnifySameDomain` and `ShapeFix_Wireframe` of OpenCASCADE (their documentation in the binding was read).

## Known before this commit

The thirteen planted faults of GP_G2 were run through a trial with one wish each: nine came out sound with the volumes of the closed forms; the short edge of the narrow face could not be shrunk (a new error, refused) and needs the wish `slivers`; the two that cross themselves, the wide tolerance and the wrong unit stayed as they were, as they should. Eight random plates (seeds 90000 to 90007) lost all their features and had the volume of the bare plate to 2e-16. The count of turned faces was wrong in the trial and was rewritten.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| HE1 | nine faults with the wish that fits: sound, one solid, volume of the closed form, distance moved | 1e-9 relative; 1e-6 mm | |
| HE1 | the four others with five wishes at once | still named, volume unchanged | nothing is hidden |
| HE2 | a gap of 0.02 mm with 0.01 mm allowed | refused, the part as before | "never above what was allowed" |
| HE3 | the fourteen sound parts of GP_G1 with nine wishes and nothing allowed | nothing touched, same fingerprint | nothing happens unasked |
| HE4 | a ridge of 0.003 mm between large faces | gone, at most 0.01 mm moved, sound | |
| HE5 | two boxes in a row made of ten or more faces | six faces, nothing moved | |
| HE6 | names after a repair; the distance of a part from itself moved by 0.7 mm | at the same places, the missing one said; 1e-9 mm | |
| SI1 | 60 random plates (seeds 5000 to 5059): all features left out | volume of the bare plate 1e-9; sound; no feature left | closed form |
| SI2 | 20 plates (seeds 5100 to 5119), a random half: change of volume; the other features | sum of the closed forms 1e-9; unchanged | |
| SI3 | protected faces; shafts | never changed; refused | the acceptance criterion |
| SI4 | a ball inside a block; the fillet of an angle | volumes 1e-9 mm³, distance 1e-6 mm | |

## Falsifiers

A protected face that changes; a repair that moves a surface farther than allowed without refusing.

## What the tests can show

That the tools do what is written on them for faults and features of known kinds. Whether leaving a feature out is right for a calculation is not asked here.
