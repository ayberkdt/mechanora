# FD_T01 — stresses that have no value where a held face ends

Correction in task T01 of the [foundation plan](../../foundation_plan/AUDIT.md). Limits below were written before the first run of the tests.

**Need.** An analysis said PASS for a stress that has no finite value. The falling frame of D04 had its box glued on as something rigid; the largest stress lay at the end of that face and was 86, 104 and 158 with cells of 5, 2.5 and 1.25 mm, each with an uncertainty of 7 to 17 % and a PASS. The same happens where a clamped face ends at a free one. Sharp corners that turn inwards were found already; ends of held faces were named in the notes as a gap. Beside that the check looked at the one node with the largest stress, and in a mesh of six-node triangles that is often the neighbour of the corner. Responses and motions were not checked at all.

**Method.** `fem/mesh/notches.py`: `held_exponent`, the exponent of a wedge with one held and one free side, and `held_ends`, which finds the ends of held faces from the angles of the cells. `execution/analyse.py`: held are faces that are fixed or moved in all directions and faces of rigid points; the node with the largest stress or one in a cell with it counts, if it is among the nodes that the limit is about; the verdict is UNVERIFIED and says why; limits on responses and motions are treated in the same way; finding `held_edge`.

**Sources.** Williams 1952 (the wedge): from memory, not read. The equation is derived in the test from the potentials of Kolosov and Muskhelishvili.

**Known before this commit.** Values of the exponent (0.7112 for 90°, ν = 0.3 in plane strain; 0.7583 in plane stress). All 37 examples were run: one verdict changed. `thin_channel` had sharp bends and a PASS at one of them; it is drawn with round bends now. HE2, HE3 and HE5 had not been calculated in any form.

| ID | Check | Limit | Reason |
|---|---|---|---|
| HE1 | real exponents put into the conditions of the wedge, written with complex potentials; no smaller root in the strip 0 < Re λ < λ found, counted by the argument principle, for 14 wedges | 1e-9; none | derived independently of the formula in the code |
| HE2 | a plate held at one side and pulled: growth of the largest stress when the cells are halved, 90°, plane strain and plane stress | 2^(1 − λ) within 3 % | one term of the series near the corner |
| HE2 | a rigid face in the middle of an edge (180°), the same | √2 within 5 % | the exponent has an imaginary part, which makes the growth waver |
| HE3 | a box held at one face: the nodes of its rim and no others; half of it with a plane of symmetry: not the edge in that plane; a bar with ν = 0 in plane stress, a face that ends at 45°: none | as said | λ ≥ 1 in the last two |
| HE4 | from a file: a face glued on as rigid and a clamped one are UNVERIFIED with the reason; `rigid: false`, `springs` and `average` have a verdict; a response and a motion with the largest stress there are UNVERIFIED | as said | the need above |
| HE5 | a limit whose `where` leaves the end out keeps its verdict, also beside it; the largest stress at the neighbour of the end counts as the end if both are judged | as said | a stress at a fixed distance has a finite value |

**Falsifiers.** HE2: a growth that is closer to 1 than to the exponent.

**What the tests can show.** That ends of held faces are found and that their stress does not get a verdict. Corners between two materials, edges of a contact and points with a force are still not found.

**Not here.** The size of the singular term (a generalised stress intensity).

## Result

First run (`docs/olcumler/fd_t01_kenar_ilk_kosu.txt`): 19 passed, HE4 failed. No limit was changed.

**The first run missed plane parts (HE4).** A support that holds everything is written `all` in the checked file, and the code compared the number of its letters with the number of axes: right in space by chance, wrong in the plane. With that corrected more examples say where their largest stress lies. One verdict of an example changed again: `crooked_strut` had a PASS at the edge of its clamp; its limit now begins 10 mm from there. The largest plastic strain is treated like the largest stress since then.

**Tests of other tasks that expected a verdict at such a place.** `test_notches.py::test_nt8_verdicts` had a limit on the clamped face itself, `test_common_dynamics.py::test_vr10_the_largest_amplitude` a FAIL for a response whose largest stress lies at the end of the clamp. The first looks at another face now, the second expects UNVERIFIED.

| ID | Measured | Verdict |
|---|---|---|
| HE1 | 14 wedges, no smaller root, residual below 1e-9 | met |
| HE2 | growth 1.2238 and 1.2231 for 1.2216 (plane strain), 1.1826 and 1.1834 for 1.1823 (plane stress) | met |
| HE2 | rigid face in an edge: 1.363 and 1.473 for 1.414 | met |
| HE3 | as said | met |
| HE4 | as said | met after the correction |
| HE5 | as said | met |

**Falsifiers.** None spoke.
