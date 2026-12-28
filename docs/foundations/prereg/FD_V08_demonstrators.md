# FD_V08 — six demonstrators

Task V08 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G6). The numbers of the parts, the targets with their limits and reasons, what is assumed and what stays open are in the files `examples/demonstrators/*.yaml`. They were committed with this text before any of the six had been run; their digest is in every report, and a test compares the two.

**Need.** Every slice so far showed one method on a problem made for it. Whether the methods work together on one part, in the order in which an engineer needs them, had not been shown.

**What was there.** All the methods. Nothing here is a new one: where a stage failed for want of something in the library, that is to be said and repaired there, not in the script.

**Method.** One script and one file for each part. The script goes through its stages and puts every number under a name with its origin: this library, a closed form, another program. A target compares two of them or one with a limit. A number that is missing makes its target NOT VERIFIED, never PASS (`examples/demonstrators/common.py`).

| | Part | Stages | From outside |
|---|---|---|---|
| A | support of an instrument box | static, modes, reduced model, random and shock, damage, lighter wall | CalculiX for static and modes; Miles; sum of shock spectra |
| B | tailored composite wing | sections, steady air, divergence, flutter, gust, plies against a balanced wing | PanelAero; closed forms |
| C | sandwich strip | layer by layer in bending, shear, wrinkling, heat, vibration, sound | closed forms; CalculiX |
| D | shaft with a disc | whirl, heat, warm shaft, spin and heat of the disc, relaxation | rigid disc on a shaft; CalculiX with Coriolis forces; closed forms |
| E | bolted plates | tightened, pulled apart, let go, pushed aside | springs in series; CalculiX with contact |
| F | lightest bracket | optimization, drawing, halved meshes, correction, stiffest rival | CalculiX on the mesh of the drawing |

**Sources.** Those of the slices that are used; no new ones.

**Known before this commit.** The methods are known from their slices. Of the parts themselves: the mesh of D and its number of cells; that CalculiX takes contact between bodies of revolution (a press fit, 0.1 % beside the closed form); of E the upper plate pushed aside on a coarse mesh by 0.2 mm, where both faces slid and the side force was 2.7 % below twice friction times preload, and by 1.3 mm, where the shank touched; of F ten iterations, in which all limits could be met at a third of the area. A, B and C had been written and not run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| A1 to F10 | the targets of the six files at the full size | as in the files | as in the files |
| VD1 | a target whose number is missing, not finite, beside a limit with an error of its own, against zero | NOT VERIFIED, FAIL or PASS as described | the report must not flatter |
| VD2 | the digest of each file is the one in the stored reports | equal | targets are not moved after the run |
| VD3 | the reduced size in other environments (Python 3.11 with SciPy 1.12, with NumPy 1.26) against the stored report of the reduced size | same verdicts; numbers without a search 1e-6, of designs 5 % | rounding; an optimizer may go another way |

## Falsifiers

A target that is met on the reduced size and missed on the full one. A number of another program that moves away as the mesh gets finer.

## Not here

Measurements of any of the six parts. None was built. No target says that a part may be used.
