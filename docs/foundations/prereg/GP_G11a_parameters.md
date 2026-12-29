# GP_G11a — Dimensions that can be asked again

## Need

A design by dimensions is only worth something if the same numbers give the same part tomorrow, and if numbers that give no part are an answer and not the end of a study.

## Method

`cad.parameters` (from G3.2): `CadParameter` with unit, bounds and dependence, `TemplateDesign` for parts drawn in Python, `FreeCadDesign` for documents, `Made` with the part or the reasons, `DesignHistory` as one JSON object in a line for every question. New: faces with a name in several pieces (`CadPart.faces_called`), and the use of all this by a study (GP_G11c).

## Known before this commit

G3.2 checked ten FreeCAD documents. The templates of `tests/toporlogy/_cad_templates.py` were drawn at their own values and looked at.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| PM1 | 40 random value sets of four templates: drawn, written to a history file, read back in another process and drawn again: fingerprint (kinds, areas, centres, volume) | equal | the accept of G11.1 |
| PM2 | 60 random sets with much wider bounds, so that roundings do not fit, holes cut parts in two and walls vanish: no exception; every refused set has a reason; at least five are refused; every accepted part is sound, one solid | 0 exceptions | failed geometry never stops a study |
| PM3 | values in inch, cm, m and mm; angles in degree and radian; a dimension that follows others; whole numbers; values outside the bounds | 1e-12; errors that say so | units and dependence |
| PM4 | a FreeCAD document by the same class of questions: snapshot and fingerprint | equal | the same door for both |

## Falsifiers

Two parts with one digest that differ.

## What the tests can show

Repetition with this kernel on this machine. Another version of the kernel may number the faces otherwise.

## Result

Second run `docs/olcumler/GP_G11ab_ikinci_kosu.txt`: all checks met, as in the first run. PM1: 40 parts of four templates have the same fingerprint when another process draws them again from the history file. PM2: 60 sets of values with far too wide bounds: no exception, a reason for every set that gives no part. PM3 and PM4: units, dependent dimensions and whole numbers; a FreeCAD document by the same questions.
