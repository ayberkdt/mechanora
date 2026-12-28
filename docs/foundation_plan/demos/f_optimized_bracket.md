# F. Lightest bracket for two loads, drawn, meshed and calculated again

Verdict: **FAIL** · the full size · frozen numbers `98d1cf7d803292a6` · python 3.11.18, numpy 1.26.4, scipy 1.12.0

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| F1 | every limit on the part, its cells halved until nothing changes by 3 percent: worst value over its limit | 0.89982  | at most 1.03 |  |  | PASS |
| F11 | one over the load factor at which the part buckles in its plane, over one third | 0.13825  | at most 1 |  |  | PASS |
| F2 | loads against reactions on the part | 3.6663e-12  | at most 1e-09 |  |  | PASS |
| F3 | the stiffest bracket of the same area: worst value over the same limits | 1.2574  | at least 1.1 |  |  | PASS |
| F4 | conditions of first order that the last design misses, whatever its last step was | 0.19297  | at most 0.02 |  |  | FAIL |
| F5 | largest limit that the densities themselves miss | 0  | at most 0.005 |  |  | PASS |
| F6 | cells with densities between, away from the outline | 0.00071402  | at most 0.02 |  |  | PASS |
| F7 | pieces that are not joined to the part | 0  | at most 0 |  |  | PASS |
| F8 | thinnest wall of the part | 1.1316 mm | at least 1 |  |  | PASS |
| F9 | narrowest gap of the part | 1.02 mm | at least 1 |  |  | PASS |
| F10 | displacements of the part in CalculiX on the same mesh: largest difference over the largest | 1.9151e-07  | at most 0.005 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| lightest design and its part | cells | 8382  |  | this library |
| lightest design and its part | round 1: worst on the part | 2.3251  |  | this library |
| lightest design and its part | round 1: area | 0.17252  |  | this library |
| lightest design and its part | round 2: worst on the part | 1.1545  |  | this library |
| lightest design and its part | round 2: area | 0.17947  |  | this library |
| lightest design and its part | round 3: worst on the part | 1.3737  |  | this library |
| lightest design and its part | round 3: area | 0.18095  |  | this library |
| lightest design and its part | round 4: worst on the part | 0.89982  |  | this library |
| lightest design and its part | round 4: area | 0.18228  |  | this library |
| lightest design and its part | area | 0.18228  |  | this library |
| lightest design and its part | worst on the part | 0.89982  |  | this library |
| lightest design and its part | stress on the part | 0.88341  | 0.016409 | this library |
| lightest design and its part | stress of the densities | 0.99988  |  | this library |
| lightest design and its part | compliance on the part | 29.993  | 0.0024468 | this library |
| lightest design and its part | compliance of the densities | 39.999  |  | this library |
| lightest design and its part | optimality | 0.19297  |  | this library |
| lightest design and its part | violation | 0  |  | this library |
| lightest design and its part | grey inside | 0.00071402  |  | this library |
| lightest design and its part | loose pieces | 0  |  | this library |
| the part by itself | cells of the part | 3162  |  | this library |
| the part by itself | buckling on the part | 0.13825  |  | this library |
| the part by itself | reaction error | 3.6663e-12  |  | this library |
| the part by itself | thinnest wall | 1.1316 mm |  | this library |
| the part by itself | narrowest gap | 1.02 mm |  | this library |
| outline a little outside and inside | area at 0.35 | 0.23727  |  | this library |
| outline a little outside and inside | both holes in one piece at 0.35 | 1  |  | this library |
| outline a little outside and inside | worst at 0.35 | 0.7986  |  | this library |
| outline a little outside and inside | area at 0.65 | 0.053461  |  | this library |
| outline a little outside and inside | both holes in one piece at 0.65 | 0  |  | this library |
| stiffest bracket of the same area | area of the stiffest | 0.18255  |  | this library |
| stiffest bracket of the same area | stress of the stiffest | 1.2574  | 0.031625 | this library |
| stiffest bracket of the same area | compliance of the stiffest | 28.572  | 0.0027167 | this library |
| stiffest bracket of the same area | worst of the stiffest | 1.2574  |  | this library |
| another program | calculix difference | 1.9151e-07  |  | another program |

## Why these targets

- F1: at most 1.03. the room that the file gives
- F11: at most 1. a factor of 3; it was a constraint before the part was changed
- F2: at most 1e-09. equilibrium
- F3: at least 1.1. otherwise the limits cost nothing
- F4: at most 0.02. multipliers have to balance the gradients to two percent
- F5: at most 0.005. feasibility_tol of the file
- F6: at most 0.02. the drawing shall be the design
- F7: at most 0. one part
- F8: at least 1. mm that a cutter can leave; the filter has a radius of 2.5
- F9: at least 1. mm that a cutter can reach
- F10: at most 0.005. three points in its curved cells

## Assumed

- Plane stress, one thickness, the first hole held all around: a clamped bolt. The load is spread evenly on the edge of the second.
- The limit of 160 MPa is a number for this example, not an allowable of an alloy.
- Two loads, one after the other, that do not turn with the part.

## Open

- Buckling out of the plane, and collapse: the factor in its plane is given, and it is far from collapse.
- Machined corners and roughness: the outline is drawn as the field says, nothing smooths it.
- A mesh of the outline by another program: the cells are halved, not drawn anew.
- A robust design: the parts with the outline a little outside and inside are calculated, not optimized for.
- No bracket was made or tested: nothing here is validated.
