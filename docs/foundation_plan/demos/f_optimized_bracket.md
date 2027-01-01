# F. Lightest bracket for two loads, drawn, meshed and calculated again

Verdict: **FAIL** · the full size · frozen numbers `98d1cf7d803292a6` · python 3.13.18, numpy 2.5.3, scipy 1.17.1

A research demonstration on a synthetic part. No number below was measured on this part, and nothing here clears it for use.

| | Target | Found | Beside or limit | By | Off | Verdict |
|---|---|---|---|---|---|---|
| F1 | every limit on the part, its cells halved until nothing changes by 3 percent: worst value over its limit | 0.87416  | at most 1.03 |  |  | PASS |
| F11 | one over the load factor at which the part buckles in its plane, over one third | 0.10485  | at most 1 |  |  | PASS |
| F2 | loads against reactions on the part | 1.3047e-12  | at most 1e-09 |  |  | PASS |
| F3 | the stiffest bracket of the same area: worst value over the same limits | 1.8379  | at least 1.1 |  |  | PASS |
| F4 | conditions of first order that the last design misses, whatever its last step was | 0.80781  | at most 0.02 |  |  | FAIL |
| F5 | largest limit that the densities themselves miss | 0  | at most 0.005 |  |  | PASS |
| F6 | cells with densities between, away from the outline | 0.00094843  | at most 0.02 |  |  | PASS |
| F7 | pieces that are not joined to the part | 0  | at most 0 |  |  | PASS |
| F8 | thinnest wall of the part | 1.1308 mm | at least 1 |  |  | PASS |
| F9 | narrowest gap of the part | 0.2827 mm | at least 1 |  |  | FAIL |
| F10 | displacements of the part in CalculiX on the same mesh: largest difference over the largest | 2.0715e-07  | at most 0.005 |  |  | PASS |

## Numbers

| Stage | Number | Value | Error | By |
|---|---|---|---|---|
| lightest design and its part | cells | 8382  |  | this library |
| lightest design and its part | round 1: worst on the part | 2.1672  |  | this library |
| lightest design and its part | round 1: area | 0.17288  |  | this library |
| lightest design and its part | round 2: worst on the part | 1.164  |  | this library |
| lightest design and its part | round 2: area | 0.18098  |  | this library |
| lightest design and its part | round 3: worst on the part | 1.4493  |  | this library |
| lightest design and its part | round 3: area | 0.18118  |  | this library |
| lightest design and its part | round 4: worst on the part | 1.2934  |  | this library |
| lightest design and its part | round 4: area | 0.18218  |  | this library |
| lightest design and its part | round 5: worst on the part | 0.87416  |  | this library |
| lightest design and its part | round 5: area | 0.19581  |  | this library |
| lightest design and its part | area | 0.19581  |  | this library |
| lightest design and its part | worst on the part | 0.87416  |  | this library |
| lightest design and its part | stress on the part | 0.86192  | 0.012241 | this library |
| lightest design and its part | stress of the densities | 0.9934  |  | this library |
| lightest design and its part | compliance on the part | 27.387  | 0.013704 | this library |
| lightest design and its part | compliance of the densities | 33.816  |  | this library |
| lightest design and its part | optimality | 0.80781  |  | this library |
| lightest design and its part | violation | 0  |  | this library |
| lightest design and its part | grey inside | 0.00094843  |  | this library |
| lightest design and its part | loose pieces | 0  |  | this library |
| the part by itself | cells of the part | 3297  |  | this library |
| the part by itself | buckling on the part | 0.10485  |  | this library |
| the part by itself | reaction error | 1.3047e-12  |  | this library |
| the part by itself | thinnest wall | 1.1308 mm |  | this library |
| the part by itself | narrowest gap | 0.2827 mm |  | this library |
| outline a little outside and inside | area at 0.35 | 0.24444  |  | this library |
| outline a little outside and inside | both holes in one piece at 0.35 | 1  |  | this library |
| outline a little outside and inside | worst at 0.35 | 0.81144  |  | this library |
| outline a little outside and inside | area at 0.65 | 0.067644  |  | this library |
| outline a little outside and inside | both holes in one piece at 0.65 | 0  |  | this library |
| stiffest bracket of the same area | area of the stiffest | 0.19563  |  | this library |
| stiffest bracket of the same area | stress of the stiffest | 1.8379  | 0.40563 | this library |
| stiffest bracket of the same area | compliance of the stiffest | 25.307  | 0.003622 | this library |
| stiffest bracket of the same area | worst of the stiffest | 1.8379  |  | this library |
| another program | calculix difference | 2.0715e-07  |  | another program |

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
