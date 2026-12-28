# Six parts from the load to the design

Each script takes one part through many methods of the library. The file beside it holds the numbers of the part, the
targets with their limits and reasons, what is assumed, and what is not calculated. It was written before the first run;
what had to change afterwards is said in it.

| Script | Part | Beside another program |
|---|---|---|
| `a_equipment_support.py` | angle of sheet with an instrument box: static, reduced model, random vibration, shock, life, lighter wall | CalculiX |
| `b_aeroelastic_wing.py` | composite wing that is swept forward: plies, steady air, divergence, flutter, gust, plies as a design | PanelAero |
| `c_sandwich_panel.py` | sandwich strip, layer by layer: bent, warmed on one side, shaken, pressed, wrinkled, heard | CalculiX |
| `d_rotating_component.py` | shaft with a disc: whirl cold and warm, heat, stresses of the spin, relaxation | CalculiX |
| `e_bolted_connection.py` | two plates on one bolt: tightened, pulled apart, let go, pushed aside | CalculiX |
| `f_optimized_bracket.py` | lightest bracket for two loads, drawn, meshed and calculated again, beside the stiffest one | CalculiX |

```powershell
python examples/demonstrators/c_sandwich_panel.py --reduced     # coarse, a few seconds to four minutes
python examples/demonstrators/c_sandwich_panel.py               # the full size, up to half an hour
```

The report goes to `runs/<name>/report.md`. A target is PASS, FAIL or, where a number is missing (a program that is not
installed, for one), NOT VERIFIED. What came out: [`docs/foundation_plan/demos/`](../../docs/foundation_plan/demos/README.md).

These are research demonstrations on made-up parts. Nothing was built or measured, and nothing here clears a part for
use.
