# FD_D02 — parts reduced one by one and put together

Task D02 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Base commit: that of [D01](FD_D01_common_dynamics.md). Limits below were written before the first run of the tests.

**Need.** A small model of a frequency response with a bound existed for one body. The plan asks for parts that are reduced one by one (Guyan, Craig and Bampton), kept, joined through interfaces whose meshes do not fit, and told how wrong the result is.

**Method.** `fem/component_modes.py`: constraint modes, modes with the boundary held, static answers to given loads; `join` through links u_to = T u_from; the result is a `StructuralModel`, so that everything of D01 works on it. What was left out is K-orthogonal to what was kept. The Schur complement of the whole problem onto the small one gives the k-th frequency two-sided bounds from small matrices alone (proof in the module notes, derived here).

**Sources.** Craig and Bampton 1968, Guyan 1965 (from memory, not read). Elssel and Voss 2006 (abstract only, looked up today): a rational problem of the size of the projected one leads to an a priori bound. With R ≤ M_V/λ_c the bound used here becomes (θ − λ)/λ ≤ θ/(λ_c − θ), without R.

**Known before this commit.** A bar of two blocks whose meshes do not fit, 1680 unknowns: with 0, 5, 10, 20, 40 modes for each part the twelve lowest frequencies were too high by up to 1132, 26, 0.33, 0.03, 0.004 %; the lower bounds held and were closer to the truth than the values themselves. No test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| CB1 | static answers to forces on the interface and to given loads inside, two parts whose meshes do not fit, 0 modes, against the whole | 1e-9 | exact, whatever is kept |
| CB2 | a free part whose boundary moves as a rigid body: the inside follows; two free parts joined: six motions without strain; mass, centre and inertia of the whole | 1e-9 | constraint modes hold rigid motions |
| CB3 | bounds: H8 on H8, T10 on T10, three parts in a row, 0 to 20 modes for each part: every frequency of the whole lies between them, as far as the cutoff | within 1e-8 of it | rounding of both |
| CB4 | all modes below twice the band kept: frequencies in the band; response at 60 frequencies in the band over its largest; how much of the difference the estimate tells | 2 %; 2 %; 0.8 to 1.25 where the response changes by 0.01 to 10 % | the plan; first order |
| CB5 | free beam of two halves with 6 modes each against cos x cosh x = 1, four frequencies | 0.2 % | the same as VR1 |
| CB6 | plate of thin cells on four legs (frames), feet held, ends of the legs fastened to patches: ten frequencies against the whole | 2 % | the plan |
| CB7 | a part reduced once and used at two places against parts reduced one by one | 1e-9 | the same matrices |
| CB8 | two parts with loss factors 0.005 and 0.1: response against the direct solution of the whole | 2 % of the largest | the plan |
| CB9 | across the interface: motions u_to = T u_from; forces of both parts on it | 1e-9; 1e-6 of the forces | T; the small model is in balance for its own motions, the whole one is not exactly |
| CB10 | the a priori form (θ − λ)/λ ≤ θ/(λ_c − θ) for all of CB3 | holds | the proof |
| CB11 | what is refused | — | — |

**Falsifiers.** One frequency outside its bounds by more than 1e-6: the proof or the code is wrong.

**What the tests can show.** The bounds are about the discrete whole; the error of the meshes is another matter. No measured assembly.

**Not here.** Free-interface modes; reduction of the interface itself; parts that turn far; contact between parts.

## Result

First run (`docs/olcumler/fd_d02_ilk_kosu.txt`): 19 passed, 2 failed. No limit was changed.

**Missed: the rule of thumb.** CB4 and CB8 keep all modes up to twice the band, the usual choice. That gives the fifth frequency 3.2 % too high and a response that is off by 13 % of its largest value (loss factor 0.02), 3.6 % with the two dampings of CB8. Both stay as strict xfails.

**Added after the first run.** `synthesis(band=…, error=…)` looks for the modes that *prove* what is asked, by the bounds. It ends at 70 instead of 49 unknowns in CB4: frequencies within 7.5e-5 (asked 2e-4), response within 3.8e-4 of the largest. What does not depend on the kept modes is now calculated once for each part and not in every round, and static answers are solved for in blocks.

| ID | Measured | Verdict |
|---|---|---|
| CB1 | 4e-11, 47 unknowns for 1008 | met |
| CB2 | 6e-11; rigid motions below 5e-3 Hz with a first frequency of 1395 Hz; mass, centre, inertia within the limits | met |
| CB3 | every frequency of the whole between its bounds, twelve cases with twelve frequencies. With 8 modes for each part the values are at most 1.4 % too high and the lower bounds much closer, 0.0000 to 0.07 % | met |
| CB4 | frequencies 3.2 %, response 12.8 % | **missed** |
| CB4 | the estimate tells 0.96 to 1.14 of the difference | met |
| CB4b | 7.5e-5 and 3.8e-4 | met (after the first run) |
| CB5 | at most 0.093 %, 18 unknowns | met |
| CB6 | 4.7e-5 to 6e-5 and below for ten frequencies, 40 unknowns for 1206 | met |
| CB7 | the same digits | met |
| CB8 | 3.6 % with twice the band | **missed**; 2.6e-5 with a proof |
| CB9 | 7e-11 | met |
| CB10 | holds in all twelve cases | met |
| CB11 | as said | met |

**Falsifiers.** None spoke.

**Cost** (three blocks of H8 in a row, 16 056 unknowns, one thread of a virtual Xeon at 2.3 GHz, NumPy 2.5, float64, process time, at most 1.5 GB): 40 direct responses of the whole 35 s; three parts reduced with the search for the proof 14.5 s, of which one reduction 7.2 s, and then 0.9 s for ten frequencies with bounds and the same 40 responses, which are 5.7e-4 of the largest off. 490 unknowns, 3.0 % of the whole. For natural frequencies alone the detour does not pay: the whole gives twelve in 2.2 s.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_component_modes.py::test_cb4_the_band` | finding | `test_component_modes.py::test_cb4c_all_modes_up_to_twice_the_band_prove_nothing`<br>`test_component_modes.py::test_cb4b_a_band_with_a_proof` |
| `test_component_modes.py::test_cb8_two_dampings[twice]` | finding | `test_component_modes.py::test_cb8_two_dampings[twice the band]`, `[proven]` |
<!-- /vv_kapanan -->
