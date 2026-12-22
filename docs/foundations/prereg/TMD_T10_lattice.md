# TMD_T10 — lattices: homogenised laws, design with infill, graded export (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/fem/homogenization_fft.py`, `core/lattice.py`, `fem/lattice.py`, `design/interp.py`
(`LatticeInterpolation`), `post/lattice.py`, YAML in `configuration/components/mechanical.py` (interpolation `lattice`,
post step `lattice_infill`); tests `tests/toporlogy/test_lattice.py`.

**What was run before this commit**: the FFT solver was compared with the direct one on two small cells (4e-15, 1e-15),
its iteration counts were looked at for all lattices on 24³ voxels, and the stiffness table (48³) was computed; it is
part of the code. The laws, the interpolation and the export were not run.

## Why

"Not provided: de-homogenisation" stood in the README, and grey material had no meaning. A printed part with a gyroid
infill gives every density one: this slice computes what it is worth and writes the part.

## Method

Eleven lattices as level sets with the relative density as the only parameter. Stiffness by periodic finite elements,
conjugate gradients preconditioned with the uniform material in Fourier space (Ladecký et al. 2023, from memory,
derived). Law ln E = a L + b L² + c L³ for the isotropic average. Export: level set for the local density.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| LT1 | random cells with contrast 1e3, 2-D and 3-D, isotropic and fully anisotropic | direct periodic solver | 1e-9 |
| LT1b | iterations on 12³ and 24³; uniform cell; refusals | — | ≤ 1.3 times; exact |
| LT2 | level 0 of gyroid, diamond, primitive; density for a given level on other points; periodicity | 1/2 by antisymmetry | 1e-3; 0.01 |
| LT3 | stiffness of three lattices | cubic symmetry | 2 % |
| LT4 | bulk modulus of every table entry | Hashin–Shtrikman upper bound | 0.1 % above |
| LT5 | gyroid sheet at 0.3, 24³ against 48³ | — | 5 % |
| LT6 | one table entry computed again | table | 1e-5 |
| LT7 | law of every lattice: fit, monotone, below Voigt | table | 5 %; 2 % |
| LT8 | interpolation: derivative, continuity, end values | differences | 1e-7 |
| LT9 | octet at the smallest density | ρ/9 for slender struts (Deshpande et al. 2001; from memory) | within 35 % |
| LT10 | graded infill of an optimised cantilever | design density per cell; one body, watertight | mean 0.03, total 0.02 |

Not in this slice: strength, buckling of walls and struts, conductivity of lattices, orthotropic elements for
anisotropic lattices, conformal cells, print rules (overhang inside the cells, powder escape).

Run: `python -m pytest tests/toporlogy/test_lattice.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t10_ilk_kosu.txt`.
