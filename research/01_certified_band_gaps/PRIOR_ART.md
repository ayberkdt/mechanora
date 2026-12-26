# What was known before

State of 26 December 2026, 20 searches and page fetches. **How far each source was read is said in the last column; nothing here was read in full.** "Snippet" means the few lines a search engine shows. Before a manuscript, the sources marked with ▲ have to be read completely.

## The finding that changes the line

| Source | What it has, as far as seen | Read |
|---|---|---|
| ▲ GitHub, OpenRSI-Foundation/physics-commons, issue #915 (about 14 December 2026), problem PC-90051 "Material-adaptive design of certified complete elastic band gaps" | names as already tried "numerical proposals, complementary-energy bounds and continuous wave-vector covers" | snippet |
| ▲ same place, #964 (about 15 December), #1727 (about 17 December), #5325 (about 23 December) | complete gaps after band 6 in **continuous three-dimensional elasticity for every real wave vector and all polarisations**, accepted by a checker with exact numbers: 27.98 %, 37.82 %, and 246/553 = 44.48 % for epoxy and tungsten carbide; the last with the method "cell-bracket" | snippet |
| ▲ same place, #916, #1082, #5324 (problem PC-90061) | one design with a guaranteed gap for a whole box of materials, 34.36 % | snippet |

So a certified complete band gap of an **elastic continuum** exists, by days. The first searches for this line (26 December, before noon) had not found it, and a message to the owner said so; that was wrong. The repository could not be read here: the fetch service was at its limit for github.com, and attaching the repository was not permitted to the assistant. *Consequence:* no claim to be the first; the claims of [README.md](README.md) are to be checked against this source before anything is written for a journal.

## Proofs of gaps

| Source | What it has | Read |
|---|---|---|
| Hoang, Plum, Wieners, ZAMP 2009, doi 10.1007/s00033-008-8021-2 (preprint KIT 08/05) | scalar waves −(1/ε)Δ in the plane: eigenvalue enclosures at 95 wave vectors by Goerisch's method and a homotopy, perturbation of first order between them, interval arithmetic (C-XSC); the interval (18.2, 18.25) between the third and fourth band, where 17.26 and 19.19 were computed; 12 290 unknowns, 52 hours | two summaries of the preprint made by a tool |
| Behnke, Hoang, Plum, 3-D photonic crystals (slides of SCAN 2008) | the same programme for Maxwell's equations | title and first slides |
| ▲ arXiv 2611.32789 (November 2026), "Packing the Bragg sphere" | photonic crystals in space: cubes of wave vectors decided by a speed limit or by a bound of second order from the eigenvectors with the worst corner; for a plane-wave model, without interval arithmetic, the discretisation extrapolated; 156 419 cubes, 8.2 h on 32 cores | summary and snippets |
| arXiv 2611.04925 (November 2026), gaps of oscillating metamaterials | the Neumann problem of a cell bounds the Bloch spectrum from below for all wave vectors | snippet |
| Giani, Graham, Numer. Math. 121 (2012) 31 | adaptive finite elements for band gaps with a posteriori error estimates | title and abstract |

The test of a box in DY20 of this library has the same structure as that of arXiv 2611.32789 and was derived without knowing it.

## Lower bounds of eigenvalues

| Source | What it has | Read |
|---|---|---|
| ▲ Carstensen, Ern, Puttkammer, Numer. Math. 149 (2021), doi 10.1007/s00211-021-01228-1; Carstensen, Gräßle, Tran, arXiv 2404.01228 | a modified hybrid high-order method whose eigenvalues *are* lower bounds, of higher order, for elliptic operators; a condition on the mesh size; constants discussed | abstracts |
| ▲ Tran, arXiv 2406.06244; Gallistl, arXiv 2401.04519; Zhang, Zhang, Yang, Mathematics 8 (2020) 1252 | lower bounds for eigenvalues of elasticity with hybrid high-order, mixed and Crouzeix–Raviart elements | titles, abstracts |
| Liu, Oishi, SIAM J. Numer. Anal. 51 (2013) 1634 | verified eigenvalues of the Laplacian with interval arithmetic and the theorem of Prager and Synge | title page |

The bounding element of this line belongs to this family. Its closest relatives are the direct bounds of higher order. What may be its own: the condition is an inequality on one pixel for a given s and the statement is a count of negative pivots (Theorem 1); the stiffness is the complementary energy, so that any lifting serves; both constants come from the element itself by similarity; contrast enters only through one number per pixel. None of this has been compared with the papers above.

## Which wave vectors

| Source | What it has | Read |
|---|---|---|
| Maurin et al., Int. J. Solids Struct. (17 plane groups) | statistics of porous phononic crystals: how often the contour of the irreducible zone misses the extrema, and by how much | abstract, snippet |
| Men et al., arXiv 1405.4350; the report LLNL-JRNL-829781 | optimise on the boundary of the zone, look at the whole zone afterwards | snippets |
| arXiv 2610.31999, 2605.26435 and most work on the design of phononic crystals | gaps on the boundary of the irreducible zone | snippets |
| Wang, Craster, Li, arXiv 2406.10523; Manucci, Mengi, Guglielmi, arXiv 2409.05791; Manucci, Stamm, Zeng, arXiv 2504.02672; Sirković, Kressner, SIAM J. Matrix Anal. Appl. 37 (2016) | adaptive sampling of band functions; certified reduced models of the smallest eigenvalue over a continuum of parameters | abstracts |

A search for band gap design with wave vectors added during the optimisation (semi-infinite programming, exchange) found none; one search proves little.

## Lines 2 and 3

Listed in `../02_certified_peaks/README.md` and `../03_imperfect_collapse/README.md`.
