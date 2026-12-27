# What the material laws can do (generated)

Written by `python tests/toporlogy/test_material_point.py --write`: every law is called and asked ([capabilities](../../src/toporlogy/core/capabilities.py)). That it answers does not say that it answers right; that is [the conformance of the laws](prereg/SB1_conformance.md). Parameters are synthetic.

| Law | Strain | 3-D | Plane strain | Plane stress | Needs | Physical units | Memory | Energy | Dissipation | Symmetric tangent | Derivative of an update |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| SaintVenantKirchhoff | finite | yes |  | wrapped |  |  |  | yes |  | yes | tangent |
| NeoHooke | finite | yes | yes | own |  |  |  | yes |  | yes | tangent |
| MooneyRivlin | finite | yes | yes | wrapped |  | yes |  | yes |  | yes | tangent |
| Yeoh | finite | yes | yes | wrapped |  | yes |  | yes |  | yes | tangent |
| Gent | finite | yes | yes | wrapped |  | yes |  | yes |  | yes | tangent |
| ArrudaBoyce | finite | yes | yes | wrapped |  | yes |  | yes |  | yes | tangent |
| Ogden | finite | yes | yes | wrapped |  | yes |  | yes |  | yes | tangent |
| FiberTension | finite | yes | yes | wrapped |  | yes |  | yes |  | yes | tangent |
| FiniteMaxwellHencky | finite | yes | yes | wrapped | time | yes | Fv | yes | yes | yes | differences |
| FiniteJ2Hencky | finite | yes | yes | wrapped |  | yes | Fp, p | yes | yes | yes | differences |
| FinitePerzynaHencky | finite | yes | yes | wrapped | time | yes | Fp, p | yes | yes | yes | differences |
| FiniteGTNHencky | finite | yes | yes | wrapped |  | yes | Fp, p, porosity | yes | yes |  | differences |
| LinearElastic | small | yes |  | wrapped |  |  |  | yes |  | yes | tangent |
| J2Plasticity | small | yes | yes | wrapped |  |  | plastic_strain, alpha | yes | yes | yes | equations |
| PhysicalJ2 | small | yes | yes | wrapped |  | yes | plastic_strain, alpha | yes | yes | yes | equations |
| PhysicalJ2, Voce | small | yes | yes | wrapped |  | yes | plastic_strain, alpha | yes | yes | yes | equations |
| Perzyna | small | yes | yes | wrapped | time | yes | plastic_strain, alpha | yes | yes | yes | equations |
| DruckerPrager | small | yes | yes | wrapped |  | yes | plastic_strain, kappa | yes | yes | yes | equations |
| DruckerPrager, not associated | small | yes | yes | wrapped |  | yes | plastic_strain, kappa | yes | yes |  | equations |
| Chaboche | small | yes | yes | wrapped |  | yes | plastic_strain, alpha, backstress | yes | yes |  | equations |
| Hill48 | small | yes | yes | wrapped |  | yes | plastic_strain, alpha | yes | yes | yes | equations |
| IsotropicDamage | small | yes | yes | wrapped |  | yes | kappa, damage | yes | yes |  | equations |
| GTN | small | yes | yes | wrapped |  | yes | plastic_strain, alpha, porosity | yes | yes |  | differences |
| GTN, nucleation and coalescence | small | yes | yes | wrapped |  | yes | plastic_strain, alpha, porosity | yes | yes |  | differences |
| LaminateDamage | small |  |  | own |  | yes | r, force, dissipated | yes | yes |  | differences |
| NortonCreep | small | yes | yes | wrapped | time | yes | creep_strain, p_cr | yes | yes | yes | equations |
| NortonBaileyCreep | small | yes | yes | wrapped | time | yes | creep_strain, p_cr, t_load | yes | yes | yes | equations |
| CreepPlasticJ2 | small | yes | yes | wrapped | time | yes | creep_strain, p_cr, plastic_strain, alpha | yes | yes | yes | equations |
| GeneralizedMaxwell | small | yes | yes | wrapped | time | yes | strain_prev, s, p | yes | yes | yes | equations |
| AnisotropicMaxwell | small | yes | yes | wrapped | time | yes | strain_prev, s | yes | yes | yes | equations |
| AdiabaticPerzyna | small | yes | yes | wrapped | time | yes | plastic_strain, alpha, temperature, cold_work | yes | yes | yes | differences |
| ThermoElasticPoint | small | yes | yes | wrapped | time, temperature | yes |  |  |  | yes | tangent |
| CuringThermoElasticPoint | small | yes | yes | wrapped | time, temperature | yes | alpha |  |  | yes | differences |
| CrystallisingThermoElasticPoint | small | yes | yes | wrapped | time, temperature | yes | X |  |  | yes | differences |

*Plane stress*: `own`, the law is written for it; `wrapped`, through `PlaneStress(law)`. *Physical units*: parameters with a dimension; the others are laws for a modulus of one, or without a scale of their own. *Symmetric tangent*: after two steps in different directions at the size of the conformance path, where most laws flow.
