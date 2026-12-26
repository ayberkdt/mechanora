"""General-mesh finite elements: reference elements, quadrature, isoparametric mapping with a signed detJ check,
unstructured meshes with physical tags and boundary facets, sparse assembly with a reusable pattern, essential/natural
boundary conditions with reactions and a support-rank check, and a mixed u-p (Taylor–Hood) formulation for nearly
incompressible material.

**From a part to its stresses.** A mesh comes from a drawing (:func:`mesh_outline`), is pushed up or turned into a
solid (:func:`extrude`, :func:`revolve`), fills a shape (:func:`tetrahedra`) or is read from a file
(:func:`read_mesh`). :class:`ElasticModel` holds, joins and loads it, :class:`HeatModel` finds its temperatures,
:func:`recover_stress`, :func:`estimate_error` and :func:`adapt` say how good the stresses are and make the mesh finer
where it matters::

    mesh = mesh_outline(outline, size=2.0)                                          # toporlogy.core.drawing.Outline
    m = ElasticModel(mesh, Elastic(E=210e3, nu=0.3), thickness=5.0).fix("left").traction("right", [100.0, 0.0])
    s = m.solve()
    print(recover_stress(s).largest(), estimate_error(s).relative)

The same from a YAML file: ``python -m toporlogy analyse`` (:mod:`toporlogy.configuration.analysis`).

Separate from the regular-grid fast path (:mod:`toporlogy.fem.elastic`); :meth:`Mesh.from_domain` turns a
:class:`~toporlogy.core.domain.Domain` into a Q4 / H8 mesh with the same DOF numbers. Records:
``docs/olcumler/fem_genel_onkayit.md`` and ``fem_genel.md`` (elements), ``docs/foundations/prereg/GA1`` to ``GA11``
(files, meshes, boundary conditions, errors, solver, heat).
"""
from __future__ import annotations

from toporlogy.fem.mesh.files import read_mesh, write_mesh
from toporlogy.fem.mesh.heat_model import HeatModel, HeatSolution
from toporlogy.fem.mesh.kernels import DegenerateElementError, InvertedElementError
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle, straighten
from toporlogy.fem.mesh.mixed import MixedElasticity
from toporlogy.fem.mesh.model import Elastic, ElasticModel, ModelSolution
from toporlogy.fem.mesh.planar import SizeField, mesh_outline
from toporlogy.fem.mesh.problem import Dirichlet, ElasticProblem, HeatProblem, UnsupportedBoundaryCondition
from toporlogy.fem.mesh.recovery import adapt, estimate_error, recover_stress
from toporlogy.fem.mesh.reference import ELEMENTS, get
from toporlogy.fem.mesh.solid import extrude, joined, revolve
from toporlogy.fem.mesh.stuffing import tetrahedra

__all__ = ["Mesh", "rectangle", "box", "perturb", "straighten", "read_mesh", "write_mesh", "mesh_outline", "SizeField",
           "extrude", "revolve", "joined", "tetrahedra", "Elastic", "ElasticModel", "ModelSolution", "HeatModel",
           "HeatSolution", "recover_stress", "estimate_error", "adapt", "ElasticProblem", "HeatProblem", "Dirichlet",
           "MixedElasticity", "InvertedElementError", "DegenerateElementError", "UnsupportedBoundaryCondition",
           "ELEMENTS", "get"]
