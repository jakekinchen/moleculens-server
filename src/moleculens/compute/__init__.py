"""Computational chemistry modules (lazy exports so slim short workers skip scikit-image)."""

from importlib import import_module
from typing import Any

_EXPORTS: dict[str, tuple[str, str]] = {
    "CubeData": ("moleculens.compute.cube_parser", "CubeData"),
    "parse_cube_file": ("moleculens.compute.cube_parser", "parse_cube_file"),
    "ElectrostaticsComputationError": (
        "moleculens.compute.electrostatics",
        "ElectrostaticsComputationError",
    ),
    "ElectrostaticsResult": ("moleculens.compute.electrostatics", "ElectrostaticsResult"),
    "run_electrostatics_computation": (
        "moleculens.compute.electrostatics",
        "run_electrostatics_computation",
    ),
    "MeshData": ("moleculens.compute.marching_cubes", "MeshData"),
    "generate_orbital_meshes": ("moleculens.compute.marching_cubes", "generate_orbital_meshes"),
    "Atom": ("moleculens.compute.sdf_parser", "Atom"),
    "SDFMolecule": ("moleculens.compute.sdf_parser", "SDFMolecule"),
    "parse_sdf": ("moleculens.compute.sdf_parser", "parse_sdf"),
    "MolecularSurfaceMesh": ("moleculens.compute.surface_mesh", "MolecularSurfaceMesh"),
    "generate_molecular_surface": (
        "moleculens.compute.surface_mesh",
        "generate_molecular_surface",
    ),
}

__all__ = list(_EXPORTS)


def __getattr__(name: str) -> Any:
    target = _EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module_name, attr_name = target
    return getattr(import_module(module_name), attr_name)
