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
    "AlignmentResult": ("moleculens.compute.protein", "AlignmentResult"),
    "MutationPreviewResult": ("moleculens.compute.protein", "MutationPreviewResult"),
    "PocketDetectionResult": ("moleculens.compute.protein", "PocketDetectionResult"),
    "ProteinAnalysisError": ("moleculens.compute.protein", "ProteinAnalysisError"),
    "ProteinAnalysisResult": ("moleculens.compute.protein", "ProteinAnalysisResult"),
    "ProteinAnnotationResult": ("moleculens.compute.protein", "ProteinAnnotationResult"),
    "ProteinElectrostaticsResult": ("moleculens.compute.protein", "ProteinElectrostaticsResult"),
    "ProteinRibbonMeshResult": ("moleculens.compute.protein", "ProteinRibbonMeshResult"),
    "QMZoomExtraction": ("moleculens.compute.protein", "QMZoomExtraction"),
    "ResolvedStory": ("moleculens.compute.protein", "ResolvedStory"),
    "align_protein_structures": ("moleculens.compute.protein", "align_protein_structures"),
    "analyze_protein": ("moleculens.compute.protein", "analyze_protein"),
    "compute_protein_electrostatics": (
        "moleculens.compute.protein",
        "compute_protein_electrostatics",
    ),
    "detect_protein_pockets": ("moleculens.compute.protein", "detect_protein_pockets"),
    "extract_qm_zoom_subsystem": ("moleculens.compute.protein", "extract_qm_zoom_subsystem"),
    "fetch_protein_annotations": ("moleculens.compute.protein", "fetch_protein_annotations"),
    "generate_protein_ribbon_mesh": (
        "moleculens.compute.protein",
        "generate_protein_ribbon_mesh",
    ),
    "get_guided_story": ("moleculens.compute.protein", "get_guided_story"),
    "list_guided_stories": ("moleculens.compute.protein", "list_guided_stories"),
    "preview_point_mutation": ("moleculens.compute.protein", "preview_point_mutation"),
    "resolve_story_for_structure": ("moleculens.compute.protein", "resolve_story_for_structure"),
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
