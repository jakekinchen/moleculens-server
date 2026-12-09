"""Top-level orchestrator for deterministic protein structural analysis."""

from __future__ import annotations

import time
from dataclasses import dataclass

from moleculens.compute.protein.contacts import (
    ChainInterfaceSummary,
    HydrophobicScope,
    LigandPocketSummary,
    NonCovalentContact,
    detect_contacts_and_pockets,
)
from moleculens.compute.protein.geometry import (
    BackboneHBond,
    BackboneSplineFrame,
    CameraPose,
    ResidueGeometry,
    StructureGeometry,
    Vec3,
    analyze_structure_geometry,
)
from moleculens.compute.protein.parser import (
    BfactorKind,
    ParsedChain,
    ParsedLigand,
    ParsedResidue,
    ParsedStructure,
    ProteinAnalysisError,
    StructureFormat,
    StructureHeader,
    pack_float32_b64,
    pack_uint32_b64,
    parse_protein_structure,
)

# Uppercase element symbol -> atomic number
_ATOMIC_NUMBERS: dict[str, int] = {
    "H": 1,
    "HE": 2,
    "LI": 3,
    "BE": 4,
    "B": 5,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "NE": 10,
    "NA": 11,
    "MG": 12,
    "AL": 13,
    "SI": 14,
    "P": 15,
    "S": 16,
    "CL": 17,
    "AR": 18,
    "K": 19,
    "CA": 20,
    "SC": 21,
    "TI": 22,
    "V": 23,
    "CR": 24,
    "MN": 25,
    "FE": 26,
    "CO": 27,
    "NI": 28,
    "CU": 29,
    "ZN": 30,
    "GA": 31,
    "GE": 32,
    "AS": 33,
    "SE": 34,
    "BR": 35,
    "KR": 36,
    "RB": 37,
    "SR": 38,
    "Y": 39,
    "ZR": 40,
    "NB": 41,
    "MO": 42,
    "RU": 44,
    "RH": 45,
    "PD": 46,
    "AG": 47,
    "CD": 48,
    "IN": 49,
    "SN": 50,
    "SB": 51,
    "TE": 52,
    "I": 53,
    "XE": 54,
    "CS": 55,
    "BA": 56,
    "W": 74,
    "PT": 78,
    "AU": 79,
    "HG": 80,
    "PB": 82,
    "U": 92,
}


@dataclass(frozen=True)
class PackedAtomBuffers:
    """Zero-copy little-endian binary buffers for Web TypedArrays and Swift Metal/RealityKit."""

    atom_count: int
    bond_count: int
    coords_b64: str  # gzipped <f4 [x0, y0, z0, ...]
    bfactors_b64: str  # gzipped <f4 [b0, b1, ...]
    residue_indices_b64: str  # gzipped <u4 [r0, r1, ...]
    atomic_numbers_b64: str  # gzipped <u4 [z0, z1, ...]
    serials_b64: str  # gzipped <u4 [s0, s1, ...]
    bond_indices_b64: str  # gzipped <u4 [a0, b0, a1, b1, ...]
    atom_names: tuple[str, ...]


@dataclass(frozen=True)
class ProteinAnalysisResult:
    """Complete renderer-agnostic structural analysis result."""

    source_format: StructureFormat
    parser_backend: str
    structure_sha256: str
    header: StructureHeader
    bfactor_kind: BfactorKind
    hydrogens_present: bool
    ph: float
    water_count: int
    chains: tuple[ParsedChain, ...]
    residues: tuple[ParsedResidue, ...]
    residue_geometries: tuple[ResidueGeometry, ...]
    ligands: tuple[ParsedLigand, ...]
    ligand_pockets: tuple[LigandPocketSummary, ...]
    chain_interfaces: tuple[ChainInterfaceSummary, ...]
    backbone_hbonds: tuple[BackboneHBond, ...]
    contacts: tuple[NonCovalentContact, ...]
    spline_frames: tuple[BackboneSplineFrame, ...]
    buffers: PackedAtomBuffers
    bounding_center: Vec3
    bounding_radius_angstrom: float
    default_camera: CameraPose
    compute_time_ms: float


def _pack_atom_buffers(structure: ParsedStructure) -> PackedAtomBuffers:
    coords: list[float] = []
    bfactors: list[float] = []
    res_indices: list[int] = []
    atomic_nums: list[int] = []
    serials: list[int] = []
    names: list[str] = []

    for atom in structure.atoms:
        coords.extend((atom.x, atom.y, atom.z))
        bfactors.append(atom.bfactor)
        res_indices.append(atom.residue_index)
        atomic_nums.append(_ATOMIC_NUMBERS.get(atom.element.upper(), 0))
        serials.append(max(0, atom.serial))
        names.append(atom.name)

    flat_bonds: list[int] = []
    for a, b in structure.bonds:
        flat_bonds.extend((a, b))

    return PackedAtomBuffers(
        atom_count=len(structure.atoms),
        bond_count=len(structure.bonds),
        coords_b64=pack_float32_b64(coords),
        bfactors_b64=pack_float32_b64(bfactors),
        residue_indices_b64=pack_uint32_b64(res_indices),
        atomic_numbers_b64=pack_uint32_b64(atomic_nums),
        serials_b64=pack_uint32_b64(serials),
        bond_indices_b64=pack_uint32_b64(flat_bonds),
        atom_names=tuple(names),
    )


def analyze_protein(
    structure_content: str,
    *,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    ph: float = 7.4,
    pocket_radius_angstrom: float = 5.0,
    include_waters: bool = False,
    hydrophobic_scope: HydrophobicScope = "ligand_and_interface",
    include_backbone_hbonds: bool = True,
    prefer_gemmi: bool = True,
) -> ProteinAnalysisResult:
    """Parse and analyze a PDB or mmCIF macromolecule into portable structured data."""
    if not 0.0 <= ph <= 14.0:
        raise ProteinAnalysisError("pH must be between 0.0 and 14.0", "invalid_parameters")
    if not 2.0 <= pocket_radius_angstrom <= 12.0:
        raise ProteinAnalysisError(
            "pocket_radius_angstrom must be between 2.0 and 12.0",
            "invalid_parameters",
        )
    if model_index < 0:
        raise ProteinAnalysisError("model_index must be non-negative", "invalid_parameters")

    t0 = time.monotonic()

    structure = parse_protein_structure(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        include_waters=include_waters,
        ph=ph,
        prefer_gemmi=prefer_gemmi,
    )
    geom: StructureGeometry = analyze_structure_geometry(structure)
    contacts, ligand_pockets, chain_interfaces = detect_contacts_and_pockets(
        structure,
        ph=ph,
        pocket_radius_angstrom=pocket_radius_angstrom,
        hydrophobic_scope=hydrophobic_scope,
        include_backbone_hbonds=include_backbone_hbonds,
    )
    buffers = _pack_atom_buffers(structure)
    elapsed_ms = round((time.monotonic() - t0) * 1000.0, 2)

    return ProteinAnalysisResult(
        source_format=structure.source_format,
        parser_backend=structure.parser_backend,
        structure_sha256=structure.structure_sha256,
        header=structure.header,
        bfactor_kind=structure.bfactor_kind,
        hydrogens_present=structure.hydrogens_present,
        ph=ph,
        water_count=structure.water_count,
        chains=structure.chains,
        residues=structure.residues,
        residue_geometries=geom.residue_geometries,
        ligands=structure.ligands,
        ligand_pockets=ligand_pockets,
        chain_interfaces=chain_interfaces,
        backbone_hbonds=geom.backbone_hbonds,
        contacts=contacts,
        spline_frames=geom.spline_frames,
        buffers=buffers,
        bounding_center=geom.bounding_center,
        bounding_radius_angstrom=geom.bounding_radius_angstrom,
        default_camera=geom.default_camera,
        compute_time_ms=elapsed_ms,
    )
