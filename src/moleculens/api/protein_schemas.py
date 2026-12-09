"""Strict OpenAPI 3.1 / Swift-Codable Pydantic v2 schemas for protein analysis.

All models avoid untyped dict/tuple bags so ``swift-openapi-generator`` and
TypeScript codegen produce idiomatic structs and enums directly from FastAPI.
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

from moleculens.api.schemas import ElectrostaticsJobResponse, JobResponse
from moleculens.compute.protein.alignment import AlignmentResult
from moleculens.compute.protein.analyzer import ProteinAnalysisResult
from moleculens.compute.protein.annotations import (
    AnnotationFeatureKind,
    IdentifierKind,
    ProteinAnnotationResult,
    SourceFetchStatus,
)
from moleculens.compute.protein.constants import ChemClass, IonizableKind
from moleculens.compute.protein.contacts import ContactKind, ContactSubkind, HydrophobicScope
from moleculens.compute.protein.electrostatics import ProteinElectrostaticsResult
from moleculens.compute.protein.geometry import (
    BackboneHBondKind,
    CameraPose,
    RamachandranRegion,
    SecondaryStructure,
    Vec3,
)
from moleculens.compute.protein.mesh_utils import ExtractedMesh, MeshBackend
from moleculens.compute.protein.mutations import MutationPreviewResult
from moleculens.compute.protein.parser import BfactorKind, EntityKind, StructureFormat
from moleculens.compute.protein.pockets import PocketDetectionResult
from moleculens.compute.protein.qm_zoom import (
    QMZoomAtomOrigin,
    QMZoomExtraction,
    QMZoomResidueScope,
    QMZoomTargetKind,
)
from moleculens.compute.protein.ribbon_mesh import ProteinRibbonMeshResult
from moleculens.compute.protein.stories import (
    GuidedStory,
    GuidedStoryStep,
    ResidueSelector,
    ResolvedStory,
    SelectorRole,
    StoryColorLens,
    StoryDifficulty,
    StoryMode,
)


class Vec3Model(BaseModel):
    """3D vector or coordinate in Angstroms (native to 3Dmol.js and Swift SIMD3)."""

    x: float
    y: float
    z: float


class CameraPoseModel(BaseModel):
    """Renderer-agnostic perspective camera bookmark in Angstrom world space."""

    model_config = ConfigDict(populate_by_name=True)

    eye: Vec3Model
    target: Vec3Model
    up: Vec3Model
    fov_deg: float = Field(default=45.0, alias="fovDeg", gt=5.0, lt=150.0)


class ProteinAnalyzeRequest(BaseModel):
    """Request payload for deterministic macromolecule analysis."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
        description="Raw PDB or mmCIF text content (up to 25 MB).",
    )
    format_hint: Literal["pdb", "mmcif"] | None = Field(
        default=None,
        alias="formatHint",
        description="Optional explicit structure format; auto-detected when omitted.",
    )
    model_index: int = Field(
        default=0,
        ge=0,
        le=999,
        alias="modelIndex",
        description="0-based model index for multi-model NMR/ensemble files.",
    )
    assembly_id: str | None = Field(
        default=None,
        max_length=32,
        alias="assemblyId",
        description="Optional biological assembly ID (requires gemmi on server).",
    )
    ph: float = Field(
        default=7.4,
        ge=0.0,
        le=14.0,
        description="Reference pH used for residue protonation and salt-bridge evaluation.",
    )
    pocket_radius_angstrom: float = Field(
        default=5.0,
        ge=2.0,
        le=12.0,
        alias="pocketRadiusAngstrom",
        description="Radius around ligands/ions for pocket-lining residue detection.",
    )
    include_waters: bool = Field(
        default=False,
        alias="includeWaters",
        description="Include crystallographic water molecules in output and contacts.",
    )
    hydrophobic_scope: HydrophobicScope = Field(
        default="ligand_and_interface",
        alias="hydrophobicScope",
        description="Scope for hydrophobic C...C contact reporting.",
    )
    include_backbone_hbonds: bool = Field(
        default=True,
        alias="includeBackboneHbonds",
        description="Include backbone-backbone hydrogen bonds in the general contacts list.",
    )


class StructureHeaderResponse(BaseModel):
    """Normalized structural metadata parsed from file headers."""

    model_config = ConfigDict(populate_by_name=True)

    entry_id: str | None = Field(default=None, alias="entryId")
    title: str | None = None
    experimental_method: str | None = Field(default=None, alias="experimentalMethod")
    resolution_angstrom: float | None = Field(default=None, alias="resolutionAngstrom")
    is_alphafold: bool = Field(alias="isAlphafold")
    assembly_ids: list[str] = Field(default_factory=list, alias="assemblyIds")
    applied_assembly_id: str | None = Field(default=None, alias="appliedAssemblyId")


class ProteinChainResponse(BaseModel):
    """Canonical 0-indexed chain summary."""

    model_config = ConfigDict(populate_by_name=True)

    index: int = Field(ge=0)
    chain_id: str = Field(alias="chainId")
    entity_kind: EntityKind = Field(alias="entityKind")
    polymer_residue_indices: list[int] = Field(alias="polymerResidueIndices")
    ligand_residue_indices: list[int] = Field(alias="ligandResidueIndices")
    sequence: str
    atom_count: int = Field(ge=0, alias="atomCount")


class ProteinResidueResponse(BaseModel):
    """Canonical 0-indexed residue with biochem chemistry & backbone geometry."""

    model_config = ConfigDict(populate_by_name=True)

    index: int = Field(ge=0)
    chain_index: int = Field(ge=0, alias="chainIndex")
    chain_id: str = Field(alias="chainId")
    res_seq: int = Field(alias="resSeq")
    ins_code: str = Field(alias="insCode")
    res_name: str = Field(alias="resName")
    one_letter: str = Field(alias="oneLetter")
    entity_kind: EntityKind = Field(alias="entityKind")
    chem_class: ChemClass = Field(alias="chemClass")
    functional_group: str = Field(alias="functionalGroup")
    hydropathy: float | None = None
    pka_sidechain: float | None = Field(default=None, alias="pkaSidechain")
    ionizable_kind: IonizableKind = Field(alias="ionizableKind")
    charge_at_ph: float = Field(alias="chargeAtPh")
    mean_bfactor: float = Field(alias="meanBfactor")
    secondary_structure: SecondaryStructure = Field(alias="secondaryStructure")
    phi_deg: float | None = Field(default=None, alias="phiDeg")
    psi_deg: float | None = Field(default=None, alias="psiDeg")
    omega_deg: float | None = Field(default=None, alias="omegaDeg")
    is_cis_peptide: bool = Field(alias="isCisPeptide")
    ramachandran_region: RamachandranRegion = Field(alias="ramachandranRegion")
    atom_start_index: int = Field(ge=0, alias="atomStartIndex")
    atom_count: int = Field(ge=0, alias="atomCount")


class ProteinLigandResponse(BaseModel):
    """Non-polymer ligand or ion entry with centroid and binding pocket summary."""

    model_config = ConfigDict(populate_by_name=True)

    index: int = Field(ge=0)
    residue_index: int = Field(ge=0, alias="residueIndex")
    chain_index: int = Field(ge=0, alias="chainIndex")
    chain_id: str = Field(alias="chainId")
    res_seq: int = Field(alias="resSeq")
    ins_code: str = Field(alias="insCode")
    res_name: str = Field(alias="resName")
    is_ion: bool = Field(alias="isIon")
    heavy_atom_count: int = Field(ge=0, alias="heavyAtomCount")
    atom_indices: list[int] = Field(alias="atomIndices")
    centroid: Vec3Model
    pocket_radius_angstrom: float = Field(alias="pocketRadiusAngstrom")
    lining_residue_indices: list[int] = Field(alias="liningResidueIndices")
    lining_atom_indices: list[int] = Field(alias="liningAtomIndices")
    contact_ids: list[str] = Field(alias="contactIds")
    focus_camera: CameraPoseModel = Field(alias="focusCamera")


class ChainInterfaceResponse(BaseModel):
    """Inter-chain contact interface summary."""

    model_config = ConfigDict(populate_by_name=True)

    chain_a_index: int = Field(ge=0, alias="chainAIndex")
    chain_b_index: int = Field(ge=0, alias="chainBIndex")
    chain_a_residue_indices: list[int] = Field(alias="chainAResidueIndices")
    chain_b_residue_indices: list[int] = Field(alias="chainBResidueIndices")
    atom_pair_count: int = Field(ge=0, alias="atomPairCount")


class BackboneHBondResponse(BaseModel):
    """Kabsch-Sander backbone H-bond ladder entry for secondary structure pedagogy."""

    model_config = ConfigDict(populate_by_name=True)

    donor_residue_index: int = Field(ge=0, alias="donorResidueIndex")
    acceptor_residue_index: int = Field(ge=0, alias="acceptorResidueIndex")
    donor_atom_index: int = Field(ge=0, alias="donorAtomIndex")
    acceptor_atom_index: int = Field(ge=0, alias="acceptorAtomIndex")
    point_donor: Vec3Model = Field(alias="pointDonor")
    point_acceptor: Vec3Model = Field(alias="pointAcceptor")
    distance_no_angstrom: float = Field(alias="distanceNoAngstrom")
    energy_kcal_mol: float = Field(alias="energyKcalMol")
    kind: BackboneHBondKind


class NonCovalentContactResponse(BaseModel):
    """Explicitly positioned interaction for both 3Dmol.js and native Swift Metal."""

    model_config = ConfigDict(populate_by_name=True)

    id: str
    kind: ContactKind
    subkind: ContactSubkind
    residue_a_index: int = Field(ge=0, alias="residueAIndex")
    residue_b_index: int = Field(ge=0, alias="residueBIndex")
    atom_a_index: int | None = Field(default=None, ge=0, alias="atomAIndex")
    atom_b_index: int | None = Field(default=None, ge=0, alias="atomBIndex")
    point_a: Vec3Model = Field(alias="pointA")
    point_b: Vec3Model = Field(alias="pointB")
    distance_angstrom: float = Field(ge=0.0, alias="distanceAngstrom")
    angle_deg: float | None = Field(default=None, alias="angleDeg")
    used_explicit_hydrogens: bool = Field(alias="usedExplicitHydrogens")


class BackboneSplineFrameResponse(BaseModel):
    """Per-residue orthonormal frame for native Metal/RealityKit ribbon sweeping."""

    model_config = ConfigDict(populate_by_name=True)

    residue_index: int = Field(ge=0, alias="residueIndex")
    chain_index: int = Field(ge=0, alias="chainIndex")
    segment_index: int = Field(ge=0, alias="segmentIndex")
    secondary_structure: SecondaryStructure = Field(alias="secondaryStructure")
    ca_coord: Vec3Model = Field(alias="caCoord")
    tangent: Vec3Model
    normal: Vec3Model
    binormal: Vec3Model


class PackedAtomBuffersResponse(BaseModel):
    """Gzipped little-endian Float32/UInt32 buffers for zero-copy JS and Swift GPU loads."""

    model_config = ConfigDict(populate_by_name=True)

    atom_count: int = Field(ge=0, alias="atomCount")
    bond_count: int = Field(ge=0, alias="bondCount")
    coords: str = Field(description="Base64 gzipped <f4 Float32Array [x0,y0,z0,...] in Angstroms.")
    bfactors: str = Field(description="Base64 gzipped <f4 Float32Array [b0,b1,...].")
    residue_indices: str = Field(
        alias="residueIndices",
        description="Base64 gzipped <u4 Uint32Array mapping each atom to residueIndex.",
    )
    atomic_numbers: str = Field(
        alias="atomicNumbers",
        description="Base64 gzipped <u4 Uint32Array of atomic numbers.",
    )
    serials: str = Field(description="Base64 gzipped <u4 Uint32Array of source atom serials.")
    bond_indices: str = Field(
        alias="bondIndices",
        description="Base64 gzipped <u4 Uint32Array of flat covalent bond pairs [a0,b0,...].",
    )
    atom_names: list[str] = Field(alias="atomNames")


class ProteinAnalyzeMetaResponse(BaseModel):
    """Provenance and summary metadata for a protein analysis result."""

    model_config = ConfigDict(populate_by_name=True)

    source_format: StructureFormat = Field(alias="sourceFormat")
    parser_backend: Literal["gemmi", "stdlib"] = Field(alias="parserBackend")
    structure_sha256: str = Field(alias="structureSha256")
    bfactor_kind: BfactorKind = Field(alias="bfactorKind")
    hydrogens_present: bool = Field(alias="hydrogensPresent")
    ph: float
    water_count: int = Field(ge=0, alias="waterCount")
    compute_time_ms: float = Field(ge=0.0, alias="computeTimeMs")


class ProteinAnalyzeResponse(BaseModel):
    """Renderer-agnostic macromolecule analysis payload for Web and Swift clients."""

    model_config = ConfigDict(populate_by_name=True)

    header: StructureHeaderResponse
    meta: ProteinAnalyzeMetaResponse
    bounding_center: Vec3Model = Field(alias="boundingCenter")
    bounding_radius_angstrom: float = Field(ge=0.0, alias="boundingRadiusAngstrom")
    default_camera: CameraPoseModel = Field(alias="defaultCamera")
    chains: list[ProteinChainResponse]
    residues: list[ProteinResidueResponse]
    ligands: list[ProteinLigandResponse]
    chain_interfaces: list[ChainInterfaceResponse] = Field(alias="chainInterfaces")
    backbone_hbonds: list[BackboneHBondResponse] = Field(alias="backboneHbonds")
    contacts: list[NonCovalentContactResponse]
    spline_frames: list[BackboneSplineFrameResponse] = Field(alias="splineFrames")
    buffers: PackedAtomBuffersResponse


def _vec3(v: Vec3) -> Vec3Model:
    return Vec3Model(x=v[0], y=v[1], z=v[2])


def _camera(pose: CameraPose) -> CameraPoseModel:
    return CameraPoseModel(
        eye=_vec3(pose.eye),
        target=_vec3(pose.target),
        up=_vec3(pose.up),
        fovDeg=pose.fov_deg,
    )


def to_protein_analyze_response(result: ProteinAnalysisResult) -> ProteinAnalyzeResponse:
    """Convert domain ``ProteinAnalysisResult`` into the strict API response model."""
    pocket_by_lig = {p.ligand_index: p for p in result.ligand_pockets}
    geom_by_res = {g.residue_index: g for g in result.residue_geometries}

    residues_out: list[ProteinResidueResponse] = []
    for res in result.residues:
        g = geom_by_res[res.index]
        start_idx = res.atom_indices[0] if res.atom_indices else 0
        residues_out.append(
            ProteinResidueResponse(
                index=res.index,
                chainIndex=res.chain_index,
                chainId=res.chain_id,
                resSeq=res.res_seq,
                insCode=res.ins_code,
                resName=res.res_name,
                oneLetter=res.one_letter,
                entityKind=res.entity_kind,
                chemClass=res.chem_class,
                functionalGroup=res.functional_group,
                hydropathy=res.hydropathy,
                pkaSidechain=res.pka_sidechain,
                ionizableKind=res.ionizable_kind,
                chargeAtPh=res.charge_at_ph,
                meanBfactor=res.mean_bfactor,
                secondaryStructure=g.secondary_structure,
                phiDeg=g.phi_deg,
                psiDeg=g.psi_deg,
                omegaDeg=g.omega_deg,
                isCisPeptide=g.is_cis_peptide,
                ramachandranRegion=g.ramachandran_region,
                atomStartIndex=start_idx,
                atomCount=len(res.atom_indices),
            )
        )

    ligands_out: list[ProteinLigandResponse] = []
    for lig in result.ligands:
        pocket = pocket_by_lig[lig.index]
        ligands_out.append(
            ProteinLigandResponse(
                index=lig.index,
                residueIndex=lig.residue_index,
                chainIndex=lig.chain_index,
                chainId=lig.chain_id,
                resSeq=lig.res_seq,
                insCode=lig.ins_code,
                resName=lig.res_name,
                isIon=lig.is_ion,
                heavyAtomCount=lig.heavy_atom_count,
                atomIndices=list(lig.atom_indices),
                centroid=_vec3(lig.centroid),
                pocketRadiusAngstrom=pocket.pocket_radius_angstrom,
                liningResidueIndices=list(pocket.lining_residue_indices),
                liningAtomIndices=list(pocket.lining_atom_indices),
                contactIds=list(pocket.contact_ids),
                focusCamera=_camera(pocket.focus_camera),
            )
        )

    return ProteinAnalyzeResponse(
        header=StructureHeaderResponse(
            entryId=result.header.entry_id,
            title=result.header.title,
            experimentalMethod=result.header.experimental_method,
            resolutionAngstrom=result.header.resolution_angstrom,
            isAlphafold=result.header.is_alphafold,
            assemblyIds=list(result.header.assembly_ids),
            appliedAssemblyId=result.header.applied_assembly_id,
        ),
        meta=ProteinAnalyzeMetaResponse(
            sourceFormat=result.source_format,
            parserBackend=result.parser_backend,  # type: ignore[arg-type]
            structureSha256=result.structure_sha256,
            bfactorKind=result.bfactor_kind,
            hydrogensPresent=result.hydrogens_present,
            ph=result.ph,
            waterCount=result.water_count,
            computeTimeMs=result.compute_time_ms,
        ),
        boundingCenter=_vec3(result.bounding_center),
        boundingRadiusAngstrom=result.bounding_radius_angstrom,
        defaultCamera=_camera(result.default_camera),
        chains=[
            ProteinChainResponse(
                index=c.index,
                chainId=c.chain_id,
                entityKind=c.entity_kind,
                polymerResidueIndices=list(c.polymer_residue_indices),
                ligandResidueIndices=list(c.ligand_residue_indices),
                sequence=c.sequence,
                atomCount=c.atom_count,
            )
            for c in result.chains
        ],
        residues=residues_out,
        ligands=ligands_out,
        chainInterfaces=[
            ChainInterfaceResponse(
                chainAIndex=iface.chain_a_index,
                chainBIndex=iface.chain_b_index,
                chainAResidueIndices=list(iface.chain_a_residue_indices),
                chainBResidueIndices=list(iface.chain_b_residue_indices),
                atomPairCount=iface.atom_pair_count,
            )
            for iface in result.chain_interfaces
        ],
        backboneHbonds=[
            BackboneHBondResponse(
                donorResidueIndex=hb.donor_residue_index,
                acceptorResidueIndex=hb.acceptor_residue_index,
                donorAtomIndex=hb.donor_atom_index,
                acceptorAtomIndex=hb.acceptor_atom_index,
                pointDonor=_vec3(hb.point_donor),
                pointAcceptor=_vec3(hb.point_acceptor),
                distanceNoAngstrom=hb.distance_no_angstrom,
                energyKcalMol=hb.energy_kcal_mol,
                kind=hb.kind,
            )
            for hb in result.backbone_hbonds
        ],
        contacts=[
            NonCovalentContactResponse(
                id=c.id,
                kind=c.kind,
                subkind=c.subkind,
                residueAIndex=c.residue_a_index,
                residueBIndex=c.residue_b_index,
                atomAIndex=c.atom_a_index,
                atomBIndex=c.atom_b_index,
                pointA=_vec3(c.point_a),
                pointB=_vec3(c.point_b),
                distanceAngstrom=c.distance_angstrom,
                angleDeg=c.angle_deg,
                usedExplicitHydrogens=c.used_explicit_hydrogens,
            )
            for c in result.contacts
        ],
        splineFrames=[
            BackboneSplineFrameResponse(
                residueIndex=f.residue_index,
                chainIndex=f.chain_index,
                segmentIndex=f.segment_index,
                secondaryStructure=f.secondary_structure,
                caCoord=_vec3(f.ca_coord),
                tangent=_vec3(f.tangent),
                normal=_vec3(f.normal),
                binormal=_vec3(f.binormal),
            )
            for f in result.spline_frames
        ],
        buffers=PackedAtomBuffersResponse(
            atomCount=result.buffers.atom_count,
            bondCount=result.buffers.bond_count,
            coords=result.buffers.coords_b64,
            bfactors=result.buffers.bfactors_b64,
            residueIndices=result.buffers.residue_indices_b64,
            atomicNumbers=result.buffers.atomic_numbers_b64,
            serials=result.buffers.serials_b64,
            bondIndices=result.buffers.bond_indices_b64,
            atomNames=list(result.buffers.atom_names),
        ),
    )


# =============================================================================
# QM Zoom Schemas (BE-301)
# =============================================================================


class QMZoomExtractRequest(BaseModel):
    """Request to extract and valence-cap a binding-site subsystem for QM overlays."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
    )
    residue_indices: list[int] = Field(
        ...,
        min_length=1,
        max_length=12,
        alias="residueIndices",
        description="Canonical 0-based residue indices (ligands and/or active-site sidechains).",
    )
    target_kind: QMZoomTargetKind = Field(
        default="electrostatics",
        alias="targetKind",
        description="Target QM pipeline: 'electrostatics' (xTB, <=120 atoms) or 'orbital' (Psi4, <=60 atoms).",
    )
    residue_scope: QMZoomResidueScope = Field(
        default="sidechain_cap",
        alias="residueScope",
        description="How polymer residues are trimmed before H-capping.",
    )
    format_hint: Literal["pdb", "mmcif"] | None = Field(default=None, alias="formatHint")
    model_index: int = Field(default=0, ge=0, le=999, alias="modelIndex")
    assembly_id: str | None = Field(default=None, max_length=32, alias="assemblyId")
    ph: float = Field(default=7.4, ge=0.0, le=14.0)
    add_missing_hydrogens: bool = Field(default=True, alias="addMissingHydrogens")
    charge_override: int | None = Field(default=None, ge=-10, le=10, alias="chargeOverride")
    multiplicity_override: int | None = Field(
        default=None, ge=1, le=10, alias="multiplicityOverride"
    )


class QMZoomAtomMappingResponse(BaseModel):
    """Maps one extracted QM SDF atom back to its source protein atom/residue."""

    model_config = ConfigDict(populate_by_name=True)

    qm_atom_index: int = Field(ge=0, alias="qmAtomIndex")
    element: str
    origin: QMZoomAtomOrigin
    source_atom_index: int | None = Field(default=None, ge=0, alias="sourceAtomIndex")
    source_residue_index: int | None = Field(default=None, ge=0, alias="sourceResidueIndex")
    atom_name: str = Field(alias="atomName")
    coord: Vec3Model


class QMZoomCappedBondResponse(BaseModel):
    """Records one cleaved covalent bond capped with a link hydrogen."""

    model_config = ConfigDict(populate_by_name=True)

    kept_source_atom_index: int = Field(ge=0, alias="keptSourceAtomIndex")
    removed_source_atom_index: int = Field(ge=0, alias="removedSourceAtomIndex")
    cap_qm_atom_index: int = Field(ge=0, alias="capQmAtomIndex")
    source_residue_index: int = Field(ge=0, alias="sourceResidueIndex")
    cap_coord: Vec3Model = Field(alias="capCoord")


class QMZoomExtractResponse(BaseModel):
    """Validated V2000 SDF subsystem in original protein Angstrom coordinates."""

    model_config = ConfigDict(populate_by_name=True)

    structure_sha256: str = Field(alias="structureSha256")
    target_kind: QMZoomTargetKind = Field(alias="targetKind")
    residue_scope: QMZoomResidueScope = Field(alias="residueScope")
    included_residue_indices: list[int] = Field(alias="includedResidueIndices")
    sdf3d: str
    atom_count: int = Field(ge=1, alias="atomCount")
    heavy_atom_count: int = Field(ge=0, alias="heavyAtomCount")
    added_hydrogen_count: int = Field(ge=0, alias="addedHydrogenCount")
    cap_hydrogen_count: int = Field(ge=0, alias="capHydrogenCount")
    total_charge: int = Field(alias="totalCharge")
    multiplicity: int = Field(ge=1)
    electron_count: int = Field(ge=1, alias="electronCount")
    hydrogens_completed_by: Literal["rdkit", "geometry", "input_only"] = Field(
        alias="hydrogensCompletedBy"
    )
    atom_mappings: list[QMZoomAtomMappingResponse] = Field(alias="atomMappings")
    capped_bonds: list[QMZoomCappedBondResponse] = Field(alias="cappedBonds")
    centroid: Vec3Model
    focus_camera: CameraPoseModel = Field(alias="focusCamera")


class QMZoomComputeRequest(QMZoomExtractRequest):
    """Extract a binding-site subsystem and queue/reuse an orbital or xTB ESP job."""

    # Orbital options (used when targetKind == "orbital")
    orbital_method: str = Field(
        default="scf",
        pattern=r"^[a-zA-Z0-9_-]+$",
        alias="orbitalMethod",
    )
    basis: str = Field(default="sto-3g")
    orbitals: list[Literal["homo", "lumo", "density", "homo-1", "lumo+1"]] = Field(
        default=["homo", "lumo"],
    )
    isovalue: float = Field(default=0.05, ge=0.001, le=0.5)
    density_isovalue: float = Field(default=0.01, ge=0.001, le=0.5, alias="densityIsovalue")

    # Electrostatics options (used when targetKind == "electrostatics")
    esp_method: Literal["xtb-gfn2", "xtb", "gasteiger"] = Field(
        default="xtb-gfn2",
        alias="espMethod",
    )
    probe_radius: float = Field(default=1.4, ge=0.0, le=5.0, alias="probeRadius")
    padding: float = Field(default=3.0, ge=1.0, le=10.0)
    softening_epsilon: float = Field(default=0.3, ge=0.1, le=2.0, alias="softeningEpsilon")

    # Shared volumetric grid spacing
    grid_spacing: float = Field(default=0.25, ge=0.1, le=1.0, alias="gridSpacing")

    @field_validator("basis")
    @classmethod
    def _normalize_basis(cls, v: str) -> str:
        return v.lower()


class QMZoomComputeResponse(BaseModel):
    """Combined QM Zoom extraction provenance + queued/cached downstream job response."""

    model_config = ConfigDict(populate_by_name=True)

    target_kind: QMZoomTargetKind = Field(alias="targetKind")
    extraction: QMZoomExtractResponse
    job_id: str = Field(alias="jobId")
    cache_key: str = Field(alias="cacheKey")
    status: Literal["pending", "queued", "running", "done", "error"]
    cached: bool
    poll_url: str = Field(alias="pollUrl")
    orbital_job: JobResponse | None = Field(default=None, alias="orbitalJob")
    electrostatics_job: ElectrostaticsJobResponse | None = Field(
        default=None,
        alias="electrostaticsJob",
    )


# =============================================================================
# Pocket Cavity Detection Schemas (BE-302)
# =============================================================================


class ProteinMeshResponse(BaseModel):
    """Portable gzipped little-endian triangle mesh for Web and Swift Metal/RealityKit."""

    model_config = ConfigDict(populate_by_name=True)

    vertices: str = Field(description="Base64 gzipped <f4 Float32Array [x0,y0,z0,...].")
    normals: str = Field(description="Base64 gzipped <f4 Float32Array [nx0,ny0,nz0,...].")
    indices: str = Field(description="Base64 gzipped <u4 Uint32Array triangle indices.")
    vertex_count: int = Field(ge=0, alias="vertexCount")
    triangle_count: int = Field(ge=0, alias="triangleCount")


class ProteinPocketsRequest(BaseModel):
    """Request payload for LIGSITE-style binding cavity detection."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
    )
    format_hint: Literal["pdb", "mmcif"] | None = Field(default=None, alias="formatHint")
    model_index: int = Field(default=0, ge=0, le=999, alias="modelIndex")
    assembly_id: str | None = Field(default=None, max_length=32, alias="assemblyId")
    grid_spacing: float = Field(default=1.2, ge=0.6, le=2.5, alias="gridSpacing")
    min_enclosure_axes: int = Field(default=5, ge=3, le=12, alias="minEnclosureAxes")
    min_volume_angstrom3: float = Field(
        default=50.0, ge=10.0, le=5000.0, alias="minVolumeAngstrom3"
    )
    max_pockets: int = Field(default=8, ge=1, le=25, alias="maxPockets")
    include_meshes: bool = Field(default=True, alias="includeMeshes")


class DetectedPocketResponse(BaseModel):
    """One ranked binding pocket cavity with druggability metrics and optional mesh."""

    model_config = ConfigDict(populate_by_name=True)

    rank: int = Field(ge=1)
    id: str
    volume_angstrom3: float = Field(ge=0.0, alias="volumeAngstrom3")
    voxel_count: int = Field(ge=0, alias="voxelCount")
    mean_enclosure_axes: float = Field(ge=0.0, alias="meanEnclosureAxes")
    druggability_score: float = Field(ge=0.0, le=1.0, alias="druggabilityScore")
    hydrophobic_fraction: float = Field(ge=0.0, le=1.0, alias="hydrophobicFraction")
    polar_fraction: float = Field(ge=0.0, le=1.0, alias="polarFraction")
    charged_fraction: float = Field(ge=0.0, le=1.0, alias="chargedFraction")
    centroid: Vec3Model
    bounding_radius_angstrom: float = Field(ge=0.0, alias="boundingRadiusAngstrom")
    focus_camera: CameraPoseModel = Field(alias="focusCamera")
    lining_residue_indices: list[int] = Field(alias="liningResidueIndices")
    contained_ligand_indices: list[int] = Field(alias="containedLigandIndices")
    mesh: ProteinMeshResponse | None = None


class ProteinPocketsResponse(BaseModel):
    """Ranked binding pocket cavities and smooth triangle cavity meshes."""

    model_config = ConfigDict(populate_by_name=True)

    structure_sha256: str = Field(alias="structureSha256")
    grid_spacing_angstrom: float = Field(alias="gridSpacingAngstrom")
    effective_spacing_angstrom: float = Field(alias="effectiveSpacingAngstrom")
    min_enclosure_axes: int = Field(alias="minEnclosureAxes")
    mesh_backend: MeshBackend | None = Field(default=None, alias="meshBackend")
    pockets: list[DetectedPocketResponse]
    compute_time_ms: float = Field(ge=0.0, alias="computeTimeMs")


# =============================================================================
# Screened-Coulomb Protein & Pocket Electrostatics Schemas (BE-302)
# =============================================================================


class ProteinElectrostaticsRequest(BaseModel):
    """Request payload for pH-aware screened-Coulomb protein or pocket ESP surfaces."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
    )
    format_hint: Literal["pdb", "mmcif"] | None = Field(default=None, alias="formatHint")
    model_index: int = Field(default=0, ge=0, le=999, alias="modelIndex")
    assembly_id: str | None = Field(default=None, max_length=32, alias="assemblyId")
    ph: float = Field(default=7.4, ge=0.0, le=14.0)
    ionic_strength_molar: float = Field(default=0.15, ge=0.0, le=2.0, alias="ionicStrengthMolar")
    dielectric: float = Field(default=4.0, ge=1.0, le=80.0)
    grid_spacing: float = Field(default=0.8, ge=0.25, le=2.5, alias="gridSpacing")
    probe_radius: float = Field(default=1.4, ge=0.0, le=4.0, alias="probeRadius")
    softening_epsilon: float = Field(default=0.5, ge=0.1, le=2.5, alias="softeningEpsilon")
    focus_residue_indices: list[int] | None = Field(
        default=None,
        max_length=500,
        alias="focusResidueIndices",
        description="Optional residue subset to crop a high-resolution local pocket surface.",
    )
    region_margin_angstrom: float = Field(
        default=6.0,
        ge=2.0,
        le=20.0,
        alias="regionMarginAngstrom",
    )
    include_ligands_in_surface: bool = Field(default=False, alias="includeLigandsInSurface")
    include_ligands_in_potential: bool = Field(default=True, alias="includeLigandsInPotential")


class ProteinESPMeshResponse(BaseModel):
    """ESP-colored protein surface mesh with per-vertex residueIndex LUT buffer."""

    model_config = ConfigDict(populate_by_name=True)

    vertices: str = Field(description="Base64 gzipped <f4 Float32Array [x0,y0,z0,...].")
    normals: str = Field(description="Base64 gzipped <f4 Float32Array [nx0,ny0,nz0,...].")
    indices: str = Field(description="Base64 gzipped <u4 Uint32Array triangle indices.")
    potential: str = Field(
        description="Base64 gzipped <f4 Float32Array per-vertex ESP (kcal/mol/e)."
    )
    vertex_residue_indices: str = Field(
        alias="vertexResidueIndices",
        description="Base64 gzipped <u4 Uint32Array mapping each surface vertex to residueIndex.",
    )
    vertex_count: int = Field(ge=0, alias="vertexCount")
    triangle_count: int = Field(ge=0, alias="triangleCount")


class ProteinPotentialRangeResponse(BaseModel):
    """Clamping statistics for ESP color scales."""

    min: float
    max: float
    p05: float
    p95: float


class ProteinElectrostaticsResponse(BaseModel):
    """Full screened-Coulomb protein/pocket surface ESP result."""

    model_config = ConfigDict(populate_by_name=True)

    structure_sha256: str = Field(alias="structureSha256")
    charge_model: str = Field(alias="chargeModel")
    mesh_backend: MeshBackend = Field(alias="meshBackend")
    ph: float
    ionic_strength_molar: float = Field(alias="ionicStrengthMolar")
    dielectric: float
    probe_radius_angstrom: float = Field(alias="probeRadiusAngstrom")
    grid_spacing_angstrom: float = Field(alias="gridSpacingAngstrom")
    effective_spacing_angstrom: float = Field(alias="effectiveSpacingAngstrom")
    net_charge: float = Field(alias="netCharge")
    region_residue_indices: list[int] = Field(alias="regionResidueIndices")
    mesh: ProteinESPMeshResponse
    range: ProteinPotentialRangeResponse
    coords_unit: Literal["angstrom"] = Field(default="angstrom", alias="coordsUnit")
    potential_unit: Literal["kcal/mol/e"] = Field(default="kcal/mol/e", alias="potentialUnit")
    compute_time_ms: float = Field(ge=0.0, alias="computeTimeMs")


def _mesh_to_response(mesh: ExtractedMesh | None) -> ProteinMeshResponse | None:
    if mesh is None:
        return None
    return ProteinMeshResponse(
        vertices=mesh.vertices_b64,
        normals=mesh.normals_b64,
        indices=mesh.indices_b64,
        vertexCount=mesh.vertex_count,
        triangleCount=mesh.triangle_count,
    )


def to_qm_zoom_extract_response(ext: QMZoomExtraction) -> QMZoomExtractResponse:
    """Convert domain ``QMZoomExtraction`` into strict API response model."""
    return QMZoomExtractResponse(
        structureSha256=ext.structure_sha256,
        targetKind=ext.target_kind,
        residueScope=ext.residue_scope,
        includedResidueIndices=list(ext.included_residue_indices),
        sdf3d=ext.sdf3d,
        atomCount=ext.atom_count,
        heavyAtomCount=ext.heavy_atom_count,
        addedHydrogenCount=ext.added_hydrogen_count,
        capHydrogenCount=ext.cap_hydrogen_count,
        totalCharge=ext.total_charge,
        multiplicity=ext.multiplicity,
        electronCount=ext.electron_count,
        hydrogensCompletedBy=ext.hydrogens_completed_by,
        atomMappings=[
            QMZoomAtomMappingResponse(
                qmAtomIndex=m.qm_atom_index,
                element=m.element,
                origin=m.origin,
                sourceAtomIndex=m.source_atom_index,
                sourceResidueIndex=m.source_residue_index,
                atomName=m.atom_name,
                coord=_vec3(m.coord),
            )
            for m in ext.atom_mappings
        ],
        cappedBonds=[
            QMZoomCappedBondResponse(
                keptSourceAtomIndex=cb.kept_source_atom_index,
                removedSourceAtomIndex=cb.removed_source_atom_index,
                capQmAtomIndex=cb.cap_qm_atom_index,
                sourceResidueIndex=cb.source_residue_index,
                capCoord=_vec3(cb.cap_coord),
            )
            for cb in ext.capped_bonds
        ],
        centroid=_vec3(ext.centroid),
        focusCamera=_camera(ext.focus_camera),
    )


def to_protein_pockets_response(res: PocketDetectionResult) -> ProteinPocketsResponse:
    """Convert domain ``PocketDetectionResult`` into strict API response model."""
    return ProteinPocketsResponse(
        structureSha256=res.structure_sha256,
        gridSpacingAngstrom=res.grid_spacing_angstrom,
        effectiveSpacingAngstrom=res.effective_spacing_angstrom,
        minEnclosureAxes=res.min_enclosure_axes,
        meshBackend=res.mesh_backend,
        pockets=[
            DetectedPocketResponse(
                rank=p.rank,
                id=p.id,
                volumeAngstrom3=p.volume_angstrom3,
                voxelCount=p.voxel_count,
                meanEnclosureAxes=p.mean_enclosure_axes,
                druggabilityScore=p.druggability_score,
                hydrophobicFraction=p.hydrophobic_fraction,
                polarFraction=p.polar_fraction,
                chargedFraction=p.charged_fraction,
                centroid=_vec3(p.centroid),
                boundingRadiusAngstrom=p.bounding_radius_angstrom,
                focusCamera=_camera(p.focus_camera),
                liningResidueIndices=list(p.lining_residue_indices),
                containedLigandIndices=list(p.contained_ligand_indices),
                mesh=_mesh_to_response(p.mesh),
            )
            for p in res.pockets
        ],
        computeTimeMs=res.compute_time_ms,
    )


def to_protein_electrostatics_response(
    res: ProteinElectrostaticsResult,
) -> ProteinElectrostaticsResponse:
    """Convert domain ``ProteinElectrostaticsResult`` into strict API response model."""
    return ProteinElectrostaticsResponse(
        structureSha256=res.structure_sha256,
        chargeModel=res.charge_model,
        meshBackend=res.mesh_backend,
        ph=res.ph,
        ionicStrengthMolar=res.ionic_strength_molar,
        dielectric=res.dielectric,
        probeRadiusAngstrom=res.probe_radius_angstrom,
        gridSpacingAngstrom=res.grid_spacing_angstrom,
        effectiveSpacingAngstrom=res.effective_spacing_angstrom,
        netCharge=res.net_charge,
        regionResidueIndices=list(res.region_residue_indices),
        mesh=ProteinESPMeshResponse(
            vertices=res.vertices_b64,
            normals=res.normals_b64,
            indices=res.indices_b64,
            potential=res.potential_b64,
            vertexResidueIndices=res.vertex_residue_indices_b64,
            vertexCount=res.vertex_count,
            triangleCount=res.triangle_count,
        ),
        range=ProteinPotentialRangeResponse(
            min=res.pot_min,
            max=res.pot_max,
            p05=res.pot_p05,
            p95=res.pot_p95,
        ),
        computeTimeMs=res.compute_time_ms,
    )


# =============================================================================
# Structural Alignment & Conformation Morphing Schemas (BE-401)
# =============================================================================


class ProteinAlignRequest(BaseModel):
    """Request payload for Horn/Kabsch 3D superposition and optional morphing."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    mobile_structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="mobileStructureContent",
    )
    target_structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="targetStructureContent",
    )
    mobile_format_hint: Literal["pdb", "mmcif"] | None = Field(
        default=None,
        alias="mobileFormatHint",
    )
    target_format_hint: Literal["pdb", "mmcif"] | None = Field(
        default=None,
        alias="targetFormatHint",
    )
    mobile_chain_id: str | None = Field(default=None, max_length=16, alias="mobileChainId")
    target_chain_id: str | None = Field(default=None, max_length=16, alias="targetChainId")
    morph_frames: int = Field(
        default=0,
        ge=0,
        le=30,
        alias="morphFrames",
        description="Number of smooth ease-in-out morph frames to generate (0 disables).",
    )


class AlignedResiduePairResponse(BaseModel):
    """One paired residue between mobile and target structures."""

    model_config = ConfigDict(populate_by_name=True)

    mobile_residue_index: int = Field(ge=0, alias="mobileResidueIndex")
    target_residue_index: int = Field(ge=0, alias="targetResidueIndex")
    mobile_res_name: str = Field(alias="mobileResName")
    target_res_name: str = Field(alias="targetResName")
    ca_distance_angstrom: float = Field(ge=0.0, alias="caDistanceAngstrom")


class MorphTrajectoryResponse(BaseModel):
    """Packed GPU-ready interpolation buffers for apo<->holo morphing."""

    model_config = ConfigDict(populate_by_name=True)

    atom_count: int = Field(ge=0, alias="atomCount")
    bond_count: int = Field(ge=0, alias="bondCount")
    frame_count: int = Field(ge=2, alias="frameCount")
    matched_mobile_atom_indices: list[int] = Field(alias="matchedMobileAtomIndices")
    matched_target_atom_indices: list[int] = Field(alias="matchedTargetAtomIndices")
    residue_indices: str = Field(
        alias="residueIndices",
        description="Base64 gzipped <u4 Uint32Array mapped to mobile residueIndex.",
    )
    atomic_numbers: str = Field(
        alias="atomicNumbers",
        description="Base64 gzipped <u4 Uint32Array of atomic numbers.",
    )
    bond_indices: str = Field(
        alias="bondIndices",
        description="Base64 gzipped <u4 Uint32Array of bond pairs.",
    )
    frame_coords: list[str] = Field(
        alias="frameCoords",
        description="Ordered list of base64 gzipped <f4 Float32Array coordinate frames.",
    )


class ProteinAlignResponse(BaseModel):
    """3D superposition result, per-residue C-alpha RMSD, and optional morph frames."""

    model_config = ConfigDict(populate_by_name=True)

    mobile_sha256: str = Field(alias="mobileSha256")
    target_sha256: str = Field(alias="targetSha256")
    mobile_chain_id: str = Field(alias="mobileChainId")
    target_chain_id: str = Field(alias="targetChainId")
    aligned_pair_count: int = Field(ge=3, alias="alignedPairCount")
    sequence_identity: float = Field(ge=0.0, le=1.0, alias="sequenceIdentity")
    ca_rmsd_angstrom: float = Field(ge=0.0, alias="caRmsdAngstrom")
    tm_score_target: float = Field(ge=0.0, le=1.0, alias="tmScoreTarget")
    rotation_matrix_3x3: list[float] = Field(
        alias="rotationMatrix3x3",
        description="Row-major 3x3 proper rotation matrix (9 floats, det=+1).",
    )
    translation: Vec3Model
    transform_matrix_4x4: list[float] = Field(
        alias="transformMatrix4x4",
        description="Row-major 4x4 affine transform matrix (16 floats).",
    )
    paired_residues: list[AlignedResiduePairResponse] = Field(alias="pairedResidues")
    mobile_per_residue_rmsd: str = Field(
        alias="mobilePerResidueRmsd",
        description="Base64 gzipped <f4 Float32Array per mobile residue (-1.0 if unpaired).",
    )
    aligned_mobile_coords: str = Field(
        alias="alignedMobileCoords",
        description="Base64 gzipped <f4 Float32Array of all transformed mobile atoms.",
    )
    morph: MorphTrajectoryResponse | None = None
    compute_time_ms: float = Field(ge=0.0, alias="computeTimeMs")


# =============================================================================
# Point Mutation & Rotamer Clash Preview Schemas (BE-401)
# =============================================================================


CanonicalAminoAcid = Literal[
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
]


class ProteinMutatePreviewRequest(BaseModel):
    """Request payload for in-silico point mutation rotamer & clash analysis."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
    )
    residue_index: int = Field(ge=0, alias="residueIndex")
    target_res_name: CanonicalAminoAcid = Field(alias="targetResName")
    format_hint: Literal["pdb", "mmcif"] | None = Field(default=None, alias="formatHint")
    model_index: int = Field(default=0, ge=0, le=999, alias="modelIndex")
    assembly_id: str | None = Field(default=None, max_length=32, alias="assemblyId")
    ph: float = Field(default=7.4, ge=0.0, le=14.0)
    max_rotamers: int = Field(default=3, ge=1, le=8, alias="maxRotamers")


class StericClashResponse(BaseModel):
    """One heavy-atom van der Waals clash caused by a mutant sidechain rotamer."""

    model_config = ConfigDict(populate_by_name=True)

    mutant_atom_name: str = Field(alias="mutantAtomName")
    other_residue_index: int = Field(ge=0, alias="otherResidueIndex")
    other_atom_index: int = Field(ge=0, alias="otherAtomIndex")
    other_atom_name: str = Field(alias="otherAtomName")
    point_a: Vec3Model = Field(alias="pointA")
    point_b: Vec3Model = Field(alias="pointB")
    distance_angstrom: float = Field(ge=0.0, alias="distanceAngstrom")
    overlap_angstrom: float = Field(ge=0.0, alias="overlapAngstrom")


class MutantSidechainContactResponse(BaseModel):
    """Favorable H-bond or salt bridge formed by a mutant sidechain rotamer."""

    model_config = ConfigDict(populate_by_name=True)

    kind: Literal["hydrogen_bond", "salt_bridge"]
    mutant_atom_name: str = Field(alias="mutantAtomName")
    other_residue_index: int = Field(ge=0, alias="otherResidueIndex")
    other_atom_index: int = Field(ge=0, alias="otherAtomIndex")
    point_a: Vec3Model = Field(alias="pointA")
    point_b: Vec3Model = Field(alias="pointB")
    distance_angstrom: float = Field(ge=0.0, alias="distanceAngstrom")


class RotamerCandidateResponse(BaseModel):
    """One ranked sidechain rotamer candidate with coordinates, clashes, and gained contacts."""

    model_config = ConfigDict(populate_by_name=True)

    rotamer_index: int = Field(ge=0, alias="rotamerIndex")
    chi1_deg: float | None = Field(default=None, alias="chi1Deg")
    chi2_deg: float | None = Field(default=None, alias="chi2Deg")
    clash_score: float = Field(ge=0.0, alias="clashScore")
    clash_count: int = Field(ge=0, alias="clashCount")
    clashes: list[StericClashResponse]
    gained_contacts: list[MutantSidechainContactResponse] = Field(alias="gainedContacts")
    atom_names: list[str] = Field(alias="atomNames")
    atom_elements: list[str] = Field(alias="atomElements")
    coords: str = Field(
        description="Base64 gzipped <f4 Float32Array [x0,y0,z0,...] (CA + sidechain)."
    )
    bond_indices: str = Field(
        alias="bondIndices",
        description="Base64 gzipped <u4 Uint32Array bond pairs within atomNames.",
    )


class ProteinMutatePreviewResponse(BaseModel):
    """Point mutation preview with hydropathy/charge deltas, lost WT contacts, and top rotamers."""

    model_config = ConfigDict(populate_by_name=True)

    structure_sha256: str = Field(alias="structureSha256")
    residue_index: int = Field(ge=0, alias="residueIndex")
    chain_id: str = Field(alias="chainId")
    res_seq: int = Field(alias="resSeq")
    ins_code: str = Field(alias="insCode")
    wt_res_name: str = Field(alias="wtResName")
    target_res_name: CanonicalAminoAcid = Field(alias="targetResName")
    ph: float
    delta_hydropathy: float = Field(alias="deltaHydropathy")
    delta_charge_at_ph: float = Field(alias="deltaChargeAtPh")
    lost_contact_ids: list[str] = Field(alias="lostContactIds")
    rotamers: list[RotamerCandidateResponse]
    focus_camera: CameraPoseModel = Field(alias="focusCamera")
    compute_time_ms: float = Field(ge=0.0, alias="computeTimeMs")


# =============================================================================
# Server-Tessellated Cartoon/Ribbon Mesh Schemas (BE-402 — Swift Metal Ready)
# =============================================================================


class ProteinRibbonRequest(BaseModel):
    """Request payload for server-tessellated Catmull-Rom backbone ribbon meshes."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
    )
    format_hint: Literal["pdb", "mmcif"] | None = Field(default=None, alias="formatHint")
    model_index: int = Field(default=0, ge=0, le=999, alias="modelIndex")
    assembly_id: str | None = Field(default=None, max_length=32, alias="assemblyId")
    subdivisions_per_residue: int = Field(default=4, ge=2, le=8, alias="subdivisionsPerResidue")
    ring_sides: int = Field(default=8, ge=6, le=16, alias="ringSides")
    chain_ids: list[str] | None = Field(default=None, max_length=64, alias="chainIds")


class ProteinRibbonMeshPayload(BaseModel):
    """Cartoon/ribbon mesh with per-vertex residueIndex buffer for O(1) GPU recoloring."""

    model_config = ConfigDict(populate_by_name=True)

    vertices: str = Field(description="Base64 gzipped <f4 Float32Array [x0,y0,z0,...].")
    normals: str = Field(description="Base64 gzipped <f4 Float32Array [nx0,ny0,nz0,...].")
    indices: str = Field(description="Base64 gzipped <u4 Uint32Array triangle indices.")
    vertex_residue_indices: str = Field(
        alias="vertexResidueIndices",
        description="Base64 gzipped <u4 Uint32Array mapping each vertex to residueIndex.",
    )
    vertex_count: int = Field(ge=0, alias="vertexCount")
    triangle_count: int = Field(ge=0, alias="triangleCount")


class ProteinRibbonResponse(BaseModel):
    """Complete server-tessellated ribbon mesh response for Swift Metal / WebGL."""

    model_config = ConfigDict(populate_by_name=True)

    structure_sha256: str = Field(alias="structureSha256")
    subdivisions_per_residue: int = Field(alias="subdivisionsPerResidue")
    ring_sides: int = Field(alias="ringSides")
    segment_count: int = Field(ge=1, alias="segmentCount")
    mesh: ProteinRibbonMeshPayload
    default_camera: CameraPoseModel = Field(alias="defaultCamera")
    compute_time_ms: float = Field(ge=0.0, alias="computeTimeMs")


def to_protein_align_response(res: AlignmentResult) -> ProteinAlignResponse:
    """Convert domain ``AlignmentResult`` into strict API response model."""
    morph_resp: MorphTrajectoryResponse | None = None
    if res.morph is not None:
        morph_resp = MorphTrajectoryResponse(
            atomCount=res.morph.atom_count,
            bondCount=res.morph.bond_count,
            frameCount=res.morph.frame_count,
            matchedMobileAtomIndices=list(res.morph.matched_mobile_atom_indices),
            matchedTargetAtomIndices=list(res.morph.matched_target_atom_indices),
            residueIndices=res.morph.residue_indices_b64,
            atomicNumbers=res.morph.atomic_numbers_b64,
            bondIndices=res.morph.bond_indices_b64,
            frameCoords=list(res.morph.frame_coords_b64),
        )
    return ProteinAlignResponse(
        mobileSha256=res.mobile_sha256,
        targetSha256=res.target_sha256,
        mobileChainId=res.mobile_chain_id,
        targetChainId=res.target_chain_id,
        alignedPairCount=res.aligned_pair_count,
        sequenceIdentity=res.sequence_identity,
        caRmsdAngstrom=res.ca_rmsd_angstrom,
        tmScoreTarget=res.tm_score_target,
        rotationMatrix3x3=list(res.rotation_matrix_3x3),
        translation=_vec3(res.translation),
        transformMatrix4x4=list(res.transform_matrix_4x4),
        pairedResidues=[
            AlignedResiduePairResponse(
                mobileResidueIndex=p.mobile_residue_index,
                targetResidueIndex=p.target_residue_index,
                mobileResName=p.mobile_res_name,
                targetResName=p.target_res_name,
                caDistanceAngstrom=p.ca_distance_angstrom,
            )
            for p in res.paired_residues
        ],
        mobilePerResidueRmsd=res.mobile_per_residue_rmsd_b64,
        alignedMobileCoords=res.aligned_mobile_coords_b64,
        morph=morph_resp,
        computeTimeMs=res.compute_time_ms,
    )


def to_protein_mutate_preview_response(
    res: MutationPreviewResult,
) -> ProteinMutatePreviewResponse:
    """Convert domain ``MutationPreviewResult`` into strict API response model."""
    return ProteinMutatePreviewResponse(
        structureSha256=res.structure_sha256,
        residueIndex=res.residue_index,
        chainId=res.chain_id,
        resSeq=res.res_seq,
        insCode=res.ins_code,
        wtResName=res.wt_res_name,
        targetResName=res.target_res_name,  # type: ignore[arg-type]
        ph=res.ph,
        deltaHydropathy=res.delta_hydropathy,
        deltaChargeAtPh=res.delta_charge_at_ph,
        lostContactIds=list(res.lost_contact_ids),
        rotamers=[
            RotamerCandidateResponse(
                rotamerIndex=rot.rotamer_index,
                chi1Deg=rot.chi1_deg,
                chi2Deg=rot.chi2_deg,
                clashScore=rot.clash_score,
                clashCount=rot.clash_count,
                clashes=[
                    StericClashResponse(
                        mutantAtomName=cl.mutant_atom_name,
                        otherResidueIndex=cl.other_residue_index,
                        otherAtomIndex=cl.other_atom_index,
                        otherAtomName=cl.other_atom_name,
                        pointA=_vec3(cl.point_a),
                        pointB=_vec3(cl.point_b),
                        distanceAngstrom=cl.distance_angstrom,
                        overlapAngstrom=cl.overlap_angstrom,
                    )
                    for cl in rot.clashes
                ],
                gainedContacts=[
                    MutantSidechainContactResponse(
                        kind=gc.kind,
                        mutantAtomName=gc.mutant_atom_name,
                        otherResidueIndex=gc.other_residue_index,
                        otherAtomIndex=gc.other_atom_index,
                        pointA=_vec3(gc.point_a),
                        pointB=_vec3(gc.point_b),
                        distanceAngstrom=gc.distance_angstrom,
                    )
                    for gc in rot.gained_contacts
                ],
                atomNames=list(rot.atom_names),
                atomElements=list(rot.atom_elements),
                coords=rot.coords_b64,
                bondIndices=rot.bond_indices_b64,
            )
            for rot in res.rotamers
        ],
        focusCamera=_camera(res.focus_camera),
        computeTimeMs=res.compute_time_ms,
    )


def to_protein_ribbon_response(res: ProteinRibbonMeshResult) -> ProteinRibbonResponse:
    """Convert domain ``ProteinRibbonMeshResult`` into strict API response model."""
    return ProteinRibbonResponse(
        structureSha256=res.structure_sha256,
        subdivisionsPerResidue=res.subdivisions_per_residue,
        ringSides=res.ring_sides,
        segmentCount=res.segment_count,
        mesh=ProteinRibbonMeshPayload(
            vertices=res.vertices_b64,
            normals=res.normals_b64,
            indices=res.indices_b64,
            vertexResidueIndices=res.vertex_residue_indices_b64,
            vertexCount=res.vertex_count,
            triangleCount=res.triangle_count,
        ),
        defaultCamera=_camera(res.default_camera),
        computeTimeMs=res.compute_time_ms,
    )


# =============================================================================
# Biological Annotation Proxy Schemas (BE-201)
# =============================================================================


class AnnotationFeatureResponse(BaseModel):
    """One 1D biological feature mapped onto residue numbering for sequence tracks."""

    model_config = ConfigDict(populate_by_name=True)

    id: str
    kind: AnnotationFeatureKind
    label: str
    description: str
    source: Literal["uniprot", "rcsb"]
    chain_id: str | None = Field(default=None, alias="chainId")
    start_res_seq: int = Field(ge=1, alias="startResSeq")
    end_res_seq: int = Field(ge=1, alias="endResSeq")
    wt_aa: str | None = Field(default=None, alias="wtAa")
    mutant_aa: str | None = Field(default=None, alias="mutantAa")
    ligand_name: str | None = Field(default=None, alias="ligandName")
    clinical_significance: str | None = Field(default=None, alias="clinicalSignificance")


class AnnotationLigandSummaryResponse(BaseModel):
    """Non-polymer ligand metadata resolved from RCSB."""

    model_config = ConfigDict(populate_by_name=True)

    comp_id: str = Field(alias="compId")
    name: str
    formula: str | None = None
    molecular_weight: float | None = Field(default=None, alias="molecularWeight")
    smiles: str | None = None


class AnnotationSourceStatusesResponse(BaseModel):
    """Explicit per-upstream source fetch status."""

    rcsb: SourceFetchStatus
    uniprot: SourceFetchStatus
    alphafold: SourceFetchStatus


class ProteinAnnotationResponse(BaseModel):
    """Normalized RCSB + UniProt + AlphaFold DB biological annotations."""

    model_config = ConfigDict(populate_by_name=True)

    query_id: str = Field(alias="queryId")
    identifier_kind: IdentifierKind = Field(alias="identifierKind")
    pdb_id: str | None = Field(default=None, alias="pdbId")
    uniprot_accession: str | None = Field(default=None, alias="uniprotAccession")
    protein_name: str | None = Field(default=None, alias="proteinName")
    gene_names: list[str] = Field(alias="geneNames")
    organism: str | None = None
    experimental_method: str | None = Field(default=None, alias="experimentalMethod")
    resolution_angstrom: float | None = Field(default=None, alias="resolutionAngstrom")
    sequence_length: int | None = Field(default=None, alias="sequenceLength")
    rcsb_url: str | None = Field(default=None, alias="rcsbUrl")
    uniprot_url: str | None = Field(default=None, alias="uniprotUrl")
    alphafold_cif_url: str | None = Field(default=None, alias="alphafoldCifUrl")
    alphafold_pae_url: str | None = Field(default=None, alias="alphafoldPaeUrl")
    alphafold_mean_plddt: float | None = Field(default=None, alias="alphafoldMeanPlddt")
    sources: AnnotationSourceStatusesResponse
    features: list[AnnotationFeatureResponse]
    ligands: list[AnnotationLigandSummaryResponse]
    cached: bool
    fetched_at_epoch: float = Field(alias="fetchedAtEpoch")


# =============================================================================
# Portable Guided Mechanism Story Schemas (FE-203 / Swift-Portable)
# =============================================================================


class ResidueSelectorResponse(BaseModel):
    """Portable structural selector resolved on any loaded PDB/mmCIF."""

    model_config = ConfigDict(populate_by_name=True)

    role: SelectorRole
    label: str
    chain_id: str | None = Field(default=None, alias="chainId")
    res_seq_start: int | None = Field(default=None, alias="resSeqStart")
    res_seq_end: int | None = Field(default=None, alias="resSeqEnd")
    res_name: str | None = Field(default=None, alias="resName")


class StoryQMZoomPresetResponse(BaseModel):
    """One-tap QM Zoom trigger attached to a story step."""

    model_config = ConfigDict(populate_by_name=True)

    target_kind: QMZoomTargetKind = Field(alias="targetKind")
    residue_scope: QMZoomResidueScope = Field(alias="residueScope")
    selectors: list[ResidueSelectorResponse]
    caption: str


class StoryQuizItemResponse(BaseModel):
    """Optional check-your-understanding question for learners."""

    model_config = ConfigDict(populate_by_name=True)

    prompt: str
    choices: list[str]
    correct_index: int = Field(ge=0, alias="correctIndex")
    explanation: str


class GuidedStoryStepResponse(BaseModel):
    """Single step in a portable interactive mechanism story."""

    model_config = ConfigDict(populate_by_name=True)

    step_index: int = Field(ge=0, alias="stepIndex")
    title: str
    narration: str
    ochem_takeaway: str = Field(alias="ochemTakeaway")
    structural_note: str = Field(alias="structuralNote")
    mode: StoryMode
    color_lens: StoryColorLens = Field(alias="colorLens")
    ph: float
    focus_selectors: list[ResidueSelectorResponse] = Field(alias="focusSelectors")
    pocket_radius_angstrom: float | None = Field(default=None, alias="pocketRadiusAngstrom")
    visible_contact_kinds: list[ContactKind] = Field(alias="visibleContactKinds")
    show_backbone_hbonds: bool = Field(alias="showBackboneHbonds")
    slab_half_width_angstrom: float | None = Field(default=None, alias="slabHalfWidthAngstrom")
    qm_zoom_preset: StoryQMZoomPresetResponse | None = Field(default=None, alias="qmZoomPreset")
    quiz: StoryQuizItemResponse | None = None


class GuidedStoryResponse(BaseModel):
    """Complete curated guided mechanism & structure story."""

    model_config = ConfigDict(populate_by_name=True)

    id: str
    title: str
    subtitle: str
    pdb_id: str = Field(alias="pdbId")
    uniprot_accession: str = Field(alias="uniprotAccession")
    difficulty: StoryDifficulty
    audience_tags: list[str] = Field(alias="audienceTags")
    learning_objectives: list[str] = Field(alias="learningObjectives")
    estimated_minutes: int = Field(ge=1, alias="estimatedMinutes")
    recommended_ph: float = Field(alias="recommendedPh")
    steps: list[GuidedStoryStepResponse]


class GuidedStoryListResponse(BaseModel):
    """Catalog response listing all curated guided stories."""

    stories: list[GuidedStoryResponse]


class ResolveStoryRequest(BaseModel):
    """Resolve a guided story onto a loaded PDB/mmCIF structure's exact indices and cameras."""

    model_config = ConfigDict(populate_by_name=True, extra="forbid")

    story_id: str = Field(..., min_length=1, max_length=80, alias="storyId")
    structure_content: str = Field(
        ...,
        min_length=16,
        max_length=25 * 1024 * 1024,
        alias="structureContent",
    )
    format_hint: Literal["pdb", "mmcif"] | None = Field(default=None, alias="formatHint")
    model_index: int = Field(default=0, ge=0, le=999, alias="modelIndex")
    assembly_id: str | None = Field(default=None, max_length=32, alias="assemblyId")


class ResolvedStoryStepResponse(BaseModel):
    """Story step bound to exact indices, contacts, and camera pose for a loaded structure."""

    model_config = ConfigDict(populate_by_name=True)

    step: GuidedStoryStepResponse
    focus_residue_indices: list[int] = Field(alias="focusResidueIndices")
    focus_atom_indices: list[int] = Field(alias="focusAtomIndices")
    pocket_residue_indices: list[int] = Field(alias="pocketResidueIndices")
    visible_contact_ids: list[str] = Field(alias="visibleContactIds")
    qm_zoom_residue_indices: list[int] = Field(alias="qmZoomResidueIndices")
    camera: CameraPoseModel
    matched_selector_count: int = Field(ge=0, alias="matchedSelectorCount")
    total_selector_count: int = Field(ge=0, alias="totalSelectorCount")


class ResolvedStoryResponse(BaseModel):
    """Complete story resolved onto exact indices & camera poses for Web and Swift."""

    model_config = ConfigDict(populate_by_name=True)

    story: GuidedStoryResponse
    structure_sha256: str = Field(alias="structureSha256")
    resolved_steps: list[ResolvedStoryStepResponse] = Field(alias="resolvedSteps")


def to_protein_annotation_response(res: ProteinAnnotationResult) -> ProteinAnnotationResponse:
    """Convert domain ``ProteinAnnotationResult`` into strict API response model."""
    return ProteinAnnotationResponse(
        queryId=res.query_id,
        identifierKind=res.identifier_kind,
        pdbId=res.pdb_id,
        uniprotAccession=res.uniprot_accession,
        proteinName=res.protein_name,
        geneNames=list(res.gene_names),
        organism=res.organism,
        experimentalMethod=res.experimental_method,
        resolutionAngstrom=res.resolution_angstrom,
        sequenceLength=res.sequence_length,
        rcsbUrl=res.rcsb_url,
        uniprotUrl=res.uniprot_url,
        alphafoldCifUrl=res.alphafold_cif_url,
        alphafoldPaeUrl=res.alphafold_pae_url,
        alphafoldMeanPlddt=res.alphafold_mean_plddt,
        sources=AnnotationSourceStatusesResponse(
            rcsb=res.sources.rcsb,
            uniprot=res.sources.uniprot,
            alphafold=res.sources.alphafold,
        ),
        features=[
            AnnotationFeatureResponse(
                id=f.id,
                kind=f.kind,
                label=f.label,
                description=f.description,
                source=f.source,
                chainId=f.chain_id,
                startResSeq=f.start_res_seq,
                endResSeq=f.end_res_seq,
                wtAa=f.wt_aa,
                mutantAa=f.mutant_aa,
                ligandName=f.ligand_name,
                clinicalSignificance=f.clinical_significance,
            )
            for f in res.features
        ],
        ligands=[
            AnnotationLigandSummaryResponse(
                compId=lg.comp_id,
                name=lg.name,
                formula=lg.formula,
                molecularWeight=lg.molecular_weight,
                smiles=lg.smiles,
            )
            for lg in res.ligands
        ],
        cached=res.cached,
        fetchedAtEpoch=res.fetched_at_epoch,
    )


def _selector_to_response(sel: ResidueSelector) -> ResidueSelectorResponse:
    return ResidueSelectorResponse(
        role=sel.role,
        label=sel.label,
        chainId=sel.chain_id,
        resSeqStart=sel.res_seq_start,
        resSeqEnd=sel.res_seq_end,
        resName=sel.res_name,
    )


def _step_to_response(step: GuidedStoryStep) -> GuidedStoryStepResponse:
    qm_resp: StoryQMZoomPresetResponse | None = None
    if step.qm_zoom_preset is not None:
        qm_resp = StoryQMZoomPresetResponse(
            targetKind=step.qm_zoom_preset.target_kind,
            residueScope=step.qm_zoom_preset.residue_scope,
            selectors=[_selector_to_response(s) for s in step.qm_zoom_preset.selectors],
            caption=step.qm_zoom_preset.caption,
        )
    quiz_resp: StoryQuizItemResponse | None = None
    if step.quiz is not None:
        quiz_resp = StoryQuizItemResponse(
            prompt=step.quiz.prompt,
            choices=list(step.quiz.choices),
            correctIndex=step.quiz.correct_index,
            explanation=step.quiz.explanation,
        )
    return GuidedStoryStepResponse(
        stepIndex=step.step_index,
        title=step.title,
        narration=step.narration,
        ochemTakeaway=step.ochem_takeaway,
        structuralNote=step.structural_note,
        mode=step.mode,
        colorLens=step.color_lens,
        ph=step.ph,
        focusSelectors=[_selector_to_response(s) for s in step.focus_selectors],
        pocketRadiusAngstrom=step.pocket_radius_angstrom,
        visibleContactKinds=list(step.visible_contact_kinds),
        showBackboneHbonds=step.show_backbone_hbonds,
        slabHalfWidthAngstrom=step.slab_half_width_angstrom,
        qmZoomPreset=qm_resp,
        quiz=quiz_resp,
    )


def to_guided_story_response(story: GuidedStory) -> GuidedStoryResponse:
    """Convert domain ``GuidedStory`` into strict API response model."""
    return GuidedStoryResponse(
        id=story.id,
        title=story.title,
        subtitle=story.subtitle,
        pdbId=story.pdb_id,
        uniprotAccession=story.uniprot_accession,
        difficulty=story.difficulty,
        audienceTags=list(story.audience_tags),
        learningObjectives=list(story.learning_objectives),
        estimatedMinutes=story.estimated_minutes,
        recommendedPh=story.recommended_ph,
        steps=[_step_to_response(s) for s in story.steps],
    )


def to_resolved_story_response(resolved: ResolvedStory) -> ResolvedStoryResponse:
    """Convert domain ``ResolvedStory`` into strict API response model."""
    return ResolvedStoryResponse(
        story=to_guided_story_response(resolved.story),
        structureSha256=resolved.structure_sha256,
        resolvedSteps=[
            ResolvedStoryStepResponse(
                step=_step_to_response(rs.step),
                focusResidueIndices=list(rs.focus_residue_indices),
                focusAtomIndices=list(rs.focus_atom_indices),
                pocketResidueIndices=list(rs.pocket_residue_indices),
                visibleContactIds=list(rs.visible_contact_ids),
                qmZoomResidueIndices=list(rs.qm_zoom_residue_indices),
                camera=_camera(rs.camera),
                matchedSelectorCount=rs.matched_selector_count,
                totalSelectorCount=rs.total_selector_count,
            )
            for rs in resolved.resolved_steps
        ],
    )
