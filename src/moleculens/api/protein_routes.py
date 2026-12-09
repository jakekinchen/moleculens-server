"""FastAPI routes for protein analysis, QM Zoom, pocket cavities, and protein ESP."""

from fastapi import APIRouter, HTTPException, Query

from moleculens.api.electrostatics_routes import compute_electrostatics
from moleculens.api.protein_schemas import (
    GuidedStoryListResponse,
    GuidedStoryResponse,
    ProteinAlignRequest,
    ProteinAlignResponse,
    ProteinAnalyzeRequest,
    ProteinAnalyzeResponse,
    ProteinAnnotationResponse,
    ProteinElectrostaticsRequest,
    ProteinElectrostaticsResponse,
    ProteinMutatePreviewRequest,
    ProteinMutatePreviewResponse,
    ProteinPocketsRequest,
    ProteinPocketsResponse,
    ProteinRibbonRequest,
    ProteinRibbonResponse,
    QMZoomComputeRequest,
    QMZoomComputeResponse,
    QMZoomExtractRequest,
    QMZoomExtractResponse,
    ResolvedStoryResponse,
    ResolveStoryRequest,
    to_guided_story_response,
    to_protein_align_response,
    to_protein_analyze_response,
    to_protein_annotation_response,
    to_protein_electrostatics_response,
    to_protein_mutate_preview_response,
    to_protein_pockets_response,
    to_protein_ribbon_response,
    to_qm_zoom_extract_response,
    to_resolved_story_response,
)
from moleculens.api.routes import compute_orbitals
from moleculens.api.schemas import (
    ComputeRequest,
    ElectrostaticsRequest,
    PotentialParams,
    SurfaceParams,
)
from moleculens.compute.protein import (
    ProteinAnalysisError,
    align_protein_structures,
    analyze_protein,
    compute_protein_electrostatics,
    detect_protein_pockets,
    extract_qm_zoom_subsystem,
    fetch_protein_annotations,
    generate_protein_ribbon_mesh,
    get_guided_story,
    list_guided_stories,
    preview_point_mutation,
    resolve_story_for_structure,
)
from moleculens.core import get_logger

logger = get_logger(__name__)

router = APIRouter(prefix="/v1/proteins", tags=["proteins"])


@router.post("/analyze", response_model=ProteinAnalyzeResponse)
def analyze(request: ProteinAnalyzeRequest) -> ProteinAnalyzeResponse:
    """Analyze a PDB or mmCIF structure into renderer-agnostic geometry and contacts."""
    try:
        result = analyze_protein(
            request.structure_content,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            ph=request.ph,
            pocket_radius_angstrom=request.pocket_radius_angstrom,
            include_waters=request.include_waters,
            hydrophobic_scope=request.hydrophobic_scope,
            include_backbone_hbonds=request.include_backbone_hbonds,
        )
        return to_protein_analyze_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Protein analysis failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_analysis_error", "message": "Protein analysis engine failed"},
        ) from exc


@router.post("/qm-zoom/extract", response_model=QMZoomExtractResponse)
def qm_zoom_extract(request: QMZoomExtractRequest) -> QMZoomExtractResponse:
    """Preview and validate a capped binding-site subsystem before QM computation."""
    try:
        extraction = extract_qm_zoom_subsystem(
            request.structure_content,
            residue_indices=request.residue_indices,
            target_kind=request.target_kind,
            residue_scope=request.residue_scope,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            ph=request.ph,
            add_missing_hydrogens=request.add_missing_hydrogens,
            charge_override=request.charge_override,
            multiplicity_override=request.multiplicity_override,
        )
        return to_qm_zoom_extract_response(extraction)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("QM Zoom extraction failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "qm_zoom_error", "message": "QM Zoom extraction failed"},
        ) from exc


@router.post("/qm-zoom/compute", response_model=QMZoomComputeResponse)
async def qm_zoom_compute(request: QMZoomComputeRequest) -> QMZoomComputeResponse:
    """Extract a capped active-site subsystem and submit/reuse a Psi4 or xTB job."""
    try:
        extraction = extract_qm_zoom_subsystem(
            request.structure_content,
            residue_indices=request.residue_indices,
            target_kind=request.target_kind,
            residue_scope=request.residue_scope,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            ph=request.ph,
            add_missing_hydrogens=request.add_missing_hydrogens,
            charge_override=request.charge_override,
            multiplicity_override=request.multiplicity_override,
        )
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("QM Zoom extraction failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "qm_zoom_error", "message": "QM Zoom extraction failed"},
        ) from exc

    ext_resp = to_qm_zoom_extract_response(extraction)

    if request.target_kind == "orbital":
        orb_req = ComputeRequest(
            sdfContent=extraction.sdf3d,
            method=request.orbital_method,
            basis=request.basis,
            orbitals=list(request.orbitals),
            gridSpacing=request.grid_spacing,
            isovalue=request.isovalue,
            charge=extraction.total_charge,
            multiplicity=extraction.multiplicity,
            densityIsovalue=request.density_isovalue,
        )
        orb_job = await compute_orbitals(orb_req)
        return QMZoomComputeResponse(
            targetKind="orbital",
            extraction=ext_resp,
            jobId=orb_job.job_id,
            cacheKey=orb_job.cache_key,
            status=orb_job.status,
            cached=orb_job.cached,
            pollUrl=f"/v1/orbitals/jobs/{orb_job.job_id}",
            orbitalJob=orb_job,
        )

    esp_req = ElectrostaticsRequest(
        sdfContent=extraction.sdf3d,
        charge=extraction.total_charge,
        multiplicity=extraction.multiplicity,
        method=request.esp_method,
        surface=SurfaceParams(
            gridSpacing=request.grid_spacing,
            probeRadius=request.probe_radius,
            padding=request.padding,
        ),
        potential=PotentialParams(
            softeningEpsilon=request.softening_epsilon,
        ),
    )
    esp_job = await compute_electrostatics(esp_req)
    return QMZoomComputeResponse(
        targetKind="electrostatics",
        extraction=ext_resp,
        jobId=esp_job.job_id,
        cacheKey=esp_job.cache_key,
        status=esp_job.status,
        cached=esp_job.cached,
        pollUrl=f"/v1/electrostatics/jobs/{esp_job.job_id}",
        electrostaticsJob=esp_job,
    )


@router.post("/pockets/detect", response_model=ProteinPocketsResponse)
def detect_pockets(request: ProteinPocketsRequest) -> ProteinPocketsResponse:
    """Detect buried binding pockets and return ranked metrics + cavity meshes."""
    try:
        result = detect_protein_pockets(
            request.structure_content,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            grid_spacing=request.grid_spacing,
            min_enclosure_axes=request.min_enclosure_axes,
            min_volume_angstrom3=request.min_volume_angstrom3,
            max_pockets=request.max_pockets,
            include_meshes=request.include_meshes,
        )
        return to_protein_pockets_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Pocket detection failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_pockets_error", "message": "Pocket detection failed"},
        ) from exc


@router.post("/electrostatics/compute", response_model=ProteinElectrostaticsResponse)
def protein_electrostatics(
    request: ProteinElectrostaticsRequest,
) -> ProteinElectrostaticsResponse:
    """Compute a pH-aware Debye-Huckel screened-Coulomb protein or pocket ESP surface."""
    try:
        result = compute_protein_electrostatics(
            request.structure_content,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            ph=request.ph,
            ionic_strength_molar=request.ionic_strength_molar,
            dielectric=request.dielectric,
            grid_spacing=request.grid_spacing,
            probe_radius=request.probe_radius,
            softening_epsilon=request.softening_epsilon,
            focus_residue_indices=request.focus_residue_indices,
            region_margin_angstrom=request.region_margin_angstrom,
            include_ligands_in_surface=request.include_ligands_in_surface,
            include_ligands_in_potential=request.include_ligands_in_potential,
        )
        return to_protein_electrostatics_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Protein electrostatics failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={
                "code": "protein_electrostatics_error",
                "message": "Protein electrostatics failed",
            },
        ) from exc


@router.post("/align", response_model=ProteinAlignResponse)
def align_proteins(request: ProteinAlignRequest) -> ProteinAlignResponse:
    """Superpose mobile protein onto target protein (Horn/Kabsch) and optionally morph."""
    try:
        result = align_protein_structures(
            request.mobile_structure_content,
            request.target_structure_content,
            mobile_format_hint=request.mobile_format_hint,
            target_format_hint=request.target_format_hint,
            mobile_chain_id=request.mobile_chain_id,
            target_chain_id=request.target_chain_id,
            morph_frames=request.morph_frames,
        )
        return to_protein_align_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Protein alignment failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_align_error", "message": "Protein alignment failed"},
        ) from exc


@router.post("/mutate-preview", response_model=ProteinMutatePreviewResponse)
def mutate_preview(request: ProteinMutatePreviewRequest) -> ProteinMutatePreviewResponse:
    """Preview an in-silico point mutation with ranked rotamers, clashes, and contact diff."""
    try:
        result = preview_point_mutation(
            request.structure_content,
            residue_index=request.residue_index,
            target_res_name=request.target_res_name,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            ph=request.ph,
            max_rotamers=request.max_rotamers,
        )
        return to_protein_mutate_preview_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Point mutation preview failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_mutate_error", "message": "Point mutation preview failed"},
        ) from exc


@router.post("/ribbon/compute", response_model=ProteinRibbonResponse)
def compute_ribbon_mesh(request: ProteinRibbonRequest) -> ProteinRibbonResponse:
    """Tessellate a smooth cartoon/ribbon mesh with per-vertex residueIndex LUT for Swift Metal."""
    try:
        result = generate_protein_ribbon_mesh(
            request.structure_content,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
            subdivisions_per_residue=request.subdivisions_per_residue,
            ring_sides=request.ring_sides,
            chain_ids=request.chain_ids,
        )
        return to_protein_ribbon_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Ribbon mesh generation failed", error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_ribbon_error", "message": "Ribbon mesh generation failed"},
        ) from exc


@router.get("/annotations/{identifier}", response_model=ProteinAnnotationResponse)
def get_protein_annotations(
    identifier: str,
    refresh: bool = Query(default=False, description="Bypass local annotation cache."),
) -> ProteinAnnotationResponse:
    """Fetch and cache normalized RCSB, UniProt, and AlphaFold DB 1D sequence annotations."""
    try:
        result = fetch_protein_annotations(identifier, refresh=refresh)
        return to_protein_annotation_response(result)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Annotation fetch failed", identifier=identifier, error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_annotations_error", "message": "Annotation service failed"},
        ) from exc


@router.get("/stories", response_model=GuidedStoryListResponse)
def get_stories() -> GuidedStoryListResponse:
    """List all curated portable biochem/ochem and structural biology guided stories."""
    return GuidedStoryListResponse(
        stories=[to_guided_story_response(story) for story in list_guided_stories()]
    )


@router.get("/stories/{story_id}", response_model=GuidedStoryResponse)
def get_story(story_id: str) -> GuidedStoryResponse:
    """Return a single curated guided mechanism story by ID."""
    try:
        return to_guided_story_response(get_guided_story(story_id))
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=404 if exc.code == "story_not_found" else 422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc


@router.post("/stories/resolve", response_model=ResolvedStoryResponse)
def resolve_story(request: ResolveStoryRequest) -> ResolvedStoryResponse:
    """Bind a guided story's selectors onto a loaded PDB/mmCIF structure's exact indices and cameras."""
    try:
        resolved = resolve_story_for_structure(
            request.story_id,
            request.structure_content,
            format_hint=request.format_hint,
            model_index=request.model_index,
            assembly_id=request.assembly_id,
        )
        return to_resolved_story_response(resolved)
    except ProteinAnalysisError as exc:
        raise HTTPException(
            status_code=404 if exc.code == "story_not_found" else 422,
            detail={"code": exc.code, "message": str(exc)},
        ) from exc
    except Exception as exc:
        logger.exception("Story resolution failed", story_id=request.story_id, error=str(exc))
        raise HTTPException(
            status_code=500,
            detail={"code": "protein_story_error", "message": "Story resolution failed"},
        ) from exc
