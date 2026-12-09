"""Comprehensive unit and API tests for the MolecuLens protein backend."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
from fastapi.testclient import TestClient

from moleculens.api.main import app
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
from moleculens.compute.protein.mesh_utils import extract_isosurface_mesh
from moleculens.compute.protein.parser import unpack_float32_b64, unpack_uint32_b64
from moleculens.compute.result_validation import validate_mesh
from moleculens.compute.sdf_parser import parse_sdf


def _fmt_atom(
    record: str,
    serial: int,
    name: str,
    res_name: str,
    chain: str,
    res_seq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    bfactor: float = 20.0,
) -> str:
    padded_name = f" {name:<3s}" if len(name) < 4 else name[:4]
    return (
        f"{record:<6s}{serial:5d} {padded_name:4s} {res_name:>3s} {chain:1s}"
        f"{res_seq:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{bfactor:6.2f}"
        f"          {element:>2s}"
    )


def _build_helix_with_ligand_pdb(
    *,
    is_alphafold: bool = False,
    rotate_deg: float = 0.0,
    shift: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> str:
    """Build a synthetic 10-residue alpha-helix with catalytic residues + benzene ligand."""
    lines: list[str] = []
    if is_alphafold:
        lines.append("TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION FOR SYNTHETIC TEST")
    else:
        lines.append("HEADER    HYDROLASE                               01-JAN-26   4TST")
        lines.append("TITLE     SYNTHETIC SERINE PROTEASE HELIX TEST")
        lines.append("EXPDTA    X-RAY DIFFRACTION")
        lines.append("REMARK   2 RESOLUTION.    1.75 ANGSTROMS.")

    rad = math.radians(rotate_deg)
    c_r, s_r = math.cos(rad), math.sin(rad)

    def xform(x: float, y: float, z: float) -> tuple[float, float, float]:
        rx = x * c_r - y * s_r + shift[0]
        ry = x * s_r + y * c_r + shift[1]
        return (rx, ry, z + shift[2])

    seq = ["ALA", "HIS", "ASP", "SER", "LEU", "LYS", "PHE", "GLU", "TYR", "VAL"]
    # Use canonical chymotrypsin numbers for HIS 57, ASP 102, SER 195 on first residues
    res_nums = [56, 57, 102, 195, 196, 197, 198, 199, 200, 201]
    serial = 1
    for i, (res_name, res_seq) in enumerate(zip(seq, res_nums, strict=True)):
        ang = math.radians(i * 100.0)
        r = 2.3
        z = i * 1.5
        ca = (r * math.cos(ang), r * math.sin(ang), z)
        n_pt = (ca[0] - 0.85, ca[1] - 0.45, ca[2] - 0.75)
        c_pt = (ca[0] + 0.80, ca[1] + 0.45, ca[2] + 0.75)
        o_pt = (c_pt[0] + 0.30, c_pt[1] + 0.25, c_pt[2] + 1.15)
        cb = ((r + 1.52) * math.cos(ang), (r + 1.52) * math.sin(ang), z)
        bfac = 92.5 if is_alphafold else 18.0 + i
        atoms: list[tuple[str, tuple[float, float, float], str]] = [
            ("N", n_pt, "N"),
            ("CA", ca, "C"),
            ("C", c_pt, "C"),
            ("O", o_pt, "O"),
            ("CB", cb, "C"),
        ]
        # Add chemically meaningful sidechain polar/charged tips for contacts
        if res_name == "LYS":
            atoms.append(("NZ", (cb[0] + 1.5, cb[1] + 0.4, cb[2] + 0.8), "N"))
        elif res_name == "GLU":
            # Position near LYS NZ (~3.0 A) for a clear salt bridge
            atoms.append(("OE1", (cb[0] + 1.6, cb[1] + 0.5, cb[2] - 1.8), "O"))
        elif res_name == "SER":
            atoms.append(("OG", (cb[0] + 1.4, cb[1], cb[2]), "O"))
        for aname, pt, elem in atoms:
            tx, ty, tz = xform(*pt)
            lines.append(
                _fmt_atom("ATOM", serial, aname, res_name, "A", res_seq, tx, ty, tz, elem, bfac)
            )
            serial += 1

    # Planar benzene ring ligand BNZ adjacent to SER/LYS
    for k in range(6):
        theta = k * math.pi / 3.0
        lx, ly, lz = xform(6.4 + 1.40 * math.cos(theta), 1.40 * math.sin(theta), 5.0)
        lines.append(
            _fmt_atom("HETATM", serial, f"C{k + 1}", "BNZ", "A", 301, lx, ly, lz, "C", 16.0)
        )
        serial += 1

    lines.append("END")
    return "\n".join(lines) + "\n"


def _build_enclosing_cage_pdb() -> str:
    """Build a hollow spherical shell of protein residues so LIGSITE detects a clear cavity."""
    lines = ["HEADER    CAVITY TEST                             01-JAN-26   9CAV"]
    serial = 1
    res_seq = 1
    radius = 6.2
    # Fibonacci sphere of 36 ALA residues with a small mouth opening
    n_pts = 36
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n_pts):
        y_unit = 1.0 - (i / float(n_pts - 1)) * 2.0
        r_xy = math.sqrt(max(0.0, 1.0 - y_unit * y_unit))
        theta = golden * i
        x = radius * r_xy * math.cos(theta)
        y = radius * y_unit
        z = radius * r_xy * math.sin(theta)
        if z > 5.4:
            continue
        res_name = "ASP" if i % 4 == 0 else ("LYS" if i % 4 == 1 else "LEU")
        for aname, dx, dy, dz, elem in (
            ("N", -0.7, 0.0, 0.0, "N"),
            ("CA", 0.0, 0.0, 0.0, "C"),
            ("C", 0.7, 0.0, 0.0, "C"),
            ("O", 0.7, 0.9, 0.0, "O"),
            ("CB", 0.0, -1.2, 0.0, "C"),
        ):
            lines.append(
                _fmt_atom(
                    "ATOM", serial, aname, res_name, "A", res_seq, x + dx, y + dy, z + dz, elem
                )
            )
            serial += 1
        res_seq += 1
    lines.append("END")
    return "\n".join(lines) + "\n"


def test_milestone1_analyze_pdb_buffers_alphafold_and_ph() -> None:
    pdb = _build_helix_with_ligand_pdb()
    res = analyze_protein(pdb, format_hint="pdb", ph=7.4)
    assert res.source_format == "pdb"
    assert res.header.entry_id == "4TST"
    assert res.header.resolution_angstrom == pytest.approx(1.75)
    assert res.bfactor_kind == "bfactor"
    assert len(res.chains) == 1
    assert len(res.residues) == 11  # 10 polymer + 1 BNZ ligand
    assert len(res.ligands) == 1
    assert res.ligands[0].res_name == "BNZ"
    assert len(res.spline_frames) == 10

    # Verify packed binary GPU buffers unpack deterministically with exact counts
    coords = unpack_float32_b64(res.buffers.coords_b64)
    res_idx = unpack_uint32_b64(res.buffers.residue_indices_b64)
    z_nums = unpack_uint32_b64(res.buffers.atomic_numbers_b64)
    assert len(coords) == res.buffers.atom_count * 3
    assert len(res_idx) == res.buffers.atom_count
    assert len(z_nums) == res.buffers.atom_count
    assert len(res.buffers.atom_names) == res.buffers.atom_count

    # Verify AlphaFold pLDDT auto-detection
    af_res = analyze_protein(_build_helix_with_ligand_pdb(is_alphafold=True))
    assert af_res.header.is_alphafold is True
    assert af_res.bfactor_kind == "plddt"

    # Verify pH sensitivity on His57 charge
    his_acidic = next(r for r in analyze_protein(pdb, ph=4.5).residues if r.res_name == "HIS")
    his_basic = next(r for r in analyze_protein(pdb, ph=9.5).residues if r.res_name == "HIS")
    assert his_acidic.charge_at_ph > 0.8
    assert his_basic.charge_at_ph < 0.05


def test_milestone2_qm_zoom_pockets_and_protein_esp() -> None:
    pdb = _build_helix_with_ligand_pdb()

    # 1. QM Zoom ligand extraction in exact original coordinates
    ext = extract_qm_zoom_subsystem(
        pdb,
        residue_indices=[10],  # BNZ ligand
        target_kind="orbital",
        ph=7.4,
    )
    assert ext.atom_count == 12  # C6H6
    assert ext.heavy_atom_count == 6
    assert ext.total_charge == 0
    assert ext.multiplicity == 1
    assert ext.electron_count % 2 == 0
    parsed = parse_sdf(ext.sdf3d)
    assert len(parsed.atoms) == ext.atom_count
    # Verify exact coordinate preservation (centroid near x=6.4, y=0.0, z=5.0)
    assert ext.centroid[0] == pytest.approx(6.4, abs=0.05)
    assert ext.centroid[2] == pytest.approx(5.0, abs=0.05)

    # 2. Pocket detection on hollow cage produces ranked pocket with smooth cavity mesh
    cage_pdb = _build_enclosing_cage_pdb()
    pockets = detect_protein_pockets(
        cage_pdb,
        grid_spacing=1.2,
        min_enclosure_axes=4,
        min_volume_angstrom3=20.0,
        include_meshes=True,
    )
    assert len(pockets.pockets) >= 1
    top = pockets.pockets[0]
    assert top.volume_angstrom3 >= 20.0
    assert 0.0 <= top.druggability_score <= 1.0
    assert top.mesh is not None
    assert top.mesh.vertex_count > 0
    assert top.mesh.triangle_count > 0

    # Verify both Marching Cubes and pure-Python Surface Nets fallback work cleanly
    flat_grid = [
        math.sqrt((i - 4.0) ** 2 + (j - 4.0) ** 2 + (k - 4.0) ** 2)
        for i in range(9)
        for j in range(9)
        for k in range(9)
    ]
    mc_mesh = extract_isosurface_mesh(
        flat_grid,
        (9, 9, 9),
        origin=(0.0, 0.0, 0.0),
        spacing=(1.0, 1.0, 1.0),
        level=2.5,
        prefer_marching_cubes=True,
    )
    sn_mesh = extract_isosurface_mesh(
        flat_grid,
        (9, 9, 9),
        origin=(0.0, 0.0, 0.0),
        spacing=(1.0, 1.0, 1.0),
        level=2.5,
        prefer_marching_cubes=False,
    )
    assert mc_mesh is not None and sn_mesh is not None
    assert mc_mesh.vertex_count > 0 and sn_mesh.vertex_count > 0
    assert mc_mesh.backend == "marching_cubes"
    assert sn_mesh.backend == "surface_nets"

    # 3. Screened-Coulomb cropped pocket ESP with vertexResidueIndices + Debye screening
    esp_low_salt = compute_protein_electrostatics(
        pdb,
        ph=7.4,
        ionic_strength_molar=0.01,
        grid_spacing=1.2,
        focus_residue_indices=[1, 2, 3],
    )
    esp_high_salt = compute_protein_electrostatics(
        pdb,
        ph=7.4,
        ionic_strength_molar=1.0,
        grid_spacing=1.2,
        focus_residue_indices=[1, 2, 3],
    )
    assert esp_low_salt.vertex_count > 0
    v_res = unpack_uint32_b64(esp_low_salt.vertex_residue_indices_b64)
    assert len(v_res) == esp_low_salt.vertex_count
    validate_mesh(
        {
            "vertices": esp_low_salt.vertices_b64,
            "normals": esp_low_salt.normals_b64,
            "indices": esp_low_salt.indices_b64,
            "potential": esp_low_salt.potential_b64,
            "vertexResidueIndices": esp_low_salt.vertex_residue_indices_b64,
            "vertexCount": esp_low_salt.vertex_count,
            "triangleCount": esp_low_salt.triangle_count,
        },
        potential=True,
        vertex_residue_indices=True,
    )
    # Higher ionic strength screens Coulomb potential magnitude
    low_span = abs(esp_low_salt.pot_p95 - esp_low_salt.pot_p05)
    high_span = abs(esp_high_salt.pot_p95 - esp_high_salt.pot_p05)
    assert high_span <= low_span + 1e-4


def test_milestone3_alignment_mutation_and_ribbon_mesh() -> None:
    target = _build_helix_with_ligand_pdb()
    mobile = _build_helix_with_ligand_pdb(rotate_deg=42.0, shift=(12.0, -7.5, 4.0))

    # 1. Horn quaternion superposition recovers zero RMSD & proper rotation (det=+1)
    aln = align_protein_structures(mobile, target, morph_frames=5)
    assert aln.aligned_pair_count == 10
    assert aln.ca_rmsd_angstrom < 1e-3
    assert aln.tm_score_target > 0.999
    r = aln.rotation_matrix_3x3
    det = (
        r[0] * (r[4] * r[8] - r[5] * r[7])
        - r[1] * (r[3] * r[8] - r[5] * r[6])
        + r[2] * (r[3] * r[7] - r[4] * r[6])
    )
    assert det == pytest.approx(1.0, abs=1e-4)
    assert aln.morph is not None
    assert aln.morph.frame_count == 5
    assert len(aln.morph.frame_coords_b64) == 5

    # 2. Point mutation preview ranks rotamers & computes hydropathy/charge deltas
    mut = preview_point_mutation(
        target, residue_index=0, target_res_name="ASP", ph=7.4, max_rotamers=3
    )
    assert mut.wt_res_name == "ALA"
    assert mut.target_res_name == "ASP"
    assert mut.delta_charge_at_ph < -0.8
    assert len(mut.rotamers) >= 1
    assert mut.rotamers[0].clash_score <= mut.rotamers[-1].clash_score

    # 3. Server-tessellated ribbon mesh validates cleanly with vertexResidueIndices
    rib = generate_protein_ribbon_mesh(target, subdivisions_per_residue=3, ring_sides=6)
    assert rib.segment_count == 1
    assert rib.vertex_count > 0 and rib.triangle_count > 0
    validate_mesh(
        {
            "vertices": rib.vertices_b64,
            "normals": rib.normals_b64,
            "indices": rib.indices_b64,
            "vertexResidueIndices": rib.vertex_residue_indices_b64,
            "vertexCount": rib.vertex_count,
            "triangleCount": rib.triangle_count,
        },
        potential=False,
        vertex_residue_indices=True,
    )


def test_milestone4_annotations_and_stories_and_go_catalog_parity(tmp_path: Path) -> None:
    calls = 0

    def mock_fetcher(url: str) -> tuple[int, Any]:
        nonlocal calls
        calls += 1
        if url.endswith("/entry/4CHA"):
            return 200, {
                "struct": {"title": "Chymotrypsin"},
                "exptl": [{"method": "X-RAY DIFFRACTION"}],
                "rcsb_entry_info": {"resolution_combined": [1.68]},
                "rcsb_entry_container_identifiers": {
                    "polymer_entity_ids": ["1"],
                    "nonpolymer_entity_ids": [],
                },
            }
        if url.endswith("/polymer_entity/4CHA/1"):
            return 200, {"rcsb_polymer_entity_container_identifiers": {"uniprot_ids": ["P00766"]}}
        if url.endswith("/P00766.json"):
            return 200, {
                "genes": [{"geneName": {"value": "CTRA"}}],
                "sequence": {"length": 245},
                "features": [
                    {
                        "type": "Active site",
                        "description": "Proton acceptor",
                        "location": {"start": {"value": 57}, "end": {"value": 57}},
                    }
                ],
            }
        if url.endswith("/prediction/P00766"):
            return 200, [
                {
                    "cifUrl": "https://alphafold.ebi.ac.uk/files/AF-P00766-F1.cif",
                    "paeDocUrl": "https://alphafold.ebi.ac.uk/files/AF-P00766-F1.json",
                    "globalMetricValue": 94.2,
                }
            ]
        return 404, None

    r1 = fetch_protein_annotations("4cha", refresh=True, cache_root=tmp_path, fetcher=mock_fetcher)
    assert r1.cached is False
    assert r1.uniprot_accession == "P00766"
    assert len(r1.features) == 1
    assert calls == 4

    r2 = fetch_protein_annotations("4CHA", refresh=False, cache_root=tmp_path, fetcher=mock_fetcher)
    assert r2.cached is True
    assert calls == 4  # served from cache

    with pytest.raises(ProteinAnalysisError) as exc_info:
        fetch_protein_annotations("bad_id!!", cache_root=tmp_path, fetcher=mock_fetcher)
    assert exc_info.value.code == "invalid_identifier"

    # Stories catalog + resolution + parity with Go's embedded stories_catalog.json
    stories = list_guided_stories()
    assert len(stories) == 5
    chymo = get_guided_story("chymotrypsin-catalytic-triad")
    assert len(chymo.steps) >= 4

    resolved = resolve_story_for_structure(
        "chymotrypsin-catalytic-triad", _build_helix_with_ligand_pdb()
    )
    assert len(resolved.resolved_steps) == len(chymo.steps)
    # Catalytic triad selectors (His57, Asp102, Ser195) must resolve to residue indices 1, 2, 3
    all_matched = {idx for step in resolved.resolved_steps for idx in step.focus_residue_indices}
    assert {1, 2, 3}.issubset(all_matched)

    go_catalog = (
        Path(__file__).resolve().parents[2] / "internal" / "httpapi" / "stories_catalog.json"
    )
    assert go_catalog.is_file()
    go_stories = json.loads(go_catalog.read_text(encoding="utf-8"))["stories"]
    assert [s["id"] for s in go_stories] == [s.id for s in stories]


def test_fastapi_protein_routes_and_swift_clean_openapi() -> None:
    client = TestClient(app)
    pdb = _build_helix_with_ligand_pdb()

    r_stories = client.get("/v1/proteins/stories")
    assert r_stories.status_code == 200
    assert len(r_stories.json()["stories"]) == 5

    assert client.get("/v1/proteins/stories/chymotrypsin-catalytic-triad").status_code == 200
    assert client.get("/v1/proteins/stories/unknown_id").status_code == 404

    r_an = client.post("/v1/proteins/analyze", json={"structureContent": pdb})
    assert r_an.status_code == 200
    assert r_an.json()["buffers"]["atomCount"] > 40

    r_qm = client.post(
        "/v1/proteins/qm-zoom/extract",
        json={"structureContent": pdb, "residueIndices": [10], "targetKind": "electrostatics"},
    )
    assert r_qm.status_code == 200
    assert r_qm.json()["atomCount"] == 12

    r_rib = client.post("/v1/proteins/ribbon/compute", json={"structureContent": pdb})
    assert r_rib.status_code == 200
    assert r_rib.json()["mesh"]["vertexCount"] > 0

    r_res = client.post(
        "/v1/proteins/stories/resolve",
        json={"storyId": "chymotrypsin-catalytic-triad", "structureContent": pdb},
    )
    assert r_res.status_code == 200
    assert len(r_res.json()["resolvedSteps"]) >= 4

    # Audit OpenAPI 3.1 schema for all /v1/proteins/* endpoints:
    # zero untyped additionalProperties dicts and zero tuple prefixItems (swift-openapi-generator clean)
    spec = app.openapi()
    protein_paths = {p: v for p, v in spec["paths"].items() if p.startswith("/v1/proteins/")}
    assert len(protein_paths) == 12

    visited: set[str] = set()
    issues: list[str] = []

    def walk(node: Any, path: str) -> None:
        if isinstance(node, dict):
            ref = node.get("$ref")
            if isinstance(ref, str) and ref.startswith("#/components/schemas/"):
                name = ref.split("/")[-1]
                if name not in visited:
                    visited.add(name)
                    walk(spec["components"]["schemas"][name], f"schema.{name}")
            if "prefixItems" in node:
                issues.append(f"tuple prefixItems at {path}")
            if (
                node.get("type") == "object"
                and "properties" not in node
                and node.get("additionalProperties") is True
            ):
                issues.append(f"untyped object at {path}")
            for k, v in node.items():
                walk(v, f"{path}.{k}")
        elif isinstance(node, list):
            for idx, elem in enumerate(node):
                walk(elem, f"{path}[{idx}]")

    walk(protein_paths, "paths")
    assert not issues, f"Swift OpenAPI schema issues found: {issues}"


def test_warm_protein_modules_stay_isolated_from_web_db_and_skimage() -> None:
    code = """
import sys
from moleculens.compute.protein.analyzer import analyze_protein
from moleculens.compute.protein.qm_zoom import extract_qm_zoom_subsystem
from moleculens.compute.protein.alignment import align_protein_structures
from moleculens.compute.protein.mutations import preview_point_mutation
from moleculens.compute.protein.ribbon_mesh import generate_protein_ribbon_mesh
from moleculens.compute.protein.stories import resolve_story_for_structure
from moleculens.compute.protein.annotations import parse_biological_identifier
forbidden = {"fastapi", "uvicorn", "sqlalchemy", "alembic", "skimage", "scipy", "psi4"}
leaked = sorted(mod for mod in forbidden if mod in sys.modules)
assert not leaked, f"unexpectedly imported modules: {leaked}"
"""
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
