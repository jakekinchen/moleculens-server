"""Binding pocket and cavity detection with smooth portable cavity meshes.

Uses local bounding-box atom stamping + 13-axis LIGSITE-style opposite ray
burial scanning + 3D connected-component flood-fill clustering, returning
ranked cavities with druggability metrics, lining residues, overlapping bound
ligands, focus cameras, and gzipped ``<f4``/``<u4`` triangle cavity meshes.
"""

from __future__ import annotations

import math
import time
from collections import deque
from dataclasses import dataclass

from moleculens.compute.protein.constants import VDW_RADII
from moleculens.compute.protein.contacts import SpatialGrid
from moleculens.compute.protein.geometry import CameraPose, Vec3, compute_camera_pose
from moleculens.compute.protein.mesh_utils import (
    ExtractedMesh,
    MeshBackend,
    extract_isosurface_mesh,
)
from moleculens.compute.protein.parser import (
    ParsedStructure,
    ProteinAnalysisError,
    parse_protein_structure,
)

# 13 unique ray axes covering all 26 neighbor directions (3 cardinal + 6 face-diag + 4 space-diag)
_RAY_AXES: tuple[tuple[int, int, int], ...] = (
    (1, 0, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 1, 0),
    (1, -1, 0),
    (1, 0, 1),
    (1, 0, -1),
    (0, 1, 1),
    (0, 1, -1),
    (1, 1, 1),
    (1, 1, -1),
    (1, -1, 1),
    (1, -1, -1),
)

_MAX_GRID_DIM = 110


@dataclass(frozen=True)
class DetectedPocket:
    """One ranked binding pocket cavity with biological annotations and optional mesh."""

    rank: int
    id: str
    volume_angstrom3: float
    voxel_count: int
    mean_enclosure_axes: float
    druggability_score: float
    hydrophobic_fraction: float
    polar_fraction: float
    charged_fraction: float
    centroid: Vec3
    bounding_radius_angstrom: float
    focus_camera: CameraPose
    lining_residue_indices: tuple[int, ...]
    contained_ligand_indices: tuple[int, ...]
    mesh: ExtractedMesh | None


@dataclass(frozen=True)
class PocketDetectionResult:
    """Full cavity detection payload for a macromolecule."""

    structure_sha256: str
    grid_spacing_angstrom: float
    effective_spacing_angstrom: float
    min_enclosure_axes: int
    mesh_backend: MeshBackend | None
    pockets: tuple[DetectedPocket, ...]
    compute_time_ms: float


def _build_cluster_mesh(
    cluster: list[tuple[int, int, int]],
    origin: Vec3,
    spacing: float,
    *,
    prefer_marching_cubes: bool,
) -> ExtractedMesh | None:
    """Build a tight-cropped smooth signed distance field mesh around one pocket cluster."""
    if len(cluster) < 4:
        return None
    min_i = min(c[0] for c in cluster) - 2
    max_i = max(c[0] for c in cluster) + 2
    min_j = min(c[1] for c in cluster) - 2
    max_j = max(c[1] for c in cluster) + 2
    min_k = min(c[2] for c in cluster) - 2
    max_k = max(c[2] for c in cluster) + 2

    lnx = max_i - min_i + 1
    lny = max_j - min_j + 1
    lnz = max_k - min_k + 1
    sy = lnz
    sx = lny * lnz

    # Binary occupancy -> 1-pass box blur -> smooth isosurface at -0.05 (inside negative)
    occ = [0.0] * (lnx * lny * lnz)
    for gi, gj, gk in cluster:
        occ[(gi - min_i) * sx + (gj - min_j) * sy + (gk - min_k)] = 1.0

    # 3x3x3 Gaussian-like kernel weights (center=8, face=4, edge=2, corner=1 -> sum=64)
    sdf = [1.0] * (lnx * lny * lnz)
    for i in range(1, lnx - 1):
        for j in range(1, lny - 1):
            for k in range(1, lnz - 1):
                acc = 0.0
                for di in (-1, 0, 1):
                    for dj in (-1, 0, 1):
                        for dk in (-1, 0, 1):
                            w = 1 << (3 - abs(di) - abs(dj) - abs(dk))
                            acc += w * occ[(i + di) * sx + (j + dj) * sy + (k + dk)]
                density = acc / 64.0
                # Negative inside pocket (density > 0.35), positive outside
                sdf[i * sx + j * sy + k] = 0.35 - density

    local_origin = (
        origin[0] + min_i * spacing,
        origin[1] + min_j * spacing,
        origin[2] + min_k * spacing,
    )
    return extract_isosurface_mesh(
        sdf,
        (lnx, lny, lnz),
        local_origin,
        (spacing, spacing, spacing),
        level=0.0,
        prefer_marching_cubes=prefer_marching_cubes,
    )


def _druggability_score(
    volume: float,
    mean_enclosure: float,
    hydrophobic_fraction: float,
) -> float:
    """Transparent [0, 1] heuristic combining pocket volume, enclosure, and hydrophobicity."""
    # Optimal small-molecule pocket volume around 250-1200 A^3
    if volume < 100.0:
        vol_term = volume / 100.0 * 0.4
    elif volume <= 1200.0:
        vol_term = 0.4 + 0.6 * min(1.0, (volume - 100.0) / 350.0)
    else:
        vol_term = max(0.5, 1.0 - (volume - 1200.0) / 4000.0)

    enclosure_term = min(1.0, max(0.0, (mean_enclosure - 3.0) / 7.0))
    # Amphiphilic pockets with ~35-70% hydrophobic lining score highest
    hydro_term = max(0.2, 1.0 - abs(hydrophobic_fraction - 0.55) * 1.4)

    score = 0.45 * vol_term + 0.30 * enclosure_term + 0.25 * hydro_term
    return round(max(0.0, min(1.0, score)), 3)


def detect_protein_pockets(
    structure_content: str,
    *,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    grid_spacing: float = 1.2,
    min_enclosure_axes: int = 5,
    min_volume_angstrom3: float = 50.0,
    max_pockets: int = 8,
    include_meshes: bool = True,
    prefer_gemmi: bool = True,
    prefer_marching_cubes: bool = True,
) -> PocketDetectionResult:
    """Detect buried binding pockets/cavities and extract smooth cavity meshes."""
    if not 0.6 <= grid_spacing <= 2.5:
        raise ProteinAnalysisError(
            "grid_spacing must be between 0.6 and 2.5 A", "invalid_parameters"
        )
    if not 3 <= min_enclosure_axes <= 12:
        raise ProteinAnalysisError(
            "min_enclosure_axes must be between 3 and 12", "invalid_parameters"
        )
    if not 10.0 <= min_volume_angstrom3 <= 5000.0:
        raise ProteinAnalysisError(
            "min_volume_angstrom3 must be between 10 and 5000", "invalid_parameters"
        )
    if not 1 <= max_pockets <= 25:
        raise ProteinAnalysisError("max_pockets must be between 1 and 25", "invalid_parameters")

    t0 = time.monotonic()
    structure: ParsedStructure = parse_protein_structure(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        include_waters=False,
        prefer_gemmi=prefer_gemmi,
    )

    # Use polymer heavy atoms for occlusion mask so holo pockets occupied by ligands stay detectable!
    protein_atoms = [
        a
        for a in structure.atoms
        if not a.is_hydrogen
        and structure.residues[a.residue_index].entity_kind
        in ("polymer_protein", "polymer_nucleic")
    ]
    if len(protein_atoms) < 10:
        return PocketDetectionResult(
            structure_sha256=structure.structure_sha256,
            grid_spacing_angstrom=grid_spacing,
            effective_spacing_angstrom=grid_spacing,
            min_enclosure_axes=min_enclosure_axes,
            mesh_backend=None,
            pockets=(),
            compute_time_ms=round((time.monotonic() - t0) * 1000.0, 2),
        )

    pad = 2.5
    min_x = min(a.x for a in protein_atoms) - pad
    min_y = min(a.y for a in protein_atoms) - pad
    min_z = min(a.z for a in protein_atoms) - pad
    max_x = max(a.x for a in protein_atoms) + pad
    max_y = max(a.y for a in protein_atoms) + pad
    max_z = max(a.z for a in protein_atoms) + pad

    span_x = max_x - min_x
    span_y = max_y - min_y
    span_z = max_z - min_z
    max_span = max(span_x, span_y, span_z)

    eff_spacing = grid_spacing
    if max_span / eff_spacing > _MAX_GRID_DIM - 2:
        eff_spacing = max_span / (_MAX_GRID_DIM - 2)

    nx = max(4, int(math.ceil(span_x / eff_spacing)) + 1)
    ny = max(4, int(math.ceil(span_y / eff_spacing)) + 1)
    nz = max(4, int(math.ceil(span_z / eff_spacing)) + 1)
    sy = nz
    sx = ny * nz
    total_voxels = nx * ny * nz

    # Local-box atom stamping: O(N_atoms * r^3)
    occupied = bytearray(total_voxels)
    inv_s = 1.0 / eff_spacing
    for a in protein_atoms:
        rad = VDW_RADII.get(a.element, 1.70) + 0.25
        r2 = rad * rad
        gx = (a.x - min_x) * inv_s
        gy = (a.y - min_y) * inv_s
        gz = (a.z - min_z) * inv_s
        r_vox = int(math.ceil(rad * inv_s))
        i0 = max(0, int(math.floor(gx)) - r_vox)
        i1 = min(nx - 1, int(math.ceil(gx)) + r_vox)
        j0 = max(0, int(math.floor(gy)) - r_vox)
        j1 = min(ny - 1, int(math.ceil(gy)) + r_vox)
        k0 = max(0, int(math.floor(gz)) - r_vox)
        k1 = min(nz - 1, int(math.ceil(gz)) + r_vox)

        for i in range(i0, i1 + 1):
            dx = (min_x + i * eff_spacing) - a.x
            dx2 = dx * dx
            if dx2 > r2:
                continue
            ix = i * sx
            for j in range(j0, j1 + 1):
                dy = (min_y + j * eff_spacing) - a.y
                dxy2 = dx2 + dy * dy
                if dxy2 > r2:
                    continue
                ij = ix + j * sy
                for k in range(k0, k1 + 1):
                    dz = (min_z + k * eff_spacing) - a.z
                    if dxy2 + dz * dz <= r2:
                        occupied[ij + k] = 1

    # 13-axis LIGSITE-style opposite ray scan using O(V) line sweeps per axis!
    # Along each axis direction d, any exterior voxel between two protein voxels gets +1 enclosure!
    enclosure = bytearray(total_voxels)
    max_gap_steps = max(2, int(round(16.0 / eff_spacing)))

    for dx_a, dy_a, dz_a in _RAY_AXES:
        # Determine starting boundary faces for this ray direction
        starts: list[tuple[int, int, int]] = []
        i_edge = 0 if dx_a >= 0 else nx - 1
        j_edge = 0 if dy_a >= 0 else ny - 1
        k_edge = 0 if dz_a >= 0 else nz - 1

        if dx_a != 0:
            for j in range(ny):
                for k in range(nz):
                    starts.append((i_edge, j, k))
        if dy_a != 0:
            for i in range(nx):
                if dx_a != 0 and i == i_edge:
                    continue
                for k in range(nz):
                    starts.append((i, j_edge, k))
        if dz_a != 0:
            for i in range(nx):
                if dx_a != 0 and i == i_edge:
                    continue
                for j in range(ny):
                    if dy_a != 0 and j == j_edge:
                        continue
                    starts.append((i, j, k_edge))

        for si, sj, sk in starts:
            ci, cj, ck = si, sj, sk
            seen_protein = False
            gap_indices: list[int] = []
            while 0 <= ci < nx and 0 <= cj < ny and 0 <= ck < nz:
                vidx = ci * sx + cj * sy + ck
                if occupied[vidx]:
                    if seen_protein and 0 < len(gap_indices) <= max_gap_steps:
                        for g in gap_indices:
                            enclosure[g] += 1
                    gap_indices.clear()
                    seen_protein = True
                elif seen_protein:
                    gap_indices.append(vidx)
                    if len(gap_indices) > max_gap_steps:
                        # Too wide to be a bounded cleft along this ray
                        gap_indices.clear()
                        seen_protein = False
                ci += dx_a
                cj += dy_a
                ck += dz_a

    # 6-connected BFS clustering of buried solvent voxels
    visited = bytearray(total_voxels)
    voxel_vol = eff_spacing**3
    min_voxels = max(4, int(math.ceil(min_volume_angstrom3 / voxel_vol)))
    raw_clusters: list[tuple[list[tuple[int, int, int]], float]] = []

    for i in range(1, nx - 1):
        ix = i * sx
        for j in range(1, ny - 1):
            ij = ix + j * sy
            for k in range(1, nz - 1):
                vidx = ij + k
                if visited[vidx] or occupied[vidx] or enclosure[vidx] < min_enclosure_axes:
                    continue
                q: deque[tuple[int, int, int]] = deque([(i, j, k)])
                visited[vidx] = 1
                cluster: list[tuple[int, int, int]] = []
                enc_sum = 0
                while q:
                    ci, cj, ck = q.popleft()
                    cluster.append((ci, cj, ck))
                    enc_sum += enclosure[ci * sx + cj * sy + ck]
                    for ni, nj, nk in (
                        (ci - 1, cj, ck),
                        (ci + 1, cj, ck),
                        (ci, cj - 1, ck),
                        (ci, cj + 1, ck),
                        (ci, cj, ck - 1),
                        (ci, cj, ck + 1),
                    ):
                        if 0 <= ni < nx and 0 <= nj < ny and 0 <= nk < nz:
                            nidx = ni * sx + nj * sy + nk
                            if (
                                not visited[nidx]
                                and not occupied[nidx]
                                and enclosure[nidx] >= min_enclosure_axes
                            ):
                                visited[nidx] = 1
                                q.append((ni, nj, nk))
                if len(cluster) >= min_voxels:
                    raw_clusters.append((cluster, enc_sum / len(cluster)))

    # Sort largest pockets first
    raw_clusters.sort(key=lambda item: (-len(item[0]), -item[1]))
    raw_clusters = raw_clusters[:max_pockets]

    # Spatial grids for lining residue & ligand overlap queries
    prot_grid: SpatialGrid[int] = SpatialGrid(cell_size=4.5)
    for a in protein_atoms:
        prot_grid.insert((a.x, a.y, a.z), a.residue_index)

    lig_grid: SpatialGrid[int] = SpatialGrid(cell_size=3.0)
    for lig in structure.ligands:
        for a_idx in lig.atom_indices:
            la = structure.atoms[a_idx]
            if not la.is_hydrogen:
                lig_grid.insert((la.x, la.y, la.z), lig.index)

    origin: Vec3 = (min_x, min_y, min_z)
    pockets: list[DetectedPocket] = []
    mesh_backend: MeshBackend | None = None

    for rank, (cluster, mean_enc) in enumerate(raw_clusters, start=1):
        pts = [
            (min_x + ci * eff_spacing, min_y + cj * eff_spacing, min_z + ck * eff_spacing)
            for ci, cj, ck in cluster
        ]
        centroid, radius, cam = compute_camera_pose(pts, padding_factor=1.45, min_radius=4.5)
        volume = round(len(cluster) * voxel_vol, 2)

        lining_res: set[int] = set()
        contained_ligs: set[int] = set()
        for pt in pts:
            for _, _, r_idx in prot_grid.query(pt, 4.5):
                lining_res.add(r_idx)
            for _, _, l_idx in lig_grid.query(pt, 2.5):
                contained_ligs.add(l_idx)

        lining_sorted = tuple(sorted(lining_res))
        n_lin = len(lining_sorted)
        if n_lin > 0:
            n_hydro = sum(
                1
                for r in lining_sorted
                if structure.residues[r].chem_class
                in ("hydrophobic_aliphatic", "aromatic", "sulfur")
            )
            n_polar = sum(
                1 for r in lining_sorted if structure.residues[r].chem_class == "polar_uncharged"
            )
            n_charged = sum(
                1 for r in lining_sorted if structure.residues[r].chem_class in ("acidic", "basic")
            )
            hydro_frac = round(n_hydro / n_lin, 3)
            polar_frac = round(n_polar / n_lin, 3)
            charged_frac = round(n_charged / n_lin, 3)
        else:
            hydro_frac = polar_frac = charged_frac = 0.0

        mesh: ExtractedMesh | None = None
        if include_meshes:
            mesh = _build_cluster_mesh(
                cluster,
                origin,
                eff_spacing,
                prefer_marching_cubes=prefer_marching_cubes,
            )
            if mesh is not None and mesh_backend is None:
                mesh_backend = mesh.backend

        pockets.append(
            DetectedPocket(
                rank=rank,
                id=f"pocket_{rank}",
                volume_angstrom3=volume,
                voxel_count=len(cluster),
                mean_enclosure_axes=round(mean_enc, 2),
                druggability_score=_druggability_score(volume, mean_enc, hydro_frac),
                hydrophobic_fraction=hydro_frac,
                polar_fraction=polar_frac,
                charged_fraction=charged_frac,
                centroid=centroid,
                bounding_radius_angstrom=radius,
                focus_camera=cam,
                lining_residue_indices=lining_sorted,
                contained_ligand_indices=tuple(sorted(contained_ligs)),
                mesh=mesh,
            )
        )

    return PocketDetectionResult(
        structure_sha256=structure.structure_sha256,
        grid_spacing_angstrom=grid_spacing,
        effective_spacing_angstrom=round(eff_spacing, 4),
        min_enclosure_axes=min_enclosure_axes,
        mesh_backend=mesh_backend,
        pockets=tuple(pockets),
        compute_time_ms=round((time.monotonic() - t0) * 1000.0, 2),
    )
