"""Fast pH-aware Debye-Huckel screened-Coulomb electrostatics for proteins and pockets.

Generates a smooth molecular surface mesh (whole protein or high-resolution
local binding pocket) using local-box SDF stamping, evaluates screened
electrostatic potential at every vertex, and emits per-vertex ``residueIndex``
``<u4`` buffers so Web and native Swift Metal clients can switch color lenses
(ESP, hydrophobicity, pLDDT, chemistry, hover) in O(1) without rebuilding meshes.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

from moleculens.compute.protein.constants import (
    RESIDUE_ALIASES,
    VDW_RADII,
    charge_at_ph,
    resolve_amino_acid,
)
from moleculens.compute.protein.contacts import SpatialGrid
from moleculens.compute.protein.geometry import Vec3
from moleculens.compute.protein.mesh_utils import (
    ExtractedMesh,
    MeshBackend,
    extract_isosurface_mesh,
)
from moleculens.compute.protein.parser import (
    ParsedAtom,
    ParsedStructure,
    ProteinAnalysisError,
    pack_float32_b64,
    pack_uint32_b64,
    parse_protein_structure,
)

# Coulomb constant in (kcal/mol/e) * Angstrom
_COULOMB_CONST = 332.06371
# Debye inverse length factor at 298 K in water: kappa (1/A) = 0.329 * sqrt(I [mol/L])
_DEBYE_FACTOR_298K = 0.329
_MAX_SURFACE_GRID_DIM = 96

# Default biological ion formal charges when PDB formal_charge column is blank
_DEFAULT_ION_CHARGES: dict[str, float] = {
    "ZN": 2.0,
    "MG": 2.0,
    "CA": 2.0,
    "FE": 2.0,
    "MN": 2.0,
    "CU": 2.0,
    "CO": 2.0,
    "NI": 2.0,
    "CD": 2.0,
    "NA": 1.0,
    "K": 1.0,
    "CL": -1.0,
    "BR": -1.0,
    "I": -1.0,
    "F": -1.0,
}


@dataclass(frozen=True)
class ProteinElectrostaticsResult:
    """Screened-Coulomb ESP surface mesh + per-vertex residue index map."""

    structure_sha256: str
    charge_model: str
    mesh_backend: MeshBackend
    ph: float
    ionic_strength_molar: float
    dielectric: float
    probe_radius_angstrom: float
    grid_spacing_angstrom: float
    effective_spacing_angstrom: float
    net_charge: float
    region_residue_indices: tuple[int, ...]
    vertices_b64: str
    normals_b64: str
    indices_b64: str
    potential_b64: str
    vertex_residue_indices_b64: str
    vertex_count: int
    triangle_count: int
    pot_min: float
    pot_max: float
    pot_p05: float
    pot_p95: float
    compute_time_ms: float


def _assign_residue_template_charges(
    structure: ParsedStructure,
    ph: float,
    include_ligands: bool,
) -> list[float]:
    """Assign united-atom pH-aware partial charges (strictly conserving residue charge)."""
    charges = [0.0] * len(structure.atoms)

    for res in structure.residues:
        if res.entity_kind == "water":
            continue
        if res.entity_kind == "ion":
            if not include_ligands:
                continue
            for idx in res.atom_indices:
                a = structure.atoms[idx]
                charges[idx] = (
                    float(a.formal_charge)
                    if a.formal_charge != 0
                    else _DEFAULT_ION_CHARGES.get(a.element, 0.0)
                )
            continue
        if res.entity_kind == "ligand":
            if not include_ligands:
                continue
            for idx in res.atom_indices:
                a = structure.atoms[idx]
                if a.formal_charge != 0:
                    charges[idx] = float(a.formal_charge)
            continue
        if res.entity_kind != "polymer_protein":
            continue

        amap = res.atom_map
        # Backbone neutral dipole (condensed amide H onto N): sum = 0.00
        if "N" in amap and "CA" in amap and "C" in amap and "O" in amap:
            charges[amap["N"]] = -0.15
            charges[amap["CA"]] = 0.05
            charges[amap["C"]] = 0.55
            charges[amap["O"]] = -0.45

        canonical = RESIDUE_ALIASES.get(res.res_name, res.res_name)
        aa = resolve_amino_acid(res.res_name)
        q_ion = charge_at_ph(aa, ph)

        # Polar neutral sidechain dipoles + Henderson-Hasselbalch ionizable groups
        if canonical == "ASP":
            if {"CG", "OD1", "OD2"}.issubset(amap):
                charges[amap["CG"]] = 0.40 + 0.20 * q_ion
                charges[amap["OD1"]] = -0.20 + 0.40 * q_ion
                charges[amap["OD2"]] = -0.20 + 0.40 * q_ion
        elif canonical == "GLU":
            if {"CD", "OE1", "OE2"}.issubset(amap):
                charges[amap["CD"]] = 0.40 + 0.20 * q_ion
                charges[amap["OE1"]] = -0.20 + 0.40 * q_ion
                charges[amap["OE2"]] = -0.20 + 0.40 * q_ion
        elif canonical == "LYS":
            if {"CE", "NZ"}.issubset(amap):
                charges[amap["CE"]] = 0.25 * q_ion
                charges[amap["NZ"]] = 0.75 * q_ion
            elif "NZ" in amap:
                charges[amap["NZ"]] = q_ion
        elif canonical == "ARG":
            if {"CZ", "NE", "NH1", "NH2"}.issubset(amap):
                charges[amap["CZ"]] = 0.34 * q_ion
                charges[amap["NE"]] = 0.16 * q_ion
                charges[amap["NH1"]] = 0.25 * q_ion
                charges[amap["NH2"]] = 0.25 * q_ion
            elif "CZ" in amap:
                charges[amap["CZ"]] = q_ion
        elif canonical == "HIS":
            if {"ND1", "NE2", "CE1"}.issubset(amap):
                charges[amap["ND1"]] = 0.35 * q_ion
                charges[amap["NE2"]] = 0.35 * q_ion
                charges[amap["CE1"]] = 0.30 * q_ion
        elif canonical == "TYR":
            if {"CZ", "OH"}.issubset(amap):
                charges[amap["CZ"]] = 0.20 + 0.20 * q_ion
                charges[amap["OH"]] = -0.20 + 0.80 * q_ion
        elif canonical == "CYS":
            if {"CB", "SG"}.issubset(amap):
                charges[amap["CB"]] = 0.10 + 0.15 * q_ion
                charges[amap["SG"]] = -0.10 + 0.85 * q_ion
        elif canonical == "SER":
            if {"CB", "OG"}.issubset(amap):
                charges[amap["CB"]] = 0.20
                charges[amap["OG"]] = -0.20
        elif canonical == "THR":
            if {"CB", "OG1"}.issubset(amap):
                charges[amap["CB"]] = 0.20
                charges[amap["OG1"]] = -0.20
        elif canonical == "ASN":
            if {"CG", "OD1", "ND2"}.issubset(amap):
                charges[amap["CG"]] = 0.35
                charges[amap["OD1"]] = -0.55
                charges[amap["ND2"]] = 0.20
        elif canonical == "GLN":
            if {"CD", "OE1", "NE2"}.issubset(amap):
                charges[amap["CD"]] = 0.35
                charges[amap["OE1"]] = -0.55
                charges[amap["NE2"]] = 0.20
        elif canonical == "TRP" and {"NE1", "CD1", "CE2"}.issubset(amap):
            charges[amap["NE1"]] = 0.15
            charges[amap["CD1"]] = -0.075
            charges[amap["CE2"]] = -0.075

        # C-terminal carboxylate OXT
        if "OXT" in amap and "O" in amap and "C" in amap:
            q_cterm = -1.0 / (1.0 + 10.0 ** (3.1 - ph))
            charges[amap["C"]] += 0.20 * q_cterm
            charges[amap["O"]] += 0.40 * q_cterm
            charges[amap["OXT"]] += 0.40 * q_cterm

    return charges


def _percentile(sorted_vals: list[float], pct: float) -> float:
    if not sorted_vals:
        return 0.0
    n = len(sorted_vals)
    if n == 1:
        return sorted_vals[0]
    pos = (pct / 100.0) * (n - 1)
    lo = int(math.floor(pos))
    hi = min(n - 1, lo + 1)
    frac = pos - lo
    return sorted_vals[lo] * (1.0 - frac) + sorted_vals[hi] * frac


def compute_protein_electrostatics(
    structure_content: str,
    *,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    ph: float = 7.4,
    ionic_strength_molar: float = 0.15,
    dielectric: float = 4.0,
    grid_spacing: float = 0.8,
    probe_radius: float = 1.4,
    softening_epsilon: float = 0.5,
    focus_residue_indices: list[int] | None = None,
    region_margin_angstrom: float = 6.0,
    include_ligands_in_surface: bool = False,
    include_ligands_in_potential: bool = True,
    cutoff_angstrom: float = 18.0,
    prefer_gemmi: bool = True,
    prefer_marching_cubes: bool = True,
) -> ProteinElectrostaticsResult:
    """Compute molecular surface mesh colored by screened-Coulomb ESP + residue IDs."""
    if not 0.0 <= ph <= 14.0:
        raise ProteinAnalysisError("pH must be between 0.0 and 14.0", "invalid_parameters")
    if not 0.0 <= ionic_strength_molar <= 2.0:
        raise ProteinAnalysisError(
            "ionic_strength_molar must be in [0.0, 2.0]", "invalid_parameters"
        )
    if not 1.0 <= dielectric <= 80.0:
        raise ProteinAnalysisError("dielectric must be in [1.0, 80.0]", "invalid_parameters")
    if not 0.25 <= grid_spacing <= 2.5:
        raise ProteinAnalysisError("grid_spacing must be in [0.25, 2.5]", "invalid_parameters")
    if not 0.0 <= probe_radius <= 4.0:
        raise ProteinAnalysisError("probe_radius must be in [0.0, 4.0]", "invalid_parameters")
    if not 0.1 <= softening_epsilon <= 2.5:
        raise ProteinAnalysisError("softening_epsilon must be in [0.1, 2.5]", "invalid_parameters")

    t0 = time.monotonic()
    structure = parse_protein_structure(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        include_waters=False,
        ph=ph,
        prefer_gemmi=prefer_gemmi,
    )

    charges = _assign_residue_template_charges(
        structure,
        ph=ph,
        include_ligands=include_ligands_in_potential,
    )

    # Select atoms forming the surface
    surface_atoms: list[ParsedAtom] = []
    for a in structure.atoms:
        if a.is_hydrogen:
            continue
        ek = structure.residues[a.residue_index].entity_kind
        if (
            ek in ("polymer_protein", "polymer_nucleic")
            or include_ligands_in_surface
            and ek in ("ligand", "ion")
        ):
            surface_atoms.append(a)

    if not surface_atoms:
        raise ProteinAnalysisError(
            "No heavy atoms available for protein surface generation", "empty_structure"
        )

    # Determine bounding box (either focused pocket region or entire macromolecule)
    region_res_sorted: tuple[int, ...] = ()
    if focus_residue_indices:
        unique_focus = sorted(set(focus_residue_indices))
        for r_idx in unique_focus:
            if not 0 <= r_idx < len(structure.residues):
                raise ProteinAnalysisError(
                    f"focus_residue_indices entry {r_idx} out of range",
                    "invalid_residue_index",
                )
        region_res_sorted = tuple(unique_focus)
        focus_atoms = [
            structure.atoms[i]
            for r_idx in unique_focus
            for i in structure.residues[r_idx].atom_indices
        ]
        if not focus_atoms:
            raise ProteinAnalysisError("Focused residues contain no atoms", "empty_selection")
        pad = region_margin_angstrom + probe_radius
        min_x = min(a.x for a in focus_atoms) - pad
        min_y = min(a.y for a in focus_atoms) - pad
        min_z = min(a.z for a in focus_atoms) - pad
        max_x = max(a.x for a in focus_atoms) + pad
        max_y = max(a.y for a in focus_atoms) + pad
        max_z = max(a.z for a in focus_atoms) + pad

        # Filter surface atoms to those whose sphere intersects the focused box
        max_rad = max(VDW_RADII.get(a.element, 1.70) for a in surface_atoms) + probe_radius + 1.5
        box_surface_atoms = [
            a
            for a in surface_atoms
            if (min_x - max_rad <= a.x <= max_x + max_rad)
            and (min_y - max_rad <= a.y <= max_y + max_rad)
            and (min_z - max_rad <= a.z <= max_z + max_rad)
        ]
        if not box_surface_atoms:
            raise ProteinAnalysisError(
                "No protein surface atoms within focused region", "empty_selection"
            )
    else:
        pad = probe_radius + 2.5
        min_x = min(a.x for a in surface_atoms) - pad
        min_y = min(a.y for a in surface_atoms) - pad
        min_z = min(a.z for a in surface_atoms) - pad
        max_x = max(a.x for a in surface_atoms) + pad
        max_y = max(a.y for a in surface_atoms) + pad
        max_z = max(a.z for a in surface_atoms) + pad
        box_surface_atoms = surface_atoms

    span_x = max_x - min_x
    span_y = max_y - min_y
    span_z = max_z - min_z
    max_span = max(span_x, span_y, span_z)

    eff_spacing = grid_spacing
    if max_span / eff_spacing > _MAX_SURFACE_GRID_DIM - 2:
        eff_spacing = max_span / (_MAX_SURFACE_GRID_DIM - 2)

    nx = max(4, int(math.ceil(span_x / eff_spacing)) + 1)
    ny = max(4, int(math.ceil(span_y / eff_spacing)) + 1)
    nz = max(4, int(math.ceil(span_z / eff_spacing)) + 1)
    sy = nz
    sx = ny * nz

    # Local-box SDF stamping: initialize to positive exterior value (+4.0 A), stamp each atom locally
    band_margin = max(2.0, eff_spacing * 2.5)
    sdf = [band_margin] * (nx * ny * nz)
    inv_s = 1.0 / eff_spacing

    for a in box_surface_atoms:
        rad = VDW_RADII.get(a.element, 1.70) + probe_radius
        reach = rad + band_margin
        reach2 = reach * reach
        gx = (a.x - min_x) * inv_s
        gy = (a.y - min_y) * inv_s
        gz = (a.z - min_z) * inv_s
        r_vox = int(math.ceil(reach * inv_s))
        i0 = max(0, int(math.floor(gx)) - r_vox)
        i1 = min(nx - 1, int(math.ceil(gx)) + r_vox)
        j0 = max(0, int(math.floor(gy)) - r_vox)
        j1 = min(ny - 1, int(math.ceil(gy)) + r_vox)
        k0 = max(0, int(math.floor(gz)) - r_vox)
        k1 = min(nz - 1, int(math.ceil(gz)) + r_vox)

        for i in range(i0, i1 + 1):
            dx = (min_x + i * eff_spacing) - a.x
            dx2 = dx * dx
            if dx2 > reach2:
                continue
            ix = i * sx
            for j in range(j0, j1 + 1):
                dy = (min_y + j * eff_spacing) - a.y
                dxy2 = dx2 + dy * dy
                if dxy2 > reach2:
                    continue
                ij = ix + j * sy
                for k in range(k0, k1 + 1):
                    dz = (min_z + k * eff_spacing) - a.z
                    d2 = dxy2 + dz * dz
                    if d2 <= reach2:
                        val = math.sqrt(d2) - rad
                        idx_g = ij + k
                        if val < sdf[idx_g]:
                            sdf[idx_g] = val

    mesh: ExtractedMesh | None = extract_isosurface_mesh(
        sdf,
        (nx, ny, nz),
        (min_x, min_y, min_z),
        (eff_spacing, eff_spacing, eff_spacing),
        level=0.0,
        prefer_marching_cubes=prefer_marching_cubes,
    )
    if mesh is None:
        raise ProteinAnalysisError("Failed to extract molecular surface mesh", "surface_failed")

    # Map every surface vertex to its nearest surface atom's residueIndex (for O(1) GPU LUT recoloring)
    surf_grid: SpatialGrid[tuple[int, float]] = SpatialGrid(cell_size=max(3.5, probe_radius + 2.5))
    for a in box_surface_atoms:
        surf_grid.insert(
            (a.x, a.y, a.z), (a.residue_index, VDW_RADII.get(a.element, 1.70) + probe_radius)
        )

    vertex_res_indices: list[int] = []
    search_r = probe_radius + 3.5
    fallback_res = box_surface_atoms[0].residue_index
    for vp in mesh.vertex_positions:
        hits = surf_grid.query(vp, search_r)
        if not hits:
            hits = surf_grid.query(vp, search_r * 2.5)
        if hits:
            # Choose atom with smallest signed surface distance (dist - effective_radius)
            best_res = min(hits, key=lambda h: h[0] - h[2][1])[2][0]
            vertex_res_indices.append(best_res)
        else:
            vertex_res_indices.append(fallback_res)

    # Evaluate Debye-Huckel screened Coulomb potential at surface vertices
    kappa = _DEBYE_FACTOR_298K * math.sqrt(ionic_strength_molar)
    prefactor = _COULOMB_CONST / dielectric
    eps_sq = softening_epsilon * softening_epsilon

    charged_atoms: list[tuple[Vec3, float]] = [
        ((a.x, a.y, a.z), charges[a.index]) for a in structure.atoms if abs(charges[a.index]) > 1e-6
    ]

    potentials: list[float] = []
    if len(charged_atoms) <= 600:
        for vp in mesh.vertex_positions:
            vx, vy, vz = vp
            acc = 0.0
            for (ax, ay, az), q in charged_atoms:
                dx = vx - ax
                dy = vy - ay
                dz = vz - az
                r2 = dx * dx + dy * dy + dz * dz
                r = math.sqrt(r2)
                acc += q * math.exp(-kappa * r) / math.sqrt(r2 + eps_sq)
            potentials.append(prefactor * acc)
    else:
        q_grid: SpatialGrid[float] = SpatialGrid(cell_size=max(4.5, cutoff_angstrom * 0.5))
        for pos, q in charged_atoms:
            q_grid.insert(pos, q)
        for vp in mesh.vertex_positions:
            acc = 0.0
            for r, _, q in q_grid.query(vp, cutoff_angstrom):
                acc += q * math.exp(-kappa * r) / math.sqrt(r * r + eps_sq)
            potentials.append(prefactor * acc)

    sorted_pot = sorted(potentials)
    pot_min = round(sorted_pot[0], 4)
    pot_max = round(sorted_pot[-1], 4)
    pot_p05 = round(_percentile(sorted_pot, 5.0), 4)
    pot_p95 = round(_percentile(sorted_pot, 95.0), 4)
    net_charge = round(sum(charges), 3)

    return ProteinElectrostaticsResult(
        structure_sha256=structure.structure_sha256,
        charge_model="amber-condensed-ph",
        mesh_backend=mesh.backend,
        ph=ph,
        ionic_strength_molar=ionic_strength_molar,
        dielectric=dielectric,
        probe_radius_angstrom=probe_radius,
        grid_spacing_angstrom=grid_spacing,
        effective_spacing_angstrom=round(eff_spacing, 4),
        net_charge=net_charge,
        region_residue_indices=region_res_sorted,
        vertices_b64=mesh.vertices_b64,
        normals_b64=mesh.normals_b64,
        indices_b64=mesh.indices_b64,
        potential_b64=pack_float32_b64(potentials),
        vertex_residue_indices_b64=pack_uint32_b64(vertex_res_indices),
        vertex_count=mesh.vertex_count,
        triangle_count=mesh.triangle_count,
        pot_min=pot_min,
        pot_max=pot_max,
        pot_p05=pot_p05,
        pot_p95=pot_p95,
        compute_time_ms=round((time.monotonic() - t0) * 1000.0, 2),
    )
