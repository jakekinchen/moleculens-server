"""QM Zoom subsystem extractor bridging protein binding sites to Psi4 and xTB.

Extracts a bound ligand (and optionally selected catalytic sidechains) in the
exact original protein Angstrom coordinate frame, adds valence-capping link
hydrogens across cleaved bonds, completes missing hydrogens, validates formal
charge and closed-shell electron parity, and produces a strict V2000 SDF
compatible with ``moleculens.compute.sdf_parser.parse_sdf``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

from moleculens.compute.protein.constants import (
    BACKBONE_ATOM_NAMES,
    METAL_ELEMENTS,
    RESIDUE_ALIASES,
)
from moleculens.compute.protein.geometry import (
    CameraPose,
    Vec3,
    compute_camera_pose,
    vec_add,
    vec_cross,
    vec_dist,
    vec_normalize,
    vec_scale,
    vec_sub,
)
from moleculens.compute.protein.parser import (
    ParsedAtom,
    ParsedResidue,
    ParsedStructure,
    ProteinAnalysisError,
    parse_protein_structure,
)
from moleculens.compute.sdf_parser import ELEMENTS, parse_sdf

QMZoomTargetKind = Literal["electrostatics", "orbital"]
QMZoomResidueScope = Literal["sidechain_cap", "full_residue_cap"]
QMZoomAtomOrigin = Literal["protein", "ligand", "valence_cap", "added_hydrogen"]

MAX_QM_ZOOM_ORBITAL_ATOMS = 60
MAX_QM_ZOOM_ESP_ATOMS = 120
_LINK_CH_LENGTH = 1.09  # Ideal C-H cap distance (Angstrom)
_LINK_NH_LENGTH = 1.01  # Ideal N-H cap distance (Angstrom)
_LINK_OH_LENGTH = 0.96  # Ideal O-H cap distance (Angstrom)
_LINK_SH_LENGTH = 1.34  # Ideal S-H cap distance (Angstrom)

_ELEM_TO_Z: dict[str, int] = {el.upper(): idx + 1 for idx, el in enumerate(ELEMENTS)}
_ELEM_CANONICAL: dict[str, str] = {el.upper(): el for el in ELEMENTS}

# Standard heavy-atom bond orders for canonical amino acid sidechains & backbone
_AA_DOUBLE_BONDS: dict[str, frozenset[frozenset[str]]] = {
    "ARG": frozenset({frozenset(("CZ", "NH2"))}),
    "ASN": frozenset({frozenset(("CG", "OD1"))}),
    "ASP": frozenset({frozenset(("CG", "OD1"))}),
    "GLN": frozenset({frozenset(("CD", "OE1"))}),
    "GLU": frozenset({frozenset(("CD", "OE1"))}),
    "HIS": frozenset({frozenset(("CG", "CD2")), frozenset(("CE1", "ND1"))}),
    "PHE": frozenset(
        {frozenset(("CG", "CD1")), frozenset(("CE1", "CZ")), frozenset(("CE2", "CD2"))}
    ),
    "TRP": frozenset(
        {
            frozenset(("CG", "CD1")),
            frozenset(("CE2", "CD2")),
            frozenset(("CZ2", "CH2")),
            frozenset(("CZ3", "CE3")),
        }
    ),
    "TYR": frozenset(
        {frozenset(("CG", "CD1")), frozenset(("CE1", "CZ")), frozenset(("CE2", "CD2"))}
    ),
}

# Standard neutral heavy-atom valence targets for simple H completion
_NEUTRAL_VALENCE: dict[str, int] = {
    "C": 4,
    "N": 3,
    "O": 2,
    "S": 2,
    "P": 3,
    "F": 1,
    "CL": 1,
    "BR": 1,
    "I": 1,
    "B": 3,
    "SI": 4,
}


@dataclass(frozen=True)
class QMZoomAtomMapping:
    """Maps one extracted QM SDF atom (0-based) back to the source protein."""

    qm_atom_index: int
    element: str
    origin: QMZoomAtomOrigin
    source_atom_index: int | None
    source_residue_index: int | None
    atom_name: str
    coord: Vec3


@dataclass(frozen=True)
class QMZoomCappedBond:
    """Records one covalent bond cleaved during subsystem extraction and capped with H."""

    kept_source_atom_index: int
    removed_source_atom_index: int
    cap_qm_atom_index: int
    source_residue_index: int
    cap_coord: Vec3


@dataclass(frozen=True)
class QMZoomExtraction:
    """Validated V2000 SDF subsystem in original protein Angstrom coordinates."""

    structure_sha256: str
    target_kind: QMZoomTargetKind
    residue_scope: QMZoomResidueScope
    included_residue_indices: tuple[int, ...]
    sdf3d: str
    atom_count: int
    heavy_atom_count: int
    added_hydrogen_count: int
    cap_hydrogen_count: int
    total_charge: int
    multiplicity: int
    electron_count: int
    hydrogens_completed_by: Literal["rdkit", "geometry", "input_only"]
    atom_mappings: tuple[QMZoomAtomMapping, ...]
    capped_bonds: tuple[QMZoomCappedBond, ...]
    centroid: Vec3
    focus_camera: CameraPose


@dataclass
class _ExtractedAtom:
    element: str  # canonical mixed case ("C", "Cl", "H", ...)
    x: float
    y: float
    z: float
    formal_charge: int
    origin: QMZoomAtomOrigin
    source_atom_index: int | None
    source_residue_index: int | None
    atom_name: str


def _canonical_symbol(elem: str) -> str:
    sym = _ELEM_CANONICAL.get(elem.strip().upper())
    if sym is None:
        raise ProteinAnalysisError(
            f"Unsupported element symbol for QM Zoom: {elem!r}", "qm_zoom_unsupported_element"
        )
    return sym


def _link_bond_length(element_upper: str) -> float:
    if element_upper == "N":
        return _LINK_NH_LENGTH
    if element_upper == "O":
        return _LINK_OH_LENGTH
    if element_upper == "S":
        return _LINK_SH_LENGTH
    return _LINK_CH_LENGTH


def _build_adj(bonds: tuple[tuple[int, int], ...]) -> dict[int, list[int]]:
    adj: dict[int, list[int]] = {}
    for a, b in bonds:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    return adj


def _infer_bond_order(
    a: ParsedAtom,
    b: ParsedAtom,
    res_a: ParsedResidue,
    res_b: ParsedResidue,
    dist: float,
) -> int:
    """Infer integer covalent bond order (1, 2, or 3) deterministically."""
    if a.is_hydrogen or b.is_hydrogen:
        return 1

    # Backbone carbonyl C=O
    if res_a.index == res_b.index and res_a.entity_kind == "polymer_protein":
        pair = frozenset((a.name, b.name))
        if pair == frozenset(("C", "O")):
            return 2
        canonical = RESIDUE_ALIASES.get(res_a.res_name, res_a.res_name)
        if pair in _AA_DOUBLE_BONDS.get(canonical, frozenset()):
            return 2
        return 1

    # Ligand / inter-residue heuristic by element pair and bond length
    els = frozenset((a.element, b.element))
    if els == frozenset(("C", "O")) and dist <= 1.28:
        return 2
    if els == frozenset(("C", "N")):
        if dist <= 1.19:
            return 3
        if dist <= 1.32:
            return 2
    if els == frozenset(("C",)):
        if dist <= 1.23:
            return 3
        if dist <= 1.38:
            return 2
    if els == frozenset(("N", "O")) and dist <= 1.26:
        return 2
    if els == frozenset(("P", "O")) and dist <= 1.51:
        return 2
    if els == frozenset(("S", "O")) and dist <= 1.48:
        return 2
    return 1


def _assign_kekule_for_planar_rings(
    atoms: list[_ExtractedAtom],
    bonds: dict[tuple[int, int], int],
) -> None:
    """Assign alternating double bonds to unsaturated 6-membered carbon/nitrogen planar rings."""
    n = len(atoms)
    adj: dict[int, list[int]] = {i: [] for i in range(n)}
    for a, b in bonds:
        adj[a].append(b)
        adj[b].append(a)

    # Identify ligand atoms in 6-membered rings where bond lengths are aromatic (~1.36-1.43 A)
    ring_candidates = {
        i
        for i, at in enumerate(atoms)
        if at.origin == "ligand" and at.element.upper() in ("C", "N")
    }
    if len(ring_candidates) < 6:
        return

    seen_rings: set[frozenset[int]] = set()
    used_double: set[int] = set()
    for (a, b), order in bonds.items():
        if order > 1:
            used_double.add(a)
            used_double.add(b)

    def _dfs(start: int, cur: int, path: list[int]) -> None:
        if len(path) > 6:
            return
        for nb in adj[cur]:
            if nb not in ring_candidates:
                continue
            if nb == start and len(path) == 6:
                key = frozenset(path)
                if key in seen_rings:
                    continue
                seen_rings.add(key)
                # Check aromatic bond lengths & planarity
                ring_edges = [(path[k], path[(k + 1) % 6]) for k in range(6)]
                dists = [
                    vec_dist(
                        (atoms[u].x, atoms[u].y, atoms[u].z),
                        (atoms[v].x, atoms[v].y, atoms[v].z),
                    )
                    for u, v in ring_edges
                ]
                if not all(1.28 <= d <= 1.46 for d in dists):
                    continue
                # Check degree <= 3 for all ring atoms and no conflicting double bonds
                if any(len(adj[u]) > 3 or u in used_double for u in path):
                    continue
                # Kekulize alternating edges (0, 2, 4)
                for edge_idx in (0, 2, 4):
                    u, v = ring_edges[edge_idx]
                    ek = (u, v) if u < v else (v, u)
                    bonds[ek] = 2
                    used_double.add(u)
                    used_double.add(v)
                return
            if nb > start and nb not in path and len(path) < 6:
                _dfs(start, nb, [*path, nb])

    for start in sorted(ring_candidates):
        _dfs(start, start, [start])


def _place_hydrogens_for_atom(
    center: Vec3,
    neighbors: list[Vec3],
    count: int,
    bond_len: float,
    sp2: bool = False,
) -> list[Vec3]:
    """Deterministically place 1-3 hydrogens in ideal tetrahedral or trigonal geometry."""
    if count <= 0:
        return []

    dirs: list[Vec3] = []
    for nb in neighbors:
        u = vec_normalize(vec_sub(nb, center))
        if u is not None:
            dirs.append(u)

    def _ortho(v: Vec3) -> Vec3:
        ref = (0.0, 1.0, 0.0) if abs(v[1]) < 0.85 else (1.0, 0.0, 0.0)
        return vec_normalize(vec_cross(v, ref)) or (0.0, 0.0, 1.0)

    placed_dirs: list[Vec3] = []
    if len(dirs) == 0:
        tet = [
            vec_normalize((1.0, 1.0, 1.0)),
            vec_normalize((1.0, -1.0, -1.0)),
            vec_normalize((-1.0, 1.0, -1.0)),
            vec_normalize((-1.0, -1.0, 1.0)),
        ]
        placed_dirs = [d for d in tet[:count] if d is not None]
    elif len(dirs) == 1:
        u = dirs[0]
        p1 = _ortho(u)
        p2 = vec_normalize(vec_cross(u, p1)) or (0.0, 0.0, 1.0)
        cone_deg = 120.0 if sp2 else 109.47
        cos_a = math.cos(math.radians(cone_deg))
        sin_a = math.sin(math.radians(cone_deg))
        step = 180.0 if (sp2 and count == 2) else 120.0
        for k in range(count):
            phi = math.radians(k * step)
            radial = vec_add(vec_scale(p1, math.cos(phi)), vec_scale(p2, math.sin(phi)))
            d = vec_normalize(vec_add(vec_scale(u, cos_a), vec_scale(radial, sin_a)))
            if d is not None:
                placed_dirs.append(d)
    elif len(dirs) == 2:
        bis = vec_normalize(vec_add(dirs[0], dirs[1]))
        if bis is None:
            bis = _ortho(dirs[0])
        opp = vec_scale(bis, -1.0)
        if count == 1 and sp2:
            placed_dirs.append(opp)
        else:
            plane_n = vec_normalize(vec_cross(dirs[0], dirs[1]))
            if plane_n is None:
                plane_n = _ortho(opp)
            half_tet = math.radians(54.735)
            d1 = vec_normalize(
                vec_add(vec_scale(opp, math.cos(half_tet)), vec_scale(plane_n, math.sin(half_tet)))
            )
            d2 = vec_normalize(
                vec_add(vec_scale(opp, math.cos(half_tet)), vec_scale(plane_n, -math.sin(half_tet)))
            )
            if d1 is not None:
                placed_dirs.append(d1)
            if count >= 2 and d2 is not None:
                placed_dirs.append(d2)
    else:
        # 3 existing neighbors -> place 1 H opposite average of the 3 bond vectors
        s = (
            sum(d[0] for d in dirs),
            sum(d[1] for d in dirs),
            sum(d[2] for d in dirs),
        )
        opp_cand = vec_normalize(vec_scale(s, -1.0))
        opp_dir = opp_cand or vec_normalize(vec_cross(dirs[0], dirs[1])) or (0.0, 0.0, 1.0)
        placed_dirs.append(opp_dir)

    return [vec_add(center, vec_scale(d, bond_len)) for d in placed_dirs[:count]]


def _assign_residue_formal_charges(
    extracted: list[_ExtractedAtom],
    structure: ParsedStructure,
    ph: float,
) -> None:
    """Assign integer formal charges to ionizable sidechain atoms at the given pH."""
    for at in extracted:
        if at.source_residue_index is None or at.origin != "protein":
            continue
        res = structure.residues[at.source_residue_index]
        canonical = RESIDUE_ALIASES.get(res.res_name, res.res_name)
        if (
            canonical == "ASP"
            and at.atom_name == "OD2"
            and ph >= 3.65
            or canonical == "GLU"
            and at.atom_name == "OE2"
            and ph >= 4.25
        ):
            at.formal_charge = -1
        elif (
            canonical == "LYS"
            and at.atom_name == "NZ"
            and ph <= 10.53
            or canonical == "ARG"
            and at.atom_name == "NH2"
            and ph <= 12.48
            or canonical == "HIS"
            and at.atom_name == "ND1"
            and (ph <= 6.0 or res.res_name in ("HIP", "HSP"))
        ):
            at.formal_charge = 1
        elif at.atom_name == "OXT" and ph >= 3.1:
            at.formal_charge = -1


def _complete_hydrogens_geometry(
    extracted: list[_ExtractedAtom],
    bonds: dict[tuple[int, int], int],
) -> int:
    """Add missing explicit hydrogens geometrically based on bond orders and formal charge."""
    n_orig = len(extracted)
    adj: dict[int, list[int]] = {i: [] for i in range(n_orig)}
    bond_order_sum: list[int] = [0] * n_orig
    has_multi: list[bool] = [False] * n_orig

    for (a, b), order in bonds.items():
        adj[a].append(b)
        adj[b].append(a)
        bond_order_sum[a] += order
        bond_order_sum[b] += order
        if order > 1:
            has_multi[a] = True
            has_multi[b] = True

    added = 0
    for idx in range(n_orig):
        at = extracted[idx]
        el = at.element.upper()
        if el == "H" or el in METAL_ELEMENTS:
            continue
        base_val = _NEUTRAL_VALENCE.get(el)
        if base_val is None:
            continue
        # Adjust target valence for standard organic formal charges
        if el == "C":
            target_val = max(0, base_val - abs(at.formal_charge))
        elif el in ("N", "P") or el in ("O", "S"):
            target_val = max(0, base_val + at.formal_charge)
        else:
            target_val = max(0, base_val + at.formal_charge)

        missing = target_val - bond_order_sum[idx]
        if missing <= 0:
            continue

        center = (at.x, at.y, at.z)
        nb_coords = [(extracted[nb].x, extracted[nb].y, extracted[nb].z) for nb in adj[idx]]
        h_coords = _place_hydrogens_for_atom(
            center,
            nb_coords,
            missing,
            _link_bond_length(el),
            sp2=has_multi[idx],
        )
        for k, hc in enumerate(h_coords):
            new_idx = len(extracted)
            extracted.append(
                _ExtractedAtom(
                    element="H",
                    x=hc[0],
                    y=hc[1],
                    z=hc[2],
                    formal_charge=0,
                    origin="added_hydrogen",
                    source_atom_index=None,
                    source_residue_index=at.source_residue_index,
                    atom_name=f"H{at.atom_name}{k + 1}",
                )
            )
            bonds[(idx, new_idx)] = 1
            added += 1

    return added


def _write_v2000_sdf(
    name: str,
    atoms: list[_ExtractedAtom],
    bonds: dict[tuple[int, int], int],
) -> str:
    """Serialize atoms and bonds into a strict V2000 SDF preserving exact coordinates."""
    n_atoms = len(atoms)
    n_bonds = len(bonds)
    if n_atoms == 0 or n_atoms > 999 or n_bonds > 999:
        raise ProteinAnalysisError(
            f"Extracted subsystem ({n_atoms} atoms, {n_bonds} bonds) exceeds V2000 SDF limits",
            "qm_zoom_too_large",
        )

    lines = [
        name[:80],
        "  MolecuLens-QMZoom 3D",
        "Extracted in original protein Angstrom coordinates",
        f"{n_atoms:3d}{n_bonds:3d}  0  0  0  0  0  0  0  0999 V2000",
    ]
    chg_entries: list[tuple[int, int]] = []
    for idx, at in enumerate(atoms, start=1):
        lines.append(
            f"{at.x:10.4f}{at.y:10.4f}{at.z:10.4f} {at.element:<3s} 0  0  0  0  0  0  0  0  0  0  0  0"
        )
        if at.formal_charge != 0:
            chg_entries.append((idx, at.formal_charge))

    for (a, b), order in sorted(bonds.items()):
        lines.append(f"{a + 1:3d}{b + 1:3d}{order:3d}  0  0  0  0")

    # Emit M  CHG records (up to 8 entries per line per V2000 spec)
    for start in range(0, len(chg_entries), 8):
        chunk = chg_entries[start : start + 8]
        parts = [f"M  CHG{len(chunk):3d}"]
        for atom_1idx, chg in chunk:
            parts.append(f" {atom_1idx:3d} {chg:3d}")
        lines.append("".join(parts))

    lines.append("M  END")
    lines.append("$$$$")
    return "\n".join(lines) + "\n"


def extract_qm_zoom_subsystem(
    structure_content: str,
    *,
    residue_indices: list[int],
    target_kind: QMZoomTargetKind = "electrostatics",
    residue_scope: QMZoomResidueScope = "sidechain_cap",
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    ph: float = 7.4,
    add_missing_hydrogens: bool = True,
    charge_override: int | None = None,
    multiplicity_override: int | None = None,
    prefer_gemmi: bool = True,
) -> QMZoomExtraction:
    """Extract and cap a binding-site subsystem for xTB ESP or Psi4 orbital computation."""
    if not residue_indices:
        raise ProteinAnalysisError(
            "At least one residueIndex must be selected for QM Zoom",
            "invalid_parameters",
        )

    structure: ParsedStructure = parse_protein_structure(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        include_waters=True,  # Allow explicit catalytic waters if user selects them
        ph=ph,
        prefer_gemmi=prefer_gemmi,
    )

    unique_res = sorted(set(residue_indices))
    for r_idx in unique_res:
        if not 0 <= r_idx < len(structure.residues):
            raise ProteinAnalysisError(
                f"Selected residue index {r_idx} out of range (0..{len(structure.residues) - 1})",
                "invalid_residue_index",
            )

    adj = _build_adj(structure.bonds)
    selected_atom_set: set[int] = set()

    for r_idx in unique_res:
        res = structure.residues[r_idx]
        if res.entity_kind == "polymer_protein" and residue_scope == "sidechain_cap":
            # Keep sidechain heavy atoms + hydrogens attached to sidechain (drop backbone N,CA,C,O,OXT,H,HN,HA)
            # For GLY (no sidechain), fall back to full residue so selection is never empty.
            sc_atoms = [
                idx
                for idx in res.atom_indices
                if structure.atoms[idx].name not in BACKBONE_ATOM_NAMES
                and not (
                    structure.atoms[idx].is_hydrogen
                    and any(
                        structure.atoms[nb].name in BACKBONE_ATOM_NAMES for nb in adj.get(idx, ())
                    )
                )
            ]
            if sc_atoms:
                selected_atom_set.update(sc_atoms)
            else:
                selected_atom_set.update(res.atom_indices)
        else:
            selected_atom_set.update(res.atom_indices)

    if not selected_atom_set:
        raise ProteinAnalysisError(
            "Selected residues contain no extractable atoms", "empty_selection"
        )

    # Map selected source atoms -> compact 0-based QM indices
    source_to_qm: dict[int, int] = {}
    extracted: list[_ExtractedAtom] = []

    for src_idx in sorted(selected_atom_set):
        atom = structure.atoms[src_idx]
        res = structure.residues[atom.residue_index]
        if target_kind == "orbital" and atom.element in METAL_ELEMENTS:
            raise ProteinAnalysisError(
                f"Metal atom {atom.element} is not supported for closed-shell Psi4 orbital QM Zoom; "
                "use electrostatics (xTB) or exclude the metal ion",
                "qm_zoom_metal_unsupported",
            )
        origin: QMZoomAtomOrigin = (
            "ligand" if res.entity_kind in ("ligand", "ion", "water") else "protein"
        )
        source_to_qm[src_idx] = len(extracted)
        extracted.append(
            _ExtractedAtom(
                element=_canonical_symbol(atom.element),
                x=atom.x,
                y=atom.y,
                z=atom.z,
                formal_charge=atom.formal_charge,
                origin=origin,
                source_atom_index=src_idx,
                source_residue_index=atom.residue_index,
                atom_name=atom.name,
            )
        )

    # Copy internal covalent bonds and infer bond orders
    bonds: dict[tuple[int, int], int] = {}
    for a_src, b_src in structure.bonds:
        if a_src in source_to_qm and b_src in source_to_qm:
            qa, qb = source_to_qm[a_src], source_to_qm[b_src]
            key = (qa, qb) if qa < qb else (qb, qa)
            pa, pb = structure.atoms[a_src], structure.atoms[b_src]
            d = vec_dist((pa.x, pa.y, pa.z), (pb.x, pb.y, pb.z))
            order = _infer_bond_order(
                pa,
                pb,
                structure.residues[pa.residue_index],
                structure.residues[pb.residue_index],
                d,
            )
            bonds[key] = order

    _assign_kekule_for_planar_rings(extracted, bonds)

    # Cap cleaved covalent bonds (one endpoint kept, one removed) with ideal link hydrogens
    capped_bonds: list[QMZoomCappedBond] = []
    for a_src, b_src in structure.bonds:
        a_in = a_src in source_to_qm
        b_in = b_src in source_to_qm
        if a_in == b_in:
            continue
        kept_src = a_src if a_in else b_src
        removed_src = b_src if a_in else a_src
        kept_atom = structure.atoms[kept_src]
        removed_atom = structure.atoms[removed_src]
        if kept_atom.is_hydrogen or removed_atom.is_hydrogen:
            continue

        kept_pos = (kept_atom.x, kept_atom.y, kept_atom.z)
        rem_pos = (removed_atom.x, removed_atom.y, removed_atom.z)
        bond_dir = vec_normalize(vec_sub(rem_pos, kept_pos))
        if bond_dir is None:
            continue
        cap_pos = vec_add(kept_pos, vec_scale(bond_dir, _link_bond_length(kept_atom.element)))
        cap_qm_idx = len(extracted)
        extracted.append(
            _ExtractedAtom(
                element="H",
                x=cap_pos[0],
                y=cap_pos[1],
                z=cap_pos[2],
                formal_charge=0,
                origin="valence_cap",
                source_atom_index=None,
                source_residue_index=kept_atom.residue_index,
                atom_name=f"HCAP{len(capped_bonds) + 1}",
            )
        )
        kept_qm = source_to_qm[kept_src]
        bonds[(kept_qm, cap_qm_idx)] = 1
        capped_bonds.append(
            QMZoomCappedBond(
                kept_source_atom_index=kept_src,
                removed_source_atom_index=removed_src,
                cap_qm_atom_index=cap_qm_idx,
                source_residue_index=kept_atom.residue_index,
                cap_coord=(round(cap_pos[0], 4), round(cap_pos[1], 4), round(cap_pos[2], 4)),
            )
        )

    _assign_residue_formal_charges(extracted, structure, ph)

    # Complete missing hydrogens (geometrically; preserves exact existing heavy atom coordinates)
    added_h_count = 0
    h_source: Literal["rdkit", "geometry", "input_only"] = "input_only"
    if add_missing_hydrogens:
        added_h_count = _complete_hydrogens_geometry(extracted, bonds)
        if added_h_count > 0:
            h_source = "geometry"

    # Enforce strict target compute caps
    atom_limit = MAX_QM_ZOOM_ORBITAL_ATOMS if target_kind == "orbital" else MAX_QM_ZOOM_ESP_ATOMS
    if len(extracted) > atom_limit:
        raise ProteinAnalysisError(
            f"Extracted QM Zoom subsystem has {len(extracted)} atoms (including hydrogens), "
            f"exceeding the {atom_limit}-atom limit for {target_kind}. "
            "Select fewer residues or inspect the ligand alone.",
            "qm_zoom_too_large",
        )

    inferred_charge = sum(at.formal_charge for at in extracted)
    total_charge = charge_override if charge_override is not None else inferred_charge
    if not -10 <= total_charge <= 10:
        raise ProteinAnalysisError(
            f"Extracted subsystem net charge {total_charge} is outside supported range [-10, 10]",
            "qm_zoom_invalid_charge",
        )

    total_z = sum(_ELEM_TO_Z[at.element.upper()] for at in extracted)
    electron_count = total_z - total_charge
    if electron_count <= 0:
        raise ProteinAnalysisError(
            "Invalid electron count for QM Zoom subsystem", "qm_zoom_invalid_charge"
        )

    is_even_electrons = electron_count % 2 == 0
    if multiplicity_override is not None:
        multiplicity = multiplicity_override
        # Spin parity check: even electrons require odd multiplicity, odd electrons require even
        if (electron_count % 2 == 0 and multiplicity % 2 == 0) or (
            electron_count % 2 == 1 and multiplicity % 2 == 1
        ):
            raise ProteinAnalysisError(
                f"Multiplicity {multiplicity} is incompatible with {electron_count} electrons",
                "qm_zoom_spin_mismatch",
            )
    else:
        multiplicity = 1 if is_even_electrons else 2

    if target_kind == "orbital" and multiplicity != 1:
        raise ProteinAnalysisError(
            f"Closed-shell Psi4 orbitals require an even electron count (got {electron_count} electrons "
            f"at charge {total_charge}); adjust formal charge or use xTB electrostatics.",
            "qm_zoom_open_shell_unsupported",
        )

    label = "+".join(
        f"{structure.residues[r].res_name}{structure.residues[r].res_seq}" for r in unique_res[:6]
    )
    sdf3d = _write_v2000_sdf(f"QMZoom_{label}", extracted, bonds)
    # Self-verify against existing strict V2000 parser so downstream Psi4/xTB never choke
    parse_sdf(sdf3d)

    mappings = tuple(
        QMZoomAtomMapping(
            qm_atom_index=idx,
            element=at.element,
            origin=at.origin,
            source_atom_index=at.source_atom_index,
            source_residue_index=at.source_residue_index,
            atom_name=at.atom_name,
            coord=(round(at.x, 4), round(at.y, 4), round(at.z, 4)),
        )
        for idx, at in enumerate(extracted)
    )

    coords = [(at.x, at.y, at.z) for at in extracted]
    centroid, _, focus_camera = compute_camera_pose(coords, padding_factor=1.35, min_radius=3.5)
    heavy_count = sum(1 for at in extracted if at.element != "H")

    return QMZoomExtraction(
        structure_sha256=structure.structure_sha256,
        target_kind=target_kind,
        residue_scope=residue_scope,
        included_residue_indices=tuple(unique_res),
        sdf3d=sdf3d,
        atom_count=len(extracted),
        heavy_atom_count=heavy_count,
        added_hydrogen_count=added_h_count,
        cap_hydrogen_count=len(capped_bonds),
        total_charge=total_charge,
        multiplicity=multiplicity,
        electron_count=electron_count,
        hydrogens_completed_by=h_source,
        atom_mappings=mappings,
        capped_bonds=tuple(capped_bonds),
        centroid=centroid,
        focus_camera=focus_camera,
    )
