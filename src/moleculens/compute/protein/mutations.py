"""In-silico point mutation preview with L-stereochemistry rotamers, clashes, and contact diff.

Constructs backbone-anchored sidechain rotamers for all 20 canonical amino acids,
evaluates steric van der Waals clashes against surrounding protein/ligand atoms,
and reports gained/lost H-bonds and salt bridges in exact protein coordinates.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from typing import Literal

from moleculens.compute.protein.constants import (
    AMINO_ACID_BONDS,
    AMINO_ACIDS,
    BACKBONE_ATOM_NAMES,
    VDW_RADII,
    charge_at_ph,
    resolve_amino_acid,
)
from moleculens.compute.protein.contacts import (
    SpatialGrid,
    detect_contacts_and_pockets,
)
from moleculens.compute.protein.geometry import (
    CameraPose,
    Vec3,
    compute_camera_pose,
    vec_add,
    vec_cross,
    vec_normalize,
    vec_scale,
    vec_sub,
)
from moleculens.compute.protein.parser import (
    ParsedAtom,
    ParsedResidue,
    ParsedStructure,
    ProteinAnalysisError,
    pack_float32_b64,
    pack_uint32_b64,
    parse_protein_structure,
)

# Canonical top (chi1, chi2) rotamers per amino acid (Dunbrack-style backbone-independent peaks)
_ROTAMER_LIBRARY: dict[str, tuple[tuple[float | None, float | None], ...]] = {
    "GLY": ((None, None),),
    "ALA": ((None, None),),
    "SER": ((-60.0, None), (60.0, None), (180.0, None)),
    "CYS": ((-60.0, None), (180.0, None), (60.0, None)),
    "THR": ((60.0, None), (-60.0, None), (180.0, None)),
    "VAL": ((180.0, None), (-60.0, None), (60.0, None)),
    "PRO": ((30.0, None), (-30.0, None)),
    "ASP": ((-60.0, -20.0), (180.0, 0.0), (-60.0, 30.0), (60.0, 0.0)),
    "ASN": ((-60.0, -30.0), (180.0, 0.0), (-60.0, 150.0), (60.0, 0.0)),
    "LEU": ((-60.0, 180.0), (180.0, 60.0), (-60.0, -60.0), (180.0, 180.0)),
    "ILE": ((-60.0, 180.0), (-60.0, -60.0), (180.0, 180.0), (60.0, 180.0)),
    "GLU": ((-60.0, 180.0), (180.0, 180.0), (-60.0, -60.0), (180.0, 60.0)),
    "GLN": ((-60.0, 180.0), (180.0, 180.0), (-60.0, -60.0), (60.0, 180.0)),
    "MET": ((-60.0, -60.0), (-60.0, 180.0), (180.0, 180.0), (180.0, 60.0)),
    "LYS": ((-60.0, 180.0), (180.0, 180.0), (-60.0, -60.0), (60.0, 180.0)),
    "ARG": ((-60.0, 180.0), (180.0, 180.0), (-60.0, -60.0), (180.0, 60.0)),
    "HIS": ((-60.0, -75.0), (180.0, 75.0), (-60.0, 80.0), (60.0, -75.0)),
    "PHE": ((-60.0, 90.0), (180.0, 75.0), (60.0, 90.0)),
    "TYR": ((-60.0, 90.0), (180.0, 75.0), (60.0, 90.0)),
    "TRP": ((-60.0, 95.0), (180.0, -90.0), (-60.0, -90.0), (60.0, -90.0)),
}

_CLASH_TOLERANCE = 0.60  # Heavy-atom vdW overlap allowance (Angstrom)


@dataclass(frozen=True)
class StericClash:
    """One heavy-atom steric clash caused by a mutated sidechain rotamer."""

    mutant_atom_name: str
    other_residue_index: int
    other_atom_index: int
    other_atom_name: str
    point_a: Vec3
    point_b: Vec3
    distance_angstrom: float
    overlap_angstrom: float


@dataclass(frozen=True)
class MutantSidechainContact:
    """Favorable H-bond or salt bridge formed by a mutated sidechain rotamer."""

    kind: Literal["hydrogen_bond", "salt_bridge"]
    mutant_atom_name: str
    other_residue_index: int
    other_atom_index: int
    point_a: Vec3
    point_b: Vec3
    distance_angstrom: float


@dataclass(frozen=True)
class RotamerCandidate:
    """One ranked mutant sidechain conformation with coordinates, clashes, and contacts."""

    rotamer_index: int
    chi1_deg: float | None
    chi2_deg: float | None
    clash_score: float
    clash_count: int
    clashes: tuple[StericClash, ...]
    gained_contacts: tuple[MutantSidechainContact, ...]
    atom_names: tuple[str, ...]
    atom_elements: tuple[str, ...]
    coords_b64: str  # gzipped <f4 [x0,y0,z0,...] (includes CA anchor + sidechain atoms)
    bond_indices_b64: str  # gzipped <u4 pairs within atom_names


@dataclass(frozen=True)
class MutationPreviewResult:
    """Complete point-mutation rotamer comparison payload."""

    structure_sha256: str
    residue_index: int
    chain_id: str
    res_seq: int
    ins_code: str
    wt_res_name: str
    target_res_name: str
    ph: float
    delta_hydropathy: float
    delta_charge_at_ph: float
    lost_contact_ids: tuple[str, ...]
    rotamers: tuple[RotamerCandidate, ...]
    focus_camera: CameraPose
    compute_time_ms: float


def _place_nerf(
    p1: Vec3,
    p2: Vec3,
    p3: Vec3,
    bond_len: float,
    bond_angle_deg: float,
    dihedral_deg: float,
) -> Vec3:
    """Place atom p4 from (p1, p2, p3) using NeRF internal coordinates."""
    bc = vec_normalize(vec_sub(p3, p2)) or (1.0, 0.0, 0.0)
    ab = vec_normalize(vec_sub(p2, p1)) or (0.0, 1.0, 0.0)
    n = vec_normalize(vec_cross(ab, bc))
    if n is None:
        ref = (0.0, 1.0, 0.0) if abs(bc[1]) < 0.85 else (1.0, 0.0, 0.0)
        n = vec_normalize(vec_cross(bc, ref)) or (0.0, 0.0, 1.0)
    m = vec_cross(n, bc)

    theta = math.radians(180.0 - bond_angle_deg)
    phi = math.radians(dihedral_deg)
    dx = bond_len * math.cos(theta)
    dy = bond_len * math.sin(theta) * math.cos(phi)
    dz = bond_len * math.sin(theta) * math.sin(phi)

    return (
        p3[0] + bc[0] * dx + m[0] * dy + n[0] * dz,
        p3[1] + bc[1] * dx + m[1] * dy + n[1] * dz,
        p3[2] + bc[2] * dx + m[2] * dy + n[2] * dz,
    )


def _place_l_cb(n_pos: Vec3, ca_pos: Vec3, c_pos: Vec3) -> Vec3:
    """Place exact L-amino-acid C-beta atom from backbone (N, CA, C)."""
    u_n = vec_normalize(vec_sub(n_pos, ca_pos)) or (-1.0, 0.0, 0.0)
    u_c = vec_normalize(vec_sub(c_pos, ca_pos)) or (0.0, 1.0, 0.0)
    out = vec_normalize(vec_scale(vec_add(u_n, u_c), -1.0)) or (0.0, 0.0, 1.0)
    perp = vec_normalize(vec_cross(u_n, u_c)) or (0.0, 0.0, 1.0)
    ang = math.radians(54.735)
    cb_dir = vec_normalize(vec_add(vec_scale(out, math.cos(ang)), vec_scale(perp, math.sin(ang))))
    assert cb_dir is not None
    return vec_add(ca_pos, vec_scale(cb_dir, 1.53))


def _build_sidechain_coords(
    target: str,
    n_pos: Vec3,
    ca_pos: Vec3,
    c_pos: Vec3,
    existing_cb: Vec3 | None,
    chi1: float | None,
    chi2: float | None,
) -> list[tuple[str, str, Vec3]]:
    """Build heavy-atom coordinates (starting with CA anchor) for one target rotamer."""
    out: list[tuple[str, str, Vec3]] = [("CA", "C", ca_pos)]
    if target == "GLY":
        return out

    cb = existing_cb if existing_cb is not None else _place_l_cb(n_pos, ca_pos, c_pos)
    out.append(("CB", "C", cb))
    if target == "ALA":
        return out

    c1 = chi1 if chi1 is not None else -60.0
    c2 = chi2 if chi2 is not None else 180.0

    def _p(a: Vec3, b: Vec3, c: Vec3, d: float, ang: float, dih: float) -> Vec3:
        return _place_nerf(a, b, c, d, ang, dih)

    if target == "SER":
        out.append(("OG", "O", _p(n_pos, ca_pos, cb, 1.42, 110.5, c1)))
    elif target == "CYS":
        out.append(("SG", "S", _p(n_pos, ca_pos, cb, 1.81, 114.0, c1)))
    elif target == "THR":
        out.append(("OG1", "O", _p(n_pos, ca_pos, cb, 1.43, 109.5, c1)))
        out.append(("CG2", "C", _p(n_pos, ca_pos, cb, 1.53, 110.5, c1 + 120.0)))
    elif target == "VAL":
        out.append(("CG1", "C", _p(n_pos, ca_pos, cb, 1.53, 110.5, c1)))
        out.append(("CG2", "C", _p(n_pos, ca_pos, cb, 1.53, 110.5, c1 - 120.0)))
    elif target == "PRO":
        cg = _p(n_pos, ca_pos, cb, 1.50, 104.5, c1)
        cd = _p(ca_pos, cb, cg, 1.50, 104.5, -c1)
        out.extend((("CG", "C", cg), ("CD", "C", cd)))
    elif target == "LEU":
        cg = _p(n_pos, ca_pos, cb, 1.53, 116.0, c1)
        cd1 = _p(ca_pos, cb, cg, 1.53, 110.5, c2)
        cd2 = _p(ca_pos, cb, cg, 1.53, 110.5, c2 + 120.0)
        out.extend((("CG", "C", cg), ("CD1", "C", cd1), ("CD2", "C", cd2)))
    elif target == "ILE":
        cg1 = _p(n_pos, ca_pos, cb, 1.53, 110.5, c1)
        cg2 = _p(n_pos, ca_pos, cb, 1.53, 110.5, c1 - 120.0)
        cd1 = _p(ca_pos, cb, cg1, 1.52, 113.5, c2)
        out.extend((("CG1", "C", cg1), ("CG2", "C", cg2), ("CD1", "C", cd1)))
    elif target == "ASP":
        cg = _p(n_pos, ca_pos, cb, 1.52, 113.0, c1)
        od1 = _p(ca_pos, cb, cg, 1.25, 118.5, c2)
        od2 = _p(ca_pos, cb, cg, 1.25, 118.5, c2 + 180.0)
        out.extend((("CG", "C", cg), ("OD1", "O", od1), ("OD2", "O", od2)))
    elif target == "ASN":
        cg = _p(n_pos, ca_pos, cb, 1.52, 113.0, c1)
        od1 = _p(ca_pos, cb, cg, 1.23, 121.0, c2)
        nd2 = _p(ca_pos, cb, cg, 1.33, 116.5, c2 + 180.0)
        out.extend((("CG", "C", cg), ("OD1", "O", od1), ("ND2", "N", nd2)))
    elif target == "GLU":
        cg = _p(n_pos, ca_pos, cb, 1.53, 114.0, c1)
        cd = _p(ca_pos, cb, cg, 1.52, 113.0, c2)
        oe1 = _p(cb, cg, cd, 1.25, 118.5, 0.0)
        oe2 = _p(cb, cg, cd, 1.25, 118.5, 180.0)
        out.extend((("CG", "C", cg), ("CD", "C", cd), ("OE1", "O", oe1), ("OE2", "O", oe2)))
    elif target == "GLN":
        cg = _p(n_pos, ca_pos, cb, 1.53, 114.0, c1)
        cd = _p(ca_pos, cb, cg, 1.52, 113.0, c2)
        oe1 = _p(cb, cg, cd, 1.23, 121.0, 0.0)
        ne2 = _p(cb, cg, cd, 1.33, 116.5, 180.0)
        out.extend((("CG", "C", cg), ("CD", "C", cd), ("OE1", "O", oe1), ("NE2", "N", ne2)))
    elif target == "MET":
        cg = _p(n_pos, ca_pos, cb, 1.53, 114.0, c1)
        sd = _p(ca_pos, cb, cg, 1.81, 112.5, c2)
        ce = _p(cb, cg, sd, 1.79, 100.5, 180.0)
        out.extend((("CG", "C", cg), ("SD", "S", sd), ("CE", "C", ce)))
    elif target == "LYS":
        cg = _p(n_pos, ca_pos, cb, 1.53, 114.0, c1)
        cd = _p(ca_pos, cb, cg, 1.53, 112.0, c2)
        ce = _p(cb, cg, cd, 1.53, 112.0, 180.0)
        nz = _p(cg, cd, ce, 1.49, 112.0, 180.0)
        out.extend((("CG", "C", cg), ("CD", "C", cd), ("CE", "C", ce), ("NZ", "N", nz)))
    elif target == "ARG":
        cg = _p(n_pos, ca_pos, cb, 1.53, 114.0, c1)
        cd = _p(ca_pos, cb, cg, 1.53, 112.0, c2)
        ne = _p(cb, cg, cd, 1.46, 112.0, 180.0)
        cz = _p(cg, cd, ne, 1.33, 124.0, 180.0)
        nh1 = _p(cd, ne, cz, 1.33, 120.0, 0.0)
        nh2 = _p(cd, ne, cz, 1.33, 120.0, 180.0)
        out.extend(
            (
                ("CG", "C", cg),
                ("CD", "C", cd),
                ("NE", "N", ne),
                ("CZ", "C", cz),
                ("NH1", "N", nh1),
                ("NH2", "N", nh2),
            )
        )
    elif target == "HIS":
        cg = _p(n_pos, ca_pos, cb, 1.50, 113.5, c1)
        nd1 = _p(ca_pos, cb, cg, 1.38, 122.5, c2)
        cd2 = _p(ca_pos, cb, cg, 1.36, 131.0, c2 + 180.0)
        ce1 = _p(cb, cg, nd1, 1.33, 108.0, 180.0)
        ne2 = _p(cb, cg, cd2, 1.37, 107.0, 180.0)
        out.extend(
            (
                ("CG", "C", cg),
                ("ND1", "N", nd1),
                ("CE1", "C", ce1),
                ("NE2", "N", ne2),
                ("CD2", "C", cd2),
            )
        )
    elif target in ("PHE", "TYR"):
        cg = _p(n_pos, ca_pos, cb, 1.51, 114.0, c1)
        cd1 = _p(ca_pos, cb, cg, 1.39, 120.0, c2)
        cd2 = _p(ca_pos, cb, cg, 1.39, 120.0, c2 + 180.0)
        ce1 = _p(cb, cg, cd1, 1.39, 120.0, 180.0)
        ce2 = _p(cb, cg, cd2, 1.39, 120.0, 180.0)
        cz = _p(cg, cd1, ce1, 1.39, 120.0, 0.0)
        out.extend(
            (
                ("CG", "C", cg),
                ("CD1", "C", cd1),
                ("CE1", "C", ce1),
                ("CZ", "C", cz),
                ("CE2", "C", ce2),
                ("CD2", "C", cd2),
            )
        )
        if target == "TYR":
            oh = _p(cd1, ce1, cz, 1.38, 120.0, 180.0)
            out.append(("OH", "O", oh))
    elif target == "TRP":
        cg = _p(n_pos, ca_pos, cb, 1.50, 114.0, c1)
        cd1 = _p(ca_pos, cb, cg, 1.37, 126.5, c2)
        cd2 = _p(ca_pos, cb, cg, 1.43, 127.0, c2 + 180.0)
        ne1 = _p(cb, cg, cd1, 1.38, 109.5, 180.0)
        ce2 = _p(cg, cd1, ne1, 1.37, 109.0, 0.0)
        ce3 = _p(cb, cg, cd2, 1.40, 134.0, 0.0)
        cz2 = _p(cd1, ne1, ce2, 1.40, 130.0, 180.0)
        cz3 = _p(cg, cd2, ce3, 1.39, 118.5, 180.0)
        ch2 = _p(cd2, ce3, cz3, 1.40, 121.0, 0.0)
        out.extend(
            (
                ("CG", "C", cg),
                ("CD1", "C", cd1),
                ("NE1", "N", ne1),
                ("CE2", "C", ce2),
                ("CD2", "C", cd2),
                ("CZ2", "C", cz2),
                ("CH2", "C", ch2),
                ("CZ3", "C", cz3),
                ("CE3", "C", ce3),
            )
        )

    return out


def _sidechain_bond_pairs(target: str, atom_names: list[str]) -> list[int]:
    idx_map = {nm: i for i, nm in enumerate(atom_names)}
    flat: list[int] = []
    for a, b in AMINO_ACID_BONDS.get(target, ()):
        ia = idx_map.get(a)
        ib = idx_map.get(b)
        if ia is not None and ib is not None:
            flat.extend((ia, ib))
    return flat


def preview_point_mutation(
    structure_content: str,
    *,
    residue_index: int,
    target_res_name: str,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    ph: float = 7.4,
    max_rotamers: int = 3,
    prefer_gemmi: bool = True,
) -> MutationPreviewResult:
    """Preview an in-silico point mutation with ranked rotamers, clashes, and contact diff."""
    target = target_res_name.strip().upper()
    target_aa = AMINO_ACIDS.get(target)
    if target_aa is None:
        raise ProteinAnalysisError(
            f"Target residue {target_res_name!r} must be one of the 20 canonical amino acids",
            "invalid_target_residue",
        )
    if not 0.0 <= ph <= 14.0:
        raise ProteinAnalysisError("pH must be between 0.0 and 14.0", "invalid_parameters")
    if not 1 <= max_rotamers <= 8:
        raise ProteinAnalysisError("max_rotamers must be between 1 and 8", "invalid_parameters")

    t0 = time.monotonic()
    structure: ParsedStructure = parse_protein_structure(
        structure_content,
        format_hint=format_hint,
        model_index=model_index,
        assembly_id=assembly_id,
        include_waters=False,
        ph=ph,
        prefer_gemmi=prefer_gemmi,
    )

    if not 0 <= residue_index < len(structure.residues):
        raise ProteinAnalysisError(
            f"residue_index {residue_index} out of range (0..{len(structure.residues) - 1})",
            "invalid_residue_index",
        )
    res: ParsedResidue = structure.residues[residue_index]
    if res.entity_kind != "polymer_protein":
        raise ProteinAnalysisError(
            "Point mutation preview only supports protein polymer residues",
            "non_protein_residue",
        )

    for req_atom in ("N", "CA", "C"):
        if req_atom not in res.atom_map:
            raise ProteinAnalysisError(
                f"Residue {res.chain_id}:{res.res_name}{res.res_seq} is missing backbone atom {req_atom}",
                "incomplete_backbone",
            )

    n_a = structure.atoms[res.atom_map["N"]]
    ca_a = structure.atoms[res.atom_map["CA"]]
    c_a = structure.atoms[res.atom_map["C"]]
    n_pos: Vec3 = (n_a.x, n_a.y, n_a.z)
    ca_pos: Vec3 = (ca_a.x, ca_a.y, ca_a.z)
    c_pos: Vec3 = (c_a.x, c_a.y, c_a.z)
    existing_cb: Vec3 | None = None
    if "CB" in res.atom_map:
        cba = structure.atoms[res.atom_map["CB"]]
        existing_cb = (cba.x, cba.y, cba.z)

    # Identify WT contacts lost when removing the WT sidechain
    wt_contacts, _, _ = detect_contacts_and_pockets(
        structure,
        ph=ph,
        include_backbone_hbonds=False,
    )
    wt_sc_atoms = {
        idx for idx in res.atom_indices if structure.atoms[idx].name not in BACKBONE_ATOM_NAMES
    }
    lost_contact_ids = tuple(
        c.id
        for c in wt_contacts
        if (
            c.residue_a_index == residue_index
            and (c.atom_a_index is None or c.atom_a_index in wt_sc_atoms)
        )
        or (
            c.residue_b_index == residue_index
            and (c.atom_b_index is None or c.atom_b_index in wt_sc_atoms)
        )
    )

    # Spatial grid of surrounding heavy atoms (excluding mutated residue itself)
    env_grid: SpatialGrid[int] = SpatialGrid(cell_size=4.5)
    for atom in structure.atoms:
        if atom.is_hydrogen or atom.residue_index == residue_index:
            continue
        env_grid.insert((atom.x, atom.y, atom.z), atom.index)

    # Identify directly bonded neighbor backbone atoms C(i-1) and N(i+1) to avoid false PRO/CB backbone clashes
    adjacent_bb_atoms: set[int] = set()
    for a_i, b_i in structure.bonds:
        if a_i in res.atom_indices and b_i not in res.atom_indices:
            adjacent_bb_atoms.add(b_i)
        elif b_i in res.atom_indices and a_i not in res.atom_indices:
            adjacent_bb_atoms.add(a_i)

    target_pos_atoms = (
        target_aa.positive_atoms if not (target == "HIS" and ph > 6.8) else frozenset()
    )
    target_neg_atoms = (
        target_aa.negative_atoms if not (target in ("ASP", "GLU") and ph < 3.0) else frozenset()
    )

    scored_rotamers: list[tuple[float, int, RotamerCandidate]] = []
    rot_specs = _ROTAMER_LIBRARY[target]

    for r_idx, (chi1, chi2) in enumerate(rot_specs):
        sc_atoms = _build_sidechain_coords(target, n_pos, ca_pos, c_pos, existing_cb, chi1, chi2)
        clashes: list[StericClash] = []
        gained: list[MutantSidechainContact] = []
        seen_contact_keys: set[tuple[str, int, str]] = set()
        clash_score = 0.0

        # Evaluate only true sidechain atoms (skip anchor CA at index 0)
        for nm, elem, pos in sc_atoms[1:]:
            r_mut = VDW_RADII.get(elem, 1.70)
            is_donor = nm in target_aa.hbond_donors
            is_acc = nm in target_aa.hbond_acceptors
            is_pos = nm in target_pos_atoms
            is_neg = nm in target_neg_atoms

            for dist, other_pos, other_idx in env_grid.query(pos, 4.2):
                other: ParsedAtom = structure.atoms[other_idx]
                other_res = structure.residues[other.residue_index]
                # Skip bonded proline CD->N and adjacent peptide C/N when checking CB
                if nm == "CB" and other_idx in adjacent_bb_atoms:
                    continue
                if target == "PRO" and nm == "CD" and other_idx in adjacent_bb_atoms:
                    continue

                r_other = VDW_RADII.get(other.element, 1.70)
                clash_cut = r_mut + r_other - _CLASH_TOLERANCE
                # Allow closer approach for genuine H-bond / salt-bridge polar pairs
                polar_pair = (is_donor or is_acc) and other.element in ("N", "O", "S")
                if polar_pair:
                    clash_cut = min(clash_cut, 2.35)

                if dist < clash_cut:
                    overlap = clash_cut - dist
                    clash_score += overlap * overlap
                    clashes.append(
                        StericClash(
                            mutant_atom_name=nm,
                            other_residue_index=other.residue_index,
                            other_atom_index=other_idx,
                            other_atom_name=other.name,
                            point_a=(round(pos[0], 4), round(pos[1], 4), round(pos[2], 4)),
                            point_b=(
                                round(other_pos[0], 4),
                                round(other_pos[1], 4),
                                round(other_pos[2], 4),
                            ),
                            distance_angstrom=round(dist, 3),
                            overlap_angstrom=round(overlap, 3),
                        )
                    )
                    continue

                # Check gained salt bridges (<= 4.0 A)
                other_aa = (
                    resolve_amino_acid(other_res.res_name)
                    if other_res.entity_kind == "polymer_protein"
                    else None
                )
                if 2.2 <= dist <= 4.0 and (is_pos or is_neg):
                    other_is_neg = (
                        other_aa is not None and other.name in other_aa.negative_atoms and ph >= 3.0
                    ) or other.formal_charge < 0
                    other_is_pos = (
                        other_aa is not None
                        and other.name in other_aa.positive_atoms
                        and not (other_aa.res_name == "HIS" and ph > 6.8)
                    ) or other.formal_charge > 0
                    if (is_pos and other_is_neg) or (is_neg and other_is_pos):
                        ck = ("salt_bridge", other.residue_index, nm)
                        if ck not in seen_contact_keys:
                            seen_contact_keys.add(ck)
                            gained.append(
                                MutantSidechainContact(
                                    kind="salt_bridge",
                                    mutant_atom_name=nm,
                                    other_residue_index=other.residue_index,
                                    other_atom_index=other_idx,
                                    point_a=(round(pos[0], 4), round(pos[1], 4), round(pos[2], 4)),
                                    point_b=(
                                        round(other_pos[0], 4),
                                        round(other_pos[1], 4),
                                        round(other_pos[2], 4),
                                    ),
                                    distance_angstrom=round(dist, 3),
                                )
                            )
                            continue

                # Check gained H-bonds (2.35 - 3.5 A)
                if 2.35 <= dist <= 3.5 and (is_donor or is_acc):
                    other_donor = (
                        other_aa is not None and other.name in other_aa.hbond_donors
                    ) or (other_res.entity_kind == "ligand" and other.element in ("N", "O"))
                    other_acc = (
                        other_aa is not None and other.name in other_aa.hbond_acceptors
                    ) or (other_res.entity_kind == "ligand" and other.element in ("N", "O", "F"))
                    if (is_donor and other_acc) or (is_acc and other_donor):
                        ck = ("hydrogen_bond", other.residue_index, nm)
                        if ck not in seen_contact_keys:
                            seen_contact_keys.add(ck)
                            gained.append(
                                MutantSidechainContact(
                                    kind="hydrogen_bond",
                                    mutant_atom_name=nm,
                                    other_residue_index=other.residue_index,
                                    other_atom_index=other_idx,
                                    point_a=(round(pos[0], 4), round(pos[1], 4), round(pos[2], 4)),
                                    point_b=(
                                        round(other_pos[0], 4),
                                        round(other_pos[1], 4),
                                        round(other_pos[2], 4),
                                    ),
                                    distance_angstrom=round(dist, 3),
                                )
                            )

        atom_names = [nm for nm, _, _ in sc_atoms]
        atom_elems = [el for _, el, _ in sc_atoms]
        flat_coords = [c for _, _, p in sc_atoms for c in p]
        flat_bonds = _sidechain_bond_pairs(target, atom_names)

        cand = RotamerCandidate(
            rotamer_index=r_idx,
            chi1_deg=chi1,
            chi2_deg=chi2,
            clash_score=round(clash_score, 4),
            clash_count=len(clashes),
            clashes=tuple(sorted(clashes, key=lambda c: -c.overlap_angstrom)),
            gained_contacts=tuple(sorted(gained, key=lambda g: g.distance_angstrom)),
            atom_names=tuple(atom_names),
            atom_elements=tuple(atom_elems),
            coords_b64=pack_float32_b64(flat_coords),
            bond_indices_b64=pack_uint32_b64(flat_bonds),
        )
        scored_rotamers.append((clash_score, -len(gained), cand))

    scored_rotamers.sort(key=lambda item: (item[0], item[1], item[2].rotamer_index))
    top_rotamers = tuple(item[2] for item in scored_rotamers[:max_rotamers])

    wt_aa = resolve_amino_acid(res.res_name)
    wt_hydro = wt_aa.hydropathy if wt_aa is not None else 0.0
    wt_charge = charge_at_ph(wt_aa, ph)
    target_charge = charge_at_ph(target_aa, ph)

    focus_pts = [n_pos, ca_pos, c_pos]
    for _, _, p in _build_sidechain_coords(
        target,
        n_pos,
        ca_pos,
        c_pos,
        existing_cb,
        top_rotamers[0].chi1_deg,
        top_rotamers[0].chi2_deg,
    ):
        focus_pts.append(p)
    _, _, focus_cam = compute_camera_pose(focus_pts, padding_factor=1.5, min_radius=5.0)

    return MutationPreviewResult(
        structure_sha256=structure.structure_sha256,
        residue_index=residue_index,
        chain_id=res.chain_id,
        res_seq=res.res_seq,
        ins_code=res.ins_code,
        wt_res_name=res.res_name,
        target_res_name=target,
        ph=ph,
        delta_hydropathy=round(target_aa.hydropathy - wt_hydro, 3),
        delta_charge_at_ph=round(target_charge - wt_charge, 4),
        lost_contact_ids=lost_contact_ids,
        rotamers=top_rotamers,
        focus_camera=focus_cam,
        compute_time_ms=round((time.monotonic() - t0) * 1000.0, 2),
    )
