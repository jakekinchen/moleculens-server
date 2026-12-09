"""Structural geometry: Ramachandran dihedrals, DSSP secondary structure, and spline frames.

Computes deterministic backbone geometry and Swift-ready camera/spline frames
without external viewer dependencies.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

from moleculens.compute.protein.parser import PEPTIDE_BOND_MAX_DIST, ParsedAtom, ParsedStructure

SecondaryStructure = Literal["H", "G", "I", "E", "B", "T", "S", "C"]
RamachandranRegion = Literal[
    "favored_helix",
    "favored_sheet",
    "favored_left_helix",
    "allowed",
    "outlier",
    "terminal",
    "non_protein",
]
BackboneHBondKind = Literal[
    "helix_i_i4",
    "helix_i_i3",
    "helix_i_i5",
    "sheet_parallel",
    "sheet_antiparallel",
    "turn_other",
]

Vec3 = tuple[float, float, float]

# Kabsch & Sander (1983) electrostatic constant: q1 * q2 * f = 0.42 * 0.20 * 332 kcal/mol*A
_DSSP_Q1Q2F = 27.888
_DSSP_HBOND_ENERGY_CUTOFF = -0.5  # kcal/mol
_DSSP_MAX_NO_DIST = 5.2  # Angstrom prefilter for backbone N...O


@dataclass(frozen=True)
class ResidueGeometry:
    """Computed geometric properties for one residue."""

    residue_index: int
    secondary_structure: SecondaryStructure
    phi_deg: float | None
    psi_deg: float | None
    omega_deg: float | None
    is_cis_peptide: bool
    ramachandran_region: RamachandranRegion


@dataclass(frozen=True)
class BackboneHBond:
    """Backbone amide-to-carbonyl hydrogen bond for folding pedagogy & DSSP."""

    donor_residue_index: int
    acceptor_residue_index: int
    donor_atom_index: int
    acceptor_atom_index: int
    point_donor: Vec3
    point_acceptor: Vec3
    distance_no_angstrom: float
    energy_kcal_mol: float
    kind: BackboneHBondKind


@dataclass(frozen=True)
class BackboneSplineFrame:
    """Per-residue orthonormal frame for Swift Metal/RealityKit ribbon sweeping."""

    residue_index: int
    chain_index: int
    segment_index: int
    secondary_structure: SecondaryStructure
    ca_coord: Vec3
    tangent: Vec3
    normal: Vec3
    binormal: Vec3


@dataclass(frozen=True)
class CameraPose:
    """Renderer-agnostic perspective camera bookmark in Angstrom world coordinates."""

    eye: Vec3
    target: Vec3
    up: Vec3
    fov_deg: float = 45.0


@dataclass(frozen=True)
class StructureGeometry:
    """Full geometric analysis output for a parsed macromolecule."""

    residue_geometries: tuple[ResidueGeometry, ...]
    backbone_hbonds: tuple[BackboneHBond, ...]
    spline_frames: tuple[BackboneSplineFrame, ...]
    bounding_center: Vec3
    bounding_radius_angstrom: float
    default_camera: CameraPose


def vec_sub(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_add(a: Vec3, b: Vec3) -> Vec3:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vec_scale(a: Vec3, s: float) -> Vec3:
    return (a[0] * s, a[1] * s, a[2] * s)


def vec_dot(a: Vec3, b: Vec3) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def vec_cross(a: Vec3, b: Vec3) -> Vec3:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def vec_norm(a: Vec3) -> float:
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def vec_normalize(a: Vec3) -> Vec3 | None:
    n = vec_norm(a)
    if n < 1e-9:
        return None
    return (a[0] / n, a[1] / n, a[2] / n)


def vec_dist(a: Vec3, b: Vec3) -> float:
    return vec_norm(vec_sub(a, b))


def vec_angle_deg(u: Vec3, v: Vec3) -> float | None:
    """Return angle in degrees [0, 180] between two vectors."""
    un = vec_normalize(u)
    vn = vec_normalize(v)
    if un is None or vn is None:
        return None
    cos_a = max(-1.0, min(1.0, vec_dot(un, vn)))
    return math.degrees(math.acos(cos_a))


def dihedral_deg(p0: Vec3, p1: Vec3, p2: Vec3, p3: Vec3) -> float | None:
    """Compute IUPAC right-handed dihedral angle in degrees in [-180, 180]."""
    b0 = vec_sub(p0, p1)
    b1 = vec_sub(p2, p1)
    b2 = vec_sub(p3, p2)

    u1 = vec_normalize(b1)
    if u1 is None:
        return None

    v = vec_sub(b0, vec_scale(u1, vec_dot(b0, u1)))
    w = vec_sub(b2, vec_scale(u1, vec_dot(b2, u1)))
    if vec_norm(v) < 1e-8 or vec_norm(w) < 1e-8:
        return None

    x = vec_dot(v, w)
    y = vec_dot(vec_cross(u1, v), w)
    return math.degrees(math.atan2(y, x))


def _atom_pos(atom: ParsedAtom) -> Vec3:
    return (atom.x, atom.y, atom.z)


def _round_vec3(v: Vec3, digits: int = 4) -> Vec3:
    return (round(v[0], digits), round(v[1], digits), round(v[2], digits))


def compute_camera_pose(
    coords: list[Vec3],
    *,
    fov_deg: float = 45.0,
    padding_factor: float = 1.2,
    min_radius: float = 3.0,
) -> tuple[Vec3, float, CameraPose]:
    """Compute bounding sphere and renderer-agnostic perspective camera pose."""
    if not coords:
        origin = (0.0, 0.0, 0.0)
        return (
            origin,
            0.0,
            CameraPose(eye=(0.0, 0.0, 15.0), target=origin, up=(0.0, 1.0, 0.0), fov_deg=fov_deg),
        )

    n = len(coords)
    cx = sum(p[0] for p in coords) / n
    cy = sum(p[1] for p in coords) / n
    cz = sum(p[2] for p in coords) / n
    center = (cx, cy, cz)

    radius = max(vec_dist(p, center) for p in coords)
    eff_radius = max(radius, min_radius)
    half_fov_rad = math.radians(fov_deg * 0.5)
    distance = (eff_radius / math.sin(half_fov_rad)) * padding_factor

    eye = (cx, cy, cz + distance)
    pose = CameraPose(
        eye=_round_vec3(eye),
        target=_round_vec3(center),
        up=(0.0, 1.0, 0.0),
        fov_deg=fov_deg,
    )
    return _round_vec3(center), round(radius, 4), pose


def _classify_ramachandran(
    res_name: str,
    phi: float | None,
    psi: float | None,
) -> RamachandranRegion:
    if phi is None or psi is None:
        return "terminal"

    # Right-handed alpha-helix core
    if -100.0 <= phi <= -35.0 and -70.0 <= psi <= -10.0:
        return "favored_helix"
    # Beta-sheet / extended core (wrapping across +/-180 psi)
    if -175.0 <= phi <= -55.0 and (psi >= 85.0 or psi <= -160.0):
        return "favored_sheet"
    # Left-handed alpha-helix (especially common for Gly)
    if 30.0 <= phi <= 95.0 and -10.0 <= psi <= 80.0:
        return "favored_left_helix"

    # Glycine has broad symmetric allowed regions
    if (
        res_name == "GLY"
        and (-180.0 <= phi <= -30.0 or 30.0 <= phi <= 180.0)
        and (-180.0 <= psi <= 180.0)
    ):
        return "allowed"

    # Proline restricted around phi ~ -65
    if res_name == "PRO":
        if -95.0 <= phi <= -35.0 and (-75.0 <= psi <= 25.0 or 100.0 <= psi <= 180.0):
            return "allowed"
        return "outlier"

    # General allowed envelopes
    if -180.0 <= phi <= -20.0 and (-90.0 <= psi <= 60.0 or psi >= 60.0 or psi <= -140.0):
        return "allowed"
    if 20.0 <= phi <= 110.0 and -40.0 <= psi <= 100.0:
        return "allowed"

    return "outlier"


def _compute_dssp_and_hbonds(
    structure: ParsedStructure,
    continuous_prev: dict[int, int],
    continuous_next: dict[int, int],
) -> tuple[dict[int, SecondaryStructure], list[BackboneHBond]]:
    """Assign DSSP-compatible secondary structure using Kabsch-Sander H-bond energies."""
    atoms = structure.atoms
    residues = structure.residues

    # Precompute backbone N, H (inferred or explicit), C, O coordinates for protein residues
    donor_nh: dict[int, tuple[int, Vec3, Vec3]] = {}  # res_idx -> (N_atom_idx, N_pos, H_pos)
    acceptor_co: dict[int, tuple[int, Vec3, Vec3]] = {}  # res_idx -> (O_atom_idx, C_pos, O_pos)

    for res in residues:
        if res.entity_kind != "polymer_protein":
            continue
        ic = res.atom_map.get("C")
        io = res.atom_map.get("O")
        if ic is not None and io is not None:
            acceptor_co[res.index] = (io, _atom_pos(atoms[ic]), _atom_pos(atoms[io]))

        in_ = res.atom_map.get("N")
        if in_ is None or res.res_name == "PRO":
            continue
        n_pos = _atom_pos(atoms[in_])

        # Use explicit amide H if present, otherwise Kabsch-Sander C=O antiparallel vector
        h_pos: Vec3 | None = None
        for h_name in ("H", "HN", "H1"):
            ih = res.atom_map.get(h_name)
            if ih is not None:
                h_pos = _atom_pos(atoms[ih])
                break
        if h_pos is None:
            prev_idx = continuous_prev.get(res.index)
            if prev_idx is not None and prev_idx in acceptor_co:
                _, prev_c, prev_o = acceptor_co[prev_idx]
                co_dir = vec_normalize(vec_sub(prev_c, prev_o))
                if co_dir is not None:
                    h_pos = vec_add(n_pos, vec_scale(co_dir, 1.01))
        if h_pos is not None:
            donor_nh[res.index] = (in_, n_pos, h_pos)

    # Spatial grid on acceptor O positions for O(N) backbone H-bond search
    cell_size = _DSSP_MAX_NO_DIST
    grid: dict[tuple[int, int, int], list[int]] = {}
    for res_idx, (_, _, o_pos) in acceptor_co.items():
        cell = (
            math.floor(o_pos[0] / cell_size),
            math.floor(o_pos[1] / cell_size),
            math.floor(o_pos[2] / cell_size),
        )
        grid.setdefault(cell, []).append(res_idx)

    # Map polymer residue -> ordinal within its chain for quick sequence separation checks
    res_chain_pos: dict[int, tuple[int, int]] = {}
    for chain in structure.chains:
        for pos, r_idx in enumerate(chain.polymer_residue_indices):
            res_chain_pos[r_idx] = (chain.index, pos)

    # Evaluate Kabsch-Sander energy and keep up to 2 best acceptors per donor (standard DSSP)
    donor_candidates: dict[int, list[tuple[float, int, float]]] = {}
    max_no_sq = _DSSP_MAX_NO_DIST * _DSSP_MAX_NO_DIST

    for d_idx, (_, n_pos, h_pos) in donor_nh.items():
        d_chain, d_pos = res_chain_pos[d_idx]
        cx = math.floor(n_pos[0] / cell_size)
        cy = math.floor(n_pos[1] / cell_size)
        cz = math.floor(n_pos[2] / cell_size)

        found: list[tuple[float, int, float]] = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    bucket = grid.get((cx + dx, cy + dy, cz + dz))
                    if not bucket:
                        continue
                    for a_idx in bucket:
                        if a_idx == d_idx:
                            continue
                        a_chain, a_pos = res_chain_pos[a_idx]
                        if a_chain == d_chain and abs(d_pos - a_pos) < 2:
                            continue
                        _, c_pos, o_pos = acceptor_co[a_idx]
                        dv = vec_sub(n_pos, o_pos)
                        no_sq = dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]
                        if no_sq > max_no_sq or no_sq < 0.25:
                            continue
                        r_on = math.sqrt(no_sq)
                        r_ch = vec_dist(c_pos, h_pos)
                        r_oh = vec_dist(o_pos, h_pos)
                        r_cn = vec_dist(c_pos, n_pos)
                        if min(r_on, r_ch, r_oh, r_cn) < 0.5:
                            continue
                        energy = _DSSP_Q1Q2F * (1.0 / r_on + 1.0 / r_ch - 1.0 / r_oh - 1.0 / r_cn)
                        if energy <= _DSSP_HBOND_ENERGY_CUTOFF:
                            found.append((energy, a_idx, r_on))
        if found:
            found.sort(key=lambda t: t[0])
            donor_candidates[d_idx] = found[:2]

    # Build lookup set of accepted backbone H-bonds (donor -> acceptor)
    hbond_map: dict[tuple[int, int], tuple[float, float]] = {}
    for d_idx, cands in donor_candidates.items():
        for energy, a_idx, r_on in cands:
            hbond_map[(d_idx, a_idx)] = (energy, r_on)

    def _has_hb(donor: int | None, acceptor: int | None) -> bool:
        return donor is not None and acceptor is not None and (donor, acceptor) in hbond_map

    def _step_forward(res_idx: int, steps: int) -> int | None:
        cur: int | None = res_idx
        for _ in range(steps):
            if cur is None:
                return None
            cur = continuous_next.get(cur)
        return cur

    # Detect 3-, 4-, and 5-turns
    turn_starts: dict[int, set[int]] = {3: set(), 4: set(), 5: set()}
    turn_members: set[int] = set()
    hbond_kinds: dict[tuple[int, int], BackboneHBondKind] = {}

    for res in residues:
        if res.entity_kind != "polymer_protein":
            continue
        i = res.index
        for n_turn, kind_label in (
            (4, "helix_i_i4"),
            (3, "helix_i_i3"),
            (5, "helix_i_i5"),
        ):
            target = _step_forward(i, n_turn)
            if target is not None and _has_hb(target, i):
                turn_starts[n_turn].add(i)
                hbond_kinds[(target, i)] = kind_label  # type: ignore[assignment]
                cur: int | None = i
                for _ in range(n_turn + 1):
                    if cur is not None:
                        turn_members.add(cur)
                        cur = continuous_next.get(cur)

    # Detect parallel and antiparallel beta-bridges
    bridge_partners: dict[int, set[tuple[int, Literal["parallel", "antiparallel"]]]] = {}
    protein_indices = [r.index for r in residues if r.entity_kind == "polymer_protein"]

    # Only check residue pairs linked by backbone H-bonds (or neighbors of linked pairs)
    candidate_pairs: set[tuple[int, int]] = set()
    for d_idx, a_idx in hbond_map:
        for i_cand in (d_idx, continuous_prev.get(d_idx), continuous_next.get(d_idx)):
            if i_cand is None:
                continue
            for j_cand in (a_idx, continuous_prev.get(a_idx), continuous_next.get(a_idx)):
                if j_cand is None or i_cand == j_cand:
                    continue
                pair = (i_cand, j_cand) if i_cand < j_cand else (j_cand, i_cand)
                candidate_pairs.add(pair)

    for i, j in candidate_pairs:
        ci, pi = res_chain_pos[i]
        cj, pj = res_chain_pos[j]
        if ci == cj and abs(pi - pj) < 3:
            continue
        im1, ip1 = continuous_prev.get(i), continuous_next.get(i)
        jm1, jp1 = continuous_prev.get(j), continuous_next.get(j)

        # Antiparallel bridge rules (Kabsch & Sander 1983)
        anti_1 = _has_hb(i, j) and _has_hb(j, i)
        anti_2 = _has_hb(ip1, jm1) and _has_hb(jp1, im1)
        if anti_1 or anti_2:
            bridge_partners.setdefault(i, set()).add((j, "antiparallel"))
            bridge_partners.setdefault(j, set()).add((i, "antiparallel"))
            if anti_1:
                hbond_kinds[(i, j)] = "sheet_antiparallel"
                hbond_kinds[(j, i)] = "sheet_antiparallel"
            if (
                anti_2
                and ip1 is not None
                and jm1 is not None
                and jp1 is not None
                and im1 is not None
            ):
                hbond_kinds[(ip1, jm1)] = "sheet_antiparallel"
                hbond_kinds[(jp1, im1)] = "sheet_antiparallel"

        # Parallel bridge rules
        para_1 = _has_hb(ip1, j) and _has_hb(j, im1)
        para_2 = _has_hb(jp1, i) and _has_hb(i, jm1)
        if para_1 or para_2:
            bridge_partners.setdefault(i, set()).add((j, "parallel"))
            bridge_partners.setdefault(j, set()).add((i, "parallel"))
            if para_1 and ip1 is not None and im1 is not None:
                hbond_kinds[(ip1, j)] = "sheet_parallel"
                hbond_kinds[(j, im1)] = "sheet_parallel"
            if para_2 and jp1 is not None and jm1 is not None:
                hbond_kinds[(jp1, i)] = "sheet_parallel"
                hbond_kinds[(i, jm1)] = "sheet_parallel"

    # Build final secondary structure assignment with standard DSSP precedence
    ss_map: dict[int, SecondaryStructure] = dict.fromkeys(protein_indices, "C")

    # 1. Bends (S): angle(CA[i-2]->CA[i], CA[i]->CA[i+2]) > 70 deg
    for i in protein_indices:
        im2 = continuous_prev.get(continuous_prev[i]) if i in continuous_prev else None
        ip2 = continuous_next.get(continuous_next[i]) if i in continuous_next else None
        if im2 is None or ip2 is None:
            continue
        ca_m2 = residues[im2].atom_map.get("CA")
        ca_0 = residues[i].atom_map.get("CA")
        ca_p2 = residues[ip2].atom_map.get("CA")
        if ca_m2 is not None and ca_0 is not None and ca_p2 is not None:
            ang = vec_angle_deg(
                vec_sub(_atom_pos(atoms[ca_0]), _atom_pos(atoms[ca_m2])),
                vec_sub(_atom_pos(atoms[ca_p2]), _atom_pos(atoms[ca_0])),
            )
            if ang is not None and ang > 70.0:
                ss_map[i] = "S"

    # 2. Turns (T)
    for i in turn_members:
        ss_map[i] = "T"

    # 3. Pi-helix (I) and 3_10-helix (G)
    for n_turn, ss_code in ((5, "I"), (3, "G")):
        for i in turn_starts[n_turn]:
            nxt = continuous_next.get(i)
            if nxt is not None and nxt in turn_starts[n_turn]:
                cur = nxt
                for _ in range(n_turn):
                    if cur is not None:
                        ss_map[cur] = ss_code  # type: ignore[assignment]
                        cur = continuous_next.get(cur)

    # 4. Beta-bridge (B) and extended beta-strand (E)
    for i, partners in bridge_partners.items():
        is_extended = False
        ip1 = continuous_next.get(i)
        im1 = continuous_prev.get(i)
        for j, orient in partners:
            jp1 = continuous_next.get(j)
            jm1 = continuous_prev.get(j)
            if orient == "parallel":
                if (
                    ip1 is not None
                    and jp1 is not None
                    and (jp1, "parallel") in bridge_partners.get(ip1, set())
                ) or (
                    im1 is not None
                    and jm1 is not None
                    and (jm1, "parallel") in bridge_partners.get(im1, set())
                ):
                    is_extended = True
                    break
            else:
                if (
                    ip1 is not None
                    and jm1 is not None
                    and (jm1, "antiparallel") in bridge_partners.get(ip1, set())
                ) or (
                    im1 is not None
                    and jp1 is not None
                    and (jp1, "antiparallel") in bridge_partners.get(im1, set())
                ):
                    is_extended = True
                    break
        ss_map[i] = "E" if is_extended else "B"

    # 5. Alpha-helix (H) takes highest precedence in DSSP
    for i in turn_starts[4]:
        nxt = continuous_next.get(i)
        if nxt is not None and nxt in turn_starts[4]:
            cur = nxt
            for _ in range(4):
                if cur is not None:
                    ss_map[cur] = "H"
                    cur = continuous_next.get(cur)

    # Emit deterministic sorted BackboneHBond list
    backbone_hbonds: list[BackboneHBond] = []
    for (d_idx, a_idx), (energy, r_on) in sorted(hbond_map.items()):
        n_atom_idx, n_pos, _ = donor_nh[d_idx]
        o_atom_idx, _, o_pos = acceptor_co[a_idx]
        kind = hbond_kinds.get((d_idx, a_idx), "turn_other")
        backbone_hbonds.append(
            BackboneHBond(
                donor_residue_index=d_idx,
                acceptor_residue_index=a_idx,
                donor_atom_index=n_atom_idx,
                acceptor_atom_index=o_atom_idx,
                point_donor=_round_vec3(n_pos),
                point_acceptor=_round_vec3(o_pos),
                distance_no_angstrom=round(r_on, 3),
                energy_kcal_mol=round(energy, 3),
                kind=kind,
            )
        )

    return ss_map, backbone_hbonds


def _build_spline_frames(
    structure: ParsedStructure,
    ss_map: dict[int, SecondaryStructure],
    continuous_next: dict[int, int],
) -> list[BackboneSplineFrame]:
    """Build twist-consistent per-residue orthonormal frames for ribbon sweeping."""
    atoms = structure.atoms
    residues = structure.residues
    frames: list[BackboneSplineFrame] = []
    segment_index = 0

    for chain in structure.chains:
        poly = [r for r in chain.polymer_residue_indices if "CA" in residues[r].atom_map]
        if not poly:
            continue

        # Split chain into peptide-continuous segments
        segments: list[list[int]] = []
        current_seg: list[int] = [poly[0]]
        for k in range(1, len(poly)):
            if continuous_next.get(poly[k - 1]) == poly[k]:
                current_seg.append(poly[k])
            else:
                segments.append(current_seg)
                current_seg = [poly[k]]
        segments.append(current_seg)

        for seg in segments:
            seg_len = len(seg)
            ca_positions = [_atom_pos(atoms[residues[r].atom_map["CA"]]) for r in seg]
            prev_normal: Vec3 | None = None

            for idx_in_seg, res_idx in enumerate(seg):
                ca = ca_positions[idx_in_seg]
                if seg_len == 1:
                    tangent: Vec3 = (1.0, 0.0, 0.0)
                elif idx_in_seg == 0:
                    tangent = vec_normalize(vec_sub(ca_positions[1], ca_positions[0])) or (
                        1.0,
                        0.0,
                        0.0,
                    )
                elif idx_in_seg == seg_len - 1:
                    tangent = vec_normalize(vec_sub(ca_positions[-1], ca_positions[-2])) or (
                        1.0,
                        0.0,
                        0.0,
                    )
                else:
                    tangent = vec_normalize(
                        vec_sub(ca_positions[idx_in_seg + 1], ca_positions[idx_in_seg - 1])
                    ) or (1.0, 0.0, 0.0)

                # Reference peptide plane vector C -> O
                res = residues[res_idx]
                ic = res.atom_map.get("C")
                io = res.atom_map.get("O")
                raw_normal: Vec3 | None = None
                if ic is not None and io is not None:
                    co = vec_sub(_atom_pos(atoms[io]), _atom_pos(atoms[ic]))
                    # Gram-Schmidt orthogonalize against tangent
                    proj = vec_sub(co, vec_scale(tangent, vec_dot(co, tangent)))
                    raw_normal = vec_normalize(proj)

                if raw_normal is None:
                    if prev_normal is not None:
                        proj = vec_sub(
                            prev_normal, vec_scale(tangent, vec_dot(prev_normal, tangent))
                        )
                        raw_normal = vec_normalize(proj)
                    if raw_normal is None:
                        fallback = (0.0, 1.0, 0.0) if abs(tangent[1]) < 0.9 else (1.0, 0.0, 0.0)
                        raw_normal = vec_normalize(vec_cross(tangent, fallback)) or (0.0, 1.0, 0.0)

                # Flip alternating carbonyl normals in beta-sheets / loops so ribbon doesn't twist 180 deg
                if prev_normal is not None and vec_dot(raw_normal, prev_normal) < 0.0:
                    raw_normal = vec_scale(raw_normal, -1.0)

                binormal = vec_normalize(vec_cross(tangent, raw_normal)) or (0.0, 0.0, 1.0)
                prev_normal = raw_normal

                frames.append(
                    BackboneSplineFrame(
                        residue_index=res_idx,
                        chain_index=chain.index,
                        segment_index=segment_index,
                        secondary_structure=ss_map.get(res_idx, "C"),
                        ca_coord=_round_vec3(ca),
                        tangent=_round_vec3(tangent),
                        normal=_round_vec3(raw_normal),
                        binormal=_round_vec3(binormal),
                    )
                )

            segment_index += 1

    return frames


def analyze_structure_geometry(structure: ParsedStructure) -> StructureGeometry:
    """Compute dihedrals, DSSP, backbone H-bonds, spline frames, and camera framing."""
    atoms = structure.atoms
    residues = structure.residues

    # Determine peptide-bond continuity within each chain
    continuous_prev: dict[int, int] = {}
    continuous_next: dict[int, int] = {}

    for chain in structure.chains:
        poly = chain.polymer_residue_indices
        for k in range(len(poly) - 1):
            r_prev = residues[poly[k]]
            r_next = residues[poly[k + 1]]
            if r_prev.entity_kind != "polymer_protein" or r_next.entity_kind != "polymer_protein":
                continue
            ic = r_prev.atom_map.get("C")
            in_ = r_next.atom_map.get("N")
            if ic is None or in_ is None:
                continue
            if vec_dist(_atom_pos(atoms[ic]), _atom_pos(atoms[in_])) <= PEPTIDE_BOND_MAX_DIST:
                continuous_next[r_prev.index] = r_next.index
                continuous_prev[r_next.index] = r_prev.index

    ss_map, backbone_hbonds = _compute_dssp_and_hbonds(structure, continuous_prev, continuous_next)

    residue_geometries: list[ResidueGeometry] = []
    for res in residues:
        if res.entity_kind != "polymer_protein":
            residue_geometries.append(
                ResidueGeometry(
                    residue_index=res.index,
                    secondary_structure="C",
                    phi_deg=None,
                    psi_deg=None,
                    omega_deg=None,
                    is_cis_peptide=False,
                    ramachandran_region="non_protein",
                )
            )
            continue

        phi: float | None = None
        psi: float | None = None
        omega: float | None = None

        in_ = res.atom_map.get("N")
        ica = res.atom_map.get("CA")
        ic = res.atom_map.get("C")

        prev_idx = continuous_prev.get(res.index)
        if prev_idx is not None and in_ is not None and ica is not None and ic is not None:
            prev_res = residues[prev_idx]
            prev_c = prev_res.atom_map.get("C")
            prev_ca = prev_res.atom_map.get("CA")
            if prev_c is not None:
                phi = dihedral_deg(
                    _atom_pos(atoms[prev_c]),
                    _atom_pos(atoms[in_]),
                    _atom_pos(atoms[ica]),
                    _atom_pos(atoms[ic]),
                )
            if prev_ca is not None and prev_c is not None:
                omega = dihedral_deg(
                    _atom_pos(atoms[prev_ca]),
                    _atom_pos(atoms[prev_c]),
                    _atom_pos(atoms[in_]),
                    _atom_pos(atoms[ica]),
                )

        next_idx = continuous_next.get(res.index)
        if next_idx is not None and in_ is not None and ica is not None and ic is not None:
            next_n = residues[next_idx].atom_map.get("N")
            if next_n is not None:
                psi = dihedral_deg(
                    _atom_pos(atoms[in_]),
                    _atom_pos(atoms[ica]),
                    _atom_pos(atoms[ic]),
                    _atom_pos(atoms[next_n]),
                )

        is_cis = omega is not None and abs(omega) < 45.0
        rama = _classify_ramachandran(res.res_name, phi, psi)

        residue_geometries.append(
            ResidueGeometry(
                residue_index=res.index,
                secondary_structure=ss_map.get(res.index, "C"),
                phi_deg=round(phi, 2) if phi is not None else None,
                psi_deg=round(psi, 2) if psi is not None else None,
                omega_deg=round(omega, 2) if omega is not None else None,
                is_cis_peptide=is_cis,
                ramachandran_region=rama,
            )
        )

    spline_frames = _build_spline_frames(structure, ss_map, continuous_next)
    all_coords = [_atom_pos(a) for a in atoms]
    center, radius, camera = compute_camera_pose(all_coords)

    return StructureGeometry(
        residue_geometries=tuple(residue_geometries),
        backbone_hbonds=tuple(backbone_hbonds),
        spline_frames=tuple(spline_frames),
        bounding_center=center,
        bounding_radius_angstrom=radius,
        default_camera=camera,
    )
