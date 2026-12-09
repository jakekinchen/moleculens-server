"""Rigid-body 3D structural superposition (Horn/Kabsch), RMSD, TM-score, and morphing.

Uses exact sequence alignment (Needleman-Wunsch) + Horn's 4x4 quaternion
eigensystem via cyclic Jacobi rotations to compute guaranteed proper rotations
(det(R) = +1) without external dependencies, plus packed ``<f4`` apo<->holo
interpolation frames ready for Web and native Swift Metal vertex animation.
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass

from moleculens.compute.protein.geometry import Vec3, vec_dist
from moleculens.compute.protein.parser import (
    ParsedChain,
    ParsedResidue,
    ParsedStructure,
    ProteinAnalysisError,
    pack_float32_b64,
    pack_uint32_b64,
    parse_protein_structure,
)


@dataclass(frozen=True)
class AlignedResiduePair:
    """One paired residue between mobile and target structures."""

    mobile_residue_index: int
    target_residue_index: int
    mobile_res_name: str
    target_res_name: str
    ca_distance_angstrom: float


@dataclass(frozen=True)
class MorphTrajectory:
    """Packed GPU-ready interpolation frames across matched atoms."""

    atom_count: int
    bond_count: int
    frame_count: int
    matched_mobile_atom_indices: tuple[int, ...]
    matched_target_atom_indices: tuple[int, ...]
    residue_indices_b64: str  # <u4 mapped to mobile residue index
    atomic_numbers_b64: str  # <u4
    bond_indices_b64: str  # <u4
    frame_coords_b64: tuple[str, ...]  # frame_count entries of gzipped <f4 [x,y,z,...]


@dataclass(frozen=True)
class AlignmentResult:
    """Complete structural superposition and optional morph trajectory result."""

    mobile_sha256: str
    target_sha256: str
    mobile_chain_id: str
    target_chain_id: str
    aligned_pair_count: int
    sequence_identity: float
    ca_rmsd_angstrom: float
    tm_score_target: float
    rotation_matrix_3x3: tuple[float, ...]  # 9 row-major floats
    translation: Vec3
    transform_matrix_4x4: tuple[float, ...]  # 16 row-major floats
    paired_residues: tuple[AlignedResiduePair, ...]
    mobile_per_residue_rmsd_b64: str  # <f4 length=len(mobile.residues), -1.0 if unpaired
    aligned_mobile_coords_b64: str  # <f4 length=3*len(mobile.atoms)
    morph: MorphTrajectory | None
    compute_time_ms: float


# Atomic number map for morph buffer packing
_ELEM_Z: dict[str, int] = {
    "H": 1,
    "C": 6,
    "N": 7,
    "O": 8,
    "F": 9,
    "NA": 11,
    "MG": 12,
    "P": 15,
    "S": 16,
    "CL": 17,
    "K": 19,
    "CA": 20,
    "MN": 25,
    "FE": 26,
    "CO": 27,
    "NI": 28,
    "CU": 29,
    "ZN": 30,
    "SE": 34,
    "BR": 35,
    "I": 53,
}


def _jacobi_largest_eigenvector_4x4(mat: list[list[float]]) -> tuple[float, float, float, float]:
    """Find unit eigenvector for the largest eigenvalue of a symmetric 4x4 matrix."""
    a = [row[:] for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]

    for _ in range(40):
        # Find largest off-diagonal entry
        p, q = 0, 1
        max_val = abs(a[0][1])
        for i in range(4):
            for j in range(i + 1, 4):
                val = abs(a[i][j])
                if val > max_val:
                    max_val = val
                    p, q = i, j
        if max_val < 1e-14:
            break

        app = a[p][p]
        aqq = a[q][q]
        apq = a[p][q]
        tau = (aqq - app) / (2.0 * apq)
        t = (1.0 if tau >= 0.0 else -1.0) / (abs(tau) + math.sqrt(1.0 + tau * tau))
        c = 1.0 / math.sqrt(1.0 + t * t)
        s = t * c

        a[p][p] = app - t * apq
        a[q][q] = aqq + t * apq
        a[p][q] = 0.0
        a[q][p] = 0.0

        for r in range(4):
            if r != p and r != q:
                arp = a[r][p]
                arq = a[r][q]
                a[r][p] = a[p][r] = c * arp - s * arq
                a[r][q] = a[q][r] = s * arp + c * arq

        for r in range(4):
            vrp = v[r][p]
            vrq = v[r][q]
            v[r][p] = c * vrp - s * vrq
            v[r][q] = s * vrp + c * vrq

    best_col = max(range(4), key=lambda k: a[k][k])
    qvec = [v[r][best_col] for r in range(4)]
    mag = math.sqrt(sum(x * x for x in qvec))
    if mag < 1e-12:
        return (1.0, 0.0, 0.0, 0.0)
    return (qvec[0] / mag, qvec[1] / mag, qvec[2] / mag, qvec[3] / mag)


def compute_horn_kabsch(
    mobile_pts: list[Vec3],
    target_pts: list[Vec3],
) -> tuple[tuple[tuple[float, float, float], ...], Vec3]:
    """Compute optimal proper 3D rotation R (det=+1) and translation t minimizing |R p + t - q|^2."""
    n = len(mobile_pts)
    if n < 3 or n != len(target_pts):
        raise ProteinAnalysisError(
            "At least 3 paired C-alpha atoms are required for 3D superposition",
            "insufficient_alignment_pairs",
        )

    mp = (
        sum(p[0] for p in mobile_pts) / n,
        sum(p[1] for p in mobile_pts) / n,
        sum(p[2] for p in mobile_pts) / n,
    )
    mq = (
        sum(q[0] for q in target_pts) / n,
        sum(q[1] for q in target_pts) / n,
        sum(q[2] for q in target_pts) / n,
    )

    sxx = sxy = sxz = 0.0
    syx = syy = syz = 0.0
    szx = szy = szz = 0.0

    for p, q in zip(mobile_pts, target_pts, strict=True):
        px, py, pz = p[0] - mp[0], p[1] - mp[1], p[2] - mp[2]
        qx, qy, qz = q[0] - mq[0], q[1] - mq[1], q[2] - mq[2]
        sxx += px * qx
        sxy += px * qy
        sxz += px * qz
        syx += py * qx
        syy += py * qy
        syz += py * qz
        szx += pz * qx
        szy += pz * qy
        szz += pz * qz

    # Horn (1987) symmetric 4x4 quaternion matrix N
    n_mat = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    w, x, y, z = _jacobi_largest_eigenvector_4x4(n_mat)

    r_mat = (
        (1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)),
        (2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)),
        (2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)),
    )

    rp = (
        r_mat[0][0] * mp[0] + r_mat[0][1] * mp[1] + r_mat[0][2] * mp[2],
        r_mat[1][0] * mp[0] + r_mat[1][1] * mp[1] + r_mat[1][2] * mp[2],
        r_mat[2][0] * mp[0] + r_mat[2][1] * mp[1] + r_mat[2][2] * mp[2],
    )
    t_vec = (mq[0] - rp[0], mq[1] - rp[1], mq[2] - rp[2])
    return r_mat, t_vec


def _apply_transform(
    pt: Vec3,
    r_mat: tuple[tuple[float, float, float], ...],
    t_vec: Vec3,
) -> Vec3:
    return (
        r_mat[0][0] * pt[0] + r_mat[0][1] * pt[1] + r_mat[0][2] * pt[2] + t_vec[0],
        r_mat[1][0] * pt[0] + r_mat[1][1] * pt[1] + r_mat[1][2] * pt[2] + t_vec[1],
        r_mat[2][0] * pt[0] + r_mat[2][1] * pt[1] + r_mat[2][2] * pt[2] + t_vec[2],
    )


def _needleman_wunsch_pairs(seq_a: str, seq_b: str) -> list[tuple[int, int]]:
    """Global Needleman-Wunsch sequence alignment returning aligned (idx_a, idx_b) pairs."""
    n, m = len(seq_a), len(seq_b)
    if n == 0 or m == 0:
        return []

    # If sequences are very long, fall back to direct index pairing up to min length
    if n * m > 2_500_000:
        return [(i, i) for i in range(min(n, m))]

    match_s = 2
    mismatch_s = -1
    gap_s = -2

    dp = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap_s
    for j in range(1, m + 1):
        dp[0][j] = j * gap_s

    for i in range(1, n + 1):
        ca = seq_a[i - 1]
        row = dp[i]
        prev = dp[i - 1]
        for j in range(1, m + 1):
            diag = prev[j - 1] + (match_s if ca == seq_b[j - 1] else mismatch_s)
            up = prev[j] + gap_s
            left = row[j - 1] + gap_s
            best = diag
            if up > best:
                best = up
            if left > best:
                best = left
            row[j] = best

    # Traceback
    pairs: list[tuple[int, int]] = []
    i, j = n, m
    while i > 0 and j > 0:
        score = dp[i][j]
        step = match_s if seq_a[i - 1] == seq_b[j - 1] else mismatch_s
        if score == dp[i - 1][j - 1] + step:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif score == dp[i - 1][j] + gap_s:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


def _select_polymer_chain(structure: ParsedStructure, chain_id: str | None) -> ParsedChain:
    protein_chains = [
        c
        for c in structure.chains
        if c.entity_kind == "polymer_protein" and c.polymer_residue_indices
    ]
    if not protein_chains:
        raise ProteinAnalysisError(
            "Structure contains no protein polymer chains", "no_protein_chain"
        )
    if chain_id is not None:
        for ch in protein_chains:
            if ch.chain_id == chain_id:
                return ch
        raise ProteinAnalysisError(f"Protein chain {chain_id!r} not found", "chain_not_found")
    return max(protein_chains, key=lambda c: len(c.polymer_residue_indices))


def _build_morph(
    mobile: ParsedStructure,
    target: ParsedStructure,
    residue_pairs: list[tuple[int, int]],
    aligned_mobile_positions: list[Vec3],
    morph_frames: int,
) -> MorphTrajectory | None:
    if morph_frames <= 0:
        return None

    matched_m_atoms: list[int] = []
    matched_t_atoms: list[int] = []
    src_to_morph: dict[int, int] = {}

    for m_res_idx, t_res_idx in residue_pairs:
        m_res: ParsedResidue = mobile.residues[m_res_idx]
        t_res: ParsedResidue = target.residues[t_res_idx]
        for a_idx in m_res.atom_indices:
            ma = mobile.atoms[a_idx]
            if ma.is_hydrogen:
                continue
            ta_idx = t_res.atom_map.get(ma.name)
            if ta_idx is None or target.atoms[ta_idx].is_hydrogen:
                continue
            src_to_morph[a_idx] = len(matched_m_atoms)
            matched_m_atoms.append(a_idx)
            matched_t_atoms.append(ta_idx)

    if not matched_m_atoms:
        return None

    # Bonds among matched atoms (from mobile covalent topology)
    morph_bonds: list[int] = []
    for a, b in mobile.bonds:
        if a in src_to_morph and b in src_to_morph:
            morph_bonds.extend((src_to_morph[a], src_to_morph[b]))

    res_indices = [mobile.atoms[idx].residue_index for idx in matched_m_atoms]
    atomic_nums = [_ELEM_Z.get(mobile.atoms[idx].element.upper(), 6) for idx in matched_m_atoms]

    # Smooth cosine ease-in-out frames from aligned mobile (t=0) -> target (t=1)
    n_frames = max(2, morph_frames)
    frames_b64: list[str] = []
    for f_idx in range(n_frames):
        u = f_idx / (n_frames - 1)
        alpha = 0.5 - 0.5 * math.cos(math.pi * u)  # Smooth ease-in-out
        coords: list[float] = []
        for m_idx, t_idx in zip(matched_m_atoms, matched_t_atoms, strict=True):
            mp = aligned_mobile_positions[m_idx]
            ta = target.atoms[t_idx]
            coords.extend(
                (
                    mp[0] + alpha * (ta.x - mp[0]),
                    mp[1] + alpha * (ta.y - mp[1]),
                    mp[2] + alpha * (ta.z - mp[2]),
                )
            )
        frames_b64.append(pack_float32_b64(coords))

    return MorphTrajectory(
        atom_count=len(matched_m_atoms),
        bond_count=len(morph_bonds) // 2,
        frame_count=n_frames,
        matched_mobile_atom_indices=tuple(matched_m_atoms),
        matched_target_atom_indices=tuple(matched_t_atoms),
        residue_indices_b64=pack_uint32_b64(res_indices),
        atomic_numbers_b64=pack_uint32_b64(atomic_nums),
        bond_indices_b64=pack_uint32_b64(morph_bonds),
        frame_coords_b64=tuple(frames_b64),
    )


def align_protein_structures(
    mobile_content: str,
    target_content: str,
    *,
    mobile_format_hint: str | None = None,
    target_format_hint: str | None = None,
    mobile_chain_id: str | None = None,
    target_chain_id: str | None = None,
    morph_frames: int = 0,
    prefer_gemmi: bool = True,
) -> AlignmentResult:
    """Superpose mobile protein onto target protein and optionally build morph frames."""
    if not 0 <= morph_frames <= 30:
        raise ProteinAnalysisError("morph_frames must be between 0 and 30", "invalid_parameters")

    t0 = time.monotonic()
    mobile = parse_protein_structure(
        mobile_content,
        format_hint=mobile_format_hint,
        include_waters=False,
        prefer_gemmi=prefer_gemmi,
    )
    target = parse_protein_structure(
        target_content,
        format_hint=target_format_hint,
        include_waters=False,
        prefer_gemmi=prefer_gemmi,
    )

    m_chain = _select_polymer_chain(mobile, mobile_chain_id)
    t_chain = _select_polymer_chain(target, target_chain_id)

    m_poly = m_chain.polymer_residue_indices
    t_poly = t_chain.polymer_residue_indices
    seq_pairs = _needleman_wunsch_pairs(m_chain.sequence, t_chain.sequence)

    # Keep pairs where both residues contain a C-alpha atom
    ca_res_pairs: list[tuple[int, int]] = []
    mobile_ca_pts: list[Vec3] = []
    target_ca_pts: list[Vec3] = []
    ident_count = 0

    for mi, ti in seq_pairs:
        mr_idx = m_poly[mi]
        tr_idx = t_poly[ti]
        mr = mobile.residues[mr_idx]
        tr = target.residues[tr_idx]
        mca = mr.atom_map.get("CA")
        tca = tr.atom_map.get("CA")
        if mca is None or tca is None:
            continue
        ca_res_pairs.append((mr_idx, tr_idx))
        ma = mobile.atoms[mca]
        ta = target.atoms[tca]
        mobile_ca_pts.append((ma.x, ma.y, ma.z))
        target_ca_pts.append((ta.x, ta.y, ta.z))
        if mr.one_letter == tr.one_letter:
            ident_count += 1

    if len(ca_res_pairs) < 3:
        raise ProteinAnalysisError(
            f"Only {len(ca_res_pairs)} aligned C-alpha pairs found; need at least 3",
            "insufficient_alignment_pairs",
        )

    r_mat, t_vec = compute_horn_kabsch(mobile_ca_pts, target_ca_pts)

    # Transform all mobile atoms
    aligned_mobile_positions: list[Vec3] = [
        _apply_transform((a.x, a.y, a.z), r_mat, t_vec) for a in mobile.atoms
    ]
    flat_aligned_coords = [c for p in aligned_mobile_positions for c in p]

    # Per-residue C-alpha distance, global RMSD, and TM-score (normalized by target length)
    per_res_rmsd = [-1.0] * len(mobile.residues)
    paired_out: list[AlignedResiduePair] = []
    sq_sum = 0.0

    l_target = max(1, len(t_poly))
    d0 = max(0.5, 1.24 * ((l_target - 15) ** (1.0 / 3.0)) - 1.8) if l_target > 15 else 0.5
    tm_sum = 0.0

    for (mr_idx, tr_idx), tp in zip(ca_res_pairs, target_ca_pts, strict=True):
        mr = mobile.residues[mr_idx]
        tr = target.residues[tr_idx]
        mp_aligned = aligned_mobile_positions[mr.atom_map["CA"]]
        d = vec_dist(mp_aligned, tp)
        sq_sum += d * d
        tm_sum += 1.0 / (1.0 + (d / d0) ** 2)
        per_res_rmsd[mr_idx] = d
        paired_out.append(
            AlignedResiduePair(
                mobile_residue_index=mr_idx,
                target_residue_index=tr_idx,
                mobile_res_name=mr.res_name,
                target_res_name=tr.res_name,
                ca_distance_angstrom=round(d, 4),
            )
        )

    ca_rmsd = math.sqrt(sq_sum / len(ca_res_pairs))
    tm_score = tm_sum / l_target
    seq_identity = ident_count / len(ca_res_pairs)

    rot_flat = tuple(round(r_mat[i][j], 8) for i in range(3) for j in range(3))
    trans_rounded = (round(t_vec[0], 6), round(t_vec[1], 6), round(t_vec[2], 6))
    mat4 = (
        rot_flat[0],
        rot_flat[1],
        rot_flat[2],
        trans_rounded[0],
        rot_flat[3],
        rot_flat[4],
        rot_flat[5],
        trans_rounded[1],
        rot_flat[6],
        rot_flat[7],
        rot_flat[8],
        trans_rounded[2],
        0.0,
        0.0,
        0.0,
        1.0,
    )

    morph = _build_morph(
        mobile,
        target,
        ca_res_pairs,
        aligned_mobile_positions,
        morph_frames,
    )

    return AlignmentResult(
        mobile_sha256=mobile.structure_sha256,
        target_sha256=target.structure_sha256,
        mobile_chain_id=m_chain.chain_id,
        target_chain_id=t_chain.chain_id,
        aligned_pair_count=len(ca_res_pairs),
        sequence_identity=round(seq_identity, 4),
        ca_rmsd_angstrom=round(ca_rmsd, 4),
        tm_score_target=round(tm_score, 4),
        rotation_matrix_3x3=rot_flat,
        translation=trans_rounded,
        transform_matrix_4x4=mat4,
        paired_residues=tuple(paired_out),
        mobile_per_residue_rmsd_b64=pack_float32_b64(per_res_rmsd),
        aligned_mobile_coords_b64=pack_float32_b64(flat_aligned_coords),
        morph=morph,
        compute_time_ms=round((time.monotonic() - t0) * 1000.0, 2),
    )
