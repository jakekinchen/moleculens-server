"""Deterministic spatial non-covalent contact engine for proteins and ligands.

Detects H-bonds, salt bridges, pi-pi stacking, cation-pi, halogen bonds,
disulfide bridges, metal coordination, hydrophobic contacts, ligand pockets,
and chain-chain interfaces using an O(N) 3D spatial hash grid.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Generic, Literal, TypeVar

from moleculens.compute.protein.constants import (
    HALOGEN_ELEMENTS,
    METAL_COORDINATION_CUTOFFS,
    METAL_ELEMENTS,
    POLAR_ELEMENTS,
    VDW_RADII,
    resolve_amino_acid,
)
from moleculens.compute.protein.geometry import (
    CameraPose,
    Vec3,
    compute_camera_pose,
    vec_angle_deg,
    vec_dist,
    vec_dot,
    vec_normalize,
    vec_sub,
)
from moleculens.compute.protein.parser import (
    ParsedAtom,
    ParsedResidue,
    ParsedStructure,
)

T = TypeVar("T")

ContactKind = Literal[
    "hydrogen_bond",
    "salt_bridge",
    "pi_stacking",
    "cation_pi",
    "halogen_bond",
    "disulfide",
    "metal_coordination",
    "hydrophobic",
]

ContactSubkind = Literal[
    "ligand_protein",
    "sidechain_sidechain",
    "sidechain_backbone",
    "backbone_backbone",
    "protein_protein",
    "parallel_displaced",
    "t_shaped",
    "protein_metal",
    "ligand_metal",
    "water_mediated",
    "general",
]

HydrophobicScope = Literal["ligand_only", "ligand_and_interface", "all"]


@dataclass(frozen=True)
class NonCovalentContact:
    """Explicitly positioned interaction ready for 3Dmol.js and Swift Metal/RealityKit."""

    id: str
    kind: ContactKind
    subkind: ContactSubkind
    residue_a_index: int
    residue_b_index: int
    atom_a_index: int | None
    atom_b_index: int | None
    point_a: Vec3
    point_b: Vec3
    distance_angstrom: float
    angle_deg: float | None
    used_explicit_hydrogens: bool


@dataclass(frozen=True)
class LigandPocketSummary:
    """Binding pocket neighborhood and default focus camera for a ligand or ion."""

    ligand_index: int
    residue_index: int
    pocket_radius_angstrom: float
    lining_residue_indices: tuple[int, ...]
    lining_atom_indices: tuple[int, ...]
    contact_ids: tuple[str, ...]
    focus_camera: CameraPose


@dataclass(frozen=True)
class ChainInterfaceSummary:
    """Inter-chain interface residue sets for oligomeric structures."""

    chain_a_index: int
    chain_b_index: int
    chain_a_residue_indices: tuple[int, ...]
    chain_b_residue_indices: tuple[int, ...]
    atom_pair_count: int


@dataclass(frozen=True)
class _AromaticRing:
    residue_index: int
    atom_indices: tuple[int, ...]
    centroid: Vec3
    normal: Vec3
    is_ligand: bool


@dataclass(frozen=True)
class _ChargedSite:
    residue_index: int
    atom_indices: tuple[int, ...]
    centroid: Vec3
    sign: Literal["positive", "negative"]
    is_ligand: bool


class SpatialGrid(Generic[T]):
    """Simple uniform 3D spatial hash grid for O(1) average radius queries."""

    def __init__(self, cell_size: float) -> None:
        self.cell_size = max(cell_size, 0.5)
        self._cells: dict[tuple[int, int, int], list[tuple[Vec3, T]]] = {}

    def _cell(self, pos: Vec3) -> tuple[int, int, int]:
        inv = 1.0 / self.cell_size
        return (
            math.floor(pos[0] * inv),
            math.floor(pos[1] * inv),
            math.floor(pos[2] * inv),
        )

    def insert(self, pos: Vec3, item: T) -> None:
        self._cells.setdefault(self._cell(pos), []).append((pos, item))

    def query(self, pos: Vec3, radius: float) -> list[tuple[float, Vec3, T]]:
        r_cells = math.ceil(radius / self.cell_size)
        cx, cy, cz = self._cell(pos)
        r2 = radius * radius
        out: list[tuple[float, Vec3, T]] = []
        for dx in range(-r_cells, r_cells + 1):
            for dy in range(-r_cells, r_cells + 1):
                for dz in range(-r_cells, r_cells + 1):
                    bucket = self._cells.get((cx + dx, cy + dy, cz + dz))
                    if not bucket:
                        continue
                    for p, item in bucket:
                        vx = p[0] - pos[0]
                        vy = p[1] - pos[1]
                        vz = p[2] - pos[2]
                        d2 = vx * vx + vy * vy + vz * vz
                        if d2 <= r2:
                            out.append((math.sqrt(d2), p, item))
        return out


def _pos(atom: ParsedAtom) -> Vec3:
    return (atom.x, atom.y, atom.z)


def _round3(v: Vec3) -> Vec3:
    return (round(v[0], 4), round(v[1], 4), round(v[2], 4))


def _build_adjacency(structure: ParsedStructure) -> dict[int, list[int]]:
    adj: dict[int, list[int]] = {}
    for a, b in structure.bonds:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    return adj


def _fit_ring_plane(coords: list[Vec3]) -> tuple[Vec3, Vec3, float] | None:
    """Compute centroid, unit normal, and max out-of-plane deviation for a ring."""
    n = len(coords)
    if n < 5:
        return None
    cx = sum(p[0] for p in coords) / n
    cy = sum(p[1] for p in coords) / n
    cz = sum(p[2] for p in coords) / n
    centroid = (cx, cy, cz)

    # Newell's method for robust polygon normal
    nx = ny = nz = 0.0
    for i in range(n):
        p1 = coords[i]
        p2 = coords[(i + 1) % n]
        nx += (p1[1] - p2[1]) * (p1[2] + p2[2])
        ny += (p1[2] - p2[2]) * (p1[0] + p2[0])
        nz += (p1[0] - p2[0]) * (p1[1] + p2[1])
    normal = vec_normalize((nx, ny, nz))
    if normal is None:
        return None

    max_dev = max(abs(vec_dot(vec_sub(p, centroid), normal)) for p in coords)
    return centroid, normal, max_dev


def _find_ligand_planar_rings(
    res: ParsedResidue,
    atoms: tuple[ParsedAtom, ...],
    adj: dict[int, list[int]],
) -> list[_AromaticRing]:
    """Detect planar 5- and 6-membered rings inside a ligand residue."""
    heavy = {
        idx
        for idx in res.atom_indices
        if not atoms[idx].is_hydrogen and atoms[idx].element in {"C", "N", "O", "S"}
    }
    if len(heavy) < 5:
        return []

    seen_cycles: set[frozenset[int]] = set()
    rings: list[_AromaticRing] = []

    def _dfs(start: int, current: int, path: list[int], visited: set[int]) -> None:
        if len(path) > 6:
            return
        for nb in adj.get(current, ()):
            if nb not in heavy:
                continue
            if nb == start and len(path) in (5, 6):
                key = frozenset(path)
                if key not in seen_cycles:
                    seen_cycles.add(key)
                    coords = [_pos(atoms[i]) for i in path]
                    plane = _fit_ring_plane(coords)
                    if plane is not None:
                        centroid, normal, max_dev = plane
                        # Planar aromatic rings deviate < 0.15 A from plane
                        if max_dev <= 0.15:
                            rings.append(
                                _AromaticRing(
                                    residue_index=res.index,
                                    atom_indices=tuple(path),
                                    centroid=centroid,
                                    normal=normal,
                                    is_ligand=True,
                                )
                            )
                continue
            if nb > start and nb not in visited and len(path) < 6:
                visited.add(nb)
                path.append(nb)
                _dfs(start, nb, path, visited)
                path.pop()
                visited.remove(nb)

    for start in sorted(heavy):
        _dfs(start, start, [start], {start})

    return rings


def _collect_aromatic_rings(
    structure: ParsedStructure,
    adj: dict[int, list[int]],
) -> list[_AromaticRing]:
    atoms = structure.atoms
    rings: list[_AromaticRing] = []

    for res in structure.residues:
        if res.entity_kind == "polymer_protein":
            aa = resolve_amino_acid(res.res_name)
            if aa is None or not aa.aromatic_rings:
                continue
            for ring_names in aa.aromatic_rings:
                ring_indices = [res.atom_map[nm] for nm in ring_names if nm in res.atom_map]
                if len(ring_indices) != len(ring_names):
                    continue
                plane = _fit_ring_plane([_pos(atoms[i]) for i in ring_indices])
                if plane is None:
                    continue
                centroid, normal, _ = plane
                rings.append(
                    _AromaticRing(
                        residue_index=res.index,
                        atom_indices=tuple(ring_indices),
                        centroid=centroid,
                        normal=normal,
                        is_ligand=False,
                    )
                )
        elif res.entity_kind == "ligand":
            rings.extend(_find_ligand_planar_rings(res, atoms, adj))

    return rings


def _collect_charged_sites(
    structure: ParsedStructure,
    adj: dict[int, list[int]],
    ph: float,
) -> list[_ChargedSite]:
    atoms = structure.atoms
    sites: list[_ChargedSite] = []

    for res in structure.residues:
        if res.entity_kind == "polymer_protein":
            aa = resolve_amino_acid(res.res_name)
            if aa is None:
                continue
            if aa.positive_atoms:
                # Include His as cationic if protonated (pH <= 6.8 or HIP/HSP)
                if aa.res_name == "HIS" and ph > 6.8 and res.res_name not in ("HIP", "HSP"):
                    continue
                idxs = tuple(
                    res.atom_map[nm] for nm in sorted(aa.positive_atoms) if nm in res.atom_map
                )
                if idxs:
                    c = (
                        sum(atoms[i].x for i in idxs) / len(idxs),
                        sum(atoms[i].y for i in idxs) / len(idxs),
                        sum(atoms[i].z for i in idxs) / len(idxs),
                    )
                    sites.append(_ChargedSite(res.index, idxs, c, "positive", False))
            if aa.negative_atoms:
                if ph < 3.0 and res.res_name in ("ASH", "GLH"):
                    continue
                idxs = tuple(
                    res.atom_map[nm] for nm in sorted(aa.negative_atoms) if nm in res.atom_map
                )
                if idxs:
                    c = (
                        sum(atoms[i].x for i in idxs) / len(idxs),
                        sum(atoms[i].y for i in idxs) / len(idxs),
                        sum(atoms[i].z for i in idxs) / len(idxs),
                    )
                    sites.append(_ChargedSite(res.index, idxs, c, "negative", False))
            # C-terminal carboxylate OXT
            if "OXT" in res.atom_map and "O" in res.atom_map:
                idxs = (res.atom_map["O"], res.atom_map["OXT"])
                c = (
                    (atoms[idxs[0]].x + atoms[idxs[1]].x) * 0.5,
                    (atoms[idxs[0]].y + atoms[idxs[1]].y) * 0.5,
                    (atoms[idxs[0]].z + atoms[idxs[1]].z) * 0.5,
                )
                sites.append(_ChargedSite(res.index, idxs, c, "negative", False))
        elif res.entity_kind == "ligand":
            # Detect explicitly charged ligand atoms + carboxylate / phosphate / guanidinium motifs
            for idx in res.atom_indices:
                a = atoms[idx]
                if a.formal_charge > 0:
                    sites.append(_ChargedSite(res.index, (idx,), _pos(a), "positive", True))
                elif a.formal_charge < 0:
                    sites.append(_ChargedSite(res.index, (idx,), _pos(a), "negative", True))
                elif a.element == "P":
                    # Phosphate oxygens are anionic at physiological pH
                    ox = [nb for nb in adj.get(idx, ()) if atoms[nb].element == "O"]
                    if len(ox) >= 3:
                        sites.append(_ChargedSite(res.index, tuple(ox), _pos(a), "negative", True))
                elif a.element == "C":
                    # Terminal carboxylate (-COO-) in ligand
                    term_ox = [
                        nb
                        for nb in adj.get(idx, ())
                        if atoms[nb].element == "O"
                        and sum(1 for k in adj.get(nb, ()) if not atoms[k].is_hydrogen) == 1
                    ]
                    if len(term_ox) >= 2:
                        c = (
                            sum(atoms[i].x for i in term_ox) / len(term_ox),
                            sum(atoms[i].y for i in term_ox) / len(term_ox),
                            sum(atoms[i].z for i in term_ox) / len(term_ox),
                        )
                        sites.append(_ChargedSite(res.index, tuple(term_ox), c, "negative", True))

    return sites


def _is_hbond_donor(
    atom: ParsedAtom, res: ParsedResidue, adj: dict[int, list[int]], atoms: tuple[ParsedAtom, ...]
) -> bool:
    if atom.is_hydrogen or atom.element not in {"N", "O", "S"}:
        return False
    if res.entity_kind == "water":
        return atom.element == "O"
    if res.entity_kind == "polymer_protein":
        aa = resolve_amino_acid(res.res_name)
        if aa is not None:
            return atom.name in aa.hbond_donors
    # Ligand / nucleic fallback: explicit H bonded, or N/O with < 3 heavy neighbors (N) / < 2 (O)
    nbs = adj.get(atom.index, ())
    if any(atoms[nb].is_hydrogen for nb in nbs):
        return True
    heavy_deg = sum(1 for nb in nbs if not atoms[nb].is_hydrogen)
    if atom.element == "N":
        return heavy_deg <= 2
    if atom.element == "O":
        return heavy_deg <= 1
    return False


def _is_hbond_acceptor(atom: ParsedAtom, res: ParsedResidue) -> bool:
    if atom.is_hydrogen or atom.element not in {"N", "O", "S", "F"}:
        return False
    if res.entity_kind == "water":
        return atom.element == "O"
    if res.entity_kind == "polymer_protein":
        aa = resolve_amino_acid(res.res_name)
        if aa is not None:
            return atom.name in aa.hbond_acceptors
    return atom.element in {"N", "O", "F"}


def _is_nonpolar_carbon(
    atom: ParsedAtom, adj: dict[int, list[int]], atoms: tuple[ParsedAtom, ...]
) -> bool:
    if atom.element != "C" or atom.is_backbone:
        return False
    for nb in adj.get(atom.index, ()):
        if atoms[nb].element in POLAR_ELEMENTS and atoms[nb].element != "S":
            return False
    return True


def detect_contacts_and_pockets(
    structure: ParsedStructure,
    *,
    ph: float = 7.4,
    pocket_radius_angstrom: float = 5.0,
    hydrophobic_scope: HydrophobicScope = "ligand_and_interface",
    include_backbone_hbonds: bool = True,
) -> tuple[
    tuple[NonCovalentContact, ...],
    tuple[LigandPocketSummary, ...],
    tuple[ChainInterfaceSummary, ...],
]:
    """Detect all non-covalent interactions, ligand pockets, and chain interfaces."""
    atoms = structure.atoms
    residues = structure.residues
    adj = _build_adjacency(structure)

    # Precompute 1-2 and 1-3 bonded exclusion sets
    bonded_12 = {frozenset((a, b)) for a, b in structure.bonds}
    bonded_13: set[frozenset[int]] = set()
    for _center, nbs in adj.items():
        if len(nbs) > 1:
            for i in range(len(nbs)):
                for j in range(i + 1, len(nbs)):
                    bonded_13.add(frozenset((nbs[i], nbs[j])))

    # Map polymer residue -> (chain_index, ordinal) for sequence-neighbor checks
    res_chain_pos: dict[int, tuple[int, int]] = {}
    for chain in structure.chains:
        for pos, r_idx in enumerate(chain.polymer_residue_indices):
            res_chain_pos[r_idx] = (chain.index, pos)

    # Index all heavy atoms into spatial grid (cell = 4.0 A)
    heavy_grid: SpatialGrid[int] = SpatialGrid(cell_size=4.0)
    for atom in atoms:
        if not atom.is_hydrogen:
            heavy_grid.insert(_pos(atom), atom.index)

    contacts: list[NonCovalentContact] = []
    next_id = 1

    def _emit(
        *,
        kind: ContactKind,
        subkind: ContactSubkind,
        res_a: int,
        res_b: int,
        atom_a: int | None,
        atom_b: int | None,
        point_a: Vec3,
        point_b: Vec3,
        distance: float,
        angle: float | None,
        used_h: bool,
    ) -> str:
        nonlocal next_id
        cid = f"c{next_id}"
        next_id += 1
        contacts.append(
            NonCovalentContact(
                id=cid,
                kind=kind,
                subkind=subkind,
                residue_a_index=res_a,
                residue_b_index=res_b,
                atom_a_index=atom_a,
                atom_b_index=atom_b,
                point_a=_round3(point_a),
                point_b=_round3(point_b),
                distance_angstrom=round(distance, 3),
                angle_deg=round(angle, 2) if angle is not None else None,
                used_explicit_hydrogens=used_h,
            )
        )
        return cid

    # 1. Chain-chain interfaces (heavy atom pairs <= 4.5 A across distinct polymer chains)
    interface_pairs: dict[tuple[int, int], tuple[set[int], set[int], int]] = {}
    interface_residues: set[int] = set()
    if len(structure.chains) > 1:
        for atom in atoms:
            if atom.is_hydrogen:
                continue
            ra = residues[atom.residue_index]
            if ra.entity_kind not in ("polymer_protein", "polymer_nucleic"):
                continue
            for _, _, other_idx in heavy_grid.query(_pos(atom), 4.5):
                if other_idx <= atom.index:
                    continue
                other = atoms[other_idx]
                if other.chain_index == atom.chain_index:
                    continue
                rb = residues[other.residue_index]
                if rb.entity_kind not in ("polymer_protein", "polymer_nucleic"):
                    continue
                if atom.chain_index < other.chain_index:
                    key = (atom.chain_index, other.chain_index)
                    r_first, r_second = atom.residue_index, other.residue_index
                else:
                    key = (other.chain_index, atom.chain_index)
                    r_first, r_second = other.residue_index, atom.residue_index
                entry = interface_pairs.get(key)
                if entry is None:
                    interface_pairs[key] = ({r_first}, {r_second}, 1)
                else:
                    entry[0].add(r_first)
                    entry[1].add(r_second)
                    interface_pairs[key] = (entry[0], entry[1], entry[2] + 1)
                interface_residues.add(r_first)
                interface_residues.add(r_second)

    chain_interfaces: list[ChainInterfaceSummary] = []
    for (ca, cb), (ra_set, rb_set, count) in sorted(interface_pairs.items()):
        chain_interfaces.append(
            ChainInterfaceSummary(
                chain_a_index=ca,
                chain_b_index=cb,
                chain_a_residue_indices=tuple(sorted(ra_set)),
                chain_b_residue_indices=tuple(sorted(rb_set)),
                atom_pair_count=count,
            )
        )

    # 2. Disulfide bridges (CYS SG ... CYS SG <= 2.35 A)
    cys_sg = [
        res.atom_map["SG"]
        for res in residues
        if res.entity_kind == "polymer_protein"
        and res.res_name in ("CYS", "CYX")
        and "SG" in res.atom_map
    ]
    for i in range(len(cys_sg)):
        ia = cys_sg[i]
        aa = atoms[ia]
        for j in range(i + 1, len(cys_sg)):
            ib = cys_sg[j]
            ab = atoms[ib]
            d = vec_dist(_pos(aa), _pos(ab))
            if 1.5 <= d <= 2.35:
                _emit(
                    kind="disulfide",
                    subkind="protein_protein",
                    res_a=aa.residue_index,
                    res_b=ab.residue_index,
                    atom_a=ia,
                    atom_b=ib,
                    point_a=_pos(aa),
                    point_b=_pos(ab),
                    distance=d,
                    angle=None,
                    used_h=False,
                )

    # 3. Metal coordination
    for atom in atoms:
        if atom.element not in METAL_ELEMENTS:
            continue
        cutoff = METAL_COORDINATION_CUTOFFS[atom.element]
        for d, p_other, other_idx in heavy_grid.query(_pos(atom), cutoff):
            if other_idx == atom.index or d < 1.2:
                continue
            other = atoms[other_idx]
            if other.residue_index == atom.residue_index:
                continue
            if other.element not in {"N", "O", "S", "CL"}:
                continue
            other_res = residues[other.residue_index]
            sub: ContactSubkind = (
                "water_mediated"
                if other_res.entity_kind == "water"
                else ("ligand_metal" if other_res.entity_kind == "ligand" else "protein_metal")
            )
            _emit(
                kind="metal_coordination",
                subkind=sub,
                res_a=atom.residue_index,
                res_b=other.residue_index,
                atom_a=atom.index,
                atom_b=other_idx,
                point_a=_pos(atom),
                point_b=p_other,
                distance=d,
                angle=None,
                used_h=False,
            )

    # 4. Salt bridges (<= 4.0 A between oppositely charged sites)
    charged_sites = _collect_charged_sites(structure, adj, ph)
    pos_sites = [s for s in charged_sites if s.sign == "positive"]
    neg_sites = [s for s in charged_sites if s.sign == "negative"]
    neg_grid: SpatialGrid[int] = SpatialGrid(cell_size=4.5)
    for idx_n, ns in enumerate(neg_sites):
        neg_grid.insert(ns.centroid, idx_n)

    seen_salt_res: set[tuple[int, int]] = set()
    for ps in pos_sites:
        for _, _, idx_n in neg_grid.query(ps.centroid, 6.0):
            ns = neg_sites[idx_n]
            if ps.residue_index == ns.residue_index:
                continue
            res_pair = (
                (ps.residue_index, ns.residue_index)
                if ps.residue_index < ns.residue_index
                else (ns.residue_index, ps.residue_index)
            )
            if res_pair in seen_salt_res:
                continue
            # Closest pair of atoms between the two charged groups
            best_d = float("inf")
            best_pair: tuple[int, int] | None = None
            for ia in ps.atom_indices:
                for ib in ns.atom_indices:
                    d = vec_dist(_pos(atoms[ia]), _pos(atoms[ib]))
                    if d < best_d:
                        best_d = d
                        best_pair = (ia, ib)
            if best_pair is not None and 1.8 <= best_d <= 4.0:
                seen_salt_res.add(res_pair)
                ia, ib = best_pair
                sub = "ligand_protein" if (ps.is_ligand or ns.is_ligand) else "protein_protein"
                _emit(
                    kind="salt_bridge",
                    subkind=sub,
                    res_a=ps.residue_index,
                    res_b=ns.residue_index,
                    atom_a=ia,
                    atom_b=ib,
                    point_a=_pos(atoms[ia]),
                    point_b=_pos(atoms[ib]),
                    distance=best_d,
                    angle=None,
                    used_h=False,
                )

    # 5. Pi-pi stacking (<= 5.5 A) and cation-pi (<= 6.0 A)
    rings = _collect_aromatic_rings(structure, adj)
    ring_grid: SpatialGrid[int] = SpatialGrid(cell_size=6.0)
    for r_i, ring in enumerate(rings):
        ring_grid.insert(ring.centroid, r_i)

    for i, ring_a in enumerate(rings):
        for d, _, j in ring_grid.query(ring_a.centroid, 5.5):
            if j <= i:
                continue
            ring_b = rings[j]
            if ring_a.residue_index == ring_b.residue_index or d < 2.5:
                continue
            cos_theta = abs(vec_dot(ring_a.normal, ring_b.normal))
            theta = math.degrees(math.acos(max(-1.0, min(1.0, cos_theta))))
            diff = vec_sub(ring_b.centroid, ring_a.centroid)
            proj_a = abs(vec_dot(diff, ring_a.normal))
            proj_b = abs(vec_dot(diff, ring_b.normal))
            offset_a = math.sqrt(max(0.0, d * d - proj_a * proj_a))
            offset_b = math.sqrt(max(0.0, d * d - proj_b * proj_b))
            min_offset = min(offset_a, offset_b)

            stack_sub: ContactSubkind | None = None
            if theta <= 30.0 and min_offset <= 2.2:
                stack_sub = "parallel_displaced"
            elif 60.0 <= theta <= 90.0 and min_offset <= 2.5:
                stack_sub = "t_shaped"

            if stack_sub is not None:
                _emit(
                    kind="pi_stacking",
                    subkind=stack_sub,
                    res_a=ring_a.residue_index,
                    res_b=ring_b.residue_index,
                    atom_a=ring_a.atom_indices[0],
                    atom_b=ring_b.atom_indices[0],
                    point_a=ring_a.centroid,
                    point_b=ring_b.centroid,
                    distance=d,
                    angle=theta,
                    used_h=False,
                )

    for ps in pos_sites:
        for d, _, r_i in ring_grid.query(ps.centroid, 6.0):
            ring = rings[r_i]
            if ps.residue_index == ring.residue_index or d < 2.5:
                continue
            v = vec_sub(ps.centroid, ring.centroid)
            vn = vec_normalize(v)
            if vn is None:
                continue
            cos_elev = abs(vec_dot(vn, ring.normal))
            elev_angle = math.degrees(math.acos(max(-1.0, min(1.0, cos_elev))))
            if elev_angle <= 45.0:
                sub = "ligand_protein" if (ps.is_ligand or ring.is_ligand) else "protein_protein"
                _emit(
                    kind="cation_pi",
                    subkind=sub,
                    res_a=ps.residue_index,
                    res_b=ring.residue_index,
                    atom_a=ps.atom_indices[0],
                    atom_b=ring.atom_indices[0],
                    point_a=ps.centroid,
                    point_b=ring.centroid,
                    distance=d,
                    angle=elev_angle,
                    used_h=False,
                )

    # 6. Hydrogen bonds (D...A <= 3.5 A)
    donor_flags = [_is_hbond_donor(a, residues[a.residue_index], adj, atoms) for a in atoms]
    acceptor_flags = [_is_hbond_acceptor(a, residues[a.residue_index]) for a in atoms]
    seen_hb_pairs: set[tuple[int, int]] = set()

    for atom in atoms:
        if not donor_flags[atom.index]:
            continue
        donor_h_indices = [nb for nb in adj.get(atom.index, ()) if atoms[nb].is_hydrogen]
        res_d = residues[atom.residue_index]
        for d, p_acc, acc_idx in heavy_grid.query(_pos(atom), 3.5):
            if acc_idx == atom.index or d < 2.2:
                continue
            if not acceptor_flags[acc_idx]:
                continue
            acc = atoms[acc_idx]
            if acc.residue_index == atom.residue_index:
                continue
            pair_key = (atom.index, acc_idx) if atom.index < acc_idx else (acc_idx, atom.index)
            if pair_key in seen_hb_pairs:
                continue
            fpair = frozenset(pair_key)
            if fpair in bonded_12 or fpair in bonded_13:
                continue

            res_a = residues[acc.residue_index]
            # Skip sequence-adjacent backbone-backbone noise
            if atom.is_backbone and acc.is_backbone:
                if not include_backbone_hbonds:
                    continue
                cp_d = res_chain_pos.get(atom.residue_index)
                cp_a = res_chain_pos.get(acc.residue_index)
                if (
                    cp_d is not None
                    and cp_a is not None
                    and cp_d[0] == cp_a[0]
                    and abs(cp_d[1] - cp_a[1]) <= 1
                ):
                    continue

            used_h = False
            best_angle: float | None = None
            if donor_h_indices:
                used_h = True
                valid_h = False
                for h_idx in donor_h_indices:
                    hp = _pos(atoms[h_idx])
                    if vec_dist(hp, p_acc) > 2.7:
                        continue
                    ang = vec_angle_deg(vec_sub(_pos(atom), hp), vec_sub(p_acc, hp))
                    if ang is not None and ang >= 120.0:
                        valid_h = True
                        if best_angle is None or ang > best_angle:
                            best_angle = ang
                if not valid_h:
                    continue

            seen_hb_pairs.add(pair_key)
            if res_d.entity_kind == "water" or res_a.entity_kind == "water":
                sub_hb: ContactSubkind = "water_mediated"
            elif res_d.entity_kind == "ligand" or res_a.entity_kind == "ligand":
                sub_hb = "ligand_protein"
            elif atom.is_backbone and acc.is_backbone:
                sub_hb = "backbone_backbone"
            elif atom.is_backbone or acc.is_backbone:
                sub_hb = "sidechain_backbone"
            else:
                sub_hb = "sidechain_sidechain"

            _emit(
                kind="hydrogen_bond",
                subkind=sub_hb,
                res_a=atom.residue_index,
                res_b=acc.residue_index,
                atom_a=atom.index,
                atom_b=acc_idx,
                point_a=_pos(atom),
                point_b=p_acc,
                distance=d,
                angle=best_angle,
                used_h=used_h,
            )

    # 7. Halogen bonds (C-X ... O/N/S <= vdw_X + vdw_A, angle C-X...A >= 120 deg)
    for atom in atoms:
        if atom.element not in HALOGEN_ELEMENTS:
            continue
        c_neighbors = [nb for nb in adj.get(atom.index, ()) if atoms[nb].element == "C"]
        if not c_neighbors:
            continue
        c_pos = _pos(atoms[c_neighbors[0]])
        x_vdw = VDW_RADII.get(atom.element, 1.80)
        for d, p_acc, acc_idx in heavy_grid.query(_pos(atom), x_vdw + 1.85):
            if acc_idx == atom.index or d < 2.2:
                continue
            acc = atoms[acc_idx]
            if acc.residue_index == atom.residue_index or acc.element not in {"O", "N", "S"}:
                continue
            max_d = x_vdw + VDW_RADII.get(acc.element, 1.55)
            if d > max_d:
                continue
            ang = vec_angle_deg(vec_sub(c_pos, _pos(atom)), vec_sub(p_acc, _pos(atom)))
            if ang is None or ang < 120.0:
                continue
            res_x = residues[atom.residue_index]
            res_a = residues[acc.residue_index]
            sub_xb: ContactSubkind = (
                "ligand_protein"
                if (res_x.entity_kind == "ligand" or res_a.entity_kind == "ligand")
                else "protein_protein"
            )
            _emit(
                kind="halogen_bond",
                subkind=sub_xb,
                res_a=atom.residue_index,
                res_b=acc.residue_index,
                atom_a=atom.index,
                atom_b=acc_idx,
                point_a=_pos(atom),
                point_b=p_acc,
                distance=d,
                angle=ang,
                used_h=False,
            )

    # 8. Hydrophobic contacts (deduplicated to closest nonpolar C...C per residue pair)
    nonpolar_indices = [a.index for a in atoms if _is_nonpolar_carbon(a, adj, atoms)]
    nonpolar_set = set(nonpolar_indices)
    best_hydrophobic: dict[tuple[int, int], tuple[float, int, int, ContactSubkind]] = {}

    for ia in nonpolar_indices:
        aa = atoms[ia]
        ra = residues[aa.residue_index]
        for d, _, ib in heavy_grid.query(_pos(aa), 4.0):
            if ib <= ia or ib not in nonpolar_set or d < 2.5:
                continue
            ab = atoms[ib]
            if ab.residue_index == aa.residue_index:
                continue
            rb = residues[ab.residue_index]
            is_lig = ra.entity_kind == "ligand" or rb.entity_kind == "ligand"
            if hydrophobic_scope == "ligand_only" and not is_lig:
                continue
            if (
                hydrophobic_scope == "ligand_and_interface"
                and not is_lig
                and not (
                    aa.residue_index in interface_residues
                    and ab.residue_index in interface_residues
                )
                and len(residues) > 250
            ):
                continue
            cp_a = res_chain_pos.get(aa.residue_index)
            cp_b = res_chain_pos.get(ab.residue_index)
            if (
                cp_a is not None
                and cp_b is not None
                and cp_a[0] == cp_b[0]
                and abs(cp_a[1] - cp_b[1]) <= 2
            ):
                continue

            r_pair = (
                (aa.residue_index, ab.residue_index)
                if aa.residue_index < ab.residue_index
                else (ab.residue_index, aa.residue_index)
            )
            sub_hp: ContactSubkind = "ligand_protein" if is_lig else "sidechain_sidechain"
            existing = best_hydrophobic.get(r_pair)
            if existing is None or d < existing[0]:
                best_hydrophobic[r_pair] = (d, ia, ib, sub_hp)

    for (ra_i, rb_i), (d, ia, ib, sub_hp) in sorted(best_hydrophobic.items()):
        _emit(
            kind="hydrophobic",
            subkind=sub_hp,
            res_a=ra_i,
            res_b=rb_i,
            atom_a=ia,
            atom_b=ib,
            point_a=_pos(atoms[ia]),
            point_b=_pos(atoms[ib]),
            distance=d,
            angle=None,
            used_h=False,
        )

    # 9. Ligand pocket neighborhoods & default focus cameras
    ligand_pockets: list[LigandPocketSummary] = []
    for lig in structure.ligands:
        lining_res_set: set[int] = set()
        lining_atom_set: set[int] = set()
        for a_idx in lig.atom_indices:
            if atoms[a_idx].is_hydrogen:
                continue
            for _, _, nb_idx in heavy_grid.query(_pos(atoms[a_idx]), pocket_radius_angstrom):
                nb = atoms[nb_idx]
                if nb.residue_index == lig.residue_index:
                    continue
                if residues[nb.residue_index].entity_kind == "water":
                    continue
                lining_res_set.add(nb.residue_index)
                lining_atom_set.add(nb_idx)

        lig_contact_ids = tuple(
            c.id
            for c in contacts
            if c.residue_a_index == lig.residue_index or c.residue_b_index == lig.residue_index
        )
        pocket_coords = [_pos(atoms[i]) for i in lig.atom_indices] + [
            _pos(atoms[i]) for i in lining_atom_set
        ]
        _, _, focus_cam = compute_camera_pose(pocket_coords, padding_factor=1.25, min_radius=4.5)
        ligand_pockets.append(
            LigandPocketSummary(
                ligand_index=lig.index,
                residue_index=lig.residue_index,
                pocket_radius_angstrom=pocket_radius_angstrom,
                lining_residue_indices=tuple(sorted(lining_res_set)),
                lining_atom_indices=tuple(sorted(lining_atom_set)),
                contact_ids=lig_contact_ids,
                focus_camera=focus_cam,
            )
        )

    return tuple(contacts), tuple(ligand_pockets), tuple(chain_interfaces)
