"""Deterministic PDB and mmCIF parser producing canonical indexed protein models.

Uses ``gemmi`` when available (enabling biological assembly expansion and fast
C++ parsing) and falls back to a strict pure-Python PDB/mmCIF parser so core
analysis remains deterministic and testable without native binaries.
"""

from __future__ import annotations

import base64
import contextlib
import gzip
import hashlib
import math
import re
import struct
from dataclasses import dataclass
from io import BytesIO
from typing import Literal

from moleculens.compute.protein.constants import (
    AMINO_ACID_BONDS,
    BACKBONE_ATOM_NAMES,
    COVALENT_RADII,
    METAL_ELEMENTS,
    NUCLEIC_RESNAMES,
    RESIDUE_ALIASES,
    WATER_RESNAMES,
    ChemClass,
    IonizableKind,
    charge_at_ph,
    resolve_amino_acid,
)

MAX_STRUCTURE_BYTES = 25 * 1024 * 1024
MAX_ATOMS = 100_000
MAX_COORD_ABS = 1_000_000.0
PEPTIDE_BOND_MAX_DIST = 2.0

StructureFormat = Literal["pdb", "mmcif"]
EntityKind = Literal["polymer_protein", "polymer_nucleic", "ligand", "ion", "water"]
BfactorKind = Literal["bfactor", "plddt"]


class ProteinAnalysisError(Exception):
    """Typed domain failure for protein parsing and structural analysis."""

    def __init__(self, message: str, code: str = "protein_analysis_failed") -> None:
        super().__init__(message)
        self.code = code


@dataclass(frozen=True)
class RawAtomRecord:
    """Intermediate atom record normalized across PDB, mmCIF, and gemmi."""

    serial: int
    name: str
    element: str
    res_name: str
    chain_id: str
    res_seq: int
    ins_code: str
    x: float
    y: float
    z: float
    occupancy: float
    bfactor: float
    formal_charge: int
    is_hetatm: bool
    altloc: str


@dataclass(frozen=True)
class ParsedAtom:
    """Canonical 0-indexed atom record."""

    index: int
    serial: int
    name: str
    element: str
    x: float
    y: float
    z: float
    bfactor: float
    occupancy: float
    formal_charge: int
    is_hetatm: bool
    residue_index: int
    chain_index: int
    is_backbone: bool
    is_hydrogen: bool


@dataclass(frozen=True)
class ParsedResidue:
    """Canonical 0-indexed residue or hetero group."""

    index: int
    chain_index: int
    chain_id: str
    res_seq: int
    ins_code: str
    res_name: str
    one_letter: str
    entity_kind: EntityKind
    chem_class: ChemClass
    functional_group: str
    hydropathy: float | None
    pka_sidechain: float | None
    ionizable_kind: IonizableKind
    charge_at_ph: float
    mean_bfactor: float
    atom_indices: tuple[int, ...]
    atom_map: dict[str, int]


@dataclass(frozen=True)
class ParsedChain:
    """Canonical 0-indexed chain summary."""

    index: int
    chain_id: str
    entity_kind: EntityKind
    polymer_residue_indices: tuple[int, ...]
    ligand_residue_indices: tuple[int, ...]
    sequence: str
    atom_count: int


@dataclass(frozen=True)
class ParsedLigand:
    """Canonical 0-indexed non-polymer ligand or ion."""

    index: int
    residue_index: int
    chain_index: int
    chain_id: str
    res_seq: int
    ins_code: str
    res_name: str
    is_ion: bool
    atom_indices: tuple[int, ...]
    heavy_atom_count: int
    centroid: tuple[float, float, float]


@dataclass(frozen=True)
class StructureHeader:
    """Normalized structural metadata parsed from file headers."""

    entry_id: str | None
    title: str | None
    experimental_method: str | None
    resolution_angstrom: float | None
    is_alphafold: bool
    assembly_ids: tuple[str, ...]
    applied_assembly_id: str | None


@dataclass(frozen=True)
class ParsedStructure:
    """Normalized macromolecular representation shared across all analyzers."""

    source_format: StructureFormat
    parser_backend: Literal["gemmi", "stdlib"]
    structure_sha256: str
    header: StructureHeader
    bfactor_kind: BfactorKind
    hydrogens_present: bool
    atoms: tuple[ParsedAtom, ...]
    residues: tuple[ParsedResidue, ...]
    chains: tuple[ParsedChain, ...]
    ligands: tuple[ParsedLigand, ...]
    bonds: tuple[tuple[int, int], ...]
    water_count: int


def pack_float32_b64(values: list[float] | tuple[float, ...]) -> str:
    """Encode floats as deterministic gzipped little-endian Float32 base64."""
    raw = struct.pack(f"<{len(values)}f", *values) if values else b""
    buf = BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        gz.write(raw)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def pack_uint32_b64(values: list[int] | tuple[int, ...]) -> str:
    """Encode unsigned ints as deterministic gzipped little-endian UInt32 base64."""
    raw = struct.pack(f"<{len(values)}I", *values) if values else b""
    buf = BytesIO()
    with gzip.GzipFile(fileobj=buf, mode="wb", mtime=0) as gz:
        gz.write(raw)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def unpack_float32_b64(encoded: str) -> tuple[float, ...]:
    """Decode base64 gzipped little-endian Float32 buffer."""
    raw = gzip.decompress(base64.b64decode(encoded, validate=True))
    if len(raw) % 4 != 0:
        raise ValueError("Invalid Float32 buffer length")
    count = len(raw) // 4
    return struct.unpack(f"<{count}f", raw) if count else ()


def unpack_uint32_b64(encoded: str) -> tuple[int, ...]:
    """Decode base64 gzipped little-endian UInt32 buffer."""
    raw = gzip.decompress(base64.b64decode(encoded, validate=True))
    if len(raw) % 4 != 0:
        raise ValueError("Invalid UInt32 buffer length")
    count = len(raw) // 4
    return struct.unpack(f"<{count}I", raw) if count else ()


def detect_structure_format(content: str, format_hint: str | None = None) -> StructureFormat:
    """Detect whether structure text is PDB or mmCIF."""
    if format_hint is not None:
        normalized = format_hint.strip().lower()
        if normalized in ("cif", "mmcif"):
            return "mmcif"
        if normalized == "pdb":
            return "pdb"
        raise ProteinAnalysisError(f"Unsupported structure format: {format_hint}", "invalid_format")

    for line in content.splitlines()[:200]:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(("data_", "_atom_site.", "loop_")):
            return "mmcif"
        if stripped.startswith(
            ("HEADER", "TITLE ", "ATOM  ", "HETATM", "MODEL ", "REMARK", "COMPND", "SEQRES")
        ):
            return "pdb"

    if "_atom_site." in content:
        return "mmcif"
    if "\nATOM  " in content or content.startswith("ATOM  ") or "\nHETATM" in content:
        return "pdb"
    raise ProteinAnalysisError(
        "Could not recognize structure as PDB or mmCIF",
        "invalid_format",
    )


def _normalize_element(raw_element: str, atom_name: str, is_hetatm: bool) -> str:
    """Normalize an element symbol to uppercase 1-2 letter form."""
    cleaned = re.sub(r"[^A-Za-z]", "", raw_element.strip()).upper()
    if cleaned:
        if cleaned == "D":
            return "H"
        return cleaned[:2]

    name = atom_name.strip().upper()
    if not name:
        return "C"
    # Strip leading digits (e.g., 1HB -> HB)
    alpha = re.sub(r"^[0-9]+", "", name)
    if not alpha:
        return "C"
    if not is_hetatm:
        if alpha.startswith("H"):
            return "H"
        if alpha.startswith("SE"):
            return "SE"
        return alpha[0]
    if len(alpha) >= 2 and alpha[:2] in (
        "CL",
        "BR",
        "ZN",
        "MG",
        "FE",
        "CA",
        "MN",
        "CU",
        "CO",
        "NI",
        "NA",
        "SE",
        "SI",
        "MO",
        "CD",
        "HG",
    ):
        return alpha[:2]
    return alpha[0]


def _parse_formal_charge(raw: str) -> int:
    text = raw.strip()
    if not text or text in (".", "?"):
        return 0
    # PDB style: "2+" or "1-" or "+2" or "-1"
    m = re.match(r"^([+-]?)(\d+)([+-]?)$", text)
    if not m:
        return 0
    sign_pre, mag_s, sign_post = m.groups()
    sign = sign_pre or sign_post
    mag = int(mag_s)
    return -mag if sign == "-" else mag


def _validate_coord(x: float, y: float, z: float) -> None:
    if not (
        math.isfinite(x)
        and math.isfinite(y)
        and math.isfinite(z)
        and abs(x) <= MAX_COORD_ABS
        and abs(y) <= MAX_COORD_ABS
        and abs(z) <= MAX_COORD_ABS
    ):
        raise ProteinAnalysisError(
            "Atom coordinates must be finite and within supported bounds",
            "invalid_coordinates",
        )


def _deduplicate_altlocs(records: list[RawAtomRecord]) -> list[RawAtomRecord]:
    """Keep one conformer per atom key, preferring blank/'A' or highest occupancy."""
    best: dict[tuple[str, int, str, str, str], RawAtomRecord] = {}
    order: list[tuple[str, int, str, str, str]] = []
    for rec in records:
        key = (rec.chain_id, rec.res_seq, rec.ins_code, rec.res_name, rec.name)
        existing = best.get(key)
        if existing is None:
            best[key] = rec
            order.append(key)
            continue
        # Prefer blank altloc, then higher occupancy, then 'A'
        existing_rank = (
            1 if existing.altloc == "" else 0,
            existing.occupancy,
            1 if existing.altloc == "A" else 0,
        )
        new_rank = (
            1 if rec.altloc == "" else 0,
            rec.occupancy,
            1 if rec.altloc == "A" else 0,
        )
        if new_rank > existing_rank:
            best[key] = rec
    return [best[k] for k in order]


def _parse_pdb_stdlib(
    content: str,
    model_index: int = 0,
) -> tuple[list[RawAtomRecord], StructureHeader]:
    """Strict pure-Python parser for standard PDB records."""
    entry_id: str | None = None
    title_parts: list[str] = []
    exp_method: str | None = None
    resolution: float | None = None
    is_alphafold = False
    records: list[RawAtomRecord] = []

    current_model = 0
    seen_model_tag = False
    in_selected_model = True

    for raw_line in content.splitlines():
        rec_type = raw_line[:6].strip()
        if rec_type == "HEADER":
            if len(raw_line) >= 66:
                code = raw_line[62:66].strip()
                if code:
                    entry_id = code
            if "ALPHAFOLD" in raw_line.upper():
                is_alphafold = True
        elif rec_type == "TITLE":
            part = raw_line[10:].strip()
            if part:
                title_parts.append(part)
                if "ALPHAFOLD" in part.upper():
                    is_alphafold = True
        elif rec_type == "COMPND" or rec_type == "REMARK":
            upper = raw_line.upper()
            if "ALPHAFOLD" in upper or "PLDDT" in upper:
                is_alphafold = True
            if rec_type == "REMARK" and raw_line[7:10].strip() == "2" and "RESOLUTION." in upper:
                m = re.search(r"RESOLUTION\.\s+([0-9]+(?:\.[0-9]+)?)\s+ANGSTROM", upper)
                if m:
                    resolution = float(m.group(1))
        elif rec_type == "EXPDTA":
            val = raw_line[10:].strip()
            if val:
                exp_method = val
        elif rec_type == "MODEL":
            if seen_model_tag:
                current_model += 1
            seen_model_tag = True
            in_selected_model = current_model == model_index
        elif rec_type == "ENDMDL":
            if in_selected_model and records:
                break
            in_selected_model = False
        elif rec_type in ("ATOM", "HETATM") and in_selected_model:
            if len(raw_line) < 54:
                raise ProteinAnalysisError(
                    f"Malformed PDB {rec_type} record (too short)",
                    "invalid_format",
                )
            try:
                serial = int(raw_line[6:11].strip() or len(records) + 1)
                name = raw_line[12:16].strip()
                altloc = raw_line[16:17].strip()
                res_name = raw_line[17:20].strip().upper()
                chain_id = raw_line[21:22].strip() or "A"
                res_seq = int(raw_line[22:26].strip())
                ins_code = raw_line[26:27].strip()
                x = float(raw_line[30:38].strip())
                y = float(raw_line[38:46].strip())
                z = float(raw_line[46:54].strip())
                occ_s = raw_line[54:60].strip() if len(raw_line) >= 60 else ""
                bfac_s = raw_line[60:66].strip() if len(raw_line) >= 66 else ""
                elem_s = raw_line[76:78].strip() if len(raw_line) >= 78 else ""
                chg_s = raw_line[78:80].strip() if len(raw_line) >= 80 else ""
                occupancy = float(occ_s) if occ_s else 1.0
                bfactor = float(bfac_s) if bfac_s else 0.0
            except ValueError as exc:
                raise ProteinAnalysisError(
                    f"Invalid numeric field in PDB record: {raw_line[:54]!r}",
                    "invalid_format",
                ) from exc

            _validate_coord(x, y, z)
            if not math.isfinite(bfactor) or not math.isfinite(occupancy):
                raise ProteinAnalysisError("Non-finite occupancy or B-factor", "invalid_format")

            is_hetatm = rec_type == "HETATM"
            element = _normalize_element(elem_s, name, is_hetatm)
            records.append(
                RawAtomRecord(
                    serial=serial,
                    name=name,
                    element=element,
                    res_name=res_name,
                    chain_id=chain_id,
                    res_seq=res_seq,
                    ins_code=ins_code,
                    x=x,
                    y=y,
                    z=z,
                    occupancy=occupancy,
                    bfactor=bfactor,
                    formal_charge=_parse_formal_charge(chg_s),
                    is_hetatm=is_hetatm,
                    altloc=altloc,
                )
            )
            if len(records) > MAX_ATOMS * 2:
                raise ProteinAnalysisError(
                    f"Structure exceeds {MAX_ATOMS} atom limit",
                    "too_many_atoms",
                )

    header = StructureHeader(
        entry_id=entry_id,
        title=" ".join(title_parts) if title_parts else None,
        experimental_method=exp_method,
        resolution_angstrom=resolution,
        is_alphafold=is_alphafold,
        assembly_ids=(),
        applied_assembly_id=None,
    )
    return _deduplicate_altlocs(records), header


def _tokenize_mmcif_line(line: str) -> list[str]:
    """Tokenize a single mmCIF data line honoring quotes and # comments."""
    tokens: list[str] = []
    n = len(line)
    i = 0
    while i < n:
        ch = line[i]
        if ch in " \t":
            i += 1
            continue
        if ch == "#":
            break
        if ch in ("'", '"'):
            quote = ch
            i += 1
            start = i
            while i < n:
                if line[i] == quote and (i + 1 == n or line[i + 1] in " \t"):
                    break
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] not in " \t":
                i += 1
            tokens.append(line[start:i])
    return tokens


def _parse_mmcif_stdlib(
    content: str,
    model_index: int = 0,
) -> tuple[list[RawAtomRecord], StructureHeader]:
    """Strict pure-Python parser for standard mmCIF files."""
    entry_id: str | None = None
    title: str | None = None
    exp_method: str | None = None
    resolution: float | None = None
    is_alphafold = "ALPHAFOLD" in content[:8192].upper() or "_ma_qa_metric" in content

    lines = content.splitlines()
    n_lines = len(lines)
    i = 0
    records: list[RawAtomRecord] = []
    target_model_num: str | None = None
    seen_models: list[str] = []

    while i < n_lines:
        raw_line = lines[i]
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            i += 1
            continue

        # Single-value key-value metadata
        if stripped.startswith("_entry.id"):
            toks = _tokenize_mmcif_line(stripped)
            if len(toks) >= 2 and toks[1] not in (".", "?"):
                entry_id = toks[1]
            i += 1
            continue
        if stripped.startswith("_struct.title"):
            toks = _tokenize_mmcif_line(stripped)
            if len(toks) >= 2 and toks[1] not in (".", "?"):
                title = toks[1]
                i += 1
            elif i + 1 < n_lines and lines[i + 1].startswith(";"):
                i += 1
                buf = [lines[i][1:]]
                i += 1
                while i < n_lines and not lines[i].startswith(";"):
                    buf.append(lines[i])
                    i += 1
                title = " ".join(s.strip() for s in buf if s.strip())
                i += 1
            else:
                i += 1
            if title and "ALPHAFOLD" in title.upper():
                is_alphafold = True
            continue
        if stripped.startswith("_exptl.method"):
            toks = _tokenize_mmcif_line(stripped)
            if len(toks) >= 2 and toks[1] not in (".", "?"):
                exp_method = toks[1]
            i += 1
            continue
        if stripped.startswith(("_refine.ls_d_res_high", "_em_3d_reconstruction.resolution")):
            toks = _tokenize_mmcif_line(stripped)
            if len(toks) >= 2 and toks[1] not in (".", "?"):
                with contextlib.suppress(ValueError):
                    resolution = float(toks[1])
            i += 1
            continue

        if stripped == "loop_":
            i += 1
            columns: list[str] = []
            while i < n_lines:
                col_line = lines[i].strip()
                if col_line.startswith("_"):
                    columns.append(col_line.split()[0])
                    i += 1
                else:
                    break
            if not columns or not columns[0].startswith("_atom_site."):
                # Skip non-atom_site loops cleanly
                while i < n_lines:
                    s = lines[i].strip()
                    if s.startswith(("loop_", "data_", "_")):
                        break
                    if lines[i].startswith(";"):
                        i += 1
                        while i < n_lines and not lines[i].startswith(";"):
                            i += 1
                    i += 1
                continue

            col_idx = {name: idx for idx, name in enumerate(columns)}
            n_cols = len(columns)

            def _col(*names: str, _col_idx: dict[str, int] = col_idx) -> int | None:
                for nm in names:
                    if nm in _col_idx:
                        return _col_idx[nm]
                return None

            idx_group = _col("_atom_site.group_PDB")
            idx_id = _col("_atom_site.id")
            idx_sym = _col("_atom_site.type_symbol")
            idx_atom = _col("_atom_site.label_atom_id", "_atom_site.auth_atom_id")
            idx_alt = _col("_atom_site.label_alt_id")
            idx_comp = _col("_atom_site.label_comp_id", "_atom_site.auth_comp_id")
            idx_asym = _col("_atom_site.auth_asym_id", "_atom_site.label_asym_id")
            idx_seq = _col("_atom_site.auth_seq_id", "_atom_site.label_seq_id")
            idx_ins = _col("_atom_site.pdbx_PDB_ins_code")
            idx_x = _col("_atom_site.Cartn_x")
            idx_y = _col("_atom_site.Cartn_y")
            idx_z = _col("_atom_site.Cartn_z")
            idx_occ = _col("_atom_site.occupancy")
            idx_b = _col("_atom_site.B_iso_or_equiv")
            idx_chg = _col("_atom_site.pdbx_formal_charge")
            idx_model = _col("_atom_site.pdbx_PDB_model_num")

            if (
                idx_x is None
                or idx_y is None
                or idx_z is None
                or idx_atom is None
                or idx_comp is None
            ):
                raise ProteinAnalysisError(
                    "mmCIF _atom_site loop missing required coordinate or atom columns",
                    "invalid_format",
                )

            token_buf: list[str] = []
            while i < n_lines:
                line = lines[i]
                s = line.strip()
                if not s or s.startswith("#"):
                    i += 1
                    continue
                if s.startswith(("loop_", "data_", "_")) and not token_buf:
                    break
                if line.startswith(";"):
                    val_lines = [line[1:]]
                    i += 1
                    while i < n_lines and not lines[i].startswith(";"):
                        val_lines.append(lines[i])
                        i += 1
                    token_buf.append("\n".join(val_lines).strip())
                    i += 1
                else:
                    token_buf.extend(_tokenize_mmcif_line(line))
                    i += 1

                while len(token_buf) >= n_cols:
                    row = token_buf[:n_cols]
                    del token_buf[:n_cols]

                    model_val = row[idx_model] if idx_model is not None else "1"
                    if model_val not in seen_models:
                        seen_models.append(model_val)
                        if len(seen_models) - 1 == model_index:
                            target_model_num = model_val
                    if target_model_num is not None and model_val != target_model_num:
                        continue
                    if len(seen_models) - 1 < model_index:
                        continue

                    try:
                        x = float(row[idx_x])
                        y = float(row[idx_y])
                        z = float(row[idx_z])
                        serial = (
                            int(row[idx_id])
                            if idx_id is not None and row[idx_id] not in (".", "?")
                            else len(records) + 1
                        )
                        seq_raw = row[idx_seq] if idx_seq is not None else "1"
                        res_seq = int(seq_raw) if seq_raw not in (".", "?") else 1
                        occ_raw = row[idx_occ] if idx_occ is not None else "1.0"
                        occupancy = float(occ_raw) if occ_raw not in (".", "?") else 1.0
                        b_raw = row[idx_b] if idx_b is not None else "0.0"
                        bfactor = float(b_raw) if b_raw not in (".", "?") else 0.0
                    except ValueError as exc:
                        raise ProteinAnalysisError(
                            f"Invalid numeric field in mmCIF _atom_site row: {row[:8]!r}",
                            "invalid_format",
                        ) from exc

                    _validate_coord(x, y, z)
                    if not math.isfinite(occupancy) or not math.isfinite(bfactor):
                        raise ProteinAnalysisError(
                            "Non-finite mmCIF occupancy/B-factor", "invalid_format"
                        )

                    group = row[idx_group].upper() if idx_group is not None else "ATOM"
                    is_hetatm = group == "HETATM"
                    name = row[idx_atom].strip()
                    res_name = row[idx_comp].strip().upper()
                    chain_raw = row[idx_asym].strip() if idx_asym is not None else "A"
                    chain_id = "A" if chain_raw in ("", ".", "?") else chain_raw
                    ins_raw = row[idx_ins].strip() if idx_ins is not None else ""
                    ins_code = "" if ins_raw in (".", "?") else ins_raw
                    alt_raw = row[idx_alt].strip() if idx_alt is not None else ""
                    altloc = "" if alt_raw in (".", "?") else alt_raw
                    sym_raw = row[idx_sym] if idx_sym is not None else ""
                    chg_raw = row[idx_chg] if idx_chg is not None else ""

                    element = _normalize_element(
                        "" if sym_raw in (".", "?") else sym_raw, name, is_hetatm
                    )
                    records.append(
                        RawAtomRecord(
                            serial=serial,
                            name=name,
                            element=element,
                            res_name=res_name,
                            chain_id=chain_id,
                            res_seq=res_seq,
                            ins_code=ins_code,
                            x=x,
                            y=y,
                            z=z,
                            occupancy=occupancy,
                            bfactor=bfactor,
                            formal_charge=_parse_formal_charge(chg_raw),
                            is_hetatm=is_hetatm,
                            altloc=altloc,
                        )
                    )
                    if len(records) > MAX_ATOMS * 2:
                        raise ProteinAnalysisError(
                            f"Structure exceeds {MAX_ATOMS} atom limit",
                            "too_many_atoms",
                        )
            continue

        i += 1

    header = StructureHeader(
        entry_id=entry_id,
        title=title,
        experimental_method=exp_method,
        resolution_angstrom=resolution,
        is_alphafold=is_alphafold,
        assembly_ids=(),
        applied_assembly_id=None,
    )
    return _deduplicate_altlocs(records), header


def _parse_with_gemmi(
    content: str,
    source_format: StructureFormat,
    model_index: int = 0,
    assembly_id: str | None = None,
) -> tuple[list[RawAtomRecord], StructureHeader]:
    """Fast C++-backed parser via gemmi with biological assembly support."""
    import gemmi

    try:
        if source_format == "mmcif":
            doc = gemmi.cif.read_string(content)
            structure = gemmi.make_structure_from_block(doc.sole_block())
        else:
            structure = gemmi.read_pdb_string(content)
    except Exception as exc:
        raise ProteinAnalysisError(
            f"Failed to parse {source_format}: {exc}", "invalid_format"
        ) from exc

    if len(structure) == 0:
        raise ProteinAnalysisError("Structure contains no models", "empty_structure")
    if not 0 <= model_index < len(structure):
        raise ProteinAnalysisError(
            f"Requested model index {model_index} out of range (0..{len(structure) - 1})",
            "invalid_model_index",
        )

    assembly_ids = tuple(a.name for a in structure.assemblies)
    applied_assembly: str | None = None
    model = structure[model_index]
    if assembly_id:
        assembly = structure.find_assembly(assembly_id)
        if assembly is None:
            raise ProteinAnalysisError(
                f"Biological assembly {assembly_id!r} not found (available: {list(assembly_ids)})",
                "assembly_not_found",
            )
        model = gemmi.make_assembly(assembly, model, gemmi.HowToNameCopiedChain.AddNumber)
        applied_assembly = assembly_id

    info = structure.info
    entry_id = info.get("_entry.id") or structure.name or None
    title = info.get("_struct.title") or None
    exp_method = info.get("_exptl.method") or None
    resolution = float(structure.resolution) if structure.resolution > 0 else None
    is_alphafold = (
        "ALPHAFOLD" in (title or "").upper()
        or "ALPHAFOLD" in content[:8192].upper()
        or "_ma_qa_metric" in content
    )

    records: list[RawAtomRecord] = []
    for chain in model:
        chain_id = chain.name.strip() or "A"
        for res in chain:
            res_name = res.name.strip().upper()
            res_seq = int(res.seqid.num)
            ins_code = res.seqid.icode.strip() if res.seqid.icode != " " else ""
            is_hetatm = res.het_flag == "H"
            for atom in res:
                pos = atom.pos
                _validate_coord(pos.x, pos.y, pos.z)
                altloc = "" if atom.altloc in ("\x00", " ") else atom.altloc
                element = _normalize_element(atom.element.name, atom.name, is_hetatm)
                records.append(
                    RawAtomRecord(
                        serial=int(atom.serial) if atom.serial > 0 else len(records) + 1,
                        name=atom.name.strip(),
                        element=element,
                        res_name=res_name,
                        chain_id=chain_id,
                        res_seq=res_seq,
                        ins_code=ins_code,
                        x=float(pos.x),
                        y=float(pos.y),
                        z=float(pos.z),
                        occupancy=float(atom.occ),
                        bfactor=float(atom.b_iso),
                        formal_charge=int(atom.charge),
                        is_hetatm=is_hetatm,
                        altloc=altloc,
                    )
                )
                if len(records) > MAX_ATOMS * 2:
                    raise ProteinAnalysisError(
                        f"Structure exceeds {MAX_ATOMS} atom limit",
                        "too_many_atoms",
                    )

    header = StructureHeader(
        entry_id=entry_id,
        title=title,
        experimental_method=exp_method,
        resolution_angstrom=resolution,
        is_alphafold=is_alphafold,
        assembly_ids=assembly_ids,
        applied_assembly_id=applied_assembly,
    )
    return _deduplicate_altlocs(records), header


def _classify_residue(
    res_name: str,
    atom_names: set[str],
    elements: set[str],
    is_hetatm: bool,
) -> EntityKind:
    if res_name in WATER_RESNAMES:
        return "water"
    if resolve_amino_acid(res_name) is not None and (
        not is_hetatm or {"N", "CA", "C"}.issubset(atom_names)
    ):
        return "polymer_protein"
    if res_name in NUCLEIC_RESNAMES and not is_hetatm:
        return "polymer_nucleic"
    if len(elements) == 1 and len(atom_names) == 1:
        only_elem = next(iter(elements))
        if only_elem in METAL_ELEMENTS or only_elem in {"CL", "BR", "I", "F"}:
            return "ion"
    return "ligand"


def _build_bonds(
    atoms: list[ParsedAtom],
    residues: list[ParsedResidue],
    chains: list[ParsedChain],
) -> list[tuple[int, int]]:
    """Build deterministic covalent bond index pairs (i < j)."""
    bond_set: set[tuple[int, int]] = set()

    def _add(i: int, j: int) -> None:
        if i != j:
            bond_set.add((i, j) if i < j else (j, i))

    for res in residues:
        if res.entity_kind == "water" or len(res.atom_indices) < 2:
            continue

        if res.entity_kind == "polymer_protein":
            canonical = RESIDUE_ALIASES.get(res.res_name, res.res_name)
            template = AMINO_ACID_BONDS.get(canonical, ())
            for a_name, b_name in template:
                ia = res.atom_map.get(a_name)
                ib = res.atom_map.get(b_name)
                if ia is not None and ib is not None:
                    _add(ia, ib)
            # C-terminal OXT
            if "C" in res.atom_map and "OXT" in res.atom_map:
                _add(res.atom_map["C"], res.atom_map["OXT"])
            # Explicit hydrogens (or modified sidechain extras like MSE SE) by covalent distance
            template_names = {n for pair in template for n in pair} | {"OXT"}
            extra_indices = [
                idx for idx in res.atom_indices if atoms[idx].name not in template_names
            ]
            if extra_indices:
                for idx_e in extra_indices:
                    ae = atoms[idx_e]
                    re_cov = COVALENT_RADII.get(ae.element, 0.77)
                    best_partner: int | None = None
                    best_d2 = float("inf")
                    for idx_o in res.atom_indices:
                        if idx_o == idx_e:
                            continue
                        ao = atoms[idx_o]
                        if ae.is_hydrogen and ao.is_hydrogen:
                            continue
                        max_d = re_cov + COVALENT_RADII.get(ao.element, 0.77) + 0.42
                        dx = ae.x - ao.x
                        dy = ae.y - ao.y
                        dz = ae.z - ao.z
                        d2 = dx * dx + dy * dy + dz * dz
                        if 0.16 <= d2 <= max_d * max_d:
                            if ae.is_hydrogen:
                                if d2 < best_d2:
                                    best_d2 = d2
                                    best_partner = idx_o
                            else:
                                _add(idx_e, idx_o)
                    if best_partner is not None:
                        _add(idx_e, best_partner)
        else:
            # Distance-based covalent bonds inside each ligand / nucleic residue
            idxs = res.atom_indices
            n = len(idxs)
            for p in range(n):
                ia = idxs[p]
                aa = atoms[ia]
                if aa.element in METAL_ELEMENTS:
                    continue
                ra = COVALENT_RADII.get(aa.element, 0.77)
                for q in range(p + 1, n):
                    ib = idxs[q]
                    ab = atoms[ib]
                    if ab.element in METAL_ELEMENTS:
                        continue
                    if aa.is_hydrogen and ab.is_hydrogen:
                        continue
                    max_d = ra + COVALENT_RADII.get(ab.element, 0.77) + 0.45
                    dx = aa.x - ab.x
                    dy = aa.y - ab.y
                    dz = aa.z - ab.z
                    d2 = dx * dx + dy * dy + dz * dz
                    if 0.16 <= d2 <= max_d * max_d:
                        _add(ia, ib)

    # Peptide backbone bonds C(i) - N(i+1) within each chain
    for chain in chains:
        poly = chain.polymer_residue_indices
        for k in range(len(poly) - 1):
            r_prev = residues[poly[k]]
            r_next = residues[poly[k + 1]]
            ic = r_prev.atom_map.get("C")
            in_ = r_next.atom_map.get("N")
            if ic is None or in_ is None:
                continue
            ac, an = atoms[ic], atoms[in_]
            dx = ac.x - an.x
            dy = ac.y - an.y
            dz = ac.z - an.z
            if dx * dx + dy * dy + dz * dz <= PEPTIDE_BOND_MAX_DIST * PEPTIDE_BOND_MAX_DIST:
                _add(ic, in_)

    return sorted(bond_set)


def parse_protein_structure(
    content: str,
    *,
    format_hint: str | None = None,
    model_index: int = 0,
    assembly_id: str | None = None,
    include_waters: bool = False,
    ph: float = 7.4,
    prefer_gemmi: bool = True,
) -> ParsedStructure:
    """Parse a PDB or mmCIF string into a canonical 0-indexed macromolecule."""
    raw_bytes = content.encode("utf-8")
    if len(raw_bytes) > MAX_STRUCTURE_BYTES:
        raise ProteinAnalysisError(
            f"Structure exceeds {MAX_STRUCTURE_BYTES // (1024 * 1024)} MB limit",
            "file_too_large",
        )
    if not content.strip():
        raise ProteinAnalysisError("Structure content is empty", "empty_structure")

    source_format = detect_structure_format(content, format_hint=format_hint)
    structure_sha256 = hashlib.sha256(raw_bytes).hexdigest()

    parser_backend: Literal["gemmi", "stdlib"] = "stdlib"
    raw_records: list[RawAtomRecord]
    header: StructureHeader

    gemmi_available = False
    if prefer_gemmi:
        try:
            import gemmi as _gemmi  # noqa: F401

            gemmi_available = True
        except ImportError:
            gemmi_available = False

    if gemmi_available:
        parser_backend = "gemmi"
        raw_records, header = _parse_with_gemmi(
            content,
            source_format,
            model_index=model_index,
            assembly_id=assembly_id,
        )
    else:
        if assembly_id:
            raise ProteinAnalysisError(
                "Biological assembly expansion requires gemmi on the server",
                "assembly_requires_gemmi",
            )
        if source_format == "mmcif":
            raw_records, header = _parse_mmcif_stdlib(content, model_index=model_index)
        else:
            raw_records, header = _parse_pdb_stdlib(content, model_index=model_index)

    if not raw_records:
        raise ProteinAnalysisError("Structure contains no atoms", "empty_structure")

    # Group records into residues preserving file order
    residue_groups: list[tuple[tuple[str, int, str, str, bool], list[RawAtomRecord]]] = []
    group_lookup: dict[tuple[str, int, str, str, bool], int] = {}
    water_count = 0

    for rec in raw_records:
        if rec.res_name in WATER_RESNAMES and not include_waters:
            water_count += 1
            continue
        key = (rec.chain_id, rec.res_seq, rec.ins_code, rec.res_name, rec.is_hetatm)
        g_idx = group_lookup.get(key)
        if g_idx is None:
            group_lookup[key] = len(residue_groups)
            residue_groups.append((key, [rec]))
        else:
            residue_groups[g_idx][1].append(rec)

    if not residue_groups:
        raise ProteinAnalysisError("Structure contains no non-water atoms", "empty_structure")

    # Assign canonical chain indices
    chain_id_to_index: dict[str, int] = {}
    chain_order: list[str] = []
    for (chain_id, _, _, _, _), _ in residue_groups:
        if chain_id not in chain_id_to_index:
            chain_id_to_index[chain_id] = len(chain_order)
            chain_order.append(chain_id)

    atoms: list[ParsedAtom] = []
    residues: list[ParsedResidue] = []
    ligands: list[ParsedLigand] = []
    chain_poly_res: dict[int, list[int]] = {i: [] for i in range(len(chain_order))}
    chain_lig_res: dict[int, list[int]] = {i: [] for i in range(len(chain_order))}
    chain_atom_counts: dict[int, int] = dict.fromkeys(range(len(chain_order)), 0)
    hydrogens_present = False

    for (chain_id, res_seq, ins_code, res_name, is_hetatm), recs in residue_groups:
        if len(atoms) + len(recs) > MAX_ATOMS:
            raise ProteinAnalysisError(
                f"Structure exceeds {MAX_ATOMS} atom limit",
                "too_many_atoms",
            )
        chain_index = chain_id_to_index[chain_id]
        res_index = len(residues)
        atom_names = {r.name for r in recs}
        elements = {r.element for r in recs}
        entity_kind = _classify_residue(res_name, atom_names, elements, is_hetatm)
        if entity_kind == "water":
            water_count += 1

        aa_info = resolve_amino_acid(res_name) if entity_kind == "polymer_protein" else None
        atom_indices: list[int] = []
        atom_map: dict[str, int] = {}

        for rec in recs:
            a_idx = len(atoms)
            is_h = rec.element == "H"
            if is_h:
                hydrogens_present = True
            is_bb = entity_kind == "polymer_protein" and rec.name in BACKBONE_ATOM_NAMES
            atoms.append(
                ParsedAtom(
                    index=a_idx,
                    serial=rec.serial,
                    name=rec.name,
                    element=rec.element,
                    x=rec.x,
                    y=rec.y,
                    z=rec.z,
                    bfactor=rec.bfactor,
                    occupancy=rec.occupancy,
                    formal_charge=rec.formal_charge,
                    is_hetatm=rec.is_hetatm,
                    residue_index=res_index,
                    chain_index=chain_index,
                    is_backbone=is_bb,
                    is_hydrogen=is_h,
                )
            )
            atom_indices.append(a_idx)
            if rec.name not in atom_map:
                atom_map[rec.name] = a_idx

        chain_atom_counts[chain_index] += len(atom_indices)
        mean_b = sum(atoms[i].bfactor for i in atom_indices) / len(atom_indices)

        if aa_info is not None:
            one_letter = aa_info.one_letter
            chem_class: ChemClass = aa_info.chem_class
            functional_group = aa_info.functional_group
            hydropathy: float | None = aa_info.hydropathy
            pka_sidechain = aa_info.pka_sidechain
            ionizable_kind: IonizableKind = aa_info.ionizable_kind
            q_ph = charge_at_ph(aa_info, ph)
        else:
            one_letter = "X"
            if entity_kind == "polymer_nucleic":
                chem_class = "nucleic"
                functional_group = "Nucleotide"
            elif entity_kind == "ion":
                chem_class = "ion"
                functional_group = "Inorganic / Metal Ion"
            elif entity_kind == "water":
                chem_class = "water"
                functional_group = "Solvent water"
            else:
                chem_class = "ligand"
                functional_group = "Small-molecule ligand / cofactor"
            hydropathy = None
            pka_sidechain = None
            ionizable_kind = "none"
            q_ph = float(sum(atoms[i].formal_charge for i in atom_indices))

        residues.append(
            ParsedResidue(
                index=res_index,
                chain_index=chain_index,
                chain_id=chain_id,
                res_seq=res_seq,
                ins_code=ins_code,
                res_name=res_name,
                one_letter=one_letter,
                entity_kind=entity_kind,
                chem_class=chem_class,
                functional_group=functional_group,
                hydropathy=hydropathy,
                pka_sidechain=pka_sidechain,
                ionizable_kind=ionizable_kind,
                charge_at_ph=round(q_ph, 4),
                mean_bfactor=round(mean_b, 3),
                atom_indices=tuple(atom_indices),
                atom_map=atom_map,
            )
        )

        if entity_kind in ("polymer_protein", "polymer_nucleic"):
            chain_poly_res[chain_index].append(res_index)
        elif entity_kind in ("ligand", "ion"):
            chain_lig_res[chain_index].append(res_index)
            cx = sum(atoms[i].x for i in atom_indices) / len(atom_indices)
            cy = sum(atoms[i].y for i in atom_indices) / len(atom_indices)
            cz = sum(atoms[i].z for i in atom_indices) / len(atom_indices)
            heavy_count = sum(1 for i in atom_indices if not atoms[i].is_hydrogen)
            ligands.append(
                ParsedLigand(
                    index=len(ligands),
                    residue_index=res_index,
                    chain_index=chain_index,
                    chain_id=chain_id,
                    res_seq=res_seq,
                    ins_code=ins_code,
                    res_name=res_name,
                    is_ion=entity_kind == "ion",
                    atom_indices=tuple(atom_indices),
                    heavy_atom_count=heavy_count,
                    centroid=(round(cx, 4), round(cy, 4), round(cz, 4)),
                )
            )

    chains: list[ParsedChain] = []
    for c_idx, chain_id in enumerate(chain_order):
        poly = tuple(chain_poly_res[c_idx])
        ligs = tuple(chain_lig_res[c_idx])
        if poly:
            c_kind: EntityKind = residues[poly[0]].entity_kind
        elif ligs:
            c_kind = residues[ligs[0]].entity_kind
        else:
            c_kind = "water"
        seq = "".join(residues[r].one_letter for r in poly)
        chains.append(
            ParsedChain(
                index=c_idx,
                chain_id=chain_id,
                entity_kind=c_kind,
                polymer_residue_indices=poly,
                ligand_residue_indices=ligs,
                sequence=seq,
                atom_count=chain_atom_counts[c_idx],
            )
        )

    bonds = _build_bonds(atoms, residues, chains)

    # Detect AlphaFold pLDDT vs experimental B-factor
    b_vals = [a.bfactor for a in atoms]
    bfactor_kind: BfactorKind = "bfactor"
    if header.is_alphafold and b_vals and min(b_vals) >= 0.0 and max(b_vals) <= 100.0:
        bfactor_kind = "plddt"

    return ParsedStructure(
        source_format=source_format,
        parser_backend=parser_backend,
        structure_sha256=structure_sha256,
        header=header,
        bfactor_kind=bfactor_kind,
        hydrogens_present=hydrogens_present,
        atoms=tuple(atoms),
        residues=tuple(residues),
        chains=tuple(chains),
        ligands=tuple(ligands),
        bonds=tuple(bonds),
        water_count=water_count,
    )
