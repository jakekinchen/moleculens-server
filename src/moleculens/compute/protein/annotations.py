"""Cached RCSB PDB, UniProt, and AlphaFold DB biological annotation aggregator.

Normalizes external macromolecular annotations (domains, active sites, binding
sites, disulfides, PTMs, disease variants, bound ligands, and AlphaFold DB
prediction/PAE links) into strict, residue-indexed 1D sequence tracks suitable
for both Web and native Swift clients.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import logging
import re
import time
import urllib.error
import urllib.request
from collections import OrderedDict
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal
from urllib.parse import urlparse

from moleculens.compute.protein.parser import ProteinAnalysisError

logger = logging.getLogger(__name__)

_PDB_ID_RE = re.compile(r"^[1-9][A-Za-z0-9]{3}$")
_UNIPROT_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
_ALPHAFOLD_ID_RE = re.compile(r"^AF-([A-Za-z0-9]+)-F(\d+)(?:-model_v(\d+))?$", re.IGNORECASE)

_ALLOWED_HOSTS: frozenset[str] = frozenset(
    {
        "data.rcsb.org",
        "rest.uniprot.org",
        "alphafold.ebi.ac.uk",
    }
)
_MAX_HTTP_BYTES = 4 * 1024 * 1024
_HTTP_TIMEOUT_SECONDS = 8.0
_DEFAULT_CACHE_TTL_SECONDS = 7 * 24 * 3600  # 7 days
_MEM_CACHE_MAX_ENTRIES = 128

IdentifierKind = Literal["pdb", "uniprot", "alphafold"]
SourceFetchStatus = Literal["ok", "not_found", "error", "skipped"]
AnnotationFeatureKind = Literal[
    "domain",
    "active_site",
    "binding_site",
    "disulfide_bond",
    "ptm",
    "variant",
    "transmembrane",
    "motif",
]

# Callable signature for dependency-injected HTTP JSON fetching:
# fetcher(url: str) -> tuple[int, dict[str, Any] | list[Any] | None]
JsonFetcher = Callable[[str], tuple[int, Any]]


@dataclass(frozen=True)
class AnnotationFeature:
    """One 1D biological sequence feature mapped onto canonical residue positions."""

    id: str
    kind: AnnotationFeatureKind
    label: str
    description: str
    source: Literal["uniprot", "rcsb"]
    chain_id: str | None
    start_res_seq: int
    end_res_seq: int
    wt_aa: str | None = None
    mutant_aa: str | None = None
    ligand_name: str | None = None
    clinical_significance: str | None = None


@dataclass(frozen=True)
class AnnotationLigandSummary:
    """Normalized non-polymer ligand metadata from RCSB."""

    comp_id: str
    name: str
    formula: str | None
    molecular_weight: float | None
    smiles: str | None


@dataclass(frozen=True)
class SourceStatuses:
    """Per-upstream fetch outcome so clients handle partial availability cleanly."""

    rcsb: SourceFetchStatus
    uniprot: SourceFetchStatus
    alphafold: SourceFetchStatus


@dataclass(frozen=True)
class ProteinAnnotationResult:
    """Aggregated macromolecular metadata and 1D sequence annotation tracks."""

    query_id: str
    identifier_kind: IdentifierKind
    pdb_id: str | None
    uniprot_accession: str | None
    protein_name: str | None
    gene_names: tuple[str, ...]
    organism: str | None
    experimental_method: str | None
    resolution_angstrom: float | None
    sequence_length: int | None
    rcsb_url: str | None
    uniprot_url: str | None
    alphafold_cif_url: str | None
    alphafold_pae_url: str | None
    alphafold_mean_plddt: float | None
    sources: SourceStatuses
    features: tuple[AnnotationFeature, ...]
    ligands: tuple[AnnotationLigandSummary, ...]
    cached: bool
    fetched_at_epoch: float


# Bounded in-memory cache fallback (key -> (expires_at, serialized_dict))
_MEMORY_CACHE: OrderedDict[str, tuple[float, dict[str, Any]]] = OrderedDict()


def parse_biological_identifier(raw_id: str) -> tuple[IdentifierKind, str, str | None, str | None]:
    """Validate and classify an identifier as PDB, UniProt, or AlphaFold DB.

    Returns ``(kind, normalized_id, pdb_id, uniprot_accession)``.
    """
    cleaned = raw_id.strip()
    if not cleaned or len(cleaned) > 40:
        raise ProteinAnalysisError(
            "Identifier must be a valid 4-character PDB ID, UniProt accession, or AlphaFold ID",
            "invalid_identifier",
        )

    af_match = _ALPHAFOLD_ID_RE.match(cleaned)
    if af_match:
        acc = af_match.group(1).upper()
        if not _UNIPROT_RE.match(acc):
            raise ProteinAnalysisError(
                f"Invalid UniProt accession inside AlphaFold ID: {raw_id!r}",
                "invalid_identifier",
            )
        return ("alphafold", cleaned.upper(), None, acc)

    upper = cleaned.upper()
    if _PDB_ID_RE.match(upper):
        return ("pdb", upper, upper, None)
    if _UNIPROT_RE.match(upper):
        return ("uniprot", upper, None, upper)

    raise ProteinAnalysisError(
        f"Unrecognized identifier {raw_id!r}; expected PDB ID (e.g. 4CHA), "
        "UniProt accession (e.g. P00766), or AlphaFold ID (e.g. AF-P00766-F1)",
        "invalid_identifier",
    )


def _default_http_json_fetcher(url: str) -> tuple[int, Any]:
    """Fetch JSON over HTTPS strictly from allowlisted structural biology hosts."""
    parsed = urlparse(url)
    if parsed.scheme != "https" or parsed.hostname not in _ALLOWED_HOSTS:
        raise ProteinAnalysisError(
            f"Refused non-allowlisted annotation URL: {url}", "disallowed_host"
        )

    req = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "MolecuLens-Server/1.0 (+https://moleculens.app)",
        },
        method="GET",
    )
    try:
        with urllib.request.urlopen(req, timeout=_HTTP_TIMEOUT_SECONDS) as resp:
            status = int(getattr(resp, "status", 200))
            raw = resp.read(_MAX_HTTP_BYTES + 1)
            if len(raw) > _MAX_HTTP_BYTES:
                raise ProteinAnalysisError(
                    "Upstream annotation payload too large", "upstream_too_large"
                )
            return status, json.loads(raw.decode("utf-8"))
    except urllib.error.HTTPError as exc:
        return int(exc.code), None
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, OSError) as exc:
        logger.warning("Upstream annotation fetch failed for %s: %s", url, exc)
        return 599, None


def _parse_uniprot_features(data: dict[str, Any]) -> list[AnnotationFeature]:
    """Normalize UniProt REST JSON feature entries into 1D sequence tracks."""
    features_out: list[AnnotationFeature] = []
    raw_features = data.get("features")
    if not isinstance(raw_features, list):
        return features_out

    type_map: dict[str, AnnotationFeatureKind] = {
        "Domain": "domain",
        "Region": "domain",
        "Active site": "active_site",
        "Binding site": "binding_site",
        "Disulfide bond": "disulfide_bond",
        "Modified residue": "ptm",
        "Glycosylation": "ptm",
        "Lipidation": "ptm",
        "Cross-link": "ptm",
        "Natural variant": "variant",
        "Mutagenesis": "variant",
        "Transmembrane": "transmembrane",
        "Motif": "motif",
        "Zinc finger": "motif",
    }

    for idx, feat in enumerate(raw_features):
        if not isinstance(feat, dict):
            continue
        ftype = str(feat.get("type") or "")
        mapped = type_map.get(ftype)
        if mapped is None:
            continue

        loc = feat.get("location")
        if not isinstance(loc, dict):
            continue
        start_val = (loc.get("start") or {}).get("value")
        end_val = (loc.get("end") or {}).get("value")
        if not isinstance(start_val, int) or not isinstance(end_val, int):
            continue
        if start_val < 1 or end_val < start_val:
            continue

        desc = str(feat.get("description") or ftype).strip()
        ligand_name: str | None = None
        ligand_obj = feat.get("ligand")
        if isinstance(ligand_obj, dict) and ligand_obj.get("name"):
            ligand_name = str(ligand_obj["name"]).strip()
            if desc == ftype:
                desc = f"Binds {ligand_name}"

        wt_aa: str | None = None
        mut_aa: str | None = None
        alt_seq = feat.get("alternativeSequence")
        if isinstance(alt_seq, dict):
            orig = alt_seq.get("originalSequence")
            alts = alt_seq.get("alternativeSequences")
            if isinstance(orig, str) and orig:
                wt_aa = orig[:8]
            if isinstance(alts, list) and alts and isinstance(alts[0], str):
                mut_aa = alts[0][:8]

        clinical: str | None = None
        if mapped == "variant":
            lower_d = desc.lower()
            if "pathogenic" in lower_d or "disease" in lower_d or "in " in lower_d:
                clinical = "disease_associated"
            elif "benign" in lower_d or "polymorphism" in lower_d:
                clinical = "benign"

        label = desc if len(desc) <= 48 else desc[:45] + "..."
        features_out.append(
            AnnotationFeature(
                id=f"up_{idx + 1}",
                kind=mapped,
                label=label,
                description=desc[:240],
                source="uniprot",
                chain_id=None,
                start_res_seq=start_val,
                end_res_seq=end_val,
                wt_aa=wt_aa,
                mutant_aa=mut_aa,
                ligand_name=ligand_name,
                clinical_significance=clinical,
            )
        )
        if len(features_out) >= 400:
            break

    return features_out


def _extract_uniprot_metadata(
    data: dict[str, Any],
) -> tuple[str | None, list[str], str | None, int | None]:
    protein_name: str | None = None
    pdesc = data.get("proteinDescription")
    if isinstance(pdesc, dict):
        rec = pdesc.get("recommendedName") or {}
        full = rec.get("fullName") or {}
        if isinstance(full, dict) and isinstance(full.get("value"), str):
            protein_name = full["value"].strip()

    genes: list[str] = []
    raw_genes = data.get("genes")
    if isinstance(raw_genes, list):
        for g in raw_genes:
            if isinstance(g, dict):
                gn = g.get("geneName")
                if isinstance(gn, dict) and isinstance(gn.get("value"), str):
                    genes.append(gn["value"].strip())

    organism: str | None = None
    org = data.get("organism")
    if isinstance(org, dict) and isinstance(org.get("scientificName"), str):
        organism = org["scientificName"].strip()

    seq_len: int | None = None
    seq = data.get("sequence")
    if isinstance(seq, dict) and isinstance(seq.get("length"), int):
        seq_len = seq["length"]

    return protein_name, genes, organism, seq_len


def _cache_dir(cache_root: Path | None) -> Path | None:
    if cache_root is not None:
        root = cache_root
    else:
        try:
            from moleculens.core import settings

            root = settings.molecule_cache_dir
        except ImportError:
            return None
    target = root / "protein_annotations"
    try:
        target.mkdir(parents=True, exist_ok=True)
        return target
    except OSError:
        return None


def _serialize_result(res: ProteinAnnotationResult) -> dict[str, Any]:
    return {
        "query_id": res.query_id,
        "identifier_kind": res.identifier_kind,
        "pdb_id": res.pdb_id,
        "uniprot_accession": res.uniprot_accession,
        "protein_name": res.protein_name,
        "gene_names": list(res.gene_names),
        "organism": res.organism,
        "experimental_method": res.experimental_method,
        "resolution_angstrom": res.resolution_angstrom,
        "sequence_length": res.sequence_length,
        "rcsb_url": res.rcsb_url,
        "uniprot_url": res.uniprot_url,
        "alphafold_cif_url": res.alphafold_cif_url,
        "alphafold_pae_url": res.alphafold_pae_url,
        "alphafold_mean_plddt": res.alphafold_mean_plddt,
        "sources": {
            "rcsb": res.sources.rcsb,
            "uniprot": res.sources.uniprot,
            "alphafold": res.sources.alphafold,
        },
        "features": [
            {
                "id": f.id,
                "kind": f.kind,
                "label": f.label,
                "description": f.description,
                "source": f.source,
                "chain_id": f.chain_id,
                "start_res_seq": f.start_res_seq,
                "end_res_seq": f.end_res_seq,
                "wt_aa": f.wt_aa,
                "mutant_aa": f.mutant_aa,
                "ligand_name": f.ligand_name,
                "clinical_significance": f.clinical_significance,
            }
            for f in res.features
        ],
        "ligands": [
            {
                "comp_id": lg.comp_id,
                "name": lg.name,
                "formula": lg.formula,
                "molecular_weight": lg.molecular_weight,
                "smiles": lg.smiles,
            }
            for lg in res.ligands
        ],
        "fetched_at_epoch": res.fetched_at_epoch,
    }


def _deserialize_result(data: dict[str, Any], *, cached: bool) -> ProteinAnnotationResult:
    src = data["sources"]
    return ProteinAnnotationResult(
        query_id=data["query_id"],
        identifier_kind=data["identifier_kind"],
        pdb_id=data.get("pdb_id"),
        uniprot_accession=data.get("uniprot_accession"),
        protein_name=data.get("protein_name"),
        gene_names=tuple(data.get("gene_names", ())),
        organism=data.get("organism"),
        experimental_method=data.get("experimental_method"),
        resolution_angstrom=data.get("resolution_angstrom"),
        sequence_length=data.get("sequence_length"),
        rcsb_url=data.get("rcsb_url"),
        uniprot_url=data.get("uniprot_url"),
        alphafold_cif_url=data.get("alphafold_cif_url"),
        alphafold_pae_url=data.get("alphafold_pae_url"),
        alphafold_mean_plddt=data.get("alphafold_mean_plddt"),
        sources=SourceStatuses(
            rcsb=src["rcsb"],
            uniprot=src["uniprot"],
            alphafold=src["alphafold"],
        ),
        features=tuple(AnnotationFeature(**f) for f in data.get("features", ())),
        ligands=tuple(AnnotationLigandSummary(**lg) for lg in data.get("ligands", ())),
        cached=cached,
        fetched_at_epoch=float(data.get("fetched_at_epoch", 0.0)),
    )


def fetch_protein_annotations(
    identifier: str,
    *,
    refresh: bool = False,
    cache_ttl_seconds: int = _DEFAULT_CACHE_TTL_SECONDS,
    cache_root: Path | None = None,
    fetcher: JsonFetcher | None = None,
) -> ProteinAnnotationResult:
    """Fetch and cache normalized RCSB, UniProt, and AlphaFold DB annotations."""
    kind, norm_id, pdb_id, uniprot_acc = parse_biological_identifier(identifier)
    cache_key = hashlib.sha256(f"ann:v1:{kind}:{norm_id}".encode()).hexdigest()[:24]
    now = time.time()

    disk_dir = _cache_dir(cache_root)
    disk_file = disk_dir / f"{cache_key}.json" if disk_dir is not None else None

    # 1. Check cache unless refresh requested
    if not refresh:
        mem_hit = _MEMORY_CACHE.get(cache_key)
        if mem_hit is not None and mem_hit[0] > now:
            _MEMORY_CACHE.move_to_end(cache_key)
            return _deserialize_result(mem_hit[1], cached=True)
        if disk_file is not None and disk_file.is_file():
            try:
                payload = json.loads(disk_file.read_text(encoding="utf-8"))
                fetched_at = float(payload.get("fetched_at_epoch", 0.0))
                if now - fetched_at <= cache_ttl_seconds:
                    _MEMORY_CACHE[cache_key] = (fetched_at + cache_ttl_seconds, payload)
                    while len(_MEMORY_CACHE) > _MEM_CACHE_MAX_ENTRIES:
                        _MEMORY_CACHE.popitem(last=False)
                    return _deserialize_result(payload, cached=True)
            except (OSError, ValueError, KeyError):
                pass

    http_get = fetcher or _default_http_json_fetcher

    rcsb_status: SourceFetchStatus = "skipped"
    uniprot_status: SourceFetchStatus = "skipped"
    af_status: SourceFetchStatus = "skipped"

    protein_name: str | None = None
    gene_names: list[str] = []
    organism: str | None = None
    exp_method: str | None = None
    resolution: float | None = None
    seq_length: int | None = None
    ligands: list[AnnotationLigandSummary] = []
    features: list[AnnotationFeature] = []
    af_cif_url: str | None = None
    af_pae_url: str | None = None
    af_mean_plddt: float | None = None

    # 2. Fetch RCSB PDB entry + polymer UniProt cross-reference + non-polymer ligands
    if pdb_id is not None:
        status_e, entry_data = http_get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}")
        if status_e == 200 and isinstance(entry_data, dict):
            rcsb_status = "ok"
            struct_info = entry_data.get("struct")
            if isinstance(struct_info, dict) and isinstance(struct_info.get("title"), str):
                protein_name = struct_info["title"].strip()

            exptl = entry_data.get("exptl")
            if (
                isinstance(exptl, list)
                and exptl
                and isinstance(exptl[0], dict)
                and isinstance(exptl[0].get("method"), str)
            ):
                exp_method = exptl[0]["method"].strip()

            rcsb_info = entry_data.get("rcsb_entry_info")
            if isinstance(rcsb_info, dict):
                res_comb = rcsb_info.get("resolution_combined")
                if (
                    isinstance(res_comb, list)
                    and res_comb
                    and isinstance(res_comb[0], (int, float))
                ):
                    resolution = round(float(res_comb[0]), 3)

            # Resolve primary polymer entity to discover UniProt accession
            container = entry_data.get("rcsb_entry_container_identifiers") or {}
            poly_ids = container.get("polymer_entity_ids") or []
            if isinstance(poly_ids, list) and poly_ids:
                p_status, poly_data = http_get(
                    f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{poly_ids[0]}"
                )
                if p_status == 200 and isinstance(poly_data, dict):
                    p_ids = poly_data.get("rcsb_polymer_entity_container_identifiers") or {}
                    up_ids = p_ids.get("uniprot_ids") or []
                    if isinstance(up_ids, list) and up_ids and isinstance(up_ids[0], str):
                        cand = up_ids[0].strip().upper()
                        if _UNIPROT_RE.match(cand):
                            uniprot_acc = cand
                    src_orgs = poly_data.get("rcsb_entity_source_organism") or []
                    if isinstance(src_orgs, list) and src_orgs and isinstance(src_orgs[0], dict):
                        sci = src_orgs[0].get("ncbi_scientific_name")
                        if isinstance(sci, str) and sci.strip():
                            organism = sci.strip()

            # Resolve bound non-polymer ligands (cap at 10 entities)
            nonpoly_ids = container.get("nonpolymer_entity_ids") or []
            if isinstance(nonpoly_ids, list):
                for np_id in nonpoly_ids[:10]:
                    np_status, np_data = http_get(
                        f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb_id}/{np_id}"
                    )
                    if np_status != 200 or not isinstance(np_data, dict):
                        continue
                    np_ids = np_data.get("rcsb_nonpolymer_entity_container_identifiers") or {}
                    comp_id = str(np_ids.get("nonpolymer_comp_id") or "").strip().upper()
                    if not comp_id:
                        continue
                    np_ent = np_data.get("rcsb_nonpolymer_entity") or {}
                    np_name = str(np_ent.get("pdbx_description") or comp_id).strip()
                    mw = np_ent.get("formula_weight")
                    mw_f = round(float(mw), 3) if isinstance(mw, (int, float)) else None
                    # Optional chemcomp formula/SMILES if embedded
                    chem_comp = np_data.get("chem_comp") or {}
                    formula = (
                        str(chem_comp["formula"]).strip()
                        if isinstance(chem_comp.get("formula"), str)
                        else None
                    )
                    smiles = (
                        str(chem_comp["smiles"]).strip()
                        if isinstance(chem_comp.get("smiles"), str)
                        else None
                    )
                    ligands.append(
                        AnnotationLigandSummary(
                            comp_id=comp_id,
                            name=np_name,
                            formula=formula,
                            molecular_weight=mw_f,
                            smiles=smiles,
                        )
                    )
        elif status_e == 404:
            rcsb_status = "not_found"
        else:
            rcsb_status = "error"

    # 3. Fetch UniProt entry for domains, active/binding sites, disulfides, PTMs, and variants
    if uniprot_acc is not None:
        up_status, up_data = http_get(f"https://rest.uniprot.org/uniprotkb/{uniprot_acc}.json")
        if up_status == 200 and isinstance(up_data, dict):
            uniprot_status = "ok"
            up_name, up_genes, up_org, up_len = _extract_uniprot_metadata(up_data)
            if up_name and not protein_name:
                protein_name = up_name
            gene_names = up_genes
            if up_org and not organism:
                organism = up_org
            seq_length = up_len
            features.extend(_parse_uniprot_features(up_data))
        elif up_status == 404:
            uniprot_status = "not_found"
        else:
            uniprot_status = "error"

        # 4. Fetch AlphaFold DB prediction metadata (CIF, PAE JSON, mean pLDDT)
        af_code, af_data = http_get(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_acc}")
        if (
            af_code == 200
            and isinstance(af_data, list)
            and af_data
            and isinstance(af_data[0], dict)
        ):
            af_status = "ok"
            entry = af_data[0]
            if isinstance(entry.get("cifUrl"), str):
                af_cif_url = entry["cifUrl"]
            if isinstance(entry.get("paeDocUrl"), str):
                af_pae_url = entry["paeDocUrl"]
            plddt = entry.get("globalMetricValue")
            if isinstance(plddt, (int, float)):
                af_mean_plddt = round(float(plddt), 2)
        elif af_code == 404:
            af_status = "not_found"
        else:
            af_status = "error"

    result = ProteinAnnotationResult(
        query_id=norm_id,
        identifier_kind=kind,
        pdb_id=pdb_id,
        uniprot_accession=uniprot_acc,
        protein_name=protein_name,
        gene_names=tuple(gene_names),
        organism=organism,
        experimental_method=exp_method,
        resolution_angstrom=resolution,
        sequence_length=seq_length,
        rcsb_url=f"https://www.rcsb.org/structure/{pdb_id}" if pdb_id else None,
        uniprot_url=f"https://www.uniprot.org/uniprotkb/{uniprot_acc}" if uniprot_acc else None,
        alphafold_cif_url=af_cif_url,
        alphafold_pae_url=af_pae_url,
        alphafold_mean_plddt=af_mean_plddt,
        sources=SourceStatuses(rcsb=rcsb_status, uniprot=uniprot_status, alphafold=af_status),
        features=tuple(features),
        ligands=tuple(ligands),
        cached=False,
        fetched_at_epoch=now,
    )

    # Cache only if at least one upstream source succeeded
    if "ok" in (rcsb_status, uniprot_status, af_status):
        serialized = _serialize_result(result)
        _MEMORY_CACHE[cache_key] = (now + cache_ttl_seconds, serialized)
        while len(_MEMORY_CACHE) > _MEM_CACHE_MAX_ENTRIES:
            _MEMORY_CACHE.popitem(last=False)
        if disk_file is not None:
            with contextlib.suppress(OSError):
                disk_file.write_text(
                    json.dumps(serialized, sort_keys=True, separators=(",", ":")),
                    encoding="utf-8",
                )

    return result
