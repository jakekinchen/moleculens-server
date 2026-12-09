"""Read a frozen request; write validated-result inputs and an integrity manifest.

The Go supervisor supplies a private output directory and no database credentials.
Chemistry/Psi4 invocations exit after one attempt; short conformer/nomenclature
workers may run in bounded `--serve-stdio` warm mode supervised by Go.
"""

import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

_WARM_ALLOWED_KINDS = frozenset(
    {
        "conformer",
        "nomenclature",
        "protein_analyze",
        "protein_qm_zoom_extract",
        "protein_align",
        "protein_mutate_preview",
        "protein_ribbon",
        "protein_story_resolve",
    }
)


class _AdapterError(Exception):
    """Typed domain failure translated into error.json without importing FastAPI."""

    def __init__(self, code: str, message: str, status_code: int = 422) -> None:
        super().__init__(message)
        self.status_code = status_code
        self.detail = {"code": code, "message": message}


def provenance(*, include_psi4: bool = True) -> dict[str, str]:
    packages: dict[str, str] = {}
    for name in ("numpy", "rdkit", "scikit-image", "openclatura", "py2opsin", "gemmi"):
        try:
            packages[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            packages[name] = "unavailable"
    if include_psi4:
        try:
            import psi4

            packages["psi4"] = psi4.__version__
        except ImportError:
            packages["psi4"] = ""
    else:
        packages["psi4"] = ""
    source = hashlib.sha256()
    for path in sorted(Path(__file__).parents[1].rglob("*.py")):
        source.update(str(path.relative_to(Path(__file__).parents[1])).encode())
        source.update(path.read_bytes())
    packages["sourceSha256"] = source.hexdigest()
    for label, command in (("java", ["java", "-version"]), ("xtb", ["xtb", "--version"])):
        try:
            proc = subprocess.run(command, capture_output=True, text=True, timeout=5)
            packages[label] = (
                (proc.stdout + proc.stderr).strip()[:2000]
                if proc.returncode == 0
                else "unavailable"
            )
        except (OSError, subprocess.SubprocessError):
            packages[label] = "unavailable"
    packages.update(
        python=platform.python_version(),
        platform=platform.platform(),
        architecture=platform.machine(),
        build=os.environ.get("ENGINE_BUILD", "local-unqualified"),
    )
    return packages


def _json(path: Path, obj: object) -> None:
    with path.open("x", encoding="utf-8") as f:
        json.dump(obj, f, allow_nan=False, sort_keys=True, separators=(",", ":"))
        f.flush()
        os.fsync(f.fileno())


def _compute_nomenclature(
    smiles: str, molblock: str | None, verify_opsin: bool
) -> dict[str, object]:
    from moleculens.compute.nomenclature import (
        NomenclatureError,
        UnsupportedNomenclatureError,
        explain_nomenclature,
    )

    try:
        explanation = explain_nomenclature(
            smiles,
            molblock=molblock,
            verify_opsin=verify_opsin,
        )
    except UnsupportedNomenclatureError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except NomenclatureError as exc:
        raise _AdapterError("naming_failed", str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "nomenclature_error",
            "Nomenclature engine failed",
            status_code=500,
        ) from exc

    return {
        "displayName": explanation.display_name,
        "verified": explanation.verified,
        "opsinStatus": explanation.opsin_status,
        "rulesHit": explanation.rules_hit,
        "ruleHints": explanation.rule_hints,
        "trace": [
            {
                "phase": step.phase,
                "decision": step.decision,
                "reason": step.reason,
                "atoms": step.atoms,
                "engineAtoms": step.engine_atoms,
                "data": step.data,
            }
            for step in explanation.trace
        ],
        "components": [
            {"phase": component.phase, "text": component.text}
            for component in explanation.components
        ],
        "atomLocants": explanation.atom_locants,
        "mappingStatus": explanation.mapping_status,
        "engineVersion": explanation.engine_version,
        "rdkitVersion": explanation.rdkit_version,
        "source": "openclatura",
        "experimental": True,
    }


def _compute_protein_analyze(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_protein_analyze_response
    from moleculens.compute.protein import ProteinAnalysisError, analyze_protein

    try:
        analysis = analyze_protein(
            structure_content,
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
            ph=float(params.get("ph", 7.4)),
            pocket_radius_angstrom=float(params.get("pocketRadiusAngstrom", 5.0)),
            include_waters=bool(params.get("includeWaters", False)),
            hydrophobic_scope=params.get("hydrophobicScope", "ligand_and_interface"),
            include_backbone_hbonds=bool(params.get("includeBackboneHbonds", True)),
        )
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_analysis_error",
            "Protein analysis engine failed",
            status_code=500,
        ) from exc

    return to_protein_analyze_response(analysis).model_dump(by_alias=True)


def _compute_protein_qm_zoom_extract(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_qm_zoom_extract_response
    from moleculens.compute.protein import ProteinAnalysisError, extract_qm_zoom_subsystem

    try:
        extraction = extract_qm_zoom_subsystem(
            structure_content,
            residue_indices=[int(i) for i in params.get("residueIndices", [])],
            target_kind=params.get("targetKind", "electrostatics"),
            residue_scope=params.get("residueScope", "sidechain_cap"),
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
            ph=float(params.get("ph", 7.4)),
            add_missing_hydrogens=bool(params.get("addMissingHydrogens", True)),
            charge_override=(
                int(params["chargeOverride"]) if params.get("chargeOverride") is not None else None
            ),
            multiplicity_override=(
                int(params["multiplicityOverride"])
                if params.get("multiplicityOverride") is not None
                else None
            ),
        )
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "qm_zoom_error",
            "QM Zoom extraction failed",
            status_code=500,
        ) from exc

    return to_qm_zoom_extract_response(extraction).model_dump(by_alias=True)


def _compute_protein_pockets(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_protein_pockets_response
    from moleculens.compute.protein import ProteinAnalysisError, detect_protein_pockets

    try:
        pockets = detect_protein_pockets(
            structure_content,
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
            grid_spacing=float(params.get("gridSpacing", 1.2)),
            min_enclosure_axes=int(params.get("minEnclosureAxes", 5)),
            min_volume_angstrom3=float(params.get("minVolumeAngstrom3", 50.0)),
            max_pockets=int(params.get("maxPockets", 8)),
            include_meshes=bool(params.get("includeMeshes", True)),
        )
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_pockets_error",
            "Pocket detection failed",
            status_code=500,
        ) from exc

    return to_protein_pockets_response(pockets).model_dump(by_alias=True)


def _compute_protein_electrostatics(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_protein_electrostatics_response
    from moleculens.compute.protein import ProteinAnalysisError, compute_protein_electrostatics

    focus = params.get("focusResidueIndices")
    try:
        esp = compute_protein_electrostatics(
            structure_content,
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
            ph=float(params.get("ph", 7.4)),
            ionic_strength_molar=float(params.get("ionicStrengthMolar", 0.15)),
            dielectric=float(params.get("dielectric", 4.0)),
            grid_spacing=float(params.get("gridSpacing", 0.8)),
            probe_radius=float(params.get("probeRadius", 1.4)),
            softening_epsilon=float(params.get("softeningEpsilon", 0.5)),
            focus_residue_indices=[int(i) for i in focus] if focus is not None else None,
            region_margin_angstrom=float(params.get("regionMarginAngstrom", 6.0)),
            include_ligands_in_surface=bool(params.get("includeLigandsInSurface", False)),
            include_ligands_in_potential=bool(params.get("includeLigandsInPotential", True)),
        )
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_electrostatics_error",
            "Protein electrostatics failed",
            status_code=500,
        ) from exc

    return to_protein_electrostatics_response(esp).model_dump(by_alias=True)


def _compute_protein_align(mobile_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_protein_align_response
    from moleculens.compute.protein import ProteinAnalysisError, align_protein_structures

    target_content = params.get("targetStructureContent")
    if not isinstance(target_content, str) or not target_content.strip():
        raise _AdapterError("invalid_parameters", "Missing targetStructureContent", status_code=422)
    try:
        aligned = align_protein_structures(
            mobile_content,
            target_content,
            mobile_format_hint=params.get("mobileFormatHint"),
            target_format_hint=params.get("targetFormatHint"),
            mobile_chain_id=params.get("mobileChainId"),
            target_chain_id=params.get("targetChainId"),
            morph_frames=int(params.get("morphFrames", 0)),
        )
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_align_error", "Protein alignment failed", status_code=500
        ) from exc

    return to_protein_align_response(aligned).model_dump(by_alias=True)


def _compute_protein_mutate_preview(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_protein_mutate_preview_response
    from moleculens.compute.protein import ProteinAnalysisError, preview_point_mutation

    try:
        mut = preview_point_mutation(
            structure_content,
            residue_index=int(params["residueIndex"]),
            target_res_name=str(params["targetResName"]),
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
            ph=float(params.get("ph", 7.4)),
            max_rotamers=int(params.get("maxRotamers", 3)),
        )
    except (KeyError, ValueError) as exc:
        raise _AdapterError(
            "invalid_parameters", f"Invalid mutation parameter: {exc}", status_code=422
        ) from exc
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_mutate_error",
            "Point mutation preview failed",
            status_code=500,
        ) from exc

    return to_protein_mutate_preview_response(mut).model_dump(by_alias=True)


def _compute_protein_ribbon(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_protein_ribbon_response
    from moleculens.compute.protein import ProteinAnalysisError, generate_protein_ribbon_mesh

    chain_ids = params.get("chainIds")
    try:
        ribbon = generate_protein_ribbon_mesh(
            structure_content,
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
            subdivisions_per_residue=int(params.get("subdivisionsPerResidue", 4)),
            ring_sides=int(params.get("ringSides", 8)),
            chain_ids=[str(c) for c in chain_ids] if chain_ids is not None else None,
        )
    except ProteinAnalysisError as exc:
        raise _AdapterError(exc.code, str(exc), status_code=422) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_ribbon_error",
            "Ribbon mesh generation failed",
            status_code=500,
        ) from exc

    return to_protein_ribbon_response(ribbon).model_dump(by_alias=True)


def _compute_protein_story_resolve(structure_content: str, params: dict) -> dict[str, object]:
    from moleculens.api.protein_schemas import to_resolved_story_response
    from moleculens.compute.protein import ProteinAnalysisError, resolve_story_for_structure

    story_id = params.get("storyId")
    if not isinstance(story_id, str) or not story_id.strip():
        raise _AdapterError("invalid_parameters", "Missing storyId", status_code=422)
    try:
        resolved = resolve_story_for_structure(
            story_id,
            structure_content,
            format_hint=params.get("formatHint"),
            model_index=int(params.get("modelIndex", 0)),
            assembly_id=params.get("assemblyId"),
        )
    except ProteinAnalysisError as exc:
        status = 404 if exc.code == "story_not_found" else 422
        raise _AdapterError(exc.code, str(exc), status_code=status) from exc
    except Exception as exc:
        raise _AdapterError(
            "protein_story_error", "Story resolution failed", status_code=500
        ) from exc

    return to_resolved_story_response(resolved).model_dump(by_alias=True)


def compute(request: dict, output: Path) -> list[str]:
    p = request["params"]
    kind = request["kind"]
    if kind == "orbital":
        from moleculens.compute.psi4_runner import run_psi4_computation

        result = run_psi4_computation(
            request["input"],
            p["method"],
            p["basis"],
            p["gridSpacing"],
            p["isovalue"],
            p["orbitals"],
            output,
            output / "scratch",
            int(p["charge"]),
            int(p["multiplicity"]),
            p["densityIsovalue"],
        )
        from moleculens.api.schemas import ComputeResult

        raw = json.loads((output / "result.json").read_text())
        payload = ComputeResult.model_validate(raw).model_dump(by_alias=True)
    elif kind == "electrostatics":
        from moleculens.compute.electrostatics import run_electrostatics_computation

        result = run_electrostatics_computation(
            request["input"],
            int(p["charge"]),
            int(p["multiplicity"]),
            p["method"],
            p["gridSpacing"],
            p["probeRadius"],
            p["padding"],
            p["softeningEpsilon"],
            tuple(p["clampPercentiles"]),
            output,
        )
        from moleculens.api.schemas import ElectrostaticsMeta, ElectrostaticsResult

        meta = result.meta
        payload = ElectrostaticsResult(
            surface=result.surface,
            dipole=result.dipole,
            meta=ElectrostaticsMeta(
                chargeModel=meta["charge_model"],
                method=meta["method"],
                timingsMs=meta["timings_ms"],
                sdfHash=meta["sdf_hash"],
                molecularCharge=meta["molecular_charge"],
                multiplicity=meta["multiplicity"],
            ),
        ).model_dump(by_alias=True)
    elif kind == "conformer":
        from moleculens.compute.conformers import run_conformer_computation

        result = run_conformer_computation(
            request["input"],
            p["method"],
            p["opt"],
            int(p["maxAttempts"]),
            int(p["maxOptIters"]),
            p["addHs"],
            p["geomVersion"],
            output,
            int(p["seed"]),
        )
        from moleculens.api.schemas import ConformerMeta

        payload = {
            "sdf3d": (output / "structure.sdf").read_text(),
            "meta": ConformerMeta.model_validate(result.meta).model_dump(by_alias=True),
            "timingMs": result.meta["timings_ms"],
        }
    elif kind == "nomenclature":
        payload = _compute_nomenclature(
            request["input"],
            p["molblock"] or None,
            bool(p["verifyOpsin"]),
        )
        result = None
    elif kind == "protein_analyze":
        payload = _compute_protein_analyze(request["input"], p)
        result = None
    elif kind == "protein_qm_zoom_extract":
        payload = _compute_protein_qm_zoom_extract(request["input"], p)
        result = None
    elif kind == "protein_pockets":
        payload = _compute_protein_pockets(request["input"], p)
        result = None
    elif kind == "protein_electrostatics":
        payload = _compute_protein_electrostatics(request["input"], p)
        result = None
    elif kind == "protein_align":
        payload = _compute_protein_align(request["input"], p)
        result = None
    elif kind == "protein_mutate_preview":
        payload = _compute_protein_mutate_preview(request["input"], p)
        result = None
    elif kind == "protein_ribbon":
        payload = _compute_protein_ribbon(request["input"], p)
        result = None
    elif kind == "protein_story_resolve":
        payload = _compute_protein_story_resolve(request["input"], p)
        result = None
    else:
        raise ValueError("Unsupported operation")
    _json(output / "response.json", payload)
    return ["response.json"] + (result.artifact_files if result else [])


def _load_provenance(path: Path | None, kind: str) -> dict[str, str]:
    if path is not None:
        loaded = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(loaded, dict) and all(
            isinstance(k, str) and isinstance(v, str) for k, v in loaded.items()
        ):
            return loaded
        raise ValueError("Invalid provenance payload")
    return provenance(include_psi4=(kind == "orbital"))


def _execute_one(
    request_path: Path,
    output: Path,
    token: str,
    provenance_path: Path | None,
    *,
    allowed_kinds: frozenset[str] | None = None,
) -> None:
    start = time.monotonic()
    request = json.loads(request_path.read_text(encoding="utf-8"))
    if request["protocol"] != 1:
        raise ValueError("Unsupported adapter protocol")
    if allowed_kinds is not None and request["kind"] not in allowed_kinds:
        raise ValueError(f"Kind {request['kind']!r} not permitted in warm mode")
    if hashlib.sha256(request["input"].encode()).hexdigest() != request["inputSha256"]:
        raise ValueError("Input digest mismatch")
    try:
        names = compute(request, output)
        files = []
        for name in sorted(set(names)):
            if Path(name).name != name:
                raise ValueError("Artifact name must be a basename")
            data = (output / name).read_bytes()
            files.append(
                {"name": name, "size": len(data), "sha256": hashlib.sha256(data).hexdigest()}
            )
        _json(
            output / "manifest.json",
            {
                "protocol": 1,
                "kind": request["kind"],
                "key": request["key"],
                "token": token,
                "compatibility": request["compatibility"],
                "inputSha256": request["inputSha256"],
                "provenance": _load_provenance(provenance_path, request["kind"]),
                "files": files,
                "payload": "response.json",
                "elapsedMs": (time.monotonic() - start) * 1000,
            },
        )
    except Exception as exc:
        detail = getattr(exc, "detail", None)
        _json(
            output / "error.json",
            {
                "code": detail.get("code", "chemistry_failed")
                if isinstance(detail, dict)
                else "chemistry_failed",
                "httpStatus": getattr(exc, "status_code", 422),
                "message": (
                    str(detail.get("message", exc)) if isinstance(detail, dict) else str(exc)
                )[:1800],
            },
        )
        raise
    finally:
        if "psi4" in sys.modules:
            sys.modules["psi4"].core.clean()
            sys.modules["psi4"].core.clean_options()
        shutil.rmtree(output / "scratch", ignore_errors=True)


def _serve_stdio() -> None:
    # Reserve real fd 1 exclusively for newline-delimited protocol replies and
    # route all other stdout output (including C/native prints) to stderr.
    proto_fd = os.dup(1)
    os.dup2(2, 1)
    sys.stdout = sys.stderr
    proto_out = os.fdopen(proto_fd, "w", encoding="utf-8", buffering=1)
    orig_cwd = os.getcwd()
    try:
        for raw_line in sys.stdin:
            line = raw_line.strip()
            if not line:
                continue
            job = json.loads(line)
            request_path = Path(job["request"])
            output = Path(job["output"])
            token = str(job["token"])
            prov_raw = job.get("provenance") or ""
            provenance_path = Path(prov_raw) if prov_raw else None
            prev_tmp = os.environ.get("TMPDIR")
            os.environ["TMPDIR"] = str(output)
            tempfile.tempdir = str(output)
            try:
                os.chdir(output)
                _execute_one(
                    request_path,
                    output,
                    token,
                    provenance_path,
                    allowed_kinds=_WARM_ALLOWED_KINDS,
                )
                reply: dict[str, object] = {"ok": True}
            except Exception as exc:
                status = getattr(exc, "status_code", 500)
                reply = {
                    "ok": False,
                    "recycle": bool(status >= 500 or not isinstance(exc, _AdapterError)),
                    "error": str(exc)[:500],
                }
            finally:
                os.chdir(orig_cwd)
                if prev_tmp is None:
                    os.environ.pop("TMPDIR", None)
                else:
                    os.environ["TMPDIR"] = prev_tmp
                tempfile.tempdir = None
            proto_out.write(json.dumps(reply, separators=(",", ":")) + "\n")
            proto_out.flush()
    finally:
        proto_out.close()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", type=Path)
    parser.add_argument("--serve-stdio", action="store_true")
    parser.add_argument("--request", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--token")
    parser.add_argument("--provenance", type=Path)
    args = parser.parse_args()
    if args.probe:
        _json(args.probe, provenance(include_psi4=True))
        return
    if args.serve_stdio:
        _serve_stdio()
        return
    _execute_one(args.request, args.output, args.token, args.provenance)


if __name__ == "__main__":
    main()
