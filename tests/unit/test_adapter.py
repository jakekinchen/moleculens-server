"""Tests for the Go-supervised Python chemistry adapter."""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

from moleculens.api.schemas import NomenclatureResponse


def _write_nomenclature_request(path: Path, smiles: str) -> dict:
    req = {
        "protocol": 1,
        "kind": "nomenclature",
        "compatibility": "openclatura-1",
        "input": smiles,
        "inputSha256": hashlib.sha256(smiles.encode()).hexdigest(),
        "params": {"molblock": "", "verifyOpsin": False},
        "fallback": "error",
        "key": "a" * 64,
    }
    path.write_text(json.dumps(req), encoding="utf-8")
    return req


def test_adapter_nomenclature_reuses_provenance_and_avoids_fastapi(tmp_path: Path) -> None:
    req_path = tmp_path / "request.json"
    _write_nomenclature_request(req_path, "CCO")
    prov_path = tmp_path / "provenance.json"
    expected_prov = {"build": "cached-build", "python": "3.11", "psi4": "1.11"}
    prov_path.write_text(json.dumps(expected_prov), encoding="utf-8")

    # Run inside a fresh interpreter and verify fastapi is never imported.
    code = f"""
import sys
from pathlib import Path
from moleculens.adapter.__main__ import _execute_one
_execute_one(Path({str(req_path)!r}), Path({str(tmp_path)!r}), "tok123", Path({str(prov_path)!r}))
assert "fastapi" not in sys.modules, "adapter unexpectedly imported fastapi"
assert "psi4" not in sys.modules, "nomenclature unexpectedly imported psi4"
"""
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout

    manifest = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["provenance"] == expected_prov

    payload = json.loads((tmp_path / "response.json").read_text(encoding="utf-8"))
    validated = NomenclatureResponse.model_validate(payload)
    assert validated.display_name == "ethanol"
    assert validated.experimental is True
    assert validated.source == "openclatura"


def test_adapter_serve_stdio_handles_nomenclature_and_rejects_orbital(tmp_path: Path) -> None:
    out1 = tmp_path / "job1"
    out2 = tmp_path / "job2"
    out1.mkdir()
    out2.mkdir()
    req1 = out1 / "request.json"
    _write_nomenclature_request(req1, "CCO")
    prov = tmp_path / "prov.json"
    prov.write_text(json.dumps({"build": "warm", "python": "3.11"}), encoding="utf-8")

    req2 = out2 / "request.json"
    req2.write_text(
        json.dumps(
            {
                "protocol": 1,
                "kind": "orbital",
                "compatibility": "psi4-2",
                "input": "x",
                "inputSha256": hashlib.sha256(b"x").hexdigest(),
                "params": {},
                "fallback": "error",
                "key": "b" * 64,
            }
        ),
        encoding="utf-8",
    )

    stdin_data = (
        json.dumps(
            {"request": str(req1), "output": str(out1), "token": "t1", "provenance": str(prov)}
        )
        + "\n"
        + json.dumps(
            {"request": str(req2), "output": str(out2), "token": "t2", "provenance": str(prov)}
        )
        + "\n"
    )
    proc = subprocess.run(
        [sys.executable, "-m", "moleculens.adapter", "--serve-stdio"],
        input=stdin_data,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    lines = [json.loads(line) for line in proc.stdout.strip().splitlines()]
    assert len(lines) == 2
    assert lines[0]["ok"] is True
    assert lines[1]["ok"] is False
    assert "not permitted in warm mode" in lines[1]["error"]
    assert (out1 / "manifest.json").exists()


def test_short_worker_imports_stay_isolated_from_web_db_and_skimage() -> None:
    code = """
import sys
from moleculens.api.schemas import ComputeResult, ConformerMeta, ElectrostaticsResult
from moleculens.compute.conformers import run_conformer_computation
from moleculens.compute.nomenclature import explain_nomenclature
forbidden = {"fastapi", "uvicorn", "sqlalchemy", "alembic", "skimage", "scipy", "psi4"}
leaked = sorted(mod for mod in forbidden if mod in sys.modules)
assert not leaked, f"unexpectedly imported modules: {leaked}"
"""
    proc = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
