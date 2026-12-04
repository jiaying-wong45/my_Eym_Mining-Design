"""Run the managed CLI, API and structure review against the verified local cellobiose snapshots."""

import asyncio
import csv
import json
import sqlite3
import subprocess
import sys
from importlib.metadata import version
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from . import activity
from .agent import PredictionMaterialsRequired, execute, finish_prediction_review
from .api import app
from .prediction_materials import structure_material
from .sources import ROOT, digest, write_json


REACTION = "RHEA:30680"
SPECIES = "Cellulomonas fimi"
OUT = ROOT / "results" / "ismb2027_screening"


def verify_result(result):
    step, = result["steps"]
    coverage = step["query_rows"]
    prediction = step["performance_prediction"]
    rows = result["candidate_pool"][step["id"]]
    assert coverage["retrieval_complete"] and coverage["ncbi_search_complete"]
    assert len(rows) == prediction["complete_scores"] == 21
    assert len(step["candidates"]) == min(result["limit"], len(rows))
    assert all({"kcat", "tm", "solubility"} <= row["performance"].keys() for row in rows)
    chemistry = prediction["activity_context"]["reactants"]
    assert all(row["chemical_structure"]["parser"] == "RDKit" for row in chemistry)
    assert prediction["activity_context"]["substrate"] == ".".join(row["smiles"] for row in chemistry)
    assert any(row["chemical_structure"]["stereochemistry_specified"] > 0 for row in chemistry)
    return {"candidate_count": len(rows), "output_candidates": len(step["candidates"]),
            "uniprot_complete": coverage["retrieval_complete"], "ncbi_complete": coverage["ncbi_search_complete"],
            "model_coverage": prediction["model_coverage"], "structure_evidence": chemistry}


async def research():
    payload = json.dumps({"request": REACTION, "species": SPECIES, "limit": 5, "exploratory_models": True}).encode()
    responses = []

    async def receive():
        return {"type": "http.request", "body": payload}

    async def send(message):
        responses.append(message)

    await app({"type": "http", "method": "POST", "scheme": "http", "path": "/research", "query_string": b"",
               "headers": [], "server": ("localhost", 8765), "client": ("127.0.0.1", 1234),
               "root_path": ""}, receive, send)
    assert responses[0]["status"] == 200, responses
    return verify_result(json.loads(responses[1]["body"]))


def verify_supplement():
    cellobiose = activity.chemical_record(17057, False)
    snapshot = activity.chebi_snapshot
    # Simulate one missing provider structure, keeping retrieval and predictions real.
    with patch.object(activity, "chebi_snapshot", side_effect=lambda cid, sync: None if cid == 17057 else snapshot(cid, sync)):
        try:
            execute(REACTION, limit=5, species=SPECIES, exploratory_models=True, require_prediction_review=True,
                    sync_literature=False, skip_literature=True)
        except PredictionMaterialsRequired as pending:
            request, = [row for row in pending.requests if row["metric"] == "kcat"]
            issue, = request["structures"]
            supplement = structure_material(cellobiose["smiles"], cellobiose["source"], issue, False)
            resumed = finish_prediction_review(
                pending.checkpoint, structures={request["step"]: {str(issue["position"]): supplement}},
            )
        else:
            raise AssertionError("The missing reactant should pause prediction")
    verify_result(resumed)
    assert any(event["tool"] == "supplement_prediction" for event in resumed["tool_trace"])
    r = [structure_material(smiles, "stereo control", {"name": "lactic acid"}, False)["chemical_structure"]
         for smiles in ("C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O", "CC(O)C(=O)O")]
    assert r[0]["canonical_smiles"] != r[1]["canonical_smiles"] and r[2]["stereochemistry_unspecified"] == 1
    return {"missing_chemical_provider_response": "simulated", "complete_scores_after_resume": 21,
            "supplied_structure": supplement["chemical_structure"], "stereo_controls": r}


def workbench():
    from streamlit.testing.v1 import AppTest

    with TemporaryDirectory(prefix="agent-history-") as tmp, patch(
        "enzyme_miner.history.HISTORY_DB", Path(tmp) / "history.sqlite3"
    ):
        ui = AppTest.from_file(str(ROOT / "app.py"), default_timeout=90).run()
        ui.selectbox(key="task_species").select("其他").run()
        ui.text_input(key="task_custom_species").set_value(SPECIES)
        ui.text_area(key="task_request").set_value(REACTION)
        ui.checkbox(key="task_sync").set_value(False)
        next(button for button in ui.button if button.label == "运行分析").click().run()
        assert not ui.exception and not ui.error, (list(ui.exception), [error.value for error in ui.error])
        result = verify_result(ui.session_state["mining_result"])
        assert any(button.key == "combination_1_all" for button in ui.button)
        return {**result, "result_view_rendered": True, "history_database": "temporary"}


def main():
    from drfp import DrfpEncoder

    target = OUT / "dependency_runtime_cli.local"
    receipt = Path(sys.prefix) / ".requirements.sha256"
    before = receipt.stat().st_mtime_ns
    cli = subprocess.run([sys.executable, ROOT / "run_agent.py", "cli", REACTION, "--species", SPECIES,
                          "--top", "5", "--exploratory-models", "--out", target], cwd=ROOT, check=True)
    assert receipt.stat().st_mtime_ns == before
    output = target / "rhea_30680"
    raw = json.loads((output / "result.json").read_bytes())
    result = verify_result(raw)
    with (output / "candidates.csv").open(encoding="utf-8-sig", newline="") as handle:
        assert len(list(csv.DictReader(handle))) == 5
    with sqlite3.connect(output / "evidence.sqlite") as db:
        assert db.execute("select count(*) from candidates").fetchone()[0] == 5
    checkpoint = raw["steps"][0]["query_rows"]["ncbi_evidence_file"]
    manifest = json.loads((target / "data_manifest.json").read_bytes())
    assert any(source["file"] == checkpoint and source["verified"] for source in manifest["sources"])
    exports = {name: digest(output / name) for name in ("result.json", "candidates.csv", "candidates.fasta", "evidence.sqlite")}
    exports["analysis_report.md"] = digest(target / "analysis_report.md")
    api = asyncio.run(research())
    supplement = verify_supplement()
    fingerprint, = DrfpEncoder.encode(["CCO>>CC=O"], n_folded_length=2048)
    assert fingerprint.shape == (2048,) and fingerprint.any()
    web = workbench()
    write_json(OUT / "dependency_runtime_e2e.json", {
        "reaction": REACTION, "species": SPECIES, "provider_access": "verified local snapshots",
        "reused_managed_environment": True, "preparation_only_pysmiles_installed": find_spec("pysmiles") is not None,
        "dependencies": {key: version(key) for key in ("rdkit", "drfp", "streamlit", "numpy", "scikit-learn")},
        "cli": {**result, "returncode": cli.returncode, "exports_sha256": exports}, "api_research": api,
        "supplement": supplement, "streamlit": web,
        "drfp": {"folded_length": len(fingerprint), "nonzero": int(fingerprint.sum())},
    })
    print("Managed CLI, API, compound review, Streamlit result view and DRFP checks passed.", flush=True)


if __name__ == "__main__":
    main()
