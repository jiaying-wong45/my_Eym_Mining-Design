"""Verify the workbench model and decision path with one frozen A00 query."""

import argparse
from pathlib import Path
import subprocess
import sys

from enzyme_miner.enzymind_experts import workbench_decision
from enzyme_miner.enzymind_prepared import (
    CAGE_REQUEST, CAGE_RESULT, CATPRED_REQUEST, CATPRED_RESULT, prepared_cage_scores, read_json,
)
from enzyme_miner.enzymind_runtime import ModelIdentity, ModelProvider, validate_request
from enzyme_miner.sources import ROOT, digest, write_json


CONFIG = CAGE_REQUEST.parent / "enzymecage_a00_job.json"
VALIDATION = CAGE_REQUEST.parent.parent / "model_integration/enzymecage_workbench_validation.json"
CATPRED_VALIDATION = VALIDATION.with_name("catpred_workbench_validation.json")


def launch(manifest, monitor):
    command = [sys.executable, "-u", str(ROOT / "tools/cci_job.py"), str(manifest),
               "--monitor-page", str(monitor), "--wait-for-dispatch"]
    return subprocess.run(command, cwd=ROOT, check=False).returncode


def verify_cage(monitor):
    original = validate_request(read_json(CAGE_REQUEST))
    identity = ModelIdentity(**original["model"])
    response = CAGE_RESULT / "response.json"
    had_result = response.is_file()
    mining = {"reaction": original["reaction"], "union": original["candidates"],
              "channels": {}, "structure_review": {}}
    launch_code = None

    def run_worker(request):
        nonlocal launch_code
        if request != original:
            raise ValueError("The native acceptance task uses one exact frozen A00 request")
        launch_code = launch(CONFIG, monitor)
        prepared_cage_scores(CAGE_REQUEST, CAGE_RESULT)
        output = read_json(response)
        if had_result:
            output["source"] = "archive"
        return output

    provider = ModelProvider(identity, run_worker, source="archive" if had_result else "live")
    decision = workbench_decision(mining, CAGE_RESULT / "no_legacy_scores.json", k=2,
                                  model_providers={identity.name: provider})
    evidence = decision["model_evidence"][identity.name]
    if evidence["successful_predictions"] != len(original["candidates"]) or not decision["rankings"]["V6"]:
        raise SystemExit("EnzymeCAGE did not return all expected A00 scores through the main workbench decision path")
    native_receipt = CAGE_RESULT / "receipt.json"
    receipt = {"dataset": "A00", "query": "cellobiose_hydrolysis", "split": "development",
               "entry_point": "enzyme_miner.enzymind_experts.workbench_decision",
               "request_id": original["request_id"], "model": original["model"],
               "native_response_sha256": digest(response), "native_receipt_sha256": digest(native_receipt),
               "launcher_exit_code": launch_code, "evidence": evidence, "decision": decision}
    previous = read_json(VALIDATION) if VALIDATION.is_file() else {}
    verified_live = (previous.get("request_id") == receipt["request_id"] and
                     previous.get("native_response_sha256") == receipt["native_response_sha256"] and
                     previous.get("native_receipt_sha256") == receipt["native_receipt_sha256"] and
                     previous.get("evidence", {}).get("source") == "live")
    if not had_result or not verified_live:
        write_json(VALIDATION, receipt)
    print(f"Verified workbench EnzymeCAGE scores: {evidence['successful_predictions']}/{len(original['candidates'])}", flush=True)
    return launch_code or 0


def prepare_catpred_job():
    from tools.enzymind_catpred_worker import CHECKPOINT_SHA, PROTEIN_NAME, fixture_for, request_for, verify_file

    stage = ROOT / "tmp/enzymind_catpred_stage"
    data = ROOT / "tmp/enzymind_catpred_a00"
    fixture_path = data / "fixture.json"
    fixture = read_json(fixture_path)
    if fixture != fixture_for(fixture["sequence"]):
        raise ValueError("CatPred fixture changed")
    source = stage / "source/CatPred-1.0.1"
    checkpoint = stage / "kcat-seed0-model0.pt"
    verify_file(checkpoint, CHECKPOINT_SHA)
    embedding = data / f"{PROTEIN_NAME}.pt"
    embedding_receipt = data / "archive_embedding_receipt.json"
    manifest = data / "cci_job.json"

    def relative(path):
        return path.relative_to(ROOT).as_posix()

    output = relative(CATPRED_RESULT)
    common = ["-u", "-m", "tools.enzymind_catpred_worker", "run", "--fixture", relative(fixture_path),
              "--source", relative(source), "--checkpoint", relative(checkpoint), "--embedding", relative(embedding),
              "--embedding-receipt", relative(embedding_receipt), "--out", output]
    remote_root = "/data/L202500764/EnzLoop"
    if not manifest.is_file():
        files = [ROOT / "tools/enzymind_catpred_worker.py", fixture_path, checkpoint, embedding, embedding_receipt,
                 source / "predict.py", *sorted((source / "catpred").rglob("*.py"))]
        write_json(manifest, {"inputs": [relative(path) for path in files], "output": output,
                             "remote": [f"{remote_root}/benchmark/table2/envs/enzymecage/bin/python", *common, "--device", "cuda",
                                        "--dependency-overlay", f"{remote_root}/enzymind-runtime/catpred/deps"],
                             "local": [sys.executable, *common, "--device", "cpu"],
                             "publish": {"directory": output, "files": ["receipt.json", "response.json"]}})

    return manifest, validate_request(request_for(fixture))


def verify_catpred(monitor):
    from tools.enzymind_catpred_worker import CHECKPOINT_SHA, SAMPLE, SEQUENCE_SHA

    native_receipt = CATPRED_RESULT / "receipt.json"
    response = CATPRED_RESULT / "response.json"
    had_result = native_receipt.is_file() and response.is_file()
    if had_result:
        manifest, original = None, validate_request(read_json(CATPRED_REQUEST))
    else:
        manifest, original = prepare_catpred_job()
    identity = ModelIdentity(**original["model"])
    mining = {"reaction": original["reaction"], "union": original["candidates"],
              "channels": {}, "structure_review": {}}
    launch_code = None

    def run_worker(request):
        nonlocal launch_code
        if request != original:
            raise ValueError("CatPred smoke expects one exact A00 candidate and substrate")
        if manifest is not None:
            launch_code = launch(manifest, monitor)
        result = read_json(native_receipt)
        if (result.get("sample_id") != SAMPLE or result.get("sequence_sha256") != SEQUENCE_SHA or
                result.get("checkpoint_sha256") != CHECKPOINT_SHA or result.get("endpoint") != "kcat" or
                result.get("unit") != identity.unit or result.get("native_inference_executed") is not True or
                result.get("request_id") != original["request_id"] or result.get("response_sha256") != digest(response)):
            raise ValueError("The native CatPred result does not match the frozen acceptance task")
        output = read_json(response)
        if had_result:
            output["source"] = "archive"
        return output

    provider = ModelProvider(identity, run_worker, source="archive" if had_result else "live")
    decision = workbench_decision(mining, CATPRED_RESULT / "no_legacy_scores.json", k=1,
                                  model_providers={identity.name: provider})
    evidence = decision["model_evidence"][identity.name]
    if evidence["successful_predictions"] != 1:
        raise SystemExit("CatPred did not return the expected A00 kcat prediction through the workbench decision path")
    if not had_result or not CATPRED_VALIDATION.exists():
        write_json(CATPRED_VALIDATION, {"dataset": "A00", "query": "cellobiose_hydrolysis",
                                        "split": "development", "entry_point": "workbench_decision",
                                        "request_id": original["request_id"], "model": original["model"],
                                        "native_receipt_sha256": digest(native_receipt),
                                        "launcher_exit_code": launch_code, "evidence": evidence,
                                        "ranking_scope": "One score verifies ingestion. The policy needs at least two distinct scores per model to rank.",
                                        "decision": decision})
    print("Verified workbench CatPred kcat scores: 1/1", flush=True)
    return launch_code or 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--monitor", required=True, type=Path)
    parser.add_argument("--model", choices=("enzymecage", "catpred"), default="enzymecage")
    args = parser.parse_args()
    verify = verify_cage if args.model == "enzymecage" else verify_catpred
    raise SystemExit(verify(args.monitor.resolve()))


if __name__ == "__main__":
    main()
