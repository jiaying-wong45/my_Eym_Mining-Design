"""Verify the workbench model and decision path with one frozen A00 query."""

import argparse
from pathlib import Path
import subprocess
import sys

from enzyme_miner.enzymind_experts import workbench_decision
from enzyme_miner.enzymind_prepared import CAGE_REQUEST, CAGE_RESULT, prepared_cage_scores, read_json
from enzyme_miner.enzymind_runtime import ModelIdentity, ModelProvider, validate_request
from enzyme_miner.sources import ROOT, digest, write_json


CONFIG = CAGE_REQUEST.parent / "enzymecage_a00_job.json"
VALIDATION = CAGE_REQUEST.parent.parent / "model_integration/enzymecage_workbench_validation.json"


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
        command = [sys.executable, "-u", str(ROOT / "tools/cci_job.py"), str(CONFIG),
                   "--monitor-page", str(monitor), "--wait-for-dispatch"]
        launch_code = subprocess.run(command, cwd=ROOT, check=False).returncode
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--monitor", required=True, type=Path)
    args = parser.parse_args()
    raise SystemExit(verify_cage(args.monitor.resolve()))


if __name__ == "__main__":
    main()
