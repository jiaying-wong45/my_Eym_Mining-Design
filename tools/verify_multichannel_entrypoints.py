"""Verify the real ASGI, Streamlit and CLI results against the EzHit archive."""

import argparse
import asyncio
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from enzyme_miner.sources import ROOT, write_json


REACTIONS = {
    "30680": ("纤维二糖水解", ["cellobiose", "H2O"], ["D-glucose", "D-glucose"]),
    "58149": ("乙酸乙酯水解", ["ethyl acetate", "H2O"], ["ethanol", "acetate"]),
    "14202": ("D-来苏糖异构化", ["D-lyxose"], ["D-xylulose"]),
    "10441": ("D-葡糖酸-1,5-内酯水解", ["D-glucono-1,5-lactone", "H2O"], ["D-gluconate", "H(+)"]),
}


async def via_api(rhea="58149"):
    from enzyme_miner.api import app

    _, left, right = REACTIONS[rhea]
    body = json.dumps({"substrates": left, "products": right, "sync": False, "workflow": "multichannel"}).encode()
    messages = []

    async def receive():
        return {"type": "http.request", "body": body, "more_body": False}

    async def send(message):
        messages.append(message)

    await app({"type": "http", "method": "POST", "scheme": "http", "path": "/research", "query_string": b"",
               "headers": [], "server": ("localhost", 8765), "client": ("127.0.0.1", 1234), "root_path": ""},
              receive, send)
    result = json.loads(messages[1]["body"])
    if messages[0]["status"] != 200:
        raise ValueError(result)
    return result


def via_web(rhea="58149"):
    from streamlit.testing.v1 import AppTest

    with TemporaryDirectory() as folder, patch("enzyme_miner.history.HISTORY_DB", Path(folder) / "history.sqlite3"):
        page = AppTest.from_file(str(ROOT / "app.py"), default_timeout=300).run()
        page.text_area(key="task_request").set_value(REACTIONS[rhea][0])
        next(control for control in page.button if control.label == "运行分析").click().run()
    if page.exception or page.error:
        raise ValueError([element.value for element in [*page.exception, *page.error]])
    if not any("候选并集" in item.value for item in page.subheader) or len(page.dataframe) < 2:
        raise ValueError("The Streamlit result page did not render the channel and candidate tables")
    return page.session_state["mining_result"]


def receipt(result, entrypoint, rhea="58149"):
    mining = result["multichannel"]
    channels = mining["channels"]
    ezhit = channels["ezhit"]
    if (result["workflow"] != "multichannel" or mining["reaction"]["rhea_direction"] != rhea or
            ezhit.get("evaluated") != 14072 or ezhit.get("prediction_reused") != 14072 or
            ezhit.get("prediction_executed") or len(ezhit["score_provenance"]["checkpoints"]) != 5 or
            not mining["complete"] or len(channels) != 4):
        raise ValueError({"entrypoint": entrypoint, "complete": mining["complete"],
                          "channels": {key: channel["status"] for key, channel in channels.items()}})
    return {"entrypoint": entrypoint, "complete": mining["complete"], "reaction": mining["reaction"],
            "run_id": mining["run_id"], "artifact_directory": mining["artifact_directory"],
            "channels": {name: {field: row.get(field) for field in ("status", "candidate_count", "candidate_sha256",
                         "evaluated", "prediction_reused", "prediction_executed")} for name, row in channels.items()},
            "union_count": mining["union_count"], "union_with_provenance": sum(
                bool(row.get("source_records") and row.get("channel_evidence")) for row in mining["union"])}


def new_cci_receipt(result, bundle):
    from enzyme_miner.compatibility.inputs import read_json
    from enzyme_miner.ezhit_full_worker import read_library
    from enzyme_miner.mining_ezhit_cache import read_full_scores
    from enzyme_miner.multichannel import MULTI_LIBRARY
    from enzyme_miner.screening_assets import CHECKPOINTS

    mining = result["multichannel"]
    ezhit = mining["channels"]["ezhit"]
    status = read_json(bundle / "status.json")
    query = ezhit["reaction_input"]
    library, library_sha = read_library(MULTI_LIBRARY)
    rows, queries, provenance = read_full_scores(bundle)
    if (not mining["complete"] or status["score_sources"].get("native_full_fp32") != len(rows) or
            status["config"]["device"] != "cuda:0" or len(rows) != ezhit["evaluated"] or
            queries != {query["id"]: query["reaction_smiles"]} or provenance["source_library_sha256"] != library_sha or
            rows.keys() != library["proteins"].keys() or not provenance["feature_versions"] or
            any(row["encoded_length"] != library["proteins"][key]["length"] or row.get("device") != "cuda:0"
                for key, row in rows.items())):
        raise ValueError("The generated EzHit archive is inconsistent with the new-reaction run")
    return {"entrypoint": "cli", "complete": True, "run_id": mining["run_id"], "reaction": mining["reaction"],
            "channels": {name: {field: row.get(field) for field in ("status", "candidate_count", "candidate_sha256")}
                         for name, row in mining["channels"].items()}, "union_count": mining["union_count"],
            "ezhit": {"scored": len(rows), "missing": status["pending"], "failed": status["failed"],
                      "replayed_from_cache": ezhit["prediction_reused"],
                      "checkpoints_per_protein": len(CHECKPOINTS), "checkpoint_outputs": len(rows) * len(CHECKPOINTS),
                      "model_device": status["config"]["device"], "provenance": provenance}}


def expanded_receipt(result, entrypoint, rhea):
    from enzyme_miner.benchmarks import fingerprint
    from enzyme_miner.mining_frozen import CURRENT_SHA256

    mining = result["multichannel"]
    channels = mining["channels"]
    ezhit = channels["ezhit"]
    scan = channels["homology"].get("tools", {}).get("hmmer", {})
    similarity = channels["reaction_similarity"]
    if (not mining["complete"] or mining["reaction"]["rhea_direction"] != rhea or len(channels) != 4 or
            any(row.get("database", {}).get("sha256") != CURRENT_SHA256 for row in channels.values()) or
            not scan.get("cached_full_scan") or scan["profiles"] != 53275 or scan["sequences_scanned"] != 18050 or
            similarity.get("source_coverage", {}).get("fingerprinted_masters") != 13125 or
            ezhit.get("evaluated") != 18050 or ezhit.get("unevaluated") != 0 or
            len(ezhit["score_provenance"]["checkpoints"]) != 5):
        raise ValueError({"entrypoint": entrypoint, "reaction": mining["reaction"],
                          "states": {key: (row["status"], row.get("error")) for key, row in channels.items()}})
    if any(row["sequence_id"] != fingerprint(row["sequence"]) or row["pfam_full_scan_status"] not in {"hit", "no_hits"}
           for row in mining["union"]):
        raise ValueError("Union contains an invalid sequence or a missing full-Pfam receipt")
    fields = ("status", "candidate_count", "candidate_sha256", "database", "elapsed_seconds", "candidate_file", "status_file",
              "exclusive_candidates", "additional_vs_annotation", "evaluated", "historical_reused", "expansion_scored",
              "prediction_reused", "predictions_computed_this_run", "index_reactions", "error")
    return {"entrypoint": entrypoint, "complete": True, "run_id": mining["run_id"],
            "reaction": mining["reaction"], "artifact_directory": mining["artifact_directory"],
            "channels": {key: {field: row[field] for field in fields if field in row} for key, row in channels.items()},
            "union_count": mining["union_count"], "similar_reactions": len(similarity["matched_reactions"]),
            "pfam_profiles": scan["profiles"], "pfam_domain_rows": scan["domains"],
            "union_with_domains": sum(bool(row["pfam_full_domains"]) for row in mining["union"]),
            "ezhit_provenance": ezhit["score_provenance"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entrypoint", choices=("web", "api", "cli", "cci-new"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--result", type=Path, help="CLI result.json to verify")
    parser.add_argument("--scores", type=Path, help="Completed score bundle for cci-new")
    parser.add_argument("--rhea", choices=REACTIONS, default="58149")
    parser.add_argument("--expanded", action="store_true")
    args = parser.parse_args()
    if args.entrypoint in {"cli", "cci-new"}:
        if not args.result:
            parser.error("Pass the CLI result.json using --result")
        result = json.loads(args.result.read_text(encoding="utf-8"))
    else:
        result = via_web(args.rhea) if args.entrypoint == "web" else asyncio.run(via_api(args.rhea))
    if args.entrypoint == "cci-new" and not args.scores:
        parser.error("Pass the verified CCI score bundle using --scores")
    if args.entrypoint == "cci-new":
        checked = new_cci_receipt(result, args.scores)
    elif args.expanded:
        checked = expanded_receipt(result, args.entrypoint, args.rhea)
    else:
        checked = receipt(result, args.entrypoint, args.rhea)
    write_json(args.output, checked)
    print(json.dumps({"entrypoint": checked["entrypoint"], "status": checked["complete"],
                      "union": checked["union_count"]}), flush=True)


if __name__ == "__main__":
    main()
