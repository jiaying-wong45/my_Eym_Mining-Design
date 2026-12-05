"""Verify the real ASGI, Streamlit and CLI results against the EzHit archive."""

import argparse
import asyncio
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from enzyme_miner.sources import ROOT, write_json


async def via_api():
    from enzyme_miner.api import app

    body = json.dumps({"substrates": ["ethyl acetate", "H2O"], "products": ["ethanol", "acetate"],
                       "sync": True}).encode()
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


def via_web():
    from streamlit.testing.v1 import AppTest

    with TemporaryDirectory() as folder, patch("enzyme_miner.history.HISTORY_DB", Path(folder) / "history.sqlite3"):
        page = AppTest.from_file(str(ROOT / "app.py"), default_timeout=300).run()
        page.text_area(key="task_request").set_value("乙酸乙酯水解")
        next(control for control in page.button if control.label == "运行分析").click().run()
    if page.exception or page.error:
        raise ValueError([element.value for element in [*page.exception, *page.error]])
    if not any("候选并集" in item.value for item in page.subheader) or len(page.dataframe) < 2:
        raise ValueError("The Streamlit result page did not render the channel and candidate tables")
    return page.session_state["mining_result"]


def receipt(result, entrypoint):
    mining = result["multichannel"]
    channels = mining["channels"]
    ezhit = channels["ezhit"]
    if (result["workflow"] != "multichannel" or mining["reaction"]["rhea_direction"] != "58149" or
            ezhit.get("evaluated") != 14072 or ezhit.get("prediction_reused") != 14072 or
            ezhit.get("prediction_executed") or len(ezhit["score_provenance"]["checkpoints"]) != 5 or
            not mining["complete"] or len(channels) != 4):
        raise ValueError({"entrypoint": entrypoint, "complete": mining["complete"],
                          "channels": {key: channel["status"] for key, channel in channels.items()}})
    return {"entrypoint": entrypoint, "complete": mining["complete"], "reaction": mining["reaction"],
            "run_id": mining["run_id"], "artifact_directory": mining["artifact_directory"],
            "channels": {name: {field: row.get(field) for field in ("status", "candidate_count", "candidate_sha256",
                         "evaluated", "prediction_reused", "prediction_executed")} for name, row in channels.items()},
            "union_count": mining["union_count"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("entrypoint", choices=("web", "api", "cli"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--result", type=Path, help="CLI result.json to verify")
    args = parser.parse_args()
    if args.entrypoint == "cli":
        if not args.result:
            parser.error("Pass the CLI result.json using --result")
        result = json.loads(args.result.read_text(encoding="utf-8"))
    else:
        result = via_web() if args.entrypoint == "web" else asyncio.run(via_api())
    checked = receipt(result, args.entrypoint)
    write_json(args.output, checked)
    print(json.dumps({"entrypoint": checked["entrypoint"], "status": checked["complete"],
                      "union": checked["union_count"]}), flush=True)


if __name__ == "__main__":
    main()
