"""Score only the previously frozen five benign sugar-phosphatase tasks on CCI."""

import gzip
import json
from pathlib import Path
from zipfile import ZipFile

from enzyme_miner.ezhit_remote import configured_profile, run_cci
from enzyme_miner.sources import ROOT, write_json


WORK = ROOT / "data/agent_multichannel/expansion/phase3-assay-a02-sugar-panel"
ROOT_OUT = ROOT / "results/phase3_ablation_final"


def prepare():
    with ZipFile(ROOT_OUT / "testset_audit/测试集.zip") as archive:
        name = "A02_Phosphatase/project_reproduction/huang2015_screening.local.json"
        panel = json.loads(archive.read(name))
    proteins = {item["sequence_sha256"]: {"accession": item["accession"], "length": len(item["sequence"]),
                 "sequence_id": item["sequence_sha256"], "sequence": item["sequence"], "records": [{"accession": item["accession"],
                 "source": "PNAS supplementary datasets S1/S2", "family": item["family"]}]} for item in panel["proteins"]}
    library = {"schema": 1, "complete": True, "accessions": len(proteins), "excluded": [], "proteins": proteins,
               "source": {"release": "huang2015 fixed retrospective panel", "complete": True, "total": len(proteins)}}
    queries = [{"id": task["id"], "reaction_smiles": task["reaction_smiles"]} for task in panel["queries"]]
    WORK.mkdir(parents=True, exist_ok=True)
    archive = WORK / "protein_library.json.gz"
    archive.write_bytes(gzip.compress(json.dumps(library, sort_keys=True, separators=(",", ":")).encode(), mtime=0))
    query_path = WORK / "reactions.json"
    write_json(query_path, queries)
    return archive, query_path


def main():
    from tools.cci_job import render_monitor

    profile = configured_profile()
    if not profile:
        raise ValueError("No authorized CCI profile")
    library, queries = prepare()
    view = ROOT_OUT / "a02_cci_monitor.html"
    render_monitor(view, "正在准备 A02 固定实验面板评分")

    def report(*args, **fields):
        if link := fields.get("url"):
            render_monitor(view, "正在 CCI 运行 A02 固定面板", detail=link)
            print(link, flush=True)

    code, _, _ = run_cci(profile, WORK, library, queries, WORK / "inference.log", report)
    raise SystemExit(code)


if __name__ == "__main__":
    main()
