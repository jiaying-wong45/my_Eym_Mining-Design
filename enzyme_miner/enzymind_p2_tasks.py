"""Background jobs for the opt-in kcat section, isolated from workbench rankings."""

import os
import subprocess
import sys
import time
from pathlib import Path
from uuid import uuid4

from tools.cci_job import lock

from .checkpoints import input_signature
from .enzymind_p2 import MODELS, P2, config_profiles, predict_p2, read
from .sources import ROOT, write_json
from .enzymind_p2_transport import LONG_ROOT
from .workbench_tasks import worker_is_running


def workspace():
    path = Path(os.environ.get("ENZYME_MINER_P2_OUTPUT", P2 / "workbench_live")).resolve()
    if not ((path.is_relative_to(P2.resolve()) and path!=P2.resolve()) or (path.is_relative_to(LONG_ROOT.resolve()) and path!=LONG_ROOT.resolve())):
        raise ValueError("Invalid P2 workspace")
    return path


def context(owner, task_id):
    return dict(
        namespace=input_signature(["p2", owner]),
        task_id=task_id,
        run_type="workbench",
        scenario=os.environ.get("ENZYME_MINER_P2_SCENARIO", ""),
    )


def directory(ctx, mining):
    key = input_signature([ctx, mining["run_id"], mining["reaction"].get("smiles")])
    return workspace() / "tasks" / key[:24]


def state(folder):
    path = folder / "status.json"
    value = read(path) if path.is_file() else {}
    if value.get("status") in ("starting", "running") and not worker_is_running(folder):
        if time.time() - value.get("started", 0) > 30:
            return {**value, "status": "interrupted", "notice": "上次进程已退出，可再次提交续跑。"}
    return value


def submit(mining, ctx, ids, models, target):
    folder = directory(ctx, mining)
    folder.mkdir(exist_ok=True, parents=True)
    ticket = uuid4().hex
    with lock(folder / "submit.lock"):
        if worker_is_running(folder) or state(folder).get("status") in ("starting", "running"):
            return
        selected = set(ids)
        fields = (
            "sequence_id",
            "sequence",
            "accession",
            "accessions",
            "coordinate_source",
            "alphafold",
            "identifiers",
            "structure_lookup",
        )
        rows = [{k: r[k] for k in fields if k in r} for r in mining["union"] if r["sequence_id"] in selected]
        if not selected or len(rows) != len(selected) or not models or not set(models) <= set(MODELS):
            raise ValueError("候选或模型选择无效")
        payload = dict(
            run_id=mining["run_id"],
            union=rows,
            p2_context=ctx,
            reaction={**mining["reaction"], "substrate_smiles": target},
        )
        request = dict(mining=payload, ids=ids, models=models)
        status = dict(status="starting", ticket=ticket, started=time.time())
        write_json(folder / ticket / "request.json", request)
        write_json(folder / "status.json", status)
        flags = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
        try:
            with (folder / ticket / "worker.log").open("ab") as log:
                subprocess.Popen(
                    [sys.executable, "-u", "-m", "enzyme_miner.enzymind_p2_tasks", folder.name, ticket],
                    cwd=ROOT,
                    stdin=subprocess.DEVNULL,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    creationflags=flags,
                    start_new_session=os.name != "nt",
                )
        except OSError as exc:
            write_json(folder / "status.json", {**status, "status": "interrupted", "notice": str(exc)})
            raise


def execute(folder, ticket):
    with lock(folder / "worker.lock"):
        path = folder / "status.json"
        info = read(path)
        if info["ticket"] != ticket or info["status"] != "starting":
            return
        try:
            data = read(folder / ticket / "request.json")
            mining = data["mining"]
            if directory(mining["p2_context"], mining) != folder:
                raise ValueError("任务标识不匹配")
            config = config_profiles()
            rows = []
            for model in data["models"]:
                write_json(path, {**info, "status": "running", "model": model})
                results = predict_p2(
                    mining, data["ids"], mining["reaction"], config, workspace(), models=[model]
                )
                rows.extend(results[model].values())
                write_json(folder / ticket / "results.json", dict(rows=rows, ticket=ticket))
            write_json(path, {**info, "status": "saved"})
        except Exception as exc:
            write_json(path, {**info, "status": "interrupted", "notice": str(exc)[:220]})
            raise


def history(folder):
    files = list(folder.glob("*/results.json"))
    return [read(p) for p in sorted(files, key=lambda p: p.stat().st_mtime_ns, reverse=True)]


if __name__ == "__main__":
    import re

    name, ticket = sys.argv[1:]
    if not re.fullmatch("[a-f0-9]{24}", name) or not re.fullmatch("[a-f0-9]{32}", ticket):
        raise ValueError("Invalid job identifier")
    execute(workspace() / "tasks" / name, ticket)
