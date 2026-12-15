"""Stream the pinned EzHit model over a frozen protein library."""

import argparse
from collections import deque
from contextlib import closing, contextmanager
import csv
import errno
import gc
import gzip
from hashlib import sha256
from importlib.metadata import version
from importlib.util import module_from_spec, spec_from_file_location
from enzyme_miner.compatibility.batching import batched
import json
import os
from pathlib import Path
import sqlite3
import sys
from time import perf_counter, sleep
from uuid import uuid4

from .compatibility.inputs import read_json
from .ezhit_full_store import ScoreStore
from .mining_library import verify_library
from .screening_assets import ASSETS, CHECKPOINTS, REVISIONS, verify_assets
from .sources import digest, write_json


MiB = 1024 * 1024
CPU_MEMORY_RESERVE = 512 * MiB
CPU_RETRY_RESERVE = 1024 * MiB
MEMORY_CHECK_INTERVAL = 5
MEMORY_RETRIES = 2


class MemoryWaitStopped(Exception):
    """The existing stop marker was set while waiting for CPU memory."""


@contextmanager
def exclusive(path):
    with path.open("a+b") as handle:
        if os.name == "nt":
            import msvcrt
            if handle.tell() == 0:
                handle.write(b"\0")
                handle.flush()
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def author_module(folder):
    sys.path.insert(0, str(folder))
    spec = spec_from_file_location("pinned_ezhit", folder / "predict.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def predictor(author, folder, queries, torch):
    """Capture each upstream model's logits during the unmodified ensemble call."""
    cpu = torch.device("cpu")
    models = author.load_models([str(folder / name) for name in CHECKPOINTS], device=cpu, dropout=0.0)
    smiles = [query["reaction_smiles"] for query in queries]
    drfp = author.make_drfp_features(smiles, standardize_smiles=True, uncharge=True, filter_charged_single_atom=True)
    reactant = author.make_reactant_morgan_features(smiles)

    @torch.inference_mode()
    def run(keys, embeddings):
        size = len(keys)
        captured = [[] for _ in models]

        def capture(values):
            def hook(_model, _input, result):
                logit = result[0]
                values.extend(zip(logit.detach().cpu().tolist(), logit.sigmoid().detach().cpu().tolist(), strict=True))
            return hook

        hooks = [model.register_forward_hook(capture(values)) for model, values in zip(models, captured, strict=True)]
        try:
            result = author.predict_ensemble(models, embeddings.repeat((len(queries), 1)),
                                             drfp.repeat_interleave(size, dim=0),
                                             reactant.repeat_interleave(size, dim=0), device=cpu)
        finally:
            for hook in hooks:
                hook.remove()
        output = {key: {} for key in keys}
        for slot, values in enumerate(result.itertuples(index=False, name=None)):
            query, index = divmod(slot, size)
            output[keys[index]][queries[query]["id"]] = {
                "ensemble": float(values[0]), "std": float(values[1]), "mi": float(values[2]),
                "members": {name: {"logit": captured[member][slot][0], "probability": captured[member][slot][1]}
                            for member, name in enumerate(CHECKPOINTS)}}
        return output

    return run


def memory_sample(psutil, torch, device):
    process, system = psutil.Process().memory_info(), psutil.virtual_memory()
    gpu = dict.fromkeys(("free", "total", "allocated", "reserved", "peak_reserved"))
    if device.type == "cuda":
        free, total = torch.cuda.mem_get_info(device)
        gpu = {"free": free, "total": total, "allocated": torch.cuda.memory_allocated(device),
               "reserved": torch.cuda.memory_reserved(device), "peak_reserved": torch.cuda.max_memory_reserved(device)}
    commit_free = windows_commit_available() if sys.platform == "win32" else None
    return {"rss": process.rss, "private": getattr(process, "private", None), "available_ram": system.available,
            "system_commit_free": commit_free, "gpu": gpu}


def cpu_memory_pressure(error):
    if isinstance(error, MemoryError):
        return True
    if isinstance(error, OSError) and (error.errno == errno.ENOMEM
                                      or getattr(error, "winerror", None) in (8, 14, 1450, 1455)):
        return True
    return any(term in str(error).casefold() for term in (
        "out of memory", "paging file", "cannot allocate memory", "can't allocate memory",
        "not enough memory", "insufficient memory", "memory allocation", "can't start new thread",
        "内存不足", "页面文件太小",
    ))


def cpu_headroom(psutil):
    available = psutil.virtual_memory().available
    commit_free = windows_commit_available() if sys.platform == "win32" else None
    return min(available, commit_free) if commit_free is not None else available


def wait_for_cpu_memory(output, headroom, report, step, *, minimum=CPU_MEMORY_RESERVE, retry=False):
    waited = False
    while True:
        if (output / "request_stop").exists():
            raise MemoryWaitStopped
        available = headroom()
        if available >= minimum and not retry:
            if waited:
                report(f"{step} · 继续运行")
            return
        message = f"等待内存释放 · {step} · 当前可用额度 {available // MiB:,} MiB，重试门槛 {minimum // MiB:,} MiB"
        report(message, waiting=True)
        if not waited:
            print(message, flush=True)
        waited = True
        retry = False
        sleep(MEMORY_CHECK_INTERVAL)


def cpu_step(operation, output, headroom, report, description):
    for retry in range(MEMORY_RETRIES + 1):
        minimum = CPU_RETRY_RESERVE if retry else CPU_MEMORY_RESERVE
        wait_for_cpu_memory(output, headroom, report, description, minimum=minimum, retry=bool(retry))
        try:
            return operation()
        except (MemoryError, OSError, RuntimeError, ValueError, ImportError) as error:
            if not cpu_memory_pressure(error) or retry == MEMORY_RETRIES:
                raise
        gc.collect()


def windows_commit_available():
    import ctypes

    class MemoryStatus(ctypes.Structure):
        _fields_ = [("length", ctypes.c_uint32), ("load", ctypes.c_uint32)] + [
            (name, ctypes.c_uint64) for name in ("physical", "physical_free", "commit", "commit_free",
                                                "virtual", "virtual_free", "reserved")]

    status = MemoryStatus(ctypes.sizeof(MemoryStatus))
    return status.commit_free if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)) else None


def attention_bytes(width):
    return 3 * 32 * width * width * 4 + width * 16384 * 4


def dynamic_batches(keys, proteins, max_tokens, memory, previous_limit=None, *, priority=()):
    """Pack similarly sized proteins by padded tokens and estimated eager attention memory."""
    pending = sorted(keys, key=lambda key: (-proteins[key]["length"], key))
    first = set(priority)
    long = deque(sorted((key for key in pending if proteins[key]["length"] > 1022),
                        key=lambda key: (key not in first, -proteins[key]["length"], key)))
    regular = deque(key for key in pending if proteins[key]["length"] <= 1022)
    number = 0
    while long or regular:
        snapshot = memory()
        free = snapshot["gpu"]["free"] if snapshot["gpu"]["free"] is not None else snapshot["available_ram"]
        commit = snapshot.get("system_commit_free") if snapshot["gpu"]["free"] is None else None
        usable = max(128 * MiB, min(free, commit) - 512 * MiB) if commit is not None else max(128 * MiB, free - 512 * MiB)
        budget = min(max_tokens, max(512, int(max_tokens * min(1, free / (2 * 1024 * MiB)))))
        if previous_limit is not None and previous_limit[0] is not None:
            budget = min(budget, previous_limit[0])
        number += 1
        if long and (long[0] in first or number % 8 == 1 or not regular):
            feasible = next((key for key in long if attention_bytes(proteins[key]["length"] + 1) <= usable), None)
            if feasible is not None or not regular:
                selected = feasible or long[0]
                long.remove(selected)
                yield [selected], int(budget)
                continue
        width = proteins[regular[0]]["length"] + 1
        size = max(1, min(16, budget // width, usable // attention_bytes(width)))
        yield [regular.popleft() for _ in range(min(size, len(regular)))], int(budget)


def table(path, fields, rows):
    temp = path.with_name("." + path.name + "." + uuid4().hex)
    try:
        with temp.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            writer.writerows(rows)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def read_library(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as handle:
            payload = handle.read()
        return verify_library(json.loads(payload)), sha256(payload).hexdigest()
    return verify_library(read_json(path)), digest(path)


def scoring_sequences(path):
    """Keep only the fields required for inference once the full manifest is verified."""
    manifest, library_hash = read_library(path)
    proteins = {
        key: {field: record[field] for field in ("accession", "sequence", "length")}
        for key, record in manifest["proteins"].items()
    }
    return proteins, manifest["complete"], library_hash


def export(output, store, proteins, queries, library_complete):
    rows = dict(store.score_rows())
    blocked = dict(store.db.execute("SELECT sequence, reason FROM failures"))
    legacy = store.db.execute("SELECT sequence, reaction, ensemble, std, source FROM legacy ORDER BY sequence,reaction")
    table(output / "legacy_fusion.tsv", ["sequence_sha256", "reaction", "probability", "std", "receipt_sha256"], legacy)
    table(output / "per_protein.tsv", ["sequence_sha256", "accession", "length", "status", "source_or_failure"],
          ((key, protein["accession"], protein["length"], "scored" if key in rows else "failed" if key in blocked else "pending",
            rows[key]["source"] if key in rows else blocked.get(key, "")) for key, protein in sorted(proteins.items())))
    table(output / "fusion.tsv", ["sequence_sha256", "accession", "reaction", "probability", "std", "mutual_information"],
          ((key, proteins[key]["accession"], query, score["ensemble"], score["std"], score["mi"])
           for key, row in rows.items() for query, score in row["scores"].items()))
    table(output / "checkpoints.tsv", ["sequence_sha256", "accession", "reaction", "checkpoint", "logit", "probability"],
          ((key, proteins[key]["accession"], query, name, member["logit"], member["probability"])
           for key, row in rows.items() for query, score in row["scores"].items() for name, member in score["members"].items()))
    attempts = [{"batch": batch, "started_unix": started, **json.loads(value)}
                for batch, started, value in store.db.execute("SELECT id, started, json FROM attempts ORDER BY id")]
    write_json(output / "batches.json", attempts)
    complete = library_complete and len(rows) == len(proteins)
    write_json(output / "status.json", {
        "status": "complete" if complete else "incomplete", "complete": complete, "database_complete": library_complete,
        "proteins": len(proteins), "full_length_scored": len(rows),
        "coverage": len(rows) / len(proteins) if proteins else 0, "pending": len(proteins) - len(rows) - len(blocked),
        "failed": len(blocked), "queries": queries, "checkpoints": list(CHECKPOINTS),
        "legacy_fusion_proteins": store.db.execute("SELECT count(DISTINCT sequence) FROM legacy").fetchone()[0],
        "checkpoint_rows": len(rows) * len(queries) * len(CHECKPOINTS),
        "attempts": len(attempts), "score_sources": {source: sum(row["source"] == source for row in rows.values())
                                                  for source in {row["source"] for row in rows.values()}},
        "config": read_json(output / "run_config.json"),
        "files_sha256": {name: digest(output / name) for name in ("fusion.tsv", "checkpoints.tsv", "per_protein.tsv",
                                                                  "legacy_fusion.tsv", "batches.json")}})
    print(f"EzHit full-length coverage {len(rows)}/{len(proteins)}; terminal failures {len(blocked)}", flush=True)


def seal_scores(output):
    """Seal a closed SQLite checkpoint for read-only channel reuse."""
    database = output / "scores.sqlite3"
    if database.with_name(database.name + "-wal").exists():
        raise ValueError("Close the scores database before creating its verification receipt")
    with closing(sqlite3.connect(database.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)) as reader:
        if reader.execute("PRAGMA integrity_check").fetchall() != [("ok",)]:
            raise ValueError("EzHit SQLite integrity check failed")
    from .mining_ezhit_cache import read_full_scores

    receipt = output / "resume_validation.json"
    write_json(receipt, {"sqlite_integrity_check": "ok", "sqlite_backup_sha256": digest(database)})
    try:
        read_full_scores(output, allow_incomplete=True)
    except (OSError, ValueError, KeyError, sqlite3.Error):
        receipt.unlink(missing_ok=True)
        raise


def progress(completed=None, total=None, *, message=None, waiting=False):
    if destination := os.environ.get("CCI_PROGRESS_FILE"):
        path = Path(destination)
        state = {"completed": completed, "total": total}
        if message:
            state["message"] = message
        if waiting:
            state["phase"] = "waiting_memory"
        write_json(path, state)


def score_batches(args, store, proteins, run_head, author, torch, psutil, library_complete):
    import threading
    from .ezhit_full_encoder import FullEncoder

    completed, invalid = store.completed()
    progress(len(completed), len(proteins))
    print(f"Validated completed records: {len(completed)}; corrupt records rescheduled: {len(invalid)}", flush=True)
    if args.recover_only:
        export(args.output, store, proteins, args.queries, library_complete)
        return
    device = torch.device(args.device)
    if device.type == "cuda" and not torch.cuda.is_available():
        raise ValueError("CUDA was requested, but this runtime has no CUDA device")
    memory = lambda: memory_sample(psutil, torch, device)
    result_sha = next(asset.sha256 for asset in ASSETS if asset.name == "prott5/pytorch_model.bin")
    remaining = proteins.keys() - completed
    if not remaining:
        export(args.output, store, proteins, args.queries, library_complete)
        return
    if (args.output / "request_stop").exists():
        print("A stop marker is present; startup validation finished.", flush=True)
        return
    def count_scores():
        return store.db.execute("SELECT count(*) FROM scores").fetchone()[0]

    def report(message, *, waiting=False):
        progress(count_scores(), len(proteins), message=message, waiting=waiting)

    def load_encoder():
        return FullEncoder(author, args.model, args.weight_cache or args.output / "fp32", result_sha, device)

    headroom = lambda: cpu_headroom(psutil)
    encoder = (cpu_step(load_encoder, args.output, headroom, report, "加载 EzHit 编码模型")
               if device.type == "cpu" else load_encoder())
    print(f"Native {device} FP32 encoder mapped {encoder.cache_receipt}", flush=True)
    previous_limit = [None]
    deferred = {}

    def attempt(keys, budget, *, defer_on_memory=True):
        before = memory()
        if device.type == "cuda":
            torch.cuda.reset_peak_memory_stats(device)
        peak = {"rss": before["rss"], "minimum_available_ram": before["available_ram"]}
        gate = threading.Event()

        def sample():
            while not gate.wait(0.25):
                process = psutil.Process().memory_info()
                peak["rss"] = max(peak["rss"], process.rss)
                peak["minimum_available_ram"] = min(peak["minimum_available_ram"], psutil.virtual_memory().available)

        detail = {"sequences": list(keys), "token_budget": budget, "padded_tokens": len(keys) *
                  (max(proteins[key]["length"] for key in keys) + 1), "memory_before": before}
        ticket = store.start_attempt(detail)
        monitor = threading.Thread(target=sample, daemon=True)
        started = perf_counter()
        error = None
        memory_error = False
        try:
            monitor.start()
            vectors = encoder.encode([proteins[key]["sequence"] for key in keys])
            scores = run_head(keys, vectors)
            store.save({key: {"encoded_length": proteins[key]["length"], "scores": pairs, "source": "native_full_fp32",
                              "device": str(device), "torch_runtime": str(torch.__version__)}
                        for key, pairs in scores.items()})
        except (MemoryError, RuntimeError, ValueError, OSError) as exc:
            error = f"{type(exc).__name__}: {exc}"
            memory_error = cpu_memory_pressure(exc)
        finally:
            gate.set()
            if monitor.ident is not None:
                monitor.join()
        elapsed = perf_counter() - started
        after = memory()
        peak["rss"] = max(peak["rss"], after["rss"])
        peak["minimum_available_ram"] = min(peak["minimum_available_ram"], after["available_ram"])
        isolated_error = memory_error or (error is not None and any(message in error.casefold() for message in (
            "memory", "paging file", "cannot allocate", "can't allocate", "token count", "nonfinite", "allocation")))
        if error is None:
            status, failure = "scored", None
        elif not isolated_error:
            status, failure = "aborted", None
        elif len(keys) > 1:
            status, failure = "split_retry", None
        elif memory_error and device.type == "cpu" and defer_on_memory:
            status, failure = "memory_deferred", None
            deferred[keys[0]] = budget
        else:
            status, failure = "failed_singleton", (keys[0], error)
        store.finish_attempt(ticket, {**detail, "status": status, "seconds": elapsed, "memory_after": after,
                                      "sampled_peak": peak, "error": error}, failure)
        progress(count_scores(), len(proteins))
        print(f"Batch {ticket} {status} aa-tokens={detail['padded_tokens']} at {elapsed:.2f}s"
              f" peak RSS={peak['rss'] / MiB:.1f} MiB", flush=True)
        if error is not None:
            if not isolated_error:
                raise RuntimeError(error)
            if failure:
                print(f"{proteins[keys[0]]['accession']} 未完成评分 · {error}", flush=True)
            gc.collect()
            if device.type == "cuda":
                torch.cuda.empty_cache()
            if len(keys) > 1:
                middle = len(keys) // 2
                lower = max(512, budget // 2)
                previous_limit[0] = lower
                attempt(keys[:middle], lower)
                attempt(keys[middle:], lower)
        return status

    try:
        historical = {row[0] for row in store.db.execute("SELECT DISTINCT sequence FROM legacy")}
        if device.type == "cuda":
            first = min(remaining, key=lambda key: (proteins[key]["length"], key))
            print("正在用一条候选验证 GPU 模型推理", flush=True)
            if attempt([first], min(512, args.max_tokens)) == "scored":
                remaining.remove(first)
        for index, (keys, budget) in enumerate(dynamic_batches(remaining, proteins, args.max_tokens, memory,
                                                                previous_limit, priority=historical), 1):
            attempt(keys, budget)
            if index % 10 == 0:
                export(args.output, store, proteins, args.queries, library_complete)
            if (args.output / "request_stop").exists():
                return
        for key, budget in tuple(deferred.items()):
            estimate = attention_bytes(proteins[key]["length"] + 1) + CPU_MEMORY_RESERVE
            minimum = min(2 * CPU_RETRY_RESERVE, max(CPU_RETRY_RESERVE, estimate))
            for retry in range(MEMORY_RETRIES):
                step = f"补算候选酶 {proteins[key]['accession']}"
                wait_for_cpu_memory(args.output, headroom, report, step, minimum=minimum, retry=bool(retry))
                if attempt([key], budget, defer_on_memory=retry + 1 < MEMORY_RETRIES) != "memory_deferred":
                    break
    finally:
        export(args.output, store, proteins, args.queries, library_complete)


def run(args):
    if args.max_tokens < 1 or args.threads < 1:
        raise ValueError("Threads and token budget must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    for dependencies in (args.model / "deps", args.dependencies):
        if dependencies.is_dir():
            sys.path.insert(0, str(dependencies.resolve()))
    import psutil

    def progress_startup(message, *, waiting=False):
        progress(message=message, waiting=waiting)

    def startup_step(operation, description):
        if args.device.split(":", 1)[0] == "cpu":
            return cpu_step(operation, args.output, lambda: cpu_headroom(psutil), progress_startup, description)
        return operation()

    def load_runtime():
        import torch
        import transformers

        return torch, transformers

    proteins, library_complete, library_hash = startup_step(lambda: scoring_sequences(args.library), "读取候选库")
    torch, transformers = startup_step(load_runtime, "加载推理运行环境")

    torch.set_num_threads(args.threads)
    torch.set_float32_matmul_precision("highest")
    if torch.cuda.is_available():
        torch.backends.cuda.matmul.allow_tf32 = False
    args.queries = read_json(args.query_file)
    if not args.queries or len({query["id"] for query in args.queries}) != len(args.queries):
        raise ValueError("EzHit requires uniquely identified, frozen reaction inputs")
    for query in args.queries:
        sides = query["reaction_smiles"].split(">>")
        if len(sides) != 2 or not all(sides):
            raise ValueError("EzHit scoring requires both sides of each reaction")
    verify_assets(args.model)
    contract = {"schema": 1, "library_sha256": library_hash, "queries": args.queries,
                "assets": {asset.name: asset.sha256 for asset in ASSETS}, "checkpoints": list(CHECKPOINTS),
                "precision": "float32", "encoder": "native_full_sequence_no_truncation",
                "reaction_features": {"standardize_smiles": True, "uncharge": True, "filter_charged_single_atom": True},
                "transformers": transformers.__version__, "torch": str(torch.__version__).split("+", 1)[0]}
    if getattr(args, "agent_contract", False):
        contract["feature_versions"] = {"recipe": "native_full_fp32_author_reaction_v1",
                                        "rdkit": version("rdkit"), "drfp": version("drfp")}
    with exclusive(args.output / "writer.lock"):
        write_json(args.output / "run_config.json", {**contract, "revisions": REVISIONS, "device": args.device,
                                                   "torch_runtime": str(torch.__version__), "threads": args.threads,
                                                   "initial_token_budget": args.max_tokens})
        store = ScoreStore(args.output / "scores.sqlite3", contract, {key: item["length"] for key, item in proteins.items()})
        try:
            store.mark_interrupted()
            if args.reuse_full is not None:
                from .mining_ezhit_cache import read_full_scores

                known, inputs, receipt = read_full_scores(args.reuse_full)
                if inputs != {query["id"]: query["reaction_smiles"] for query in args.queries}:
                    raise ValueError("The verified source run used different target reaction inputs")
                if args.agent_contract:
                    source_config = read_json(args.reuse_full / "status.json")["config"]
                    for field in ("feature_versions", "transformers", "torch", "device"):
                        wanted = args.device if field == "device" else contract[field]
                        if source_config.get(field) != wanted:
                            raise ValueError(f"The verified source run used a different {field}")
                completed, _ = store.completed()
                compatible = sorted(key for key in known.keys() & proteins.keys()
                                    if known[key]["encoded_length"] == proteins[key]["length"])
                for keys in batched((key for key in compatible if key not in completed), 256):
                    store.save({key: {**known[key], "reused_full_score_database_sha256": receipt["database_sha256"]}
                                for key in keys})
                write_json(args.output / "cross_library_reuse.json", {
                    "source": receipt, "matching_complete_sequences": len(compatible),
                    "new_inserts": len(set(compatible) - completed), "target_library_sha256": library_hash})
            def prepare_score_head():
                author = author_module(args.model)
                return author, predictor(author, args.model, args.queries, torch)

            author, run_head = startup_step(prepare_score_head, "加载 EzHit 评分模型")
            if args.legacy is not None:
                from transformers import T5Tokenizer

                from .ezhit_full_legacy import recover

                tokenizer = T5Tokenizer.from_pretrained(args.model / "prott5", do_lower_case=False, local_files_only=True)
                count = recover(author, tokenizer, proteins, args.queries, args.legacy_python or Path(sys.executable),
                                args.legacy, store, run_head,
                                {"output": args.output, "old_predictor": Path(__file__).with_name("ezhit_worker.py")})
                print(f"Verified {count} legacy full-length scores against reloaded cache", flush=True)
            export(args.output, store, proteins, args.queries, library_complete)
            score_batches(args, store, proteins, run_head, author, torch, psutil, library_complete)
        finally:
            store.close()
        if args.seal:
            seal_scores(args.output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("library", "query-file", "model", "output", "dependencies"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--legacy", type=Path)
    parser.add_argument("--legacy-python", type=Path)
    parser.add_argument("--reuse-full", type=Path)
    parser.add_argument("--weight-cache", type=Path)
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--threads", type=int, default=6)
    parser.add_argument("--max-tokens", type=int, default=1600)
    parser.add_argument("--recover-only", action="store_true")
    parser.add_argument("--seal", action="store_true", help="Verify the closed SQLite bundle for read-only retrieval.")
    parser.add_argument("--agent-contract", action="store_true", help="Record managed reaction feature versions.")
    try:
        run(parser.parse_args())
    except MemoryWaitStopped:
        print("收到停止请求；已完成的评分将在续跑时复用。", flush=True)


if __name__ == "__main__":
    main()
