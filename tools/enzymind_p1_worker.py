"""Thin transport for the published TmProt and NetSolP CLIs. No ranking code."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def write(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf8")
    tmp.replace(path)


def parse_output(model, path, ids):
    tm = model == "TmProt"
    key, column = ("ID", "Predicted Tm [°C]") if tm else ("sid", "predicted_solubility")
    values = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t" if tm else ",")
        if not {key, column} <= set(reader.fieldnames or []):
            raise ValueError("Unexpected official prediction columns")
        for row in reader:
            label = row[key]
            if label not in ids or label in values:
                raise ValueError("Unknown or repeated sequence identifier")
            seq = ids[label]["sequence"]
            if not tm and row.get("fasta") != seq[:1022]:
                raise ValueError("NetSolP sequence does not match its ID")
            score = float(row[column])
            if not math.isfinite(score) or (not tm and not 0 <= score <= 1):
                raise ValueError("Invalid value for the published endpoint")
            values[label] = score
    return values


def run_cli(model, root, folder, ids, env, threads):
    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / "input.fasta"
    fasta.write_text("".join(f">{label}\n{r['sequence']}\n" for label, r in ids.items()), encoding="ascii")
    if model == "TmProt":
        cwd, output = root, folder / "input.csv"
        command = [str(root / "package/bin/tmprot"), "--input", str(fasta), "--outdir", str(folder), "--no-cache"]
        if os.name == "nt":
            command[:1] = [sys.executable, "-m", "tmprot.cli"]
    else:
        cwd, output = root / "ns", folder / "output.csv"
        command = [sys.executable, "predict.py", "--FASTA_PATH", str(fasta), "--OUTPUT_PATH", str(output),
                   "--MODEL_TYPE", "ESM12", "--PREDICTION_TYPE", "S", "--NUM_THREADS", str(threads)]
    with (folder / "author.log").open("w", encoding="utf8") as log:
        subprocess.run(command, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    return parse_output(model, output, ids)


def compare_author(model, reference, actual):
    """Validate independent CLI executions, never round values during parsing."""
    if not reference.keys() <= actual.keys():
        raise ValueError("Missing author comparison ID")
    errors = {label: abs(value - actual[label]) for label, value in reference.items()}
    # ESM12 ONNX outputs tensor(float). Independent GPU runs can differ in the
    # last bit before the author's sigmoid and five-fold mean. Tm TSV is exact.
    if any(error > (2**-23 if model == "NetSolP" else 0) for error in errors.values()):
        raise ValueError("Prediction differs from independent author run")
    return errors


def execute(request, root, out, device):
    name, rows = request["model"], request["rows"]
    if name not in ("TmProt", "NetSolP") or not rows:
        raise ValueError("Invalid P1 request")
    env = dict(os.environ, HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", PYTHONDONTWRITEBYTECODE="1",
               PYTHONUTF8="1", PYTHONNOUSERSITE="1", CUDA_VISIBLE_DEVICES="0" if device == "cuda" else "")
    env["PYTHONPATH"] = os.pathsep.join(str(root / key) for key in ("package", "deps"))
    ids = {f"p{n:04d}": row for n, row in enumerate(rows, 1)}
    if len({row["sequence_id"] for row in rows}) != len(rows):
        raise ValueError("Duplicate full sequence")
    for row in rows:
        if hashlib.sha256(row["sequence"].encode("ascii")).hexdigest() != row["sequence_id"]:
            raise ValueError("Sequence mismatch")
    write(out / "ids.json", {key: row["sequence_id"] for key, row in ids.items()})
    for filename, expected in request["assets"].items():
        if sha(root / filename) != expected:
            raise ValueError(f"Asset mismatch: {filename}")
    def progress(n, label):
        print(name, n, len(rows), label, flush=True)
        if path := os.environ.get("CCI_PROGRESS_FILE"):
            write(Path(path), {"completed": n, "total": len(rows), "message": name + " " + label})

    progress(0, "Checking official CLI")
    tm = name == "TmProt"
    cli = ([str(root / "package/bin/tmprot")] if os.name != "nt" else [sys.executable, "-m", "tmprot.cli"]) if tm else [sys.executable, "ns/predict.py"]
    with (out / "help.txt").open("w", encoding="utf8") as stream:
        subprocess.run([*cli, "--help"], env=env, cwd=root, stdout=stream, stderr=subprocess.STDOUT, check=True)
    check = """import torch,sys
print(torch.__version__,torch.cuda.device_count())
if sys.argv[1]=='cuda': assert torch.cuda.device_count()==1
if sys.argv[2]=='TmProt':
 from transformers import AutoTokenizer
 from importlib.metadata import version
 assert version('tmprot')=='1.0.0'
 t=AutoTokenizer.from_pretrained('facebook/esm2_t33_650M_UR50D',local_files_only=True)
 assert t.num_special_tokens_to_add()==2 and t.truncation_side=='right'
 import json
 for row in json.load(open(sys.argv[3]))['rows']:
  s=row['sequence']
  ids=t(s,truncation=True,max_length=1024)['input_ids']
  assert ids==t(s[:1022])['input_ids'] and len(ids)-2==min(len(s),1022)
else:
 import onnxruntime as ort
 print(ort.get_available_providers())
 if sys.argv[1]=='cuda': assert 'CUDAExecutionProvider' in ort.get_available_providers()
"""
    subprocess.run([sys.executable, "-c", check, device, name, str(out.parent / "request.json")],
                   cwd=root, env=env, check=True)
    threads = request["threads"]
    probes = {}
    if request["compare"]:
        pair = dict(list(ids.items())[:2])
        if len(pair) != 2:
            raise ValueError("Official comparison requires two distinct inputs")
        probes = run_cli(name, root, out / "direct", pair, env, threads)
        if set(probes) != set(pair):
            raise ValueError("Missing direct prediction")
        progress(0, "Comparing adapter")
        via = run_cli(name, root, out / "adapter", dict(reversed(pair.items())), env, threads)
        reverse_errors = compare_author(name, probes, via)
    values = {}
    size = request["batch_size"]
    for i in range(0, len(ids), size):
        batch = dict(list(ids.items())[i:i+size])
        values.update(run_cli(name, root, out / f"batch_{i:04d}", batch, env, threads))
        progress(i + len(batch), "Batch complete")
    if probes:
        batch_errors = compare_author(name, probes, values)
        write(out / "comparison.json", {"author": probes, "reversed_adapter": via,
              "reversed_abs_difference": reverse_errors, "batch_abs_difference": batch_errors})
    results = {r["sequence_id"]: ({"status": "ok", "score": values[key], "input_length": min(1022, len(r["sequence"]))}
               if key in values else {"status": "no_output"}) for key, r in ids.items()}
    return {"model": name, "scope": request["scope"], "device": device, "compared": len(probes), "results": results}


def main():
    parser = argparse.ArgumentParser()
    for key in ("request", "root", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--device", choices=("cpu", "cuda"), required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    request = json.loads(args.request.read_text(encoding="utf8"))
    try:
        result = execute(request, args.root.resolve(), out, args.device)
    except Exception as error:
        for log in sorted(out.glob("*/author.log")):
            print(log.name, log.read_text(encoding="utf8", errors="replace")[-1500:], flush=True)
        print(type(error).__name__, str(error), flush=True)
        raise
    write(out / "predictions.json", result)
    write(out / "status.json", {"complete": True, "files_sha256": {"predictions.json": sha(out / "predictions.json")}})


if __name__ == "__main__":
    main()
