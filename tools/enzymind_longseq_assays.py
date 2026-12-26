"""Native paired long-protein controls, no substrate invention or label input."""

import csv, os, hashlib, math
from pathlib import Path
from urllib.request import urlopen

from tools.enzymind_longseq_baseline import OUT
from enzyme_miner.enzymind_p2 import (
    MODELS,
    P2,
    config_profiles,
    map_answers,
    read,
    write_json,
    validated_coverage,
    model_key,
)
from enzyme_miner.checkpoints import input_signature
from enzyme_miner.enzymind_p2_structures import resolve, write_atomic
from enzyme_miner.enzymind_p2_transport import dispatch
from enzyme_miner.structures import AMINO_ACIDS

IDS = ("P49327", "P11154", "O08336", "P07702")


def experimental_data():
    default = P2 / "resources_v1/staging/EnzLoop/public_models/07_DEKP/training/kcat_dataset.csv"
    with Path(os.environ.get("ENZYME_MINER_ASSAY_TSV", default)).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def samples(out):
    data = experimental_data()
    root = out / "inputs"
    root.mkdir(parents=True, exist_ok=True)
    for acc in IDS:
        file = root / f"AF-{acc}-F1-model_v6.pdb"
        if not file.exists():
            with urlopen("https://alphafold.ebi.ac.uk/files/" + file.name, timeout=45) as response:
                write_atomic(file, response.read())
        seq = "".join(
            AMINO_ACIDS.get(line[17:20].strip(), "?")
            for line in file.read_text().splitlines()
            if line.startswith("ATOM") and line[12:16].strip() == "CA"
        )
        sid = hashlib.sha256(seq.encode()).hexdigest()
        row = dict(accession=acc, sequence_id=sid, sequence=seq)
        fields = resolve(row, out / "assays/structures", roots=[root], online=False)
        if fields["structure_status"] != "exact_chain":
            raise ValueError("Unmatched structure " + acc)
        pairs = dict.fromkeys(
            r["Smiles"]
            for r in data
            if r["UniprotID"] == acc and r["Sequence"] == seq and r["Type"] == "wildtype"
        )
        if not pairs:
            raise ValueError("No paired substrate " + acc)
        for smi in pairs:
            yield row, smi, fields


def evaluate(out, models=None):
    os.environ["ENZYME_MINER_EXCLUDE_AF3"] = "1"
    work = out / "assays"
    config = config_profiles()
    pool = list(samples(out))
    problems = []
    for model in models or MODELS:
        profile = {**config[model], "compare_windows": model == "UniKP"}
        for kind in ("batch", "legacy"):
            requests = []
            info = {}
            for row, smi, structure in pool:
                seq, sid = row["sequence"], row["sequence_id"]
                if model == "DEKP" and kind == "legacy" and len(seq) > 2510:
                    continue
                fields = structure if model == "DEKP" else {}
                key = input_signature(
                    [
                        "assay",
                        kind,
                        model_key(model, profile),
                        sid,
                        smi,
                        fields.get("structure_sha256"),
                        fields.get("chain"),
                    ]
                )
                requests.append(
                    dict(prediction_key=key, sequence=seq, sequence_id=sid, substrate_smiles=smi, **fields)
                )
                info[key] = dict(
                    prediction_key=key,
                    sequence_id=sid,
                    substrate_smiles=smi,
                    original_length=len(seq),
                    accession=row["accession"],
                    model=model,
                    version=profile["version"],
                    weight_source=profile["weight_source"],
                    run_type="assay",
                    scenario="measured",
                    task_id="assay-" + row["accession"],
                    structure_status=fields.get("structure_status"),
                    chain=fields.get("chain"),
                    structure_sha256=fields.get("structure_sha256"),
                )
            try:
                rows, meta = dispatch(work, model, profile, requests, kind=kind)
                mapped = map_answers(model, list(info), rows)
                traces = {r["prediction_key"]: r["residue_proof"] for r in rows}
                dest = work / (model + "_" + kind + ".json")
                old = read(dest) if dest.is_file() else {}
                for key, entry in info.items():
                    entry.update(
                        mapped[key],
                        calculation=meta["calculation"],
                        origin=meta["origin"],
                        source="receipt" if meta["reused"] else "live",
                    )
                    if meta["reused"] and old.get(key, {}).get("calculation") == meta["calculation"]:
                        entry["source"] = old[key]["source"]
                    if entry["status"] != "ok":
                        problems.append((model, kind, entry.get("reason")))
                    elif kind == "batch":
                        entry.update(
                            validated_coverage(
                                model, entry["sequence_id"], entry["original_length"], traces[key]
                            )
                        )
                write_json(dest, info)
                print(model, kind, len(info), meta["reused"], flush=True)
            except (ValueError, RuntimeError, OSError, KeyError) as e:
                print(model, kind, repr(e), flush=True)
                problems.append((model, kind, str(e)))
    return problems


def metrics(out, model):
    from scipy.stats import spearmanr

    folder = out / "assays"

    def pairs(kind):
        return {
            (r["sequence_id"], r["substrate_smiles"]): math.log10(r["kcat"])
            for r in read(folder / (model + "_" + kind + ".json")).values()
            if r["status"] == "ok"
        }

    new = pairs("batch")
    old = pairs("legacy")
    common = []
    for r in experimental_data():
        key = (hashlib.sha256(r["Sequence"].encode()).hexdigest(), r["Smiles"])
        if (
            r["UniprotID"] in IDS
            and r["Unit"] == "s^(-1)"
            and r["Type"] == "wildtype"
            and key in new
            and key in old
        ):
            common.append((float(r["Label"]), old[key], new[key]))

    def calculate(i):
        predicted = [r[i] for r in common]
        target = [r[0] for r in common]
        errors = [abs(p - y) for p, y in zip(predicted, target)]
        return (
            sum(errors) / len(errors),
            math.sqrt(sum(v * v for v in errors) / len(errors)),
            float(spearmanr(predicted, target).statistic),
        )

    if not common:
        return None
    return len(common), calculate(1), calculate(2)


if __name__ == "__main__":
    import sys

    errors = evaluate(OUT, sys.argv[1:])
    if errors:
        raise SystemExit(str(errors[:5]))
