"""Inputs and paired evaluation for the prespecified long-sequence experiment."""
import csv
import hashlib
import io
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median
import urllib.request
from zipfile import BadZipFile, ZipFile

import numpy as np

from enzyme_miner.long_sequence import fragment_id, valid_protein_sequence
from enzyme_miner.sources import ROOT, digest, solubility_jobs, stability_jobs


def resources(out):
    data = out / "data"
    data.mkdir(exist_ok=True, parents=True)
    files = {}
    sources = {filename: urls for filename, urls, _ in [*stability_jobs(), *solubility_jobs()]}
    for name in ("soluprot_data.zip", "nesg.zip"):
        sources[name] = ["https://loschmidt.chemi.muni.cz/soluprot/?f=" + name]
    for name, urls in sources.items():
        path = data / name
        prior = ROOT / "data/raw" / name
        if not path.exists() and prior.is_file():
            path = prior
        if not path.exists():
            for url in urls:
                try:
                    body = urllib.request.urlopen(url, timeout=45).read()
                    if name.endswith(".zip"):
                        with ZipFile(io.BytesIO(body)) as archive:
                            archive.namelist()
                    elif b"," not in body[:256] or b"<html" in body[:512].lower():
                        raise ValueError("not a CSV")
                    path.write_bytes(body)
                    break
                except (OSError, ValueError, BadZipFile) as error:
                    print(name, type(error).__name__, flush=True)
        if path.is_file():
            files[name] = path
    return files


def labels(out):
    files = resources(out)
    info = {"sha256": {name: digest(p) for name, p in files.items()}}
    selected = []
    def rows(name):
        with files[name].open(encoding="utf-8-sig", newline="") as stream:
            yield from csv.DictReader(stream)
    for model, training, tests, seq_key in [
            ("TmProt", "train_promelt_seq.csv", ["test_promelt_seq.csv","FIREPROT.csv"], "sequence"),
            ("NetSolP", "PSI_Biology_solubility_trainset.csv", ["NESG_testset.csv"], "fasta")]:
        if training not in files:
            info[model] = "missing training file"
            continue
        exclude = {fragment_id(r[seq_key].strip().upper()) for r in rows(training)}
        for test in tests:
            if test not in files:
                continue
            all_seqs, long_ids, groups, sequences = set(), set(), defaultdict(list), {}
            stats = Counter()
            for r in rows(test):
                seq = r[seq_key].strip().upper()
                if not valid_protein_sequence(seq) or ("Length" in r and len(seq) != int(r["Length"])):
                    continue
                sid = fragment_id(seq)
                stats["rows"] += 1
                if model=="NetSolP":
                    stats["positive" if int(r["solubility"]) else "negative"] += 1
                all_seqs.add(sid)
                stats["max"] = max(stats["max"], len(seq))
                if len(seq) <= 1022:
                    continue
                stats["long_rows"] += 1
                long_ids.add(sid)
                if sid in exclude:
                    continue
                label = float(r["Tm" if model == "TmProt" else "solubility"])
                if not math.isfinite(label) or (model=="NetSolP" and label not in (0,1)):
                    continue
                condition = r.get("Method") or Path(test).stem
                groups[sid, condition].append((label, r.get("ProteinID") or r.get("sid")))
                sequences[sid] = seq
            for (sid, condition), entries in groups.items():
                values, names = zip(*entries)
                if model == "NetSolP" and len(set(values)) != 1:
                    stats["conflict"] += 1
                    continue
                selected.append(dict(dataset=Path(test).stem, condition=condition, model=model,
                                     sample_id="|".join(sorted(set(names))), sequence_id=sid,
                                     sequence=sequences[sid], label=median(values)))
            info[test] = dict(stats, unique=len(all_seqs), long=len(long_ids), train_overlap=len(long_ids & exclude),
                              included=len(set(sequences)-exclude) - stats["conflict"])
    # SoluProt TargetTrack classes were inferred from production milestones. Keep
    # counts for provenance, never use these proxy labels as measured solubility.
    for file, stems in [("soluprot_data.zip", ["soluprot_data/test_set", "soluprot_data/training_set"]),
                        ("nesg.zip", ["nesg"])]:
        if file not in files:
            continue
        with ZipFile(files[file]) as archive:
            for stem in stems:
                records = archive.read(stem+".fasta").decode().split(">")[1:]
                lengths = {v.splitlines()[0].split()[0]:len("".join(v.splitlines()[1:])) for v in records}
                lines = list(csv.reader(io.StringIO(archive.read(stem+".csv").decode())))[1:]
                kinds = Counter(r[1] for r in lines if lengths[r[0]] > 1022)
                info[stem] = {"rows":len(lengths), "max":max(lengths.values()), "long":sum(kinds.values()), "classes":dict(kinds)}
    return selected, info


def evaluate(model, observed, scores, reference, *, seed=20261225):
    from scipy.stats import spearmanr
    from sklearn.metrics import average_precision_score, roc_auc_score
    y, p, base = [np.asarray(a, dtype=float) for a in (observed, scores, reference)]
    if y.ndim != 1 or not (y.shape == p.shape == base.shape) or not np.isfinite([y,p,base]).all():
        raise ValueError("unaligned or invalid observations")
    n = len(y)
    result = dict(n=n)
    if not n:
        return result
    if model == "TmProt":
        loss, alt = np.abs(y-p), np.abs(y-base)
        result.update(mae=float(loss.mean()), rmse=float(np.sqrt(np.mean((p-y)**2))),
                      scc=float(spearmanr(y,p).statistic) if len(set(y)) > 1 and len(set(p)) > 1 else None)
    elif model == "NetSolP":
        if not set(y) <= {0,1} or np.any((p<0)|(p>1)|(base<0)|(base>1)):
            raise ValueError("invalid solubility")
        loss, alt = (p-y)**2, (base-y)**2
        result.update(pos=int(y.sum()), neg=n-int(y.sum()), brier=float(loss.mean()))
        if len(set(y)) > 1:
            result.update(auroc=float(roc_auc_score(y,p)), ap=float(average_precision_score(y,p)))
    else:
        raise ValueError(model)
    delta = loss-alt
    result["delta"] = float(delta.mean())
    if n > 1:
        rng = np.random.default_rng(seed)
        paired = rng.choice(delta, size=(4000, n)).mean(axis=1)
        result["ci"] = np.quantile(paired,[.025,.975]).tolist()
    return result
