"""Train and evaluate reproducible baselines for separate measured endpoints."""

import argparse
import csv
import hashlib
import math
import warnings
import unicodedata
from functools import lru_cache
from pathlib import Path
from pickle import UnpicklingError
from time import perf_counter

import joblib
import numpy as np
from scipy.stats import pearsonr, spearmanr
from sklearn.ensemble import ExtraTreesClassifier, ExtraTreesRegressor
from sklearn.feature_extraction import FeatureHasher
from sklearn.metrics import (
    average_precision_score, brier_score_loss, mean_absolute_error,
    root_mean_squared_error, roc_auc_score,
)
from sklearn.model_selection import GroupShuffleSplit

from .activity import activity_missing_message
from .benchmarks import BENCHMARKS, fingerprint
from .long_sequence import residue_batches, valid_protein_sequence
from .pipeline import measurement_sequence_ok, read_json
from .sources import RAW, ROOT, digest, write_json

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
DIPEPTIDE_FEATURES = 48
DEFAULT_ESM = "facebook/esm2_t6_8M_UR50D"
EXCLUDED_HT_ACCESSIONS = {"B6HVC6"}
ECOLI_EXPRESSION_HOST = "Escherichia coli"
AUTO_SOLUBILITY_MODEL = object()
COMPOSITION_TRAINING_RANGES = read_json(Path(__file__).with_name("composition_training_ranges.json"), {})


def numeric(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


def csv_rows(path):
    if not path.exists() or not path.with_name(path.name + ".meta.json").exists():
        return []
    provenance = read_json(path.with_name(path.name + ".meta.json"))
    if provenance["sha256"] != digest(path):
        raise ValueError(f"{path.name} 文件校验值不符。")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def field(row, *names):
    indexed = {str(key).strip().lower(): value for key, value in row.items()}
    return next((indexed[key] for key in names if indexed.get(key) not in (None, "")), None)


def measurements(name, kind, excluded):
    specimens = {}
    for row in csv_rows(RAW / name):
        sequence = (field(row, "sequence", "seq", "protein_sequence", "fasta") or "").upper().strip()
        accession = field(row, "uniprot", "proteinid", "accession") or ""
        if not measurement_sequence_ok(sequence, max_length=3000) or fingerprint(sequence) in excluded or accession in EXCLUDED_HT_ACCESSIONS:
            continue
        group = field(row, "sequence_40cluster", "cluster#", "partition") or fingerprint(sequence)
        conditions = []
        substrate = ""
        if kind == "kcat":
            value = numeric(field(row, "log10_value", "log10kcat_max", "log10kcat_mean"))
            substrate = field(row, "reactant_smiles", "substrate_smiles", "smiles") or ""
            conditions = [numeric(field(row, "temperature")), numeric(field(row, "ph"))]
            if not substrate:
                continue
        elif kind == "tm":
            value = numeric(field(row, "tm", "melting_temperature", "temperature"))
        else:
            value = numeric(field(
                row, "solubility", "solublility|0=insoluble|1=soluble",
                "solubility|0=insoluble|1=soluble", "soluble", "target", "label",
            ))
            if value not in {0, 1}:
                continue
        if value is None:
            continue
        key = (sequence, substrate, tuple(conditions))
        record = specimens.setdefault(key, {
            "sequence": sequence, "value": [], "group": group, "substrate": substrate,
            "conditions": conditions, "accession": accession, "file": name,
        })
        record["value"].append(value)
    return [
        {**row, "value": float(np.median(row["value"]))}
        for row in specimens.values() if kind != "solubility" or len(set(row["value"])) == 1
    ]


def group_split(rows, seed=2026):
    group = [row["group"] for row in rows]
    if len(set(group)) < 5:
        raise ValueError("独立的记录组少于五个，无法划分训练和测试。")
    a, b = next(GroupShuffleSplit(test_size=0.2, random_state=seed).split(rows, groups=group))
    return [rows[index] for index in a], [rows[index] for index in b]


def partition(kind):
    references = read_json(BENCHMARKS / "references.json", {})
    held = {
        reference["sha256"] for case in references.values() for items in case.values()
        for reference in items if reference.get("sha256")
    }
    if kind == "kcat":
        full = measurements("kcat.csv", kind, held)
        if full:
            test = measurements("kcat_ood40.csv", kind, held)
            if test:
                groups = {row["group"] for row in test}
                return [row for row in full if row["group"] not in groups], test, "CatPred 作者 40% 子集留出并移除冲突簇"
            return *group_split(full), "CatPred 40% 序列聚类分组"
        sample = measurements("kcat_ood80.csv", kind, held)
        return *group_split(sample), "CatPred 80% 子集内按 40% 序列簇重新划分，探索性"
    if kind == "tm":
        train = measurements("train_promelt_seq.csv", kind, held)
        test = measurements("test_promelt_seq.csv", kind, held)
        if train and test:
            return train, test, "TmProt 作者 ProMelt 25% 最大序列一致性划分"
        sample = measurements("FIREPROT.csv", kind, held)
        return *group_split(sample), "作者 FireProt 小样本按精确序列划分，探索性"
    train = measurements("PSI_Biology_solubility_trainset.csv", kind, held)
    test = measurements("NESG_testset.csv", kind, held)
    if not train or not test:
        raise ValueError("可溶表达训练表或独立测试表没有可用记录。")
    return train, test, "NetSolP 作者 PSI Biology 训练及独立 NESG 测试集"


def composition(sequence):
    n = len(sequence)
    counts = [sequence.count(letter) / n for letter in ALPHABET]
    return [math.log1p(n), *counts]


def ngrams(sequence, lengths):
    return [
        f"{n}:{sequence[index:index+n]}"
        for n in lengths for index in range(len(sequence) - n + 1)
    ]


def esm_embeddings(sequences, model_name, device):
    import torch
    from transformers import AutoTokenizer, EsmModel

    unique = list(dict.fromkeys(sequences))
    capped = sum(len(sequence) > 1022 for sequence in unique)
    if capped:
        warnings.warn(f"Legacy ESM2 training uses a 1022-residue prefix for {capped} unique sequences.",
                      RuntimeWarning, stacklevel=2)
    embedder = EsmModel.from_pretrained(model_name, use_safetensors=True).eval().to(device)
    tokenizer = AutoTokenizer.from_pretrained(model_name)
    output = {}
    with torch.inference_mode():
        for start in range(0, len(unique), 8):
            batch = unique[start:start+8]
            inputs = tokenizer(
                batch, return_tensors="pt", return_special_tokens_mask=True, padding=True,
                truncation=True, max_length=1024,
            )
            mask = inputs.pop("special_tokens_mask").to(device) == 0
            inputs = inputs.to(device)
            keep = (mask & inputs.attention_mask.bool()).unsqueeze(-1)
            hidden = embedder(**inputs).last_hidden_state
            features = (hidden * keep).sum(1) / keep.sum(1).clamp(min=1)
            output.update(zip(batch, features.detach().cpu().numpy(), strict=True))
    return np.stack([output[sequence] for sequence in sequences])


def feature_matrix(rows, kind, encoder="composition", esm_model=DEFAULT_ESM, device="cpu"):
    sequences = [row["sequence"] for row in rows]
    sequence_hash = FeatureHasher(n_features=DIPEPTIDE_FEATURES, input_type="string", alternate_sign=False)
    dipeptides = sequence_hash.transform(ngrams(sequence, (2,)) for sequence in sequences).toarray()
    lengths = np.array([max(1, len(sequence) - 1) for sequence in sequences])
    blocks = [np.array([composition(sequence) for sequence in sequences]), dipeptides / lengths[:, None]]
    if encoder == "esm2":
        blocks.append(esm_embeddings(sequences, esm_model, device))
    if kind == "kcat":
        chemicals = FeatureHasher(n_features=72, input_type="string", alternate_sign=False)
        encoded = chemicals.transform(ngrams(row["substrate"], (2, 3)) for row in rows).toarray()
        scale = np.maximum(1, encoded.sum(axis=1, keepdims=True))
        conditions = [
            [*[(value or 0.0) for value in row["conditions"]], *[value is not None for value in row["conditions"]]]
            for row in rows
        ]
        blocks.extend([encoded / scale, np.array(conditions, dtype=float)])
    return np.concatenate(blocks, axis=1).astype(np.float32)


def regression_metrics(observed, predicted):
    compare = np.ptp(observed) > 0 and np.ptp(predicted) > 0
    return {
        "mae": float(mean_absolute_error(observed, predicted)),
        "rmse": float(root_mean_squared_error(observed, predicted)),
        "pearson": float(pearsonr(observed, predicted).statistic) if compare else None,
        "spearman": float(spearmanr(observed, predicted).statistic) if compare else None,
    }


def classification_metrics(observed, probabilities):
    return {
        "auroc": float(roc_auc_score(observed, probabilities)),
        "auprc": float(average_precision_score(observed, probabilities)),
        "brier": float(brier_score_loss(observed, probabilities)),
    }


def train(kind, out, encoder, esm_model, device):
    train_all, test, grouping = partition(kind)
    test_sequences = {row["sequence"] for row in test}
    train_all = [row for row in train_all if row["sequence"] not in test_sequences]
    if len(train_all) < 25 or len(test) < 10:
        raise ValueError(f"{kind} 可用的独立数据不足。")
    train_rows, validation = group_split(train_all, seed=2027)
    parameters = dict(n_estimators=80, min_samples_leaf=3, max_features=0.72, n_jobs=4, random_state=2026)
    model = ExtraTreesClassifier(**parameters) if kind == "solubility" else ExtraTreesRegressor(**parameters)
    features = feature_matrix(train_rows + validation + test, kind, encoder, esm_model, device)
    validation_start = len(train_rows)
    test_start = validation_start + len(validation)
    target = np.array([row["value"] for row in train_rows])
    valid_values = np.array([row["value"] for row in validation])
    test_values = np.array([row["value"] for row in test])
    model.fit(features[:validation_start], target)
    if kind == "solubility":
        predicted = model.predict_proba(features[test_start:])[:, 1]
        metrics = classification_metrics(test_values, predicted)
        baseline = classification_metrics(test_values, np.full(len(test), target.mean()))
        residual90 = None
    else:
        predicted = model.predict(features[test_start:])
        metrics = regression_metrics(test_values, predicted)
        baseline = regression_metrics(test_values, np.full(len(test), np.median(target)))
        residual90 = float(np.quantile(np.abs(valid_values - model.predict(features[validation_start:test_start])), 0.90))
        metrics["validation_interval_test_coverage"] = float(np.mean(np.abs(test_values - predicted) <= residual90))
    out.mkdir(parents=True, exist_ok=True)
    joblib.dump(model, out / "model.joblib")
    names = {
        "kcat": "log10(kcat / s⁻¹)",
        "tm": "熔解温度 Tm（°C）",
        "solubility": "E. coli 可溶表达",
    }
    card = {
        "target": names[kind], "kind": kind, "architecture": type(model).__name__,
        "grouping": grouping, "encoder": encoder, "esm_model": esm_model if encoder == "esm2" else None,
        "n_train": len(train_rows), "n_validation": len(validation), "n_test": len(test),
        "sources": {name: digest(RAW / name) for name in sorted({row["file"] for row in (*train_rows, *validation, *test)})},
        "test_overlap_exact_sequences": 0, "metrics": metrics, "constant_baseline": baseline,
        "artifact_sha256": digest(out / "model.joblib"),
        "validation_absolute_residual_p90": residual90,
        "case_sequence_exclusion": "剔除已有指纹的文献构建体及已知 PhlA ID，野生型近邻和来源论文隔离尚未覆盖全部标签",
        "use": "公开数据的探索性基线，未做案例条件和家族域校准",
    }
    if kind == "solubility":
        card["expression_host"] = ECOLI_EXPRESSION_HOST
    write_json(out / "metrics.json", card)
    with (out / "test_predictions.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sequence_sha256", "accession", "group", "observed", "prediction"])
        writer.writerows(
            [fingerprint(row["sequence"]), row["accession"], row["group"], y, yhat]
            for row, y, yhat in zip(test, test_values, predicted, strict=True)
        )
    with (out / "split.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["split", "sequence_sha256", "group", "source", "record_key"])
        for split, rows in [("train", train_rows), ("validation", validation), ("test", test)]:
            for row in rows:
                key = hashlib.sha256(repr((row["sequence"], row["substrate"], row["conditions"])).encode()).hexdigest()
                writer.writerow([split, fingerprint(row["sequence"]), row["group"], row["file"], key])
    return card


@lru_cache(maxsize=6)
def load_estimator(path, checksum, revision):
    """Key the verified estimator cache by its source file revision."""
    if digest(path) != checksum:
        return None
    return joblib.load(path)


def host_key(name):
    key = " ".join(unicodedata.normalize("NFKC", name).casefold().split()) if isinstance(name, str) else ""
    return {
        "e. coli": "escherichia coli",
        "e.coli": "escherichia coli",
        "大肠杆菌": "escherichia coli",
        "b. subtilis": "bacillus subtilis",
        "枯草芽孢杆菌": "bacillus subtilis",
        "s. cerevisiae": "saccharomyces cerevisiae",
        "酿酒酵母": "saccharomyces cerevisiae",
        "k. phaffii": "komagataella phaffii",
    }.get(key, key)


def solubility_artifacts(base):
    legacy = base / "solubility" / "metrics.json"
    for card_file in (legacy, *sorted((base / "solubility_hosts").glob("*/metrics.json"))):
        try:
            card = read_json(card_file, {})
        except (OSError, ValueError):
            continue
        if not isinstance(card, dict) or card.get("kind") != "solubility":
            continue
        path = card_file.with_name("model.joblib")
        if not path.is_file():
            continue
        host = card.get("expression_host")
        if not host and card_file == legacy and card.get("target") == "E. coli 可溶表达":
            host = ECOLI_EXPRESSION_HOST
        if host_key(host):
            yield path, {**card, "expression_host": host}


def solubility_artifact(base, expression_host):
    requested = host_key(expression_host)
    return next((artifact for artifact in solubility_artifacts(base)
                 if host_key(artifact[1]["expression_host"]) == requested), None)


def solubility_model_hosts():
    base = ROOT / "results" / "models"
    return tuple({host_key(card["expression_host"]): card["expression_host"]
                  for _, card in solubility_artifacts(base)}.values())


def prediction_model(artifact, kind):
    if artifact is None:
        return None
    path, card = artifact
    if not isinstance(card, dict) or card.get("kind") != kind or card.get("encoder") != "composition":
        return None
    checksum = card.get("artifact_sha256")
    if not isinstance(checksum, str) or not checksum or not card.get("target"):
        return None
    try:
        revision = path.stat()
        estimator = load_estimator(path, checksum, (revision.st_mtime_ns, revision.st_size))
    except (OSError, ValueError, ImportError, AttributeError, EOFError, UnpicklingError):
        return None
    if estimator is None:
        return None
    if kind == "solubility":
        feature_count = 1 + len(ALPHABET) + DIPEPTIDE_FEATURES
        classes = getattr(estimator, "classes_", ())
        if (not callable(getattr(estimator, "predict_proba", None))
                or not (np.array_equal(classes, [0, 1]) or np.array_equal(classes, [1, 0]))
                or getattr(estimator, "n_features_in_", feature_count) != feature_count):
            return None
    model_name = card.get("model_name") or card.get("architecture") or type(estimator).__name__
    return estimator, {**card, "model_name": model_name}


def solubility_prediction_model(expression_host):
    base = ROOT / "results" / "models"
    artifacts = tuple(solubility_artifacts(base))
    for host in dict.fromkeys((host_key(expression_host), host_key(ECOLI_EXPRESSION_HOST))):
        for path, card in artifacts:
            if host_key(card["expression_host"]) == host:
                if model := prediction_model((path, card), "solubility"):
                    return model
    return None


def composition_eligibility(row):
    if not valid_protein_sequence(row.get("sequence")):
        return "invalid_or_missing_protein_sequence"
    return None


def composition_risks(row, training):
    sequence = row["sequence"]
    risks = []
    if training is None:
        risks.append("training_length_range_unknown")
    elif not training["min_length"] <= len(sequence) <= training["max_length"]:
        risks.append("length_outside_training_range")
    if row.get("fragment") is True:
        risks.append("annotated_fragment")
    if not set(sequence) <= set(ALPHABET):
        risks.append("noncanonical_residues")
    if len(sequence) == 1:
        risks.append("no_dipeptides")
    return risks


def predict_composition(estimator, inputs, kind, *, batch_report=None, candidate_report=None, checkpoints=None):
    """Run the original CPU estimator in bounded batches and retry smaller batches on memory failure."""
    def run(indexes):
        try:
            features = feature_matrix([inputs[index] for index in indexes], kind)
            if kind == "solubility":
                values = estimator.predict_proba(features)[:, list(estimator.classes_).index(1)]
            else:
                values = estimator.predict(features)
            if len(values) != len(indexes):
                raise ValueError("Unexpected prediction count")
        except (MemoryError, RuntimeError) as error:
            if len(indexes) > 1 and (isinstance(error, MemoryError) or "out of memory" in str(error).lower()):
                half = len(indexes) // 2
                yield from run(indexes[:half])
                yield from run(indexes[half:])
            else:
                yield from ((index, None, type(error).__name__) for index in indexes)
        except (ValueError, TypeError, ArithmeticError, AttributeError, IndexError) as error:
            yield from ((index, None, type(error).__name__) for index in indexes)
        else:
            yield from ((index, value, None) for index, value in zip(indexes, values, strict=True))

    sizes = [(index, len(row["sequence"])) for index, row in enumerate(inputs)]
    completed = 0
    if candidate_report and sizes:
        candidate_report(kind, 0, len(sizes))
    for number, batch in enumerate(residue_batches(sizes, max_tokens=128_000), 1):
        started = perf_counter()
        name = f"batch_{number}"
        result = checkpoints.load(name) if checkpoints is not None else None
        if result is None:
            result = list(run(batch))
            if checkpoints is not None and all(error is None for _, _, error in result):
                checkpoints.save(name, [(index, numeric(value), error) for index, value, error in result])
        if batch_report:
            batch_report(kind=kind, batch=number, attempted=len(batch),
                         inference_errors=sum(error is not None for _, _, error in result),
                         wall_seconds=perf_counter() - started)
        if candidate_report:
            completed += len(result)
            candidate_report(kind, completed, len(sizes))
        yield from (tuple(row) for row in result)


def predict_baselines(rows, weights, *, activity=None, expression_host=None, solubility_model=AUTO_SOLUBILITY_MODEL,
                      missing_reasons=None, batch_report=None, candidate_report=None, checkpoints=None):
    reasons = missing_reasons if missing_reasons is not None else {}
    metrics = [kind for kind in weights if kind in {"kcat", "tm", "solubility"}]
    if not rows:
        reasons.update(dict.fromkeys(metrics, "本步未取得可供预测的候选酶序列"))
        return {}
    base = ROOT / "results" / "models"
    used = {}
    for kind in metrics:
        eligible = []
        for row in rows:
            if reason := composition_eligibility(row):
                row.setdefault("prediction_status", {})[kind] = "unsupported_input"
                row.setdefault("prediction_missing_reasons", {})[kind] = reason
            else:
                eligible.append(row)
        if not eligible:
            reasons[kind] = "本步候选均超出本地模型的输入适用范围"
            continue
        if kind == "kcat" and not (activity or {}).get("substrate"):
            reasons[kind] = activity_missing_message(activity)
            continue
        if kind == "solubility":
            model = solubility_prediction_model(expression_host) if solubility_model is AUTO_SOLUBILITY_MODEL else solubility_model
        else:
            folder = base / kind
            artifact, card_file = folder / "model.joblib", folder / "metrics.json"
            if not artifact.is_file() or not card_file.is_file():
                reasons[kind] = "本地缺少该指标的模型文件或模型说明"
                continue
            try:
                card = read_json(card_file)
            except (OSError, ValueError):
                reasons[kind] = "无法读取该指标的本地模型说明"
                continue
            model = prediction_model((artifact, card), kind)
        if model is None:
            if kind == "solubility":
                if host_key(expression_host) not in {"", host_key(ECOLI_EXPRESSION_HOST)}:
                    reasons[kind] = f"{expression_host}和大肠杆菌的可溶表达模型均无法加载或未通过校验"
                else:
                    reasons[kind] = "大肠杆菌可溶表达模型无法加载或未通过校验"
            else:
                reasons[kind] = "该指标的本地模型无法加载或未通过校验"
            continue
        estimator, card = model
        training = COMPOSITION_TRAINING_RANGES.get(card["artifact_sha256"])
        host_details = {}
        if kind == "solubility":
            actual_host = card["expression_host"]
            host_details = {
                "expression_host": actual_host,
                "requested_expression_host": expression_host,
                "fallback": host_key(actual_host) != host_key(expression_host),
                "model_name": card["model_name"],
            }
        inputs = [{**row, "substrate": activity["substrate"], "conditions": activity["conditions"]}
                  for row in eligible] if kind == "kcat" else eligible
        spread = card.get("validation_absolute_residual_p90")
        available = 0
        batch_options = {}
        if checkpoints is not None:
            from .checkpoints import input_signature

            signature = input_signature([kind, card["artifact_sha256"], activity if kind == "kcat" else None,
                                         [row["sequence"] for row in inputs]])
            batch_options["checkpoints"] = checkpoints.section(signature)
        for index, estimate, error in predict_composition(estimator, inputs, kind, batch_report=batch_report,
                                                          candidate_report=candidate_report, **batch_options):
            row = eligible[index]
            risks = composition_risks(row, training)
            row.setdefault("prediction_risks", {})[kind] = risks
            value = numeric(estimate)
            if kind == "kcat" and value is not None:
                try:
                    value = 10 ** value
                except OverflowError:
                    value = None
            if value is None or not math.isfinite(value):
                row.setdefault("prediction_status", {})[kind] = "inference_failed"
                row.setdefault("prediction_missing_reasons", {})[kind] = error or "non_finite_output"
                continue
            available += 1
            row.setdefault("prediction_status", {})[kind] = "predicted"
            row["performance"][kind] = value
            row.setdefault("performance_evidence", {})[kind] = {
                "value": value, "origin": "exploratory_baseline", "endpoint": card["target"],
                "model_sha256": card["artifact_sha256"], "case_calibration": None,
                "external_validation_residual_p90": spread,
                "sequence_input": "full_sequence",
                "sequence_scope": "submitted_fragment" if row.get("fragment") is True else "submitted_sequence",
                "input_risks": risks,
                **host_details,
            }
            if kind == "kcat":
                row["performance_evidence"][kind]["log10_value"] = float(estimate)
        if not available:
            reasons[kind] = f"{card['model_name']} 对本步候选均未返回可用数值"
            continue
        used[kind] = {
            "endpoint": card["target"], "model_sha256": card["artifact_sha256"],
            "status": "exploratory", "case_calibration": None,
            "test_metrics": card.get("metrics", {}), "n_test": card.get("n_test"),
            "training_length_range": training,
            **host_details,
        }
    for row in rows:
        for kind in metrics:
            statuses = row.setdefault("prediction_status", {})
            if kind not in statuses:
                statuses[kind] = "missing_prerequisite"
                row.setdefault("prediction_missing_reasons", {})[kind] = reasons.get(kind, "model_unavailable")
    return used


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("kind", choices=["all", "kcat", "tm", "solubility"])
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "models")
    parser.add_argument("--encoder", choices=["composition", "esm2"], default="composition")
    parser.add_argument("--esm-model", default=DEFAULT_ESM)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    failures = {}
    for kind in ("kcat", "tm", "solubility") if args.kind == "all" else [args.kind]:
        try:
            card = train(kind, args.out / kind, args.encoder, args.esm_model, args.device)
            print(f"{kind}: {card['n_train']}/{card['n_test']} {card['metrics']}", flush=True)
        except (ValueError, FileNotFoundError, ImportError) as exc:
            failures[kind] = str(exc)
            print(f"{kind}: {exc}", flush=True)
    write_json(args.out / "run_status.json", {"failed": failures})
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
