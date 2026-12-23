"""Verified offline EnzyMind score and observation adapters."""

from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import io
import json
from math import isfinite
from pathlib import Path
import tarfile
from zipfile import ZipFile


RELEASE = "56ed3e9"
OFFICIAL = "EnzLoop/release/official/"
MODELS = (
    "EzHit", "EnzymeCAGE", "EZSpecificity", "CatPred", "TmProt", "NetSolP",
    "DLKcat", "UniKP", "DEKP",
)
MODEL_ENDPOINTS = {
    "EzHit": ("reaction_compatibility", "unitless ensemble probability"),
    "EnzymeCAGE": ("reaction_compatibility", "unitless native score"),
    "EZSpecificity": ("substrate_specificity", "unitless logit"),
    "CatPred": ("kcat", "log10(s^-1)"),
    "TmProt": ("melting_temperature", "degC"),
    "NetSolP": ("E_coli_solubility", "unitless probability"),
    "DLKcat": ("kcat", "log10(s^-1)"),
    "UniKP": ("kcat", "log10(s^-1)"),
    "DEKP": ("kcat", "log10(s^-1)"),
}
VIEWS = {"A00": "binary_activity", "A01": "binary_activity",
         "A02": "binary_A650_gt_0.2", "A03": "binary_activity"}
A03_GROUPS = {
    1: "l_alanine_transamination",
    2: "l_valine_transamination",
    14: "l_aspartate_transamination",
}
A00_MEMBER = "data/benchmarks/gao2014_screening.json"
AB_RESULTS = Path("results/phase3_ablation_final")
LI_RESULTS = AB_RESULTS / "fixed_a03_li"
A03_EZHIT = Path("results/ezhit_agent_runs/phase3-assay-a03-li-transaminase")


def _sha(data):
    return sha256(data).hexdigest()


def _member(dataset):
    return f"results/benchmark1/{dataset}.csv.gz"


def _release_tables(path):
    tab_names = {_member(dataset) for dataset in VIEWS}
    names = {OFFICIAL + name: name for name in {*tab_names, "SHA256SUMS"}}
    files = {}
    with tarfile.open(path, "r|gz") as stream:
        for member in stream:
            if member.name not in names:
                continue
            if not member.isfile() or member.name in files:
                raise ValueError(f"Invalid frozen archive member: {member.name}")
            with stream.extractfile(member) as handle:
                files[member.name] = handle.read()
    manifest = {
        entry[1].removeprefix("./"): entry[0]
        for line in files[OFFICIAL + "SHA256SUMS"].decode("utf-8-sig").splitlines()
        if (entry := line.split(maxsplit=1))
    }
    tables, checksums = {}, {}
    for dataset in VIEWS:
        name = _member(dataset)
        data = files[OFFICIAL + name]
        if _sha(data) != manifest[name]:
            raise ValueError(f"Frozen manifest checksum mismatch: {name}")
        with io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(data)), encoding="utf-8-sig") as handle:
            tables[dataset] = list(csv.DictReader(handle))
        checksums[dataset] = manifest[name]
    return tables, checksums


def _number(value):
    number = float(value) if value else None
    return number if number is not None and isfinite(number) else None


def _binary_rows(rows, dataset):
    seen = set()
    for row in rows:
        if row["dataset_id"] != dataset:
            raise ValueError(f"Unexpected dataset identity in {dataset}")
        key = row["subtask"], row["sample_id"]
        if key in seen:
            raise ValueError(f"Duplicate frozen record: {dataset} {key}")
        seen.add(key)
    return [row for row in rows if row["subtask"] == VIEWS[dataset]]


def _candidate(row, full_hash, continuous=None):
    prefix = row["sequence_hash"]
    if len(full_hash) != 64 or len(prefix) != 20 or not full_hash.startswith(prefix):
        raise ValueError(f"Sequence identity mismatch: {row['sample_id']}")
    scores = {model: _number(row[model]) for model in MODELS}
    return {
        "id": full_hash,
        "sample_id": row["sample_id"],
        "archive_group": row["group"],
        "sequence_hash": full_hash,
        "label_binary": _number(row["label_binary"]),
        "label_continuous": continuous,
        "scores": scores,
        "score_provenance": {
            model: {
                "source": "archive_cache" if scores[model] is not None else "missing",
                "archive_view": row.get(f"{model}_source"),
                "version": f"EnzyMind/{RELEASE}",
                "endpoint": MODEL_ENDPOINTS[model][0],
                "unit": MODEL_ENDPOINTS[model][1],
                "reason": "archived_prediction_missing" if scores[model] is None else None,
            }
            for model in MODELS
        },
    }


def _a00(rows, root):
    archive_path = root / AB_RESULTS / "core_assay_inputs.zip"
    if not archive_path.is_file():
        archive_path = root / "测试集.zip"
    with ZipFile(archive_path) as archive:
        names = archive.namelist()
        panel_entries = [name for name in names if name.endswith("/gao2014_screening.json")]
        if len(panel_entries) != 1:
            raise ValueError("A00 archive has no unique screening manifest")
        panel_entry = panel_entries[0]
        panel_bytes = archive.read(panel_entry)
        panel = json.loads(panel_bytes)
        sequences = {}
        for prot in panel["proteins"]:
            snapshots = [name for name in names if name.endswith("/" + Path(prot["snapshot"]).name)]
            if len(snapshots) != 1:
                raise ValueError(f"No unique frozen A00 snapshot for {prot['accession']}")
            snapshot = snapshots[0]
            blob = archive.read(snapshot)
            record, = json.loads(blob)["results"]
            if _sha(blob) != prot["sha256"] or record["primaryAccession"] != prot["accession"]:
                raise ValueError("A00 protein snapshot does not match its frozen manifest")
            sequences[prot["accession"]] = _sha(record["sequence"]["value"].encode("ascii"))
    queries = {q["id"]: q for q in panel["queries"]}
    groups = defaultdict(list)
    seen = set()
    for row in rows:
        dataset, query_id, accession = row["sample_id"].split(":")
        if dataset != "A00" or (query_id, accession) in seen:
            raise ValueError(f"Invalid A00 sample identity: {row['sample_id']}")
        seen.add((query_id, accession))
        label = {"detected": 1, "not_detected": 0}[queries[query_id]["observations"][accession]]
        candidate = _candidate(row, sequences[accession])
        if candidate["label_binary"] != label:
            raise ValueError(f"A00 binary label mismatch: {row['sample_id']}")
        groups[query_id].append(candidate)
    expected = {(q["id"], accession) for q in panel["queries"] for accession in q["observations"]}
    if len(groups) != 5 or seen != expected or any(len(g) != 5 for g in groups.values()):
        raise ValueError("A00 frozen panel must contain five complete five-candidate queries")
    panels = []
    for query_id, group in sorted(groups.items()):
        reaction = queries[query_id]["reaction_smiles"]
        panels.append({
            "dataset": "A00", "query_id": query_id, "split": "development",
            "reaction_id": "directed_smiles_sha256:" + _sha(reaction.encode("ascii")),
            "reaction_smiles": reaction, "candidates": sorted(group, key=lambda candidate: candidate["id"]),
        })
    return panels, {"archive": archive_path.relative_to(root).as_posix(), "entry": panel_entry,
                    "entry_sha256": _sha(panel_bytes)}


def _a03(rows, archive_rows, root):
    source = (root / LI_RESULTS / "source_assays.csv").read_bytes()
    receipt = json.loads((root / LI_RESULTS / "input_receipt.json").read_text(encoding="utf-8"))
    if _sha(source) != receipt["observation_sha256"]:
        raise ValueError("A03 observations do not match their existing input receipt")
    observations = {}
    for observation in csv.DictReader(io.StringIO(source.decode("utf-8-sig"))):
        group = int(observation["workbook_column"]) - 3
        key = group, observation["accession"]
        if A03_GROUPS.get(group) != observation["assay_id"] or key in observations:
            raise ValueError("A03 observation lacks a unique verified group assignment")
        observations[key] = observation
    continuous = {
        (row["group"], row["sample_id"].removesuffix(":cont"), row["sequence_hash"]): row["label_continuous"]
        for row in archive_rows if row["subtask"] == "continuous_activity"
    }
    groups = defaultdict(list)
    seen = set()
    for row in rows:
        group = int(row["group"])
        if group not in A03_GROUPS:
            continue
        dataset, _, accession, view = row["sample_id"].split(":")
        key = group, accession
        if dataset != "A03" or view != "bin" or key in seen:
            raise ValueError(f"A03 sample does not match frozen group: {row['sample_id']}")
        seen.add(key)
        observation = observations[key]
        paired = row["group"], row["sample_id"].removesuffix(":bin"), row["sequence_hash"]
        value = _number(continuous[paired])
        if value != _number(observation["original_activity"]):
            raise ValueError(f"A03 continuous label mismatch: {row['sample_id']}")
        candidate = _candidate(row, observation["sequence_sha256"], value)
        if candidate["label_binary"] != int(observation["goldman_binary"]):
            raise ValueError(f"A03 frozen binary label mismatch: {row['sample_id']}")
        groups[A03_GROUPS[group]].append(candidate)
    if seen != observations.keys() or len(groups) != 3 or any(len(g) != 25 for g in groups.values()):
        raise ValueError("A03 frozen panel must contain three complete 25-candidate queries")
    panels = [
        {"dataset": "A03", "query_id": query, "split": "development",
         "reaction_id": f"RHEA:{receipt['assays'][query]['rhea']}",
         "candidates": sorted(group, key=lambda candidate: candidate["id"])}
        for query, group in sorted(groups.items())
    ]
    return panels, _sha(source)


def _a03_scores(panels, root, observation_sha):
    score_dir = root / A03_EZHIT
    if not (score_dir / "fusion.tsv").is_file() or not (score_dir / "status.json").is_file():
        return {"status": "missing_main_archive", "observations_sha256": observation_sha}
    fusion = (score_dir / "fusion.tsv").read_bytes()
    status_bytes = (score_dir / "status.json").read_bytes()
    main_status = json.loads(status_bytes)
    if not main_status["complete"] or _sha(fusion) != main_status["files_sha256"]["fusion.tsv"]:
        raise ValueError("Archived main A03 EzHit fusion failed verification")
    config_bytes = (score_dir / "run_config.json").read_bytes()
    config = json.loads(config_bytes)
    queries = {entry["id"]: entry["reaction_smiles"] for entry in config["queries"]}
    alternative = {}
    for entry in csv.DictReader(io.StringIO(fusion.decode("utf-8-sig")), delimiter="\t"):
        key = entry["reaction"], entry["sequence_sha256"]
        if key in alternative:
            raise ValueError("Duplicate A03 EzHit alternate archive identity")
        probability = _number(entry["probability"])
        if probability is None or not 0 <= probability <= 1:
            raise ValueError("Invalid archived EzHit probability")
        alternative[key] = probability
    if {panel["query_id"] for panel in panels} != queries.keys() or {
        (panel["query_id"], candidate["sequence_hash"])
        for panel in panels for candidate in panel["candidates"]
    } != alternative.keys():
        raise ValueError("Main A03 EzHit archive does not match all frozen queries and sequences")
    comparison = []
    for panel in panels:
        query = panel["query_id"]
        panel["reaction_smiles"] = queries[query]
        candidates = panel["candidates"]
        for candidate in candidates:
            key = query, candidate["sequence_hash"]
            candidate["main_ezhit_score"] = alternative[key]
        project = sorted(candidates, key=lambda item: (-item["main_ezhit_score"], item["id"]))
        external = sorted(candidates, key=lambda item: (-item["scores"]["EzHit"], item["id"]))
        comparison.append({
            "query_id": query, "matched_candidates": len(candidates),
            "main_top5_hits": sum(item["label_binary"] == 1 for item in project[:5]),
            "enzymind_top5_hits": sum(item["label_binary"] == 1 for item in external[:5]),
            "top5_overlap": len({item["id"] for item in project[:5]} & {item["id"] for item in external[:5]}),
            "max_abs_probability_difference": max(
                abs(item["main_ezhit_score"] - item["scores"]["EzHit"]) for item in candidates),
        })
    return {
        "status": "unresolved_provenance", "observations_sha256": observation_sha,
        "main_archive": (A03_EZHIT / "fusion.tsv").as_posix(), "main_fusion_sha256": _sha(fusion),
        "main_status_sha256": _sha(status_bytes),
        "main_run_config_sha256": _sha(config_bytes), "main_revisions": config["revisions"],
        "main_recipe": config["feature_versions"], "comparison": comparison,
        "enzymind_wrapper": "models/ab/ezhit.py",
        "enzymind_recipe": "corrected_v3_ezhit_general; general checkpoints 40–44; wrapper uses author defaults",
        "enzymind_provenance_gap": (
            "The wrapper records preserve_direction_flag_passed=False and historical_identity_verified=False. "
            "The release wide tables do not identify the original directed model input per A03 score or the operative "
            "checkpoint/source hashes and native ensemble implementation. Full identity remains unverified."
        ),
        "policy_input": "EnzyMind archive, chosen to reproduce the frozen four-column development input",
        "alternate_use": "Comparison only; main archive values never substituted into policy input",
        "split_reason": "All three reactions have existing EzHit training exposure records.",
    }


def load_panels(archive_path, project_root):
    """Load matched development panels, excluding queries without an audited independent split."""
    root = Path(project_root)
    artifact = Path(archive_path)
    tables, receipts = _release_tables(artifact)
    data_status = {}
    binary = {key: _binary_rows(table, key) for key, table in tables.items()}
    for dataset, rows in binary.items():
        data_status[dataset] = {
            "archive_entry": _member(dataset), "sha256": receipts[dataset], "binary_view": VIEWS[dataset],
            "binary_rows_in_archive": len(rows), "archive_groups": len({row["group"] for row in rows}),
            "archive_finite_scores": {
                model: sum(_number(row[model]) is not None for row in rows) for model in MODELS
            },
        }
    panels, sources, discrepancy = [], {}, {}
    for dataset in ("A00", "A03"):
        status = data_status[dataset]
        try:
            if dataset == "A00":
                matched, sources[dataset] = _a00(binary[dataset], root)
            else:
                matched, observation_sha = _a03(binary[dataset], tables[dataset], root)
                sources[dataset] = {"observations": (LI_RESULTS / "source_assays.csv").as_posix(),
                                    "observations_sha256": observation_sha}
                try:
                    discrepancy = _a03_scores(matched, root, observation_sha)
                except (OSError, ValueError, KeyError) as error:
                    discrepancy = {"status": "main_archive_unverified", "reason": str(error)}
            for panel in matched:
                ids = [candidate["id"] for candidate in panel["candidates"]]
                if len(set(ids)) != len(ids):
                    raise ValueError(f"Duplicate full sequence in {panel['query_id']}")
            panels.extend(matched)
            selected = [candidate for panel in matched for candidate in panel["candidates"]]
            status.update(split="development", matched_queries=len(matched), matched_candidates=len(selected),
                          complete_nine_model_candidates=sum(
                              all(score is not None for score in candidate["scores"].values())
                              for candidate in selected))
        except (OSError, ValueError, KeyError) as error:
            status.update(split="unavailable", reason=str(error), matched_queries=0, matched_candidates=0)
    for dataset in ("A01", "A02"):
        data_status[dataset].update(
            split="unverified_independence", matched_queries=0, matched_candidates=0,
            reason="The frozen score table has dataset group identifiers but no per-query holdout receipt excluding "
                   "prior selection/tuning. These rows were inventoried and excluded from independent comparisons.",
        )
    return panels, {
        "release": RELEASE, "archive": artifact.name, "datasets": data_status, "sources": sources,
        "model_endpoints": MODEL_ENDPOINTS, "a03_ezhit_comparison": discrepancy,
        "baselines": {
            "V0": {"status": "unavailable", "reason": "Local Table 2 R7 per_query.json has aggregate metrics only. "
                   "A00 includes only cellobiose, A03 has 18 instead of 25 candidates per query. Verified complete "
                   "same-panel candidate orders were unavailable in the local recovery assets."},
            "V1": {"status": "unavailable", "reason": "No local current Agent overall_ranking with the same frozen "
                   "query and full candidate identity was located. The open cellobiose union has 13 instead of 5."},
        },
    }
