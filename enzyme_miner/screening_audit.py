"""Audit the historical study split and check for documented upstream exposure."""

import argparse
import csv
import json
import subprocess
import tarfile
from codecs import iterdecode
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from .benchmarks import fingerprint
from .compatibility.chemistry import canonical_side
from .compatibility.cluster import OPTIONS
from .ezhit_training import RECORD as EZHIT_ARCHIVE_RECORD, MD5 as EZHIT_ARCHIVE_MD5, verify_archive
from .models import csv_rows, field
from .screening import audit_property_overlap, read_panel
from .screening_panels import PANELS
from .sources import RAW, ROOT, digest, write_json


RETRIEVAL_EXAMPLES = {
    "gao2014": ("cellobiose_hydrolysis",
                "results/ismb2027_screening/agent_cellobiose/rhea_30680/result.json"),
    "esterase2018": ("ethyl_acetate_hydrolysis",
                     "results/reaction_discovery_chinese_names/rhea_58149/result.json"),
}


def reaction_key(smiles):
    parts = smiles.strip().split(">")
    if len(parts) != 3:
        return None
    first, last = canonical_side(parts[0]), canonical_side(parts[-1])
    if first is not None and last is not None:
        return tuple(sorted((first[0], last[0])))
    return None


def cluster_sequences(sequences, mmseqs):
    mmseqs = str(mmseqs.resolve())
    version = subprocess.check_output([mmseqs, "version"], text=True, timeout=30).strip()
    with TemporaryDirectory(prefix="screening-clusters-") as tmp:
        folder = Path(tmp)
        with (folder / "sequences.fasta").open("w", encoding="ascii", newline="\n") as handle:
            for key, sequence in sorted(sequences.items()):
                handle.write(f">{key}\n{sequence}\n")
        process = subprocess.run([mmseqs, "easy-cluster", "sequences.fasta", "result", "tmp", *OPTIONS,
                                  "--threads", "4"], cwd=folder, capture_output=True, text=True, timeout=600)
        if process.returncode:
            raise ValueError("MMseqs2 failed: " + (process.stderr or process.stdout)[-800:])
        with (folder / "result_cluster.tsv").open(encoding="utf-8", newline="") as handle:
            membership = {member: representative for representative, member in csv.reader(handle, delimiter="\t")}
    if membership.keys() != sequences.keys():
        raise ValueError("Incomplete MMseqs2 memberships")
    return membership, version


def audit_training_rows(handle, label, known_sequences, known_reactions):
    sequence_hits, reaction_hits, pair_hits = Counter(), Counter(), Counter()
    reaction_cache = {}
    count = skipped_reactions = 0
    reader = csv.DictReader(handle)
    columns = set(reader.fieldnames or ())
    sequence_col = next((name for name in ("protein_sequence", "SEQUENCE", "sequence", "SEQ") if name in columns), None)
    reaction_col = next((name for name in ("CANO_RXN_SMILES", "reaction_smiles") if name in columns), None)
    if not sequence_col or not reaction_col:
        raise ValueError(f"Missing sequence or reaction columns: {label}")
    for row in reader:
        count += 1
        identifier = known_sequences.get(row[sequence_col].strip().upper())
        raw = row[reaction_col]
        if raw not in reaction_cache:
            reaction_cache[raw] = reaction_key(raw)
        target = known_reactions.get(reaction_cache[raw])
        skipped_reactions += reaction_cache[raw] is None
        if identifier:
            sequence_hits[identifier] += 1
        if target:
            reaction_hits[target] += 1
            if identifier:
                pair_hits[f"{identifier} | {target}"] += 1
    if not count:
        raise ValueError(f"No training rows: {label}")
    return {"file": label, "rows": count, "unparseable_reactions": skipped_reactions,
            "sequence_overlap": dict(sequence_hits), "reaction_overlap": dict(reaction_hits),
            "pair_overlap": dict(pair_hits)}


def audit_training_file(path, known_sequences, known_reactions):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        result = audit_training_rows(handle, path.name, known_sequences, known_reactions)
    return {**result, "sha256": digest(path)}


def audit_training_archive(path, selected_members, known_sequences, known_reactions):
    verify_archive(path)
    pending = set(selected_members)
    findings = []
    with tarfile.open(path, mode="r|gz") as archive:
        for member in archive:
            if not member.isfile() or member.name not in pending:
                continue
            with archive.extractfile(member) as handle:
                result = audit_training_rows(iterdecode(handle, "utf-8-sig"), member.name, known_sequences, known_reactions)
            findings.append({**result, "source_record": EZHIT_ARCHIVE_RECORD, "member_bytes": member.size})
            pending.remove(member.name)
            if not pending:
                break
    if pending:
        raise ValueError(f"Missing archive members: {', '.join(sorted(pending))}")
    return {"record": EZHIT_ARCHIVE_RECORD, "md5": EZHIT_ARCHIVE_MD5, "sha256": digest(path), "files": findings}


def audit_retrieval(name, panel, proteins):
    if name not in RETRIEVAL_EXAMPLES:
        return {"status": "no_retrieval_snapshot"}
    query_id, relative = RETRIEVAL_EXAMPLES[name]
    path = ROOT / relative
    if not path.is_file():
        return {"query": query_id, "status": "snapshot_unavailable", "path": relative}
    result = json.loads(path.read_text(encoding="utf-8"))
    step, = result["steps"]
    pool = result["candidate_pool"][step["id"]]
    query = next(query for query in panel["queries"] if query["id"] == query_id)
    by_sequence = {row["sequence"]: key for key, row in proteins.items()}
    matched_pool = sorted({by_sequence[row["sequence"]] for row in pool if row["sequence"] in by_sequence})
    matched_top = sorted({by_sequence[row["sequence"]] for row in step["candidates"] if row["sequence"] in by_sequence})
    measured_positive = {key for key, label in query["observations"].items() if label == "detected"}
    return {"query": query_id, "status": "checked", "source": relative, "source_sha256": digest(path),
            "retrieved_candidates": len(pool), "top_k_exported": len(step["candidates"]),
            "roster_size": len(proteins), "known_active_count": len(measured_positive),
            "exact_roster_matches_in_pool": matched_pool, "exact_roster_matches_in_top_k": matched_top,
            "active_roster_matches_in_pool": sorted(measured_positive.intersection(matched_pool)),
            "scope": "Archived database retrieval compared by exact amino-acid sequence against the historical assay roster."}


def local_pu_sources(*paths):
    root = ROOT / "results" / "compatibility_stage4_execution" / "03_feature_ablation"
    manifests = [json.loads((root / f"B1_{loss}" / "data_sha256.json").read_text(encoding="utf-8"))
                 for loss in ("ranking", "nnpu")]
    found = {name: digest(ROOT / name) for name in paths}
    for name, checksum in found.items():
        if any(manifest[name] != checksum for manifest in manifests):
            raise ValueError(f"Local PU feature source has changed: {name}")
    return found


def audit_local_pu(sequences, memberships, reactions):
    keys_name = "results/compatibility_stage3_review/sequence_cluster/feature_keys_by_fold.json"
    reactions_name = "results/compatibility_stage2/reactions.csv"
    keys_path, table = ROOT / keys_name, ROOT / reactions_name
    sources = local_pu_sources(keys_name, reactions_name)
    keys = json.loads(keys_path.read_text(encoding="utf-8"))
    output = {}
    for fold in ("train", "validation"):
        sequence_keys = set(keys[fold]["sequence_id"])
        reaction_keys = set(keys[fold]["reaction_id"])
        chemistry = set()
        with table.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                if row["reaction_id"] in reaction_keys:
                    chemistry.add(reaction_key(row["canonical_reaction"]))
        output[fold] = {
            "exact_sequence_overlap": [sorted(memberships[key]) for key in sorted(sequence_keys.intersection(sequences))],
            "exact_reaction_overlap": sorted(name for key in chemistry.intersection(reactions) for name in reactions[key]),
        }
    return {"scope": "Frozen B1 feature scope, including P and U. The compared training key set may include unused rows.",
            "inputs_sha256": sources, "folds": output}


def search_training_neighbors(mmseqs, folder, kind, query_path, target_path, exact, memberships):
    table = folder / f"{kind}.tsv"
    options = ("--min-seq-id", "0.4", "-c", "0.8", "--cov-mode", "0", "--alignment-mode", "3",
               "--format-output", "query,target,pident,qcov,tcov", "--threads", "2",
               "--createdb-mode", "1", "--shuffle", "0", "--prefilter-mode", "1")
    result = subprocess.run([mmseqs, "easy-search", str(query_path), str(target_path), str(table),
                             str(folder / kind), *options], cwd=folder, capture_output=True, text=True, timeout=600)
    if result.returncode:
        raise ValueError(f"MMseqs2 did not complete the {kind} search: " + (result.stderr or result.stdout)[-800:])
    best_hits = {}
    with table.open(encoding="utf-8", newline="") as handle:
        for query, target, identity, qcov, tcov in csv.reader(handle, delimiter="\t"):
            record = {"train_sequence_sha256": target, "identity_percent": float(identity),
                      "query_coverage": float(qcov), "train_coverage": float(tcov),
                      "assay_candidates": sorted(memberships[query])}
            if query not in best_hits or record["identity_percent"] > best_hits[query]["identity_percent"]:
                best_hits[query] = record
    if exact - best_hits.keys():
        raise ValueError(f"Homology search missed a documented exact sequence overlap for {kind}")
    return {"search_arguments": options, "assay_sequences_with_hit": len(best_hits),
            "best_hits": list(best_hits.values())}


def audit_local_pu_homology(mmseqs, queries, memberships):
    keys_name = "results/compatibility_stage3_review/sequence_cluster/feature_keys_by_fold.json"
    proteins_name = "results/compatibility_stage2/proteins.csv"
    sources = local_pu_sources(keys_name, proteins_name)
    keys = json.loads((ROOT / keys_name).read_text(encoding="utf-8"))
    targets = set(keys["train"]["sequence_id"]) | set(keys["validation"]["sequence_id"])
    with (ROOT / proteins_name).open(encoding="utf-8-sig", newline="") as handle:
        found = {row["sequence_id"]: row["sequence"] for row in csv.DictReader(handle) if row["sequence_id"] in targets}
    if found.keys() != targets or any(fingerprint(seq) != identity for identity, seq in found.items()):
        raise ValueError("Could not verify the frozen local PU sequence scope")
    with TemporaryDirectory(prefix="screening-pu-search-") as temp:
        folder = Path(temp)
        query_path, target_path = folder / "queries.fasta", folder / "train.fasta"
        for dest, records in ((query_path, queries), (target_path, found)):
            dest.write_text("".join(f">{key}\n{seq}\n" for key, seq in records.items()), encoding="ascii", newline="\n")
        hits = search_training_neighbors(str(mmseqs.resolve()), folder, "local_pu", query_path, target_path,
                                         queries.keys() & targets, memberships)
    return {"inputs_sha256": sources, "train_validation_unique_sequences": len(targets), **hits}


def audit_property_homology(mmseqs, queries, memberships, *, kinds=("kcat", "tm", "solubility")):
    mmseqs = str(mmseqs.resolve())
    report = {}
    with TemporaryDirectory(prefix="screening-property-search-") as temp:
        folder = Path(temp)
        query_path = folder / "queries.fasta"
        query_path.write_text("".join(f">{key}\n{seq}\n" for key, seq in queries.items()), encoding="ascii", newline="\n")
        for kind in kinds:
            model = ROOT / "results" / "models" / kind
            card = json.loads((model / "metrics.json").read_text(encoding="utf-8"))
            with (model / "split.csv").open(encoding="utf-8", newline="") as handle:
                targets = {row["sequence_sha256"] for row in csv.DictReader(handle)
                           if row["split"] in {"train", "validation"}}
            target_path = folder / f"{kind}.fasta"
            found = set()
            with target_path.open("w", encoding="ascii", newline="\n") as fasta:
                for name, expected in card["sources"].items():
                    source = RAW / name
                    if digest(source) != expected:
                        raise ValueError(f"Training source changed: {name}")
                    for row in csv_rows(source):
                        seq = (field(row, "sequence", "seq", "protein_sequence", "fasta") or "").upper().strip()
                        identity = fingerprint(seq)
                        if identity in targets and identity not in found:
                            fasta.write(f">{identity}\n{seq}\n")
                            found.add(identity)
            if targets != found:
                raise ValueError(f"Could not recover every training and validation sequence for {kind}")
            hits = search_training_neighbors(mmseqs, folder, kind, query_path, target_path,
                                             queries.keys() & targets, memberships)
            report[kind] = {"train_validation_unique_sequences": len(targets), **hits}
    return report


def run(mmseqs, upstream, *, property_homology=False, local_pu_homology=False):
    panels = {name: read_panel(name) for name in PANELS if name != "huang2015" or PANELS[name].is_file()}
    memberships, sequences, reactions = defaultdict(set), {}, {}
    by_panel = {}
    for name, (panel, proteins) in panels.items():
        targets = set()
        for query in panel["queries"]:
            key = reaction_key(query["reaction_smiles"])
            if key is None:
                raise ValueError(f"Cannot normalize benchmark reaction: {query['id']}")
            reactions.setdefault(key, []).append(f"{name}/{query['id']}")
            targets.add(key)
        for accession, protein in proteins.items():
            seq = protein["sequence"]
            identity = fingerprint(seq)
            sequences[identity] = seq
            memberships[identity].add((name, protein["family"], accession))
        by_panel[name] = {"sha256": digest(PANELS[name]), "role": "development" if name == "gao2014" else "external_replay",
                          "candidate_count": len(proteins), "reaction_count": len(targets),
                          "family_counts": dict(Counter(row["family"] for row in proteins.values())),
                          "property_exposure": audit_property_overlap(proteins),
                          "database_retrieval": audit_retrieval(name, panel, proteins)}
    clusters, version = cluster_sequences(sequences, mmseqs)
    groups = defaultdict(set)
    for sequence, cluster in clusters.items():
        groups[cluster].update(memberships[sequence])
    cross_panel = [sorted(group) for group in groups.values() if len({row[0] for row in group}) > 1]
    within_family_mixed = [sorted(group) for group in groups.values() if len({row[:2] for row in group}) > 1]
    study_reaction_overlap = [value for value in reactions.values() if len({v.split("/")[0] for v in value}) > 1]
    checks = []
    if upstream:
        known_sequences = {sequences[identity]: " / ".join(f"{name}:{accession}" for name, _, accession in sorted(found))
                           for identity, found in memberships.items()}
        known_reactions = {key: " / ".join(values) for key, values in reactions.items()}
        checks = [audit_training_file(path, known_sequences, known_reactions) for path in upstream]
    report = {"panels": by_panel, "exact_sequence_overlap_count": sum(
                len({row[0] for row in found}) > 1 for found in memberships.values()),
            "exact_reaction_overlap": study_reaction_overlap,
            "mmseqs": {"version": version, "arguments": OPTIONS, "cluster_count": len(groups),
                       "cross_panel_clusters": cross_panel, "clusters_touching_multiple_named_families": within_family_mixed,
                       "membership": {leader: sorted(group) for leader, group in groups.items()}},
            "local_pu_exposure": audit_local_pu(sequences, memberships, reactions),
            "ezhit_upstream": {"status": "exact_checks_on_supplied_files" if checks else "not_verified",
                               "files": checks, "release": EZHIT_ARCHIVE_RECORD,
                               "limits": "Exact sequences and stereo-aware reactions, with reversed direction folded. "
                               "No sequence homology, alternative protonation states, or pretraining exposure were checked."}}
    if property_homology:
        report["property_model_homology"] = audit_property_homology(mmseqs, sequences, memberships)
    if local_pu_homology:
        report["local_pu_homology"] = audit_local_pu_homology(mmseqs, sequences, memberships)
    return report


def append_archive_audit(snapshot, archive, members):
    report = json.loads(snapshot.read_text(encoding="utf-8"))
    sequences, reactions = defaultdict(list), defaultdict(list)
    for name, record in report["panels"].items():
        panel, proteins = read_panel(name)
        if record["sha256"] != digest(PANELS[name]) or len(proteins) != record["candidate_count"]:
            raise ValueError(f"Frozen study audit does not match {name}")
        for accession, row in proteins.items():
            sequences[row["sequence"]].append(f"{name}:{accession}")
        for query in panel["queries"]:
            key = reaction_key(query["reaction_smiles"])
            if key is None:
                raise ValueError(f"Cannot normalize benchmark reaction: {name}/{query['id']}")
            reactions[key].append(f"{name}/{query['id']}")
    verified = audit_training_archive(archive, members, {key: " / ".join(rows) for key, rows in sequences.items()},
                                      {key: " / ".join(rows) for key, rows in reactions.items()})
    files = verified.pop("files")
    report["ezhit_upstream"] = {"status": "exact_checks_on_verified_archive_members", "release": EZHIT_ARCHIVE_RECORD,
                                "verified_archive": verified, "files": files,
                                "limits": report["ezhit_upstream"]["limits"]}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mmseqs", type=Path)
    parser.add_argument("--ezhit-training-csv", action="append", type=Path, default=[])
    parser.add_argument("--reuse-study-audit", type=Path, help="Attach an archive audit to verified study splits")
    parser.add_argument("--ezhit-training-archive", type=Path)
    parser.add_argument("--ezhit-training-member", action="append", default=[], help="Exact member name in the training archive")
    parser.add_argument("--property-homology", action="store_true",
                        help="Search assay sequences against the three local models' train/validation sequences")
    parser.add_argument("--local-pu-homology", action="store_true",
                        help="Search assay sequences against the frozen local specificity training feature scope")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    archive_mode = bool(args.ezhit_training_archive or args.ezhit_training_member)
    if archive_mode and not (args.reuse_study_audit and args.ezhit_training_archive and args.ezhit_training_member):
        parser.error("The source study audit, training archive and archive member names are required together")
    if not archive_mode and (args.reuse_study_audit or not args.mmseqs):
        parser.error("Supply MMseqs2 when building the study audit")
    try:
        if archive_mode:
            report = append_archive_audit(args.reuse_study_audit, args.ezhit_training_archive, args.ezhit_training_member)
        else:
            report = run(args.mmseqs, args.ezhit_training_csv, property_homology=args.property_homology,
                         local_pu_homology=args.local_pu_homology)
        write_json(args.out, report)
    except (OSError, ValueError, KeyError, tarfile.TarError, subprocess.SubprocessError) as error:
        parser.error(str(error))
    print(f"{report['mmseqs']['cluster_count']} clusters; {len(report['mmseqs']['cross_panel_clusters'])} cross-study")


if __name__ == "__main__":
    main()
