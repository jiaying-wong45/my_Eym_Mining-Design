"""Shared runtime registry for the four native P0 experts."""

import csv
from functools import cache, partial
import json
import os
from pathlib import Path
import subprocess
import sys

from .checkpoints import input_signature
from .chemistry import canonical_molecule
from .enzymind_runtime import ExactScoreCache, ModelIdentity, ModelProvider, make_response, reaction_identity
from .ezhit_full_worker import ASSETS
from .ezhit_remote import configured_profile, prepare_cci_manifest
from .mining_ranking import load_ezhit_scores
from .mining_structure_review import directed_reaction
from .sources import ROOT, digest, write_json


P0_ROOT = ROOT / "results/EnzyMind_P0"
IDENTITIES = {
    "EzHit": ModelIdentity("EzHit", "native-full-fp32-author-v1", input_signature({a.name: a.sha256 for a in ASSETS}),
                           "reaction_match", "probability"),
    "CatPred": ModelIdentity("CatPred", "1.0.1-seed0-model0-esm2-v1",
                            "cd77579e4446a2dafbdf846fa9563fc71ea1a733be1dba7e4d0276095682d5b2", "kcat", "log10_s^-1"),
    "EnzymeCAGE": ModelIdentity("EnzymeCAGE", "seed42-epoch19-esmc-v1",
                               "8ab2bb4bdbde2adff9949bf645daf4292cabe4095273b1022aadc7c292ef24c2",
                               "reaction_match_structure", "probability"),
}


def read_config():
    path = Path(os.environ.get("ENZYME_MINER_P0_CONFIG", P0_ROOT / "resources/runtime.json"))
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}


def score_cache(default=None):
    return ExactScoreCache(Path(os.environ.get("ENZYME_MINER_P0_CACHE", default or P0_ROOT / "cache/scores.sqlite3")))


def with_substrate(reaction):
    """Use an explicit substrate or the sole organic participant of a hydrolysis."""
    result = dict(reaction)
    if value := result.get("substrate_smiles"):
        canonical = canonical_molecule(value)
        if canonical:
            result["substrate_smiles"] = canonical[0]
        return result
    smiles = result.get("smiles") or ""
    if len(parts := smiles.split(">")) != 3:
        return result
    names = [canonical_molecule(part) for part in parts[0].split(".")]
    if any(name is None for name in names):
        return result
    canonical = {item[0] for item in names}
    substrates = canonical - {"O", "[H+]"}
    if "O" in canonical and len(substrates) == 1 and "C" in next(iter(substrates)).upper():
        result["substrate_smiles"] = next(iter(substrates))
    return result


def failure(request, reason):
    return make_response(request, {}, source="live", failures={row["sequence_id"]: reason for row in request["candidates"]})


def native_profile(config, model):
    try:
        return config[model] if config[model].get("remote_python") or config[model].get("local_python") else None
    except KeyError:
        return None


def ezspecificity_inputs(request, profile):
    target = request["reaction"].get("substrate_smiles")
    sequences = {row["sequence"] for row in request["candidates"]}
    for name in profile.get("prepared_bundles", ()):
        bundle = ROOT / name
        with (bundle / "Enzymes.csv").open(newline="", encoding="utf-8-sig") as stream:
            enzymes = [row["Protein sequence"] for row in csv.DictReader(stream)]
        with (bundle / "Substrates.csv").open(newline="", encoding="utf-8-sig") as stream:
            substrates = [canonical_molecule(row["Substrate_SMILES"]) for row in csv.DictReader(stream)]
        with (bundle / "testing_datas.csv").open(newline="", encoding="utf-8-sig") as stream:
            docks = {int(row["Dock Index"]) for row in csv.DictReader(stream)
                     if (substrate := substrates[int(row["Substrate Index"])]) and substrate[0] == target
                     and enzymes[int(row["Enzyme Index"])] in sequences}
        if not docks:
            continue
        marker = bundle / "prepared_inputs.json"
        names = json.loads(marker.read_text(encoding="utf-8"))["files"]
        paths = [marker, *(bundle / entry for entry in names)]
        for dock in sorted(docks):
            paths.extend((bundle / "Structure" / folder / f"{dock}.{suffix}") for folder, suffix in
                         (("complex", "pdb"), ("str_tmp_data/pocket", "pdb"), ("str_tmp_data/ligand", "sdf")))
        yield bundle, [path for path in paths if path.is_file()]


def prepare_native_job(request, profile, folder):
    """Freeze code, request and feature files for the project's two device routes."""
    manifest = folder / "cci_job.json"
    if manifest.is_file():
        return manifest
    def relative(path):
        return path.resolve().relative_to(ROOT).as_posix()

    request_path, output = folder / "request.json", folder / "result"
    write_json(request_path, request)
    frozen_path = folder / "worker_source"
    sources = [ROOT / "tools" / name for name in ("enzymind_p0_worker.py", "enzymind_catpred_worker.py", "enzymind_cage_worker.py",
                                                 "enzymind_ezspec_worker.py")]
    inputs = [relative(request_path)]
    for path in sources:
        copy = frozen_path / "tools" / path.name
        copy.parent.mkdir(parents=True, exist_ok=True)
        copy.write_bytes(path.read_bytes())
        inputs.append(relative(copy))
    for path in profile.get("inputs", ()):
        entry = ROOT / path
        files = sorted(entry.rglob("*.py")) if entry.is_dir() else [entry]
        inputs.extend(relative(p) for p in files)
    if request["model"]["name"] == "CatPred" and profile.get("features"):
        feature_path = ROOT / profile["features"]
        original = json.loads(feature_path.read_text(encoding="utf-8")) if feature_path.is_file() else {}
        selection = {row["sequence_id"]: original[row["sequence_id"]] for row in request["candidates"]
                     if row["sequence_id"] in original}
        feature_dir = folder / "features"
        feature_dir.mkdir(exist_ok=True)
        for row in selection.values():
            leaf = Path(row["path"]).name
            copy = feature_dir / leaf
            if not copy.exists():
                copy.write_bytes((feature_path.parent / leaf).read_bytes())
            inputs.append(relative(copy))
        index = feature_dir / "manifest.json"
        write_json(index, selection)
        inputs.append(relative(index))
        features = ["--features", relative(index)]
    else:
        features = []
    if request["model"]["name"] == "EZSpecificity":
        for bundle, files in ezspecificity_inputs(request, profile):
            features.extend(("--ezspecificity-bundle", relative(bundle)))
            inputs.extend(relative(path) for path in files)
    base = ["-u", "-m", "tools.enzymind_p0_worker", "--request", relative(request_path), "--out", relative(output), *features]
    spec = {"inputs": inputs, "output": relative(output),
            "remote": ["env", f"PYTHONPATH={relative(frozen_path)}", profile.get("remote_python", "python"), *base,
                       "--device", "cuda", *profile.get("common_args", []), *profile.get("remote_args", [])],
            "local": [profile.get("local_python", sys.executable), *base, "--device", "cpu",
                      *profile.get("common_args", []), *profile.get("local_args", [])],
            "publish": {"directory": relative(folder) + "/published", "files": ["receipt.json", "response.json"]}}
    if request["model"]["name"] == "EZSpecificity":
        spec["resume_remote"] = True
    write_json(manifest, spec)
    return manifest


def launch_job(manifest, *, emit=None, cpu_after_notice=False):
    from tools.cci_job import JobStopped, workbench_stop_requested

    if workbench_stop_requested():
        raise JobStopped()
    parent = manifest.parent
    monitor = parent / "monitor.html"
    command = [sys.executable, "-u", str(ROOT / "tools/cci_job.py"), str(manifest), "--wait-for-dispatch", "--monitor-page", str(monitor)]
    if cpu_after_notice:
        command.append("--local-after-notice")
    if emit:
        emit("p0_model", "queued", monitor_page=str(monitor))
    with (parent / "cci_launcher.log").open("a", encoding="utf-8") as log:
        with subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              encoding="utf-8", errors="replace") as child:
            for row in child.stdout:
                log.write(row)
                log.flush()
                if row.startswith("CCI monitor URL: ") and emit:
                    emit("p0_model", "monitor", url=row.strip().split()[-1])
            child.wait()
    if workbench_stop_requested():
        raise JobStopped()
    return child.returncode


def launch_native(request, profile, workspace, emit=None):
    if profile is None:
        reason = ("missing_exact_enzyme_substrate_complex" if request["model"]["name"] == "EZSpecificity"
                  else "native_runtime_not_configured")
        return failure(request, reason)
    if request["model"]["name"] == "EZSpecificity" and profile.get("prepared_bundles") and not tuple(ezspecificity_inputs(request, profile)):
        return failure(request, "missing_exact_enzyme_substrate_complex")
    folder = workspace / request["model"]["name"] / request["request_id"][:24]
    response = folder / "result/response.json"
    if not response.is_file():
        manifest = prepare_native_job(request, profile, folder)
        launch_job(manifest, emit=emit)
    if not response.is_file():
        return failure(request, "native_job_pending_or_failed")
    receipt = json.loads((response.parent / "receipt.json").read_text(encoding="utf-8"))
    if receipt["request_id"] != request["request_id"] or receipt["response_sha256"] != digest(response):
        raise ValueError("Native scoring receipt differs from the requested batch")
    return json.loads(response.read_text(encoding="utf-8"))


def ezhit_fusion(bundle, smiles):
    status_path = bundle / "status.json"
    scores_path = bundle / "fusion.tsv"
    if not status_path.is_file():
        return {}
    status = json.loads(status_path.read_text(encoding="utf-8"))
    if status["files_sha256"]["fusion.tsv"] != digest(scores_path):
        raise ValueError("EzHit score artifact differs from the sealed inference result")
    exact = {row["id"] for row in status["queries"] if row["reaction_smiles"] == smiles}
    canonical = directed_reaction(smiles)
    matches = exact or {row["id"] for row in status["queries"] if canonical and directed_reaction(row["reaction_smiles"]) == canonical}
    if not matches:
        return {}
    primary = sorted(matches)[0]
    with scores_path.open(newline="", encoding="utf-8") as stream:
        return {row["sequence_sha256"]: float(row["probability"]) for row in csv.DictReader(stream, delimiter="\t")
                if row["reaction"] == primary}


def launch_ezhit(request, workspace, prepared=(), emit=None):
    ids = {row["sequence_id"] for row in request["candidates"]}
    smiles = request["reaction"]["smiles"]
    found = {}
    for bundle in prepared:
        found.update({key: value for key, value in ezhit_fusion(bundle, smiles).items() if key in ids})
    if ids - found.keys() and (profile := configured_profile()):
        folder = workspace / "EzHit" / request["request_id"][:24]
        manifest = folder / "cci_job.json"
        if not manifest.is_file():
            library = {row["sequence_id"]: {**row, "accession": row["sequence_id"], "length": len(row["sequence"]),
                       "records": [{"accession": row["sequence_id"]}]} for row in request["candidates"] if row["sequence_id"] not in found}
            proteins, queries = folder / "proteins.json", folder / "queries.json"
            write_json(proteins, {"schema": 1, "complete": True, "excluded": [], "accessions": len(library),
                                  "source": {"total": len(library), "complete": True}, "proteins": library})
            write_json(queries, [{"id": "p0", "reaction_smiles": smiles}])
            prepare_cci_manifest(profile, folder, proteins, queries)
            spec = json.loads(manifest.read_text(encoding="utf-8"))
            spec["publish"] = {"directory": folder.resolve().relative_to(ROOT).as_posix() + "/published",
                               "files": ["status.json", "run_config.json", "fusion.tsv", "resume_validation.json"]}
            write_json(manifest, spec)
        if not (folder / "cci_result/status.json").is_file():
            launch_job(manifest, emit=emit)
        found.update({key: value for key, value in ezhit_fusion(folder / "cci_result", smiles).items() if key in ids})
    return make_response(request, found, source="live", failures=dict.fromkeys(ids - found.keys(), "ezhit_live_score_unavailable"))


def build_p0_providers(mining, score_file, workspace, *, config=None, prepared_ezhit=(), allow_archive=True, emit=None):
    """Register the same native workers for fixed panels and production candidates."""
    config = read_config() if config is None else config
    channel = mining.get("channels", {}).get("ezhit", {})
    archive = {}
    if allow_archive:
        from .enzymind_ezspecificity import prepared_ezspecificity_models

        archive = prepared_ezspecificity_models(mining)

    @cache
    def retrieval_scores():
        input_smiles = channel.get("reaction_input")
        if isinstance(input_smiles, dict):
            input_smiles = input_smiles.get("reaction_smiles")
        reaction = directed_reaction(mining["reaction"].get("smiles"))
        if not reaction or not isinstance(input_smiles, str) or directed_reaction(input_smiles) != reaction:
            return {}
        if channel.get("score_provenance", {}).get("assets") != {asset.name: asset.sha256 for asset in ASSETS}:
            return {}
        return load_ezhit_scores(score_file, channel)[0]

    def existing_ezhit(request):
        scores = retrieval_scores()
        return make_response(request, {row["sequence_id"]: scores[row["sequence_id"]]["probability"]
                                      for row in request["candidates"] if row["sequence_id"] in scores}, source="archive")

    providers = {"EzHit": ModelProvider(IDENTITIES["EzHit"], partial(launch_ezhit, workspace=workspace,
                               prepared=prepared_ezhit, emit=emit), batch_size=512, lookup=existing_ezhit, lookup_source="retrieval")}
    for model in ("CatPred", "EnzymeCAGE", "EZSpecificity"):
        profile = native_profile(config, model)
        identity = IDENTITIES.get(model)
        if identity is None:
            from .enzymind_ezspecificity import IDENTITY as base_identity

            artifact = (profile or {}).get("artifact_sha256", base_identity.artifact_sha256)
            prepared = (profile or {}).get("prepared_bundles", ())
            receipt_sha = input_signature([digest(ROOT / name / "prepared_inputs.json") for name in prepared])[:16] if prepared else "native"
            identity = ModelIdentity(model, "official-logit-complex-v1-" + receipt_sha, artifact, "substrate_match", "model_score")
        old = archive.get(model)
        lookup = None
        if old and (old.identity.artifact_sha256, old.identity.endpoint, old.identity.unit) == (
                identity.artifact_sha256, identity.endpoint, identity.unit):
            def lookup(request, previous=old):
                from .enzymind_runtime import make_request, validate_response

                original = make_request(previous.identity, request["reaction"], request["candidates"])
                rows = validate_response(original, previous.run(original), source="archive")
                return make_response(request, {key: row["score"] for key, row in rows.items() if row["status"] == "ok"}, source="archive")
        providers[model] = ModelProvider(identity, partial(launch_native, profile=profile, workspace=workspace, emit=emit),
                                        batch_size=int((profile or {}).get("batch_size", 32)), lookup=lookup)
    return providers


def workbench_p0_decision(mining, method, *, emit=None, previous=None, refill_missing=False):
    from .enzymind_experts import workbench_decision
    from .enzymind_p0_report import TRACK

    specification = mining["p0_decision_input"]
    score_file = ROOT / specification["score_file"]
    run_root = Path(os.environ.get("ENZYME_MINER_P0_WORKBENCH", P0_ROOT / "workbench")) / mining["run_id"]
    prepared = {**mining, "reaction": with_substrate(mining["reaction"])}
    if previous and "reaction_identity" not in previous:
        previous = {**previous, "reaction_identity": reaction_identity(prepared["reaction"])}
    if previous and refill_missing:
        track = TRACK[method]
        previous = {key: value for key, value in previous.items() if key != track}
        previous["rankings"] = {name: ranking for name, ranking in previous["rankings"].items() if TRACK[name] != track}
    providers = build_p0_providers(prepared, score_file, run_root / "native", emit=emit)
    return workbench_decision(prepared, score_file, model_providers=providers, score_cache=score_cache(run_root / "scores.sqlite3"),
                              candidate_ids=specification["candidate_ids"], method=method, previous=previous)
