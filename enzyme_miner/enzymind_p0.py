"""Shared runtime registry for the four native P0 experts."""

import csv
from functools import cache, partial
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from .checkpoints import input_signature
from .chemistry import canonical_molecule
from .enzymind_runtime import (ExactScoreCache, ModelBatch, ModelIdentity, ModelProvider, make_request, make_response,
                               reaction_identity, validate_response)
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
    if configured := os.environ.get("ENZYME_MINER_P0_CONFIG"):
        path = Path(configured)
        return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    path = P0_ROOT / "resources/runtime.json"
    config = json.loads(path.read_text(encoding="utf-8")) if path.is_file() else {}
    overlay = P0_ROOT / "open_resources/runtime.json"
    if overlay.is_file():
        for model, options in json.loads(overlay.read_text(encoding="utf-8")).items():
            config[model] = {**config.get(model, {}), **options}
    return config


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
        profile = config[model]
        if not (profile.get("remote_python") or profile.get("local_python")):
            return None
        if model == "EZSpecificity" and profile.get("prepared_roots"):
            discovered = [(marker.parent.resolve().relative_to(ROOT).as_posix())
                          for root in profile["prepared_roots"] for marker in sorted((ROOT / root).glob("*/prepared_inputs.json"))]
            profile = {**profile, "prepared_bundles": list(dict.fromkeys([*profile.get("prepared_bundles", ()), *discovered]))}
        return profile
    except KeyError:
        return None


def ezspecificity_inputs(request, profile):
    target = request["reaction"].get("substrate_smiles")
    sequences = {row["sequence"] for row in request["candidates"]}
    for name in profile.get("prepared_bundles", ()):
        bundle = ROOT / name
        marker = bundle / "prepared_inputs.json"
        try:
            names = json.loads(marker.read_text(encoding="utf-8"))["files"]
            with (bundle / "Enzymes.csv").open(newline="", encoding="utf-8-sig") as stream:
                enzymes = [row["Protein sequence"] for row in csv.DictReader(stream)]
            with (bundle / "Substrates.csv").open(newline="", encoding="utf-8-sig") as stream:
                substrates = [canonical_molecule(row["Substrate_SMILES"]) for row in csv.DictReader(stream)]
            with (bundle / "testing_datas.csv").open(newline="", encoding="utf-8-sig") as stream:
                docks = {int(row["Dock Index"]) for row in csv.DictReader(stream)
                         if (substrate := substrates[int(row["Substrate Index"])]) and substrate[0] == target
                         and enzymes[int(row["Enzyme Index"])] in sequences}
        except (OSError, ValueError, KeyError, IndexError):
            continue
        if not docks:
            continue
        paths = [marker, *(bundle / entry for entry in names)]
        for dock in sorted(docks):
            paths.extend((bundle / "Structure" / folder / f"{dock}.{suffix}") for folder, suffix in
                         (("complex", "pdb"), ("str_tmp_data/pocket", "pdb"), ("str_tmp_data/ligand", "sdf")))
        yield bundle, [path for path in paths if path.is_file()]


def exact_complexes(request, profile):
    substrate = request["reaction"].get("substrate_smiles")
    if not substrate or not profile.get("complex_manifest"):
        return []
    candidates = {row["sequence"] for row in request["candidates"]}
    manifest = ROOT / profile["complex_manifest"]
    if not manifest.is_file():
        return []
    pairs = []
    with manifest.open(newline="", encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            if row["structure_sequence"] not in candidates:
                continue
            canonical = canonical_molecule(row["structure_smiles"])
            path = (manifest.parent / row["complex_pdb"]).resolve()
            if (canonical and canonical[0] == substrate and path.is_relative_to(ROOT) and path.is_file()
                    and digest(path) == row["complex_sha256"]):
                pairs.append((row, path))
    return pairs


def prepare_native_job(request, profile, folder, *, context=None):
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
                                                 "enzymind_ezspec_worker.py", "enzymind_cage_open.py")]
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
        if pairs := exact_complexes(request, profile):
            staged = folder / "complex_inputs.csv"
            fields = ("complex_pdb", "complex_sha256", "structure_sequence", "structure_smiles")
            with staged.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                for row, path in pairs:
                    writer.writerow({**{name: row[name] for name in fields if name != "complex_pdb"},
                                     "complex_pdb": Path(os.path.relpath(path, folder)).as_posix()})
                    inputs.append(relative(path))
            inputs.append(relative(staged))
            features.extend(("--complexes", relative(staged)))
            if profile.get("complex_adapter"):
                adapter = ROOT / profile["complex_adapter"]
                inputs.append(relative(adapter))
                features.extend(("--ezspecificity-adapter", relative(adapter)))
    if request["model"]["name"] == "EnzymeCAGE" and profile.get("prepare_missing"):
        context = context or {}
        selections = {}
        for candidate in request["candidates"]:
            key = candidate["sequence_id"]
            values = context.get(key, {})
            aliases = [name.removeprefix("UniRef90_").removeprefix("UniRef50_") for name in
                       [values.get("accession") or "", *values.get("accessions", ())]]
            aliases = list(dict.fromkeys(name for name in aliases if re.fullmatch(r"[A-Z][0-9][A-Z0-9]{3}[0-9](?:[A-Z0-9]{4})?", name)))
            coordinates = []
            for name in aliases:
                coordinates.extend(sorted((ROOT / "data/raw").glob(f"AF-{name}-*-model_v*.pdb"), reverse=True)[:1])
            selections[key] = {"accessions": aliases, "structures": [relative(path) for path in coordinates]}
            inputs.extend(relative(path) for path in coordinates)
        manifest_path = folder / "cage_candidates.json"
        write_json(manifest_path, selections)
        inputs.append(relative(manifest_path))
        features.extend(("--cage-candidates", relative(manifest_path)))
    base = ["-u", "-m", "tools.enzymind_p0_worker", "--request", relative(request_path), "--out", relative(output), *features]
    def device_args(device):
        arguments = list(profile.get(device + "_args", ()))
        if request["model"]["name"] == "CatPred":
            for setting, flag in (("esm_cache", "--esm-cache"), ("generated_features", "--catpred-feature-cache")):
                if value := profile.get(setting, {}).get(device):
                    arguments.extend((flag, value))
        return arguments

    spec = {"inputs": list(dict.fromkeys(inputs)), "output": relative(output), "p0_resource_signature": resource_signature(profile),
            "remote": ["env", f"PYTHONPATH={relative(frozen_path)}", profile.get("remote_python", "python"), *base,
                       "--device", "cuda", *profile.get("common_args", []), *device_args("remote")],
            "local": [profile.get("local_python", sys.executable), *base, "--device", "cpu",
                      *profile.get("common_args", []), *device_args("local")],
            "publish": {"directory": relative(folder) + "/published", "files": ["receipt.json", "response.json"]}}
    spec["resume_remote"] = True
    spec["native_stop"] = True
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


def resource_signature(profile):
    files = [ROOT / path / "prepared_inputs.json" for path in profile.get("prepared_bundles", ())]
    if features := profile.get("features"):
        files.append(ROOT / features)
    if complex_file := profile.get("complex_manifest"):
        files.append(ROOT / complex_file)
    return input_signature([profile, {path.as_posix(): digest(path) for path in files if path.is_file()}])


def native_outputs(request, workspace):
    root = workspace / request["model"]["name"]
    for response in sorted(root.glob("*/result/response.json")):
        folder = response.parent.parent
        try:
            original = json.loads((folder / "request.json").read_text(encoding="utf-8"))
            if original["model"] != request["model"] or original["reaction"] != request["reaction"]:
                continue
            receipt = json.loads((response.parent / "receipt.json").read_text(encoding="utf-8"))
            if receipt["request_id"] != original["request_id"] or receipt["response_sha256"] != digest(response):
                continue
            results = validate_response(original, json.loads(response.read_text(encoding="utf-8")), source="live")
            spec = json.loads((folder / "cci_job.json").read_text(encoding="utf-8"))
        except (OSError, KeyError, ValueError, TypeError):
            continue
        yield results, spec.get("p0_resource_signature")


def launch_native(request, profile, workspace, emit=None, retry_missing=False, context=None):
    if profile is None:
        reason = ("missing_exact_enzyme_substrate_complex" if request["model"]["name"] == "EZSpecificity"
                  else "native_runtime_not_configured")
        return failure(request, reason)
    if (request["model"]["name"] == "EZSpecificity" and profile.get("prepared_bundles")
            and not tuple(ezspecificity_inputs(request, profile)) and not exact_complexes(request, profile)):
        return failure(request, "missing_exact_enzyme_substrate_complex")
    signature = resource_signature(profile)
    ids = {row["sequence_id"] for row in request["candidates"]}
    found, absent = {}, {}
    for outcomes, available_assets in native_outputs(request, workspace):
        for key in ids & outcomes.keys():
            item = outcomes[key]
            if item["status"] == "ok":
                found[key] = item["score"]
            elif signature == available_assets and not retry_missing:
                absent[key] = item["reason"]
    missing = ids - found.keys() - absent.keys()
    if not missing:
        return ModelBatch(make_response(request, found, source="live", failures={key: absent[key] for key in ids - found.keys()}), frozenset(), 0)
    exact = make_request(ModelIdentity(**request["model"]), request["reaction"],
                         [row for row in request["candidates"] if row["sequence_id"] in missing])
    root = workspace / request["model"]["name"]
    folder = root / exact["request_id"][:24]
    if (folder / "cci_job.json").is_file() and (folder / "result/response.json").is_file():
        # Preserve the prior receipt. A changed resource set gets a job for the unresolved subset only.
        attempts = sorted(root.glob(exact["request_id"][:24] + "-*"))
        suffix = f"{signature[:8]}-{len(attempts) + 1}" if retry_missing else signature[:8]
        folder = root / (exact["request_id"][:24] + "-" + suffix)
    response = folder / "result/response.json"
    existing = response.is_file()
    if not existing:
        manifest = prepare_native_job(exact, profile, folder, context=context)
        launch_job(manifest, emit=emit)
    fresh = frozenset()
    if response.is_file():
        receipt = json.loads((response.parent / "receipt.json").read_text(encoding="utf-8"))
        if receipt["request_id"] != exact["request_id"] or receipt["response_sha256"] != digest(response):
            raise ValueError("Native scoring receipt differs from the requested batch")
        outcomes = validate_response(exact, json.loads(response.read_text(encoding="utf-8")), source="live")
        new = {key: item["score"] for key, item in outcomes.items() if item["status"] == "ok"}
        found.update(new)
        absent.update({key: item["reason"] for key, item in outcomes.items() if item["status"] != "ok"})
        if not existing:
            fresh = frozenset(new)
    failures = {key: absent.get(key, "native_job_pending_or_failed") for key in ids - found.keys()}
    return ModelBatch(make_response(request, found, source="live", failures=failures), fresh, 0 if existing else len(missing))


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


def build_p0_providers(mining, score_file, workspace, *, config=None, prepared_ezhit=(), allow_archive=True, emit=None, retry_missing=False):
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
        if identity and (recipe := (profile or {}).get("feature_revision")):
            identity = ModelIdentity(model, f"{identity.revision}-{recipe}", identity.artifact_sha256, identity.endpoint, identity.unit)
        if identity is None:
            from .enzymind_ezspecificity import IDENTITY as base_identity

            artifact = (profile or {}).get("artifact_sha256", base_identity.artifact_sha256)
            prepared = (profile or {}).get("prepared_bundles", ())
            receipts = [digest(marker) for name in prepared if (marker := ROOT / name / "prepared_inputs.json").is_file()]
            receipt_sha = input_signature(receipts)[:16] if receipts else "native"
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
        providers[model] = ModelProvider(identity, partial(launch_native, profile=profile, workspace=workspace, emit=emit,
                                                          retry_missing=retry_missing,
                                                          context={row["sequence_id"]: row for row in mining.get("union", ())} if model == "EnzymeCAGE" else None),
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
    providers = build_p0_providers(prepared, score_file, run_root / "native", emit=emit, retry_missing=refill_missing)
    return workbench_decision(prepared, score_file, model_providers=providers, score_cache=score_cache(run_root / "scores.sqlite3"),
                              candidate_ids=specification["candidate_ids"], method=method, previous=previous)
