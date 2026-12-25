"""Run EnzyMind P0 fixed-panel and workbench acceptance in an isolated directory."""

import argparse
from datetime import datetime
import json
from pathlib import Path

from enzyme_miner.enzymind_p0_panels import a03_ezspec_panel, fixed_panels
from enzyme_miner.enzymind_p0 import build_p0_providers, ezspecificity_inputs, native_profile, prepare_native_job, read_config
from enzyme_miner.enzymind_runtime import make_request
from enzyme_miner.ezhit_remote import configured_profile, prepare_cci_manifest
from enzyme_miner.sources import ROOT, write_json


def prepare_panel_ezhit(output):
    panels = fixed_panels()
    audit = json.loads((ROOT / "results/EnzyMind_minimum_loop/model_integration/a03_score_audit.json").read_text(encoding="utf-8"))
    variants = audit["enzymind_v4_provenance"]["queries"]
    profile = configured_profile()
    if profile is None:
        raise ValueError("No verified EzHit CCI profile is configured")
    manifests = []
    for dataset in ("A00", "A03"):
        selected = {key: value for key, value in panels.items() if value["dataset"] == dataset}
        library = {}
        queries = []
        for query, panel in selected.items():
            for row in panel["candidates"]:
                key = row["sequence_id"]
                library[key] = {name: row[name] for name in ("sequence_id", "accession", "sequence")}
                library[key].update(length=len(row["sequence"]), records=[{"accession": row["accession"]}])
            queries.append({"id": query, "reaction_smiles": panel["reaction"]["smiles"]})
            if dataset == "A03":
                queries.append({"id": query + "_historical_neutral", "reaction_smiles": variants[query]["original_reaction_smiles"]})
        bundle = output / f"ezhit_{dataset.lower()}"
        manifest = bundle / "cci_job.json"
        if not manifest.is_file():
            library_path, query_path = bundle / "library.json", bundle / "queries.json"
            write_json(library_path, {"schema": 1, "complete": True, "accessions": len(library), "excluded": [],
                                     "proteins": library, "source": {"complete": True, "total": len(library)}})
            write_json(query_path, queries)
            prepare_cci_manifest(profile, bundle, library_path, query_path)
            spec = json.loads(manifest.read_text(encoding="utf-8"))
            spec["publish"]["directory"] = bundle.resolve().relative_to(ROOT).as_posix()
            spec["publish"]["files"] = ["status.json", "run_config.json", "fusion.tsv", "checkpoints.tsv", "resume_validation.json"]
            write_json(manifest, spec)
        manifests.append(manifest)
    return manifests


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("prepare-ezhit", "prepare-native", "smoke", "open-v3", "open-v4"), default="smoke")
    parser.add_argument("--output-root", type=Path, default=Path("results/EnzyMind_P0"))
    parser.add_argument("--run-id", default="p0_v2")
    parser.add_argument("--resume", action="store_true", help="Resume exactly the named open-v3 or open-v4 run")
    parser.add_argument("--retry-case", choices=("C1", "C2", "C3", "C4"), help="Verify one new workbench task, retaining its first attempt")
    parser.add_argument("--baseline-only", action="store_true", help="Replay only the four saved open-v3 final cases")
    options = parser.parse_args()
    if options.retry_case and (options.suite not in ("open-v3", "open-v4") or not options.resume or options.baseline_only):
        parser.error("--retry-case requires a resumed full open suite")
    if options.baseline_only and options.suite != "open-v4":
        parser.error("--baseline-only requires open-v4")
    if Path(options.run_id).name != options.run_id or options.run_id in {"", ".", ".."}:
        parser.error("The run ID must be a single directory name")
    output = (options.output_root / options.run_id).resolve()
    if options.suite == "open-v4":
        if options.run_id in {"p0_v2", "p0_v3"}:
            parser.error("Use a new run ID for open-v4")
        if options.resume and not (output / "run.json").is_file():
            parser.error("The named open-v4 run does not exist")
        if output.exists() and not options.resume:
            output = output.with_name(f"{output.name}_{datetime.now():%Y%m%d_%H%M%S_%f}")
        print(f"Open P0 result directory: {output}", flush=True)
        from tools.enzymind_p0_v4 import run_v4

        run_v4(output, baseline_only=options.baseline_only, retry_case=options.retry_case)
        return
    if options.suite == "open-v3":
        if options.run_id == "p0_v2":
            parser.error("open-v3 requires an explicit new --run-id")
        if options.resume and not (output / "run.json").is_file():
            parser.error("The named open-v3 run does not exist")
        if output.exists() and not options.resume:
            output = output.with_name(f"{output.name}_{datetime.now():%Y%m%d_%H%M%S_%f}")
        print(f"Open P0 result directory: {output}", flush=True)
        from tools.enzymind_p0_open import run_open

        run_open(output, retry_case=options.retry_case)
        return
    if options.suite == "prepare-ezhit":
        for path in prepare_panel_ezhit(output):
            print(path, flush=True)
        return
    if options.suite == "prepare-native":
        panels = fixed_panels()
        config = read_config()
        providers = build_p0_providers({"reaction": {}, "union": []}, output / "scores.json", output / "native",
                                       config=config, allow_archive=False)
        for model in ("CatPred", "EnzymeCAGE", "EZSpecificity"):
            profile = native_profile(config, model)
            if profile is None:
                continue
            names = ["cellobiose_hydrolysis", "xylobiose_hydrolysis", "l_alanine_transamination"]
            if model == "EZSpecificity":
                name = "l_alanine_transamination_neutral_substrate"
                panels[name] = a03_ezspec_panel(panels["l_alanine_transamination"])
                names.append(name)
            for name in names:
                panel = panels[name]
                request = make_request(providers[model].identity, panel["reaction"], panel["candidates"])
                if model == "EZSpecificity" and profile.get("prepared_bundles") and not tuple(ezspecificity_inputs(request, profile)):
                    continue
                path = prepare_native_job(request, profile, output / "native" / model / request["request_id"][:24])
                print(model, name, path.relative_to(ROOT).as_posix(), flush=True)
        return
    from tools.enzymind_p0_acceptance import run_smoke

    run_smoke(output)


if __name__ == "__main__":
    main()
