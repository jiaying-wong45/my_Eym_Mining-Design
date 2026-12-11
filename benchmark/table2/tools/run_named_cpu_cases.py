"""Run the independently documented A00 and B01 sequence and family controls."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
import math
from statistics import median
from urllib.request import Request, urlopen
from zipfile import ZipFile

from pyhmmer import plan7

from run_assay_snapshot import assays
from run_mmseqs_panels import CONFIG, ROOT, rank_metrics, search
from run_pfam_panels import PFAM, decode, digital, included
from run_snapshot_baselines import DATA, HISTORY, HISTORICAL_TABLE, OUTPUT, directed, history, records, scores_for
from tools.phase3_ablation import scoped_keys


ARCHIVED_CASE = ROOT / "source/results/phase3_integration_v2/cases/30680"
SOURCES = ROOT / "runs/cpu_formal/reference_sources"
SOURCE_ZIP = ROOT.parents[1] / "my_Eym_Mining-Design-main.zip"


def fetch(path, url):
    SOURCES.mkdir(parents=True, exist_ok=True)
    target = SOURCES / path
    if target.is_file():
        return target.read_bytes()
    for i in range(3):
        try:
            with urlopen(Request(url, headers={"User-Agent": "EnzLoop-benchmark"}), timeout=25) as f:
                value = f.read()
            target.write_bytes(value)
            return value
        except OSError:
            if i == 2:
                raise


def sequence(accession, url, expected=None):
    text = fetch(f"{accession}.fasta", url).decode("ascii")
    assert text.startswith(">"), accession
    residues = "".join(text.splitlines()[1:]).upper()
    key = sha256(residues.encode()).hexdigest()
    if expected and key != expected:
        raise ValueError(f"Reference sequence version changed: {accession}")
    return key, (residues, "reference")


def hmm_profiles(names):
    if PFAM.is_file():
        with gzip.open(PFAM, "rb") as stream, plan7.HMMFile(stream) as archive:
            result = [model for model in archive if decode(model.accession).split(".")[0] in names]
        if {decode(model.accession).split(".")[0] for model in result} == set(names):
            return result
    result = []
    for name in sorted(names):
        url = f"https://www.ebi.ac.uk/interpro/api/entry/pfam/{name}/?annotation=hmm"
        payload = fetch(f"{name}.hmm.gz", url)
        with plan7.HMMFile(BytesIO(gzip.decompress(payload))) as source:
            model, = source
        if decode(model.accession).split(".")[0] != name:
            raise ValueError(f"Unexpected Pfam accession for {name}")
        result.append(model)
    return result


def save(dataset, method, report, query):
    path = OUTPUT / method / dataset
    path.mkdir(parents=True, exist_ok=True)
    (path / "per_query.json").write_text(json.dumps(query, indent=2) + "\n", encoding="utf-8")
    temp = path / "summary.tmp"
    temp.write_text(json.dumps({"method": method, "dataset": dataset, "queries": len(query), **report}, indent=2) + "\n", encoding="utf-8")
    temp.replace(path / "summary.json")
    print(dataset, method, json.dumps(report), flush=True)


def a00():
    with gzip.open(ROOT / "source/results/phase3_final/library_v2/protein_library.json.gz", "rt") as f:
        library = json.load(f)["proteins"]
    scope = scoped_keys(library, "Cellulomonas fimi")
    candidates = {key: (library[key]["sequence"], "candidate") for key in scope}
    name, _, labels = next(row for row in assays("A00") if row[0] == "cellobiose_hydrolysis")
    positive = {key for key, value in labels.items() if value == "detected" and key in scope}
    assert positive, "No A00 independent labels in this scope"
    state = json.loads((ARCHIVED_CASE / "homology_status.json").read_text(encoding="utf-8"))
    settings = json.loads(CONFIG.read_text(encoding="utf-8"))["sequence_thresholds"]
    with ZipFile(HISTORY) as archive:
        refs = {row["UniprotID"]: row["sequence"] for row in records(archive, HISTORICAL_TABLE)
                if row["UniprotID"] in state["seeds"] and row["sequence"]}
    seeds = {}
    for accession, source in state["seeds"].items():
        expected = source["sequence_sha256"]
        old = refs.get(accession, "")
        if old and sha256(old.encode()).hexdigest() == expected:
            seeds[expected] = (old, "reference")
        else:
            key, record = sequence(accession, f"https://rest.uniprot.org/uniprotkb/{accession}.fasta", expected)
            seeds[key] = record
    out = OUTPUT / "R2/A00"
    scores = defaultdict(float)
    for matches in search(out, seeds, candidates, 6, settings).values():
        for key, value in matches.items():
            scores[key] = max(value, scores[key])
    result = rank_metrics(scores, positive, len(scope))
    save("A00", "R2", {"protocol": "cellobiose; literature seeds; frozen C. fimi view", **result}, [result])

    with gzip.open(ARCHIVED_CASE / "homology_candidates.json.gz", "rt", encoding="utf-8") as f:
        raw = json.load(f)
    if isinstance(raw, dict):
        raw = raw["candidates"]
    target_profiles = {e["pfam_accession"] for row in raw for e in row.get("evidence", ())
                       if e.get("type") == "Pfam/HMMER"}
    targets, _ = digital(candidates)
    scores = defaultdict(float)
    for _, hits in included(hmm_profiles(target_profiles), targets, 6):
        for key, value in hits.items():
            scores[key] = max(value, scores[key])
    result = rank_metrics(scores, positive, len(scope))
    save("A00", "R3", {"protocol": "cellobiose; literature-seed families; frozen C. fimi view", **result}, [result])


def mean_activity(archive, suffix, catalogue):
    path = f"B01_PpEST_CSIRO/PpEST_activity_{suffix}.csv"
    with archive.open(path) as f, TextIOWrapper(f, encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(line for line in stream if not line.startswith("#") and line.strip())
        return {catalogue[row["accession"]]: float(row["mean"]) for row in rows if row["accession"] in catalogue
                and row["mean"] and math.isfinite(float(row["mean"]))}


def b01_inputs():
    with ZipFile(DATA / "测试集.zip") as archive:
        with archive.open("B01_PpEST_CSIRO/PpEST_sequences.csv") as f, TextIOWrapper(f, encoding="utf-8-sig", newline="") as stream:
            rows = csv.DictReader(line for line in stream if not line.startswith("#") and line.strip())
            records = {row["accession"]: row["sequence"].strip().upper() for row in rows if row["sequence"].strip()}
        by_accession = {key: sha256(seq.encode()).hexdigest() for key, seq in records.items()}
        candidates = {by_accession[key]: (seq, "candidate") for key, seq in records.items()}
        measured = {suffix: mean_activity(archive, suffix, by_accession) for suffix in ("acetate", "butyrate", "octanoate")}
    with ZipFile(SOURCE_ZIP) as project:
        path = "my_Eym_Mining-Design-main/results/phase3_ablation_final/fixed_b01_ppest/input_receipt.json"
        reactions = json.loads(project.read(path))["native_quantitative_assays"]
    return candidates, measured, reactions


def b01(annotation_only=False):
    candidates, measured, reactions = b01_inputs()
    reference = history()
    for method in ("R0",) if annotation_only else ("R0", "R1"):
        scores = {k: scores_for(method, directed(reactions[f"pnp_{k}_hydrolysis"]["reaction_smiles"]), candidates.keys(), reference) or {}
                  for k in measured}
        quant(method, measured, scores)
    if annotation_only:
        return

    refs = dict([sequence("K6PE87", "https://rest.uniprot.org/uniprotkb/K6PE87.fasta"),
                 sequence("ASS99547.1", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=ASS99547.1&rettype=fasta&retmode=text")])
    for key in refs.keys() & candidates.keys():
        del candidates[key]
        for observations in measured.values():
            observations.pop(key, None)
    settings = json.loads(CONFIG.read_text(encoding="utf-8"))["sequence_thresholds"]
    scores = defaultdict(float)
    for values in search(OUTPUT / "R2/B01", refs, candidates, 6, settings).values():
        for key, value in values.items(): scores[key] = max(value, scores[key])
    quant("R2", measured, {k: scores for k in measured})

    reference_record = json.loads(fetch("K6PE87.json", "https://rest.uniprot.org/uniprotkb/K6PE87.json"))
    families = {row["id"] for row in reference_record.get("uniProtKBCrossReferences", ()) if row["database"] == "Pfam"}
    families.add("PF00657")
    targets, _ = digital(candidates)
    scores = defaultdict(float)
    for _, hits in included(hmm_profiles(families), targets, 6):
        for key, value in hits.items(): scores[key] = max(value, scores[key])
    quant("R3", measured, {k: scores for k in measured})


def quant(method, measured, predicted):
    result = []
    for name, activities in measured.items():
        scores = predicted[name]
        best = sorted(activities.keys() & scores.keys(), key=lambda key: (-scores[key], key))[:10]
        result.append({"substrate": name, "measured": len(activities), "retrieved_measured": len(activities.keys() & scores.keys()),
                       "top10_measured": len(best), "median_top10_mean_maxv": median(activities[k] for k in best) if best else None})
    save("B01", method, {"protocol": "PpEST author continuous mean MaxV; fixed measured candidates",
                        "metrics": result, "recall_at_100": None,"recall_at_500": None}, result)


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        tasks = {"A00": pool.submit(a00), "B01": pool.submit(b01)}
        failures = []
        for dataset, job in tasks.items():
            try:
                job.result()
            except Exception as error:
                print(dataset, type(error).__name__, str(error), flush=True)
                failures.append(dataset)
        if failures:
            raise SystemExit("Failed controls: " + ", ".join(failures))
