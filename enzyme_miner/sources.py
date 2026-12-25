"""Download and validate bounded snapshots of public research datasets."""

import argparse
import hashlib
import json
import os
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from tempfile import mkstemp
from time import monotonic, sleep
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import ProxyHandler, Request, build_opener, getproxies
from uuid import uuid4
from zipfile import is_zipfile

ROOT = Path(__file__).resolve().parent.parent
RAW = Path(os.environ.get("ENZYME_MINER_RAW_CACHE", ROOT / "data" / "raw"))
NETWORK_CONFIG = ROOT / "data" / "network.local.json"
CASES = json.loads(Path(__file__).with_name("cases.json").read_text(encoding="utf-8"))
UNIPROT = "https://rest.uniprot.org/uniprotkb"
QUERY_ONLY = "query_only"
UNIPROT_KEYS = {f"https://rest.uniprot.org/{database}/search?": field for database, field in
                (("uniprotkb", "primaryAccession"), ("uniref", "id"), ("uniparc", "uniParcId"))}
QUERY_BATCH_SIZE = 40
ENZYME_TERMS = {
    "3.1.1.113": {
        "names": ("ethyl acetate hydrolase", "acetate esterase", "acetate ester hydrolase"),
        "function": ("hydrolysis of ethyl acetate",),
        "substrates": ("ethyl acetate",),
        "related_names": ("carboxyl esterase", "carboxyl ester hydrolase"),
    },
    "3.2.1.21": {
        "names": ("beta-glucosidase", "beta-D-glucoside glucohydrolase", "cellobiase"),
        "function": ("cellobiose hydrolysis",),
        "substrates": ("cellobiose",),
    },
}
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
LITERATURE_ALTERNATIVES = "literature_glycerol_alternatives.fasta"
RHEA_HEADERS = {
    "rhea-reactions.tsv": {"Reaction identifier", "Equation", "EC number", "ChEBI identifier", "ChEBI name"},
    "rhea-directions.tsv": {"RHEA_ID_MASTER", "RHEA_ID_LR", "RHEA_ID_RL", "RHEA_ID_BI"},
    "rhea2uniprot_sprot.tsv": {"RHEA_ID", "DIRECTION", "MASTER_ID", "ID"},
    "rhea2ec.tsv": {"RHEA_ID", "DIRECTION", "MASTER_ID", "ID"},
    "rhea2kegg_reaction.tsv": {"RHEA_ID", "DIRECTION", "MASTER_ID", "ID"},
    "chebi_pH7_3_mapping.tsv": {"CHEBI", "CHEBI_PH7_3", "ORIGIN"},
}


def digest(path):
    with path.open("rb") as handle:
        if hasattr(hashlib, "file_digest"):
            return hashlib.file_digest(handle, "sha256").hexdigest()
        checksum = hashlib.sha256()
        for block in iter(lambda: handle.read(2**20), b""):
            checksum.update(block)
        return checksum.hexdigest()


def readable_archive(directories, filenames):
    """Select a readable copy before the caller verifies its contents and checksums."""
    denied = None
    for directory in directories:
        try:
            for name in filenames:
                # Windows can return file metadata even when the content is inaccessible.
                with (directory / name).open("rb") as stream:
                    stream.read(1)
        except (FileNotFoundError, NotADirectoryError):
            continue
        except PermissionError as error:
            denied = error
            continue
        return directory
    if denied is not None:
        raise denied
    return None


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    # Use a short sibling filename so deep Windows checkpoints can be written atomically.
    fd, filename = mkstemp(dir=path.parent, prefix=".", suffix=".tmp")
    temp = Path(filename)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(value, handle, ensure_ascii=False, indent=2, allow_nan=False)
            handle.write("\n")
        for delay in (0.02, 0.05, 0.1, 0.2):
            try:
                os.replace(temp, path)
                break
            except PermissionError as error:
                if getattr(error, "winerror", None) not in {5, 32, 33}:
                    raise
                sleep(delay)
        else:
            os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def uniprot_search(query, size):
    return UNIPROT + "/search?" + urlencode({
        "query": query, "format": "json", "size": size,
    })


def search_vocabulary(step):
    ecs = tuple(dict.fromkeys(ec for ec in [*step.get("lookup", ()), *step.get("ec", ()), *step.get("related_ec", ())]
                              if re.fullmatch(r"(?:\d+\.){3}[\d-]+", ec)))
    values = {"names": list(step.get("terms", ())), "function": list(step.get("functional_keywords", ())),
              "substrates": list(step.get("reaction_keywords", ())), "related_names": []}
    values["names"].extend(step.get("synonyms", ()))
    for ec in ecs:
        for key, terms in ENZYME_TERMS.get(ec, {}).items():
            values[key].extend(terms)
    mapped = step.get("ec_retrieval", {}).get("rhea_mapped_ec", ())
    effective_ecs = tuple(dict.fromkeys([*ecs, *mapped]))
    return effective_ecs, {key: tuple(dict.fromkeys(term.strip() for term in terms if term.strip()))
                           for key, terms in values.items()}


def quoted_term(term):
    return '"' + " ".join(term.replace('"', " ").replace("\\", " ").split()) + '"'


def name_clauses(names, functions):
    return [*(f"protein_name:{quoted_term(term)}" for term in names),
            *(f"cc_function:{quoted_term(term)}" for term in functions)]


def queries(step, size, species=""):
    if step["role"] == "chemical":
        return []
    ecs, terms = search_vocabulary(step)
    alternatives = [f"ec:{ec}" for ec in ecs]
    alternatives += [f"rhea:{rhea}" for rhea in [*step.get("rhea", ()), *step.get("related_rhea", ())]]
    alternatives.extend(name_clauses(terms["names"], terms["function"]))
    alternatives += [f"accession:{accession}" for accession in step.get("seed_homolog_accessions", ())]
    if not alternatives:
        return []
    # Leave the literature reference identifiers out of the discovery query.
    restriction = ""
    if species:
        escaped = species.replace("\\", "\\\\").replace('"', '\\"')
        restriction = f' AND organism_name:"{escaped}"'
    alternatives = list(dict.fromkeys(alternatives))
    return [("catalogue", uniprot_search(
        f"({' OR '.join(alternatives[start:start + QUERY_BATCH_SIZE])}){restriction} AND NOT taxonomy_id:10239", size))
            for start in range(0, len(alternatives), QUERY_BATCH_SIZE)]


def candidate_catalogue_job(key, step, size=500, species=""):
    urls = [url for _, url in queries(step, size, species)]
    return (f"{key}_{step['id']}_catalogue.json", urls, "UniProt CC BY 4.0") if urls else None


def fetch_catalogue(name, urls, refresh):
    from .uniprot_paging import collect_pages, json_records

    path = RAW / name
    by_accession, channels, pages, errors, conflicts = {}, [], [], [], []
    cached_pages = 0
    for index, url in enumerate(urls, 1):
        field = next(value for prefix, value in UNIPROT_KEYS.items() if url.startswith(prefix))
        result = collect_pages(url, RAW / "uniprot_pages", "application/json", json_records,
                               lambda row: row[field], refresh=refresh)
        records = result.pop("records")
        pages.extend(result.pop("pages"))
        cached_pages += result.pop("cached_pages")
        channels.append({"query_url": url, "downloaded": len(records), **result})
        if result["error"]:
            errors.append(result["error"])
        for record in records:
            accession = record[field]
            if accession not in by_accession:
                by_accession[accession] = (record, [index])
                continue
            previous, searches = by_accession[accession]
            if previous == record:
                searches.append(index)
            else:
                conflicts.append({"accession": accession, "query_batch": index, "conflicting_record": record})
    releases = {row["release"] for row in channels if row["release"]}
    if len(releases) > 1:
        errors.append({"reason": "UniProt query batches used different releases"})
    if conflicts:
        errors.append({"reason": "Duplicate accessions returned conflicting records", "count": len(conflicts)})
    complete = len(releases) == 1 and not errors and all(row["complete"] for row in channels)
    records = [{**row, "_retrieval_batches": indices} for row, indices in by_accession.values()] if len(urls) > 1 else [
        row for row, _ in by_accession.values()]
    coverage = {"release": next(iter(releases)) if len(releases) == 1 else None,
                "total": len(records) if complete else channels[0]["total"] if len(urls) == 1 else None,
                "complete": complete, "pages": pages, "cached_pages": cached_pages, "page_count": len(pages),
                "downloaded": len(records), "batch_downloaded": sum(row["downloaded"] for row in channels),
                "overlap_accession_records": sum(len(indices) - 1 for _, indices in by_accession.values()),
                "error": errors[0] if errors else None, "channels": channels, "conflicts": conflicts}
    doc = {"results": records, "retrieval": coverage}
    write_json(path, doc)
    receipt = {"file": name, "requested_url": urls[0], "query_urls": urls, "bytes": path.stat().st_size, "sha256": digest(path),
               "license": "UniProt CC BY 4.0", "release": coverage["release"], "total_hits": coverage["total"],
               "downloaded": len(records), "complete": coverage["complete"], "page_count": coverage["page_count"],
               "cache_hit": coverage["complete"] and coverage["cached_pages"] == coverage["page_count"]}
    if not coverage["complete"]:
        receipt["errors"] = errors
    write_json(path.with_name(path.name + ".meta.json"), receipt)
    return receipt


def valid(path, suffix, name=None):
    if not path.is_file() or not path.stat().st_size:
        return False
    with path.open("rb") as handle:
        head = handle.read(2048).lstrip()
    if name and (name in RHEA_HEADERS or name.startswith("rhea-lookup-")):
        lines = head.decode("utf-8-sig", errors="replace").splitlines()
        headers = RHEA_HEADERS.get(name, RHEA_HEADERS["rhea-reactions.tsv"])
        return bool(lines and headers.issubset(lines[0].split("\t"))
                    and (len(lines) > 1 or name.startswith("rhea-lookup-")))
    if suffix == ".json":
        try:
            doc = json.loads(path.read_text(encoding="utf-8"))
            return isinstance(doc, (dict, list)) and not (
                isinstance(doc, dict) and ("messages" in doc or (name and name.startswith("compound_") and "error" in doc))
            )
        except (UnicodeError, ValueError):
            return False
    if suffix in {".zip", ".xlsx"}:
        return is_zipfile(path)
    if suffix == ".pdf":
        return head.startswith(b"%PDF")
    if suffix == ".xml":
        marker = b"<PubmedArticleSet" if name and name.startswith("site_review_pubmed_") else b"<article"
        with path.open("rb") as handle:
            return marker in handle.read(10000)
    if suffix == ".jsonl":
        return head.startswith(b"{")
    if suffix == ".fasta":
        return head.startswith(b">")
    if suffix == ".ft":
        return head.startswith(b">Feature ")
    if suffix == ".pdb":
        return any(line.startswith(b"ATOM  ") for line in path.read_bytes().splitlines())
    if suffix == ".cif":
        return head.startswith(b"data_")
    if suffix in {".csv", ".tsv"}:
        return not head.startswith(b"<") and (b"," if suffix == ".csv" else b"\t") in head.splitlines()[0]
    return True


def https_proxy():
    system_proxy = getproxies().get("https")
    if system_proxy:
        return system_proxy
    try:
        settings = json.loads(NETWORK_CONFIG.read_text(encoding="utf-8"))
        return settings.get("https_proxy")
    except (OSError, ValueError, AttributeError):
        return None


def download_through_proxy(url, destination, accept, timeout, proxy):
    opener = build_opener(ProxyHandler({"https": proxy}))
    request = Request(url, headers={"User-Agent": "enzyme_miner/1.0", "Accept": accept})
    deadline = monotonic() + timeout
    with opener.open(request, timeout=min(timeout, 15)) as response, destination.open("wb") as output:
        while chunk := response.read1(1024 * 1024):
            if monotonic() > deadline:
                raise TimeoutError("HTTPS 下载超时")
            output.write(chunk)
        return str(response.headers)


def fetch(name, urls, license_note, refresh=False, *, timeout=None):
    if name.endswith("_catalogue.json") and urls and all(url.startswith(tuple(UNIPROT_KEYS)) for url in urls):
        return fetch_catalogue(name, urls, refresh)
    RAW.mkdir(parents=True, exist_ok=True)
    path = RAW / name
    meta = RAW / (name + ".meta.json")
    if not refresh and path.exists() and meta.exists() and valid(path, path.suffix, name):
        old = json.loads(meta.read_text(encoding="utf-8"))
        if old.get("requested_url") in urls and old.get("sha256") == digest(path):
            return {**old, "cache_hit": True}
    errors = []
    if timeout is None:
        timeout = 360 if name in {
            "kcat.csv", "catpred_archive.zip", "train_promelt_seq.csv", "test_promelt_seq.csv",
            "PSI_Biology_solubility_trainset.csv", "rhea-reactions.tsv",
        } else 80
    proxy = https_proxy()
    for url in urls:
        temp = RAW / f".{name}.{uuid4().hex}.part"
        header = temp.with_suffix(".headers")
        accept = "*/*"
        if "api.github.com/repos/" in url and "/contents/" in url:
            accept = "application/vnd.github.raw+json"
        if "www.ebi.ac.uk/proteins/api/proteins/" in url:
            accept = "application/json"
        try:
            headers = None
            if proxy and url.startswith("https://"):
                try:
                    headers = download_through_proxy(url, temp, accept, timeout, proxy)
                except HTTPError as exc:
                    errors.append({"url": url, "error": f"HTTP Error {exc.code}: {exc.reason}"})
                    continue
                except (OSError, ValueError) as exc:
                    errors.append({"url": url, "error": f"HTTPS 代理请求失败：{exc}"})
            if headers is None:
                result = subprocess.run(
                    ["curl", "-4", "--fail", "--location", "--silent", "--show-error", "--compressed",
                     "--user-agent", "enzyme_miner/1.0", "--header", f"Accept: {accept}",
                     "--connect-timeout", "9", "--max-time", str(timeout), "--retry", "1",
                     "--dump-header", str(header), "--output", str(temp), url],
                    capture_output=True, encoding="utf-8", errors="replace",
                    timeout=timeout * 2 + 30, check=False,
                )
                if result.returncode:
                    errors.append({"url": url, "error": result.stderr.strip() or f"curl {result.returncode}"})
                    continue
                headers = header.read_text(encoding="latin1")
            if not valid(temp, path.suffix, name):
                errors.append({"url": url, "error": "文件格式校验失败"})
                continue
            release = re.findall(r"^x-uniprot-release:\s*([^\r\n]+)", headers, re.I | re.M)
            total = re.findall(r"^x-total-results:\s*(\d+)", headers, re.I | re.M)
            timestamp = datetime.now().astimezone().isoformat(timespec="seconds")
            os.replace(temp, path)
            record = {
                "file": name, "requested_url": url, "retrieved_at": timestamp,
                "bytes": path.stat().st_size, "sha256": digest(path), "license": license_note,
                "release": release[-1] if release else None,
                "total_hits": int(total[-1]) if total else None,
            }
            write_json(meta, record)
            return record
        except (OSError, subprocess.TimeoutExpired) as exc:
            errors.append({"url": url, "error": str(exc)})
        finally:
            temp.unlink(missing_ok=True)
            header.unlink(missing_ok=True)
    return {"file": name, "errors": errors, "cached_file_exists": path.exists()}


def knowledge_jobs(case_keys, size):
    for case_key in case_keys:
        for step in CASES[case_key]["steps"]:
            if job := candidate_catalogue_job(case_key, step, size):
                yield job


def rhea_table_job(filename):
    return filename, [
        f"https://ftp.expasy.org/databases/rhea/tsv/{filename}",
        f"https://ftp.ebi.ac.uk/pub/databases/rhea/tsv/{filename}",
    ], "Rhea CC BY 4.0"


def reference_jobs():
    yield "ctp.xml", [EPMC + "PMC10992187/fullTextXML"], "CC BY 4.0"
    yield "ctp_supp.zip", [EPMC + "PMC10992187/supplementaryFiles"], "随论文附录"
    yield "penicillin_search.json", [
        EPMC + "search?" + urlencode({"query": "DOI:10.1038/s41467-026-72466-w", "format": "json"}),
    ], "Europe PMC 元数据"
    for filename in ("rhea2ec.tsv", "rhea-directions.tsv"):
        yield rhea_table_job(filename)


def model_jobs():
    yield "catpred_metadata.json", [
        "https://huggingface.co/api/datasets/RosettaCommons/CatPred-DB",
    ], "参见数据集说明"
    yield "catpred_db_tree.json", [
        "https://api.github.com/repos/maranasgroup/CatPred-DB/git/trees/main?recursive=1",
    ], "参见作者数据许可"
    yield "fireprot.jsonl", [
        "https://loschmidt.chemi.muni.cz/fireprotdb/api/search?format=jsonl&sort=",
    ], "参见 FireProtDB 使用条款"
    yield "fireprot_sample.json", [
        "https://loschmidt.chemi.muni.cz/fireprotdb/api/search?format=json&limit=500&sort=",
    ], "FireProtDB 分页样本，参见数据库使用条款"
    yield "soluprot_page.html", [
        "https://loschmidt.chemi.muni.cz/soluprotmutdb/",
    ], "参见 SoluProtMutDB 使用条款"
    yield "soluprot.zip", [
        "https://loschmidt.chemi.muni.cz/soluprot/?f=soluprot_data.zip",
    ], "参见 SoluProt 使用条款"


def stability_jobs():
    base = "https://zenodo.org/records/20067528/files/"
    for file in ("train_promelt_seq.csv", "test_promelt_seq.csv", "FIREPROT.csv"):
        yield file, [base + file + "?download=1", base + file], "TmProt 作者数据，参见 Zenodo 记录"


def solubility_jobs():
    base = "https://services.healthtech.dtu.dk/services/NetSolP-1.0/data/"
    for file in ("PSI_Biology_solubility_trainset.csv", "NESG_testset.csv"):
        yield file, [base + file], "NetSolP 作者划分，参见公开数据说明"


def literature_details_jobs():
    path = RAW / "penicillin_search.json"
    if not path.exists():
        return
    search = json.loads(path.read_text(encoding="utf-8"))
    for item in search.get("resultList", {}).get("result", []):
        pmc = item.get("pmcid")
        if pmc and re.fullmatch(r"PMC\d+", pmc):
            yield "penicillin.xml", [EPMC + f"{pmc}/fullTextXML"], "CC BY 4.0"
            yield "penicillin_supp.zip", [EPMC + f"{pmc}/supplementaryFiles"], "随论文附录"
            return


def model_table_jobs():
    metadata = RAW / "catpred_metadata.json"
    urls = []
    if metadata.exists():
        info = json.loads(metadata.read_text(encoding="utf-8"))
        revision = info.get("sha", "main")
        for item in info.get("siblings", []):
            path = item["rfilename"]
            if path.endswith("/kcat-random_trainvaltest.csv"):
                urls.append(f"https://huggingface.co/datasets/RosettaCommons/CatPred-DB/resolve/{revision}/{path}")
    tree_file = RAW / "catpred_db_tree.json"
    if tree_file.exists():
        tree = json.loads(tree_file.read_text(encoding="utf-8"))
        for item in tree.get("tree", []):
            path = item["path"]
            if path.endswith("/kcat-random_trainvaltest.csv"):
                urls.extend(catpred_urls(tree, path))
        yield "catpred_archive.zip", [
            f"https://api.github.com/repos/maranasgroup/CatPred-DB/zipball/{tree['sha']}",
            f"https://codeload.github.com/maranasgroup/CatPred-DB/zip/{tree['sha']}",
        ], "CatPred-DB 作者存档，参见数据许可"
    if urls:
        yield "kcat.csv", urls, "参见 CatPred-DB 数据授权及上游数据库条款"
    if tree_file.exists():
        for cluster in (40, 80):
            filename = f"kcat-seq_test_sequence_{cluster}cluster.csv"
            yield f"kcat_ood{cluster}.csv", catpred_urls(tree, f"datasets/splits/{filename}"), (
                "参见 CatPred-DB 数据授权及上游数据库条款"
            )


def catpred_urls(tree, path):
    sha = tree["sha"]
    return [
        f"https://api.github.com/repos/maranasgroup/CatPred-DB/contents/{path}?ref={sha}",
        f"https://raw.githubusercontent.com/maranasgroup/CatPred-DB/{sha}/{path}",
        f"https://media.githubusercontent.com/media/maranasgroup/CatPred-DB/{sha}/{path}",
    ]


def ncbi_protein_references(record):
    from .ncbi_candidates import xref_links

    return sorted({identifier for _, identifier, _ in xref_links(record) if identifier})


def literature_sequence_jobs(steps):
    bundles = {
        s["sequence_snapshot"]: ",".join(s["sequence_accessions"])
        for s in steps if s.get("sequence_snapshot")
    }
    if any(step.get("alternatives") and not step.get("alternative_sequence_snapshot") for step in steps):
        from .reactions import LITERATURE

        alternatives = [item for step in LITERATURE if not step.get("alternative_sequence_snapshot")
                        for item in step.get("alternatives", [])]
        bundles[LITERATURE_ALTERNATIVES] = ",".join(item["accession"] for item in alternatives
                                                   if item.get("sequence_database") != "uniprot")
    for step in steps:
        if snapshot := step.get("alternative_sequence_snapshot"):
            accessions = [item["accession"] for item in step.get("alternatives", [])
                          if item.get("sequence_database") != "uniprot"]
            if accessions:
                bundles[snapshot] = ",".join(accessions)
    for accession in dict.fromkeys(item["accession"] for step in steps for group in ("experiments", "alternatives")
                                   for item in step.get(group, ()) if item.get("sequence_database") == "uniprot"):
        yield f"literature_uniprot_{accession}.fasta", [
            f"{UNIPROT}/{accession}.fasta",
            f"https://www.ebi.ac.uk/Tools/dbfetch/dbfetch/uniprotkb/{accession}/fasta",
        ], "UniProt CC BY 4.0"
    for name, accessions in bundles.items():
        query = urlencode({"db": "protein", "id": accessions, "rettype": "fasta", "retmode": "text", "tool": "enzyme_miner"})
        yield name, [
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + query,
            "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?" + urlencode({
                "db": "protein", "id": accessions, "report": "fasta", "retmode": "text",
            }),
        ], "NCBI Protein, literature accessions"


def rhea_search_job(filename, query=""):
    url = "https://www.rhea-db.org/rhea?" + urlencode({
        "query": query, "columns": "rhea-id,equation,ec,chebi-id,chebi", "format": "tsv",
    }, safe=",")
    return filename, [url], "Rhea CC BY 4.0"


def reaction_jobs():
    yield rhea_search_job("rhea-reactions.tsv")
    yield rhea_table_job("rhea-directions.tsv")
    yield rhea_table_job("chebi_pH7_3_mapping.tsv")


def run_download(args):
    jobs = []
    if args.scope in {"reactions", "all"}:
        jobs.extend(reaction_jobs())
    if args.scope in {"knowledge", "all"}:
        jobs.extend(knowledge_jobs(args.case or CASES, args.size))
    if args.scope in {"references", "all"}:
        jobs.extend(reference_jobs())
    if args.scope in {"models", "all"}:
        jobs.extend(model_jobs())
    if args.scope in {"stability", "all"}:
        jobs.extend(stability_jobs())
    if args.scope in {"solubility", "all"}:
        jobs.extend(solubility_jobs())
    with ThreadPoolExecutor(max_workers=3) as pool:
        def download_batch(batch):
            return pool.map(lambda job: fetch(*job, refresh=args.refresh), batch)

        for row in download_batch({job[0]: job for job in jobs}.values()):
            report_download(row)
        if args.scope in {"references", "all"}:
            for row in download_batch(literature_details_jobs()):
                report_download(row)
        if args.scope in {"models", "tables", "all"}:
            for row in download_batch(model_table_jobs()):
                report_download(row)
        if args.scope in {"ncbi", "all"}:
            from .ncbi_candidates import sync_ncbi

            for key in args.case or CASES:
                for step in CASES[key]["steps"]:
                    if step["role"] != "chemical":
                        row = sync_ncbi(key, step)
                        status = "complete" if row["search_complete"] else "incomplete"
                        print(f"{key}/{step['id']} NCBI: {len(row['candidates'])} records ({status})", flush=True)


def report_download(row):
    status = row.get("bytes", "FAILED")
    print(f"{row['file']}: {status}", flush=True)
    if "errors" in row:
        write_json(RAW / (row["file"] + ".error.json"), row)
    else:
        (RAW / (row["file"] + ".error.json")).unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("scope", choices=["reactions", "knowledge", "references", "models", "tables", "ncbi", "stability", "solubility", "all"])
    parser.add_argument("--case", action="append", choices=CASES)
    parser.add_argument("--size", type=int, choices=range(1, 501), default=500, metavar="1..500",
                        help="UniProt records per page; all pages are downloaded")
    parser.add_argument("--refresh", action="store_true")
    run_download(parser.parse_args())
