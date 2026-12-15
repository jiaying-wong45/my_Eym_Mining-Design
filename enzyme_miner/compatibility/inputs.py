"""Read verified snapshots and retrieve supplemental family annotations."""

import csv
import gzip
import hashlib
import io
import json
import re
import time
from concurrent.futures import ThreadPoolExecutor
from http.client import HTTPException
from enzyme_miner.compatibility.batching import batched
from urllib.error import HTTPError
from urllib.parse import urlencode, urlsplit
from urllib.request import ProxyHandler, Request, build_opener

from ..sources import RAW, digest, https_proxy

ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})")
UNIPROT_HEADER = ("Entry", "Sequence", "Pfam", "InterPro", "Sequence similarities", "Domain [FT]",
                  "Active site", "Taxonomic lineage", "Reviewed")
UNIPROT_FIELDS = "accession,sequence,xref_pfam,xref_interpro,cc_similarity,ft_domain,ft_act_site,lineage,reviewed"
CATPRED_REVISION = "931583821ff875e873002730fbbdf1047acfde77"
AUTHORS = "https://api.github.com/repos/maranasgroup/CatPred-DB/git/blobs/"
CHEBI_SDF = "chebi_lite_3_stars.sdf.gz"
DIRECT_ROUTE_TTL = 300
DIRECT_ROUTE_LIMIT = 64
direct_routes = {}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def provenance(path):
    meta = read_json(path.with_name(path.name + ".meta.json"))
    if digest(path) != meta["sha256"]:
        raise ValueError(f"SHA-256 mismatch for {path.name}")
    return meta


def rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter=delimiter)


def pull(url, accept="*/*", *, timeout=9, retry_delays=(0, 1, 3), max_bytes=None):
    headers = {"User-Agent": "enzyme-miner-compatibility-data/1.0", "Accept": accept}
    proxy = https_proxy()
    route_key = proxy, urlsplit(url).netloc
    for pause in retry_delays:
        if pause:
            time.sleep(pause)
        direct_first = direct_routes.get(route_key, 0) > time.monotonic()
        routes = (None,) if not proxy else (None, proxy) if direct_first else (proxy, None)
        for index, route_proxy in enumerate(routes):
            route = ProxyHandler({"https": route_proxy} if route_proxy else {})
            # ProxyHandler mutates the request's host and tunnel. Each attempt needs a new request.
            request = Request(url, headers=headers)
            try:
                with build_opener(route).open(request, timeout=timeout) as response:
                    body = response.read() if max_bytes is None else response.read(max_bytes + 1)
                    if max_bytes is not None and len(body) > max_bytes:
                        raise ValueError("Public response exceeds the permitted size for this lookup")
                    if route_proxy:
                        direct_routes.pop(route_key, None)
                    elif proxy and not direct_first:
                        if len(direct_routes) >= DIRECT_ROUTE_LIMIT:
                            direct_routes.clear()
                        direct_routes[route_key] = time.monotonic() + DIRECT_ROUTE_TTL
                    return body, response.headers
            except HTTPError as error:
                if error.code == 429:
                    error.close()
                    break
                try_other_route = index == 0 and len(routes) > 1 and (
                    error.code in {403, 407} or (route_proxy and error.code == 404)
                )
                if 400 <= error.code < 500 and not try_other_route:
                    raise
                error.close()
            except (OSError, HTTPException):
                continue
    raise OSError(f"Request failed: {url.split('?')[0]}")


def pull_interactive(url, accept, *, max_bytes=None):
    """Try the configured and direct routes once each for an interactive identity lookup."""
    limits = {} if max_bytes is None else {"max_bytes": max_bytes}
    return pull(url, accept, timeout=5, retry_delays=(0,), **limits)


def author_sources(cache, *, online):
    """Verify the exact publisher code revision without executing it."""
    import base64
    path = RAW / "catpred_db_tree.json"
    provenance(path)
    pinned = read_json(path)
    if pinned["sha"] != CATPRED_REVISION:
        raise ValueError("CatPred-DB source revision does not match the dataset manifest")
    paths = {"process_brenda.py", "process_sabio.py", "merge.py", "README.md"}
    lookups = {entry["path"].rsplit("/", 1)[-1]: entry["sha"] for entry in pinned["tree"]
               if entry["path"].startswith("scripts/processing/") and entry["path"].rsplit("/", 1)[-1] in paths}

    def retrieve(item):
        name, blob = item
        destination = cache / ("catpred_author_" + name + ".txt")
        if destination.is_file():
            content = destination.read_bytes()
        elif online:
            try:
                body, _ = pull(AUTHORS + blob, "application/vnd.github+json")
                content = base64.b64decode(json.loads(body)["content"])
            except (OSError, KeyError, ValueError):
                url = f"https://raw.githubusercontent.com/maranasgroup/CatPred-DB/{CATPRED_REVISION}/scripts/processing/{name}"
                content, _ = pull(url)
        else:
            raise FileNotFoundError(destination.name)
        git_blob = hashlib.sha1(b"blob " + str(len(content)).encode() + b"\0" + content).hexdigest()
        if git_blob != blob:
            raise ValueError(f"Publisher source integrity check failed: {name}")
        if not destination.is_file():
            destination.write_bytes(content)
        return name, blob

    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(retrieve, lookups.items()))


def restore_chebi(cache, *, online):
    path = cache / CHEBI_SDF
    if path.is_file() or not online:
        return
    url = f"https://ftp.ebi.ac.uk/pub/databases/chebi/SDF/{CHEBI_SDF}"
    raw, headers = pull(url)
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        record_count = sum(line.strip() == b"$$$$" for line in stream)
    if record_count < 10000:
        raise ValueError("Incomplete ChEBI SDF release")
    meta = {"requested_url": url, "sha256": hashlib.sha256(raw).hexdigest(),
            "release_or_last_modified": headers.get("last-modified"), "license": "CC BY 4.0"}
    temporary = path.with_suffix(".part")
    temporary.write_bytes(raw)
    path.with_name(path.name + ".meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    temporary.replace(path)


def local_uniprot():
    for path in sorted(RAW.glob("*.json")):
        if not re.fullmatch(r".*_(?:un)?reviewed\.json|seed_[A-Z0-9]+\.json", path.name):
            continue
        provenance(path)
        doc = read_json(path)
        for entry in doc.get("results", [doc]):
            if isinstance(entry, dict) and entry.get("primaryAccession"):
                yield path.name, entry


def exact_family_search(accessions, cache, *, online):
    """Freeze small versioned API batches. Only public accession IDs are sent."""
    wanted = sorted({accession for accession in accessions if ACCESSION.fullmatch(accession)})

    def request_batch(batch):
        key = hashlib.sha256("\n".join(batch).encode()).hexdigest()[:20]
        path = cache / f"uniprot_family_{key}.json"
        if path.is_file():
            batch_record = read_json(path)
            if hashlib.sha256(batch_record["tsv"].encode("utf-8")).hexdigest() != batch_record["tsv_sha256"]:
                raise ValueError(f"Cached family batch failed verification: {path.name}")
        elif online:
            url = "https://rest.uniprot.org/uniprotkb/search?" + urlencode({
                "query": " OR ".join("accession:" + ac for ac in batch),
                "fields": UNIPROT_FIELDS, "format": "tsv", "size": len(batch),
            })
            raw, headers = pull(url)
            batch_record = {"url": url, "release": headers.get("x-uniprot-release", ""),
                            "tsv": raw.decode("utf-8"), "tsv_sha256": hashlib.sha256(raw).hexdigest()}
        else:
            raise FileNotFoundError(path.name)
        reader = csv.DictReader(io.StringIO(batch_record["tsv"], newline=""), delimiter="\t")
        if tuple(reader.fieldnames or ()) != UNIPROT_HEADER or not batch_record["release"]:
            raise ValueError(f"Unexpected UniProt release or columns for {path.name}")
        records = list(reader)
        if len(records) > len(batch) or any(row["Entry"] not in batch for row in records):
            raise ValueError(f"Unexpected UniProt accessions for {path.name}")
        if not path.exists():
            temporary = path.with_suffix(".part")
            temporary.write_text(json.dumps(batch_record, ensure_ascii=False), encoding="utf-8")
            temporary.replace(path)
        return path.name, batch_record["release"], records

    def safe_batch(batch):
        try:
            name, release, entries = request_batch(batch)
            return name, release, entries, None
        except (OSError, ValueError, KeyError) as error:
            failure = {"accessions": list(batch), "error": type(error).__name__, "status": getattr(error, "code", None)}
            return None, None, (), failure

    records, failures, releases = {}, [], set()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for source, release, batch, failure in pool.map(safe_batch, batched(wanted, 75)):
            if failure:
                failures.append(failure)
                continue
            releases.add(release)
            for entry in batch:
                records[entry["Entry"]] = (source, entry)
    return records, failures, sorted(releases)
