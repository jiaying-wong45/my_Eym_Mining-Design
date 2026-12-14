"""Verify and reuse the full Pfam-A scan by exact frozen sequence hash."""

from collections import defaultdict
from functools import lru_cache
import gzip
import json
from xml.etree import ElementTree

from .compatibility.inputs import read_json
from .sources import ROOT, digest, readable_archive, write_json


PFAM_DIRECTORY = "results/phase3_final/pfam_full"
PFAM_RELEASE = "39.0"
PFAM_PROFILES = 53275
INTERPRO_CROSSWALK = ROOT / "results/phase3_integration_v2/interpro_pfam_111.json"


def build_crosswalk(archive, output):
    versions, links, entries = {}, defaultdict(set), 0
    with gzip.open(archive, "rb") as stream:
        for _, node in ElementTree.iterparse(stream, events=("end",)):
            if node.tag == "dbinfo":
                versions[node.get("dbname")] = (node.get("version"), int(node.get("entry_count")))
            if node.tag == "interpro":
                identifier = node.get("id")
                for link in node.findall("./member_list/db_xref[@db='PFAM']"):
                    links[link.get("dbkey")].add(identifier)
                entries += 1
                node.clear()
    if versions["PFAM"] != (PFAM_RELEASE, PFAM_PROFILES) or versions["INTERPRO"] != ("111.0", entries):
        raise ValueError("InterPro archive release or entry count differs from the compatible frozen release")
    result = {"interpro_release": "111.0", "interpro_entries": entries, "pfam_release": PFAM_RELEASE,
              "source_url": "https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/interpro.xml.gz",
              "source_sha256": digest(archive), "integrated_pfam_profiles": len(links),
              "links": {key: sorted(values) for key, values in sorted(links.items())}}
    write_json(output, result)
    return {key: value for key, value in result.items() if key != "links"}


def scan_directory():
    published = ROOT / "github_publish/my_Eym_Mining-Design"
    directory = readable_archive((ROOT / PFAM_DIRECTORY, published / PFAM_DIRECTORY),
                                 ("status.json", "domains.jsonl.gz", "batches.json"))
    if directory is None:
        raise FileNotFoundError("The verified Pfam-A scan is unavailable")
    return directory


@lru_cache(maxsize=2)
def read_scan(directory, library_sha256, status_sha256, domains_sha256):
    status = read_json(directory / "status.json")
    if (not status["complete"] or status["library_sha256"] != library_sha256 or
            status["pfam_version"] != PFAM_RELEASE or status["profiles"] != PFAM_PROFILES or
            status["files_sha256"]["domains.jsonl.gz"] != domains_sha256):
        raise ValueError("The Pfam-A archive does not match the frozen library or verified release")
    rows = defaultdict(list)
    total = 0
    with gzip.open(directory / "domains.jsonl.gz", "rt", encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            accession = row["profile"].split(".", 1)[0]
            rows[row.pop("sequence_id")].append({**row, "pfam_accession": accession,
                "hmm_coverage": (row["hmm_end"] - row["hmm_start"] + 1) / row["profile_length"]})
            total += 1
    if total != status["domains"]:
        raise ValueError("Pfam-A domain count does not match its receipt")
    for domains in rows.values():
        domains.sort(key=lambda item: (item["start"], item["end"], item["profile"]))
    return rows, {**status, "status_sha256": status_sha256, "cached_full_scan": True,
                  "profile_database_release": f"Pfam-A {PFAM_RELEASE}", "sequences_scanned": status["proteins"]}


def load_scan(library, library_sha256):
    directory = scan_directory()
    batch_path = directory / "batches.json"
    rows, receipt = read_scan(directory, library_sha256, digest(directory / "status.json"),
                              digest(directory / "domains.jsonl.gz"))
    if (digest(batch_path) != receipt["files_sha256"][batch_path.name] or
            receipt["sequences_scanned"] != len(library["proteins"]) or
            not rows.keys() <= library["proteins"].keys()):
        raise ValueError("Pfam-A scan coverage differs from the frozen library")
    return rows, receipt


def interpro_crosswalk(sources):
    """Use only explicit profile-to-InterPro mappings from cached InterPro records."""
    links = {}
    if INTERPRO_CROSSWALK.is_file():
        data = read_json(INTERPRO_CROSSWALK)
        if data.get("pfam_release") != PFAM_RELEASE or len(data["links"]) != data["integrated_pfam_profiles"]:
            raise ValueError("InterPro Pfam crosswalk does not match the archived Pfam release")
        links.update(data["links"])
    for path in sources.glob("PF[0-9][0-9][0-9][0-9][0-9].json"):
        metadata = read_json(path)["metadata"]
        if metadata["accession"].upper() == path.stem and metadata.get("integrated"):
            links.setdefault(path.stem, [metadata["integrated"]])
    return links


def domain_evidence(domains, length, links):
    return [{**row, "interpro": links.get(row["pfam_accession"], [None])[0],
             "interpro_accessions": links.get(row["pfam_accession"], []),
             "interpro_status": "available" if row["pfam_accession"] in links else "unmapped",
             "sequence_coverage": (row["end"] - row["start"] + 1) / length} for row in domains]


def search_scan(library, seeds, profiles, sources, scan):
    rows, receipt = scan
    related = defaultdict(set, {key: set(values) for key, values in profiles.items()})
    for accession, seed in seeds.items():
        for row in rows.get(seed["sequence_sha256"], ()):
            related[row["pfam_accession"]].add(accession)
    links = interpro_crosswalk(sources)
    matches = {}
    for key, domains in rows.items():
        evidence = [{**row, "type": "Pfam/HMMER", "seed_accessions": sorted(related[row["pfam_accession"]])}
                    for row in domain_evidence(domains, library["proteins"][key]["length"], links)
                    if row["pfam_accession"] in related]
        if evidence:
            matches[key] = evidence
    return matches, {**receipt, "reference_profiles": {key: sorted(values) for key, values in related.items()},
                     "interpro_crosswalk_sha256": digest(INTERPRO_CROSSWALK) if INTERPRO_CROSSWALK.is_file() else None,
                     "family_match_is_catalytic_evidence": False}
