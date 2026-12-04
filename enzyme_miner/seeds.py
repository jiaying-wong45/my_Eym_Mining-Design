"""Resolve reference proteins and compare complete amino-acid sequences."""

import hashlib
import re
import unicodedata
from urllib.parse import urlencode

import numpy as np

from .sources import ENZYME_TERMS, RAW, UNIPROT, name_clauses, uniprot_search

UNIPROT_ID = re.compile(r"(?:[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d(?:[A-Z][A-Z0-9]{2}\d){1,2})")
NCBI_ID = re.compile(r"(?:[A-Z]{2}_\d+|[A-Z]{3}\d+)(?:\.\d+)?")
REFSEQ_PROTEIN = re.compile(r"(AP|NP|WP|XP|YP|ZP)[_-]?(\d+(?:\.\d+)?\*?)")
NCBI_PROTEIN_PREFIX = re.compile(r"(?:(?:AP|NP|WP|XP|YP|ZP)_\d{5,12}|[A-Z]{3}\d{3,9})")
NUCLEOTIDE_ID = re.compile(
    r"[A-Z]\d{5}\.\d+|(?:[A-Z]{2}(?:\d{6}|\d{8})|[A-Z]{4}\d{8,10}|[A-Z]{6}\d{9,11}"
    r"|(?:AC|NC|NG|NM|NR|NT|NW|XM|XR)_\d+|NZ_(?:[A-Z]{2,6})?\d+)(?:\.\d+)?"
)


def examples(request, explicit=""):
    match = re.search(r"(?:^|[;；\n，])\s*(?:例如|示例酶|参考酶|种子酶)\s*[:：]?\s*([^;；\n]+)", request)
    values = (explicit if explicit.strip() else (match[1] if match else "")).strip()
    if "\n" in values and not values.startswith(">") and submitted_sequence(values) is not None:
        return [values]
    entries = []
    for block in re.split(r"(?m)(?=^\s*>)", values):
        value = block.strip()
        if value.startswith(">"):
            entries.append(value)
        else:
            entries.extend(item.strip() for item in re.split(r"[,，、;；\n]+", value) if item.strip())
    return entries


def submitted_sequence(entry):
    header, _, body = entry.partition("\n")
    raw = body if header.startswith(">") else entry
    sequence = "".join(raw.split()).removesuffix("*").upper()
    sequence_format = raw.isupper() or len(raw.split()) == 1
    if (header.startswith(">") and body) or (
        sequence_format and len(sequence) >= 35 and sequence.isalpha() and sequence.isascii()
    ):
        return sequence
    return None


def sequence_checksum_job(sequence):
    checksum = hashlib.md5(sequence.encode("ascii"), usedforsecurity=False).hexdigest().upper()
    name = f"seed_uniparc_{checksum}_catalogue.json"
    query = urlencode({"query": f"checksum:{checksum}", "format": "json", "size": 500})
    return RAW / name, (name, ["https://rest.uniprot.org/uniparc/search?" + query], "UniProt CC BY 4.0")


def normalize_seed_identifier(identifier):
    text = unicodedata.normalize("NFKC", identifier).strip()
    if header := re.match(r"^>?(?:sp|tr|ref|gb|emb|dbj)\|([^|]+)\|", text, re.I):
        text = header[1].strip()
    compact = re.sub(r"\s+", "", text).upper()
    base = compact.removesuffix(".")
    if refseq := REFSEQ_PROTEIN.fullmatch(base):
        return f"{refseq[1]}_{refseq[2]}"
    if NCBI_ID.fullmatch(base) and not NUCLEOTIDE_ID.fullmatch(base):
        return base
    if UNIPROT_ID.fullmatch(compact) or NUCLEOTIDE_ID.fullmatch(compact) or protein_prefix_job(compact):
        return compact
    return text


def protein_prefix_job(identifier):
    prefix = identifier.removesuffix("*")
    if UNIPROT_ID.fullmatch(prefix + "0"):
        complete = [prefix + digit for digit in "0123456789"]
        url = uniprot_search(" OR ".join(f"accession:{value}" for value in complete), 500) + "&fields=accession"
        provider, license_note = "uniprot", "UniProt CC BY 4.0"
    elif NCBI_PROTEIN_PREFIX.fullmatch(prefix) and not NUCLEOTIDE_ID.fullmatch(prefix):
        # This response previews an ambiguous input. A candidate is resolved only when Count is one.
        query = urlencode({"db": "protein", "term": f"{prefix}*[Accession]", "idtype": "acc",
                           "retmode": "json", "retmax": 6, "tool": "enzyme_miner"})
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + query
        provider, license_note = "ncbi", "NCBI Protein accession search"
    else:
        return None
    name = f"seed_prefix_{provider}_{prefix}" + ("_catalogue.json" if provider == "uniprot" else ".json")
    return provider, prefix, RAW / name, (name, [url], license_note)


def nucleotide_feature_job(identifier):
    name = f"seed_nucleotide_{identifier}.ft"
    query = urlencode({"db": "nuccore", "id": identifier, "rettype": "ft", "retmode": "text", "tool": "enzyme_miner"})
    mirror = urlencode({"db": "nuccore", "id": identifier, "report": "ft", "retmode": "text"})
    return RAW / name, (name, [
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + query,
        "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?" + mirror,
    ], "NCBI public CDS annotations")


def annotated_proteins(lines, identifier):
    """Extract versioned protein IDs only from CDS features on the requested record."""
    matched = set()
    active = False
    feature = None
    proteins = set()
    for line in lines:
        if line.startswith(">Feature "):
            header = line[len(">Feature "):].split(maxsplit=1)
            tokens = header[0].upper().split("|") if header else ()
            current = next((token for token in tokens if NUCLEOTIDE_ID.fullmatch(token)
                            and (token == identifier or token.partition(".")[0] == identifier)), None)
            active = current is not None
            if active:
                matched.add(current)
            feature = None
        elif active:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) > 2 and fields[2].strip():
                feature = fields[2].strip()
            elif feature == "CDS" and len(fields) > 4 and fields[3].strip() == "protein_id":
                proteins.update(token for token in fields[4].strip().upper().split("|")
                                if "." in token and NCBI_ID.fullmatch(token) and not NUCLEOTIDE_ID.fullmatch(token))
    return (next(iter(matched)), sorted(proteins)) if len(matched) == 1 else (None, [])


def accession_job(identifier):
    accession = identifier.upper()
    if UNIPROT_ID.fullmatch(accession):
        name = f"seed_{accession}.json"
        return RAW / name, (name, [f"{UNIPROT}/{accession}.json",
                                   f"https://www.ebi.ac.uk/proteins/api/proteins/{accession}"], "UniProt CC BY 4.0")
    if NCBI_ID.fullmatch(accession):
        name = f"seed_{accession}.fasta"
        query = urlencode({"db": "protein", "id": accession, "rettype": "fasta", "retmode": "text", "tool": "enzyme_miner"})
        mirror = urlencode({"db": "protein", "id": accession, "report": "fasta", "retmode": "text"})
        alternate = (f"https://www.ebi.ac.uk/Tools/dbfetch/dbfetch/refseqp/{accession}/fasta" if "_" in accession else
                     f"https://getentry.ddbj.nig.ac.jp/getentry/dad/{accession}?format=fasta&filetype=text")
        return RAW / name, (name, [
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + query,
            "https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi?" + mirror,
            alternate,
        ], "NCBI Protein or INSDC reference sequence")
    if len(identifier) > 120:
        raise ValueError("示例酶名称太长，请填写蛋白编号。")
    name_key = hashlib.sha256(identifier.casefold().encode("utf-8")).hexdigest()[:16]
    name = f"seed_name_{name_key}_catalogue.json"
    explicit = re.fullmatch(r"(?:EC[ :]+)?((?:\d+\.){3}\d+)", identifier.strip(), re.I)
    ecs = ([explicit[1]] if explicit else
           [ec for ec, terms in ENZYME_TERMS.items() if identifier.casefold() in
            {term.casefold() for term in terms["names"]}])
    names = [identifier] if not explicit else []
    for ec in ecs:
        if ec in ENZYME_TERMS:
            names.extend(ENZYME_TERMS[ec]["names"])
    clauses = name_clauses(dict.fromkeys(names), dict.fromkeys(names))
    clauses.extend(f"ec:{ec}" for ec in ecs)
    url = uniprot_search(f"({' OR '.join(clauses)}) AND NOT taxonomy_id:10239", 500)
    return RAW / name, (name, [url], "UniProt CC BY 4.0")


def protein_crossref_job(accession):
    database = "refseq" if "_" in accession else "embl"
    name = f"seed_crossref_{accession}_catalogue.json"
    return RAW / name, (name, [uniprot_search(f"xref:{database}-{accession}", 500)], "UniProt CC BY 4.0")


def uniref_seed_job(accession):
    name = f"seed_uniref50_{accession}_catalogue.json"
    query = urlencode({"query": f"uniprot_id:{accession} AND identity:0.5", "size": 500, "format": "json"})
    return RAW / name, (name, ["https://rest.uniprot.org/uniref/search?" + query], "UniRef CC BY 4.0")


def uniref_members(cluster, *, online):
    from .uniprot_paging import collect_pages, json_records, request_page

    identifier = cluster["id"]
    if not re.fullmatch(r"UniRef(?:50|90|100)_[A-Z0-9_-]+", identifier):
        raise ValueError("Unexpected UniRef cluster identifier")

    def offline_request(_url, _accept):
        raise OSError("UniRef member page is unavailable in the local cache")

    url = f"https://rest.uniprot.org/uniref/{identifier}/members?format=json&size=500"
    result = collect_pages(url, RAW / "uniprot_pages", "application/json", json_records,
                           lambda row: (row["memberIdType"], row["memberId"]),
                           request=request_page if online else offline_request)
    if result["complete"] and result["total"] != cluster.get("memberCount"):
        result["complete"] = False
        result["error"] = {"reason": "UniRef member listing disagrees with the cluster count"}
    return result


def normalize_ebi_protein(doc):
    """Translate the EMBL-EBI Proteins API fields used by the reference reader."""
    if not isinstance(doc, dict) or "primaryAccession" in doc or "accession" not in doc:
        return doc
    organism = doc.get("organism", {})
    description = doc.get("protein", {})

    def protein_name(item):
        return {"fullName": item.get("fullName", {}), "ecNumbers": item.get("ecNumber", [])}

    def xrefs(items):
        return [{"database": item["type"], "id": item["id"]} for item in items if item.get("type") and item.get("id")]

    descriptions = {"alternativeNames": [protein_name(item) for item in description.get("alternativeName", [])],
                    "submissionNames": [protein_name(item) for item in description.get("submittedName", [])]}
    if recommended := description.get("recommendedName"):
        descriptions["recommendedName"] = protein_name(recommended)
    return {
        "primaryAccession": doc["accession"], "secondaryAccessions": doc.get("secondaryAccession", []),
        "entryType": doc.get("info", {}).get("type", ""), "proteinDescription": descriptions,
        "sequence": {"value": doc.get("sequence", {}).get("sequence", "")},
        "organism": {"scientificName": next((item["value"] for item in organism.get("names", [])
                                            if item.get("type") == "scientific"), ""),
                     "taxonId": organism.get("taxonomy"), "lineage": organism.get("lineage", [])},
        "uniProtKBCrossReferences": xrefs(doc.get("dbReferences", [])),
        "genes": [{"geneName": gene["name"]} for gene in doc.get("gene", []) if gene.get("name")],
        "comments": [
            {"commentType": "CATALYTIC ACTIVITY", "reaction": {
                "name": reaction.get("name"), "ecNumber": reaction.get("ecNumber"),
                "reactionCrossReferences": xrefs(reaction.get("dbReferences", [])),
            }} for item in doc.get("comments", []) if item.get("type") == "CATALYTIC_ACTIVITY"
            and (reaction := item.get("reaction"))
        ],
    }


def global_alignment(reference, candidate, positions=()):
    """Needleman–Wunsch alignment with match +2, mismatch -1, and gap -2."""
    ref = np.frombuffer(reference.encode("ascii"), dtype=np.uint8)
    other = np.frombuffer(candidate.encode("ascii"), dtype=np.uint8)
    gap = -2
    scores = np.empty((len(ref) + 1, len(other) + 1), dtype=np.int32)
    offsets = np.arange(len(other) + 1, dtype=np.int32) * gap
    scores[0] = offsets
    scores[:, 0] = np.arange(len(ref) + 1, dtype=np.int32) * gap
    normal = np.frombuffer(b"ACDEFGHIKLMNPQRSTVWY", dtype=np.uint8)
    for i, residue in enumerate(ref, 1):
        substitution = np.where((other == residue) & (residue in normal), 2, -1)
        scores[i, 1:] = np.maximum(scores[i - 1, :-1] + substitution, scores[i - 1, 1:] + gap)
        # Account for any run of insertions extending the current row.
        scores[i] = np.maximum.accumulate(scores[i] - offsets) + offsets
    i, j = len(ref), len(other)
    matches = paired = columns = 0
    mapped = {}
    positions = set(positions)
    while i or j:
        same = bool(i and j and ref[i - 1] == other[j - 1] and ref[i - 1] in normal)
        if i and j and scores[i, j] == scores[i - 1, j - 1] + (2 if same else -1):
            if i in positions:
                mapped[i] = j
            matches += same
            paired += 1
            i -= 1
            j -= 1
        elif i and scores[i, j] == scores[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
        columns += 1
    result = {
        "identity": matches / columns,
        "seed_coverage": paired / len(ref),
        "candidate_coverage": paired / len(other),
        "alignment_columns": columns,
    }
    if positions:
        result["mapped_positions"] = mapped
    return result


def align_to_seeds(candidate, seeds, positions_by_seed=None):
    positions = positions_by_seed or {}
    comparisons = [
        {"seed_accession": seed["accession"], **global_alignment(
            seed["sequence"], candidate, positions.get(seed["accession"], ()),
        )}
        for seed in seeds
    ]
    return max(comparisons, key=lambda alignment: (passes_homology(alignment), alignment["identity"]))


def passes_homology(alignment):
    return alignment["identity"] >= 0.35 and min(alignment["seed_coverage"], alignment["candidate_coverage"]) >= 0.75
