"""Compare sequence-verified protein chains with US-align before applying the output limit."""

import hashlib
import gzip
import json
import math
import re
import shlex
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from difflib import SequenceMatcher
from functools import lru_cache
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from urllib.parse import urlencode, urlsplit
from xml.etree import ElementTree

from .af3 import cached_prediction, predict_missing
from . import esmfold, template_model
from . import structure_cache
from .checkpoints import input_signature
from .seeds import global_alignment
from .sources import QUERY_ONLY, RAW, ROOT, digest, fetch
from .swiss import (
    MIN_QMEAN_DISCO, SWISS_ORIGIN, authenticated_coordinates, coordinates_url, project_models, qmean_disco,
)

MIN_TM_SCORE = 0.5
MIN_COVERAGE = 0.70
MIN_PLDDT = 70
MIN_FRAGMENT_RESIDUES = 50
STRUCTURE_POLICY_VERSION = 2
EXPERIMENTAL_PDB = "PDB 实验结构"
PDBE_STATUS_LABELS = {
    "matched": "找到并核验了实验结构",
    "no_records": "未查到结构映射",
    "below_threshold": "结构映射覆盖率不足",
    "unusable": "有映射，暂未取得可用坐标",
    "source_unavailable": "接口暂不可用",
    "not_cached": "本地暂无查询快照",
    "invalid_snapshot": "查询快照未通过校验",
    "no_uniprot_id": "缺少用于映射的 UniProt 编号",
}
UNIPROT_ID = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})")
AMINO_ACIDS = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY", strict=True,
))
AMINO_ACIDS.update(MSE="M", KCX="K")


@dataclass(frozen=True)
class Coordinates:
    residues: tuple
    source: dict
    positions: tuple[int, ...]


def public_file(name, urls, license_note, sync):
    if sync == QUERY_ONLY:
        sync = False
    path = RAW / name
    if not path.is_file() and sync:
        fetch(name, urls, license_note, timeout=15)
    try:
        metadata = json.loads(path.with_name(f"{name}.meta.json").read_text(encoding="utf-8"))
        if metadata["requested_url"] in urls and metadata["sha256"] == digest(path):
            return path, metadata
    except (OSError, ValueError, KeyError):
        pass
    if sync and path.is_file():
        result = fetch(name, urls, license_note, refresh=True, timeout=15)
        if "errors" not in result:
            return path, result
    return None


def public_payload(name, urls, license_note, sync, accept, *, diagnosis=None, checksum=None, prefer_online=False):
    """Use verified local files or an individual in-memory public response."""
    stored = public_file(name, urls, license_note, sync)
    if stored and checksum is not None and stored[1]["sha256"] != checksum:
        stored = None
    if stored and not prefer_online:
        path, metadata = stored
        return path.read_bytes(), metadata["sha256"]
    if sync == QUERY_ONLY:
        from .compatibility.inputs import pull_interactive

        failures = []
        for url in urls:
            try:
                body, _ = pull_interactive(url, accept)
            except HTTPError as error:
                failures.append(error.code)
                error.close()
                continue
            except (OSError, ValueError):
                failures.append(None)
                continue
            received = hashlib.sha256(body).hexdigest()
            if checksum is None or received == checksum:
                return body, received
        if diagnosis is not None:
            diagnosis["status"] = "no_records" if failures and all(code == 404 for code in failures) else "source_unavailable"
    elif diagnosis is not None:
        diagnosis["status"] = "source_unavailable" if sync else "not_cached"
    if stored:
        return stored[0].read_bytes(), stored[1]["sha256"]
    return None


def parse_pdb_chains(lines):
    chains = defaultdict(dict)
    for line in lines:
        if line.startswith("ENDMDL"):
            break
        if (line[:6] not in ("ATOM  ", "HETATM") or line[12:16].strip() != "CA"
                or line[16:17] not in (" ", "A") or line[17:20] not in AMINO_ACIDS):
            continue
        try:
            xyz = tuple(float(line[index:index + 8]) for index in (30, 38, 46))
            confidence = float(line[60:66])
        except ValueError:
            continue
        if all(math.isfinite(value) for value in (*xyz, confidence)):
            chains[line[21]].setdefault(line[22:27], (line[17:20], xyz, confidence))
    return chains


def read_pdb_chains(filename):
    return parse_pdb_chains(filename.read_text(encoding="ascii", errors="replace").splitlines())


def read_cif_chains(filename):
    chains = defaultdict(dict)
    fields = []
    for line in filename.read_text(encoding="ascii", errors="replace").splitlines():
        line = line.strip()
        if line.startswith("_atom_site."):
            fields.append(line.split(".", 1)[1].strip())
            continue
        if not fields:
            continue
        if line.startswith(("#", "loop_", "_")):
            fields.clear()
            continue
        try:
            values = shlex.split(line)
        except ValueError:
            continue
        if len(values) != len(fields):
            continue
        row = dict(zip(fields, values, strict=True))
        residue = row.get("label_comp_id", "")
        if row.get("label_atom_id") != "CA" or residue not in AMINO_ACIDS:
            continue
        try:
            xyz = tuple(float(row[key]) for key in ("Cartn_x", "Cartn_y", "Cartn_z"))
            confidence = float(row["B_iso_or_equiv"])
            if all(math.isfinite(value) for value in (*xyz, confidence)):
                chains[row["label_asym_id"]].setdefault(row["label_seq_id"], (residue, xyz, confidence))
        except (KeyError, ValueError):
            continue
    return chains


def match_chain(chains, sequence, metadata, predicted, *, allow_partial=False, diagnosis=None, require_exact=False):
    best = None
    observed_coordinates = False
    best_counts = None
    for chain, atoms in chains.items():
        residues = list(atoms.values())
        observed = "".join(AMINO_ACIDS[item[0]] for item in residues)
        if not observed:
            continue
        observed_coordinates = True
        blocks = SequenceMatcher(None, sequence, observed, autojunk=False).get_matching_blocks()
        matches = sum(block.size for block in blocks)
        if matches / min(len(sequence), len(observed)) < (1.0 if require_exact else 0.98):
            continue
        mapped = tuple(
            (block.a + offset + 1, residues[block.b + offset])
            for block in blocks for offset in range(block.size)
            if not predicted or residues[block.b + offset][2] >= MIN_PLDDT
        )
        if diagnosis is not None:
            scores = [residues[block.b + offset][2] for block in blocks for offset in range(block.size)] if predicted else []
            counts = (len(mapped), matches, max(scores) if scores else None)
            if best_counts is None or counts[:2] > best_counts[:2]:
                best_counts = counts
        coverage = len(mapped) / len(sequence)
        partial = coverage < MIN_COVERAGE
        if partial and (not allow_partial or len(mapped) < MIN_FRAGMENT_RESIDUES):
            continue
        if best is None or len(mapped) > len(best.residues):
            positions, atoms = zip(*mapped, strict=True)
            details = {**metadata, "chain": chain.strip() or "空白链", "coordinate_coverage": coverage}
            if partial:
                details.update(partial=True, confidence_filtered_fragment=True,
                               residue_start=positions[0], residue_end=positions[-1])
            if predicted:
                details["mean_plddt"] = sum(atom[2] for atom in atoms) / len(atoms)
            best = Coordinates(atoms, details, positions)
    if diagnosis is not None and best is None:
        if best_counts is None:
            diagnosis["status"] = "sequence_mismatch" if observed_coordinates else "no_coordinates"
        else:
            usable, mapped, max_plddt = best_counts
            minimum = min(math.ceil(len(sequence) * MIN_COVERAGE), MIN_FRAGMENT_RESIDUES) if allow_partial \
                else math.ceil(len(sequence) * MIN_COVERAGE)
            diagnosis.update(status="low_confidence" if predicted and mapped >= minimum > usable else "insufficient_coverage",
                             usable_residues=usable, mapped_residues=mapped, sequence_length=len(sequence),
                             required_residues=minimum)
            if max_plddt is not None:
                diagnosis.update(max_plddt=max_plddt, minimum_plddt=MIN_PLDDT)
    return best


@lru_cache(maxsize=96)
def pdbe_residue_mapping(identifier, sync):
    name = f"{identifier.lower()}.xml.gz"
    url = f"https://ftp.ebi.ac.uk/pub/databases/msd/sifts/xml/{name}"
    stored = public_payload(f"structure_sifts_{name}", [url], "PDBe SIFTS", sync, "application/gzip")
    if not stored:
        return {}, None
    try:
        with gzip.GzipFile(fileobj=BytesIO(stored[0])) as stream:
            data = stream.read(12_000_001)
        if len(data) > 12_000_000:
            return {}, None
        document = ElementTree.fromstring(data)
    except (OSError, EOFError, ElementTree.ParseError):
        return {}, None
    if str(document.get("dbAccessionId", "")).casefold() != identifier.casefold():
        return {}, None
    matches = defaultdict(dict)
    ambiguous = set()
    for residue in document.iterfind(".//{*}residue"):
        links = residue.findall("{*}crossRefDb")
        atom = next((row for row in links if row.get("dbSource") == "PDB"), None)
        if atom is None or str(atom.get("dbAccessionId", "")).casefold() != identifier.casefold():
            continue
        chain, number = atom.get("dbChainId"), atom.get("dbResNum")
        if chain is None or not number or number == "null":
            continue
        for row in links:
            position, accession = row.get("dbResNum", ""), row.get("dbAccessionId")
            if row.get("dbSource") != "UniProt" or not accession or not position.isdecimal():
                continue
            key = (accession, chain.strip())
            match = (int(position), row.get("dbResName"))
            if number in matches[key] and matches[key][number] != match:
                ambiguous.add((key, number))
            matches[key][number] = match
    for key, number in ambiguous:
        matches[key].pop(number, None)
    return dict(matches), {"method": "PDBe SIFTS", "url": url, "sha256": stored[1]}


def sifts_chain(chains, sequence, metadata, accessions, mappings, source):
    best = None
    for chain, atoms in chains.items():
        for accession in accessions:
            numbers = mappings.get((accession, chain.strip()), {})
            pairs = {}
            for number, atom in atoms.items():
                if entry := numbers.get(number.strip()):
                    position, residue = entry
                    if 1 <= position <= len(sequence) and residue == sequence[position - 1] == AMINO_ACIDS[atom[0]]:
                        pairs[position] = atom
            coverage = len(pairs) / len(sequence)
            if coverage >= MIN_COVERAGE and (best is None or len(pairs) > len(best.residues)):
                positions = tuple(sorted(pairs))
                best = Coordinates(tuple(pairs[position] for position in positions), {
                    **metadata, "chain": chain.strip() or "空白链", "coordinate_coverage": coverage,
                    "residue_mapping": {**source, "uniprot": accession},
                }, positions)
    return best


def pdb_payload(identifier, sync, *, diagnosis=None, checksum=None):
    code = identifier.lower()
    urls = [
        f"https://www.ebi.ac.uk/pdbe/entry-files/download/pdb{code}.ent",
        f"https://files.rcsb.org/download/{identifier}.pdb",
        f"https://files.rcsb.org/view/{identifier}.pdb",
    ]
    name = f"structure_pdb_{identifier}.pdb"
    return public_payload(name, urls, "wwPDB CC0", sync, "text/plain", diagnosis=diagnosis, checksum=checksum)


def pdb_model(identifier, sequence, sync, *, accessions=(), diagnosis=None, recorded_source=None, require_exact=False):
    stored = pdb_payload(identifier, sync, diagnosis=diagnosis,
                         checksum=recorded_source["sha256"] if recorded_source else None)
    if stored:
        body, checksum = stored
        chains = parse_pdb_chains(body.decode("ascii", errors="replace").splitlines())
        if recorded_source:
            chains = {chain: atoms for chain, atoms in chains.items()
                      if (chain.strip() or "空白链") == recorded_source.get("chain")}
        metadata = {
            "type": EXPERIMENTAL_PDB, "id": identifier, "url": f"https://www.rcsb.org/structure/{identifier}",
            "file": f"structure_pdb_{identifier}.pdb", "sha256": checksum,
        }
        if accessions:
            mappings, source = pdbe_residue_mapping(identifier, sync)
            if source and (model := sifts_chain(chains, sequence, metadata, accessions, mappings, source)):
                return model
        return match_chain(chains, sequence, {**metadata, "residue_mapping": {"method": "sequence_alignment"}},
                           predicted=False, diagnosis=diagnosis, require_exact=require_exact)
    return None


def alphafold_model(accession, sequence, sync, *, diagnosis=None, prefer_online=False):
    api = f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"
    receipt = public_payload(f"structure_afdb_{accession}.json", [api], "AlphaFold DB CC BY 4.0", sync,
                             "application/json", diagnosis=diagnosis,
                             **({"prefer_online": True} if prefer_online else {}))
    if receipt is None:
        return None
    try:
        entries = json.loads(receipt[0])
    except ValueError:
        entries = None
    if not isinstance(entries, list):
        if diagnosis is not None:
            diagnosis["status"] = "invalid_response"
        return None
    matching = [entry for entry in entries if isinstance(entry, dict) and not entry.get("isComplex")
                and entry.get("sequence", entry.get("uniprotSequence")) == sequence]
    if diagnosis is not None:
        diagnosis["status"] = "no_records" if not entries else "no_matching_model" if not matching else "no_coordinate_file"
    for entry in matching:
        location = urlsplit(entry.get("pdbUrl") or "")
        name = Path(location.path).name
        if not re.fullmatch(rf"AF-{accession}-F[0-9]+-model_v[0-9]+\.pdb", name):
            continue
        if diagnosis is not None:
            diagnosis["model_id"] = entry.get("entryId", name)
        urls = [
            f"https://alphafold.ebi.ac.uk/files/{name}",
            f"https://www.alphafold.ebi.ac.uk/files/{name}",
        ]
        retrieval = {}
        stored = public_payload(name, urls, "AlphaFold DB CC BY 4.0", sync, "text/plain", diagnosis=retrieval,
                                **({"prefer_online": True} if prefer_online else {}))
        if stored:
            body, checksum = stored
            model = match_chain(parse_pdb_chains(body.decode("ascii", errors="replace").splitlines()), sequence, {
                "type": "AlphaFold DB 预测结构", "id": entry.get("entryId", accession),
                "url": f"https://alphafold.ebi.ac.uk/entry/{accession}", "file": name, "sha256": checksum,
            }, predicted=True, allow_partial=True, diagnosis=diagnosis)
            if model:
                return model
        elif diagnosis is not None and retrieval.get("status") != "no_records":
            diagnosis.update(retrieval)
    return None


def protein_ids(protein):
    ids = [protein["accession"].split(".")[0], *protein.get("alphafold", [])]
    return [identifier for identifier in dict.fromkeys(ids) if UNIPROT_ID.fullmatch(identifier)]


def public_sequence(protein):
    source = protein.get("source")
    if not isinstance(source, str) or not source.startswith("https://"):
        return False
    try:
        origin = urlsplit(source).hostname
    except ValueError:
        return False
    return origin in {"www.ncbi.nlm.nih.gov", "www.uniprot.org", "rest.uniprot.org", "www.ebi.ac.uk"}


def sequence_uniprot_ids(sequence, sync):
    checksum = hashlib.md5(sequence.encode("ascii"), usedforsecurity=False).hexdigest()
    url = "https://rest.uniprot.org/uniparc/search?" + urlencode({
        "query": f"checksum:{checksum}", "format": "json", "size": 5,
    })
    snapshot = public_payload(f"structure_uniparc_{checksum}.json", [url], "UniProt CC BY 4.0", sync,
                              "application/json")
    if snapshot is None:
        return []
    try:
        doc = json.loads(snapshot[0])
    except ValueError:
        return []
    if not isinstance(doc, dict):
        return []
    ids = {
        value.split(".", 1)[0] for record in doc.get("results", [])
        if record.get("sequence", {}).get("value") == sequence
        for value in record.get("uniProtKBAccessions", [])
    }
    valid = [value for value in ids if UNIPROT_ID.fullmatch(value)]
    return sorted(valid, key=lambda accession: (accession[0] not in "OPQ", len(accession), accession))[:5]


def pdbe_structures(accession, sync):
    url = f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{accession}"
    name = f"structure_pdbe_{accession}.json"
    stored = public_file(name, [url], "PDBe PDB mappings", False)
    if stored is None and sync == QUERY_ONLY:
        from urllib.error import HTTPError

        from .compatibility.inputs import pull_interactive

        try:
            doc = json.loads(pull_interactive(url, "application/json")[0])
        except HTTPError as error:
            status = "no_records" if error.code == 404 else "source_unavailable"
            error.close()
            return [], status
        except (OSError, ValueError):
            return [], "source_unavailable"
    elif stored is None and sync:
        downloaded = fetch(name, [url], "PDBe PDB mappings", timeout=12)
        if errors := downloaded.get("errors"):
            missing = all(re.search(r"returned error: 404\b", item["error"]) for item in errors)
            return [], "no_records" if missing else "source_unavailable"
        stored = public_file(name, [url], "PDBe PDB mappings", False)
    if stored is not None:
        doc = json.loads(stored[0].read_text(encoding="utf-8"))
    elif sync != QUERY_ONLY:
        return [], "invalid_snapshot" if (RAW / name).is_file() or sync else "not_cached"
    rows = doc.get(accession) if isinstance(doc, dict) else None
    if not isinstance(rows, list):
        return [], "invalid_snapshot"
    ids = [
        record["pdb_id"].upper() for record in rows
        if record.get("pdb_id") and isinstance(record.get("coverage"), (int, float))
        and record["coverage"] >= MIN_COVERAGE
    ]
    return list(dict.fromkeys(ids)), "ok" if ids else "below_threshold" if rows else "no_records"


def pdb_sequence_matches(sequence, sync, *, diagnosis, identity=1.0):
    """Find exact sequence hits when protein cross-references do not lead to coordinates."""
    if len(sequence) < 25:
        diagnosis["status"] = "unsupported_sequence"
        return []
    parameters = {"evalue_cutoff": 1e-7, "identity_cutoff": identity, "sequence_type": "protein", "value": sequence}
    request = {"query": {"type": "terminal", "service": "sequence", "parameters": parameters},
               "return_type": "polymer_entity", "request_options": {"paginate": {"start": 0, "rows": 8},
               "scoring_strategy": "sequence", "results_content_type": ["experimental"]}}
    url = "https://search.rcsb.org/rcsbsearch/v2/query?" + urlencode({"json": json.dumps(request, separators=(",", ":"))})
    key = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    payload = public_payload(f"structure_rcsb_sequence_{key}_{identity}.json", [url], "wwPDB CC0", sync,
                             "application/json", diagnosis=diagnosis)
    if payload is None:
        return []
    try:
        document = json.loads(payload[0]) if payload[0] else {}
        hits = [row["identifier"].split("_", 1)[0].upper() for row in document.get("result_set", ())]
    except (ValueError, KeyError, TypeError, AttributeError):
        diagnosis["status"] = "invalid_response"
        return []
    ids = list(dict.fromkeys(value for value in hits if re.fullmatch(r"[0-9][A-Z0-9]{3}", value)))
    diagnosis["status"] = "hits" if ids else "no_records"
    return ids


def experimental_templates(sequence, sync, *, diagnosis):
    """Read near-sequence experimental structures as templates for reconstruction."""
    for identifier in pdb_sequence_matches(sequence, sync, diagnosis=diagnosis, identity=0.95):
        payload = pdb_payload(identifier, sync)
        if payload is None:
            continue
        body, checksum = payload
        lines = body.decode("ascii", errors="replace").splitlines()
        for chain, residues in parse_pdb_chains(lines).items():
            observed = "".join(AMINO_ACIDS[atom[0]] for atom in residues.values())
            if not observed or abs(len(observed) - len(sequence)) > len(sequence) * 0.10:
                continue
            alignment = global_alignment(sequence, observed, ())
            if alignment["identity"] < 0.95:
                continue
            source = {"type": EXPERIMENTAL_PDB, "id": identifier, "chain": chain.strip() or "空白链",
                      "sha256": checksum, "file": f"structure_pdb_{identifier}.pdb",
                      "url": f"https://www.rcsb.org/structure/{identifier}"}
            if template := template_model.template_from_pdb(observed, source, range(1, len(observed) + 1), lines):
                yield template
                break


def find_coordinates(protein, sync, *, reference_sources=None, attempts=None, search_sequence=False):
    def read_model(source, identifier, reader, *args, **kwargs):
        if attempts is None:
            return reader(*args, **kwargs)
        detail = {"source": source, "id": identifier}
        model = reader(*args, **kwargs, diagnosis=detail)
        if model:
            detail["status"] = "matched"
        attempts.append(detail)
        return model

    local = None
    if sync == QUERY_ONLY:
        local = find_coordinates(protein, False, reference_sources=reference_sources)
        if local and not local.source.get("partial"):
            if local.source["type"] == EXPERIMENTAL_PDB:
                if accessions := protein_ids(protein):
                    return pdb_model(local.source["id"], protein["sequence"], QUERY_ONLY, accessions=accessions) or local
                return local
    sequence = protein["sequence"]
    accessions = protein_ids(protein)
    mapping = {"accessions": accessions} if sync == QUERY_ONLY and accessions else {}
    pdb_ids = list(dict.fromkeys(identifier.upper() for identifier in protein.get("pdb", [])))
    for identifier in pdb_ids:
        if re.fullmatch("[0-9][A-Z0-9]{3}", identifier):
            model = read_model("PDB", identifier, pdb_model, identifier, sequence, sync, **mapping)
            if model:
                if reference_sources is not None:
                    reference_sources["pdb_cross_references"] = "matched"
                return model
    if reference_sources is not None:
        reference_sources["pdb_cross_references"] = "unusable" if pdb_ids else "no_records"
        reference_sources["pdbe"] = "no_uniprot_id"
        if not accessions:
            accessions = sequence_uniprot_ids(sequence, sync)
            reference_sources["uniparc_accessions"] = accessions
        for accession in accessions:
            ids, status = pdbe_structures(accession, sync)
            reference_sources["pdbe"] = status
            for identifier in (ident for ident in ids if ident not in pdb_ids):
                mapping = {"accessions": [accession]} if sync == QUERY_ONLY else {}
                if model := read_model("PDB", identifier, pdb_model, identifier, sequence, sync, **mapping):
                    reference_sources["pdbe"] = "matched"
                    return model
            if ids:
                reference_sources["pdbe"] = "unusable"
            elif attempts is not None:
                attempts.append({"source": "PDBe", "id": accession, "status": status})
    if local and not local.source.get("partial") and not local.source.get("template_dependent"):
        return local
    for accession in accessions:
        model = read_model("AlphaFold DB", accession, alphafold_model, accession, sequence, sync)
        if model:
            return model
    if attempts is not None and not accessions:
        attempts.append({"source": "AlphaFold DB", "status": "no_uniprot_id"})
    archived = local if structure_cache.exclude_af3() else (
        read_model("AlphaFold 3 缓存", None, af3_coordinates, sequence) or local)
    if search_sequence and public_sequence(protein) and (
            not archived or archived.source.get("partial") or archived.source.get("template_dependent")):
        detail = {"source": "RCSB PDB 序列搜索"}
        ids = pdb_sequence_matches(sequence, sync, diagnosis=detail)
        if attempts is not None:
            attempts.append(detail)
        for identifier in (identifier for identifier in ids if identifier not in pdb_ids):
            if model := read_model("PDB", identifier, pdb_model, identifier, sequence, sync, require_exact=True):
                return model
    return archived or read_model("本地模板模型", None, template_coordinates, sequence)


def af3_coordinates(sequence, *, diagnosis=None):
    if structure_cache.exclude_af3():
        return None
    cached = cached_prediction(sequence)
    if cached:
        path, metadata = cached
        return match_chain(read_cif_chains(path), sequence, {
            "type": "AlphaFold 3 本地预测", "id": metadata["sequence_id"],
            "file": f"af3/{path.name}", "sha256": metadata["sha256"],
        }, predicted=True, diagnosis=diagnosis)
    if diagnosis is not None:
        diagnosis["status"] = "not_cached"
    return None


def template_coordinates(sequence, *, diagnosis=None):
    if cached := template_model.cached_model(sequence):
        path, metadata = cached
        return match_chain(read_pdb_chains(path), sequence, metadata, predicted=False,
                           require_exact=True, diagnosis=diagnosis)
    if diagnosis is not None:
        diagnosis["status"] = "not_cached"
    return None


def swiss_coordinates(models, sequence, sync, source_type, source_page, *, authenticated=False):
    ranked = sorted((entry for entry in models if isinstance(entry, dict)),
                    key=lambda entry: qmean_disco(entry) or 0, reverse=True)
    best_fragment = None
    for entry in ranked:
        quality = qmean_disco(entry)
        if quality is None or quality < MIN_QMEAN_DISCO:
            continue
        start, stop = entry.get("from"), entry.get("to")
        has_range = (type(start) is int and type(stop) is int and 1 <= start <= stop <= len(sequence))
        if has_range and best_fragment and stop - start + 1 <= len(best_fragment.positions):
            continue
        files = (
            (entry.get("coordinates") or entry.get("coordinates_url"), ".pdb", read_pdb_chains),
            (entry.get("modelcif_url"), ".cif", read_cif_chains),
        )
        for location, suffix, read_chains in files:
            if not (url := coordinates_url(location)):
                continue
            key = hashlib.sha256(url.encode("utf-8")).hexdigest()[:24]
            name = f"structure_swiss_{key}{suffix}"
            stored = public_file(name, [url], "SWISS-MODEL SIB", sync and not authenticated)
            if stored is None and sync and authenticated:
                stored = authenticated_coordinates(url, name)
            if stored:
                path, receipt = stored
                metadata = {
                    "type": source_type, "id": entry.get("template") or "SWISS-MODEL",
                    "url": source_page or url, "file": path.name, "sha256": receipt["sha256"],
                    "qmean_disco": quality, "template": entry.get("template"),
                }
                target = sequence[start - 1:stop] if has_range else sequence
                model = match_chain(read_chains(path), target, metadata, predicted=False)
                if not model:
                    continue
                offset = start - 1 if has_range else 0
                positions = tuple(position + offset for position in model.positions)
                coverage = len(positions) / len(sequence)
                source = {**model.source, "coordinate_coverage": coverage}
                if coverage >= MIN_COVERAGE:
                    return Coordinates(model.residues, source, positions)
                if len(positions) >= MIN_FRAGMENT_RESIDUES and (
                    best_fragment is None or len(positions) > len(best_fragment.positions)
                ):
                    source.update(partial=True, residue_start=positions[0], residue_end=positions[-1])
                    best_fragment = Coordinates(model.residues, source, positions)
                break
    return best_fragment


def swiss_repository(protein, sync):
    sequence = protein["sequence"]
    fragment = None
    for accession in protein_ids(protein):
        page = f"{SWISS_ORIGIN}/repository/uniprot/{accession}"
        stored = public_file(f"structure_smr_{accession}.json", [page + ".json?provider=swissmodel"],
                             "SWISS-MODEL SIB", sync)
        if stored:
            doc = json.loads(stored[0].read_text(encoding="utf-8"))
            result = doc.get("result", {})
            if result.get("sequence") and result["sequence"] != sequence:
                continue
            entries = result.get("structures", [])
            models = [entry for entry in entries if entry.get("provider", "").casefold() == "swissmodel"]
            if model := swiss_coordinates(models, sequence, sync, "SWISS-MODEL 仓库同源模型", page):
                if not model.source.get("partial"):
                    return model
                if fragment is None or len(model.positions) > len(fragment.positions):
                    fragment = model
    return fragment


def aligner_path():
    installed = ROOT / "data" / "tools" / "USalign.exe"
    return str(installed) if installed.is_file() else shutil.which("USalign")


def write_chain(filename, model):
    lines = []
    for index, (residue, (x, y, z), _) in enumerate(model.residues, 1):
        name = "MET" if residue == "MSE" else "LYS" if residue == "KCX" else residue
        lines.append(f"ATOM  {index:5d}  CA  {name} A{index:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")
    filename.write_text("\n".join([*lines, "END", ""]), encoding="ascii")


def alignment_summary(tm_reference, tm_candidate, rmsd, aligned, ref_length, candidate_length):
    if (not all(math.isfinite(value) for value in (tm_reference, tm_candidate, rmsd))
            or not (0 < aligned <= min(ref_length, candidate_length))
            or not (0 <= tm_reference <= 1 and 0 <= tm_candidate <= 1 and rmsd >= 0)):
        return None
    score = min(tm_reference, tm_candidate)
    ref_coverage, candidate_coverage = aligned / ref_length, aligned / candidate_length
    return {
        "tm_score": score, "tm_reference": tm_reference, "tm_candidate": tm_candidate,
        "rmsd_A": rmsd, "aligned_residues": aligned,
        "reference_coverage": ref_coverage, "candidate_coverage": candidate_coverage,
        "eligible": score >= MIN_TM_SCORE and min(ref_coverage, candidate_coverage) >= MIN_COVERAGE,
    }


def full_length_structure_score(alignment):
    """Rescale each TM-score by its input coordinate count divided by full sequence length."""
    if not alignment:
        return None
    fractions = [alignment.get(f"{side}_input_fraction") for side in ("reference", "candidate")]
    if all(fraction is None for fraction in fractions):
        # Older records have model coverage, except that fixed fragment alignments
        # wrote a subset of each model without storing the exact input lengths.
        reference = alignment.get("reference_structure") or {}
        candidate = alignment.get("candidate_structure") or {}
        if alignment.get("partial") and (alignment.get("template_dependent") or not (
            reference.get("confidence_filtered_fragment") or candidate.get("confidence_filtered_fragment")
        )):
            return None
        fractions = [model.get("coordinate_coverage") for model in (reference, candidate)]
    scores = [alignment.get(f"tm_{side}") for side in ("reference", "candidate")]
    if not all(isinstance(value, (int, float)) and 0 <= value <= 1 for value in (*fractions, *scores)):
        return None
    return min(score * fraction for score, fraction in zip(scores, fractions, strict=True))


def independent_structure_score(alignment):
    if alignment and not (alignment.get("shared_template") or alignment.get("template_dependent")):
        return full_length_structure_score(alignment)
    return None


def parse_detailed_alignment(output, ref_length, candidate_length):
    scores = re.findall(r"^TM-score=\s*([\d.]+)", output, re.MULTILINE)
    fit = re.search(r"^Aligned length=\s*(\d+), RMSD=\s*([\d.]+)", output, re.MULTILINE)
    if len(scores) != 2 or not fit:
        return None
    summary = alignment_summary(*map(float, scores), float(fit[2]), int(fit[1]), ref_length, candidate_length)
    if summary is None:
        return None

    _, marker, tail = output.partition('(":" denotes residue pairs of d < 5.0 Angstrom, "." denotes other aligned residues)')
    lines = tail.splitlines()
    if marker and len(lines) >= 4:
        reference, distances, candidate = lines[1:4]
        if len(reference) == len(distances) == len(candidate):
            summary["alignment_columns"] = (reference, distances, candidate)
    return summary


def compare_pair(executable, reference, candidate, ref_length, candidate_length, *, detailed=False, fixed_alignment=None):
    command = [executable, str(reference), str(candidate), "-mol", "prot", "-outfmt", "0" if detailed else "2"]
    if fixed_alignment:
        command.extend(("-I", str(fixed_alignment)))
    try:
        process = subprocess.run(
            command,
            capture_output=True, encoding="utf-8", errors="replace", timeout=45, check=True,
        )
        if detailed:
            return (parse_detailed_alignment(process.stdout, ref_length, candidate_length)
                    or compare_pair(executable, reference, candidate, ref_length, candidate_length,
                                    fixed_alignment=fixed_alignment))
        for line in process.stdout.splitlines():
            columns = line.split("\t")
            if not line.startswith("#") and len(columns) == 11:
                tm_reference, tm_candidate, rmsd = map(float, columns[2:5])
                return alignment_summary(tm_reference, tm_candidate, rmsd, int(columns[10]), ref_length, candidate_length)
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return None


def compare_fragments(engine, pair_path, reference, candidate, reference_sequence, candidate_sequence, *, detailed, outcome=None):
    if (reference.source.get("confidence_filtered_fragment") or candidate.source.get("confidence_filtered_fragment")) and not any(
        model.source.get("template_dependent") for model in (reference, candidate)
    ):
        reference_path = pair_path.with_suffix(".ref.pdb")
        candidate_path = pair_path.with_suffix(".candidate.pdb")
        write_chain(reference_path, reference)
        write_chain(candidate_path, candidate)
        result = compare_pair(engine, reference_path, candidate_path, len(reference_sequence), len(candidate_sequence),
                              detailed=detailed)
        if result and result["aligned_residues"] >= MIN_FRAGMENT_RESIDUES:
            result.update(eligible=False, partial=True)
            return result, reference, candidate
        if result and outcome is not None:
            outcome.update(result)
            outcome.pop("alignment_columns", None)
            outcome["status"] = "below_fragment_minimum"
        return None, reference, candidate
    mapped = global_alignment(reference_sequence, candidate_sequence, reference.positions)["mapped_positions"]
    candidate_atoms = dict(zip(candidate.positions, candidate.residues, strict=True))
    pairs = [(position, atom, mapped[position], candidate_atoms[mapped[position]])
             for position, atom in zip(reference.positions, reference.residues, strict=True)
             if position in mapped and mapped[position] in candidate_atoms]
    if len(pairs) < MIN_FRAGMENT_RESIDUES:
        if outcome is not None:
            outcome.update(status="insufficient_common_coordinates", common=len(pairs))
        return None, reference, candidate
    ref_positions, ref_atoms, cand_positions, cand_atoms = zip(*pairs, strict=True)
    paired_reference = Coordinates(ref_atoms, reference.source, ref_positions)
    paired_candidate = Coordinates(cand_atoms, candidate.source, cand_positions)
    reference_path, candidate_path = pair_path.with_suffix(".ref.pdb"), pair_path.with_suffix(".candidate.pdb")
    write_chain(reference_path, paired_reference)
    write_chain(candidate_path, paired_candidate)
    correspondence = pair_path.with_suffix(".fasta")
    ref_letters = "".join(AMINO_ACIDS[atom[0]] for atom in ref_atoms)
    cand_letters = "".join(AMINO_ACIDS[atom[0]] for atom in cand_atoms)
    correspondence.write_text(f">reference\n{ref_letters}\n>candidate\n{cand_letters}\n", encoding="ascii")
    result = compare_pair(engine, reference_path, candidate_path, len(reference_sequence), len(candidate_sequence),
                          detailed=detailed, fixed_alignment=correspondence)
    if result:
        result.update(eligible=False, partial=True)
    return result, paired_reference, paired_candidate


def coordinate_mapping(columns, reference, candidate):
    if not columns:
        return {}
    left, distances, right = columns
    for aligned, model in ((left, reference), (right, candidate)):
        expected = "".join(AMINO_ACIDS[atom[0]] for atom in model.residues)
        if aligned.replace("-", "") != expected:
            return {}
    ref_positions, candidate_positions = iter(reference.positions), iter(candidate.positions)
    confidence = dict(zip(candidate.positions, (atom[2] for atom in candidate.residues), strict=True)) \
        if candidate.source.get("type") == "AlphaFold DB 预测结构" else {}
    mapping = {}
    for ref_residue, distance, candidate_residue in zip(left, distances, right, strict=True):
        position = next(ref_positions) if ref_residue != "-" else None
        equivalent = next(candidate_positions) if candidate_residue != "-" else None
        if position is not None and equivalent is not None:
            mapping[position] = {"candidate_position": equivalent, "close": distance == ":"}
            if equivalent in confidence:
                mapping[position]["candidate_plddt"] = confidence[equivalent]
    return mapping


def structure_priority(row):
    alignment = row.get("structure_alignment")
    if (alignment and alignment["eligible"] and not alignment.get("shared_template")
            and not alignment.get("template_dependent")):
        return (0, -alignment["tm_score"])
    return (1, 0)


def shared_template(reference, row, reference_model, candidate_model):
    def template(model):
        name = model.source.get("template") or ""
        return name.split(".")[0].upper()

    reference_template = template(reference_model)
    candidate_template = template(candidate_model)
    reference_pdb = set(reference.get("pdb", [])) | {reference_model.source["id"]}
    candidate_pdb = set(row.get("pdb", [])) | {candidate_model.source["id"]}
    return bool(
        (candidate_template and candidate_template in reference_pdb)
        or (reference_template and reference_template in candidate_pdb)
        or (candidate_template and candidate_template == reference_template)
    )


def reaction_references(candidates, site_references=()):
    direct = [row for row in candidates if row["evidence"] == "A" and not row.get("opposite_direction_only")]
    annotated = [row for row in candidates if row["evidence"] == "B" and row["reviewed"]
                 and row["exact_reaction_annotation"] and not row.get("opposite_direction_only")]
    annotated.sort(key=lambda row: not row.get("pdb"))
    references = [*direct[:3], *annotated[:3]]
    included = {row["accession"] for row in references}
    references.extend(row for row in candidates if row["accession"] in site_references
                      and row["accession"] not in included and not row.get("opposite_direction_only"))
    return references


class StructureSearch:
    def __init__(self, sync):
        self.sync = sync
        self.checkpoints = None
        self.progress = None
        self.cache_alignment_inputs = False
        self.engine = aligner_path()
        self.models = {}
        self.sequences = {}
        self.local_only_checked = set()
        self.fragments = {}
        self.reference_sources = {}
        self.lookup_details = {}
        self.swiss_statuses = {}
        self.fallback_statuses = {}
        self.esmfold_requests = 0

    def find(self, proteins, *, references=False, local_only=False, report=None, search_sequence=False):
        checked = self.reference_sources if references else self.models
        jobs = {}
        for protein in proteins:
            accession, sequence = protein["accession"], protein["sequence"]
            if accession in self.sequences and self.sequences[accession] != sequence:
                for cache in (self.models, self.fragments, self.reference_sources, self.lookup_details,
                              self.swiss_statuses, self.fallback_statuses):
                    cache.pop(accession, None)
                self.local_only_checked.discard(accession)
            self.sequences[accession] = sequence
            if accession not in checked or (
                not local_only and accession in self.local_only_checked and not self.models.get(accession)
            ):
                jobs[accession] = protein
        total = len(proteins)
        cached = total - len(jobs)
        if report:
            report("候选结构查询", cached, total)
        if jobs:
            def lookup(protein):
                discovery = {} if references else None
                mode = False if local_only else self.sync
                attempts = []
                sequence = protein["sequence"]
                prior = protein.get("prior_coordinate_source")
                archived = structure_cache.load_model(sequence, prior) if prior else None
                if archived and not archived.source.get("partial") and not archived.source.get("template_dependent"):
                    attempts.append({"source": "已核验坐标缓存", "id": prior.get("id"), "status": "matched"})
                    return archived, discovery, {"online": bool(mode), "attempts": attempts}
                try:
                    model = find_coordinates(protein, mode, reference_sources=discovery, attempts=attempts,
                                             **({"search_sequence": True} if search_sequence else {}))
                except (OSError, ValueError, TypeError, KeyError, AttributeError) as error:
                    model = None
                    attempts.append({"source": "structure_lookup", "status": "source_unavailable", "reason": str(error)})
                return model or archived, discovery, {"online": bool(mode), "attempts": attempts}

            with ThreadPoolExecutor(max_workers=8) as pool:
                futures = {key: pool.submit(lookup, row) for key, row in jobs.items()}
                if report:
                    for completed, future in enumerate(as_completed(futures.values()), cached + 1):
                        future.result()
                        report("候选结构查询", completed, total)
                for accession, future in futures.items():
                    model, discovery, details = future.result()
                    self.lookup_details[accession] = details
                    if model and model.source.get("partial"):
                        self.fragments[accession] = model
                        model = None
                    if model or accession not in self.models:
                        self.models[accession] = model
                    if discovery is not None:
                        self.reference_sources[accession] = discovery
                    if local_only:
                        self.local_only_checked.add(accession)
                    else:
                        self.local_only_checked.discard(accession)

    def supplement_models(self, missing, *, submit=True, public_only=False):
        with ThreadPoolExecutor(max_workers=4) as pool:
            archived = pool.map(lambda row: swiss_repository(row, self.sync), missing.values())
            for accession, model in zip(missing, archived, strict=True):
                if model:
                    if model.source.get("partial"):
                        previous = self.fragments.get(accession)
                        if not previous or len(model.positions) > len(previous.positions):
                            self.fragments[accession] = model
                    else:
                        self.models[accession] = model
                        self.swiss_statuses[accession] = "repository"
            targets = {key: row["sequence"] for key, row in missing.items() if self.models[key] is None}
            if not targets:
                return
            public = {row["sequence"] for row in missing.values() if public_sequence(row)}
            queued = dict.fromkeys(sequence for sequence in targets.values()
                                   if submit and (not public_only or sequence in public))
            cached = list(dict.fromkeys(sequence for sequence in targets.values() if sequence not in queued))
            projects = {**(project_models(queued, self.sync) if queued else {}),
                        **(project_models(cached, False) if cached else {})}

            def download(sequence):
                project = projects[sequence]
                if project.status != "completed":
                    return None, project.status
                if not project.models:
                    return None, "no_model_returned"
                model = swiss_coordinates(project.models, sequence, self.sync, "SWISS-MODEL 提交建模",
                                          None, authenticated=True)
                return (model, "modeled") if model else (None, "unusable_model")

            downloaded = dict(zip(projects, pool.map(download, projects), strict=True))
            for accession, sequence in targets.items():
                model, status = downloaded[sequence]
                if model and model.source.get("partial"):
                    previous = self.fragments.get(accession)
                    if not previous or len(model.positions) > len(previous.positions):
                        self.fragments[accession] = model
                else:
                    self.models[accession] = model
                self.swiss_statuses[accession] = status

    def supplement_alternatives(self, proteins, *, reference_sequences=()):
        missing = {key: row for key, row in proteins.items() if self.models[key] is None}
        esm_results = {}
        for accession, row in missing.items():
            sequence = row["sequence"]
            if sequence not in esm_results:
                allowed = self.sync and row.get("source") and self.esmfold_requests < esmfold.PUBLIC_REQUESTS_PER_RUN
                if allowed and len(sequence) <= esmfold.MAX_LENGTH and not esmfold.archived_prediction(sequence):
                    self.esmfold_requests += 1
                saved, status = esmfold.predict(sequence, sync=bool(allowed))
                if saved:
                    path, metadata = saved
                    model = match_chain(read_pdb_chains(path), sequence, {
                        "type": "ESMFold v1 预测结构", "id": "esmfold-" + path.stem[:12],
                        "file": metadata["file"], "sha256": metadata["sha256"], "url": esmfold.SOURCE_PAGE,
                    }, predicted=True)
                    esm_results[sequence] = (model, "modeled" if model else "unusable_model")
                else:
                    if status == "not_cached" and self.sync and self.esmfold_requests >= esmfold.PUBLIC_REQUESTS_PER_RUN:
                        status = "public_budget"
                    esm_results[sequence] = (None, status)
            model, status = esm_results[sequence]
            self.fallback_statuses.setdefault(accession, {})["esmfold"] = status
            if model:
                self.models[accession] = model

        missing = {key: row for key, row in missing.items() if self.models[key] is None}
        if not missing:
            return
        templates = []
        for accession, row in proteins.items():
            model = self.models[accession]
            if model and not model.source.get("template_dependent"):
                if template := template_model.read_template(row["sequence"], model.source, model.positions):
                    templates.append(template)
        python = template_model.worker_python()

        def model_target(sequence):
            saved, status = template_model.reconstruct(sequence, templates, python)
            if not saved and sequence in reference_sequences:
                diagnosis = {}
                for template in experimental_templates(sequence, self.sync, diagnosis=diagnosis):
                    saved, status = template_model.reconstruct(sequence, [template], python)
                    if saved:
                        break
            if not saved:
                return None, status
            path, metadata = saved
            model = match_chain(read_pdb_chains(path), sequence, metadata, predicted=False)
            if model and len(model.positions) == len(sequence):
                return model, "modeled"
            return None, "unusable_model"

        sequences = list(dict.fromkeys(row["sequence"] for row in missing.values()))
        with ThreadPoolExecutor(max_workers=6) as pool:
            outcomes = dict(zip(sequences, pool.map(model_target, sequences), strict=True))
        for accession, row in missing.items():
            model, status = outcomes[row["sequence"]]
            self.fallback_statuses[accession]["template"] = status
            if model:
                self.models[accession] = model

    def supplement_regional_models(self, proteins, references):
        missing = {accession: row["sequence"] for accession, row in proteins.items()
                   if self.models[accession] is None and len(row["sequence"]) > esmfold.MAX_LENGTH}
        if not missing:
            return

        def direct_templates(rows):
            for row in rows:
                accession = row["accession"]
                model = self.models[accession]
                if model and not model.source.get("template_dependent"):
                    source = {**model.source, "target_accession": accession}
                    if template := template_model.read_template(row["sequence"], source, model.positions):
                        yield template

        templates = list(direct_templates(references)) or list(direct_templates(proteins.values()))
        python = template_model.worker_python()

        def model_region(sequence):
            saved, status = template_model.reconstruct_region(sequence, templates, python, MIN_FRAGMENT_RESIDUES)
            if not saved:
                return None, status
            path, metadata, start, stop = saved
            fragment = sequence[start - 1:stop]
            model = match_chain(read_pdb_chains(path), fragment, metadata, predicted=False)
            if not model or len(model.positions) != len(fragment):
                return None, "unusable_model"
            positions = tuple(position + start - 1 for position in model.positions)
            source = {**model.source, "partial": True, "residue_start": start, "residue_end": stop,
                      "coordinate_coverage": len(positions) / len(sequence)}
            return Coordinates(model.residues, source, positions), "modeled"

        sequences = list(dict.fromkeys(missing.values()))
        with ThreadPoolExecutor(max_workers=4) as pool:
            outcomes = dict(zip(sequences, pool.map(model_region, sequences), strict=True))
        for accession, sequence in missing.items():
            model, status = outcomes[sequence]
            self.fallback_statuses.setdefault(accession, {})["regional_template"] = status
            if model:
                self.models[accession] = model

    def score(self, candidates, seeds, *, prepare_sites=None, site_references=frozenset(), reference_candidates=None,
              cached_only=False, fill_missing=False):
        summary = {"method": "US-align", "candidates": len(candidates), "references": [], "statuses": {}}
        if fill_missing:
            summary["policy_version"] = STRUCTURE_POLICY_VERSION
        if not candidates:
            return {**summary, "status": "no_candidates"}

        alternatives = reference_candidates if reference_candidates is not None else (
            reaction_references(candidates, site_references) if fill_missing or not seeds else ())
        references = list(seeds or alternatives)
        if self.progress and references:
            self.progress("参考酶结构查询", 0, len(references))
        self.find(references, references=True, search_sequence=fill_missing)
        if fill_missing and not any(model and not model.source.get("template_dependent") and not model.source.get("partial")
                                    for model in (self.models[row["accession"]] for row in references)):
            known = {row["sequence"] for row in references}
            extra = [row for row in alternatives if row["sequence"] not in known]
            self.find(extra, references=True, search_sequence=True)
            references.extend(extra)
        can_align = self.engine and any(self.models[row["accession"]] or self.fragments.get(row["accession"])
                                       for row in references)
        self.find(candidates, references=cached_only, local_only=self.sync == QUERY_ONLY and not can_align and not fill_missing,
                  report=self.progress)
        summary["reference_sources"] = [
            {"accession": row["accession"], **self.reference_sources[row["accession"]]} for row in references
        ]
        proteins = {row["accession"]: row for row in [*references, *candidates]}

        def reuse_exact_coordinates():
            by_sequence = {row["sequence"]: self.models[key] for key, row in proteins.items() if self.models[key]}
            for key, row in proteins.items():
                if self.models[key] is None and row["sequence"] in by_sequence:
                    self.models[key] = by_sequence[row["sequence"]]

        reuse_exact_coordinates()
        missing = {key: row for key, row in proteins.items() if self.models[key] is None}
        allow_prediction = not cached_only or bool(fill_missing and self.sync and references)
        prediction_targets = {key: row for key, row in proteins.items()
                              if self.models[key] is None or self.models[key].source.get("template_dependent")}
        use_af3 = allow_prediction and not structure_cache.exclude_af3()
        summary["af3"] = (predict_missing(row["sequence"] for row in prediction_targets.values())
                          if use_af3 else "excluded" if structure_cache.exclude_af3() else "cached_only")
        if use_af3:
            for accession, row in prediction_targets.items():
                if predicted := af3_coordinates(row["sequence"]):
                    self.models[accession] = predicted
        if not cached_only or fill_missing and references:
            remaining = {key: row for key, row in missing.items() if self.models[key] is None}
            if remaining:
                if self.progress:
                    self.progress("补查与生成缺失结构", 0, len(remaining))
                self.supplement_models(remaining, submit=allow_prediction, public_only=cached_only)
                self.supplement_alternatives(proteins, reference_sequences={row["sequence"] for row in references
                                                                            if public_sequence(row)}
                                             if fill_missing else ())
                reuse_exact_coordinates()
        for accession in proteins:
            if self.models[accession] is None and accession in self.fragments:
                self.models[accession] = self.fragments[accession]
                if self.models[accession].source["type"].startswith("SWISS-MODEL"):
                    self.swiss_statuses[accession] = "partial_model"
        if not cached_only or fill_missing and references:
            self.supplement_regional_models(proteins, references)
        summary["swiss_model"] = dict(Counter(
            self.swiss_statuses[key] for key in proteins if key in self.swiss_statuses
        ))
        summary["structure_gaps"] = [
            {"accession": key, "status": self.swiss_statuses.get(key), "fallbacks": self.fallback_statuses.get(key, {}),
             **({"lookup": self.lookup_details[key]} if self.lookup_details.get(key, {}).get("attempts") else {})}
            for key in proteins if self.models[key] is None
        ]
        summary["fallback_models"] = {
            method: dict(Counter(self.fallback_statuses[key][method] for key in proteins
                                 if method in self.fallback_statuses.get(key, {})))
            for method in ("esmfold", "template", "regional_template")
        }
        summary["fallback_coordinates"] = [
            {"accession": key, "structure": self.models[key].source}
            for key in proteins if "modeled" in self.fallback_statuses.get(key, {}).values() and self.models[key]
        ]
        for row in candidates:
            accession = row["accession"]
            row.pop("modeling_status", None)
            row.pop("coordinate_source", None)
            row.pop("structure_alignment", None)
            row.pop("structure_lookup", None)
            row.pop("structure_pairs", None)
            if model := self.models[accession]:
                row["coordinate_source"] = model.source
            else:
                row["structure_lookup"] = self.lookup_details.get(accession, {})
                if accession in self.swiss_statuses:
                    row["modeling_status"] = self.swiss_statuses[accession]
        summary["candidates_with_coordinates"] = sum(self.models[row["accession"]] is not None for row in candidates)
        usable = [row for row in references if self.models[row["accession"]] is not None]
        if not seeds:
            usable.sort(key=lambda row: (
                not (row["accession"] in site_references
                     and self.models[row["accession"]].source["type"] == EXPERIMENTAL_PDB),
                bool(self.models[row["accession"]].source.get("partial")),
                row["evidence"] != "A",
            ))
            usable = usable[:1]
        summary["references"] = [
            {"accession": row["accession"], "name": row["name"], "structure": self.models[row["accession"]].source,
             "selection": "provided_or_curated" if row in (seeds or ()) else "direct_evidence" if row["evidence"] == "A"
             else "reviewed_reaction_annotation"}
            for row in usable
        ]
        if prepare_sites and usable:
            prepare_sites(candidates, usable)
        if self.engine and usable:
            self.align(candidates, usable)
            counts = Counter(row["structure_status"] for row in candidates)
            status = "ok" if counts["eligible"] else "partial_alignment" if counts["partial_alignment"] else "no_eligible_alignment"
        else:
            for row in candidates:
                row["structure_status"] = "not_aligned" if row.get("coordinate_source") else "no_structure"
            status = "aligner_unavailable" if not self.engine else "no_reference_structure" if references else "no_reference"
        return {**summary, "status": status, "statuses": dict(Counter(row["structure_status"] for row in candidates))}

    def align(self, candidates, references):
        total = len(candidates)
        completed = 0
        if self.progress:
            self.progress("候选结构比对检查", completed, total)

        def run_batch(pool, work, batch):
            nonlocal completed
            for future in as_completed([pool.submit(work, row) for row in batch]):
                future.result()
                completed += 1
                if self.progress:
                    self.progress("候选结构比对检查", completed, total)

        with TemporaryDirectory() as temp:
            directory = Path(temp)
            files = {}
            for row in [*references, *candidates]:
                accession = row["accession"]
                if accession not in files and (model := self.models[accession]):
                    path = directory / f"{len(files)}.pdb"
                    write_chain(path, model)
                    files[accession] = path
            with ThreadPoolExecutor(max_workers=4) as pool:
                work = lambda row: self.align_candidate(row, references, files)
                if self.checkpoints is None:
                    run_batch(pool, work, candidates)
                    return

                def inputs(row):
                    accession = row["accession"]
                    model = self.models.get(accession)
                    return [accession, row["sequence"], row.get("pdb"), row.get("residue_screen"),
                            digest(files[accession]) if accession in files else None,
                            [model.source, model.positions, [atom[2] for atom in model.residues]] if model else None]

                reference_inputs = [inputs(row) for row in references]
                engine_hash = digest(Path(self.engine))
                fields = ("structure_status", "structure_alignment", "residue_screen", "structure_pairs")
                for offset in range(0, len(candidates), 16):
                    batch = candidates[offset:offset + 16]
                    signature_inputs = ["pairs-v1", engine_hash, reference_inputs, [inputs(row) for row in batch]]
                    if self.cache_alignment_inputs:
                        signature_inputs.append(structure_cache.CACHE_VERSION)
                    signature = input_signature(signature_inputs)
                    name = f"batch_{offset // 16 + 1}"
                    if (saved := self.checkpoints.load(name, identity=signature)) is not None:
                        for row, data in zip(batch, saved, strict=True):
                            if mapping := data.get("residue_screen", {}).get("coordinate_mapping"):
                                data["residue_screen"]["coordinate_mapping"] = {int(key): value for key, value in mapping.items()}
                            row.update(data)
                        completed += len(batch)
                        if self.progress:
                            self.progress("候选结构比对检查", completed, total)
                        continue
                    run_batch(pool, work, batch)
                    if all(row["structure_status"] != "alignment_failed" for row in batch):
                        self.checkpoints.save(name, [{key: row[key] for key in fields if key in row} for row in batch],
                                              identity=signature)

    def align_candidate(self, row, references, files):
        accession = row["accession"]
        if accession not in files:
            row["structure_status"] = "no_structure"
            return
        self_reference = any(row["sequence"] == reference["sequence"] for reference in references)
        row["structure_pairs"] = []
        comparisons = []
        correspondences = {}
        for reference in references:
            seed = reference["accession"]
            if reference["sequence"] == row["sequence"]:
                continue
            reference_model, candidate_model = self.models[seed], self.models[accession]
            pair = dict(reference_accession=seed, candidate_accession=accession, status="alignment_failed",
                        reference_chain=reference_model.source.get("chain"),
                        candidate_chain=candidate_model.source.get("chain"))
            row["structure_pairs"].append(pair)
            site_screen = row.get("residue_screen", {})
            check_sites = bool(site_screen.get("sites") and site_screen["seed_accession"] == seed)
            detailed = check_sites or self.cache_alignment_inputs
            if reference_model.source.get("partial") or candidate_model.source.get("partial"):
                prefix = files[seed].with_name(f"{files[seed].stem}-{files[accession].stem}")
                alignment, reference_model, candidate_model = compare_fragments(
                    self.engine, prefix, reference_model, candidate_model, reference["sequence"], row["sequence"],
                    detailed=detailed, outcome=pair,
                )
            else:
                alignment = compare_pair(
                    self.engine, files[seed], files[accession], len(reference["sequence"]), len(row["sequence"]),
                    detailed=detailed,
                )
            if alignment:
                columns = alignment.pop("alignment_columns", None)
                if self.cache_alignment_inputs and not check_sites:
                    # The compact US-align report used for ranking gives TM-scores to four decimal places.
                    for field in ("tm_score", "tm_reference", "tm_candidate"):
                        alignment[field] = round(alignment[field], 4)
                    alignment["eligible"] = (not alignment.get("partial") and alignment["tm_score"] >= MIN_TM_SCORE
                                             and min(alignment["reference_coverage"], alignment["candidate_coverage"])
                                             >= MIN_COVERAGE)
                alignment.update(
                    reference_accession=seed, reference_structure=reference_model.source,
                    candidate_structure=candidate_model.source,
                    reference_input_fraction=len(reference_model.residues) / len(reference["sequence"]),
                    candidate_input_fraction=len(candidate_model.residues) / len(row["sequence"]),
                    shared_template=shared_template(reference, row, reference_model, candidate_model),
                    template_dependent=bool(candidate_model.source.get("template_dependent")
                                            or reference_model.source.get("template_dependent")),
                )
                mapping = coordinate_mapping(columns, reference_model, candidate_model) if detailed else {}
                if self.cache_alignment_inputs:
                    originals = self.models[seed], self.models[accession]
                    keys = [structure_cache.save_model(sequence, model)
                            for sequence, model in zip((reference["sequence"], row["sequence"]), originals, strict=True)]
                    if mapping:
                        correspondences[seed] = structure_cache.save_correspondence(keys, originals[0].positions, mapping)
                if check_sites:
                    site_screen["structure_alignment"] = alignment
                    site_screen["coordinate_mapping"] = mapping
                pair.update({k: alignment[k] for k in ("tm_reference", "tm_candidate", "rmsd_A", "aligned_residues",
                             "reference_coverage", "candidate_coverage", "eligible", "partial") if k in alignment})
                pair["status"] = "aligned"
                comparisons.append(alignment)
        if self_reference:
            row["structure_status"] = "reference"
        elif comparisons:
            best = max(comparisons, key=lambda alignment: (
                alignment["eligible"] and not alignment["shared_template"] and not alignment["template_dependent"],
                not alignment.get("partial"),
                full_length_structure_score(alignment) or 0,
            ))
            row["structure_alignment"] = best
            if correspondences:
                best["site_correspondences"] = correspondences
            if best.get("partial"):
                row["structure_status"] = "partial_alignment"
            elif best["template_dependent"]:
                row["structure_status"] = "template_dependent"
            elif best["shared_template"]:
                row["structure_status"] = "shared_template"
            else:
                row["structure_status"] = "eligible" if best["eligible"] else "below_threshold"
        else:
            row["structure_status"] = "alignment_failed"
