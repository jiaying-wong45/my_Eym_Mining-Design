"""Resolve DEKP coordinates for a selected candidate only. Never change ranking artifacts."""

import re
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import isfinite
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.error import HTTPError
from urllib.request import urlopen

from .enzymind_p2_transport import P2, relative
from .sources import ROOT
from .structures import AMINO_ACIDS, UNIPROT_ID


def chain_input(body, sequence, target=""):
    """One model, one chain, exact ordered residues, and finite complete backbone atoms."""
    chains = {}
    for line in body.decode("ascii", errors="replace").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM  ") or len(line) < 54 or line[16] not in " A":
            continue
        chain = line[21].strip()
        if target and chain != target:
            continue
        residues = chains.setdefault(chain, {})
        no = (int(line[22:26]), line[26])
        letter = AMINO_ACIDS.get(line[17:20].strip(), "?")
        code, atoms = residues.setdefault(no, (letter, {}))
        atom = line[12:16].strip()
        if letter != code or atom in atoms or not all(isfinite(float(line[i : i + 8])) for i in (30, 38, 46)):
            raise ValueError("invalid_coordinates")
        atoms[atom] = line
    reason = "no_matching_chain"
    for chain, records in chains.items():
        observed = "".join(code for code, _ in records.values())
        if observed != sequence:
            reason = "partial_chain" if len(observed) < len(sequence) else "sequence_mismatch"
            continue
        if len({pos for pos, _ in records}) != len(records):
            reason = "unsupported_insertion_codes"
            continue
        if any(not {"N", "CA", "C", "O"} <= atoms.keys() for _, atoms in records.values()):
            reason = "incomplete_backbone"
            continue
        lines = [line for _, atoms in records.values() for line in atoms.values()]
        return chain, ("\n".join(lines) + "\nTER\nEND\n").encode("ascii")
    raise ValueError(reason)


def write_atomic(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("wb", dir=path.parent, delete=False) as f:
        f.write(body)
    Path(f.name).replace(path)


def options(row):
    src = row.get("coordinate_source") or {}
    file = src.get("file") or ""
    chain = src.get("chain") or ""
    if chain == "空白链":
        chain = ""
    if re.fullmatch(r"AF-[A-Z0-9]+-F\d+-model_v\d+\.pdb", file):
        yield file, chain, src.get("sha256"), "https://alphafold.ebi.ac.uk/files/" + file
    elif match := re.fullmatch(r"structure_pdb_([a-zA-Z0-9]{4})\.pdb", file):
        yield file, chain, src.get("sha256"), "https://files.rcsb.org/download/" + match[1] + ".pdb"
    lookups = (row.get("structure_lookup") or {}).get("attempts", [])
    ids = [
        row.get("accession"),
        *(row.get("accessions") or []),
        *(row.get("alphafold") or []),
        *((row.get("identifiers") or {}).get("UniProtKB") or []),
        *(record.get("id") for record in lookups if record.get("source") in ("PDBe", "AlphaFold DB")),
    ]
    for acc in dict.fromkeys(x for x in ids if isinstance(x, str) and UNIPROT_ID.fullmatch(x)):
        alt = f"AF-{acc}-F1-model_v6.pdb"
        if file != alt:
            yield alt, "A", None, "https://alphafold.ebi.ac.uk/files/" + alt


def resolve(row, directory, *, online=True, roots=()):
    directory = Path(directory).resolve()
    if not directory.is_relative_to(P2.resolve()):
        raise ValueError("invalid P2 structure directory")
    from .sources import RAW

    errors = []
    for file, chain, expected, url in options(row):
        saved = directory / "raw" / file
        # A replacement in an authoritative input directory must supersede a previous download.
        paths = [*(Path(d) / file for d in roots), RAW / file, ROOT / "data/raw" / file, saved]
        try:
            body = None
            for path in dict.fromkeys(paths):
                if path.is_file():
                    buf = path.read_bytes()
                    if not expected or sha256(buf).hexdigest() == expected:
                        body = buf
                        break
            if body is None:
                if not online:
                    errors.append("coordinates_not_cached")
                    continue
                with urlopen(url, timeout=15) as response:
                    body = response.read()
            checksum = sha256(body).hexdigest()
            if expected and expected != checksum:
                raise ValueError("source_checksum_changed")
            chain, clean = chain_input(body, row["sequence"], chain)
            key = sha256(clean).hexdigest()
            dest = directory / "chains" / (key + ".pdb")
            if not saved.is_file() or sha256(saved.read_bytes()).hexdigest() != checksum:
                write_atomic(saved, body)
            if not dest.is_file() or sha256(dest.read_bytes()).hexdigest() != key:
                write_atomic(dest, clean)
            return dict(
                structure_status="exact_chain",
                chain=chain or "(blank)",
                structure_sha256=key,
                source_sha256=checksum,
                structure_source=file,
                pdbpath=relative(dest),
            )
        except HTTPError as exc:
            errors.append("structure_http_" + str(exc.code))
            exc.close()
        except OSError:
            errors.append("structure_unavailable")
        except ValueError as exc:
            errors.append(str(exc)[:80])
    return dict(structure_status=",".join(dict.fromkeys(errors)) or "no_candidate_structure")


def match_batch(rows, directory, profile):
    def match(r):
        return r["sequence_id"], resolve(
            r, directory, online=profile.get("online", True), roots=profile.get("coordinate_roots", ())
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(match, rows))
