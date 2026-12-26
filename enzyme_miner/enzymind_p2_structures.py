"""Resolve DEKP coordinates for a selected candidate only. Never change ranking artifacts."""

import re
import json
import os
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import isfinite
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.error import HTTPError
from urllib.request import urlopen

from .enzymind_p2_transport import P2, LONG_ROOT, relative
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


def cif_chains(body):
    """Convert the first mmCIF model one chain at a time, retaining all backbone atoms."""
    import shlex
    columns = []
    chains = {}
    for line in body.decode("utf8", "replace").splitlines():
        line=line.strip()
        if line.startswith("_atom_site."):
            columns.append(line.split(".",1)[1])
            continue
        if line.startswith(("#", "loop_", "_")):
            columns.clear()
        if not columns or not line.startswith("ATOM "):
            continue
        values=shlex.split(line)
        if len(values)!=len(columns):
            raise ValueError("unsupported_mmcif_atom_loop")
        r=dict(zip(columns,values))
        if r.get("pdbx_PDB_model_num","1")!="1" or r.get("label_alt_id",".") not in (".","?","A"):
            continue
        chain=r["label_asym_id"]
        xyz=[float(r["Cartn_"+c]) for c in "xyz"]
        if any(not isfinite(v) or len(f"{v:8.3f}")>8 for v in xyz):
            raise ValueError("invalid_coordinates")
        lines=chains.setdefault(chain,[])
        num=int(r["label_seq_id"])
        if num<1 or num>9999:
            raise ValueError("unsupported_residue_number")
        code=r["label_comp_id"]
        atom=r["label_atom_id"]
        if len(code)>3 or len(atom)>4:
            raise ValueError("unsupported_atom")
        lines.append(f"ATOM  {len(lines)+1:5d} {atom:^4s} {code:>3s} A{num:4d}    "
                     +"".join(f"{v:8.3f}" for v in xyz)+"  1.00  0.00          "+r.get("type_symbol",atom[0]).rjust(2))
    return {k:("\n".join(v)+"\n").encode("ascii") for k,v in chains.items()}


def coordinate_input(body, sequence, chain=""):
    if b"_atom_site." not in body:
        return chain_input(body,sequence,chain)
    reasons=[]
    for identifier,pdb in cif_chains(body).items():
        if chain and chain!=identifier:
            continue
        try:
            return identifier,chain_input(pdb,sequence)[1]
        except ValueError as e:
            reasons.append(str(e))
    raise ValueError(",".join(dict.fromkeys(reasons)) or "no_matching_chain")


@lru_cache(maxsize=1)
def coordinate_index(path, revision):
    return json.loads(path.read_bytes())["sources"]


def indexed_options(row):
    from .structure_cache import permitted_source
    base=os.environ.get("ENZYME_MINER_LONGSEQ_OUTPUT")
    if not base:
        return
    root=Path(base).resolve()
    file=root/"library/coordinates.json"
    if not root.is_relative_to(LONG_ROOT.resolve()) or not file.is_file():
        return
    sid=sha256(row["sequence"].encode("ascii")).hexdigest()
    for ref in coordinate_index(file,file.stat().st_mtime_ns).get(sid,[]):
        path=(root/ref["path"]).resolve()
        if (path.parent in {root/"shared/cache/raw",root/"inputs"} and path.is_file()
                and permitted_source({"file":path.as_posix()})):
            yield path.name,ref["chain"],ref["sha256"],path


def local_options(row, roots):
    """Only explicit public input roots. A basename alone never establishes identity."""
    from .structure_cache import permitted_source
    src=row.get("coordinate_source") or {}
    names=[row.get("sequence_id"),row.get("accession"),*(row.get("accessions") or [])]
    for d in roots:
        base=Path(d).resolve()
        if not permitted_source({"file":base.as_posix()}):
            continue
        files=[]
        if src.get("sha256") and permitted_source(src):
            name=str(src.get("file") or "")
            if Path(name).name==name and name.endswith((".pdb",".cif",".mmcif")):
                files.append((name,src["sha256"]))
        for prefix in names:
            if isinstance(prefix,str) and re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*",prefix):
                files.extend((prefix+ext,None) for ext in (".pdb",".cif",".mmcif"))
        for name,expected in dict.fromkeys(files):
            path=(base/name).resolve()
            if path.parent==base and path.is_file() and permitted_source({"file":path.as_posix()}):
                yield name,"",expected,None


def write_atomic(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("wb", dir=path.parent, delete=False) as f:
        f.write(body)
    Path(f.name).replace(path)


def options(row):
    from .structure_cache import permitted_source
    src = row.get("coordinate_source") or {}
    if not permitted_source(src):
        src = {}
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
    if not directory.is_relative_to(P2.resolve()) and not directory.is_relative_to(LONG_ROOT.resolve()):
        raise ValueError("invalid P2 structure directory")
    from .sources import RAW

    errors = []
    from itertools import chain as concatenate
    def public_pdb():
        refs=[r for group in (row.get("source_records") or {}).values() for r in group]
        keys=set()
        for record in (row,*refs):
            for code in re.findall(r"\b[0-9][A-Za-z0-9]{3}\b",str(record.get("pdb", ""))):
                keys.add(code.upper())
        for key in sorted(keys):
            for ext in (".pdb",".cif"):
                yield "structure_pdb_"+key+ext,"",None,"https://files.rcsb.org/download/"+key+ext

    for file, chain, expected, url in concatenate(options(row),indexed_options(row),local_options(row,roots),public_pdb()):
        saved = directory / "raw" / file
        # A replacement in an authoritative input directory must supersede a previous download.
        paths = [*(Path(d) / file for d in roots), RAW / file, ROOT / "data/raw" / file, saved]
        if isinstance(url, Path):
            paths=[url]
            url=None
        try:
            body = None
            for path in dict.fromkeys(paths):
                if path.is_file():
                    buf = path.read_bytes()
                    if not expected or sha256(buf).hexdigest() == expected:
                        body = buf
                        break
            if body is None:
                if not online or not url:
                    errors.append("coordinates_not_cached")
                    continue
                with urlopen(url, timeout=15) as response:
                    body = response.read()
            checksum = sha256(body).hexdigest()
            if expected and expected != checksum:
                raise ValueError("source_checksum_changed")
            chain, clean = coordinate_input(body, row["sequence"], chain)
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
        except (ValueError, KeyError, UnicodeError) as exc:
            errors.append(str(exc)[:80])
    return dict(structure_status=",".join(dict.fromkeys(errors)) or "no_candidate_structure")


def match_batch(rows, directory, profile):
    def match(r):
        return r["sequence_id"], resolve(
            r, directory, online=profile.get("online", True), roots=profile.get("coordinate_roots", ())
        )

    with ThreadPoolExecutor(max_workers=4) as pool:
        return dict(pool.map(match, rows))
