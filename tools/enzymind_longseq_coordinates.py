"""Index existing permitted coordinate files by observed full chain, independent of filename."""

import hashlib, json, os, re
from collections import defaultdict
from tools.enzymind_longseq_baseline import OUT
from enzyme_miner.enzymind_p2_structures import AMINO_ACIDS, chain_input, cif_chains
from enzyme_miner.structure_cache import permitted_source
from enzyme_miner.sources import write_json


def chains(buf):
    items = defaultdict(dict)
    for line in buf.splitlines():
        if line.startswith(b"ENDMDL"):
            break
        if line.startswith(b"ATOM  ") and line[12:16].strip() == b"CA" and line[16:17] in (b" ", b"A"):
            ch = line[21:22].decode("ascii").strip()
            items[ch].setdefault(line[22:27], AMINO_ACIDS.get(line[17:20].strip().decode("ascii"), "?"))
    for chain, positions in items.items():
        seq = "".join(positions.values())
        if seq and "?" not in seq:
            yield chain, seq


def index(out):
    os.environ["ENZYME_MINER_EXCLUDE_AF3"] = "1"
    folder = out / "library"
    dst = folder / "coordinates.json"
    existing = json.loads(dst.read_bytes()) if dst.exists() else {}
    files = {}
    by_id = defaultdict(list)
    bad = 0
    templates = defaultdict(list)
    for source in ("shared/cache/raw", "inputs"):
        for p in sorted((out / source).iterdir()):
            if (
                p.suffix not in (".pdb", ".cif", ".mmcif")
                or not p.is_file()
                or not permitted_source(dict(file=p.as_posix()))
            ):
                continue
            if source.endswith("raw") and not re.fullmatch(
                r"(?:AF-[A-Z0-9]+-F[0-9]+-model_v[0-9]+|structure_pdb_[a-zA-Z0-9]{4}|structure_swiss_[a-f0-9]+)\.(?:pdb|mmcif|cif)",
                p.name,
            ):
                continue
            buf = p.read_bytes()
            sha = hashlib.sha256(buf).hexdigest()
            records = existing.get("files", {}).get(sha)
            if records is None:
                records = []
                try:
                    views = cif_chains(buf) if p.suffix != ".pdb" else {None: buf}
                    for original, body in views.items():
                        for chain, seq in chains(body):
                            try:
                                _, clean = chain_input(body, seq, chain)
                            except ValueError:
                                continue
                            records.append([hashlib.sha256(seq.encode()).hexdigest(), original or chain])
                except (KeyError, ValueError, UnicodeError):
                    bad += 1
            files[sha] = records
            for sid, chain in records:
                bucket = templates if p.name.startswith("structure_swiss_") else by_id
                bucket[sid].append(dict(sha256=sha, chain=chain, path=p.relative_to(out).as_posix()))
    write_json(dst, dict(files=files, sources=by_id, excluded_templates=templates, failed=bad))
    print(len(files), len(by_id), "eligible distinct full-chain sequences", bad, "parse failures", flush=True)
    for f in out.glob("A/fixed/*/DEKP.json"):
        for k, r in json.loads(f.read_bytes())["predictions"].items():
            if r["status"] == "structure_missing":
                print(
                    r["accession"],
                    len(by_id.get(k, ())),
                    "alternate chains",
                    len(templates.get(k, ())),
                    "template matches excluded",
                    flush=True,
                )


if __name__ == "__main__":
    index(OUT)
