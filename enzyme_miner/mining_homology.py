"""Independent, provenance-preserving homolog and profile retrieval."""

from collections import defaultdict
import csv
import os
from importlib.metadata import version
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from .benchmarks import fingerprint
from .compatibility.inputs import provenance, read_json
from .domain_evidence import scan_pfam
from .ezhit_full_worker import exclusive
from .long_sequence import valid_protein_sequence
from .sources import digest, write_json


ALIGNMENT_FIELDS = "query,target,pident,qcov,tcov,evalue,bits,alnlen,qstart,qend,tstart,tend"


def read_seeds(entries, source):
    """Derive all signatures from curated historical reference proteins."""
    seeds, profiles = {}, defaultdict(list)
    for entry in entries:
        accession, citation = entry["accession"], entry["publication"]
        path = source / f"{accession}.json"
        receipt = provenance(path)
        row = read_json(path)
        sequence = row["sequence"]["value"]
        if row["primaryAccession"] != accession or not citation or not valid_protein_sequence(sequence):
            raise ValueError(f"Invalid historical reference protein {accession}")
        links = row["uniProtKBCrossReferences"]
        interpro = sorted(link["id"] for link in links if link["database"] == "InterPro")
        seeds[accession] = {**entry, "sequence": sequence, "sequence_sha256": fingerprint(sequence),
                            "provider": receipt, "interpro": interpro}
        for link in links:
            if link["database"] == "Pfam":
                profiles[link["id"]].append(accession)
    if not seeds:
        raise ValueError("No historical, independently sourced reference proteins")
    return seeds, profiles


def write_fasta(path, records):
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for identifier, sequence in records.items():
            handle.write(f">{identifier}\n{sequence}\n")


def sequence_database(executable, candidates, folder, engine_sha, *, indexed=False, threads=1):
    """Reuse a persistent MMseqs2 sequence database for the identical frozen library."""
    kind = "indexed-protein-database-v1" if indexed else "copied-protein-database"
    key = fingerprint(kind + "\n" + engine_sha + "\n" + "\n".join(sorted(candidates)))
    db = (folder / key).resolve()
    db.mkdir(parents=True, exist_ok=True)
    report, log = db / "receipt.json", db / "createdb.log"

    def existing():
        saved = read_json(report)
        if all((db / path).is_file() and digest(db / path) == sha for path, sha in saved["files_sha256"].items()):
            return db / "target_db", {**saved, "cache_hit": True}
        raise ValueError(f"Invalid persistent MMseqs2 database at {db}")

    if report.exists():
        return existing()
    with exclusive(db / "writer.lock"):
        if report.exists():
            return existing()
        fasta = db / "target.fasta"
        write_fasta(fasta, {seq_id: candidates[seq_id]["sequence"] for seq_id in sorted(candidates)})
        command = [executable, "createdb", fasta.name, "target_db", "--createdb-mode", "0", "--shuffle", "0",
                   "--dbtype", "1", "--threads", "1"]
        with log.open("wb") as stream:
            subprocess.run(command, cwd=db, stdout=stream, stderr=subprocess.STDOUT, check=True)
        index_log = db / "createindex.log"
        if indexed:
            maximum = max(len(row["sequence"]) for row in candidates.values()) + 1
            with index_log.open("wb") as stream, TemporaryDirectory(dir=db, prefix="index-") as interim:
                subprocess.run([executable, "createindex", "target_db", Path(interim).name, "--search-type", "1",
                                "--max-seq-len", str(maximum), "--threads", str(threads), "--split-memory-limit", "2G"],
                               cwd=db, stdout=stream, stderr=subprocess.STDOUT, check=True)
            if not any(db.glob("target_db.idx*")):
                raise ValueError("MMseqs2 index files are missing")
        artifacts = [fasta, *sorted(db.glob("target_db*"))]
        if not (db / "target_db.dbtype").is_file():
            raise ValueError("MMseqs2 did not create a complete protein sequence database")
        saved = {"sequence_count": len(candidates), "database_signature": key, "indexed": indexed,
                 "executable_sha256": engine_sha, "files_sha256": {path.name: digest(path) for path in artifacts},
                 "log_sha256": digest(log)}
        if indexed:
            saved["index_log_sha256"] = digest(index_log)
        write_json(report, saved)
    return db / "target_db", {**saved, "cache_hit": False}


def search_sequences(seeds, library, executable, work, *, identity, coverage, evalue, threads, indexed=False,
                     database_folder=None):
    """Align against the whole manifest. File batching is independent of hit count."""
    if not 0 <= identity <= 1 or not 0 <= coverage <= 1 or evalue <= 0 or threads < 1:
        raise ValueError("Invalid sequence matching thresholds")
    executable = executable.resolve()
    engine = subprocess.check_output([executable, "version"], text=True).strip()
    candidates = library["proteins"]
    matches = defaultdict(list)
    work.mkdir(parents=True, exist_ok=True)
    engine_sha = digest(executable)
    target, database = sequence_database(executable, candidates, database_folder or work.parent.parent / "mmseqs_databases", engine_sha,
                                         indexed=indexed, threads=threads)
    output, log = work / "mmseqs.tsv", work / "mmseqs.log"
    # MMseqs creates several nested 20-digit paths. On Windows a deep task
    # directory can break cleanup before the already-written TSV is parsed.
    scratch = work
    if os.name == "nt" and (tasks := os.environ.get("ENZYME_MINER_WORKBENCH_TASKS")):
        root = Path(tasks).resolve()
        if work.resolve().is_relative_to(root):
            scratch = root
    with TemporaryDirectory(dir=scratch, prefix="mmseqs-") as directory:
        base = Path(directory).resolve()
        query = base / "query.fasta"
        write_fasta(query, {key: row["sequence"] for key, row in seeds.items()})
        maximum_length = max(len(row["sequence"]) for row in (*seeds.values(), *candidates.values()))
        # The stored k-mer index requires the k-mer prefilter to retrieve the complete hit list.
        options = ["--prefilter-mode", "0" if indexed else "2", "--max-seqs", str(len(candidates)),
                   "--createdb-mode", "1", "--shuffle", "0",
                   "--max-seq-len", str(maximum_length + 1), "--alignment-mode", "3",
                   "--min-seq-id", str(identity), "--cov-mode", "0", "-c", str(coverage),
                   "-e", str(evalue), "--threads", str(threads), "--format-output", ALIGNMENT_FIELDS]
        with log.open("wb") as handle:
            process = subprocess.run([executable, "easy-search", query.name, str(target), "matches.tsv", "tmp",
                                      *options], cwd=base, stdout=handle, stderr=subprocess.STDOUT, check=False)
        if process.returncode:
            diagnostic = log.read_text(encoding="utf-8", errors="replace").casefold()
            if indexed and "failed to mmap" in diagnostic:
                indexed_log = work / "mmseqs_indexed.log"
                shutil.copyfile(log, indexed_log)
                hits, receipt = search_sequences(seeds, library, executable, work, identity=identity, coverage=coverage,
                                                 evalue=evalue, threads=threads, indexed=False,
                                                 database_folder=database_folder)
                return hits, {**receipt, "index_retry": {"reason": "memory_map_failed", "log_sha256": digest(indexed_log)}}
            raise ValueError(f"MMseqs2 exited with {process.returncode}. See {log}")
        (base / "matches.tsv").replace(output)
    with output.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, fieldnames=ALIGNMENT_FIELDS.split(","), delimiter="\t"):
            seed, target = row["query"], row["target"]
            if seed not in seeds or target not in candidates:
                raise ValueError("MMseqs2 reported an unexpected sequence")
            evidence = {"type": "MMseqs2", "seed": seed, "reference_reaction": seeds[seed].get("reference_reaction"),
                        "reference_publication": seeds[seed].get("publication"),
                        "identity": float(row["pident"]) / 100,
                        "query_coverage": float(row["qcov"]), "target_coverage": float(row["tcov"]),
                        "evalue": float(row["evalue"]), "bitscore": float(row["bits"]),
                        "alignment_length": int(row["alnlen"]),
                        "query_start": int(row["qstart"]), "query_end": int(row["qend"]),
                        "target_start": int(row["tstart"]), "target_end": int(row["tend"])}
            matches[target].append(evidence)
    return matches, {"version": engine, "executable_sha256": engine_sha, "options": options, "sequence_database": database,
                     "output_sha256": digest(output), "log_sha256": digest(log), "alignments": sum(map(len, matches.values()))}


def search_domains(library, profiles, source, work, *, hmmer_deps=None):
    if hmmer_deps is not None:
        sys.path.insert(0, str(hmmer_deps.resolve()))
    matches = defaultdict(list)
    profile_paths, receipt, integration = [], {}, {}
    for name, seeds in sorted(profiles.items()):
        profile = source / f"{name}.hmm"
        metadata = source / f"{name}.json"
        profile_paths.append(profile)
        h = provenance(profile)
        m = provenance(metadata)
        data = read_json(metadata)["metadata"]
        if data["accession"].upper() != name:
            raise ValueError(f"InterPro returned a different Pfam accession for {name}")
        integration[name] = data["integrated"]
        receipt[name] = {"hmm": h, "interpro_metadata": m, "integrated_interpro": data["integrated"],
                         "name": data["name"], "seeds": seeds}
    if not profile_paths:
        raise ValueError("No Pfam cross-references in the historical seeds")
    candidates = library["proteins"]
    work.mkdir(parents=True, exist_ok=True)
    log = work / "hmmer.log"
    with log.open("w", encoding="utf-8") as handle:
        handle.write(f"PyHMMER {version('pyhmmer')}. Scanning {len(candidates)} whole proteins at Pfam GA thresholds.\n")
        try:
            called = scan_pfam({key: row["sequence"] for key, row in candidates.items()}, profile_paths)
        except (OSError, ValueError) as error:
            handle.write(f"{type(error).__name__}: {error}\n")
            raise
        for identifier, domains in called.items():
            for hit in sorted(domains, key=lambda item: (item["start"], item["end"], item["profile"])):
                name = hit["profile"].split(".")[0]
                matches[identifier].append({**hit, "type": "Pfam/HMMER", "pfam_accession": name,
                                            "seed_accessions": profiles[name], "interpro": integration[name]})
        handle.write(f"Scanned {len(called)} sequences. Detected {sum(map(len, matches.values()))} domains.\n")
    return matches, {"pyhmmer_version": version("pyhmmer"), "thresholds": "Pfam gathering cutoffs",
                     "profiles": receipt, "log_sha256": digest(log), "sequences_scanned": len(called)}


def homology_retrieval(seeds, profiles, library, executable, sources, work, *,
                       identity, coverage, evalue, threads, hmmer_deps=None, indexed=False, scan_loader=None,
                       database_folder=None):
    """Run both search engines independently, even if one fails."""
    receipts, errors, found = {}, {}, defaultdict(list)
    operations = {
        "mmseqs": lambda: search_sequences(seeds, library, executable, work, identity=identity,
                                           coverage=coverage, evalue=evalue, threads=threads, indexed=indexed,
                                           database_folder=database_folder),
        "hmmer": lambda: search_domains(library, profiles, sources, work, hmmer_deps=hmmer_deps),
    }
    if scan_loader is not None:
        from .mining_pfam_cache import search_scan

        operations["hmmer"] = lambda: search_scan(library, seeds, profiles, sources, scan_loader())
    for name, run in operations.items():
        try:
            hits, receipts[name] = run()
        except (OSError, ImportError, ValueError, KeyError, subprocess.CalledProcessError) as error:
            errors[name] = str(error)
            continue
        for key, evidence in hits.items():
            found[key].extend(evidence)
    complete = library["complete"] and not errors
    return {"complete": complete, "status": "complete" if complete else "incomplete",
            "seeds": {key: {field: value for field, value in row.items() if field != "sequence"}
                      for key, row in seeds.items()},
            "tools": receipts, "errors": errors, "library_size": len(library["proteins"]),
            "candidates": [{**library["proteins"][key], "evidence": evidence} for key, evidence in found.items()]}
