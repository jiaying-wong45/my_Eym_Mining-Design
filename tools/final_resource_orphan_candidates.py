"""Build the fixed Orphan-335 candidate table with the author's retrieval code."""

from collections import Counter, defaultdict
import csv
from gc import collect
from hashlib import file_digest, sha1
from importlib.metadata import version
from io import BytesIO, TextIOWrapper
import json
import os
from pathlib import Path
import pickle
import shutil
import sys
from zipfile import ZipFile

import pandas as pd
from rdkit import rdBase

from tools.final_resource_enzymecage import DATASET, OUTPUT, ROOT, SOURCE


QUERY = 'dataset/internal-test-set/Orphan-335/Orphan-335.csv'
HISTORICAL = 'dataset/RHEA/2023-07-12/rhea_rxn2uids.csv'
LATER = 'dataset/RHEA/2025-02-05/rhea_rxn2uids.csv'
METADATA = ('dataset/others/uid_to_proevi.pkl', 'dataset/others/uid_to_taxdis.pkl')
FIELDS = ['CANO_RXN_SMILES', 'UniprotID', 'sequence']
BATCH_SIZE = 12
DESTINATION = OUTPUT / 'model_inputs/D02'
RESULT = DESTINATION / 'Orphan-335_retrievel_cands.csv'


class PrimitiveUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError(f'Unexpected object constructor in released evidence table: {module}.{name}')


def sha256(path):
    with path.open('rb') as handle:
        return file_digest(handle, 'sha256').hexdigest()


def publish_json(path, payload):
    partial = path.with_suffix('.json.partial')
    partial.write_bytes((json.dumps(payload, indent=2) + '\n').encode('utf-8'))
    os.replace(partial, path)


def load_released_retriever():
    tree = json.loads((OUTPUT / 'source_checks/D02_D03_EnzymeCAGE_author_tree.json').read_bytes())
    expected = {record['path']: record for record in tree['tree'] if record['type'] == 'blob'}
    scripts = ('retrieve.py', 'utils.py', 'enzymecage/__init__.py', 'enzymecage/base.py')
    source_dir = ROOT / 'tmp/enzymecage_verified_orphan_retriever'
    with ZipFile(SOURCE) as archive:
        for relative in scripts:
            blob = archive.read('EnzymeCAGE-HEAD/' + relative)
            oid = sha1(f'blob {len(blob)}\0'.encode('ascii') + blob).hexdigest()
            if oid != expected[relative]['sha'] or len(blob) != expected[relative]['size']:
                raise ValueError(f'Author candidate generator Git blob differs: {relative}')
            path = source_dir / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(blob)
    sys.path.insert(0, str(source_dir))
    import retrieve

    # The released script invokes Counter without importing it.
    retrieve.Counter = Counter
    return retrieve, {relative: expected[relative]['sha'] for relative in scripts}


def released_inputs():
    with ZipFile(DATASET) as archive:
        with archive.open(QUERY) as handle:
            queries = pd.read_csv(handle, usecols=[FIELDS[0]], dtype=str)
        with archive.open(HISTORICAL) as handle:
            known = pd.read_csv(handle, usecols=FIELDS, dtype=str)
        evidence, taxonomy = (PrimitiveUnpickler(BytesIO(archive.read(member))).load() for member in METADATA)
    if queries.empty or queries[FIELDS[0]].isna().any() or not queries[FIELDS[0]].is_unique or len(queries) != 335:
        raise ValueError('The official Orphan-335 reaction column is missing or no longer contains 335 unique queries')
    if known[FIELDS].isna().any().any():
        raise ValueError('The author historical reaction table contains missing required cells')
    return queries, known, evidence, taxonomy


def candidate_batch(retrieve, part, database, evidence, taxonomy, excluded_queries, path):
    with rdBase.BlockLogs():
        candidates = retrieve.run_retrieval(part, database, FIELDS[0], evidence, taxonomy, exclude_rxns=excluded_queries)
    if set(candidates[FIELDS[0]]) != set(part[FIELDS[0]]) or excluded_queries & set(candidates['similar_rxn']):
        raise ValueError('Candidate generation lost a query or used a held-out query as a reference reaction')
    partial = path.with_suffix('.csv.partial')
    candidates.to_csv(partial, index=False, lineterminator='\n')
    os.replace(partial, path)
    return len(candidates)


def validate_result(path, database, query_reactions):
    references = defaultdict(set)
    for reaction, uid in database[[FIELDS[0], FIELDS[1]]].itertuples(index=False, name=None):
        references[reaction].add(uid)
    candidates = defaultdict(set)
    sources = defaultdict(set)
    rows = 0
    with path.open(encoding='utf-8', newline='') as handle:
        for row in csv.DictReader(handle):
            reaction, uid, source = row[FIELDS[0]], row[FIELDS[1]], row['similar_rxn']
            if reaction not in query_reactions or source in query_reactions or uid not in references[source]:
                raise ValueError('Output candidate lacks the claimed historical reaction provenance')
            if int(row['Label']) != int(uid in references[reaction]):
                raise ValueError('The native label column does not match the historical annotation lookup')
            candidates[reaction].add(uid)
            sources[reaction].add(source)
            rows += 1
    if set(candidates) != query_reactions or any(len(selected) > 10 for selected in sources.values()):
        raise ValueError('The aggregated Orphan-335 table violates the original author retrieval scope')
    return candidates, rows


def posthoc_coverage(candidates):
    expected, later = set(), set()
    with ZipFile(DATASET) as archive:
        for member, destination in ((QUERY, expected), (LATER, later)):
            with archive.open(member) as binary, TextIOWrapper(binary, encoding='utf-8-sig') as handle:
                for row in csv.DictReader(handle):
                    reaction, uid = row[FIELDS[0]], row[FIELDS[1]]
                    if reaction in candidates:
                        destination.add((reaction, uid))
    retrieved = {(reaction, uid) for reaction, uids in candidates.items() for uid in uids}
    return {'official_test_annotated_pairs': len(expected), 'official_test_pairs_retained_in_candidates': len(expected & retrieved),
            'later_snapshot_annotated_pairs': len(later), 'later_snapshot_pairs_retained_in_candidates': len(later & retrieved)}


def main():
    if os.environ.get('PYTHONHASHSEED') != '0':
        raise ValueError('Start the candidate run with PYTHONHASHSEED=0 to freeze the author set iteration order')
    baseline = json.loads((ROOT / 'results/p0_public_benchmarks/cage_baseline.json').read_bytes())
    dataset_hash = sha256(DATASET)
    if dataset_hash != baseline['archive_sha256']:
        raise ValueError('Official EnzymeCAGE input archive differs from the pinned baseline')
    retrieve, source_hashes = load_released_retriever()
    queries, database, evidence, taxonomy = released_inputs()
    scope = set(queries[FIELDS[0]])
    run = {'dataset_archive_sha256': dataset_hash, 'source_git_objects': source_hashes,
           'orchestration_sha256': sha256(Path(__file__)), 'batch_size': BATCH_SIZE, 'python_hash_seed': 0,
           'tool_versions': {'rdkit': rdBase.rdkitVersion, 'pandas': version('pandas')}}
    work = DESTINATION / 'orphan_candidate_batches'
    work.mkdir(parents=True, exist_ok=True)
    metadata = work / 'run_inputs.json'
    if metadata.is_file() and json.loads(metadata.read_bytes()) != run:
        raise ValueError('Existing Orphan-335 checkpoints use a different run configuration')
    publish_json(metadata, run)

    files = []
    for start in range(0, len(queries), BATCH_SIZE):
        path = work / f'batch_{start:04d}.csv'
        receipt = path.with_suffix('.json')
        if (not path.is_file() or not receipt.is_file()
                or json.loads(receipt.read_bytes())['sha256'] != sha256(path)):
            rows = candidate_batch(retrieve, queries.iloc[start:start + BATCH_SIZE], database, evidence, taxonomy, scope, path)
            publish_json(receipt, {'sha256': sha256(path), 'rows': rows})
        files.append(path)
        collect()
        print(f'Orphan-335 candidate queries completed: {min(start + BATCH_SIZE, len(queries))}/{len(queries)}', flush=True)

    staging = RESULT.with_suffix('.csv.partial')
    with staging.open('wb') as output:
        for index, path in enumerate(files):
            with path.open('rb') as batch:
                header = batch.readline()
                if not index:
                    output.write(header)
                shutil.copyfileobj(batch, output)
    candidates, rows = validate_result(staging, database, scope)
    os.replace(staging, RESULT)
    final = {**run, 'history_archive_member': HISTORICAL, 'query_archive_member': QUERY,
             'query_fields_passed_to_retriever': [FIELDS[0]], 'queries': len(scope), 'historical_rows': len(database),
             'candidate_rows': rows, 'distinct_reaction_candidate_pairs': sum(map(len, candidates.values())),
             'max_historical_reactions_per_query': 10, 'only_runtime_source_fix': 'add missing collections.Counter import',
             'output': RESULT.relative_to(ROOT).as_posix(), 'output_sha256': sha256(RESULT),
             'candidate_label_semantics': 'author historical annotation lookup; zero does not assert experimental inactivity',
             'posthoc': posthoc_coverage(candidates), 'enzyme_cage_inference_executed': False}
    publish_json(OUTPUT / 'orphan_335_candidate_run.json', final)
    print(json.dumps({'queries': len(scope), 'candidate_rows': rows, **final['posthoc']}))


if __name__ == '__main__':
    main()
