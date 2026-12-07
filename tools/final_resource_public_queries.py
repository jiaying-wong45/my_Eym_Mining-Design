"""Prepare directed query inputs from the frozen public benchmark releases."""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
from hashlib import sha256
from io import BytesIO, TextIOWrapper
import json
from pathlib import Path
from zipfile import ZipFile

from enzyme_miner.chemistry import canonical_molecule
from enzyme_miner.mining_similarity import normalized_reaction
from rdkit import rdBase

from tools.benchmark_data_completion import ARCHIVES, ROOT, digest, reaction_quality, write_csv, write_json
from tools.final_resource_data import OUTPUT


CAGE_FILES = {'D02': 'dataset/internal-test-set/Orphan-335/Orphan-335.csv',
              'D03': 'dataset/internal-test-set/Enzyme-405/Enzyme-405.csv'}
REACTZYME_SPLITS = ('time_split.zip', 'enzyme_smi_split.zip', 'reaction_smi_split.zip')


@lru_cache(maxsize=40000)
def side(smiles):
    components = [canonical_molecule(molecule) for molecule in smiles.split('.')]
    return tuple(sorted(item[0] for item in components)) if all(components) else ()


@lru_cache(maxsize=20000)
def source_reaction(raw):
    parts = raw.split('>')
    if len(parts) != 3:
        return None, 'no_directed_reaction'
    left, right = side(parts[0]), side(parts[2])
    if not left or not right:
        return None, 'invalid_or_generic_structure'
    canonical, state = reaction_quality('.'.join(left) + '>>' + '.'.join(right))
    return canonical, state


def cage_source(record):
    directed = {source_reaction(text) for text in record['representations']}
    if len(directed) != 1:
        return None, 'inconsistent_author_representations_for_query', record['identifiers']
    (reaction, state), = directed
    return reaction, state, record['identifiers']


def reactzyme_source(record, lookup):
    bag = side(record['molecular_bag'])
    if not bag:
        return None, 'invalid_or_generic_molecular_bag', ()
    options = lookup.get(bag, {})
    if not options:
        return None, 'no_exact_component_bag_in_publisher_table', ()
    if len(options) != 1:
        return None, 'ambiguous_reactant_product_assignment', set().union(*options.values())
    (reaction, state), = options
    return reaction, state, options[reaction, state]


@lru_cache(maxsize=16000)
def validate_features(smiles):
    standardized, features = normalized_reaction(smiles)
    return standardized, len(features['drfp'])


def prepare(dataset, split, records, resolver):
    directory = OUTPUT / 'model_inputs' / dataset
    directory.mkdir(parents=True, exist_ok=True)
    ledger, queries = [], []
    for representation, record in sorted(records.items()):
        reaction, state, ids = resolver(record)
        identifier = sha256(representation.encode('utf-8')).hexdigest()
        length = 0
        if state == 'element_and_charge_balanced':
            try:
                reaction, length = validate_features(reaction)
            except ValueError:
                state = 'native_feature_input_rejected'
            else:
                state = 'native_drfp_input_validated'
                queries.append({'id': identifier, 'reaction_smiles': reaction, 'author_rhea_ids': sorted(ids)})
        ledger.append({'query_sha256': identifier, 'pair_rows': record['rows'], 'author_rhea_ids': '|'.join(sorted(ids)),
                       'status': state, 'drfp_feature_length': length})
    query_path, ledger_path = (directory / f'{split}_{suffix}' for suffix in ('reaction_queries.json', 'coverage.csv'))
    write_json(query_path, queries)
    write_csv(ledger_path, ledger)
    counts = Counter(item['status'] for item in ledger)
    return {'split': split, 'official_query_groups': len(records), 'official_test_rows': sum(x['rows'] for x in records.values()),
            'strict_native_input_queries': len(queries),
            'strict_native_input_test_rows': sum(x['pair_rows'] for x in ledger if x['status'] == 'native_drfp_input_validated'),
            'statuses': dict(counts), 'query_path': query_path.relative_to(ROOT).as_posix(), 'query_sha256': digest(query_path),
            'coverage_path': ledger_path.relative_to(ROOT).as_posix(), 'coverage_sha256': digest(ledger_path)}


def verify_archive(path, expected):
    checksum = digest(path)
    if checksum != expected:
        raise ValueError(f'Author release archive changed: {path.name}')
    return checksum


def prepare_reactzyme(baselines):
    import torch

    folder = ARCHIVES / 'ReactZyme'
    reference = folder / 'rhea_molecules.tsv'
    pinned = json.loads((folder / 'zenodo-13635807.json').read_bytes())
    expected, = [row for row in pinned['files'] if row['key'] == reference.name]
    if digest(reference, 'md5') != expected['checksum'].removeprefix('md5:'):
        raise ValueError('ReactZyme participant table failed publisher MD5')
    lookup = defaultdict(lambda: defaultdict(set))
    with reference.open(encoding='utf-8-sig', newline='') as handle:
        for row in csv.DictReader(handle, delimiter='\t'):
            left, right = side(row['substrate']), side(row['product'])
            if left and right:
                reaction = source_reaction(row['substrate'] + '>>' + row['product'])
                lookup[tuple(sorted(left + right))][reaction].add(row['Rhea ID'])
    results = []
    for split in REACTZYME_SPLITS:
        path = folder / split
        baseline = baselines['splits'][split]
        sha = verify_archive(path, baseline['archive_sha256'])
        with ZipFile(path) as archive:
            member, = [key for key in archive.namelist() if Path(key).name.startswith('positive_test_') and key.endswith('.pt')]
            pairs = torch.load(BytesIO(archive.read(member)), weights_only=True, map_location='cpu')
        counts = Counter(row[0] for row in pairs.values())
        if counts.total() != baseline['positive_test_rows']:
            raise ValueError('ReactZyme release test counts differ from the pinned evaluation split')
        rows = {bag: {'molecular_bag': bag, 'rows': count} for bag, count in counts.items()}
        results.append({**prepare('D01', path.stem, rows, lambda record: reactzyme_source(record, lookup)),
                        'archive_sha256': sha, 'source_member': member})
    return {'source': 'publisher Rhea participant table matched to molecular bags; no protein identity used in the lookup',
            'participant_table_sha256': digest(reference), 'splits': results}


def prepare_cage(baseline):
    path = ARCHIVES / 'D02-D03_EnzymeCAGE_dataset.zip'
    sha = verify_archive(path, baseline['archive_sha256'])
    totals = {'D02': 335, 'D03': 15921}
    results = {}
    with ZipFile(path) as archive:
        for dataset, member in CAGE_FILES.items():
            groups = defaultdict(lambda: {'rows': 0, 'representations': set(), 'identifiers': set()})
            with archive.open(member) as source, TextIOWrapper(source, encoding='utf-8-sig', newline='') as handle:
                for row in csv.DictReader(handle):
                    group = groups[row['CANO_RXN_SMILES']]
                    group['rows'] += 1
                    group['representations'].add(row['SMILES'])
                    group['identifiers'].add(row['RHEA_ID'])
            if sum(group['rows'] for group in groups.values()) != totals[dataset]:
                raise ValueError(f'Unexpected EnzymeCAGE official test size: {dataset}')
            split = Path(member).stem
            results[dataset] = {'source': 'directed original SMILES column; consistent author query groups only',
                                'splits': [{**prepare(dataset, split, groups, cage_source),
                                            'archive_sha256': sha, 'source_member': member}]}
    return results


def main():
    baselines = ROOT / 'results/p0_public_benchmarks'
    with rdBase.BlockLogs():
        d01 = prepare_reactzyme(json.loads((baselines / 'reactzyme_baseline.json').read_bytes()))
        cage = prepare_cage(json.loads((baselines / 'cage_baseline.json').read_bytes()))
    records = {'D01': d01, **cage}
    receipt = {'datasets': records, 'rdkit_version': rdBase.rdkitVersion,
               'protein_ids_and_labels_used_to_choose_query_structures': False,
               'novel_co_reactants_or_products_added': False, 'predictions_executed': False}
    write_json(OUTPUT / 'public_benchmark_query_preparation.json', receipt)
    print(json.dumps({key: [(row['strict_native_input_queries'], row['official_query_groups'])
                           for row in item['splits']] for key, item in records.items()}))


if __name__ == '__main__':
    main()
