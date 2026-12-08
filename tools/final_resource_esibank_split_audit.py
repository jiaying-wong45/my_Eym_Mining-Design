"""Compare official ESIBank splits by source row and normalized experimental identity."""

from collections import Counter
from csv import DictWriter
from dataclasses import dataclass
from gzip import GzipFile
from io import TextIOWrapper
from itertools import combinations, product
import json
from sys import intern
from zipfile import ZipFile

from rdkit import Chem, rdBase

from tools.benchmark_data_completion import digest, relative, write_csv, write_json
from tools.final_resource_esibank import OUTPUT, TABLES, rows
from tools.phase3_assay_labels import sequence_record


PARTITIONS = ('training', 'val', 'testing')
SCENARIOS = ('all', 'enzyme', 'reaction', 'random')
HOLDOUT_SCENARIOS = ('all', 'enzyme', 'reaction')
RECEIPT = OUTPUT / 'esibank_split_integrity_receipt.json'
SPLITS = OUTPUT / 'esibank_split_integrity.csv'
OVERLAP = OUTPUT / 'esibank_canonical_partition_overlap.csv'
EXCLUSIONS = OUTPUT / 'esibank_strict_holdout_diagnostic_exclusions.csv.gz'
FLAG_FIELDS = ('scenario', 'fold', 'test_source_table', 'author_enzyme_index', 'author_substrate_index', 'author_label',
               'author_structure_index', 'diagnostic_reason')


def indexed(values):
    dictionary = {key: i for i, key in enumerate(dict.fromkeys(values))}
    return [dictionary[key] for key in values], len(dictionary)


def catalogues(bundle):
    sequence_hashes = [sequence_record(row['sequences'])[1] for row in rows(bundle, 'esi_brenda_enzymes.csv')]
    if any(key is None for key in sequence_hashes):
        raise ValueError('An official ESIBank enzyme catalogue entry lacks a valid protein sequence')
    molecules = [row['substrates'] for row in rows(bundle, 'esi_brenda_reaction_smiles.csv')]
    if molecules != [row['substrates'] for row in rows(bundle, 'esi_brenda_reaction.csv')]:
        raise ValueError('Official substrate and reaction catalogues use different substrate index ordering')
    normalized = []
    with rdBase.BlockLogs():
        for i, value in enumerate(molecules):
            mol = Chem.MolFromSmiles(value)
            if mol is None:
                raise ValueError(f'Cannot parse the published substrate catalogue at index {i}')
            normalized.append(Chem.MolToSmiles(mol, isomericSmiles=True))
    enzyme_key, actual_enzymes = indexed(sequence_hashes)
    substrate_key, actual_substrates = indexed(normalized)
    return enzyme_key, substrate_key, {'enzyme_index_count': len(sequence_hashes),
            'distinct_sequences': actual_enzymes, 'substrate_index_count': len(normalized),
            'distinct_isomeric_structures': actual_substrates, 'substrate_catalogue_order_verified': True}


def signature(row):
    return (int(row['label']), int(row['structure_index']), intern(row['ecnumber']),
            intern(row['difficulty']), intern(row['fake_ecnumber']))


def source_rows(bundle, nenzymes, nsubstrates):
    source, structure_keys = {}, set()
    for row in rows(bundle, 'esi_brenda_main.csv'):
        e, s = int(row['enzyme']), int(row['reaction'])
        key = e*nsubstrates + s
        info = signature(row)
        label, structure = info[:2]
        if (key in source or not (0 <= e < nenzymes and 0 <= s < nsubstrates) or label not in {0, 1}
                or structure < -1 or structure in structure_keys):
            raise ValueError(f'Duplicate or invalid official ESIBank main-table record for catalog indices {e}, {s}')
        if structure >= 0:
            structure_keys.add(structure)
        source[key] = info
    return source


@dataclass
class Partition:
    raw_pairs: set
    raw_enzymes: set
    raw_substrates: set
    enzymes: set
    substrates: set
    canonical_labels: dict
    summary: dict


def verify_partition(bundle, member, source, enzyme_key, substrate_key, canonical_stride):
    stride = len(substrate_key)
    raw_pairs, raw_enzymes, raw_substrates = set(), set(), set()
    enzymes, substrates = set(), set()
    canonical_labels = {}
    counts = Counter()
    for row in rows(bundle, member):
        e, s = int(row['enzyme']), int(row['reaction'])
        raw_pair = e*stride + s
        if (not (0 <= e < len(enzyme_key) and 0 <= s < stride)
                or raw_pair in raw_pairs or source.get(raw_pair) != signature(row)):
            raise ValueError(f'Official split record differs from the main table or duplicates a pair in {member}: {e}, {s}')
        label, structure = source[raw_pair][:2]
        e_key, s_key = enzyme_key[e], substrate_key[s]
        pair = e_key*canonical_stride + s_key
        canonical_labels[pair] = canonical_labels.get(pair, 0) | (1 << label)
        raw_pairs.add(raw_pair)
        raw_enzymes.add(e)
        raw_substrates.add(s)
        enzymes.add(e_key)
        substrates.add(s_key)
        counts['positive_benchmark_labels'] += label
        counts['rows_with_structure_index'] += int(structure >= 0)
    summary = {'source_table': member, 'rows': len(raw_pairs), **counts,
               'rows_without_structure_index': len(raw_pairs) - counts['rows_with_structure_index'],
               'raw_enzyme_indices': len(raw_enzymes), 'raw_substrate_indices': len(raw_substrates),
               'unique_sequence_hashes': len(enzymes), 'unique_isomeric_structures': len(substrates),
               'normalized_pairs': len(canonical_labels),
               'normalized_pairs_with_conflicting_labels': sum(labels == 3 for labels in canonical_labels.values())}
    return Partition(raw_pairs, raw_enzymes, raw_substrates, enzymes, substrates, canonical_labels, summary)


def strict_exclusions(mode, fold, partitions, source, enzyme_key, substrate_key, canonical_stride):
    if mode == 'random':
        return []
    train, val, test = (partitions[name] for name in PARTITIONS)
    prior_sequences = train.enzymes | val.enzymes
    prior_structures = train.substrates | val.substrates
    stride = len(substrate_key)
    flagged = []
    for raw_pair in sorted(test.raw_pairs):
        e, s = divmod(raw_pair, stride)
        sequence, structure = enzyme_key[e], substrate_key[s]
        canonical_pair = sequence*canonical_stride + structure
        reasons = []
        if mode in {'all', 'enzyme'} and sequence in prior_sequences:
            reasons.append('sequence_seen_in_train_or_validation')
        if mode in {'all', 'reaction'} and structure in prior_structures:
            reasons.append('structure_seen_in_train_or_validation')
        if canonical_pair in train.canonical_labels or canonical_pair in val.canonical_labels:
            reasons.append('pair_seen_in_train_or_validation')
        if reasons:
            label, pose_index = source[raw_pair][:2]
            flagged.append({'scenario': mode, 'fold': fold, 'test_source_table': test.summary['source_table'],
                'author_enzyme_index': e, 'author_substrate_index': s, 'author_label': label,
                'author_structure_index': pose_index, 'diagnostic_reason': '|'.join(reasons)})
    return flagged


def audit():
    prior = json.loads((OUTPUT / 'esibank_validation.json').read_bytes())
    sha = digest(TABLES)
    if sha != prior['original_tables']['sha256']:
        raise ValueError('ESIBank tables are not the verified official archive')
    summaries, overlaps, diagnostic_flags = [], [], []
    with ZipFile(TABLES) as bundle:
        enzyme_key, substrate_key, catalogue_summary = catalogues(bundle)
        stride = catalogue_summary['distinct_isomeric_structures']
        source = source_rows(bundle, len(enzyme_key), len(substrate_key))
        for mode, fold in product(SCENARIOS, range(4)):
            partitions = {}
            for name in PARTITIONS:
                member = f'esisplit_{mode}_{name}_datas_{fold}.csv'
                part = verify_partition(bundle, member, source, enzyme_key, substrate_key, stride)
                partitions[name] = part
                summaries.append({'scenario': mode, 'fold': fold, 'partition': name, **part.summary})
            for left, right in combinations(PARTITIONS, 2):
                a, b = partitions[left], partitions[right]
                canonical_common = a.canonical_labels.keys() & b.canonical_labels.keys()
                overlaps.append({'scenario': mode, 'fold': fold, 'partition_a': left, 'partition_b': right,
                    'shared_author_pairs': len(a.raw_pairs & b.raw_pairs),
                    'shared_author_enzyme_indices': len(a.raw_enzymes & b.raw_enzymes),
                    'shared_author_substrate_indices': len(a.raw_substrates & b.raw_substrates),
                    'shared_exact_sequences': len(a.enzymes & b.enzymes),
                    'shared_exact_isomeric_structures': len(a.substrates & b.substrates),
                    'shared_normalized_pairs': len(canonical_common),
                    'shared_pairs_with_only_different_labels': sum(not (a.canonical_labels[k] & b.canonical_labels[k]) for k in canonical_common)})
            diagnostic_flags.extend(strict_exclusions(mode, fold, partitions, source, enzyme_key, substrate_key, stride))
    write_csv(SPLITS, summaries)
    write_csv(OVERLAP, overlaps)
    with EXCLUSIONS.open('wb') as file, GzipFile(filename='', mode='wb', fileobj=file, mtime=0) as compressed:
        with TextIOWrapper(compressed, encoding='utf-8', newline='') as stream:
            writer = DictWriter(stream, FLAG_FIELDS, lineterminator='\n')
            writer.writeheader()
            writer.writerows(diagnostic_flags)
    return {'dataset_id': 'D04', 'official_paper': 'https://doi.org/10.1038/s41586-025-09697-2',
            'source_archive': relative(TABLES), 'source_archive_sha256': sha,
            'main_rows': len(source), 'datasets': catalogue_summary, 'official_partition_files_verified': len(summaries),
            'official_partition_rows_verified_counting_each_copy': sum(part['rows'] for part in summaries),
            'normalized_identity': {'enzyme': 'exact SHA-256 of the normalized amino acid sequence',
                'substrate': f'isomeric canonical SMILES, RDKit {rdBase.rdkitVersion}'},
            'diagnostic_exclusion_counts': {mode: sum(row['scenario'] == mode for row in diagnostic_flags) for mode in HOLDOUT_SCENARIOS},
            'figures': [row for row in overlaps if (row['partition_a'], row['partition_b']) == ('training', 'testing')],
            'split_summary': relative(SPLITS), 'split_summary_sha256': digest(SPLITS),
            'overlap_summary': relative(OVERLAP), 'overlap_summary_sha256': digest(OVERLAP),
            'strict_diagnostic_exclusions': relative(EXCLUSIONS), 'strict_diagnostic_exclusions_sha256': digest(EXCLUSIONS),
            'original_splits_modified': False, 'native_model_executed': False,
            'scope': 'Original row membership, exact normalized identities and diagnostic exclusion coordinates. '
                     'An assigned structure index does not establish feature-file availability; assay labels were never changed.'}


if __name__ == '__main__':
    result = audit()
    write_json(RECEIPT, result)
    print(json.dumps({key: result[key] for key in ('official_partition_files_verified', 'main_rows', 'datasets',
                     'figures', 'diagnostic_exclusion_counts')}, indent=2))
