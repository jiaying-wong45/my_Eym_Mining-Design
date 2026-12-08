"""Verify the published HaloS assay scope, file roles and archived training overlap."""

from collections import Counter, defaultdict
import json
import re
from zipfile import ZipFile

from pypdf import PdfReader
from rdkit import Chem, rdBase

from tools.benchmark_data_completion import ASSAYS, AUDIT, ROOT, archive_table, digest, relative, write_csv, write_json
from tools.phase3_assay_labels import sequence_record


OUTPUT = ROOT / 'results/final_data_completion'
CHECKS = OUTPUT / 'source_checks'
RECEIPT = OUTPUT / 'halos_experiment_scope_receipt.json'
PAIRS = OUTPUT / 'halos_experiment_pair_crosswalk.csv'
OVERLAP = OUTPUT / 'halos_experiment_archived_overlap.csv'
EXPERIMENT = 'A11_HaloS/experiment'
ARCHIVED = 'enzyme_specificity_public/data/small_family/halogenase'
PUBLISHED = 'D04_springer_MOESM1.pdf'
ARTICLE_RECEIPT = CHECKS / 'A11_D04_primary_paper/verified_receipt.json'
ID_PATTERN = re.compile(r'\bSub[12][A-Z][1-9]\b')


def published_panel():
    supplements = json.loads((CHECKS / 'D04_publisher_supplements.json').read_bytes())
    edition, = [entry for entry in supplements if entry['file'] == PUBLISHED]
    pdf = ROOT / edition['local_path']
    if digest(pdf) != edition['sha256']:
        raise ValueError('HaloS Supplementary Table S9 PDF differs from the verified publisher file')
    reader = PdfReader(pdf, strict=True)
    names = {}
    for index in (69, 70):
        name = None
        for line in reader.pages[index].extract_text(extraction_mode='layout').splitlines():
            if match := ID_PATTERN.search(line):
                name = match[0]
                fields = re.split(r' {2,}', line[match.end():].strip())
                if name in names or len(fields) != 3:
                    raise ValueError(f'Unexpected or duplicate Table S9 line for {name}')
                names[name] = {'page': index + 1, 'smiles': fields[2]}
            elif name and not line[50:118].strip() and line[118:].strip():
                # The compound name and SMILES can wrap on the same continuation line.
                names[name]['smiles'] += ''.join(line[118:].split())
    if len(names) != 78 or 'List of experimental substrates' not in reader.pages[69].extract_text():
        raise ValueError('Publisher substrate catalogue has an unexpected scope or page layout')
    return edition, names


def structure_key(text):
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text)
    if mol is None:
        raise ValueError('Unable to parse a substrate in the verified HaloS catalogues')
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def sequence_hash(sequence):
    _, key = sequence_record(sequence)
    if not key:
        raise ValueError('Unable to hash a sequence in the verified HaloS catalogues')
    return key


def experiment_tables(published):
    with ZipFile(ASSAYS) as archive:
        tables = {name: archive_table(archive, f'{EXPERIMENT}/{name}.csv')
                  for name in ('experiment_label', 'data', 'detailed_datas', 'id', 'enzymes', 'reactions', 'substrates')}
    labels = {}
    for index, row in enumerate(tables['experiment_label'], 2):
        pair = row['substrate'], row['enzyme']
        if pair in labels or row['label'] not in {'0', '1'}:
            raise ValueError(f'Invalid or duplicate HaloS experimental label at row {index}')
        labels[pair] = (index, row['label'])

    details = {int(row['index']): row for row in tables['detailed_datas']}
    if len(details) != len(tables['detailed_datas']):
        raise ValueError('HaloS detailed input repeats structure indices')
    reactions = [structure_key(row['substrates']) for row in tables['substrates']]
    enzymes = [sequence_hash(row['sequences']) for row in tables['enzymes']]
    if [row['substrates'] for row in tables['reactions']] != [row['substrates'] for row in tables['substrates']]:
        raise ValueError('HaloS reaction catalogue does not preserve substrate index order')
    pairs = {}
    substrate_indices = {}
    for named, indexed in zip(tables['id'], tables['data'], strict=True):
        pair = named['reaction'], named['enzyme']
        si, ei = int(indexed['reaction']), int(indexed['enzyme'])
        detail = details[int(indexed['structure_index'])]
        if (pair in pairs or pair != (detail['reaction'], detail['enzyme']) or indexed['label'] != detail['label']
                or indexed['label'] != '0' or not (0 <= si < len(reactions) and 0 <= ei < len(enzymes))
                or named['enzyme'] != tables['enzymes'][ei]['uniprots'] or substrate_indices.setdefault(pair[0], si) != si):
            raise ValueError(f'HaloS numbered prediction input does not align with named pair {pair}')
        pairs[pair] = (si, ei, int(indexed['structure_index']))
    if not labels.keys() <= pairs.keys() or not published.keys() <= substrate_indices.keys():
        raise ValueError('The published or experimental label roster does not map to the available input tables')
    if any(structure_key(entry['smiles']) != reactions[substrate_indices[name]] for name, entry in published.items()):
        raise ValueError('A Table S9 short name disagrees with the experiment substrate catalogue structure')
    return labels, details, pairs, substrate_indices, reactions, enzymes


def archived_sets():
    release_dir = CHECKS / 'esibank_zenodo_17129896'
    archive_path = release_dir / 'enzyme_specificity_public.zip'
    status = json.loads((release_dir / 'status.json').read_bytes())
    if digest(archive_path) != status['sha256']:
        raise ValueError('Original HaloS archive differs from the verified release')
    fold_stats = []
    with ZipFile(archive_path) as archive:
        substrates = [structure_key(row['substrates']) for row in archive_table(archive, f'{ARCHIVED}/substrates.csv')]
        enzymes = [sequence_hash(row['sequences']) for row in archive_table(archive, f'{ARCHIVED}/enzymes.csv')]
        for fold in range(4):
            part = f'{ARCHIVED}/random_split/training_datas_{fold}.csv'
            evidence = defaultdict(set)
            for row in archive_table(archive, part):
                evidence[enzymes[int(row['enzyme'])], substrates[int(row['reaction'])]].add(row['label'])
            fold_stats.append((fold, part, evidence))
    return archive_path, status['sha256'], fold_stats


def reconcile():
    edition, published = published_panel()
    labels, details, pairs, indices, structures, enzymes = experiment_tables(published)
    archive, archive_hash, training = archived_sets()
    obs_file = AUDIT / 'observations.jsonl'
    with obs_file.open(encoding='utf-8') as stream:
        frozen = {int(row['source_record']): row for line in stream if (row := json.loads(line))['dataset_id'] == 'A11'}
    if set(frozen) != {i for i, _ in labels.values()}:
        raise ValueError('HaloS label CSV and frozen records cover different source coordinates')

    rows = []
    for (substrate, enzyme), (row_number, label) in labels.items():
        si, ei, structure_index = pairs[substrate, enzyme]
        row = frozen[row_number]
        if ((substrate, enzyme, label) != (row['substrate_id'], row['enzyme_id'], str(row['raw_label']))
                or row['sequence_sha256'] != enzymes[ei]):
            raise ValueError(f'HaloS frozen label row {row_number} no longer matches the source pair')
        key = enzymes[ei], structures[si]
        record = {'experiment_id': row['experiment_id'], 'label_csv_row': row_number, 'substrate_short_name': substrate,
                  'paper_table_s9_page': published.get(substrate, {}).get('page', ''), 'panel_enzyme_id': enzyme,
                  'substrate_index': si, 'structure_index': structure_index, 'frozen_measured_label': label}
        for fold, _, train in training:
            values = train.get(key, set())
            record[f'exact_archive_training_match_fold_{fold}'] = bool(values)
            record[f'archive_training_labels_fold_{fold}'] = '|'.join(sorted(values))
        rows.append(record)
    write_csv(PAIRS, rows)
    core = [row for row in rows if row['paper_table_s9_page']]
    nonpaper = [row for row in rows if not row['paper_table_s9_page']]
    responsive = {row['substrate_short_name'] for row in core if row['frozen_measured_label'] == '1'}
    with_no_positive_label = published.keys() - responsive
    article = None
    if ARTICLE_RECEIPT.is_file():
        source = json.loads(ARTICLE_RECEIPT.read_bytes())
        if digest(ROOT / source['path']) != source['sha256']:
            raise ValueError('Primary article differs from the independently verified PDF')
        claim = source['figure_5e_source_scope']
        if (len(published), len(with_no_positive_label)) != (claim['published_substrates'], claim['substrates_without_observed_activity']):
            raise ValueError('Experimental label scope differs from the article counts')
        article = {'article_receipt': relative(ARTICLE_RECEIPT), 'article_url': source['official_link'],
                   'article_scope_summary': claim}
    fold_rows = []
    for fold, member, _ in training:
        for scope, panel in (('publisher_table_s9', core), ('all_frozen_labels', rows)):
            seen = [row for row in panel if row[f'exact_archive_training_match_fold_{fold}']]
            matching = sum(row['frozen_measured_label'] in row[f'archive_training_labels_fold_{fold}'].split('|') for row in seen)
            fold_rows.append({'scope': scope, 'fold': fold, 'archived_training_member': member, 'experimental_rows': len(panel),
                              'exact_training_overlap': len(seen), 'overlap_experimental_positives': sum(row['frozen_measured_label'] == '1' for row in seen),
                              'overlap_contains_same_label': matching, 'overlap_only_different_label': len(seen) - matching})
    write_csv(OVERLAP, fold_rows)

    by_catalogue = defaultdict(list)
    for name in sorted({substrate for substrate, _ in labels}):
        by_catalogue[indices[name]].append(name)
    aliases = []
    for index, names in sorted(by_catalogue.items()):
        if len(names) < 2:
            continue
        disagreement = sum(len({labels[name, enz][1] for name in names}) > 1 for enz in {e for _, e in labels})
        aliases.append({'substrate_index': index, 'short_names': names, 'enzyme_rows_with_label_disagreement': disagreement})
    return {'dataset_id': 'A11', 'publisher_supplement': edition['official_link'], 'supplement_sha256': edition['sha256'],
            'publisher_table_s9_verified_structures': len(published), 'frozen_rows': len(rows),
            'published_substrates_with_positive_labels': len(responsive),
            'published_substrates_without_positive_labels': len(with_no_positive_label),
            'main_article_count_crosscheck': article,
            'published_scope_labels': dict(Counter(row['frozen_measured_label'] for row in core)),
            'outside_published_scope_labels': dict(Counter(row['frozen_measured_label'] for row in nonpaper)),
            'outside_published_scope_short_names': sorted({row['substrate_short_name'] for row in nonpaper}),
            'catalogue_alias_groups': aliases, 'all_indexed_prediction_rows': len(pairs),
            'indexed_rows_without_experimental_label': len(pairs.keys() - labels.keys()),
            'detailed_input_rows': len(details), 'detailed_rows_without_numbered_input': len(details) - len(pairs),
            'label_column_note': 'The numbered model-input table contains only zeros, including rows with a positive experimental label. '
                                 'Experimental states are taken from experiment_label.csv.',
            'training_overlap_definition': 'Exact match of the sequence SHA-256 and isomeric RDKit structure. '
                     'Overlap is with the archived training tables; different assay or curation labels remain separate.',
            'archived_training_release': 'https://zenodo.org/records/17129896', 'archived_training_archive': relative(archive),
            'archived_training_archive_sha256': archive_hash, 'training_overlap_rows': fold_rows,
            'frozen_observations': relative(obs_file), 'frozen_observations_sha256': digest(obs_file),
            'frozen_archive_sha256': digest(ASSAYS), 'frozen_observations_modified': False,
            'pair_crosswalk': relative(PAIRS), 'pair_crosswalk_sha256': digest(PAIRS),
            'overlap_table': relative(OVERLAP), 'overlap_table_sha256': digest(OVERLAP)}


if __name__ == '__main__':
    receipt = reconcile()
    write_json(RECEIPT, receipt)
    print(json.dumps({k: receipt[k] for k in ('publisher_table_s9_verified_structures', 'frozen_rows', 'published_scope_labels',
          'outside_published_scope_labels', 'catalogue_alias_groups', 'indexed_rows_without_experimental_label',
          'training_overlap_rows')}, indent=2))
