"""Verify the deposited HaloS review files and reconcile their labels to the original assay."""

from collections import Counter, defaultdict
from csv import DictReader
from hashlib import md5, sha1
import json

from tools.benchmark_data_completion import digest, relative, write_csv, write_json
from tools.final_resource_halos_experiment_audit import (
    ASSAYS, CHECKS, OUTPUT, experiment_tables, published_panel, sequence_hash, structure_key,
)


RECORD = 'https://zenodo.org/records/22008070'
DOWNLOADS = CHECKS / 'A11_review_zenodo_22008070'
RECEIPT = OUTPUT / 'halos_review_data_receipt.json'
CROSSWALK = OUTPUT / 'halos_review_label_crosswalk.csv'
POSITIVE_CROSSWALK = OUTPUT / 'halos_review_positive_crosswalk.csv'
HUB_REPOSITORY = 'https://huggingface.co/datasets/ryan-aiforge/enzyme-kinetics-feasibility-analysis'
HUB_COMMIT = 'b9f4e6fc0fcc32a16d7ad31a83cfd7b71dd2b01a'
HUB_POSITIVE_FILE = 'halogenase_experiment_yes_pairs.csv'
HUB_POSITIVE_BLOB = '437bb8360b9f837b80aef4a1d36882fadc31a1e9'
FILES = {
    'README.md': (4498, '424c512b4aad68c93e5879e1bb5e39e4'),
    'all_model_result.csv': (484619, '165a8571bdf67c75ce914025e5dbe946'),
    'fig3_all_model.ipynb': (274706, 'f70cb366f9d3db73882eb1db9c6adc7b'),
}


def verify_downloads():
    files = []
    for name, (size, checksum) in FILES.items():
        path = DOWNLOADS / name
        candidate = path if path.exists() else DOWNLOADS / (name + '.part')
        if candidate.stat().st_size != size or md5(candidate.read_bytes(), usedforsecurity=False).hexdigest() != checksum:
            raise ValueError(f'Deposited file differs from the Zenodo size or MD5: {name}')
        if candidate != path:
            candidate.rename(path)
        files.append({'resource': name, 'local_path': relative(path), 'bytes': size, 'publisher_md5': checksum,
                      'sha256': digest(path), 'official_link': f'{RECORD}/files/{name}?download=1'})
    return files


def reconcile_positive_file(labels, pairs, structures, enzymes, published):
    path = DOWNLOADS / HUB_POSITIVE_FILE
    candidate = path if path.exists() else DOWNLOADS / (HUB_POSITIVE_FILE + '.part')
    data = candidate.read_bytes()
    git_blob = sha1(f'blob {len(data)}\0'.encode() + data, usedforsecurity=False).hexdigest()
    if len(data) != 104138 or git_blob != HUB_POSITIVE_BLOB:
        raise ValueError('The Hub positive subset differs from the pinned Git object')
    if candidate != path:
        candidate.rename(path)

    crosswalk = []
    seen = set()
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for review_row, row in enumerate(DictReader(stream), 2):
            key = row['official_substrate_id'], row['official_enzyme_id']
            if key in seen:
                raise ValueError(f'Duplicate original assay identifiers on Hub row {review_row}')
            seen.add(key)
            label_row, label = labels[key]
            si, ei, _ = pairs[key]
            if (row['official_label'] != '1' or label != '1' or row['feasibility_label'] != 'feasible'
                    or sequence_hash(row['sequence']) != enzymes[ei]
                    or structure_key(row['smiles']) != structures[si]
                    or int(row['official_reaction_index']) != si):
                raise ValueError(f'Hub row {review_row} differs from its original assay identity or label')
            crosswalk.append({'hub_csv_row': review_row, 'original_label_csv_row': label_row,
                              'original_table_s9': key[0] in published})
    write_csv(POSITIVE_CROSSWALK, crosswalk)
    return {
        'resource': HUB_POSITIVE_FILE, 'local_path': relative(path), 'bytes': len(data), 'git_blob_sha1': git_blob,
        'sha256': digest(path), 'official_link': f'{HUB_REPOSITORY}/resolve/{HUB_COMMIT}/{HUB_POSITIVE_FILE}',
        'original_positive_rows': sum(label == '1' for _, label in labels.values()),
        'exact_original_id_sequence_structure_label_matches': len(crosswalk),
        'matching_table_s9_rows': sum(row['original_table_s9'] for row in crosswalk),
        'crosswalk': relative(POSITIVE_CROSSWALK), 'crosswalk_sha256': digest(POSITIVE_CROSSWALK),
    }


def reconcile():
    files = verify_downloads()
    notebook = json.loads((DOWNLOADS / 'fig3_all_model.ipynb').read_text(encoding='utf-8'))
    if notebook['nbformat'] != 4 or not any(cell['cell_type'] == 'code' for cell in notebook['cells']):
        raise ValueError('The deposited notebook lacks the expected analysis source')

    _, published = published_panel()
    labels, _, pairs, _, structures, enzymes = experiment_tables(published)
    source_index = defaultdict(list)
    for named_pair, (row, label) in labels.items():
        si, ei, _ = pairs[named_pair]
        source_index[enzymes[ei], structures[si]].append((row, label, named_pair[0] in published))

    with (DOWNLOADS / 'all_model_result.csv').open(encoding='utf-8-sig', newline='') as stream:
        predictions = list(DictReader(stream))
    raw_keys = {(row['sequence'], row['smiles']) for row in predictions}
    labels_seen = Counter(row['label'] for row in predictions)
    if len(predictions) != 626 or len(raw_keys) != 626 or labels_seen != {'yes': 101, 'no': 525}:
        raise ValueError('The deposited row count or labels differ from the depositor README')

    crosswalk = []
    review_keys = set()
    for row_number, row in enumerate(predictions, 2):
        label = '1' if row['label'] == 'yes' else '0'
        key = sequence_hash(row['sequence']), structure_key(row['smiles'])
        review_keys.add(key)
        evidence = source_index.get(key, [])
        supported_labels = {entry[1] for entry in evidence}
        if not evidence:
            status = 'no_original_pair'
        elif len(supported_labels) > 1:
            status = 'conflicting_original_aliases'
        else:
            status = 'agrees' if label in supported_labels else 'disagrees'
        crosswalk.append({'review_csv_row': row_number, 'review_label': row['label'],
                          'original_label_csv_rows': '|'.join(str(item[0]) for item in evidence),
                          'original_labels': '|'.join(sorted(supported_labels)),
                          'original_table_s9_csv_rows': '|'.join(str(num) for num, _, in_s9 in evidence if in_s9),
                          'status': status})

    write_csv(CROSSWALK, crosswalk)
    receipt = {
        'dataset_id': 'A11', 'deposition_url': RECORD, 'verified_downloads': files,
        'relationship': 'Independent review derived from the original HaloS experiments. Predicted values are not measurements.',
        'original_assay_archive': relative(ASSAYS), 'original_assay_archive_sha256': digest(ASSAYS),
        'deposited_rows': len(predictions), 'deposited_labels': dict(labels_seen),
        'unique_sequence_structure_pairs': len(review_keys),
        'original_label_csv_rows': len(labels), 'review_rows_by_status': dict(Counter(row['status'] for row in crosswalk)),
        'original_rows_with_review_pair': sum(len(entries) for key, entries in source_index.items() if key in review_keys),
        'original_table_s9_rows_with_review_pair': sum(entry[2] for key, entries in source_index.items()
                                                      if key in review_keys for entry in entries),
        'review_rows_with_original_table_s9_pair': sum(bool(row['original_table_s9_csv_rows']) for row in crosswalk),
        'crosswalk': relative(CROSSWALK), 'crosswalk_sha256': digest(CROSSWALK),
        'hub_positive_subset': reconcile_positive_file(labels, pairs, structures, enzymes, published),
        'replaces_original_archive': False, 'predictions_run': False, 'original_labels_modified': False,
    }
    write_json(RECEIPT, receipt)
    print(json.dumps(receipt, indent=2))


if __name__ == '__main__':
    reconcile()
