"""Verify CATNIP source splits, evaluation scope and the published CPU ranker."""

from collections import Counter
from hashlib import file_digest, sha1, sha256
from io import BytesIO
import json
from pathlib import Path
import platform
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
ASSAYS = ROOT / 'output/\u6d4b\u8bd5\u96c6.zip'


def digest(path, algorithm='sha256'):
    with path.open('rb') as handle:
        return file_digest(handle, algorithm).hexdigest()


def verified_sources(output):
    checks = output / 'source_checks'
    receipt = json.loads((checks / 'A12_pinned_split_receipt.json').read_bytes())
    inputs = {}
    with ZipFile(ASSAYS) as archive:
        for record in receipt['records']:
            source = archive.read(record['archive_member'])
            blob_hash = sha1(f'blob {len(source)}\0'.encode('ascii') + source).hexdigest()
            if (blob_hash != record['author_git_blob'] or sha256(source).hexdigest() != record['sha256']
                    or len(source) != record['bytes']):
                raise ValueError(f'Source split hash differs: {record["file"]}')
            if record['local_path'] and (ROOT / record['local_path']).read_bytes() != source:
                raise ValueError(f'Downloaded split differs: {record["file"]}')
            inputs[record['file']] = source
    release, = json.loads((checks / 'A12_catnip_zenodo.json').read_bytes())['files']
    path = checks / release['key']
    if path.stat().st_size != release['size'] or digest(path, 'md5') != release['checksum'].removeprefix('md5:'):
        raise ValueError('CATNIP author ZIP checksum differs')
    with ZipFile(path) as archive:
        for name in ('data/features.csv', 'data/reaction_table.csv', 'research_code/utils.py',
                     'research_code/evaluate.py'):
            inputs[Path(name).name] = archive.read('catnip-main/' + name)
    return inputs, receipt


def split_audit(inputs):
    import numpy as np
    import pandas as pd
    from sklearn.decomposition import PCA
    from sklearn.model_selection import train_test_split
    from sklearn.preprocessing import StandardScaler

    sub_id, smiles = 'Substrate ID', 'SMILES'
    saved_train, saved_test = (pd.read_csv(BytesIO(inputs[f'0219_{fold}.csv'])) for fold in ('train', 'test'))
    features = pd.read_csv(BytesIO(inputs['features.csv']))
    usable = features[features['sasa_area'].notna()]
    script_train, script_test = train_test_split(usable, test_size=0.5, random_state=42)
    train_ids, test_ids = (set(part[sub_id]) for part in (saved_train, saved_test))
    if train_ids & test_ids or train_ids | test_ids != set(usable[sub_id]):
        raise ValueError('Saved CATNIP partitions do not cover exactly the eligible feature rows')
    formulas = inputs['utils.py'].decode('utf-8')
    evaluator = inputs['evaluate.py'].decode('utf-8')
    expected = ('test, interactions, as_table, pca', '../data/reaction_table.csv',
                'get_k_neighbors(substrate_features, pca_features, SUBSTRATE_NEIGHBORS, 1)',
                "enzymes_found = interactions[interactions['Substrate = 119'] == neighbor_substrate_id]")
    if expected[0] not in evaluator or any(clause not in formulas for clause in expected[1:]):
        raise ValueError('CATNIP research evaluation depends on a different source implementation')

    # The source code restricts query and neighbor features to the same test subset.
    # Count exposure to labeled test neighbors before any protein ranking.
    interactions = pd.read_csv(BytesIO(inputs['reaction_table.csv']))
    labeled = set(interactions['Substrate = 119'])
    test_queries = script_test[script_test[sub_id].isin(labeled)]
    cols = features.columns.difference([sub_id, smiles], sort=False)
    scaler = StandardScaler().fit(script_train[cols])
    pca = PCA(n_components=5, random_state=42).fit(scaler.transform(script_train[cols]))
    test_vectors = pca.transform(scaler.transform(test_queries[cols]))
    neighbors = []
    for point in test_vectors:
        distances = np.linalg.norm(test_vectors - point, axis=1)
        neighbors.append(np.argsort(distances)[1:11])
    return {
        'feature_rows': len(features),
        'eligible_feature_rows': len(usable),
        'saved_train_rows': len(saved_train),
        'saved_test_rows': len(saved_test),
        'saved_exact_smiles_overlap': len(set(saved_train[smiles]) & set(saved_test[smiles])),
        'saved_substrate_id_overlap': len(train_ids & test_ids),
        'script_train_matches_saved_id_set': set(script_train[sub_id]) == train_ids,
        'script_test_matches_saved_id_set': set(script_test[sub_id]) == test_ids,
        'script_test_train_id_overlap': len(set(script_test[sub_id]) & train_ids),
        'author_interaction_table_rows': len(interactions),
        'script_test_queries_with_global_interaction_records': len(test_queries),
        'script_test_queries_using_labeled_test_neighbors': sum(bool(len(idx)) for idx in neighbors),
        'script_neighbor_slots': sum(len(idx) for idx in neighbors),
        'script_other_test_substrate_neighbor_slots': sum(int((idx != row).sum()) for row, idx in enumerate(neighbors)),
        'released_experimental_flags': {
            column: dict(Counter(interactions[column].fillna('').map(lambda value: 'marked' if value else 'blank')))
            for column in ('CS_Training', 'CS_Test', 'Model_Training', 'Model_Test', 'Observed', 'Proposed?')
        },
        'uses_global_interactions_for_neighbor_candidate_construction': True,
        'thresholds_or_labels_changed': False,
    }


def verify_ranker(output):
    from catboost import CatBoostRanker
    import numpy as np

    hub = json.loads((output / 'source_checks/A12_catnip_hub_receipt.json').read_bytes())
    item, = [row for row in hub['records'] if row['resource'] == 'scoring_formula_50_2.cb']
    model = ROOT / item['local_path']
    if model.stat().st_size != item['bytes'] or digest(model) != item['sha256']:
        raise ValueError('Native CATNIP ranker differs from the pinned publisher asset')
    ranker = CatBoostRanker().load_model(str(model))
    features = ranker.feature_names_
    probes = np.vstack((np.zeros(len(features)), np.ones(len(features)), np.full(len(features), 2.0)))
    scores = ranker.predict(probes, thread_count=1)
    if len(scores) != len(probes) or not np.isfinite(scores).all():
        raise ValueError('CATNIP numerical smoke test returned invalid scores')
    return {'source_sha256': digest(model), 'device': 'CPU', 'trees': ranker.tree_count_,
            'feature_names': features, 'synthetic_probe_vectors': len(probes),
            'synthetic_outputs_finite': True, 'synthetic_score_sha256': sha256(scores.astype('<f8').tobytes()).hexdigest(),
            'enzyme_substrate_predictions_executed': False, 'publisher_pickle_loaded': False}


def main():
    from importlib.metadata import version

    output = ROOT / 'results/final_data_completion'
    inputs, split_receipt = verified_sources(output)
    audit = {'sources_sha256': {name: sha256(raw).hexdigest() for name, raw in inputs.items()},
             'official_split_api_downloads_verified': sum(bool(row['official_git_blob_download_verified'])
                                                         for row in split_receipt['records']),
             'versions': {**{package: version(package) for package in ('catboost', 'numpy', 'pandas', 'scikit-learn')},
                          'python': platform.python_version()},
             'split': split_audit(inputs), 'native_ranker': verify_ranker(output),
             'formal_holdout_evaluation_executed': False}
    (output / 'catnip_author_runtime_audit.json').write_bytes((json.dumps(audit, indent=2) + '\n').encode('utf-8'))
    print(json.dumps(audit))


if __name__ == '__main__':
    main()
