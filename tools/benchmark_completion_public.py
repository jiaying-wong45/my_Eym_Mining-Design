"""Replay native DRFP similarity on vetted carbohydrate targets in the author splits."""

from collections import defaultdict
from functools import lru_cache
import io
import json
import time
from zipfile import ZipFile

from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue
from enzyme_miner.mining_similarity import normalized_reaction, similarity
from enzyme_miner.multichannel import AGENT_CONFIG
from tools.benchmark_data_completion import ARCHIVES, OUTPUT, ROOT, digest, relative, write_csv, write_json
from tools.benchmark_completion_retrieval import rank_hits
from tools.p0_public_benchmarks import table


# Sugar-processing reactions and the endogenous ribose phosphate assay. The
# chemistry list is fixed independently of positive labels and test rankings.
MASTERS = {30680, 19289, 29471, 80811, 68808, 78719, 29775, 69611}


@lru_cache(maxsize=4096)
def normalized(smiles):
    if not smiles or '*' in smiles:
        return None
    try:
        return normalized_reaction(smiles)
    except ValueError:
        return None


def score_queries(dataset, split, queries, registered, threshold, evidence_file):
    rows, evidence = [], []
    for name, target, pool, positives in queries:
        start = time.perf_counter()
        scores = {}
        sources = []
        for other_smiles, enzymes in registered.items():
            if other_smiles == target[0]:
                continue  # exact test chemistry cannot supply historical associations
            _, other = normalized(other_smiles)
            blocks = target[1]
            score = similarity(blocks['drfp'], other['drfp'])
            same = similarity(blocks['reactants'], other['reactants']) + similarity(blocks['products'], other['products'])
            reverse = similarity(blocks['reactants'], other['products']) + similarity(blocks['products'], other['reactants'])
            if score < threshold or same <= reverse:
                continue
            matched = pool & enzymes
            for enzyme in matched:
                scores[enzyme] = max(scores.get(enzyme, 0), score)
            if matched:
                sources.append({'reaction': other_smiles, 'tanimoto': score, 'pool_candidates': len(matched)})
        eligible = pool & positives
        elapsed = time.perf_counter() - start
        best = max((scores[enzyme] for enzyme in eligible if enzyme in scores), default=None)
        mrr = 1 / sum(value >= best for value in scores.values()) if best is not None else 0 if eligible else None
        evidence.append({'dataset_id': dataset, 'split': split, 'query_id': name, 'query_smiles': target[0],
                         'sources': sources, 'scores': {str(key): value for key, value in scores.items()}})
        for k in (10, 50, 100, 500):
            candidates = rank_hits(scores, pool, k)
            hits = len(eligible.intersection(candidates))
            rows.append({'dataset_id': dataset, 'assay_id': name, 'split': split, 'method': 'R1',
                'mode': 'open_author_historical_pool' if dataset == 'D02' else 'fixed_author_pool',
                'view': 'vetted_carbohydrate_subset', 'k': k, 'database_size': len(pool), 'candidates': len(candidates),
                'total_retrieved': len(scores), 'positive_hits': hits, 'positives_known': len(positives),
                'positives_in_scope': len(eligible), 'positives_outside_scope': len(positives - pool),
                'search_space_recall': hits / len(eligible) if eligible else None,
                'overall_recall': hits / len(positives) if eligible else None, 'mrr_conservative_ties': mrr,
                'execution_status': 'completed' if scores else 'completed_no_candidates',
                'evaluation_state': 'curated_benchmark_annotations; no experimental_negative_inference',
                'wall_seconds': elapsed, 'evidence': evidence_file})
    return rows, evidence


def cage(output, threshold, approved):
    archive = ARCHIVES / 'D02-D03_EnzymeCAGE_dataset.zip'
    known = json.loads((ROOT / 'results/p0_public_benchmarks/archive_verification.json').read_text(encoding='utf-8'))
    if digest(archive) != known['D02_D03']['sha256']:
        raise ValueError('EnzymeCAGE official archive differs from verified download')
    history, later_positives, pool = defaultdict(set), defaultdict(set), set()
    with ZipFile(archive) as stream:
        for entry in table(stream, 'dataset/RHEA/2023-07-12/rhea_rxn2uids.csv'):
            protein = entry['UniprotID']
            pool.add(protein)
            if entry['MASTER_ID'].isdecimal() and int(entry['MASTER_ID']) in approved:
                if value := normalized(entry['CANO_RXN_SMILES']):
                    history[value[0]].add(protein)
        for entry in table(stream, 'dataset/RHEA/2025-02-05/rhea_rxn2uids.csv'):
            if entry['MASTER_ID'].isdecimal() and int(entry['MASTER_ID']) in approved:
                later_positives[entry['CANO_RXN_SMILES']].add(entry['UniprotID'])
        rows, evidence = [], []
        for dataset, stem in [('D02', 'Orphan-335'), ('D03', 'Enzyme-405')]:
            grouped = defaultdict(dict)
            for entry in table(stream, f'dataset/internal-test-set/{stem}/{stem}.csv'):
                if int(entry['MASTER_ID']) in approved:
                    grouped[entry['MASTER_ID'], entry['CANO_RXN_SMILES']][entry['UniprotID']] = entry.get('Label', '1')
            queries = []
            for (master, smiles), pairs in grouped.items():
                target = normalized(smiles)
                if not target:
                    continue
                positives = {protein for protein, label in pairs.items() if label == '1'}
                if dataset == 'D02':
                    positives |= later_positives[smiles]
                candidates = pool if dataset == 'D02' else set(pairs)
                queries.append((master, target, candidates, positives))
            found, records = score_queries(dataset, stem, queries, history, threshold, relative(output))
            rows.extend(found)
            evidence.extend(records)
    return rows, evidence, known['D02_D03']['sha256']


def reactzyme(output, threshold, approved):
    import torch

    root = ARCHIVES / 'ReactZyme'
    index = json.loads((root / 'zenodo-13635807.json').read_text(encoding='utf-8'))
    manifest = {entry['key']: entry for entry in index['files']}
    molecules_path = root / 'rhea_molecules.tsv'
    if digest(molecules_path, 'md5') != manifest[molecules_path.name]['checksum'].split(':')[1]:
        raise ValueError('ReactZyme Rhea source table failed publisher checksum')
    # A split stores an undirected list of participants. Recover direction only
    # from an exact, unique match to an ordered source reaction.
    published = defaultdict(dict)
    with molecules_path.open(encoding='utf-8-sig', newline='') as handle:
        import csv

        for row in csv.DictReader(handle, delimiter='\t'):
            identifier = int(row['Rhea ID'].removeprefix('RHEA:'))
            if identifier not in approved:
                continue
            left, right = row['substrate'], row['product']
            direct = normalized(f'{left}>>{right}')
            expected = approved[identifier]
            if direct is None or direct[0] != expected[0]:
                continue
            parts = (left + '.' + right).split('.')
            signatures = {tuple(sorted(parts)), tuple(sorted(p for p in parts if p not in {'[H]O[H]', 'O', '[H+]'}))}
            for signature in signatures:
                published[signature][expected[0]] = expected
    lookup = {key: next(iter(values.values())) for key, values in published.items() if len(values) == 1}
    rows, evidence, checks = [], [], {}
    for split in ('time_split.zip', 'enzyme_smi_split.zip', 'reaction_smi_split.zip'):
        path = root / split
        if path.stat().st_size != manifest[split]['size'] or digest(path, 'md5') != manifest[split]['checksum'].split(':')[1]:
            raise ValueError(f'ReactZyme archive failed publisher checksum: {split}')
        checks[split] = digest(path)
        with ZipFile(path) as archive:
            training, = (name for name in archive.namelist() if name.startswith('positive_train_val_'))
            testing, = (name for name in archive.namelist() if name.startswith('positive_test_'))
            train, test = (torch.load(io.BytesIO(archive.read(name)), weights_only=True, map_location='cpu')
                           for name in (training, testing))
        fish = defaultdict(set)
        pool = set()
        for source, values in [('train', train), ('test', test)]:
            for record in values.values():
                smiles, protein = record[:2]
                if source == 'test':
                    pool.add(protein)
                # Match exact participants from the officially released reaction file.
                if not smiles or '*' in smiles:
                    continue
                if entry := lookup.get(tuple(sorted(smiles.split('.')))):
                    fish[source, entry[0]].add(protein)
        historical = {item[1]: members for item, members in fish.items() if item[0] == 'train'}
        by_smiles = {value[0]: value for value in approved.values()}
        tasks = [(by_smiles[value[1]][2], by_smiles[value[1]][:2], pool, positive)
                 for value, positive in fish.items() if value[0] == 'test']
        records, scores = score_queries('D01', split, tasks, historical, threshold, relative(output))
        rows.extend(records)
        evidence.extend(scores)
    return rows, evidence, checks


def run():
    output = OUTPUT / 'public_drfp_candidates.json'
    threshold = json.loads(AGENT_CONFIG.read_text(encoding='utf-8'))['minimum_drfp_tanimoto']
    approved = {}
    catalogue = read_catalogue(DEFAULT)
    for row in catalogue['reactions']:
        if row['master'] in MASTERS and row['direction'] == 'LR':
            smiles, fp = normalized_reaction(row['reaction_smiles'])
            for key in (row['master'], row['rhea'], row['bidirectional']):
                approved[key] = smiles, fp, row['master']
    cage_rows, cage_evidence, cage_hash = cage(output, threshold, MASTERS)
    reactzyme_rows, reactzyme_evidence, reactzyme_hashes = reactzyme(output, threshold, approved)
    rows = [*reactzyme_rows, *cage_rows]
    write_csv(OUTPUT / 'public_drfp_metrics.csv', rows)
    write_json(output, {'minimum_similarity': threshold, 'catalogue_sha256': digest(DEFAULT), 'cage_sha256': cage_hash,
        'reactzyme_sha256': reactzyme_hashes, 'approved_rhea_masters': sorted(MASTERS),
        'exact_test_reactions_excluded_from_reference_associations': True,
        'reactzyme_match_policy': 'unique participant signature via official released Rhea table; structural direction independently verified',
        'results': [*reactzyme_evidence, *cage_evidence]})
    print(json.dumps({dataset: sum(row['dataset_id'] == dataset and row['k'] == 10 for row in rows)
                      for dataset in ('D01', 'D02', 'D03')}))


if __name__ == '__main__':
    run()
