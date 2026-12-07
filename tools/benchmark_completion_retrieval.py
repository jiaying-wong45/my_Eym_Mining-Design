"""Run the existing DRFP channel on source-confirmed industrial assay targets."""

from collections import defaultdict
import csv
import json
from time import perf_counter

from rdkit.Chem.MolStandardize import rdMolStandardize

from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue, search_catalogue
from enzyme_miner.mining_frozen import CURRENT_LIBRARY, CURRENT_SHA256, annotation_index, library_context
from enzyme_miner.multichannel import AGENT_CONFIG, DRFP_INDEX
from tools.benchmark_data_completion import OUTPUT, digest, read_csv, relative, write_csv, write_json
from tools.phase3_ablation import scoped_keys
from tools.phase3_fixed_similarity import reaction_comparison_key, restricted_candidates
from tools.phase3_li_open import frozen_annotations


def assay_index(output):
    # The reference scope is fixed before loading outcomes. A00 retains its species view.
    allowed = {'A00': {'cellobiose_hydrolysis', 'xylobiose_hydrolysis', 'sophorose_hydrolysis',
                        'laminaribiose_hydrolysis', 'pnp_beta_glucoside_hydrolysis'},
               'A01': {'hexyl acetate', 'octyl acetate', 'ethyl acetate', 'propyl acetate', 'butyl acetate'},
               'A02': {'h12', 'e19', 'g19', 'h19', 'f20'}, 'A03': {'aminotransferase'},
               'B01': {'pnp acetate', 'pnp butyrate', 'pnp octanoate'}}
    targets = {}
    for row in read_csv(output / 'reaction_mapping.csv'):
        dataset, assay = row['dataset_id'], row['assay_id']
        if assay.casefold() not in allowed.get(dataset, set()):
            continue
        key = dataset, assay, row['reaction_id']
        if key in targets and targets[key]['reaction_smiles'] != row['reaction_smiles']:
            raise ValueError(f'More than one approved reaction structure for {key}')
        targets[key] = row
    if sum(key[0] == 'A01' for key in targets) != 5 or ('A00', 'cellobiose_hydrolysis') not in {key[:2] for key in targets}:
        raise ValueError('Approved industrial reaction coverage changed')
    with (output / 'standardized_assays.csv').open(encoding='utf-8', newline='') as handle:
        labels = defaultdict(lambda: defaultdict(set))
        families = defaultdict(dict)
        for row in csv.DictReader(handle):
            key = row['dataset_id'], row['assay_id'], row['reaction_id']
            sequence = row['sequence_sha256']
            if key in targets and sequence:
                labels[key][sequence].add(row['status'])
                if family := json.loads(row['structured_source_record']).get('family'):
                    families[key][sequence] = family
    return targets, labels, families


def rank_hits(scores, keys, k=None):
    sorted_scores = sorted(((s, key) for key, s in scores.items() if key in keys), reverse=True)
    if k is not None and len(sorted_scores) > k:
        if sorted_scores[k - 1][0] == sorted_scores[k][0]:
            return [key for score, key in sorted_scores if score > sorted_scores[k][0]]
        sorted_scores = sorted_scores[:k]
    return [key for _, key in sorted_scores]


def evaluate(base, scores, labels, families, scope):
    known = {key: next(iter(status)) for key, status in labels.items()
             if status in ({'detected'}, {'not_detected'})}
    positives = {key for key, state in known.items() if state == 'detected'}
    in_scope = positives & scope
    scoped_negatives = {key for key in scope if known.get(key) == 'not_detected'}
    family_pool = {families[key] for key in in_scope if key in families}
    first_hit = max((scores[key] for key in in_scope if key in scores), default=None)
    # For tied maxima, the reciprocal rank uses the last possible position of the first hit.
    mrr = (1 / sum(score >= first_hit for key, score in scores.items() if key in scope)
           if first_hit is not None else 0 if in_scope else None)
    for k in (10, 50, 100, 500):
        ranked = set(rank_hits(scores, scope, k))
        hit = ranked & in_scope
        found_families = {families[key] for key in hit if key in families}
        negatives = ranked & scoped_negatives
        yield {**base, 'k': k, 'candidates': len(ranked), 'outcome_joined_candidates': len(hit | negatives),
               'positive_hits': len(hit), 'experimental_negatives': len(negatives),
               'positives_known': len(positives), 'positives_in_scope': len(in_scope), 'positives_outside_scope': len(positives - scope),
               'label_coverage': len(hit | negatives) / len(ranked) if ranked else None,
               'precision_measured_only': len(hit) / len(hit | negatives) if hit or negatives else None,
               'search_space_recall': len(hit) / len(in_scope) if in_scope else None,
               'overall_recall': len(hit) / len(positives) if in_scope else None,
               'positive_family_coverage': len(found_families) / len(family_pool) if family_pool else None,
               'evaluation_state': 'evaluated' if in_scope else 'not_evaluable_no_positive_in_frozen_scope' if positives
               else 'not_evaluable_no_binary_positive_label',
               'mrr_conservative_ties': mrr}


def run(output=OUTPUT):
    target_map, labels, families = assay_index(output)
    database, meta = library_context(CURRENT_LIBRARY)
    if not meta['complete'] or meta['sha256'] != CURRENT_SHA256:
        raise ValueError('Industrial validation requires the complete frozen library version')
    annotations = annotation_index(CURRENT_LIBRARY, meta['sha256'])
    catalogue = read_catalogue(DEFAULT)
    curated = {row['rhea'] for row in json.loads(DRFP_INDEX.read_text(encoding='utf-8'))['reactions']}
    threshold = json.loads(AGENT_CONFIG.read_text(encoding='utf-8'))['minimum_drfp_tanimoto']
    uncharger = rdMolStandardize.Uncharger()
    receipts, rows = [], []
    annotations_by_direction = {}
    for entry in catalogue['reactions']:
        for key in (entry['master'], entry['bidirectional'], entry['rhea']):
            annotations_by_direction.setdefault(str(key), []).append(entry)
    annotation_receipts, annotation_rows = [], []
    for key, target in target_map.items():
        dataset, assay, _ = key
        name = f'{assay}/RHEA:{target["rhea"]}' if dataset == 'A03' else assay
        species = 'Cellulomonas fimi' if dataset == 'A00' else ''
        scope = scoped_keys(database['proteins'], species)
        baseline_chemistry = reaction_comparison_key(target['reaction_smiles'], uncharger)
        annotated = [entry for entry in annotations_by_direction.get(target['rhea'], [])
                     if reaction_comparison_key(entry['reaction_smiles'], uncharger) == baseline_chemistry]
        annotated = [entry for entry in annotated if entry['direction'] == 'LR']
        annotation_base = {'dataset_id': dataset, 'assay_id': name, 'source_assay_id': assay,
                           'method': 'R0-Fixed', 'mode': 'open', 'view': 'archived_exact_frozen_annotations',
                           'frozen_scope': species or meta['version'], 'database_size': len(scope), 'rhea': target['rhea'],
                           'evidence': relative(output / 'annotation_actual_run.json')}
        if len(annotated) == 1:
            start_annotation = perf_counter()
            evidence = {key: value for key, value in frozen_annotations(annotated[0], annotations).items() if key in scope}
            elapsed = perf_counter() - start_annotation
            outcomes = labels[key]
            positives = {seq for seq, state in outcomes.items() if state == {'detected'}}
            negatives = {seq for seq, state in outcomes.items() if state == {'not_detected'}}
            found, available = evidence.keys() & positives, positives & scope
            checked = evidence.keys() & (positives | negatives)
            run = {**annotation_base, 'candidates': len(evidence), 'total_retrieved': len(evidence),
                'outcome_joined_candidates': len(checked), 'positive_hits': len(found),
                'experimental_negatives': len(evidence.keys() & negatives), 'positives_known': len(positives),
                'positives_in_scope': len(available), 'positives_outside_scope': len(positives - scope),
                'search_space_recall': len(found) / len(available) if available else None,
                'overall_recall': len(found) / len(positives) if available else None,
                'execution_status': 'completed' if evidence else 'completed_no_candidates', 'wall_seconds': elapsed,
                'evaluation_state': 'set_retrieval_no_native_rank'}
            annotation_rows.append(run)
            annotation_receipts.append({**run, 'candidate_evidence': evidence, 'ec': annotated[0]['ec'],
                                        'rhea_dir': annotated[0]['rhea']})
        else:
            annotation_receipts.append({**annotation_base, 'execution_status': 'blocked_no_verified_exact_rhea_direction'})
        start = perf_counter()
        search = search_catalogue(catalogue, target['reaction_smiles'], threshold)
        query_key = reaction_comparison_key(search['query_smiles'], uncharger)
        approved = [match for match in search['matched_reactions'] if match['rhea'] in curated]
        pmids_to_exclude = {'A00': {'25225266'}, 'A01': {'29182315'}, 'A02': {'25848029', '25513739'}}
        modes = ['retrospective_annotations']
        if dataset in pmids_to_exclude:
            modes.append('leave_exact_reaction_and_study_out')
        for mode in modes:
            used = approved if mode == 'retrospective_annotations' else [match for match in approved if
                   reaction_comparison_key(match['reaction_smiles'], uncharger) != query_key]
            _, evidence = restricted_candidates(used, database, annotations, curated, scope, scope)
            if mode == 'leave_exact_reaction_and_study_out':
                evidence = {seq: qualified for seq, sources in evidence.items() if (qualified := [record for record in sources
                    if (pmids := {pmid for annotation in record.get('catalytic_annotations', [])
                                  for pmid in annotation['experimental_pubmed_for_source_reaction']})
                    and pmids.isdisjoint(pmids_to_exclude[dataset])])}
            scores = {seq: max(record['drfp_tanimoto'] for record in sources) for seq, sources in evidence.items()}
            base = {'dataset_id': dataset, 'assay_id': name, 'source_assay_id': assay, 'method': 'R1', 'mode': 'open', 'view': mode,
                    'frozen_scope': species or meta['version'], 'database_size': len(scope), 'rhea': target['rhea'],
                    'total_retrieved': len(scores), 'execution_status': 'completed' if scores else 'completed_no_candidates',
                    'wall_seconds': round(perf_counter() - start, 6), 'evidence': relative(output / 'drfp_actual_run.json')}
            rows.extend(evaluate(base, scores, labels[key], families[key], scope))
            receipts.append({**base, 'reaction_id': target['reaction_id'], 'query': search['query_smiles'],
                'matched_structures_in_catalogue': len(search['matched_reactions']),
                'curated_neighbours': [{'rhea': match['rhea'], 'tanimoto': match['drfp_tanimoto']} for match in used],
                'native_candidate_evidence': evidence,
                'experiment_labels_used_for_retrieval': False})
        print(f'{dataset} {name}: {len(search["matched_reactions"])} structural neighbours, scope={len(scope)}', flush=True)
    write_json(output / 'drfp_actual_run.json', {'library': meta, 'catalogue_sha256': digest(DEFAULT),
        'seed_free': True, 'minimum_drfp_tanimoto': threshold, 'legacy_evidence_index_sha256': digest(DRFP_INDEX),
        'searched_directional_records': catalogue['coverage']['directional_records'],
        'config_sha256': digest(AGENT_CONFIG), 'source_assays_sha256': digest(output / 'standardized_assays.csv'),
        'association_policy': 'production curated industrial associations in frozen library', 'runs': receipts})
    write_csv(output / 'drfp_actual_metrics.csv', rows)
    write_csv(output / 'annotation_actual_metrics.csv', annotation_rows)
    write_json(output / 'annotation_actual_run.json', {'library': meta, 'catalogue_sha256': digest(DEFAULT),
        'source_assays_sha256': digest(output / 'standardized_assays.csv'), 'runs': annotation_receipts})


if __name__ == '__main__':
    run()
