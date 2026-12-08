"""Check original ESM-C sequence features and pocket indexing on D03 kojibiose rows."""

from collections import Counter
import csv
from hashlib import sha256
from importlib.metadata import version
from io import TextIOWrapper
import json
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile

import torch

from tools.final_resource_cage_pockets import D03, DESTINATION, write_json
from tools.final_resource_enzymecage import DATASET, OUTPUT, ROOT, digest
from tools.final_resource_esm_c import PUBLISHER_SHA256
from tools.final_resource_esmc_token_audit import load_author_model, verified_embeddings


MASTER_ID = '69611'
RUN = OUTPUT / 'model_inputs/D03/esmc_kojibiose'
RECEIPT = OUTPUT / 'enzymecage_d03_esmc_pocket_audit.json'


def frozen_rows(graph_run):
    if digest(DATASET) != graph_run['archive_sha256']:
        raise ValueError('D03 archive differs from the verified GVP input')
    with ZipFile(DATASET) as archive, archive.open(D03) as binary:
        rows = csv.DictReader(TextIOWrapper(binary, encoding='utf-8-sig'))
        return Counter((row['UniprotID'], row['sequence']) for row in rows if row['MASTER_ID'] == MASTER_ID)


def pocket_positions(graph_run, keys):
    positions = {}
    for file, expected_sha in graph_run['shard_receipts'].items():
        path = DESTINATION / file
        if digest(path) != expected_sha:
            raise ValueError(f'Changed graph alignment receipt: {file}')
        for row in json.loads(path.read_bytes())['records']:
            key = (row['uid'], row['sequence_sha256'])
            if key not in keys:
                continue
            if row['alignment_status'] != 'exact' or row['pocket_nodes'] != len(row['sequence_indices']):
                raise ValueError(f'{row["uid"]} lacks an exact alignment in the published order')
            positions[key] = row['sequence_indices']
    if set(positions) != keys:
        raise ValueError('Stored pocket positions do not cover the frozen kojibiose scope')
    return positions


def main():
    started = perf_counter()
    torch.set_num_threads(2)
    graph_path = OUTPUT / 'enzymecage_pocket_feature_run.json'
    graph_run = json.loads(graph_path.read_bytes())
    rows = frozen_rows(graph_run)
    keys = {(uid, sha256(seq.encode('ascii')).hexdigest()): (seq, count) for (uid, seq), count in rows.items()}
    positions = pocket_positions(graph_run, set(keys))
    if len(keys) != 52 or sum(rows.values()) != 52:
        raise ValueError('Unexpected size for the frozen D03 kojibiose query')

    provenance = {'dataset_id': 'D03', 'rhea_master_id': MASTER_ID, 'rhea_source': f'https://www.rhea-db.org/rhea/{MASTER_ID}',
                  'author_split_member': D03, 'author_split_archive_sha256': graph_run['archive_sha256'],
                  'pocket_graph_receipt_sha256': digest(graph_path), 'weights_sha256': PUBLISHER_SHA256,
                  'author_feature_git_blob': graph_run['author_git_objects']['feature/main.py'],
                  'script_sha256': digest(Path(__file__)),
                  'esm_loader_sha256': digest(Path(__file__).with_name('final_resource_esmc_token_audit.py')),
                  'versions': {name: version(name) for name in ('esm', 'torch', 'transformers')}, 'device': 'cpu'}
    RUN.mkdir(parents=True, exist_ok=True)
    manifest = RUN / 'inputs.json'
    if manifest.exists() and json.loads(manifest.read_bytes()) != provenance:
        raise ValueError('Existing ESM-C cache uses a different input manifest')
    write_json(manifest, provenance)

    model = tokenizer = None
    results, reused = [], 0
    for index, (key, (seq, count)) in enumerate(sorted(keys.items()), 1):
        uid, seq_sha = key
        feature_file = RUN / f'{index:03d}.pt'
        meta_file = feature_file.with_suffix('.json')
        meta = json.loads(meta_file.read_bytes()) if meta_file.is_file() else {}
        if (meta.get('uid') == uid and meta.get('sequence_sha256') == seq_sha and feature_file.is_file()
                and digest(feature_file) == meta['feature_sha256']):
            reused += 1
        else:
            if model is None:
                model, tokenizer, _ = load_author_model()
            forward = perf_counter()
            embedding, token_ids = verified_embeddings(model, tokenizer, seq)
            offsets = torch.tensor(positions[key], dtype=torch.long)
            if offsets.min().item() < 0 or offsets.max().item() >= len(seq):
                raise ValueError(f'Residue positions exceed the original sequence: {uid}')
            published = embedding[offsets]
            aligned = embedding[offsets + 1]
            residue_embedding = embedding[1:-1]
            if not torch.equal(aligned, residue_embedding[offsets]):
                raise ValueError(f'Residue-only and +1 extraction disagree: {uid}')
            mean = embedding.mean(dim=0)
            deltas = (aligned - published).abs()
            staging = feature_file.with_suffix('.pt.partial')
            torch.save({'token_ids': token_ids, 'author_sequence_mean': mean,
                        'raw_embeddings': embedding.clone(), 'published_pocket_indexing': published,
                        'residue_aligned_pocket_indexing': aligned, 'zero_based_residue_offsets': offsets}, staging)
            with ZipFile(staging) as bundle:
                if damaged := bundle.testzip():
                    raise ValueError(f'Feature output failed ZIP CRC: {damaged}')
            staging.replace(feature_file)
            meta = {'uid': uid, 'sequence_sha256': seq_sha, 'aa_length': len(seq), 'source_rows': count,
                    'raw_shape': list(embedding.shape), 'pocket_shape': list(aligned.shape),
                    'pocket_rows_changed': int((deltas > 0).any(dim=-1).sum().item()),
                    'same_token_id_without_offset': int((token_ids[offsets] == token_ids[offsets + 1]).sum().item()),
                    'maximum_absolute_feature_difference': deltas.max().item(),
                    'feature_file': feature_file.relative_to(ROOT).as_posix(), 'feature_sha256': digest(feature_file),
                    'seconds': round(perf_counter() - forward, 3)}
            write_json(meta_file, meta)
        results.append(meta)
        print(f'D03 ESM-C pocket audit: {index}/{len(keys)} validated, {reused} from cache', flush=True)

    report = {**provenance, 'scope': 'complete single frozen kojibiose query from Enzyme-405',
              'complete_for_query': True, 'benchmark_evaluation_executed': False, 'classifier_executed': False,
              'labels_used': False, 'protein_embeddings_computed': len(results), 'source_pair_rows': sum(rows.values()),
              'cache_hits_this_run': reused, 'aa_length_range': [min(r['aa_length'] for r in results),
                                                                 max(r['aa_length'] for r in results)],
              'pocket_nodes_checked': sum(r['pocket_shape'][0] for r in results),
              'pocket_rows_changed': sum(r['pocket_rows_changed'] for r in results),
              'sequence_pooling': 'author mean over all raw rows including BOS and EOS',
              'zero_based_residue_to_raw_embedding_offset': 1, 'records': results,
              'wall_seconds': round(perf_counter() - started, 3)}
    write_json(RECEIPT, report)
    print(json.dumps({k: v for k, v in report.items() if k != 'records'}), flush=True)


if __name__ == '__main__':
    main()
