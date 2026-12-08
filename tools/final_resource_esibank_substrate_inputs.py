"""Reconstruct ESIBank substrate graph inputs and validate against the author archive."""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import BytesIO, StringIO
from importlib.metadata import version
import json
import pickle
import sys
from zipfile import ZipFile

import lmdb
import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import AllChem

from tools.final_resource_esibank_demo import ARCHIVES, ARCHIVE_MD5, OUTPUT, ROOT, RUN, digest, record, write_json


OUT = RUN.parent / 'verified_substrate_inputs'
RECEIPT = OUTPUT / 'esibank_substrate_input_recovery.json'
HALOS_RECEIPT = OUTPUT / 'halos_original_split_key_audit.json'
SPLIT_RECEIPT = OUTPUT / 'esibank_split_integrity_receipt.json'
HALOS_PREFIX = 'enzyme_specificity_public/data/small_family/halogenase/'
GRAPH_FIELDS = ('element', 'edge_index', 'edge_type', 'atom_feature')


class NumericUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        globals_by_name = {('numpy.core.multiarray', '_reconstruct'): np.core.multiarray._reconstruct,
                           ('numpy', 'ndarray'): np.ndarray, ('numpy', 'dtype'): np.dtype}
        if (module, name) not in globals_by_name:
            raise pickle.UnpicklingError(f'Unexpected array payload global: {module}.{name}')
        return globals_by_name[module, name]


def numeric_payload(data):
    return NumericUnpickler(BytesIO(data)).load()


def rows_from(archive, name):
    return list(csv.DictReader(StringIO(archive.read(name).decode('utf-8-sig'))))


def author_parser():
    archive_path = ARCHIVES / 'src.zip'
    source_dir = RUN / 'src'
    if digest(archive_path, 'md5') != ARCHIVE_MD5['src.zip']:
        raise ValueError('The author source archive does not match published MD5')
    with ZipFile(archive_path) as archive:
        for name in ('Datasets/create_features.py', 'Datasets/utils.py', 'Datasets/const.py'):
            if archive.read('src/' + name) != (source_dir / name).read_bytes():
                raise ValueError(f'The local author module changed: {name}')
    sys.path.insert(0, str(source_dir))
    from Datasets.utils import parse_smile
    return parse_smile, record(source_dir / 'Datasets/utils.py')


def ligand_features(smiles, parse_smile):
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or not Chem.rdmolops.RemoveAllHs(mol).GetNumAtoms():
            raise ValueError('The author SMILES parser requires at least one non-hydrogen atom')
        graph = parse_smile(smiles)[0]
        fingerprint = AllChem.GetMorganFingerprintAsBitVect(mol, 2, 1024)
    # Preserve the released Linux array widths when regenerating with NumPy on Windows.
    result = {field: np.asarray(graph[field], dtype=np.int64) for field in GRAPH_FIELDS}
    result['num_nodes'] = np.array(len(result['element']), dtype=np.int64)
    bits = np.zeros((1024,), dtype=np.int64)
    DataStructs.ConvertToNumpyArray(fingerprint, bits)
    return result, bits


def read_db(path):
    return lmdb.open(str(path), subdir=False, readonly=True, lock=False, readahead=False)


def compact_lmdb(path):
    target = path.with_suffix('.compact')
    if target.exists():
        raise ValueError(f'Existing compaction candidate requires review: {target}')
    with read_db(path) as source:
        source.copy(str(target), compact=True)
        with read_db(target) as copied, source.begin() as left, copied.begin() as right:
            if left.stat()['entries'] != right.stat()['entries'] or any(
                    a != b for a, b in zip(left.cursor(), right.cursor(), strict=True)):
                raise ValueError(f'Compacting {path.name} changed a key or serialized value')
    target.replace(path)


def validate_halos(parse_smile, assets, halo_ligands):
    archived_bits = np.load(ROOT / assets['morgan_path']['local_path'], mmap_mode='r', allow_pickle=False)
    if archived_bits.shape != (len(halo_ligands), 1024):
        raise ValueError('The archived Morgan feature order differs from the HaloS catalogue')
    graph_matches = 0
    fingerprint_matches = 0
    nonzero_attention = 0
    with read_db(ROOT / assets['reaction_lmdb_path']['local_path']) as db, db.begin() as tx:
        for index, row in enumerate(halo_ligands):
            graph, bits = ligand_features(row['substrates'], parse_smile)
            original = numeric_payload(tx.get(str(index).encode('ascii')))
            graph_matches += all(original[key].dtype == value.dtype and np.array_equal(original[key], value)
                                 for key, value in graph.items())
            fingerprint_matches += np.array_equal(archived_bits[index], bits)
            nonzero_attention += bool(np.any(original['reaction_attention_label']))
    if graph_matches != len(halo_ligands) or fingerprint_matches != len(halo_ligands):
        raise ValueError('Regeneration failed the archived author controls')
    return {'original_rows': len(halo_ligands), 'exact_numeric_substrate_graph_matches': graph_matches,
            'exact_morgan_fingerprint_matches': fingerprint_matches, 'original_nonzero_reaction_attention_rows': nonzero_attention}


def export_features(ligands, parse_smile):
    graph_path = OUT / 'substrate_graphs.lmdb'
    graph_temp = graph_path.with_suffix('.part')
    morgan_temp = OUT / 'morgan_fingerprint_matrix.part'
    bits = np.lib.format.open_memmap(morgan_temp, mode='w+', dtype=np.int64, shape=(len(ligands), 1024))
    available, failures = [], []
    parsed = {}
    with lmdb.open(str(graph_temp), subdir=False, map_size=2 * 1024 ** 3, lock=False) as db:
        for start in range(0, len(ligands), 512):
            with db.begin(write=True) as tx:
                for index in range(start, min(start + 512, len(ligands))):
                    smiles = ligands[index]['substrates']
                    try:
                        if smiles not in parsed:
                            graph, fingerprint = ligand_features(smiles, parse_smile)
                            parsed[smiles] = pickle.dumps(graph), fingerprint
                        payload, fingerprint = parsed[smiles]
                    except (ValueError, RuntimeError, TypeError, AttributeError) as error:
                        failures.append({'reaction': index, 'reason': f'{type(error).__name__}: {error}'})
                        continue
                    key = str(index).encode('ascii')
                    existing = tx.get(key)
                    if existing is None:
                        tx.put(key, payload)
                    elif existing != payload:
                        raise ValueError(f'The recovered partial graph differs at author index {index}')
                    bits[len(available)] = fingerprint
                    available.append(index)
    bits.flush()
    del bits
    if failures:
        partial = np.load(morgan_temp, mmap_mode='r', allow_pickle=False)
        morgan_path = OUT / 'morgan_available_rows.npy'
        np.save(morgan_path, partial[:len(available)], allow_pickle=False)
        del partial
        morgan_temp.unlink()
        indices = OUT / 'morgan_available_reaction_indices.npy'
        np.save(indices, np.asarray(available, dtype=np.int64), allow_pickle=False)
    else:
        morgan_path = OUT / 'morgan_fingerprint.npy'
        morgan_temp.replace(morgan_path)
        indices = None
    graph_temp.replace(graph_path)
    del parsed
    compact_lmdb(graph_path)
    with read_db(graph_path) as db, db.begin() as tx:
        if tx.stat()['entries'] != len(available) or set(tx.cursor().iternext(values=False)) != {
                str(i).encode('ascii') for i in available}:
            raise ValueError('Re-read substrate LMDB indices differ from the prepared author catalogue indices')
    if np.load(morgan_path, mmap_mode='r', allow_pickle=False).shape != (len(available), 1024):
        raise ValueError('Re-read Morgan matrix shape differs from the prepared indices')
    failure_path = OUT / 'unavailable_substrate_inputs.csv'
    with failure_path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, ('reaction', 'reason'), lineterminator='\n')
        writer.writeheader()
        writer.writerows(failures)
    artifacts = [record(graph_path), record(morgan_path), record(failure_path)]
    if indices:
        artifacts.append(record(indices))
    return artifacts, len(available), len(failures)


def copy_cross_catalogue(name, source_asset, rows, field, halo_rows, feature_validator):
    index = defaultdict(list)
    for position, row in enumerate(halo_rows):
        index[row[field]].append(position)
    counts = Counter()
    crosswalk = []
    out = OUT / name
    with read_db(ROOT / source_asset['local_path']) as source, source.begin() as original, \
            lmdb.open(str(out), subdir=False, map_size=1024 ** 3, lock=False) as destination, destination.begin(write=True) as tx:
        for key, target in enumerate(rows):
            feature_input = target[field]
            if feature_input not in index:
                continue
            matches = [(idx, original.get(str(idx).encode('ascii'))) for idx in index[feature_input]]
            present = [(idx, blob) for idx, blob in matches if blob is not None]
            row = {'layer': name, 'esibank_index': key, 'halos_indices': '|'.join(str(i) for i, _ in matches),
                   'input_sha256': sha256(feature_input.encode()).hexdigest(), 'stored_payload_sha256': ''}
            crosswalk.append(row)
            if not present:
                status = 'exact_inputs_without_donor_value'
            else:
                value = present[0][1]
                if any(blob != value for _, blob in present):
                    status = 'duplicate_donor_payload_disagreement'
                elif not feature_validator(numeric_payload(value), feature_input):
                    status = 'donor_shape_or_dtype_incompatible'
                else:
                    status = 'copied_exact_input'
                    tx.put(str(key).encode('ascii'), value)
                    row['stored_payload_sha256'] = sha256(value).hexdigest()
            row['status'] = status
            counts[status] += 1
    compact_lmdb(out)
    transferred = [row for row in crosswalk if row['status'] == 'copied_exact_input']
    with read_db(out) as reopened, reopened.begin() as tx:
        if tx.stat()['entries'] != len(transferred) or any(sha256(tx.get(str(row['esibank_index']).encode('ascii'))).hexdigest()
                != row['stored_payload_sha256'] for row in transferred):
            raise ValueError(f'Invalid re-read of author feature crosswalk {name}')
    return {'output': record(out), 'counts': counts}, crosswalk


def verify_esm(value, sequence):
    from Datasets.utils import convert_protein_sequence_to_number

    try:
        encoded = convert_protein_sequence_to_number(sequence)
    except (ValueError, KeyError):
        return False
    return (value['embedding'].shape == (len(sequence), 1280) and value['embedding'].dtype == np.float32
            and np.array_equal(value['sequence'], encoded) and np.isfinite(value['embedding']).all())


def verify_grover(value, smiles):
    atoms = Chem.MolFromSmiles(smiles).GetNumAtoms()
    return (value['embedding'].shape == (atoms, 2400) and value['total_embedding'].shape == (4885,)
            and all(array.dtype == np.float32 and np.isfinite(array).all() for array in value.values()))


def export_halos_references(donor_assets, halo_ligands, halo_enzymes, ligands, enzymes):
    reuse = {}
    copied_rows = []
    for name, asset, rows, field, halo_rows, validator in (
        ('halos_reference_esm.lmdb', 'enzyme_lmdb_path', enzymes, 'sequences', halo_enzymes, verify_esm),
        ('halos_reference_grover.lmdb', 'grover_path', ligands, 'substrates', halo_ligands, verify_grover),
    ):
        result, transferred = copy_cross_catalogue(name, donor_assets[asset], rows, field, halo_rows, validator)
        reuse[name] = result
        copied_rows.extend(transferred)
        print(f'Archived reference {name}: {result["counts"]["copied_exact_input"]} exact input matches.', flush=True)
    crosswalk = OUT / 'halos_reference_transfer.csv'
    with crosswalk.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, ('layer', 'esibank_index', 'halos_indices', 'input_sha256',
            'stored_payload_sha256', 'status'), lineterminator='\n')
        writer.writeheader()
        writer.writerows(copied_rows)
    return reuse, record(crosswalk)


def main():
    halo = json.loads(HALOS_RECEIPT.read_bytes())
    esibank = json.loads(SPLIT_RECEIPT.read_bytes())
    halo_archive = ROOT / halo['source_archive']
    d04_archive = ROOT / esibank['source_archive']
    if (digest(halo_archive) != halo['source_archive_sha256'] or digest(d04_archive) != esibank['source_archive_sha256']):
        raise ValueError('The current author archives differ from the verified release')
    donor_assets = {entry['loader_field']: entry for entry in halo['feature_stores']
                    if entry['loader_field'] in {'reaction_lmdb_path', 'morgan_path', 'enzyme_lmdb_path', 'grover_path'}}
    for item in donor_assets.values():
        if digest(ROOT / item['local_path']) != item['sha256']:
            raise ValueError(f'An original HaloS control store changed: {item["loader_field"]}')
    with ZipFile(halo_archive) as source:
        halo_ligands = rows_from(source, HALOS_PREFIX + 'substrates.csv')
        halo_enzymes = rows_from(source, HALOS_PREFIX + 'enzymes.csv')
    with ZipFile(d04_archive) as source:
        ligands = rows_from(source, 'esi_brenda_reaction.csv')
        enzymes = rows_from(source, 'esi_brenda_enzymes.csv')
    if (len(ligands), len(enzymes)) != (esibank['datasets']['substrate_index_count'], esibank['datasets']['enzyme_index_count']):
        raise ValueError('Original benchmark index count changed')
    parse_smile, module = author_parser()
    checks = validate_halos(parse_smile, donor_assets, halo_ligands)
    print(f"Author archive controls matched: {checks['original_rows']} graphs and fingerprints.", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    outputs, total, failed = export_features(ligands, parse_smile)
    print(f'Reconstructed graph and Morgan input for {total}/{len(ligands)} benchmark indices.', flush=True)
    reuse, crosswalk = export_halos_references(donor_assets, halo_ligands, halo_enzymes, ligands, enzymes)
    write_json(RECEIPT, {'dataset': 'D04', 'source_table_archive': record(d04_archive), 'halo_control_receipt': record(HALOS_RECEIPT),
        'author_graph_source': module, 'runtime': {key: version(key) for key in ('numpy', 'rdkit', 'lmdb')},
        'archived_validation': checks, 'author_reaction_indices': len(ligands), 'prepared_graph_and_morgan_indices': total,
        'unavailable_indices': failed, 'substrate_feature_files': outputs, 'sibling_release_reference_reuse': reuse,
        'sibling_release_crosswalk': crosswalk, 'original_d04_download_complete': False,
        'formal_benchmark_evaluation_executed': False,
        'scope': ('Exact author substrate graph arrays only. Mechanistic reaction attention labels and docking complexes '
                  'are absent. Copied numerical features describe precisely matching inputs from the sibling HaloS release, '
                  'and their byte equivalence to the missing original D04 feature files is unverified.')})


if __name__ == '__main__':
    main()
