"""Reconcile Huang's named assay columns with Goldman's published structures."""

import base64
from collections import Counter, defaultdict
import csv
from hashlib import sha1, sha256
import io
import json
from zipfile import ZipFile

from rdkit import Chem

from tools.benchmark_data_completion import ASSAYS, OUTPUT as BASELINE, compound, digest, write_csv, write_json


AUTHOR_REPO = 'https://github.com/samgoldman97/enzyme-datasets'
AUTHOR_BLOBS = 'https://api.github.com/repos/samgoldman97/enzyme-datasets/git/blobs/'
ARCHIVE_PREFIX = 'A02_Phosphatase/'
CONVERSION_TABLE = 'goldman_processed/phosphatase_chiral.csv'
BINARY_TABLE = 'goldman_processed/phosphatase_chiral_binary.csv'
ORIGINAL_STRUCTURES = 'raw/smiles.dat'
ORIGINAL_ASSAYS = 'raw/pnas.1423570112.sd02.xlsx'
SCRIPT_BLOB = '0e2fa10105bbf7cb914963957f2198c75f385326'
MEMBER_BLOBS = {
    CONVERSION_TABLE: 'c897b770ca53ae7314d2d7339496168659318ddd',
    BINARY_TABLE: '6e995ea5e836ef531dde44a95ea1598efdb38705',
    ORIGINAL_STRUCTURES: '0d6aeb36e0f58b1b74f94dc82b4242712ef020e6',
    ORIGINAL_ASSAYS: 'bb41936ead374a34a4c6bf3537474f9076693162',
}
NIST_URL = 'https://nvlpubs.nist.gov/nistpubs/jres/64A/jresv64An5p433_A1b.pdf'
NIST_SHA256 = 'f93e2098fa8552f2cd8c0b79b2c7695e0efb1d33f1cdff06b6e94a8bd401e32b'
PUBCHEM_URL = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/439255,6251/property/SMILES,InChIKey/JSON'
ARABITOL = 'L-arabitol-1-phosphate'
LYXITOL = 'L-lyxitol-5-phosphate'
MANNITOL_NAMES = ('D-mannitol-2-phosphate', 'D-mannitol-5-phosphate')


def git_blob(raw):
    return sha1(f'blob {len(raw)}\0'.encode('ascii') + raw).hexdigest()


def add_value(table, key, sequence, value):
    if sequence in table[key]:
        raise ValueError(f'Duplicate A02 protein/assay pairing in {key}')
    table[key][sequence] = value


def authors_table(raw, convert):
    table = defaultdict(dict)
    for row in csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))):
        sequence = sha256(row['SEQ'].encode('ascii')).hexdigest()
        add_value(table, row['SUBSTRATES'], sequence, convert(row['Conversion']))
    return table


def mannitol_equivalent_locants(smiles, source_record):
    """Confirm a monophosphate of the PubChem parent with equivalent C2/C5 locants."""
    mol = Chem.MolFromSmiles(smiles)
    phosphate = Chem.MolFromSmarts('[C]-[O]-[P](=[O])(-[O])-[O]')
    matches = mol.GetSubstructMatches(phosphate)
    if len(matches) != 1 or source_record['InChIKey'] != 'FBPFZTCFMRRESA-KVTDHHQDSA-N':
        return False
    carbon, _, *removed = matches[0]
    parent = Chem.RWMol(mol)
    for index in sorted(removed, reverse=True):
        parent.RemoveAtom(index)
    Chem.SanitizeMol(parent)
    if compound(Chem.MolToSmiles(parent)) != compound(source_record['SMILES']):
        return False
    carbon -= sum(index < carbon for index in removed)
    ends = [atom.GetIdx() for atom in parent.GetAtoms() if atom.GetAtomicNum() == 6
            and sum(neighbour.GetAtomicNum() == 6 for neighbour in atom.GetNeighbors()) == 1]
    locants = sorted(len(Chem.GetShortestPath(parent, carbon, end)) for end in ends)
    return locants == [2, 5] and any(mapping[ends[0]] == ends[1] for mapping in
                                     parent.GetSubstructMatches(parent, uniquify=False, useChirality=True))


def reconcile_a02(output, baseline_compounds, structure_difference):
    evidence = output / 'source_checks'
    script_path = evidence / 'A02_goldman_reformat_blob.json'
    script = json.loads(script_path.read_bytes())
    if script['sha'] != SCRIPT_BLOB or git_blob(base64.b64decode(script['content'])) != SCRIPT_BLOB:
        raise ValueError('A02 processing script differs from its published Git object')
    with ZipFile(ASSAYS) as archive:
        raw = {name: archive.read(ARCHIVE_PREFIX + name) for name in MEMBER_BLOBS}
    if any(git_blob(value) != MEMBER_BLOBS[name] for name, value in raw.items()):
        raise ValueError('A02 source file differs from its published Git object')

    conversions = authors_table(raw[CONVERSION_TABLE], float)
    binary = authors_table(raw[BINARY_TABLE], int)
    if binary.keys() != conversions.keys() or any(binary[structure] != {s: int(v > 0.2) for s, v in values.items()}
                                                   for structure, values in conversions.items()):
        raise ValueError('A02 chiral conversion and binary exports disagree at the author threshold')
    original = defaultdict(dict)
    with (BASELINE / 'standardized_assays.csv').open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream):
            if row['dataset_id'] == 'A02':
                add_value(original, row['substrate_id'], row['sequence_sha256'], float(row['measurement']))
    sequences = sorted(set().union(*(v.keys() for v in original.values())))
    if (len(original) != 167 or len(sequences) != 218 or len(conversions) != 165 or
            any(set(sequences) != v.keys() for v in (*original.values(), *conversions.values()))):
        raise ValueError('A02 panel or author export is incomplete')

    profile_index = defaultdict(list)
    for structure, values in conversions.items():
        profile_index[tuple(values[s] for s in sequences)].append(structure)
    original_counts = Counter(tuple(values[s] for s in sequences) for values in original.values())
    assignments = {}
    for name, values in original.items():
        profile = tuple(values[s] for s in sequences)
        hits = profile_index.get(profile, [])
        if len(hits) == original_counts[profile] == 1:
            assignments[name] = (hits[0], 'unique_exact_conversion_profile', '', '')
    direct_matches = len(assignments)

    known = defaultdict(set)
    for row in baseline_compounds:
        if row['dataset_id'] == 'A02' and row['role'] == 'substrate':
            known[row['compound_id']].add(row['standardized_smiles'])
    nist = evidence / 'A02_nist_alditol_locants.pdf'
    pubchem_path = evidence / 'A02_PubChem_alditols.json'
    compounds = {row['CID']: row for row in json.loads(pubchem_path.read_bytes())['PropertyTable']['Properties']}
    aliases = {(ARABITOL, LYXITOL): NIST_URL, MANNITOL_NAMES: 'https://pubchem.ncbi.nlm.nih.gov/compound/6251'}
    if set(original) - assignments.keys() != {name for pair in aliases for name in pair}:
        raise ValueError('Remaining A02 profiles differ from the independently reviewed aliases')
    unused = conversions.keys() - {item[0] for item in assignments.values()}
    for (left, right), reference in aliases.items():
        merged_profile = tuple(max(original[left][s], original[right][s]) for s in sequences)
        structure, = [hit for hit in profile_index[merged_profile] if hit in unused]
        if left == ARABITOL:
            verified = known[left] == {compound(structure)[0]} and digest(nist) == NIST_SHA256
        else:
            verified = mannitol_equivalent_locants(structure, compounds[6251])
        if not verified:
            raise ValueError(f'A02 merged profile has no independent chemical identity check: {left}, {right}')
        assignments[left] = (structure, 'author_max_merge_with_independent_identity', right, reference)
        assignments[right] = (structure, 'author_max_merge_with_independent_identity', left, reference)
        unused.remove(structure)
    if unused:
        raise ValueError('Published A02 structures remain unaccounted for')

    additions, rows, conflicts = {}, [], []
    for name, (structure, relationship, paired_name, reference) in sorted(assignments.items()):
        canonical, inchi, inchikey = compound(structure)
        original_structures = known.get(name, set())
        difference = structure_difference(original_structures, {canonical}) if original_structures and original_structures != {canonical} else ''
        decision = ('keep_source_structure_conflict' if difference else 'keep_source_structure_agreement') if original_structures else 'fill_missing_source_structure'
        row = {'compound_id': name, 'relationship': relationship, 'paired_source_name': paired_name,
               'matching_sequence_count': len(sequences), 'decision': decision, 'author_smiles': structure,
               'standardized_author_smiles': canonical, 'author_inchikey': inchikey,
               'original_structures': ' | '.join(sorted(original_structures)), 'structure_difference_type': difference,
               'author_structure_source': AUTHOR_BLOBS + MEMBER_BLOBS[CONVERSION_TABLE], 'independent_identity_source': reference}
        rows.append(row)
        if difference:
            conflicts.append(row)
        if not original_structures:
            additions[name] = {'dataset_id': 'A02', 'role': 'substrate', 'compound_id': name, 'raw_smiles': structure,
                               'standardized_smiles': canonical, 'inchi': inchi, 'inchikey': inchikey,
                               'source': ARCHIVE_PREFIX + CONVERSION_TABLE, 'assay_rows': len(sequences)}

    crosswalk = output / 'a02_author_substrate_crosswalk.csv'
    conflict_path = output / 'a02_author_structure_conflicts.csv'
    write_csv(crosswalk, rows)
    write_csv(conflict_path, conflicts, list(rows[0]))
    receipt = {'source_archive_members': [{'member': ARCHIVE_PREFIX + name, 'git_blob': MEMBER_BLOBS[name],
                                          'sha256': sha256(value).hexdigest(), 'bytes': len(value)} for name, value in raw.items()],
               'author_script_git_blob': SCRIPT_BLOB, 'author_script_json_sha256': digest(script_path),
               'author_binary_threshold_strict_gt': 0.2,
               'proteins_exact_sequence_hash_join': len(sequences), 'original_assay_columns': len(original),
               'published_distinct_structure_rows': len(conversions), 'unique_full_conversion_profile_matches': direct_matches,
               'assay_columns_linked_via_author_max_with_independent_identity': len(rows) - direct_matches,
               'source_structure_conflicts_kept': len(conflicts),
               'source_structure_conflict_classes': dict(Counter(r['structure_difference_type'] for r in conflicts)),
               'assay_columns_with_added_structures': len(additions),
               'observations_with_added_structures': sum(row['assay_rows'] for row in additions.values()),
               'independent_sources': [{'file': path.name, 'url': url, 'sha256': digest(path), 'bytes': path.stat().st_size}
                                       for path, url in ((nist, NIST_URL), (pubchem_path, PUBCHEM_URL))],
               'source_measurements_labels_and_model_inputs_unchanged': True,
               'outputs': {path.name: digest(path) for path in (crosswalk, conflict_path)}}
    write_json(output / 'a02_structure_reconciliation_receipt.json', receipt)
    return additions
