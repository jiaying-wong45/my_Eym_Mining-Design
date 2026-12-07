"""Build a provenance-preserving supplement to the frozen assay archives."""

import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from hashlib import file_digest, sha256
from io import StringIO
import json
from pathlib import Path
import unicodedata
from zipfile import ZipFile

from rdkit import Chem, rdBase
from rdkit.Chem import inchi


ROOT = Path(__file__).resolve().parents[1]
PAST = ROOT / 'results/phase3_ablation_final'
AUDIT = PAST / 'testset_audit'
ARCHIVES = ROOT / 'output/P0-benchmarks/archives'
ASSAYS = ROOT / 'output/\u6d4b\u8bd5\u96c6.zip'
OUTPUT = ROOT / 'results/benchmark_data_completion'
DATASETS = [*(f'D{i:02}' for i in range(1, 5)), *(f'A{i:02}' for i in range(16)),
            *(f'B{i:02}' for i in range(1, 5))]
METHODS = ('R0', 'R0-Fixed', 'R1', 'R2', 'R3', 'R4', 'R5', 'R6', 'R7', 'EZSpecificity')
OPENADMET_MD5 = '7eb9d74cd82762f765f9e7b99c436e95'
EZ_URL = 'https://zenodo.org/records/17981381'
EZ_DRIVE = 'https://drive.google.com/drive/folders/1-lfpKPhmf_P837UBfgUt_7R00_f45DtA'
STANDARDIZED_FILES = ('sequence_mapping.csv', 'chemical_structure_mapping.csv', 'substrate_mapping.csv',
    'product_mapping.csv', 'reaction_mapping.csv', 'standardized_reactions.jsonl', 'standardized_assays.csv',
    'unresolved_records.csv', 'unresolved_sequences.csv', 'unresolved_compounds.csv', 'unresolved_reactions.csv',
    'data_coverage_before_after.csv', 'sequence_coverage_before_after.csv', 'chemical_structure_coverage.csv',
    'reaction_coverage_before_after.csv', 'assay_coverage.csv')


def digest(path, algorithm='sha256'):
    with path.open('rb') as stream:
        return file_digest(stream, algorithm).hexdigest()


def read_csv(path, delimiter=','):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def archive_table(archive, name, delimiter=','):
    return list(csv.DictReader(StringIO(archive.read(name).decode('utf-8-sig')), delimiter=delimiter))


def write_csv(path, rows, fields=None):
    rows = list(rows)
    keys = fields or list(dict.fromkeys(key for row in rows for key in row))
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, keys, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, payload):
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + '\n', encoding='utf-8', newline='\n')


def relative(path):
    return path.relative_to(ROOT).as_posix()


@lru_cache(maxsize=16000)
def compound(smiles):
    if not smiles or not isinstance(smiles, str):
        return None
    with rdBase.BlockLogs():
        molecule = Chem.MolFromSmiles(smiles.strip())
        if molecule is None or not molecule.GetNumAtoms():
            return None
        canonical = Chem.MolToSmiles(molecule, isomericSmiles=True)
        identifier = inchi.MolToInchi(molecule)
        return canonical, identifier, inchi.InchiToInchiKey(identifier) if identifier else ''


def normalized_name(name):
    return ' '.join(unicodedata.normalize('NFKC', name).split())


def chemical_name_key(name):
    # Treat hyphens and inter-word spacing as formatting while retaining all
    # locants, stereochemistry tokens, and punctuation with chemical meaning.
    return normalized_name(name).casefold().replace('-', '').replace(' ', '')


def unique_compounds(pairs):
    candidates = defaultdict(dict)
    for key, raw in pairs:
        if key and (structure := compound(raw)):
            candidates[key][structure[0]] = raw
    return {key: next(iter(entries.values())) for key, entries in candidates.items() if len(entries) == 1}


def rhea_named_compounds(excluded):
    directory = ROOT / 'data/drfp_expansion'
    names_path = directory / 'rhea-reactions.tsv'
    structure_path = directory / 'rhea-chebi-smiles.tsv'
    for path in (names_path, structure_path):
        source = json.loads(path.with_suffix(path.suffix + '.meta.json').read_text(encoding='utf-8'))
        if digest(path) != source['sha256']:
            raise ValueError(f'ChEBI name lookup snapshot failed verification: {path.name}')
    structures = {}
    with structure_path.open(encoding='utf-8', newline='') as handle:
        structures.update(csv.reader(handle, delimiter='\t'))
    identifiers = defaultdict(set)
    excluded = {chemical_name_key(name) for name in excluded}
    for row in read_csv(names_path, '\t'):
        ids, names = row['ChEBI identifier'].split(';'), row['ChEBI name'].split(';')
        if len(ids) != len(names):
            continue
        for name, identifier in zip(names, ids, strict=True):
            key = chemical_name_key(name)
            if key and key not in excluded:
                identifiers[key].add(identifier)
    return {key: (structures[identifier], f'Rhea/ChEBI frozen name and structure tables ({identifier})')
            for key, values in identifiers.items() if len(values) == 1 and (identifier := next(iter(values))) in structures}


def halos_compounds(archive):
    prefix = 'A11_HaloS/experiment/'
    data = archive_table(archive, prefix + 'data.csv')
    detailed = {item['index']: item for item in archive_table(archive, prefix + 'detailed_datas.csv')}
    names = archive_table(archive, prefix + 'id.csv')
    reactions = archive_table(archive, prefix + 'reactions.csv')
    substrates = {entry['substrates'] for entry in archive_table(archive, prefix + 'substrates.csv')}
    enzymes = archive_table(archive, prefix + 'enzymes.csv')
    rows = []
    disputed = set()
    for numeric, identifiers in zip(data, names, strict=True):
        descriptive = detailed[numeric['structure_index']]
        name = descriptive['reaction']
        if (identifiers['reaction'] != name or identifiers['enzyme'] != descriptive['enzyme']
                or numeric['label'] != descriptive['label']
                or enzymes[int(numeric['enzyme'])]['uniprots'] != descriptive['enzyme']):
            disputed.update((name, identifiers['reaction']))
            continue
        substrate = reactions[int(numeric['reaction'])]['substrates']
        if substrate not in substrates:
            raise ValueError('HaloS substrate absent from author substrate table')
        rows.append((name, substrate))
    return unique_compounds((key, raw) for key, raw in rows if key not in disputed)


def mappings(archive):
    a02 = 'A02_Phosphatase/raw/smiles.dat'
    pairs = [(normalized_name(name), structure) for line in archive.read(a02).decode('utf-8-sig').splitlines()
             if line.strip() for name, structure in [line.split('\t')]]
    phosphatase = unique_compounds(pairs)
    a02_fallback = rhea_named_compounds({name for name, _ in pairs})
    a13_base = 'A13_IRED_RedAm/mendeley_v2/'
    ired = {}
    for role, prefix, filename in [('carbonyl', 'c', 'carbonyl_properties_PCA.csv'),
                                    ('amine', 'a', 'amines_properties_PCA.csv')]:
        path = a13_base + filename
        ired[role] = (path, unique_compounds((prefix + r['ID'].removeprefix(prefix), r['SMILES'])
                     for r in archive_table(archive, path, ';')))
    a15 = ARCHIVES / 'OpenADMET/inhibition.tsv'
    if digest(a15, 'md5') != OPENADMET_MD5:
        raise ValueError('OpenADMET inhibition table differs from publisher checksum')
    admet = unique_compounds((r['ocnt_batch'], r['standardized_smiles']) for r in read_csv(a15, '\t'))
    sources = {'A02': (a02, phosphatase), 'A11': ('A11_HaloS/experiment/data.csv + detailed_datas.csv + id.csv + reactions.csv + substrates.csv', halos_compounds(archive)),
               'A15': (relative(a15), admet)}
    return sources, ired, a02_fallback


@lru_cache(maxsize=8000)
def reaction_quality(raw):
    parts = raw.split('>')
    if len(parts) != 3 or not parts[0] or not parts[2]:
        return None, 'missing_reactant_or_product'
    parsed = [compound(side) if side else ('', '', '') for side in parts]
    if not all(parsed):
        return None, 'rdkit_parse_failed'
    canonical = '>'.join(side[0] for side in parsed)
    if parsed[0][0] == parsed[2][0]:
        return None, 'unchanged_reactants_and_products'

    def inventory(smiles):
        atoms = Chem.AddHs(Chem.MolFromSmiles(smiles)).GetAtoms()
        counts = Counter((atom.GetAtomicNum(), atom.GetIsotope()) for atom in atoms)
        return counts, sum(atom.GetFormalCharge() for atom in atoms)

    valid = inventory(parsed[0][0]) == inventory(parsed[2][0])
    return canonical, 'element_and_charge_balanced' if valid else 'element_or_charge_imbalance'


def reaction_reason(dataset):
    return {
        'A05': 'assay endpoint does not uniquely resolve product structure and site',
        'A06': 'assay endpoint does not uniquely resolve product structure and site',
        'A09': 'complete reaction and product attachment site not verified',
        'A10': 'complete reaction and product attachment site not verified',
        'A11': 'index encodings do not certify products of measured pairs',
        'A12': 'mass-shift or transformation class does not uniquely specify product',
        'A13': 'source screen does not establish complete, stereospecified products',
        'A14': 'author substrate classification; structure of metabolic product unverified',
        'A15': 'compound depletion only; product identity unmeasured',
        'B01': 'raw assay designation; complete reaction not source-confirmed per observation',
    }.get(dataset, 'complete reaction with documented products and stoichiometry unavailable')


def sequence_reason(dataset):
    return {
        'A12': 'source panel accession available for some records; exact assayed sequence and construct unverified',
        'A13': 'ID absent from author sequence table; supplementary figures lack actual sequence',
        'A14': 'compiled isoform class; exact original construct and some source conditions unresolved',
        'A15': 'isoform field alone does not establish assayed sequence or construct',
        'B03': 'complete measured construct sequence not reported for this record',
        'B04': 'complete experimental variant sequence not reported for this record',
    }.get(dataset, 'no exact experimental protein sequence in normalized inputs')


def sides_for_compounds(dataset, raw):
    # These original industrial assay records list one organic substrate followed by solvent.
    left, _, right = raw.split('>')
    if dataset not in {'A00', 'A01', 'A02', 'A03', 'B01', 'B04'}:
        return None, right
    return left.split('.')[0] if dataset in {'A00', 'A01', 'A02', 'B01'} else None, right


def attach_structures(row, sources, ired, a02_fallback, reaction_raw, structure_mapping):
    dataset, identifier = row['dataset_id'], row['substrate_id'] or ''
    original = row['substrate_smiles']
    mapping = sources.get(dataset)
    key = normalized_name(identifier) if dataset == 'A02' else identifier
    source = row['source_file']
    supplied = original
    parts = []
    if mapping and not compound(supplied) and key in mapping[1]:
        source, supplied = mapping[0], mapping[1][key]
    if dataset == 'A02' and not compound(supplied) and (fallback := a02_fallback.get(chemical_name_key(key))):
        supplied, source = fallback
    if dataset == 'A13':
        partner_ids = identifier.split('+')
        for role, partner in zip(('carbonyl', 'amine'), partner_ids):
            reference, index = ired[role]
            if raw := index.get(partner):
                parts.append((role, partner, raw, reference))
        if len(parts) == 2:
            supplied = '.'.join(part[2] for part in parts)
            source = ' + '.join(part[3] for part in parts)
    product = row.get('product_smiles')
    product_source = row['source_file']
    if reaction_raw and reaction_raw.count('>') == 2:
        substrate_from_reaction, product_from_reaction = sides_for_compounds(dataset, reaction_raw)
        if not compound(supplied) and substrate_from_reaction:
            supplied, source = substrate_from_reaction, 'source reaction record'
        if not product:
            product, product_source = product_from_reaction, 'source reaction record'
    for role, compound_id, raw, reference in [('substrate', identifier, supplied, source),
            ('product', identifier, product, product_source), *parts]:
        if chemical := compound(raw):
            canonical, identifier_inchi, key_inchi = chemical
            mapping_key = (dataset, role, compound_id, raw, reference)
            entry = structure_mapping.setdefault(mapping_key, {'dataset_id': dataset, 'role': role,
                'compound_id': compound_id, 'raw_smiles': raw, 'standardized_smiles': canonical,
                'inchi': identifier_inchi, 'inchikey': key_inchi, 'source': reference, 'assay_rows': 0})
            entry['assay_rows'] += 1
    return supplied, product


def provenance_row(row):
    return {'dataset_id': row['dataset_id'], 'assay_id': row['assay_id'], 'experiment_id': row['experiment_id'],
            'source_file': row['source_file'], 'source_record': row['source_record']}


def historical_chemistry(archive_hash):
    """Use the exact substrate/sequence crosswalks of independently verified original assays."""
    from enzyme_miner.drfp_catalogue import DEFAULT, read_catalogue
    from rdkit.Chem.MolStandardize import rdMolStandardize

    uncharge = rdMolStandardize.Uncharger()
    li_dir = PAST / 'fixed_a03_li'
    ppest_dir = PAST / 'fixed_b01_ppest'
    li = json.loads((li_dir / 'input_receipt.json').read_text(encoding='utf-8'))
    ppest = json.loads((ppest_dir / 'input_receipt.json').read_text(encoding='utf-8'))
    if li['test_archive_sha256'] != archive_hash or ppest['test_archive_sha256'] != archive_hash:
        raise ValueError('Historical chemistry was verified against a different assay archive')
    if li['catalogue_sha256'] != digest(DEFAULT):
        raise ValueError('Li transamination chemistry differs from the verified Rhea release')
    rhea_ids = {entry['rhea'] for entry in li['assays'].values()}
    catalogue = {row['rhea']: row for row in read_catalogue(DEFAULT)['reactions'] if row['rhea'] in rhea_ids}
    roster = defaultdict(set)
    for item in read_csv(li_dir / 'source_assays.csv'):
        roster[item['assay_id']].add(item['sequence_sha256'])
    li_map = {}
    conditions = {'Ala': 'C[C@H](N)C(=O)O', 'Asp': 'N[C@@H](CC(=O)O)C(=O)O',
                  'Val': 'CC(C)[C@H](N)C(=O)O'}
    for assay, description in li['assays'].items():
        entry = catalogue[description['rhea']]
        donor = Chem.MolToSmiles(uncharge.uncharge(Chem.MolFromSmiles(conditions[description['substrate']])))
        li_map[donor] = (entry['reaction_smiles'], description['rhea'], '|'.join(description['ec']), roster[assay])
    ppest_map = {f'pNP {short}': ppest['native_quantitative_assays'][f'pnp_{short}_hydrolysis']['reaction_smiles']
                 for short in ('acetate', 'butyrate', 'octanoate')}
    return li_map, ppest_map, uncharge


def related_reaction(row, esterase, historical):
    if raw := row.get('reaction_smiles'):
        return raw, 'source_directed_reaction'
    # The original Esterase workbook uses one substrate structure and condition per S3 row.
    group = (row['source_file'], str(row['source_record']).rsplit('/', 1)[0], row['substrate_smiles'])
    if row['dataset_id'] == 'A01' and group in esterase:
        return esterase[group], 'same_original_assay_row_and_substrate'
    li_map, ppest, uncharge = historical
    if row['dataset_id'] == 'A03' and (structure := compound(row['substrate_smiles'])):
        donor = Chem.MolToSmiles(uncharge.uncharge(Chem.MolFromSmiles(structure[0])))
        if donor in li_map:
            reaction, rhea, ec, roster = li_map[donor]
            if row['sequence_sha256'] in roster:
                row['rhea'], row['ec'] = rhea, ec
                return reaction, 'Li author assay substrate and sequence matched to frozen Rhea; product measured indirectly'
    if row['dataset_id'] == 'B01' and (reaction := ppest.get(row['assay_id'])):
        return reaction, 'source-confirmed PpEST colorimetric hydrolysis reaction'
    # Paired structures without stoichiometry are retained as chemical evidence only.
    return None, 'unresolved'


def standardize(output):
    observations = AUDIT / 'observations.jsonl'
    receipt = json.loads((AUDIT / 'benchmark_eligibility_receipt.json').read_text(encoding='utf-8'))
    if digest(observations) != receipt['observations_sha256']:
        raise ValueError('Original normalized observations do not match their receipt')
    overlay_path = AUDIT / 'yang_acceptor_label_overlay.csv'
    if digest(overlay_path) != receipt['acceptor_label_overlay_sha256']:
        raise ValueError('Original A10 author-label crosswalk does not match its receipt')
    overlay = {row['experiment_id']: row for row in read_csv(overlay_path)}
    original_archive = json.loads((AUDIT / 'archive_receipt.json').read_text(encoding='utf-8'))
    archive_hash = digest(ASSAYS)
    if archive_hash not in original_archive.values():
        raise ValueError('Source test archive does not match the audited snapshot')
    historical = historical_chemistry(archive_hash)
    with ZipFile(ASSAYS) as archive:
        sources, ired, a02_fallback = mappings(archive)
    sequences, structures, reactions, missing, groups = {}, {}, {}, Counter(), defaultdict(Counter)
    coverage = defaultdict(Counter)
    original_a01 = defaultdict(set)
    with observations.open(encoding='utf-8') as handle:
        for line in handle:
            row = json.loads(line)
            if row['dataset_id'] == 'A01' and row.get('reaction_smiles'):
                group = (row['source_file'], str(row['source_record']).rsplit('/', 1)[0], row['substrate_smiles'])
                original_a01[group].add(row['reaction_smiles'])
    esterase = {key: next(iter(values)) for key, values in original_a01.items() if len(values) == 1}
    assay_fields = ['dataset_id', 'assay_id', 'experiment_id', 'source_file', 'source_record', 'enzyme_id',
        'accession', 'sequence_sha256', 'substrate_id', 'substrate_smiles', 'product_smiles', 'reaction_id',
        'status', 'prior_status', 'proposed_source_flag', 'measurement', 'units', 'raw_label', 'label_rule',
        'source_url', 'ph', 'temperature_c', 'enzyme_form', 'mutation', 'structured_source_record']
    with observations.open(encoding='utf-8') as source, (output / 'standardized_assays.csv').open('w', encoding='utf-8', newline='') as dest:
        writer = csv.DictWriter(dest, assay_fields, lineterminator='\n')
        writer.writeheader()
        for line in source:
            row = json.loads(line)
            dataset = row['dataset_id']
            count, task = coverage[dataset], groups[dataset, row['assay_id']]
            count['observations'] += 1
            task['observations'] += 1
            seq, seq_hash = row['sequence'], row['sequence_sha256']
            if seq:
                if sha256(seq.encode('ascii')).hexdigest() != seq_hash:
                    raise ValueError(f"Sequence hash mismatch for {row['experiment_id']}")
                key = (dataset, row['enzyme_id'], seq_hash)
                sequence = sequences.setdefault(key, {'dataset_id': dataset, 'enzyme_id': row['enzyme_id'],
                    'accession': row.get('accession'), 'source_file': row['source_file'], 'source_url': row['source_url'],
                    'species': row.get('species'), 'family': row.get('family'), 'sequence_sha256': seq_hash,
                    'length': len(seq), 'sequence': seq, 'enzyme_form': row.get('enzyme_form'),
                    'mutation': row.get('mutation'), 'assay_rows': 0, 'source_identity': 'exact_in_source_panel'})
                sequence['assay_rows'] += 1
            else:
                missing[dataset, 'sequence', row['enzyme_id'], row.get('accession') or '', row['source_file'], sequence_reason(dataset)] += 1
            raw, construction = related_reaction(row, esterase, historical)
            canonical, qc = reaction_quality(raw) if raw else (None, 'source_reaction_unresolved')
            supplied, product = attach_structures(row, sources, ired, a02_fallback, raw, structures)
            original_substrate, original_product = compound(row['substrate_smiles']), compound(row.get('product_smiles'))
            old_reaction = row.get('reaction_smiles')
            if old_reaction and old_reaction.count('>') == 2:
                baseline_substrate, baseline_product = sides_for_compounds(dataset, old_reaction)
                original_substrate = original_substrate or compound(baseline_substrate)
                original_product = original_product or compound(baseline_product)
            substrate, product_structure = compound(supplied), compound(product)
            valid_reaction = canonical and qc == 'element_and_charge_balanced'
            reaction_id = ''
            if valid_reaction:
                reaction_id = sha256(canonical.encode()).hexdigest()
                key = (dataset, row['assay_id'], reaction_id, row.get('rhea'), row.get('ec'))
                reaction = reactions.setdefault(key, {'dataset_id': dataset, 'assay_id': row['assay_id'], 'reaction_id': reaction_id,
                    'reactants_smiles': canonical.split('>')[0], 'product_smiles': canonical.split('>')[2],
                    'reaction_smiles': canonical, 'raw_reaction_smiles': raw, 'rhea': row.get('rhea'), 'ec': row.get('ec'),
                    'direction': 'as_reported', 'construction': construction, 'quality': qc,
                    'reaction_center_validation': 'source_as_reported; atom mapping not independently validated',
                    'literature': row.get('literature'), 'source_file': row['source_file'], 'source_url': row['source_url'], 'assay_rows': 0})
                reaction['assay_rows'] += 1
            else:
                missing[dataset, 'reaction', row['assay_id'], row['substrate_id'], row['source_file'], qc if raw else reaction_reason(dataset)] += 1
            for role, value in [('substrate', substrate), ('product', product_structure)]:
                if not value:
                    missing[dataset, role, row['substrate_id'], row['assay_id'], row['source_file'],
                            'no unique source compound structure' if role == 'substrate' else reaction_reason(dataset)] += 1
            prior = row['status']
            status, label_rule = prior, row['label_rule']
            if amendment := overlay.get(row['experiment_id']):
                if amendment['sequence_sha256'] != seq_hash or amendment['previous_status'] != prior:
                    raise ValueError('A10 original author label crosswalk disagrees with source record')
                status = amendment['status']
                label_rule += '; verified original assay crosswalk ' + amendment['mapping']
            if status == 'proposed':
                status = 'ambiguous'
            for name, present in [('sequence_before', seq), ('sequence_after', seq), ('substrate_before', original_substrate),
                ('substrate_after', substrate), ('product_before', original_product), ('product_after', product_structure),
                ('reaction_before', row.get('reaction_smiles')), ('reaction_after', valid_reaction)]:
                count[name] += bool(present)
                task[name] += bool(present)
            count[status] += 1
            task[status] += 1
            values = {key: row.get(key) for key in assay_fields}
            values.update(provenance_row(row), status=status, prior_status=prior, label_rule=label_rule,
                          proposed_source_flag=prior == 'proposed', reaction_id=reaction_id,
                          substrate_smiles=substrate[0] if substrate else '', product_smiles=product_structure[0] if product_structure else '',
                          structured_source_record=line.strip())
            writer.writerow(values)

    write_csv(output / 'sequence_mapping.csv', sequences.values())
    write_csv(output / 'chemical_structure_mapping.csv', structures.values())
    for role in ('substrate', 'product'):
        write_csv(output / f'{role}_mapping.csv', (r for r in structures.values() if r['role'] == role))
    write_csv(output / 'reaction_mapping.csv', reactions.values())
    with (output / 'standardized_reactions.jsonl').open('w', encoding='utf-8', newline='\n') as handle:
        for record in reactions.values():
            handle.write(json.dumps(record, ensure_ascii=False) + '\n')
    unresolved = [dict(zip(('dataset_id', 'kind', 'id', 'related_id', 'source_file', 'reason', 'assay_rows'), (*key, n)))
                  for key, n in missing.items()]
    write_csv(output / 'unresolved_records.csv', unresolved)
    for title, roles in [('sequences', {'sequence'}), ('compounds', {'substrate', 'product'}), ('reactions', {'reaction'})]:
        write_csv(output / f'unresolved_{title}.csv', (row for row in unresolved if row['kind'] in roles))
    cols = ('sequence', 'substrate', 'product', 'reaction')
    summary = [dict(dataset_id=dataset, observations=coverage[dataset]['observations'],
        **{name: coverage[dataset][name] for name in [*(f'{kind}_{t}' for kind in cols for t in ('before', 'after')),
            'detected', 'not_detected', 'unmeasured', 'ambiguous', 'invalid']}) for dataset in DATASETS]
    write_csv(output / 'data_coverage_before_after.csv', summary)
    for filename, cols in [('sequence_coverage_before_after.csv', ('sequence',)),
                           ('chemical_structure_coverage.csv', ('substrate', 'product')),
                           ('reaction_coverage_before_after.csv', ('reaction',))]:
        write_csv(output / filename, (dict(dataset_id=r['dataset_id'], observations=r['observations'],
                  **{f'{kind}_{t}': r[f'{kind}_{t}'] for kind in cols for t in ('before', 'after')}) for r in summary))
    task_rows = [dict(dataset_id=dataset, assay_id=assay, **count) for (dataset, assay), count in groups.items()]
    write_csv(output / 'assay_coverage.csv', task_rows)
    if sum(r['observations'] for r in summary) != receipt['normalized_observation_rows']:
        raise ValueError('Observation count changed during standardization')
    persisted = {'archive_sha256': archive_hash,
        'baseline_observations_sha256': digest(observations), 'openadmet_structure_table_sha256': digest(ARCHIVES / 'OpenADMET/inhibition.tsv'),
        'rhea_named_compound_inputs': {name: digest(ROOT / 'data/drfp_expansion' / name)
                                       for name in ('rhea-reactions.tsv', 'rhea-chebi-smiles.tsv')},
        'a10_overlay_sha256': digest(overlay_path), 'rdkit_version': rdBase.rdkitVersion,
        'normalized_observations': receipt['normalized_observation_rows'], 'protein_mappings': len(sequences),
        'compound_mappings': len(structures), 'reaction_mappings': len(reactions),
        'outputs': {filename: digest(output / filename) for filename in STANDARDIZED_FILES}}
    write_json(output / 'data_standardization_receipt.json', persisted)
    print(json.dumps({key: val for key, val in persisted.items() if key != 'outputs'}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    standardize(args.output)


if __name__ == '__main__':
    main()
