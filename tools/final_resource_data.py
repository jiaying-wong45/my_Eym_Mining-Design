"""Prepare provenance-linked assay inputs from the verified historical release."""

from collections import Counter, defaultdict
import csv
import json
from io import TextIOWrapper
from hashlib import sha256
from pathlib import Path
import re
import shutil
from urllib.parse import urlencode
from zipfile import ZipFile

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

from tools.benchmark_data_completion import (
    ASSAYS, DATASETS, OUTPUT as PREVIOUS, ROOT, compound, digest, read_csv, reaction_quality, write_csv, write_json,
)
from tools.final_resource_a02 import reconcile_a02
from tools.final_resource_catnip_references import RECEIPT as CATNIP_REFERENCE_RECEIPT, verified_references
from tools.final_resource_enzengdb import recover_trpb_reaction, verified_trpb_rows
from tools.final_resource_esterase import check_activity_row, original_activity_rows
from tools.final_resource_ired_references import RECEIPT as IRED_REFERENCE_RECEIPT, verified_references as verified_ired_references
from tools.final_resource_nitrilase import reconcile_ordinal_readouts
from tools.final_resource_olea import RECEIPT as OLEA_RECEIPT
from tools.final_resource_ppest import verify_ppest_release


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE_CHECKS = OUTPUT / 'source_checks'
DLS_COA_RECEIPT = SOURCE_CHECKS / 'A15_DLS_CoA_verification.json'
STATUS = {'detected', 'not_detected', 'unmeasured', 'proposed', 'ambiguous', 'invalid'}
REFERENCE_FIELDS = ('reference_accession', 'reference_sequence_version', 'reference_sequence_sha256', 'reference_length',
                    'reference_status', 'reference_source')
PUBLISHED_HYDROLYSES = {
    'p-nitrophenol acetate', 'p-nitrophenyl acetate', 'p-nitrophenyl butyrate', 'p-nitrophenyl caprylate',
    'p-nitrophenyl octanoate', 'p-nitrophenyl decanoate', 'p-nitrophenyl dodecanoate', 'p-nitrophenyl palmitate',
    'p-nitrophenyl beta-d-glucopyranoside', 'p-nitrophenyl beta-d-xylopyranoside',
    '4-methylumbelliferyl oleate', '4-methylumbelliferyl butyrate',
}
ESTER_ACIDS = {'propionate': 3, 'butyrate': 4, 'hexanoate': 6, 'octanoate': 8,
               'decanoate': 10, 'dodecanoate': 12, 'myristate': 14}
ESTER_ALCOHOLS = {'methyl': 1, 'ethyl': 2, 'propyl': 3}
SOURCE_PROTOCOL = ('https://github.com/OpenADMET/Octant_CYP_blog_post/blob/'
                   '58b3d6a63d25b18bee0b68af07cf1a5b30e6cf0d/protocols/cyp_reactivity_assay.md')
CYP_REFERENCE_IDS = {'CYP3A4': 'P08684', 'CYP2A6': 'P11509', 'CYP2C9': 'P11712', 'CYP2C8': 'P10632',
                     'CYP2B6': 'P20813', 'CYP2D6': 'P10635', 'CYP1A2': 'P05177', 'CYP2C19': 'P33261',
                     'CYP2E1': 'P05181', 'CYP2J2': 'P51589'}
CYP_REFERENCE_QUERY = 'https://rest.uniprot.org/uniprotkb/search?' + urlencode({
    'query': '(' + ' OR '.join(f'accession:{accession}' for accession in CYP_REFERENCE_IDS.values()) + ')',
    'format': 'tsv', 'fields': 'accession,gene_primary,organism_id,reviewed,length,sequence_version,sequence',
})


def protein_lots():
    path = SOURCE_CHECKS / 'cyp_reactivity_assay.md'
    if not path.is_file():
        return {}
    entries = re.findall(r'^- (CYP3A4|CYP2J2): Cat\. (\d+), Lot (\d+)\s*$', path.read_text(encoding='utf-8'), re.M)
    if len(entries) != 2 or len({entry[0] for entry in entries}) != 2:
        raise ValueError('OpenADMET manufacturer identifiers are ambiguous')
    return {key: (catalogue, lot) for key, catalogue, lot in entries}


def verified_lot_certificates(lots):
    if not DLS_COA_RECEIPT.is_file():
        return {}
    receipt = json.loads(DLS_COA_RECEIPT.read_bytes())
    documents = receipt['records']
    if documents.keys() != lots.keys() or receipt['exact_experimental_sequence_confirmed'] != 0:
        raise ValueError('A15 supplier certificate inventory differs from the assay protocol')
    for isoform, certificate in documents.items():
        key = (certificate['product_number'], certificate['lot_number'])
        path = ROOT / certificate['local_path']
        if (key != lots[isoform] or certificate['isoform'] != isoform or certificate['lot_specific_construct_sequence_reported']
                or certificate['pdf_pages'] != certificate['pages_visually_reviewed']
                or path.stat().st_size != certificate['bytes'] or digest(path) != certificate['sha256']):
            raise ValueError(f'A15 certificate is incompatible with the verified supplier evidence: {isoform}')
    return documents


def repair_published_hydrolysis(record):
    """Restore the format of reported compounds for the vetted hydrolysis panel."""
    if (record.get('substrate_id', '').casefold() not in PUBLISHED_HYDROLYSES
            or not (record.get('ec') or '').startswith(('3.1.1.', '3.2.1.'))):
        return None
    substrate, product = record.get('substrate_smiles'), record.get('product_smiles')
    if not substrate or not product or ' | ' not in product:
        return None
    parts = [part.strip() for part in product.split(' | ')]
    if len(parts) != 2 or not all(compound(part) for part in parts):
        return None
    directed = substrate + '.O>>' + '.'.join(parts)
    canonical, quality = reaction_quality(directed)
    if quality != 'element_and_charge_balanced':
        return None
    return {'reaction_id': sha256(canonical.encode()).hexdigest(), 'reaction_smiles': canonical,
            'reactants_smiles': canonical.split('>>')[0], 'product_smiles': canonical.split('>>')[1],
            'raw_reaction_smiles': f'{substrate}>>{product}', 'quality': quality,
            'construction': 'author products, original multi-product delimiter restored, hydrolysis water balanced',
            'reaction_center_validation': 'author product identities and conservation; water inferred; no atom mapping'}


def esterase_reference_reaction(record):
    """Assign neutral-molecule target reactions for defined simple food esters."""
    name = record.get('substrate_id', '').strip().casefold().split()
    if len(name) != 2 or name[0] not in ESTER_ALCOHOLS or name[1] not in ESTER_ACIDS:
        return None
    alcohol = 'C' * ESTER_ALCOHOLS[name[0]]
    acid = 'C' * ESTER_ACIDS[name[1]] + '(=O)O'
    expected_ester = acid + alcohol
    actual = compound(record.get('substrate_smiles'))
    if not actual or actual[0] != compound(expected_ester)[0]:
        return None
    canonical, quality = reaction_quality(f'{actual[0]}.O>>{acid}.{alcohol}O')
    if quality != 'element_and_charge_balanced':
        raise ValueError('Expected conservative ester hydrolysis is not balanced')
    return {'reaction_id': sha256(canonical.encode()).hexdigest(), 'reaction_smiles': canonical,
            'reactants_smiles': canonical.split('>>')[0], 'product_smiles': canonical.split('>>')[1],
            'raw_reaction_smiles': '', 'quality': quality,
            'construction': 'rule-derived simple ester hydrolysis target; original assay uses pH indicator',
            'reaction_center_validation': 'exact source substrate and balanced chemistry; products not confirmed by the assay',
            'rule_reference': 'https://iubmb.qmul.ac.uk/enzyme/EC3/1/1/1.html'}


def endpoint(dataset, record):
    if dataset == 'A15':
        return 'compound_depletion_percent_remaining'
    if dataset == 'A14':
        return 'author_substrate_classification'
    if dataset == 'A12':
        return 'observed_or_proposed_reaction'
    source = str(record.get('assay_id') or '').casefold() + ' ' + str(record.get('units') or '').casefold()
    if 'melting' in source or 'thermo' in source or 'residual' in source:
        return 'thermal_endpoint'
    if 'solub' in source:
        return 'solubility'
    if 'selectivity' in source or 'enantio' in source:
        return 'selectivity'
    if 'transformation' in source or 'conversion' in source:
        return 'conversion'
    return 'native_assay_endpoint'


def checked_sources():
    artifact = json.loads((PREVIOUS / 'data_standardization_receipt.json').read_bytes())
    for name, expected in artifact['outputs'].items():
        if digest(PREVIOUS / name) != expected:
            raise ValueError(f'Previous verified data artifact has changed: {name}')
    return artifact


def verify_openadmet_sources():
    """Link the deposited acquisition annotations to the existing well-level observations."""
    directory = SOURCE_CHECKS / 'openadmet_spectra_tables'
    evidence = SOURCE_CHECKS / 'A15_spectra_tables_verification.json'
    if not evidence.is_file() or not all((directory / n).is_file() for n in ('analytes.csv', 'platemap.csv')):
        return {}
    receipt = {r['resource']: r for r in json.loads(evidence.read_bytes())}
    for name in ('analytes.csv', 'platemap.csv'):
        if not receipt[name]['complete_member_crc_verified'] or digest(directory / name) != receipt[name]['sha256']:
            raise ValueError(f'OpenADMET source member differs from its published range receipt: {name}')
    analytes = defaultdict(set)
    wells = defaultdict(set)
    for row in read_csv(directory / 'analytes.csv'):
        if parsed := compound(row['smiles']):
            analytes[row['compound_id']].add(parsed[0])
    for row in read_csv(directory / 'platemap.csv'):
        key = (row['compound_id'], row['enzyme'], row['condition'], row['plate'], row['well'])
        wells[key].add(row['acquisition'])
    facts = defaultdict(lambda: {'well_entries': 0, 'matched_well_acquisition': 0, 'well_structure': set()})
    with ZipFile(ASSAYS) as archive, archive.open('A15_OpenADMET_CYP/reactivity_wells.tsv') as original:
        with TextIOWrapper(original, encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                key = tuple(row[field] for field in ('ocnt_batch', 'enzyme', 'condition', 'plate', 'well'))
                item = facts[key[:2]]
                item['well_entries'] += 1
                item['matched_well_acquisition'] += len(wells.get(key, ())) == 1
                if structure := compound(row['standardized_smiles']):
                    item['well_structure'].add(structure[0])
    comparison = []
    processed = {r['compound_id']: r['standardized_smiles'] for r in read_csv(PREVIOUS / 'chemical_structure_mapping.csv')
                 if r['dataset_id'] == 'A15' and r['role'] == 'substrate'}
    for (compound_id, enzyme), detail in sorted(facts.items()):
        raw = analytes.get(compound_id, set())
        structures = detail.pop('well_structure')
        unequal = bool(structures and raw and raw != structures)
        state = 'identical_author_structure' if len(structures) == 1 and raw == structures else 'structural_representation_requires_review' if unequal else 'missing_unique_structure_crosscheck'
        graph_reason = structure_difference(raw, structures) if unequal else ''
        comparison.append({'compound_id': compound_id, 'enzyme': enzyme, 'canonical_structures_in_deposit': len(raw),
            'canonical_structures_in_author_wells': len(structures), 'join_status': state, 'structure_difference_type': graph_reason,
            'previous_inhibition_crosswalk_agrees_with_author_well': len(structures) == 1 and processed.get(compound_id) in structures,
            **detail})
    write_csv(OUTPUT / 'a15_well_and_structure_crosscheck.csv', comparison)
    return {'a15_official_well_rows': sum(row['well_entries'] for row in comparison),
            'a15_wells_linked_to_acquisition': sum(row['matched_well_acquisition'] for row in comparison),
            'a15_pair_structure_agreements': sum(row['join_status'] == 'identical_author_structure' for row in comparison),
            'a15_pair_structure_disagreements': sum(row['join_status'] == 'structural_representation_requires_review' for row in comparison),
            'a15_independent_well_agreement_with_previous_crosswalk': sum(row['previous_inhibition_crosswalk_agrees_with_author_well'] for row in comparison),
            'a15_disagreement_classes': dict(Counter(row['structure_difference_type'] for row in comparison if row['structure_difference_type']))}


def structure_difference(left, right):
    if len(left) != 1 or len(right) != 1:
        return 'multiple_source_representations'
    first, second = (Chem.MolFromSmiles(next(iter(items))) for items in (left, right))
    uncharge = rdMolStandardize.Uncharger()
    if Chem.MolToSmiles(uncharge.uncharge(rdMolStandardize.FragmentParent(first))) == Chem.MolToSmiles(uncharge.uncharge(rdMolStandardize.FragmentParent(second))):
        return 'salt_or_protonation_representation'
    Chem.RemoveStereochemistry(first)
    Chem.RemoveStereochemistry(second)
    if Chem.MolToSmiles(first) == Chem.MolToSmiles(second):
        return 'stereochemistry_representation'
    return 'different_connectivity_or_combined_structure_changes'


def write_native_inputs(reactions):
    from enzyme_miner.mining_similarity import normalized_reaction

    validated = {'A00', 'A01', 'A02', 'A03', 'B01', 'B04'}
    prepared = []
    for dataset in sorted(validated):
        directory = OUTPUT / 'model_inputs' / dataset
        directory.mkdir(parents=True, exist_ok=True)
        records = [r for r in reactions if r['dataset_id'] == dataset]
        distinct = {r['reaction_id']: r for r in records}
        queries = []
        for key, row in sorted(distinct.items()):
            try:
                smiles, features = normalized_reaction(row['reaction_smiles'])
            except ValueError:
                continue
            queries.append({'id': key, 'reaction_smiles': smiles})
            prepared.append({'dataset_id': dataset, 'reaction_id': key, 'assay_id': row['assay_id'],
                'DRFP_feature_length': len(features['drfp']), 'rhea': row.get('rhea'), 'ec': row.get('ec'),
                'ezhit_input_file': (directory / 'reaction_queries.json').relative_to(ROOT).as_posix(),
                'input_check': 'normalized_reaction_and_native_fingerprint_executed',
                'prediction_executed': False, 'labels_used_for_query_construction': False})
        write_json(directory / 'reaction_queries.json', queries)
        write_csv(directory / 'annotation_queries.csv', [{'id': r['reaction_id'], 'rhea': r.get('rhea'), 'ec': r.get('ec')}
                   for r in distinct.values() if r.get('rhea') or r.get('ec')], ['id', 'rhea', 'ec'])
    write_csv(OUTPUT / 'model_input_validation.csv', prepared)
    return prepared


def get_cyp_references():
    path = SOURCE_CHECKS / 'A14_cyp_reference_current.tsv'
    if not path.is_file():
        return {}
    references = {}
    with path.open(encoding='utf-8', newline='') as stream:
        for row in csv.DictReader(stream, delimiter='\t'):
            gene, sequence = row['Gene Names (primary)'], row['Sequence']
            if (gene in references or row['Entry'] != CYP_REFERENCE_IDS.get(gene) or row['Organism (ID)'] != '9606'
                    or row['Reviewed'] != 'reviewed' or len(sequence) != int(row['Length'])
                    or re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+', sequence) is None):
                raise ValueError(f'Unexpected human CYP reference record: {gene}')
            references[gene] = {'reference_accession': row['Entry'], 'reference_sequence_version': int(row['Sequence version']),
                'reference_sequence_sha256': sha256(sequence.encode('ascii')).hexdigest(), 'reference_length': len(sequence),
                'reference_status': 'reviewed human UniProt canonical reference only',
                'reference_source': f"https://www.uniprot.org/uniprotkb/{row['Entry']}/entry"}
    if references.keys() != CYP_REFERENCE_IDS.keys():
        raise ValueError('Requested human CYP canonical reference set is incomplete')
    return references


def additional_sequence_evidence(row, lot_data, lot_certificates, ired_identities, cyp_references, catnip_constructs):
    dataset, enzyme = row['dataset_id'], row['id']
    reference = cyp_references.get(enzyme if enzyme.startswith('CYP') else f'CYP{enzyme}', {})
    if dataset == 'A15' and enzyme in lot_data:
        catalogue, lot = lot_data[enzyme]
        certificate = lot_certificates.get(enzyme)
        verified = {'lot_certificate': certificate['official_certificate_link'],
                    'lot_certificate_sha256': certificate['sha256'],
                    'lot_identity_validation': 'supplier certificate confirms exact experimental lot, catalogue and coformulation'} if certificate else {}
        return {'exact_source_identity': f'DLS Gentest Supersomes, human {enzyme}, catalogue {catalogue}, lot {lot}',
                'evidence': SOURCE_PROTOCOL,
                'outcome': 'confirmed assay reagent; lot-specific construct sequence not supplied', **reference, **verified}
    if dataset == 'A13' and enzyme in ired_identities:
        identity = ired_identities[enzyme]
        evidence = f"Nature Communications supplementary Table S30, PDF page {identity['appendix_page']}"
        reference = {key: identity[key] for key in REFERENCE_FIELDS if key in identity}
        if reference:
            evidence += ' | ' + IRED_REFERENCE_RECEIPT.name
        return {'exact_source_identity': identity['source_alias_and_organism'],
                'evidence': evidence, **reference,
                'outcome': 'Author assay identity confirmed. The exact assayed sequence remains unverified.'}
    if dataset == 'A12' and enzyme in catnip_constructs:
        record = catnip_constructs[enzyme]
        if row['assay_rows'] != record['assay_rows'] or record['exact_assayed_construct_recovered'] != 'False':
            raise ValueError('Archived CATNIP assay matching disagrees with the unresolved construct audit')
        identity = f"Enzyme Table row {record['panel_row']}, {record['repository']}"
        if record['listed_accession']:
            identity += f" {record['listed_accession']}"
        evidence = 'source_checks/A12_catnip_construct_source_audit.json'
        reference = {key: record[key] for key in REFERENCE_FIELDS if key in record}
        if reference:
            evidence += ' | ' + CATNIP_REFERENCE_RECEIPT.name
        return {'exact_source_identity': identity,
                'evidence': evidence, **reference,
                'outcome': 'Author panel identity verified by enzyme ID. Exact experimental construct remains unverified.'}
    evidence = {'A07': ('a07_original_activity_crosscheck.csv', 'author FASTA identity differs from the frozen curated sequence; historical assay labels remain valid within their published scope'),
                'A12': ('https://pmc.ncbi.nlm.nih.gov/articles/PMC12488478/', 'author Supplementary Table S4 confirms source accession where available; actual experimental sequence not supplied there'),
                'A13': ('https://doi.org/10.17632/jn4sfsrz8x.2', 'author sequence table checked by exact enzyme identifier'),
                'A14': ('https://doi.org/10.3390/molecules26154678', 'human isoform known; source assays do not establish a shared construct')}
    link, outcome = evidence.get(dataset, ('', row['reason']))
    return {'exact_source_identity': '', 'evidence': link, 'outcome': outcome,
            **(reference if dataset == 'A14' else {})}


def audited_catnip_constructs(sequence_gaps):
    receipt = SOURCE_CHECKS / 'A12_catnip_construct_source_audit.json'
    if not receipt.is_file():
        return {}
    checked = json.loads(receipt.read_bytes())
    path = ROOT / checked['crosswalk_path']
    if digest(path) != checked['crosswalk_sha256']:
        raise ValueError('CATNIP panel crosswalk differs from the verified source audit')
    rows = read_csv(path)
    by_id = {row['enzyme_id']: row for row in rows}
    expected = {row['id'] for row in sequence_gaps if row['dataset_id'] == 'A12'}
    if len(by_id) != len(rows) or by_id.keys() != expected:
        raise ValueError('CATNIP panel crosswalk does not cover the frozen A12 identity gap list')
    if references := verified_references():
        audited = read_csv(ROOT / references['reference_crosswalk'])
        if len(audited) != len(by_id) or {row['enzyme_id'] for row in audited} != expected:
            raise ValueError('CATNIP reference evidence does not cover the frozen construct gap list')
        for row in audited:
            original = by_id[row['enzyme_id']]
            if any(original[key] != row[key] for key in original):
                raise ValueError('CATNIP reference lookup changed an original panel identifier')
            original.update(row)
    return by_id


def audited_ired_identities():
    path = SOURCE_CHECKS / 'A13_identity_table_crosswalk.json'
    identities = json.loads(path.read_bytes()) if path.is_file() else {}
    if references := verified_ired_references():
        entries = read_csv(ROOT / references['crosswalk'])
        if len(entries) != len(identities) or {row['panel_id'] for row in entries} != identities.keys():
            raise ValueError('A13 source-reference crosswalk does not cover the original missing panel IDs')
        for entry in entries:
            identity = identities[entry['panel_id']]
            if (entry['source_alias'] != identity['source_alias_and_organism']
                    or int(entry['source_pdf_page']) != identity['appendix_page']
                    or entry['exact_assayed_construct_verified'] != 'False'):
                raise ValueError('A13 literature sequence evidence changed a frozen panel identity')
            identity.update({key: entry[key] for key in REFERENCE_FIELDS})
    return identities


def audit_unresolved_ired_sequences(rows, identities):
    versions_path = SOURCE_CHECKS / 'A13_release_sequences_crosscheck.json'
    if not versions_path.is_file():
        return {}
    member = 'A13_IRED_RedAm/mendeley_v2/IRED_sequences_cavities.csv'
    filename = 'IRED_sequences_cavities.csv'
    with ZipFile(ASSAYS) as archive:
        data = archive.read(member)
    checksum = sha256(data).hexdigest()
    versions = {}
    for source in json.loads(versions_path.read_bytes()):
        entry, = [item for item in source['members'] if item[0] == filename]
        if entry[1:] != [len(data), checksum]:
            raise ValueError('A13 local sequence table differs from a verified author release')
        versions[source['version']] = f"https://doi.org/10.17632/jn4sfsrz8x.{source['version']}"
    records = list(csv.DictReader(data.decode('utf-8-sig').splitlines(), delimiter=';'))
    present = {record['enzyme'].strip() for record in records if record['sequence'].strip()}
    gaps = Counter()
    for row in rows:
        if row['dataset_id'] == 'A13':
            gaps[row['id']] += int(row['assay_rows'])
    if present & gaps.keys() or not gaps.keys() <= identities.keys() or set(versions) != {1, 2}:
        raise ValueError('A13 construct availability differs from the author release and identity receipts')
    result = {'release_dois': versions, 'release_sequence_file_sha256': checksum,
              'source_member': member, 'unique_explicit_sequence_ids': len(present),
              'source_identifiers_audited_but_unresolved': len(gaps), 'assay_observations_affected': sum(gaps.values()),
              'panel_ids': [{'panel_id': key, 'assay_rows': count, 'source_alias': identities[key]['source_alias_and_organism'],
                             'publication_appendix_page': identities[key]['appendix_page'],
                             'exact_id_occurrences_in_versioned_sequence_table': 0}
                            for key, count in sorted(gaps.items())]}
    write_json(OUTPUT / 'a13_construct_sequence_availability.json', result)
    return result


def get_a14_parser_audit():
    path = OUTPUT / 'a14_author_structure_parser_audit.csv'
    if not path.is_file():
        return {}
    normalized = read_csv(path)
    by_id = {row['experiment_id']: row for row in normalized}
    if len(by_id) != len(normalized) or any(row['author_structure_roundtrip'] != 'True' for row in normalized):
        raise ValueError('A14 author-compatible structure parser audit is incomplete or contains duplicate records')
    return by_id


def olea_sequence_conflicts():
    if not OLEA_RECEIPT.is_file():
        return {}
    receipt = json.loads(OLEA_RECEIPT.read_bytes())
    path = ROOT / receipt['assay_crosscheck_path']
    if digest(path) != receipt['assay_crosscheck_sha256']:
        raise ValueError('OleA sequence identity evidence differs from its author-release audit')
    rows = [row for row in read_csv(path) if row['curated_sequence_exactly_matches_author_fasta'] == 'False']
    if len(rows) != receipt['assays_with_different_curated_sequence_from_primary_fasta']:
        raise ValueError('OleA sequence conflict count differs from the author-release audit')
    by_sequence = defaultdict(Counter)
    for row in rows:
        by_sequence[row['curated_sequence_sha256']][row['author_fasta_sequence_sha256']] += 1
    return by_sequence


def run():
    OUTPUT.mkdir(parents=True, exist_ok=True)
    checked = checked_sources()
    lots = protein_lots()
    lot_certificates = verified_lot_certificates(lots)
    cyp_references = get_cyp_references()
    ired_identities = audited_ired_identities()
    sequence_gaps = read_csv(PREVIOUS / 'unresolved_sequences.csv')
    catnip_constructs = audited_catnip_constructs(sequence_gaps)
    ired_availability = audit_unresolved_ired_sequences(sequence_gaps, ired_identities)
    baseline_reactions = read_csv(PREVIOUS / 'reaction_mapping.csv')
    baseline_compounds = read_csv(PREVIOUS / 'chemical_structure_mapping.csv')
    ppest = verify_ppest_release(OUTPUT, baseline_reactions)
    a02_additions = reconcile_a02(OUTPUT, baseline_compounds, structure_difference)
    a04_readouts = reconcile_ordinal_readouts(OUTPUT)
    a01_activity, a01_receipt = original_activity_rows(SOURCE_CHECKS)
    a01_units, a01_statuses = Counter(), defaultdict(Counter)
    a01_corrections = 0
    a07_conflicts = olea_sequence_conflicts()
    a07_observed = Counter()
    trpb_source_rows, trpb_document = verified_trpb_rows(OUTPUT)
    trpb_overlays = []
    a02_repaired_groups = Counter()
    a14_parser_audit = get_a14_parser_audit()
    a14_audited_groups = Counter()
    labels = defaultdict(Counter)
    reactions, added_compounds, coverage = {}, {}, defaultdict(Counter)
    ppest_groups = Counter()
    repaired_missing_products = Counter()
    flags = ('dataset_id', 'assay_id', 'experiment_id', 'source_file', 'source_record', 'status', 'prior_status',
             'raw_label', 'label_rule', 'measurement', 'units', 'ph', 'temperature_c', 'endpoint', 'enzyme_form',
             'mutation', 'source_url', 'sequence_sha256', 'reaction_id', 'known_reagent')
    with (PREVIOUS / 'standardized_assays.csv').open(encoding='utf-8', newline='') as raw, (
            OUTPUT / 'assay_label_audit.csv').open('w', encoding='utf-8', newline='') as result:
        writer = csv.DictWriter(result, flags, lineterminator='\n')
        writer.writeheader()
        for row in csv.DictReader(raw):
            dataset = row['dataset_id']
            stat = row['prior_status'] if row['prior_status'] == 'proposed' else row['status']
            if stat not in STATUS:
                raise ValueError(f'Unexpected assay label {stat}')
            source = json.loads(row['structured_source_record'])
            if source['experiment_id'] != row['experiment_id']:
                raise ValueError('Assay identifier no longer matches source snapshot')
            if dataset == 'A14' and row['experiment_id'] in a14_parser_audit:
                compatibility = a14_parser_audit.pop(row['experiment_id'])
                if (row['substrate_smiles'] or row['source_file'] != compatibility['source_file'] or
                        row['source_record'] != compatibility['source_record']):
                    raise ValueError('A14 parser evidence no longer matches the original missing source record')
                with rdBase.BlockLogs():
                    molecule = Chem.MolFromSmiles(source['substrate_smiles'], sanitize=False)
                    failure = Chem.SanitizeMol(molecule, catchErrors=True) if molecule else None
                if failure != Chem.SanitizeFlags.SANITIZE_PROPERTIES:
                    raise ValueError('A14 modern parser result differs from the recorded valence check')
                a14_audited_groups[row['substrate_id'], row['assay_id'], row['source_file']] += 1
            reaction_id, product_valid = row['reaction_id'], bool(row['product_smiles'])
            source_endpoint = endpoint(dataset, source)
            if dataset == 'B01' and (thermal := ppest.get(row['assay_id'])):
                if reaction_id or row['substrate_smiles'] or product_valid or stat == 'unmeasured':
                    raise ValueError('B01 thermal supplement overlaps or reclassifies an existing observation')
                reaction_id = thermal['reaction_id']
                product_valid = True
                source_endpoint = 'post_thermal_treatment_max_velocity'
                ppest_groups[row['substrate_id'], row['assay_id'], row['source_file']] += 1
            if dataset == 'B04' and row['assay_id'] == 'exp_28' and trpb_source_rows:
                original = trpb_source_rows[int(row['source_record'])]
                repair = recover_trpb_reaction(source, original, trpb_document)
                if repair:
                    reaction_id = repair['reaction_id']
                    trpb_overlays.append({'experiment_id': row['experiment_id'], 'source_record': row['source_record'], **repair})
                    key = (dataset, row['assay_id'], row['substrate_id'], reaction_id, '')
                    entry = reactions.setdefault(key, {**repair, 'dataset_id': dataset, 'assay_id': row['assay_id'],
                        'substrate_id': row['substrate_id'], 'source_file': row['source_file'], 'source_url': row['source_url'],
                        'assay_rows': 0})
                    entry['assay_rows'] += 1
                    if corrected := repair['corrected_substrate_smiles']:
                        canonical, identifier, compound_key = compound(corrected)
                        key = dataset, 'substrate', row['assay_id'], canonical, trpb_document
                        corrected_record = added_compounds.setdefault(key, {'dataset_id': dataset, 'role': 'substrate',
                            'compound_id': row['assay_id'], 'raw_smiles': repair['original_nucleophile_smiles'],
                            'standardized_smiles': canonical, 'inchi': identifier, 'inchikey': compound_key,
                            'source': trpb_document + '#page=13', 'assay_rows': 0})
                        corrected_record['assay_rows'] += 1
            if dataset == 'A01' and not reaction_id and (reference := esterase_reference_reaction(source)):
                reaction_id = reference['reaction_id']
                key = (dataset, row['assay_id'], row['substrate_id'], reaction_id, '')
                entry = reactions.setdefault(key, {**reference, 'dataset_id': dataset, 'assay_id': row['assay_id'],
                    'substrate_id': row['substrate_id'], 'rhea': '', 'ec': '', 'direction': 'rule_hydrolysis',
                    'literature': source.get('literature'), 'source_file': row['source_file'],
                    'source_url': row['source_url'], 'assay_rows': 0})
                entry['assay_rows'] += 1
                coverage[dataset]['rule_derived_reactions'] += 1
            if dataset == 'B03' and (repair := repair_published_hydrolysis(source)):
                reaction_id = repair['reaction_id']
                key = dataset, row['assay_id'], row['substrate_id'], reaction_id, source.get('ec')
                entry = reactions.setdefault(key, {**repair, 'dataset_id': dataset, 'assay_id': row['assay_id'],
                    'substrate_id': row['substrate_id'], 'rhea': '', 'ec': source.get('ec'), 'direction': 'as_reported',
                    'literature': source.get('literature'), 'source_file': row['source_file'],
                    'source_url': row['source_url'], 'assay_rows': 0})
                entry['assay_rows'] += 1
                prod = repair['product_smiles']
                smiles, inchikey_source, inchikey = compound(prod)
                key = dataset, 'product', row['substrate_id'], smiles, row['source_file']
                entry = added_compounds.setdefault(key, {'dataset_id': dataset, 'role': 'product', 'compound_id': row['substrate_id'],
                    'raw_smiles': source['product_smiles'], 'standardized_smiles': smiles, 'inchi': inchikey_source,
                    'inchikey': inchikey, 'source': row['source_file'], 'assay_rows': 0})
                entry['assay_rows'] += 1
                product_valid = True
                if not row['product_smiles']:
                    repaired_missing_products[row['substrate_id'], row['assay_id'], row['source_file']] += 1
            reagent = ' / '.join(lots.get(row['enzyme_id'], ())) if dataset == 'A15' else ''
            out = {name: row.get(name) for name in flags}
            out.update(status=stat, endpoint=source_endpoint, known_reagent=reagent, reaction_id=reaction_id)
            if dataset == 'A01':
                unit = check_activity_row(row, a01_activity)
                a01_corrections += row['units'] != unit
                a01_units[unit] += 1
                a01_statuses[unit][stat] += 1
                out.update(units=unit, enzyme_form='commercial preparation' if unit == 'U/g total protein'
                           else 'whole-cell preparation')
            writer.writerow(out)
            labels[dataset][stat] += 1
            substrate_valid = bool(row['substrate_smiles']) or (dataset == 'B01' and row['assay_id'] in ppest)
            if dataset == 'A02' and not substrate_valid and row['substrate_id'] in a02_additions:
                substrate_valid = True
                a02_repaired_groups[row['substrate_id'], row['assay_id'], row['source_file']] += 1
            counts = coverage[dataset]
            exact_assay_sequence = bool(row['sequence_sha256'])
            if dataset == 'A07' and row['sequence_sha256'] in a07_conflicts:
                exact_assay_sequence = False
                a07_observed[row['sequence_sha256']] += 1
            counts.update(observations=1, exact_assay_sequences=int(exact_assay_sequence),
                          substrate_structures=int(substrate_valid), product_structures=int(product_valid),
                          complete_reactions=int(bool(reaction_id)), exact_reagent=int(bool(reagent)))
    count = sum(sum(states.values()) for states in labels.values())
    if count != checked['normalized_observations']:
        raise ValueError('Historical assay observation count changed')
    if a01_activity:
        raise ValueError('A01 assay audit did not account for every original workbook cell')
    a01_receipt.update(observations=sum(a01_units.values()), observations_by_unit=dict(a01_units),
                       labels_by_unit=a01_statuses, units_corrected=a01_corrections,
                       original_raw_measurements_and_labels_verified=True)
    write_json(OUTPUT / 'a01_esterase_activity_units.json', a01_receipt)
    if a14_parser_audit:
        raise ValueError('A14 parser audit contains record identifiers absent from the normalized baseline')
    for assay, thermal in ppest.items():
        group = (assay, assay, thermal['source_file'])
        if thermal['assay_rows'] != ppest_groups[group]:
            raise ValueError('B01 thermal reaction count differs from the original well records')
        reactions['B01', assay, assay, thermal['reaction_id'], ''] = thermal
        for role, raw_smiles in (('substrate', thermal['substrate_smiles']), ('product', thermal['product_smiles'])):
            smiles, inchi, inchikey = compound(raw_smiles)
            added_compounds['B01', role, assay, smiles, thermal['source_reference']] = {
                'dataset_id': 'B01', 'role': role, 'compound_id': assay, 'raw_smiles': raw_smiles,
                'standardized_smiles': smiles, 'inchi': inchi, 'inchikey': inchikey,
                'source': thermal['source_reference'], 'assay_rows': thermal['assay_rows']}
    if a07_conflicts:
        if a07_observed != {key: sum(author.values()) for key, author in a07_conflicts.items()}:
            raise ValueError('A07 conflict records did not match the frozen assay rows')
        sequences = read_csv(PREVIOUS / 'sequence_mapping.csv')
        for row in sequences:
            if row['dataset_id'] != 'A07' or row['sequence_sha256'] not in a07_conflicts:
                continue
            author, = a07_conflicts[row['sequence_sha256']]
            row['source_identity'] = 'curated_sequence_differs_from_primary_author_fasta'
            sequence_gaps.append({'dataset_id': 'A07', 'kind': 'sequence', 'id': row['enzyme_id'] or row['sequence_sha256'],
                'related_id': author, 'source_file': row['source_file'], 'assay_rows': row['assay_rows'],
                'reason': 'Frozen curator sequence differs from the original author FASTA. Both hashes are retained in a07_original_activity_crosscheck.csv.'})
        write_csv(OUTPUT / 'sequence_mapping.csv', sequences)
    else:
        shutil.copyfile(PREVIOUS / 'sequence_mapping.csv', OUTPUT / 'sequence_mapping.csv')
    write_csv(OUTPUT / 'unresolved_sequences.csv', [{**row, **additional_sequence_evidence(row, lots, lot_certificates, ired_identities,
                                                                                          cyp_references, catnip_constructs)}
                                                     for row in sequence_gaps])
    if cyp_references:
        write_csv(OUTPUT / 'cyp_canonical_references.csv', [{'gene': gene, **fields} for gene, fields in sorted(cyp_references.items())])
    write_csv(OUTPUT / 'chemical_structure_mapping.csv', [*baseline_compounds, *a02_additions.values(), *added_compounds.values()])
    write_csv(OUTPUT / 'reaction_mapping.csv', [*baseline_reactions, *reactions.values()])
    b03 = [row for row in reactions.values() if row['dataset_id'] == 'B03']
    a01 = [row for row in reactions.values() if row['dataset_id'] == 'A01']
    b04 = [row for row in reactions.values() if row['dataset_id'] == 'B04']
    if trpb_overlays:
        write_csv(OUTPUT / 'b04_trpb_reaction_evidence.csv', trpb_overlays)
    if ppest:
        write_csv(OUTPUT / 'b01_thermal_assay_mappings.csv', ppest.values())
    write_csv(OUTPUT / 'new_b03_reaction_mappings.csv', b03)
    write_csv(OUTPUT / 'new_a01_rule_derived_reactions.csv', a01)
    repaired_groups = Counter()
    for key, row in reactions.items():
        repaired_groups[key[0], key[1], key[2], row['source_file']] += row['assay_rows']
    missing_reactions = []
    for row in read_csv(PREVIOUS / 'unresolved_reactions.csv'):
        key = row['dataset_id'], row['id'], row['related_id'], row['source_file']
        if key in repaired_groups and int(row['assay_rows']) >= repaired_groups[key]:
            row['assay_rows'] = int(row['assay_rows']) - repaired_groups.pop(key)
        if int(row['assay_rows']):
            missing_reactions.append(row)
    if repaired_groups:
        raise ValueError('A remapped reaction was not reconciled to the original unresolved group')
    write_csv(OUTPUT / 'unresolved_reactions.csv', missing_reactions)
    missing_compounds = []
    a14_audited = sum(a14_audited_groups.values())
    a02_repaired = sum(a02_repaired_groups.values())
    b01_repaired = sum(ppest_groups.values())
    b01_unresolved_groups = {(role, *key): count for role in ('substrate', 'product') for key, count in ppest_groups.items()}
    if a02_repaired != sum(r['assay_rows'] for r in a02_additions.values()):
        raise ValueError('A02 reconciled assay count differs from the verified substrate mapping')
    for row in read_csv(PREVIOUS / 'unresolved_compounds.csv'):
        key = row['id'], row['related_id'], row['source_file']
        if row['dataset_id'] == 'B01' and (thermal_key := (row['kind'], *key)) in b01_unresolved_groups:
            if int(row['assay_rows']) != b01_unresolved_groups.pop(thermal_key):
                raise ValueError('B01 thermal mapped compounds differ in count from the original unresolved group')
            continue
        if row['dataset_id'] == 'A02' and row['kind'] == 'substrate' and key in a02_repaired_groups:
            if int(row['assay_rows']) != a02_repaired_groups.pop(key):
                raise ValueError('A02 reconciled count differs from the original missing-structure group')
            continue
        if row['dataset_id'] == 'A14' and row['kind'] == 'substrate' and key in a14_audited_groups:
            if int(row['assay_rows']) != a14_audited_groups.pop(key):
                raise ValueError('A14 parser evidence count disagrees with the original missing-structure group')
            row['reason'] = (f'Exact worksheet structure round-trips with RDKit 2022.9.5; RDKit {rdBase.rdkitVersion} '
                             'rejects the original during valence sanitization; retained as native-parser-compatible only')
        if row['dataset_id'] == 'B03' and row['kind'] == 'product' and key in repaired_missing_products:
            row['assay_rows'] = int(row['assay_rows']) - repaired_missing_products.pop(key)
            if row['assay_rows'] < 0:
                raise ValueError('Repaired product count exceeds the original unresolved count')
        if int(row['assay_rows']):
            missing_compounds.append(row)
    if repaired_missing_products:
        raise ValueError('A remapped product was not reconciled to the original unresolved group')
    if a14_audited_groups:
        raise ValueError('A14 audited parser cases were not reconciled to the original unresolved groups')
    if a02_repaired_groups:
        raise ValueError('A02 reconciled structures were not matched to the original unresolved groups')
    if b01_unresolved_groups:
        raise ValueError('B01 reconciled structures were not matched to the original unresolved groups')
    write_csv(OUTPUT / 'unresolved_compounds.csv', missing_compounds)
    write_csv(OUTPUT / 'assay_label_counts.csv', [{ 'dataset_id': d, **{s: labels[d][s] for s in sorted(STATUS)}} for d in DATASETS])
    write_csv(OUTPUT / 'data_completion_coverage.csv', [{'dataset_id': d, **coverage[d]} for d in DATASETS])
    prepared = write_native_inputs([*baseline_reactions, *a01, *b04])
    result = {'prior_receipt_sha256': digest(PREVIOUS / 'data_standardization_receipt.json'),
              'assays': count, 'new_B03_reaction_rows': sum(r['assay_rows'] for r in b03),
              'new_B03_reaction_mappings': len(b03), 'new_A01_rule_derived_reaction_rows': sum(r['assay_rows'] for r in a01),
              'new_A01_rule_derived_reaction_mappings': len(a01), 'confirmed_reagent_rows': coverage['A15']['exact_reagent'],
              'A01_original_activity_cells_verified': a01_receipt['observations'],
              'A01_commercial_control_unit_corrections': a01_corrections,
              'A07_records_excluded_from_exact_sequence_coverage': sum(a07_observed.values()),
              'A02_added_substrate_structures': len(a02_additions), 'A02_added_substrate_observations': a02_repaired,
              'A02_observations_with_substrates': coverage['A02']['substrate_structures'],
              'A02_observations_with_complete_reaction_mapping': coverage['A02']['complete_reactions'],
              'A04_original_ordinal_observations_reconciled': a04_readouts.get('frozen_rows_reconciled', 0),
              'B01_thermal_assays_mapped_to_known_target': b01_repaired,
              'B01_summary_replicate_counts_reproduced': sum(thermal['author_summary_replicates'] for thermal in ppest.values()),
              'B04_primary_source_confirmed_reaction_rows': len(trpb_overlays),
              'B04_distinct_verified_TrpB_reaction_targets': len(b04),
              'B04_primary_source_substrate_corrections': sum(bool(r['corrected_substrate_smiles']) for r in trpb_overlays),
              'A13_assay_identities_resolved_in_supplement': len(ired_identities),
              'A13_assays_with_unpublished_construct_sequence_in_source_table': ired_availability.get('assay_observations_affected', 0),
              'A14_native_only_structure_rows_audited': a14_audited,
              'A14_A15_human_cyp_references_verified': len(cyp_references),
              'A15_exact_lot_supplier_certificates_verified': len(lot_certificates),
              'proposed_labels_preserved': sum(c['proposed'] for c in labels.values()),
              'checked_native_target_inputs': len(prepared), **verify_openadmet_sources()}
    write_json(OUTPUT / 'data_completion_receipt.json', result)
    print(json.dumps(result))


if __name__ == '__main__':
    run()
