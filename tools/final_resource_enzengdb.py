"""Reconcile the EnzEngDB TrpB subset to the original reaction schemes."""

import csv
from hashlib import md5, sha256
from io import BytesIO, StringIO
import json
from zipfile import ZipFile

from openpyxl import load_workbook

from tools.benchmark_data_completion import ASSAYS, ROOT, compound, digest, reaction_quality


DOI = 'https://doi.org/10.1021/jacs.9b09864'
ARCHIVE_MEMBER = 'B04_EnzEngDB/Data.zip'
TABLE = 'Data/experiments/exp_28.csv'
SOURCE_PATH = ARCHIVE_MEMBER + '!/' + TABLE
PAPER_FILENAME = 'nihms-1060749.pdf'
SERINE = 'N[C@@H](CO)C(=O)O'
WRITTEN_UNMETHYLATED = 'CC1C(=O)Nc2ccccc21'
FIGURE3B_SUBSTRATE = 'CC1C(=O)N(C)c2ccccc21'
FIGURE3B_PRODUCT = 'O=C1N(C)c2ccccc2C1(C[C@H](N)C(=O)O)C'


def verified_trpb_rows(output):
    source_dir = output / 'source_checks'
    receipt = source_dir / 'B04_TrpB_source_receipt.json'
    if not receipt.is_file():
        return {}, ''
    publisher = json.loads(receipt.read_bytes())
    paper, = [row for row in publisher['files'] if row['resource'] == PAPER_FILENAME]
    paper_path = ROOT / paper['local_path']
    if (publisher['study_doi'] != DOI or paper_path.stat().st_size != paper['bytes'] or digest(paper_path) != paper['sha256']):
        raise ValueError('TrpB primary study differs from the verified Caltech-supplied source')

    zenodo = json.loads((source_dir / 'B04_Zenodo_release.json').read_bytes())
    archive_index, = [row for row in zenodo['files'] if row['key'] == 'Data.zip']
    with ZipFile(ASSAYS) as assays:
        raw = assays.read(ARCHIVE_MEMBER)
    if len(raw) != archive_index['size'] or md5(raw).hexdigest() != archive_index['checksum'].removeprefix('md5:'):
        raise ValueError('EnzEngDB source archive differs from the publisher release')
    with ZipFile(BytesIO(raw)) as original:
        metadata = load_workbook(BytesIO(original.read('Data/meta_data.xlsx')), read_only=True, data_only=True)
        try:
            header, *records = metadata.active.values
        finally:
            metadata.close()
        details, = [dict(zip(header, row)) for row in records if row[1] == 'exp_28']
        if 'https://doi.org/' + details['doi'] != DOI:
            raise ValueError('The selected study does not match the original dataset metadata')
        rows = dict(enumerate(csv.DictReader(StringIO(original.read(TABLE).decode('utf-8-sig'))), start=2))
    return rows, paper['official_link']


def recover_trpb_reaction(record, original, paper_url):
    raw = original['reaction_smiles']
    if record.get('reaction_smiles') != raw or record.get('enzyme_id') != original['id']:
        raise ValueError('B04 assay row differs from the author release')
    reactants, product = raw.split('>>')
    pieces = reactants.split('.')
    if len(pieces) != 2 or compound(pieces[0])[0] != compound(SERINE)[0]:
        raise ValueError('B04 TrpB row uses a different substrate grammar from the verified paper')
    if compound(product)[0] != compound(original['smiles_string'])[0]:
        raise ValueError('B04 recorded product differs across the two original author columns')
    changed_substrate = ''
    if (compound(pieces[1])[0] == compound(WRITTEN_UNMETHYLATED)[0]
            and compound(product)[0] == compound(FIGURE3B_PRODUCT)[0]):
        # The source spreadsheet drops the N-methyl group found on substrate 4 in Fig. 3b.
        changed_substrate = FIGURE3B_SUBSTRATE
        reactants = pieces[0] + '.' + changed_substrate
    canonical, quality = reaction_quality(reactants + '>>' + product + '.O')
    if quality != 'element_and_charge_balanced':
        return None
    left, right = canonical.split('>>')
    return {'reaction_id': sha256(canonical.encode('utf-8')).hexdigest(), 'reaction_smiles': canonical,
            'reactants_smiles': left, 'product_smiles': right, 'raw_reaction_smiles': raw, 'quality': quality,
            'literature': DOI, 'primary_document': paper_url, 'direction': 'as_reported', 'rhea': '', 'ec': '',
            'construction': 'published TrpB water-producing transformation; source substrate corrected from Fig. 3b'
                            if changed_substrate else 'published TrpB water-producing transformation',
            'reaction_center_validation': 'experimental substrates and products linked to original study; water from Fig. 1a; '
                                          'existing stereochemical assignments retained',
            'assigned_water_coproduct': True, 'corrected_substrate_smiles': changed_substrate,
            'original_nucleophile_smiles': pieces[1] if changed_substrate else ''}
