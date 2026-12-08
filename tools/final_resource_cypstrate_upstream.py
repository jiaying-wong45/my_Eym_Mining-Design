"""Verify the archived Tyzack data and trace exact CYPstrate workbook matches."""

from collections import Counter, defaultdict
from hashlib import sha256
from importlib.metadata import version
import argparse
import json
import re
import subprocess
import sys
from zipfile import ZipFile

from tools.benchmark_data_completion import archive_table, digest, relative, write_csv, write_json
from tools.final_resource_data import OUTPUT, SOURCE_CHECKS


UPSTREAM = SOURCE_CHECKS / 'A14_upstream'
RECEIPT = OUTPUT / 'a14_cypstrate_upstream_receipt.json'
CROSSWALK = OUTPUT / 'a14_cypstrate_upstream_crosswalk.csv'
AUTHOR_ARCHIVE = SOURCE_CHECKS / 'A14_mdpi_supplement.zip'
ISOZYMES = ('1A2', '2C19', '2C8', '2C9', '2D6', '2E1', '3A4')
WORKBOOKS = {
    'test': ('Supplementary Material-1.xls', '4ff6fbfdbc9e6574a2b92f835ee267ad35eefb5c70f8ad9fc55641b6c356a4aa', 3105),
    'train': ('Supplementary Material-2.xls', '375749d86247aa56bb62697af79ddf79057fc5d22d52062f60c93bdc1ba03349', 12403),
}
OPTIBRIUM = 'https://optibrium.com/downloads/'
ASSETS = (
    ('Tyzack_et_al_data_sets.zip', 'tyzack_author_zip', OPTIBRIUM + 'Tyzack_et_al_data_sets.zip',
     '05fc53cffb0d4c2aaca9cb8c58944938d9b00a8aea67edbaa46f5a5cdecb4a51', 'All seven CSV member CRCs and author citation'),
    ('Predicting_Regio_and_Lability_of_P450_Metabolism_preprint.pdf', 'tyzack_preprint',
     OPTIBRIUM + 'Predicting_Regio_and_Lability_of_P450_Metabolism_preprint.pdf',
     'ee87b1a16d0b2a1fdeac99123fd8b1fc51d5c93610056679fab4bfaadefb9c60', 'PDF pages and original author archive URL'),
    ('WhichP450_supporting_info.pdf', 'hunt_optibrium',
     'https://www.optibrium.com/downloads/WhichP450_supporting_info.pdf',
     '11fe87401e3378e5152a6cfe68b8d03f5c5596d0d6b44bead5646722afa7a85e', 'PDF pages and cited relationship to Tyzack data'),
)


def canonicalize(smiles_values):
    from rdkit import Chem, rdBase

    structures = {}
    with rdBase.BlockLogs():
        for smiles in smiles_values:
            mol = Chem.MolFromSmiles(smiles)
            structures[smiles] = Chem.MolToSmiles(mol, isomericSmiles=True) if mol and mol.GetNumAtoms() else ''
    return structures


def canonical_structures(smiles_values, rdkit_python):
    if not rdkit_python:
        return canonicalize(smiles_values), version('rdkit')
    # Run both upstream and workbook structures under the same author RDKit version.
    from inspect import getsource

    program = ('import json, sys\nfrom importlib.metadata import version\n' + getsource(canonicalize) +
               '\njson.dump([canonicalize(json.load(sys.stdin)), version("rdkit")], sys.stdout)\n')
    result = subprocess.run([rdkit_python, '-X', 'utf8', '-c', program], input=json.dumps(smiles_values),
                            encoding='utf-8', check=True, capture_output=True)
    return json.loads(result.stdout)


def cypstrate_workbooks():
    try:
        import xlrd
    except ModuleNotFoundError:
        wheel = SOURCE_CHECKS / 'cypstrate_wheelhouse/xlrd-2.0.1-py2.py3-none-any.whl'
        if not wheel.is_file() or digest(wheel) != '6a33ee89877bd9abc1158129f6e94be74e2679636b8a205b43b85206c3f0bbdd':
            raise RuntimeError('Install xlrd==2.0.1 or restore the verified workbook reader wheel.') from None
        sys.path.insert(0, str(wheel))
        import xlrd

    split_rows = {}
    with ZipFile(AUTHOR_ARCHIVE) as archive:
        for split, (member, checksum, expected_rows) in WORKBOOKS.items():
            payload = archive.read(member)
            if sha256(payload).hexdigest() != checksum:
                raise ValueError(f'Unexpected CYPstrate workbook bytes for {member}')
            book = xlrd.open_workbook(file_contents=payload, on_demand=True)
            rows = []
            for sheet in book.sheets():
                isozyme, sheet_split = sheet.name.split()
                if sheet_split != split or sheet.row_values(0) != ['Name', 'SMILES', f'substrate of {isozyme}']:
                    raise ValueError(f'Unexpected workbook sheet {sheet.name}')
                for i in range(1, sheet.nrows):
                    _, smiles, label = sheet.row_values(i)
                    if str(label) not in {'0', '1'}:
                        raise ValueError(f'Unexpected label in {sheet.name} row {i + 1}')
                    rows.append((isozyme, str(smiles), f'{sheet.name}/{i + 1}', int(label)))
            if len(rows) != expected_rows:
                raise ValueError(f'Unexpected row count in {member}')
            book.release_resources()
            split_rows[split] = rows
    return split_rows


def http_attempt(url, tag, file):
    headers = UPSTREAM / f'{tag}.headers'
    if not headers.is_file():
        return {'official_link': url, 'response_record_available': False}
    statuses = re.findall(r'^HTTP/\S+ (\d{3})', headers.read_text(encoding='latin-1'), flags=re.MULTILINE)
    body = UPSTREAM / file
    return {'official_link': url, 'response_record_available': True, 'http_status': int(statuses[-1]) if statuses else None,
            'bytes': body.stat().st_size if body.is_file() else 0,
            'sha256': digest(body) if body.is_file() else None}


def saved_assets():
    from pypdf import PdfReader

    records = []
    for name, tag, url, checksum, verification in ASSETS:
        path = UPSTREAM / name
        path_name = {'tyzack_author_zip': 'tyzack_author_zip.part',
                     'tyzack_preprint': 'tyzack_preprint.pdf.part',
                     'hunt_optibrium': 'hunt_optibrium.pdf.part'}[tag]
        partial = UPSTREAM / path_name
        source = path if path.is_file() else partial
        if digest(source) != checksum:
            raise ValueError(f'Unexpected bytes for {source}')
        record = {'resource': name, 'official_link': url, 'sha256': checksum, 'bytes': source.stat().st_size,
                  'local_path': relative(path), 'verification': verification}
        if path.suffix == '.pdf':
            pages = PdfReader(source, strict=True).pages
            page_number, phrase = (20, 'Tyzack_et_al_data_sets.zip') if tag == 'tyzack_preprint' else (10, '10.1021/acs.jcim.6b00233')
            if phrase not in pages[page_number - 1].extract_text():
                raise ValueError(f'Author source reference missing from {name}')
            record.update({'pages': len(pages), 'reference_page': page_number})
        else:
            with ZipFile(source) as archive:
                if archive.testzip() is not None:
                    raise ValueError('Corrupt Tyzack archive')
        if source != path:
            source.rename(path)
        records.append(record)
    return records


def main(rdkit_python=None):
    assets = saved_assets()
    workbooks = cypstrate_workbooks()
    members = {f'{iso}_data_set.csv': iso for iso in ISOZYMES}
    tables, coverage, workbook_matches, row_audit = [], {}, {}, []
    with ZipFile(UPSTREAM / ASSETS[0][0]) as archive:
        if sorted(archive.namelist()) != sorted(members):
            raise ValueError('Unexpected member names or duplicate files in the author dataset')
        upstream_rows = {member: archive_table(archive, member) for member in members}
        smiles_values = {smiles for rows in workbooks.values() for _, smiles, _, _ in rows}
        smiles_values.update(row['SMILES'] for rows in upstream_rows.values() for row in rows)
        structures, rdkit_version = canonical_structures(sorted(smiles_values), rdkit_python)
        indexes, workbook_counts = {}, {}
        for split, rows in workbooks.items():
            index = defaultdict(list)
            workbook_counts[split] = Counter(rows=len(rows), unparseable=0)
            for isozyme, smiles, ref, label in rows:
                if canonical := structures[smiles]:
                    index[isozyme, canonical].append((ref, label))
                else:
                    workbook_counts[split]['unparseable'] += 1
            indexes[split] = index
        for member, isozyme in members.items():
            upstream_counts = Counter()
            for row_number, row in enumerate(upstream_rows[member], 2):
                if tuple(row) != ('Name', 'SMILES', 'DOI_or_ref', 'Set', 'AUC') or row['Set'] not in WORKBOOKS:
                    raise ValueError(f'Unexpected Tyzack row {member}/{row_number}')
                upstream_counts[row['Set']] += 1
                canonical = structures[row['SMILES']]
                result = {'tyzack_table': member, 'tyzack_row': row_number, 'isozyme': isozyme,
                          'tyzack_split': row['Set'], 'published_reference': row['DOI_or_ref'],
                          'isomeric_smiles_sha256': sha256(canonical.encode()).hexdigest() if canonical else ''}
                for split, workbook in indexes.items():
                    matches = workbook.get((isozyme, canonical), []) if canonical else []
                    status = ('exact_same_isozyme' if matches else 'no_exact_match') if canonical else 'unparseable'
                    coverage.setdefault(split, Counter())[status] += 1
                    match_index = workbook_matches.setdefault(split, {})
                    for ref, label in matches:
                        match_index[ref] = label
                    result[f'cypstrate_{split}_status'] = status
                    result[f'cypstrate_{split}_rows'] = '|'.join(ref for ref, _ in matches)
                    result[f'cypstrate_{split}_labels'] = '|'.join(str(label) for _, label in matches)
                row_audit.append(result)
            item = archive.getinfo(member)
            tables.append({'member': member, 'crc32': f'{item.CRC:08x}', 'bytes': item.file_size,
                           'sha256': sha256(archive.read(member)).hexdigest(), 'rows_by_original_split': upstream_counts})

    write_csv(CROSSWALK, row_audit)
    holdout_overlap = {}
    for split in WORKBOOKS:
        holdout_overlap[split] = Counter(row['cypstrate_test_status'] for row in row_audit if row['tyzack_split'] == split)
    write_json(RECEIPT, {
        'match_definition': 'Exact RDKit canonical isomeric SMILES and identical isozyme, no parent, tautomer or stereo relaxation',
        'rdkit_version': rdkit_version, 'verified_assets': assets, 'tyzack_tables': tables,
        'tyzack_pair_rows': len(row_audit), 'cypstrate_workbook_rows': workbook_counts,
        'coverage_by_cypstrate_split': coverage, 'cypstrate_test_overlap_by_tyzack_split': holdout_overlap,
        'label_counts_of_distinct_cypstrate_matches': {
            split: Counter(labels.values()) for split, labels in workbook_matches.items()},
        'upstream_access_attempts': [
            http_attempt('https://pubs.acs.org/doi/suppl/10.1021/acs.jcim.6b00233/suppl_file/ci6b00233_si_002.xlsx',
                         'tyzack_acs_workbook', 'tyzack_acs_workbook.xlsx.part'),
            http_attempt('https://cypcomp.ca/', 'tian_author_site', 'tian_author_site.html.part'),
            http_attempt('http://cypcomp.ca/', 'tian_cypcomp_http', 'tian_cypcomp_http.part'),
            http_attempt('https://drive.google.com/drive/folders/1ywvqg6VvmqirU7BY1hMbiLWf4eeQ13zT?usp=sharing',
                         'tian_author_drive', 'tian_author_drive.html.part'),
            http_attempt('https://api.bitbucket.org/2.0/repositories/Leon_Ti/cypreact/downloads?pagelen=100',
                         'tian_bitbucket_downloads', 'tian_bitbucket_downloads.json.part'),
        ],
        'cypreact_author_data_directory_reference':
            'https://bitbucket.org/Leon_Ti/cypreact/src/0854628b818d1248b20fad82b18f01f4fd21ba5d/README.md',
        'tian_exact_original_training_and_test_data_verified': False,
        'publisher_xlsx_byte_equivalence_verified': False,
        'author_cypstrate_workbooks_sha256': {key: value[1] for key, value in WORKBOOKS.items()},
        'crosswalk': relative(CROSSWALK), 'crosswalk_sha256': digest(CROSSWALK),
        'interpretation': ('Tyzack source cites metabolism literature. Match establishes archive overlap. '
                           'No source-absent rows were labelled negative and no CYPstrate labels were changed. '
                           'The Hunt supplementary PDF cites Tyzack and reports a separate 29-compound external set.'),
    })
    print(f'Checked {len(row_audit)} Tyzack rows; distinct exact CYPstrate matches: '
          f'{len(workbook_matches["train"])} training, {len(workbook_matches["test"])} holdout.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rdkit-python', help='Python executable in the CYPstrate author-compatible environment')
    main(parser.parse_args().rdkit_python)
