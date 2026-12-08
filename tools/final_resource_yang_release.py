"""Verify the Oxford GT-Predict source archive and its existing benchmark workbooks."""

from collections import Counter
from hashlib import file_digest
from io import BytesIO
import json
from pathlib import Path, PurePosixPath
import re
from shutil import copyfileobj
from tempfile import TemporaryFile
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, AUDIT, ROOT, relative, write_csv, write_json


SOURCE = ROOT / 'data/tools/phase3_yang_source'
OUTPUT = ROOT / 'results/final_data_completion/source_checks/A09_A10_oxford_release'
ARCHIVE_NAME = 'GTPredict_All_Data.zip'
AUTHOR_BOOKS = ('Acceptor Activity Plots with Tree.xls', 'Donor Activity Plots with Tree.xls')
SUPPLEMENT_URL = ('https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41589-018-0154-9/'
                  'MediaObjects/41589_2018_154_MOESM1_ESM.pdf')
MANUSCRIPT_URL = 'https://eprints.whiterose.ac.uk/id/eprint/139200/1/20094_2_merged_1534342474.pdf'
MEDICAGO_WORKBOOK = 'GTPredict_All_Data/Extending GT-Predict initial results/Medicago_GT-Predict.xlsx'
DOCUMENTS = (('author_manuscript.pdf.part', 'yang2018_author_manuscript.pdf', MANUSCRIPT_URL, 50),
             ('publisher_supplement_full.pdf.part', '41589_2018_154_MOESM1_ESM.pdf', SUPPLEMENT_URL, 41))


def publisher_archive():
    saved = OUTPUT / 'publisher_catalogue.json'
    if saved.is_file():
        archive = json.loads(saved.read_bytes())
    else:
        catalogue = (SOURCE / 'record.html').read_text(encoding='utf-8')
        document, = re.findall(r'<script type="application/ld\+json">\s*(.*?)\s*</script>', catalogue, re.S)
        publisher = json.loads(document)
        archive, = [item for item in publisher['distribution'] if item['name'] == ARCHIVE_NAME]
        archive['dataset_doi'] = '10.5287/bodleian:zg5195kaE'
        write_json(saved, archive)
    if archive['encodingFormat'] != 'zip' or not archive['contentUrl'].startswith('https://ora.ox.ac.uk/'):
        raise ValueError('Unexpected Oxford archive distribution')
    return archive


def verify_archive(partial, publisher):
    expected_size = int(publisher['contentSize'])
    if partial.stat().st_size != expected_size:
        raise ValueError(f"Oversize or incomplete Oxford transfer: {partial.stat().st_size}/{expected_size} bytes")
    with ZipFile(partial) as archive:
        members = [entry for entry in archive.infolist() if not entry.is_dir()]
        names = [entry.filename for entry in members]
        if not members or len(set(names)) != len(names):
            raise ValueError('Oxford archive has no files or duplicate member names')
        if invalid := archive.testzip():
            raise ValueError(f'Oxford ZIP member CRC mismatch: {invalid}')
        nested = {}
        for entry in members:
            if not entry.filename.lower().endswith('.zip'):
                continue
            with archive.open(entry) as stream, TemporaryFile(dir=partial.parent) as spool:
                copyfileobj(stream, spool)
                with ZipFile(spool) as inner:
                    if invalid := inner.testzip():
                        raise ValueError(f'Oxford embedded ZIP member CRC mismatch: {invalid}')
                    nested[entry.filename] = sum(not member.is_dir() for member in inner.infolist())
        author_books = []
        for leaf in AUTHOR_BOOKS:
            entry, = [member for member in members if PurePosixPath(member.filename).name == leaf]
            with archive.open(entry) as stream:
                sha256 = file_digest(stream, 'sha256').hexdigest()
            with (SOURCE / leaf).open('rb') as cached:
                if file_digest(cached, 'sha256').hexdigest() != sha256:
                    raise ValueError(f'Oxford workbook differs from the earlier verified extraction: {leaf}')
            author_books.append({'member': entry.filename, 'bytes': entry.file_size, 'sha256': sha256,
                                 'crc32': f'{entry.CRC:08x}', 'matches_cached_workbook': True})
    with partial.open('rb') as stream:
        checksum = file_digest(stream, 'sha256').hexdigest()
    label_receipt = json.loads((AUDIT / 'yang_acceptor_label_receipt.json').read_bytes())
    if author_books[0]['sha256'] != label_receipt['member_sha256']:
        raise ValueError('Oxford acceptor member differs from the workbook used in the archived label audit')
    return {'status': 'verified_downloaded', 'official_link': publisher['contentUrl'], 'bytes': expected_size,
            'sha256': checksum, 'publisher_size_verified': True, 'publisher_checksum_available': False,
            'zip_member_crcs_verified': True, 'members': len(members), 'workbooks': author_books,
            'nested_zip_members_verified': nested,
            'member_extension_counts': dict(sorted(Counter(PurePosixPath(x).suffix.lower() for x in names).items())),
            'historical_acceptor_linked_cells': label_receipt['exact_linked_cells'],
            'historical_acceptor_unresolved_cells': label_receipt['unresolved_enzyme_entries']}


def verify_documents():
    from pypdf import PdfReader

    documents = []
    for partial_name, target_name, url, expected_pages in DOCUMENTS:
        target = OUTPUT / target_name
        candidate = target if target.is_file() else OUTPUT / partial_name
        if not candidate.is_file():
            continue
        with candidate.open('rb') as stream:
            reader = PdfReader(stream, strict=True)
            pages = [' '.join(page.extract_text().split()).casefold() for page in reader.pages]
            if len(pages) != expected_pages or not any('functional and informatics analysis' in page for page in pages[:2]):
                raise ValueError(f'Oxford study document content or page count differs: {target_name}')
            stream.seek(0)
            sha256 = file_digest(stream, 'sha256').hexdigest()
            md5 = None
            if url == SUPPLEMENT_URL:
                headers = (OUTPUT / 'publisher_supplement_full.headers').read_text(encoding='utf-8')
                expected_size = int(re.findall(r'^Content-Length:\s*(\d+)\s*$', headers, re.M | re.I)[-1])
                etag = re.findall(r'^ETag:\s*"([a-f0-9]{32})"\s*$', headers, re.M | re.I)[-1]
                stream.seek(0)
                md5 = file_digest(stream, 'md5').hexdigest()
                if md5.lower() != etag.lower() or candidate.stat().st_size != expected_size:
                    raise ValueError('Springer supplement size or content ETag differs from the verified download')
        if candidate != target:
            candidate.replace(target)
        documents.append({'official_link': url, 'local_path': relative(target), 'name': target.name, 'pages': len(pages),
                          'bytes': target.stat().st_size, 'sha256': sha256, 'etag_verified_md5': md5,
                          'supplementary_figure_13_pdf_page': 34 if url == SUPPLEMENT_URL else None})
    return documents


def audit_medicago(path):
    from openpyxl import load_workbook

    with ZipFile(ASSAYS) as frozen:
        member, = [name for name in frozen.namelist() if name.endswith('/gt_acceptor_data.xlsx') and '/._' not in name]
        local = load_workbook(BytesIO(frozen.read(member)), read_only=True, data_only=True)
    try:
        sheet = list(local['Sheet1'].values)
        column, = [i for i, value in enumerate(sheet[0]) if value == 'UGT71G1']
        local_names = {int(row[0]): (row[1], row[column]) for row in sheet[1:] if isinstance(row[0], int)}
        if len(local_names) != 91:
            raise ValueError('Unexpected substrate roster for the frozen A10 panel')
    finally:
        local.close()
    with ZipFile(path) as archive:
        payload = archive.read(MEDICAGO_WORKBOOK)
    original = load_workbook(BytesIO(payload), data_only=True)
    rows = []
    outcomes = Counter()
    valid_colors = {'FF00CB00': True, 'FFFF0000': False}
    predicted_colors = {'FFC6EFCE': True, 'FFFFC7CE': False}
    try:
        author = original['Sheet1']
        if (author['C3'].value, author['C6'].value, author['D6'].value, author['A7'].value) != ('MtUGT71G1', 'predicted', 'actual', 0):
            raise ValueError('The Oxford Medicago workbook columns differ from Supplementary Figure 13A')
        for index in range(8, 47):
            prediction, actual = author[f'C{index}'], author[f'D{index}']
            if any(cell.value is not None or cell.fill.patternType != 'solid' or cell.fill.fgColor.type != 'rgb'
                   for cell in (prediction, actual)):
                raise ValueError('A Medicago measurement cell no longer has an unambiguous figure color')
            detected = valid_colors[actual.fill.fgColor.rgb]
            predicted = predicted_colors[prediction.fill.fgColor.rgb]
            outcomes[predicted, detected] += 1
            number = author[f'A{index}'].value
            local_name, local_grade = local_names.get(number, (None, None))
            match = local_name is not None and local_name == author[f'B{index}'].value
            rows.append({'author_sheet': author.title, 'author_row': index, 'substrate_number': number,
                         'actual_assay_status': 'detected' if detected else 'not_detected',
                         'frozen_a10_number_and_exact_name_match': match, 'frozen_a10_raw_grade': local_grade if match else '',
                         'source_scope': 'author Medicago validation external to the Arabidopsis panel'})
    finally:
        original.close()
    if (outcomes[True, True], outcomes[True, False], outcomes[False, True], outcomes[False, False]) != (13, 1, 2, 23):
        raise ValueError('Medicago workbook confusion counts do not reproduce the published figure')
    if len({row['substrate_number'] for row in rows}) != len(rows):
        raise ValueError('Duplicate Medicago validation substrate number')
    output = OUTPUT / 'medicago_external_label_audit.csv'
    write_csv(output, rows)
    with output.open('rb') as stream:
        digest = file_digest(stream, 'sha256').hexdigest()
    with BytesIO(payload) as stream:
        member_digest = file_digest(stream, 'sha256').hexdigest()
    matching = [row for row in rows if row['frozen_a10_number_and_exact_name_match']]
    return {'author_workbook_member': MEDICAGO_WORKBOOK, 'author_workbook_sha256': member_digest,
            'measured_rows': len(rows), 'detected': outcomes[True, True] + outcomes[False, True],
            'not_detected': outcomes[True, False] + outcomes[False, False],
            'matched_frozen_a10_substrate_number_and_exact_name': len(matching),
            'matched_frozen_a10_native_detections': sum(row['actual_assay_status'] == 'detected' for row in matching),
            'rows_with_identity_not_joined': len(rows) - len(matching),
            'author_figure_confusion_counts': {'TP': 13, 'FP': 1, 'FN': 2, 'TN': 23},
            'historical_a10_labels_modified': False, 'output': relative(output), 'output_sha256': digest}


def main():
    publisher = publisher_archive()
    target = OUTPUT / ARCHIVE_NAME
    candidate = target if target.is_file() else target.with_suffix('.zip.part')
    receipt = verify_archive(candidate, publisher)
    if candidate != target:
        candidate.replace(target)
    receipt['archive_path'] = relative(target)
    receipt['documents'] = verify_documents()
    if any(document['supplementary_figure_13_pdf_page'] for document in receipt['documents']):
        receipt['a10_external_medicago_audit'] = audit_medicago(target)
    write_json(OUTPUT / 'archive_verification.json', receipt)
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
