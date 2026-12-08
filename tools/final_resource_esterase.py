"""Verify the A01 original workbook and its two assay activity units."""

from collections import Counter
from hashlib import sha1, sha256
import json
from math import isfinite
from zipfile import ZipFile

ARTICLE = '10.1021/acschembio.7b00996'
SOURCE = 'A01_Esterase/raw/cb7b00996_si_002.xls'
MIRROR = 'https://api.github.com/repos/samgoldman97/enzyme-datasets/git/blobs/5a2bdfe7fb3c53fcd84440bba246105178842c5a'
AUTHOR_METHODS = ('https://pure.bangor.ac.uk/ws/portalfiles/portal/19898507/'
                  'Supplementary_Material_rev2_NO_TRACK_CHANGES.pdf#page=10')
COMMERCIAL_CONTROLS = {'CalA(36)', 'CalB(68)'}


def activity_unit(enzyme):
    return 'U/g total protein' if enzyme in COMMERCIAL_CONTROLS else 'U/g wet cell pellet'


def original_activity_rows(source_checks):
    import xlrd

    from tools.benchmark_data_completion import ASSAYS, relative

    source_tree = json.loads((source_checks / 'Goldman_author_git_tree.json').read_bytes())
    mirror, = [item for item in source_tree['tree'] if item['path'] == 'data/raw/esterase/cb7b00996_si_002.xls']
    with ZipFile(ASSAYS) as archive:
        content = archive.read(SOURCE)
    blob_sha = sha1(f'blob {len(content)}\0'.encode('ascii') + content).hexdigest()
    if len(content) != mirror['size'] or blob_sha != mirror['sha'] or mirror['url'] != MIRROR:
        raise ValueError('A01 local workbook does not match the archived source Git blob')
    receipt = {'source_url': mirror['url'], 'workbook_member': SOURCE, 'workbook_bytes': len(content),
               'workbook_git_blob_sha1': blob_sha, 'workbook_sha256': sha256(content).hexdigest(),
               'workbook_path': relative(ASSAYS) + '#' + SOURCE, 'author_unit_source': AUTHOR_METHODS,
               'author_unit_source_printed_pages': ['S10', 'S11']}
    workbook = xlrd.open_workbook(file_contents=content, on_demand=True)
    try:
        roster = workbook.sheet_by_name('Supplementary Table S1')
        enzyme_index = roster.row_values(0).index('ID enzyme')
        enzyme_ids = [roster.cell_value(i, enzyme_index) for i in range(1, roster.nrows)]
        if len(enzyme_ids) != 147 or len(set(enzyme_ids)) != 147 or not all(enzyme_ids):
            raise ValueError('Unexpected A01 enzyme roster')
        matrix = workbook.sheet_by_name('Supplementary Table S3')
        columns = [(col, enzyme) for col, enzyme in enumerate(matrix.row_values(0)) if enzyme in enzyme_ids]
        if len(columns) != len(enzyme_ids) or {enzyme for _, enzyme in columns} != set(enzyme_ids):
            raise ValueError('A01 matrix and enzyme roster disagree')
        rows = {}
        for index in range(1, matrix.nrows):
            substrate = matrix.cell_value(index, 0)
            if not substrate:
                continue
            for column, enzyme in columns:
                measurement = matrix.cell_value(index, column)
                if (matrix.cell_type(index, column) != xlrd.XL_CELL_NUMBER
                        or not isfinite(measurement) or measurement < 0):
                    raise ValueError(f'A01 sheet contains an invalid activity cell at row {index + 1}')
                rows[f'S3/{index + 1}/{column + 1}'] = (enzyme, substrate, measurement)
        substrates = Counter(substrate for _, substrate, _ in rows.values())
        if len(substrates) != 96 or set(substrates.values()) != {147}:
            raise ValueError('Unexpected A01 activity matrix shape')
        receipt['workbook_sheets'] = workbook.sheet_names()
    finally:
        workbook.release_resources()
    return rows, receipt


def check_activity_row(row, records):
    enzyme, substrate, measurement = records.pop(row['source_record'])
    if (row['source_file'] != SOURCE or row['enzyme_id'] != enzyme or row['substrate_id'] != substrate
            or float(row['raw_label']) != measurement or float(row['measurement']) != measurement):
        raise ValueError(f"A01 observation differs from workbook cell {row['source_record']}")
    status = 'detected' if measurement > 0 else 'not_detected'
    if row['status'] != status:
        raise ValueError(f"A01 activity label differs from workbook cell {row['source_record']}")
    return activity_unit(enzyme)
