"""Reconcile frozen Yang donor grades to the vector heatmap in Supplementary Figure 3A."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from zipfile import ZipFile

from pypdf import PdfReader
from pypdf._text_extraction import mult

from tools.benchmark_data_completion import ASSAYS, AUDIT, ROOT, digest, relative, write_csv, write_json
from tools.final_resource_yang_release import OUTPUT as RELEASE, SUPPLEMENT_URL
from tools.phase3_assay_labels import fasta, named, sequence_record, xlsx


RESULT = ROOT / 'results/final_data_completion'
FIGURE_PAGE = 23
COLORS = {(0.867, 0.031, 0.024): 'red', (1.0, 0.8, 0.0): 'amber', (0.122, 0.718, 0.078): 'green'}
GRADES = {'white': 0, 'red': 1, 'amber': 2, 'green': 3}
STATES = {'white': 'no_result_displayed', 'red': 'not_detected', 'amber': 'detected', 'green': 'detected'}
# The four vector grid segments have different widths or an offset at their boundary.
GRID_SEGMENTS = ((30, 124.89, 7.735), (2, 355.32, 7.735), (11, 370.79, 7.328), (12, 453.03, 7.735))
AUTHOR_FASTA = ('GTPredict_All_Data/GTPredict+code/PredictEnzymeInteraction/data/'
                'Active_enzymes_protein_sequences.txt')


def axes(page):
    names = defaultdict(set)
    donors = defaultdict(set)

    def label(text, cm, tm, _font, _size):
        text = text.strip()
        matrix = mult(tm, cm)
        if text.startswith(('UGT', 'vvGT')):
            names[text.upper()].add(round(float(matrix[4]), 4))
        if text.startswith(('UDP', 'GDP', 'dTDP')):
            donors[text].add(round(float(matrix[5]), 4))

    page.extract_text(visitor_text=label)
    if len(names) != 55 or len(donors) != 13 or any(len(values) != 1 for values in (*names.values(), *donors.values())):
        raise ValueError('Unexpected or ambiguous axes in the publisher donor figure')
    return ({name: next(iter(values)) for name, values in names.items()},
            {name: next(iter(values)) for name, values in donors.items()})


def rectangles_by_color(page):
    stack = []
    matrix = [1, 0, 0, 1, 0, 0]
    color = ()
    path = []
    fills = defaultdict(list)
    for operands, op in page.get_contents().operations:
        if op == b'q':
            stack.append((matrix, color))
        elif op == b'Q':
            matrix, color = stack.pop()
        elif op == b'cm':
            matrix = mult(operands, matrix)
        elif op == b'cs':
            color = ()
        elif op == b'sc':
            color = tuple(round(float(value), 3) for value in operands)
        elif op == b're':
            x, y, width, height = map(float, operands)
            a, b, c, d, e, f = map(float, matrix)
            path.append((a*x + c*y + e, b*x + d*y + f, a*width + c*height, b*width + d*height))
        elif op in {b'f', b'f*', b'B', b'S', b'n'}:
            if op in {b'f', b'f*', b'B'} and color in COLORS:
                fills[COLORS[color]].extend(path)
            path.clear()
    return fills


def figure_cells(page):
    enzymes, donors = axes(page)
    fills = rectangles_by_color(page)
    centers = [left + width*(index + 0.5) for cols, left, width in GRID_SEGMENTS for index in range(cols)]
    grid = {}
    for enz, x in zip(sorted(enzymes, key=enzymes.get), centers, strict=True):
        if abs(enzymes[enz] - x) > 6:
            raise ValueError(f'Enzyme caption no longer aligns with the vector grid: {enz}')
        for donor, baseline in donors.items():
            y = baseline + 1.4  # Sample inside the row rather than along a shared border.
            matches = [color for color, patches in fills.items()
                       if any(left < x < left + width and bottom < y < bottom + height
                              for left, bottom, width, height in patches)]
            if len(matches) > 1:
                raise ValueError(f'Overlapping donor figure colors: {donor}, {enz}')
            grid[donor, enz] = (matches[0] if matches else 'white', round(x, 4), round(y, 4))
    return grid


def reconcile_reference_sequences(release, frozen_digests):
    archive = ROOT / release['archive_path']
    if digest(archive) != release['sha256']:
        raise ValueError('Oxford sequence archive differs from the verified release')
    with ZipFile(archive) as bundle:
        payload = bundle.read(AUTHOR_FASTA)
    entries = fasta(payload.decode('ascii'))
    references = {name.upper(): sequence_record(seq) for name, seq in entries.items()}
    if len(references) != len(entries) or any(value[1] is None for value in references.values()):
        raise ValueError('Invalid or conflicting normalized sequences in the Oxford FASTA')
    rows = []
    for (dataset, enzyme), hashes in sorted(frozen_digests.items()):
        frozen, = hashes
        _, reference = references.get(enzyme.upper(), (None, None))
        status = 'author_reference_absent' if reference is None else ('exact_match' if reference == frozen else 'different')
        rows.append({'dataset_id': dataset, 'enzyme': enzyme, 'comparison': status,
                     'frozen_sequence_sha256': frozen, 'author_reference_sha256': reference})
    path = RESULT / 'a09_a10_yang_reference_sequence_crosswalk.csv'
    write_csv(path, rows)
    return {'official_link': release['official_link'], 'archive': release['archive_path'], 'member': AUTHOR_FASTA,
            'member_sha256': sha256(payload).hexdigest(), 'author_reference_count': len(references),
            'terminal_stop_marker_count': sum(seq.endswith('*') for seq in entries.values()),
            'comparison_counts': {dataset: dict(Counter(row['comparison'] for row in rows if row['dataset_id'] == dataset))
                                  for dataset in ('A09', 'A10')},
            'crosswalk': relative(path), 'crosswalk_sha256': digest(path),
            'scope': 'Published GT-Predict reference sequences. Terminal stop symbols removed as in frozen preparation. '
                     'This comparison does not verify the complete physical assay constructs or affinity tags.'}


def reconcile():
    receipt = json.loads((RELEASE / 'archive_verification.json').read_bytes())
    document, = (item for item in receipt['documents'] if item['official_link'] == SUPPLEMENT_URL)
    pdf = ROOT / document['local_path']
    if digest(pdf) != document['sha256']:
        raise ValueError('Publisher supplement differs from the verified release')
    reader = PdfReader(pdf, strict=True)
    if 'Supplementary Figure 3: Full datasets' not in reader.pages[FIGURE_PAGE].extract_text():
        raise ValueError('Donor panel caption missing from the following page')
    figure = figure_cells(reader.pages[FIGURE_PAGE - 1])

    archive = AUDIT / ASSAYS.name
    source = AUDIT / 'observations.jsonl'
    with ZipFile(archive) as bundle:
        member = named(bundle, 'gt_donor_data.xlsx')
        workbook_hash = sha256(bundle.read(member)).hexdigest()
        book = xlsx(bundle, member)
        try:
            table = list(book['fixed'].values)
        finally:
            book.close()
    observations = {}
    frozen_digests = defaultdict(set)
    with source.open(encoding='utf-8') as stream:
        for line in stream:
            item = json.loads(line)
            dataset = item['dataset_id']
            if dataset in {'A09', 'A10'}:
                frozen_digests[dataset, item['enzyme_id']].add(item['sequence_sha256'])
            if dataset != 'A09':
                continue
            donor, enzyme = item['substrate_id'], item['enzyme_id']
            sheet, row, col = item['source_record'].split('/')
            row, col = int(row) - 1, int(col) - 1
            key = donor, enzyme.upper()
            if (key in observations or item['source_file'] != member or sheet != 'fixed'
                    or (table[row][0], table[0][col], table[row][col]) != (donor, enzyme, item['raw_label'])):
                raise ValueError(f'Frozen donor row differs from its worksheet coordinate: {item["experiment_id"]}')
            observations[key] = item

    rows = []
    workbook_keys = set()
    for index, cells in enumerate(table[1:], 2):
        for col, enzyme in enumerate(table[0][2:], 3):
            if not enzyme or (key := (cells[0], enzyme.upper())) not in figure:
                continue
            if key in workbook_keys:
                raise ValueError(f'Duplicate donor worksheet cell for {key}')
            workbook_keys.add(key)
            item = observations.get(key, {})
            color, x, y = figure[key]
            grade = cells[col - 1]
            rows.append({'experiment_id': item.get('experiment_id'), 'donor': cells[0], 'enzyme': enzyme,
                         'worksheet_record': f'fixed/{index}/{col}', 'previous_assay_status': item.get('status'),
                         'worksheet_grade': grade, 'figure_color': color, 'figure_grade': GRADES[color],
                         'grade_agrees': grade == GRADES[color], 'figure_assay_status': STATES[color],
                         'pdf_page': FIGURE_PAGE, 'figure_x_pt': x, 'figure_y_pt': y})
    if workbook_keys != figure.keys() or not observations.keys() <= workbook_keys:
        raise ValueError('Donor worksheet or frozen observations do not align with the published donor figure')
    frozen = [row for row in rows if row['experiment_id']]
    omitted = [row for row in rows if not row['experiment_id']]
    path = RESULT / 'a09_yang_donor_figure_crosswalk.csv'
    write_csv(path, rows)
    return {'dataset_id': 'A09', 'official_link': SUPPLEMENT_URL, 'publisher_pdf': document['local_path'],
            'publisher_pdf_sha256': document['sha256'], 'publisher_pdf_page': FIGURE_PAGE, 'figure': 'S3A',
            'frozen_archive': relative(archive), 'frozen_archive_sha256': digest(archive),
            'frozen_workbook': member, 'frozen_workbook_sha256': workbook_hash,
            'frozen_observations': relative(source), 'frozen_observations_sha256': digest(source),
            'enzymes': len({row['enzyme'] for row in rows}), 'donors': len({row['donor'] for row in rows}),
            'matched_coordinates': len(rows), 'grades_agree': sum(row['grade_agrees'] for row in rows),
            'figure_state_counts': dict(Counter(row['figure_assay_status'] for row in rows)),
            'figure_color_counts': dict(Counter(row['figure_color'] for row in rows)),
            'frozen_observations_matched': len(frozen),
            'frozen_grades_agree': sum(row['grade_agrees'] for row in frozen),
            'frozen_figure_state_counts': dict(Counter(row['figure_assay_status'] for row in frozen)),
            'previous_state_counts': dict(Counter(row['previous_assay_status'] for row in frozen)),
            'worksheet_positions_absent_from_frozen_observations': len(omitted),
            'worksheet_enzymes_absent_from_frozen_observations': sorted({row['enzyme'] for row in omitted}),
            'crosswalk': relative(path), 'crosswalk_sha256': digest(path),
            'author_reference_sequences': reconcile_reference_sequences(receipt, frozen_digests),
            'white_interpretation': 'No GAR result is displayed; excluded from experimental negatives.',
            'scope': 'Ordinal activity from the published signal-to-noise legend. White is not a detection result. '
                     'The figure does not identify the physical construct sequence or fully resolve reaction products.',
            'frozen_observations_modified': False}


if __name__ == '__main__':
    output = reconcile()
    write_json(RESULT / 'a09_yang_donor_figure_receipt.json', output)
    print(json.dumps(output, indent=2))
