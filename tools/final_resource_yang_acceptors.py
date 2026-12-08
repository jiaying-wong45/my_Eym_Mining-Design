"""Reconcile Yang acceptor grades against the vector heatmap in Figure S3B."""

from collections import Counter, defaultdict
import csv
from gzip import GzipFile
from hashlib import sha256
from io import TextIOWrapper
import json
from zipfile import ZipFile

from pypdf import PdfReader
from pypdf._text_extraction import mult

from tools.benchmark_data_completion import ASSAYS, AUDIT, ROOT, digest, read_csv, relative, write_json
from tools.final_resource_yang_donors import GRADES, RESULT, STATES, rectangles_by_color
from tools.final_resource_yang_release import OUTPUT as RELEASE, SUPPLEMENT_URL
from tools.phase3_assay_labels import named, xlsx


FIGURE_PAGE = 24
EARLIER_SOURCE = 'https://doi.org/10.1073/pnas.0706421104'
EARLIER_ATTEMPTS = RESULT / 'source_checks/A10_brazier_hicks_original/transfer_attempts.json'
RECEIPT = RESULT / 'a10_yang_acceptor_figure_receipt.json'
FIELDS = ('experiment_id', 'acceptor_number', 'enzyme', 'worksheet_cell', 'worksheet_grade', 'figure_grade',
          'figure_color', 'figure_assay_status', 'figure_x_pt', 'figure_y_pt', 'prior_overlay_status', 'figure_source_doi')


def figure_cells(page):
    enzymes, acceptors = defaultdict(set), defaultdict(set)

    def label(text, cm, tm, _font, _size):
        text = text.strip()
        _, _, _, _, x, y = mult(tm, cm)
        if text.startswith(('UGT', 'vvGT')):
            enzymes[text.upper()].add(round(float(x), 4))
        if text.isdigit() and 65 < x < 76:
            acceptors[int(text)].add(round(float(y), 4))

    caption = ' '.join(page.extract_text(visitor_text=label).split())
    if ('Supplementary Figure 3: Full datasets' not in caption or 'Data for 82-91 was collected in Reference 5' not in caption
            or len(enzymes) != 55 or set(acceptors) != set(range(1, 92))
            or any(len(coords) != 1 for coords in (*enzymes.values(), *acceptors.values()))):
        raise ValueError('Acceptor heatmap axes or the cited data-source caption differ from the verified edition')

    patches = rectangles_by_color(page)
    cells = {}
    for col, enzyme in enumerate(sorted(enzymes, key=lambda name: min(enzymes[name]))):
        x = 169.72 + 6.9955*(col + 0.5)
        if abs(min(enzymes[enzyme]) - x) > 6:
            raise ValueError(f'Enzyme caption no longer aligns with the acceptor grid: {enzyme}')
        for number, coords in acceptors.items():
            y = min(coords) + 1.3
            hits = [color for color, rectangles in patches.items()
                    if any(left < x < left + width and bottom < y < bottom + height
                           for left, bottom, width, height in rectangles)]
            if len(hits) > 1:
                raise ValueError(f'Overlapping color patches at acceptor {number}, {enzyme}')
            cells[number, enzyme] = (hits[0] if hits else 'white', round(x, 4), round(y, 4))
    return cells


def frozen_observations(path, member, values):
    observations = {}
    with path.open(encoding='utf-8') as stream:
        for line in stream:
            row = json.loads(line)
            if row['dataset_id'] != 'A10':
                continue
            sheet, i, j = row['source_record'].split('/')
            i, j = int(i) - 1, int(j) - 1
            number, acceptor = values[i][:2]
            enzyme = row['enzyme_id']
            key = (number, enzyme.upper())
            if (sheet != 'Sheet1' or row['source_file'] != member or key in observations
                    or (acceptor, values[0][j], values[i][j]) != (row['substrate_id'], enzyme, row['raw_label'])):
                raise ValueError(f'Acceptor assay does not match its frozen worksheet coordinate: {row["experiment_id"]}')
            observations[key] = row['experiment_id']
    return observations


def reconcile():
    release = json.loads((RELEASE / 'archive_verification.json').read_bytes())
    document, = [entry for entry in release['documents'] if entry['official_link'] == SUPPLEMENT_URL]
    pdf = ROOT / document['local_path']
    if digest(pdf) != document['sha256']:
        raise ValueError('Publisher supplement differs from the verified PDF')
    figure = figure_cells(PdfReader(pdf, strict=True).pages[FIGURE_PAGE - 1])

    archive = AUDIT / ASSAYS.name
    with ZipFile(archive) as bundle:
        member = named(bundle, 'gt_acceptor_data.xlsx')
        workbook_sha = sha256(bundle.read(member)).hexdigest()
        book = xlsx(bundle, member)
        try:
            values = list(book['Sheet1'].values)
        finally:
            book.close()
    observation_path = AUDIT / 'observations.jsonl'
    observations = frozen_observations(observation_path, member, values)
    overlay_path = AUDIT / 'yang_acceptor_label_overlay.csv'
    prior = {row['experiment_id']: row for row in read_csv(overlay_path)}
    if set(prior) != set(observations.values()):
        raise ValueError('Existing acceptor label overlay and frozen assay coordinates differ')

    rows = []
    seen = set()
    previously_unverified = []
    for i, values_row in enumerate(values[1:], 2):
        for j, enzyme in enumerate(values[0][3:], 4):
            key = values_row[0], str(enzyme).upper()
            if key not in figure:
                continue
            if key in seen:
                raise ValueError(f'Duplicate acceptor worksheet cell: {key}')
            seen.add(key)
            color, x, y = figure[key]
            gid = observations.get(key, '')
            historic = prior.get(gid, {})
            grade = values_row[j - 1]
            if grade != GRADES[color]:
                raise ValueError(f'Publisher figure disagrees with frozen worksheet at {key}')
            if historic.get('mapping') == 'enzyme_and_acceptor_number_and_name':
                if historic['native_gar'] != ('blank' if color == 'white' else color):
                    raise ValueError(f'Publisher figure disagrees with verified original workbook fill at {key}')
            elif historic:
                previously_unverified.append(key)
            rows.append((gid, key[0], enzyme, f'Sheet1/{i}/{j}', grade, GRADES[color], color, STATES[color], x, y,
                         historic.get('status', ''), EARLIER_SOURCE if key[0] >= 82 else 'https://doi.org/10.1038/s41589-018-0154-9'))
    if seen != set(figure) or not observations.keys() <= seen:
        raise ValueError('Published figure and the frozen acceptor workbook cover different coordinates')

    path = RESULT / 'a10_yang_acceptor_figure_crosswalk.csv.gz'
    with path.open('wb') as raw, GzipFile(fileobj=raw, mode='wb', filename='', mtime=0) as data:
        with TextIOWrapper(data, encoding='utf-8', newline='') as text:
            writer = csv.writer(text, lineterminator='\n')
            writer.writerow(FIELDS)
            writer.writerows(rows)
    frozen = [row for row in rows if row[0]]
    earlier = [row for row in frozen if row[-1] == EARLIER_SOURCE]
    return {'dataset_id': 'A10', 'official_link': SUPPLEMENT_URL, 'publisher_pdf': relative(pdf),
            'publisher_pdf_sha256': document['sha256'], 'publisher_pdf_page': FIGURE_PAGE, 'figure': 'S3B',
            'frozen_archive': relative(archive), 'frozen_archive_sha256': digest(archive),
            'frozen_worksheet': member, 'frozen_worksheet_sha256': workbook_sha,
            'frozen_observations': relative(observation_path), 'frozen_observations_sha256': digest(observation_path),
            'prior_overlay': relative(overlay_path), 'prior_overlay_sha256': digest(overlay_path),
            'figure_grades_matched_with_worksheet': len(rows), 'frozen_observations_matched': len(frozen),
            'figure_cells_outside_frozen_observations': len(rows) - len(frozen),
            'frozen_assay_state_counts': dict(Counter(row[7] for row in frozen)),
            'previously_missing_author_enzyme_header': sorted({enzyme for _, enzyme in previously_unverified}),
            'previously_unverified_count': len(previously_unverified),
            'previously_unverified_figure_states': dict(Counter(STATES[figure[key][0]] for key in previously_unverified)),
            'earlier_cited_study': EARLIER_SOURCE, 'earlier_cited_study_acceptor_numbers': list(range(82, 92)),
            'earlier_cited_study_frozen_positions': len(earlier),
            'earlier_cited_study_figure_states': dict(Counter(row[7] for row in earlier)),
            'earlier_source_download_attempts': relative(EARLIER_ATTEMPTS) if EARLIER_ATTEMPTS.is_file() else None,
            'earlier_cited_study_scope': 'Attribution in Figure S3B only. Original measurements and thresholds were not independently harmonized.',
            'white_interpretation': 'No GAR result is displayed; excluded from experimental negatives.',
            'crosswalk': relative(path), 'crosswalk_sha256': digest(path), 'frozen_observations_modified': False}


if __name__ == '__main__':
    report = reconcile()
    write_json(RECEIPT, report)
    print(json.dumps(report, indent=2))
