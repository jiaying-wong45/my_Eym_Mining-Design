"""Trace A03 observations to the assay table published by the study's authors in CN111951898."""

from base64 import b64decode
from collections import Counter
from decimal import Decimal
from hashlib import md5, sha256
import json
import re

from tools.benchmark_data_completion import digest, read_csv, relative, write_csv, write_json
from tools.final_resource_aminotransferase import CROSSWALK as CURATOR_CROSSWALK
from tools.final_resource_data import OUTPUT, SOURCE_CHECKS


CACHE = SOURCE_CHECKS / 'A03_alternate_filing'
RECEIPT = OUTPUT / 'a03_patent_source_receipt.json'
ACCESSIONS = OUTPUT / 'a03_patent_accession_crosswalk.csv'
OBSERVATIONS = OUTPUT / 'a03_patent_activity_crosswalk.csv'
DOWNLOADS = {
    'CN111951898A': ('https://patentimages.storage.googleapis.com/7d/8e/da/4dd0b77e13ab5a/CN111951898A.pdf',
                     'a497100e8ec125bac3909880282b254c19655e69508b6790f65d64cb5fbe54a7'),
    'CN111951898B': ('https://patentimages.storage.googleapis.com/73/be/1f/e30784366ccea6/CN111951898B.pdf',
                     '6635dd122739e8acc03ea805e02524248b1b28dc284fbccf80b93c6d323adcb1'),
}

# Transcribed from the figures for tables 2 and 3, printed pages 6 and 7.
# Both editions were visually checked. L encodes the printed notation <10^-2.
REFERENCES = '''
EcAspAT P00509
AspAT2 A0A174XK40
EcARAT P04693
ARAT2 A0A3N0RMA5
EcAlaAT1 P0A959
EcAlaAT2 P77434
AlaAT3 A0A1V5QZC2
AlaAT4 A0A1V6E619
AlaAT5 A0A1V5XKX3
AlaAT6 A0A1Q9NYW4
AlaAT7 A0A3N6GUH8
AlaAT8 A0A2P2E843
ATI1 A0A2X4NP25
ATI2 A0A1H2VL18
ATI3 A0A2E2G1Z0
'''
SUBSTRATES = 'Gly Ala Val Leu Ile Phe Tyr Trp Ser Thr Cys Met Asn Gln Asp Lys Arg His'.split()
ACTIVITIES = '''
EcAspAT  L .03 L .04 L 117.6 4.4 5.5 L      L L 1.5 .08 L 36.5 L L L
AspAT2   L L L .3 .2 L L L L               L L L L L L L L L
EcARAT   L .07 .2 .5 .3 50.2 .2 8.4 L      L L 55.3 .7 .07 80.1 L L 9.5
ARAT2    L L L 4.0 L 40.3 156.1 10.9 L     L L 48.1 .8 .1 41.2 L L 3.6
EcAlaAT1 L .3 L L L L L L L                L L L L L .06 L L L
EcAlaAT2 L 2.3 .01 .01 .02 L L L .02      L L L L .01 .04 L L L
AlaAT3   L 310.2 L L L L L L .06           L L L L .2 L L L L
AlaAT4   .04 190.7 L L L L L L .3          L L L L .1 .2 L L L
AlaAT5   .08 171.1 L L L L L L .4          L L L L .1 .2 L L L
AlaAT6   L 264.2 L L L L L L .07           L L L L L L L L L
AlaAT8   L .05 L L L L L L L               L L L L L L L L L
ATI1     L 1.1 L L L .02 L L L             L L L L .09 L L L L
ATI3     L .2 L L L L L L L                L L L L L L L L L
'''
LIMIT = Decimal('0.01')


def verify_patents():
    from pypdf import PdfReader

    assets = []
    for name, (url, sha) in DOWNLOADS.items():
        path = CACHE / f'{name}.pdf'
        source = path if path.exists() else path.with_suffix('.pdf.part')
        if digest(source) != sha:
            raise ValueError(f'{name} differs from the independently downloaded file')
        headers = CACHE / f'{name}.headers'
        recorded_md5 = ''
        if headers.is_file():
            response = headers.read_text(encoding='latin-1')
            hashes = re.findall(r'^x-goog-hash: md5=(\S+)', response, flags=re.MULTILINE | re.IGNORECASE)
            sizes = re.findall(r'^Content-Length: (\d+)', response, flags=re.MULTILINE | re.IGNORECASE)
            if not hashes or not sizes or int(sizes[-1]) != source.stat().st_size:
                raise ValueError(f'{name} is missing valid transfer size or MD5 metadata')
            recorded_md5 = b64decode(hashes[-1]).hex()
            if md5(source.read_bytes()).hexdigest() != recorded_md5:
                raise ValueError(f'{name} fails the repository MD5 check')
        pdf = PdfReader(source, strict=True)
        cover = ''.join(pdf.pages[0].extract_text().split())
        if len(pdf.pages) != 10 or name not in cover:
            raise ValueError(f'Unexpected patent identity or page count for {name}')
        images = {str(page): [sha256(img.data).hexdigest() for img in pdf.pages[page - 1].images
                              if img.image.width > 800] for page in (6, 7)}
        if {key: len(value) for key, value in images.items()} != {'6': 1, '7': 3}:
            raise ValueError(f'Missing accession or activity table images in {name}')
        if source != path:
            source.rename(path)
        assets.append({'resource': name + '.pdf', 'official_link': url, 'local_path': relative(path),
                       'bytes': path.stat().st_size, 'sha256': sha, 'repository_md5': recorded_md5,
                       'pages': len(pdf.pages), 'table_image_sha256_by_page': images})
    return assets


def reconcile_patent(curator_records):
    index = {(row['protein_label'], row['substrate_name_in_table']): row for row in curator_records}
    references = dict(line.split() for line in REFERENCES.strip().splitlines())
    observed_proteins = set()
    rows = []
    for line in ACTIVITIES.strip().splitlines():
        protein, *values = line.split()
        observed_proteins.add(protein)
        for substrate, reported in zip(SUBSTRATES, values, strict=True):
            record = index[protein, substrate]
            if record['reference_accession'] != references[protein]:
                raise ValueError(f'Accession disagreement for assay {protein}/{substrate}')
            curator = Decimal(record['curator_raw_specific_activity'])
            if reported == 'L':
                outcome = 'within_published_upper_bound' if curator < LIMIT else 'curator_value_exceeds_reported_bound'
            else:
                outcome = 'exact_reported_value' if curator == Decimal(reported) else 'reported_number_differs'
            rows.append({'reference_accession': references[protein], 'protein_label': protein, 'substrate': substrate,
                         'patent_citation': 'CN111951898A/B, table 3, page 7', 'units': 'U/mg',
                         'patent_value': '<0.01' if reported == 'L' else str(Decimal(reported)),
                         'patent_measurement_kind': 'strict_upper_bound' if reported == 'L' else 'reported_numeric',
                         'frozen_workbook_cell': record['workbook_cell'],
                         'frozen_curator_value': record['curator_raw_specific_activity'],
                         'frozen_curator_label': record['curator_binary_label'], 'comparison': outcome})
    if len(rows) != 234 or len(observed_proteins) != 13 or len(index) != len(curator_records):
        raise ValueError('Unexpected activity matrix dimensions or duplicate curator keys')
    accessions = [{'patent_citation': 'CN111951898A/B, table 2, page 6', 'protein_label': name,
                   'patent_reference_accession': accession,
                   'activity_table_presence': 'measured' if name in observed_proteins else 'not_measured_expression_failure',
                   'matching_frozen_rows': sum(row['protein_label'] == name and row['reference_accession'] == accession
                                               for row in curator_records),
                   'assayed_construct_full_sequence_confirmed': False}
                  for name, accession in references.items()]
    return accessions, rows


def audited_source_requests():
    routes = (
        ('silverchair_issue', 'https://pubs.acs.org/accacs/issue/10/14'),
        ('silverchair_doi', 'https://pubs.acs.org/accacs/article-lookup/doi/10.1021/acscatal.0c01895'),
        ('openalex', 'https://api.openalex.org/works/https://doi.org/10.1021/acscatal.0c01895'),
    )
    requests = []
    for stem, url in routes:
        file = CACHE / f'{stem}.part'
        headers = CACHE / f'{stem}.headers'
        if file.is_file() and headers.is_file():
            statuses = re.findall(r'^HTTP/\S+ (\d{3})', headers.read_text(encoding='latin-1'), flags=re.MULTILINE)
            requests.append({'url': url, 'http_status': int(statuses[-1]) if statuses else None,
                             'response_bytes': file.stat().st_size, 'response_sha256': digest(file)})
            if stem == 'openalex' and requests[-1]['http_status'] == 200:
                metadata = json.loads(file.read_bytes())
                requests[-1].update({'indexed_work': metadata['id'], 'listed_locations': metadata['locations_count'],
                                     'full_text_repository_listed': metadata['open_access']['any_repository_has_fulltext']})
    return requests


def main():
    assets = verify_patents()
    accessions, rows = reconcile_patent(read_csv(CURATOR_CROSSWALK))
    write_csv(ACCESSIONS, accessions)
    write_csv(OBSERVATIONS, rows)
    write_json(RECEIPT, {
        'journal_article': 'https://doi.org/10.1021/acscatal.0c01895',
        'patent_public_record': 'https://patents.google.com/patent/CN111951898B/zh',
        'relationship': 'Four common authors/inventors and same applicant institution; the patent cites the journal paper.',
        'verified_patent_assets': assets, 'primary_journal_supplement_verified': False,
        'additional_original_source_search': audited_source_requests(),
        'transcription': 'Read printed Tables 2 and 3 in both downloaded editions; no OCR-derived guesses.',
        'accession_rows': len(accessions), 'activity_rows_matched_by_accession_and_substrate': len(rows),
        'frozen_curator_rows_outside_patent_activity_table': 450 - len(rows),
        'assayed_construct_full_sequences_verified': 0,
        'activity_rows_by_measurement_kind': Counter(row['patent_measurement_kind'] for row in rows),
        'comparisons': Counter(row['comparison'] for row in rows),
        'accession_crosswalk': {'path': relative(ACCESSIONS), 'sha256': digest(ACCESSIONS)},
        'observation_crosswalk': {'path': relative(OBSERVATIONS), 'sha256': digest(OBSERVATIONS)},
    })
    print(Counter(row['comparison'] for row in rows))


if __name__ == '__main__':
    main()
