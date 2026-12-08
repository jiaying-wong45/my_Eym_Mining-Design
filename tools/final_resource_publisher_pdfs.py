"""Record and verify the ACS publisher and institutional PDF download attempts."""

from io import BytesIO
import json
import re

from tools.benchmark_data_completion import ROOT, digest, write_json
from tools.final_resource_esterase import ARTICLE, AUTHOR_METHODS


SOURCES = ROOT / 'results/final_data_completion/source_checks'
LI_DOI = '10.1021/acscatal.0c01895'
LI_FILENAME = 'cs0c01895_si_001.pdf'
LI_DOWNLOAD = f'https://pubs.acs.org/doi/suppl/{LI_DOI}/suppl_file/{LI_FILENAME}'


def attempt(stem, url):
    headers = (SOURCES / (stem + '.headers')).read_text(encoding='iso-8859-1')
    statuses = re.findall(r'^HTTP/\S+ (\d{3})', headers, re.M)
    body = SOURCES / (stem + '.part')
    return {'url': url, 'http_status': int(statuses[-1]) if statuses else None,
            'response_bytes': body.stat().st_size if body.exists() else 0,
            'response_sha256': digest(body) if body.exists() else ''}


def verify_esterase_pdf():
    from pypdf import PdfReader

    expected = SOURCES / 'A01_Bangor_supporting_information.pdf'
    candidate = SOURCES / 'A01_Bangor_Indexed.part'
    transfer = attempt('A01_Bangor_Indexed', AUTHOR_METHODS.partition('#')[0])
    if transfer['http_status'] != 200:
        raise ValueError('Bangor did not return a successful response')
    path = candidate if candidate.is_file() else expected
    raw = path.read_bytes()
    if not raw.startswith(b'%PDF-') or not raw.rstrip().endswith(b'%%EOF'):
        raise ValueError('A01 university response is not a complete PDF')
    pages = [' '.join((p.extract_text() or '').lower().split()) for p in PdfReader(BytesIO(raw), strict=True).pages]
    if (len(pages) != 25 or not all(pages)
            or 'determinants and prediction of esterase substrate promiscuity patterns' not in pages[0]
            or not all(phrase in pages[9] for phrase in ('total protein', 'wet cell pellet'))
            or not all(phrase in pages[10] for phrase in ('table s4', '5jd4', '5dj3'))
            or 'supporting information references' not in ' '.join(pages[20:])):
        raise ValueError('Downloaded PDF contents do not match the indexed A01 supporting information')
    if path == candidate:
        path.replace(expected)

    receipt = SOURCES / 'A01_publisher_supplement_receipt.json'
    state = json.loads(receipt.read_bytes())
    if state['article_doi'] != ARTICLE:
        raise ValueError('Unexpected paper in the A01 publisher supplement receipt')
    state['downloaded_supporting_pdf'] = True
    state['verified_alternate_supporting_pdf'] = {
        'url': transfer['url'], 'http_status': 200, 'file': expected.name, 'pages': len(pages),
        'bytes': expected.stat().st_size, 'sha256': digest(expected),
        'verification': '25 pages decoded; cover title, assay-specific units, Table S4 and references matched',
        'reason': 'Bangor University author supplement. ACS PDF transfer remained blocked and byte identity is unverified.'}
    write_json(receipt, state)


def record_li_attempts():
    entries = []
    for stem, doi in (('A03_ACS_Main', LI_DOI), ('A03_ACS_DoiSupporting', LI_DOI + '.s001')):
        pending = SOURCES / (stem + '.part')
        final = SOURCES / (stem + '.json')
        document = json.loads((pending if pending.is_file() else final).read_bytes())['message']
        if document['DOI'] != doi:
            raise ValueError('Unexpected DOI in the ACS metadata')
        if doi != LI_DOI and (document['relation']['is-component-of'][0]['id'] != LI_DOI
                               or document['resource']['primary']['URL'] != LI_DOWNLOAD):
            raise ValueError('A03 supporting information DOI is not attached to the expected paper')
        if pending.is_file():
            pending.replace(final)
        entries.append({'path': final.relative_to(ROOT).as_posix(), 'source_url': 'https://api.crossref.org/works/' + doi,
                        'bytes': final.stat().st_size, 'sha256': digest(final)})
    urls = (
        ('A03_ACS_Material', LI_DOWNLOAD),
        ('A03_ACS_SuppData', LI_DOWNLOAD.replace('/doi/', '/acscatalysis/doi/', 1)),
        ('A03_ACS_Platform', f'https://pubs.acs.org/acscatalysis/article-lookup/doi/{LI_DOI}'),
        ('A03_ACS_Modern', f'https://pubs.acs.org/acscatalysis/article/{LI_DOI}'),
        ('A03_Figshare_API', 'https://api.figshare.com/v2/articles?resource_doi=10.1021%2Facscatal.0c01895'),
        ('A03_Figshare_Doi', 'https://acs.figshare.com/doi/' + LI_DOI + '.s001'),
        ('A03_Figshare_DX', 'https://acs.figshare.com/doi/suppl/' + LI_DOI),
        ('A03_CAS_Record', 'https://www.im.cas.cn/kycg/bslw/2020/202510/t20251031_8003818.html'))
    attempts = [attempt(stem, url) for stem, url in urls]
    if any(item['http_status'] == 200 and (SOURCES / (stem + '.part')).read_bytes().startswith(b'%PDF-')
           for (stem, _), item in zip(urls, attempts, strict=True)):
        raise ValueError('A03 PDF response needs verification before it can be recorded')
    write_json(SOURCES / 'A03_publisher_supplement_receipt.json', {'doi': LI_DOI, 'supplement_doi': LI_DOI + '.s001',
        'supplement_filename': LI_FILENAME, 'supplement_url': LI_DOWNLOAD, 'verified_doi_metadata': entries,
        'source_attempts': attempts, 'supplement_pdf_verified': False,
        'reason': 'Publisher and Figshare API returned HTTP 403. Figshare DOI returned an empty HTTP 202. '
                  'The Chinese Academy of Sciences catalog confirms the article DOI but links no supporting PDF.'})


if __name__ == '__main__':
    verify_esterase_pdf()
    record_li_attempts()
