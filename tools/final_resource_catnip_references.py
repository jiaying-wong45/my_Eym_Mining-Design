"""Validate the public reference accessions listed in the CATNIP enzyme workbook."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256
import json
import re
import subprocess
from urllib.parse import urlencode
from xml.etree import ElementTree

from tools.benchmark_data_completion import ROOT, digest, read_csv, relative, write_csv, write_json
from tools.final_resource_catnip_constructs import OUTPUT, RECEIPT as CONSTRUCT_EVIDENCE, SOURCES


CACHE = SOURCES / 'A12_reference_accessions'
RECEIPT = OUTPUT / 'a12_catnip_reference_accession_receipt.json'
CROSSWALK = OUTPUT / 'a12_catnip_reference_accession_crosswalk.csv'
UNIPROT_BASE = 'https://rest.uniprot.org'
NCBI_BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
UNIPROT_ID = re.compile(r'(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})')
UNIPARC_ID = re.compile(r'UPI[0-9A-F]{10}')
GENBANK_ID = re.compile(r'[A-Z]{3}[0-9]{5,7}(?:\.[0-9]+)?')
AA = re.compile(r'[ACDEFGHIKLMNPQRSTVWYXBZOUJ]+')


def namespace(accession):
    for pattern, kind in ((UNIPROT_ID, 'uniprotkb'), (UNIPARC_ID, 'uniparc'), (GENBANK_ID, 'ncbi_protein')):
        if pattern.fullmatch(accession):
            return kind
    return ''


def search_url(database, field, accessions):
    query = '(' + ' OR '.join(f'{field}:{accession}' for accession in accessions) + ')'
    params = {'query': query, 'size': 250, 'format': 'json'}
    if database == 'uniprotkb':
        params['fields'] = 'accession,organism_name,organism_id,sequence,length,sequence_version'
    return f'{UNIPROT_BASE}/{database}/search?{urlencode(params)}'


def response_headers(path):
    headers = {}
    for line in path.read_text(encoding='latin-1').splitlines():
        if line.startswith('HTTP/'):
            headers = {'status': line.split()[1]}
        elif ':' in line:
            name, value = line.split(':', 1)
            headers[name.lower()] = value.strip()
    return headers


def collect(request, download):
    code, database, url, accessions = request
    extension = 'xml' if database == 'ncbi_protein' else 'json'
    body = CACHE / f'{code}.{extension}'
    headers_path = CACHE / f'{code}.headers'
    verified_name = CACHE / f'{code}.response.json'
    attempt_path = CACHE / f'{code}.last_attempt.json'
    if verified_name.is_file() or attempt_path.is_file():
        meta = json.loads((verified_name if verified_name.is_file() else attempt_path).read_bytes())
        if (meta['official_link'] != url or meta['requested_accessions'] != accessions
                or (digest(body) if body.is_file() else None) != meta['sha256']
                or (digest(headers_path) if headers_path.is_file() else None) != meta['headers_sha256']):
            raise ValueError(f'Stored response identity differs for {code}')
        if meta['http_status'] == 200 and meta['curl_exit'] == 0 and meta['bytes'] and not meta['next_page']:
            return meta, body
    if not download:
        raise ValueError(f'No verified response for {code}; obtain it with --download')

    attempt = subprocess.run(['curl.exe', '--location', '--silent', '--show-error', '--connect-timeout', '8',
        '--max-time', '22', '--retry', '2', '--retry-max-time', '48', '--max-filesize', '5000000',
        '--dump-header', str(headers_path), '--output', str(body), '--write-out', '%{http_code}', url],
        capture_output=True, check=False, timeout=78)
    headers = response_headers(headers_path) if headers_path.is_file() else {}
    meta = {'database': database, 'official_link': url, 'requested_accessions': accessions,
            'curl_exit': attempt.returncode, 'http_status': int(attempt.stdout.strip() or b'0'),
            'database_release': headers.get('x-uniprot-release', ''), 'total_results': headers.get('x-total-results'),
            'next_page': headers.get('link', ''), 'headers_sha256': digest(headers_path) if headers_path.is_file() else None,
            'local_path': relative(body), 'bytes': body.stat().st_size if body.is_file() else 0,
            'sha256': digest(body) if body.is_file() else None}
    write_json(attempt_path, meta)
    print(f'{code} HTTP={meta["http_status"]} curl={attempt.returncode} bytes={meta["bytes"]}', flush=True)
    if attempt.returncode or meta['http_status'] != 200 or not meta['bytes'] or meta['next_page']:
        raise ValueError(f'Database response was incomplete for {code}; inspect the saved attempt')
    return meta, body


def protein_identity(value, length, expected_md5=None):
    if len(value) != length or not AA.fullmatch(value):
        raise ValueError('A database protein sequence differs from its declared length or alphabet')
    content = value.encode('ascii')
    if expected_md5 and md5(content, usedforsecurity=False).hexdigest() != expected_md5.lower():
        raise ValueError('UniProt sequence MD5 does not match the response declaration')
    return {'reference_length': length, 'reference_sequence_sha256': sha256(content).hexdigest()}


def parse_records(meta, body):
    hits = {}
    db = meta['database']
    accessions = set(meta['requested_accessions'])
    if db == 'ncbi_protein':
        nodes = ElementTree.parse(body).getroot().findall('GBSeq')
        for entry in nodes:
            accession = entry.findtext('GBSeq_accession-version', '')
            key = accession.split('.')[0]
            if not re.fullmatch(GENBANK_ID, accession) or key not in accessions or key in hits:
                raise ValueError('NCBI returned an unexpected or duplicated versioned accession')
            hits[key] = {'reference_accession': accession, 'reference_sequence_version': accession.rsplit('.', 1)[-1],
                **protein_identity(entry.findtext('GBSeq_sequence', '').upper(), int(entry.findtext('GBSeq_length'))),
                'reference_source': f'https://www.ncbi.nlm.nih.gov/protein/{accession}'}
        if not hits:
            raise ValueError('A successful NCBI response contained no identifiable protein document')
        return hits

    entries = json.loads(body.read_bytes())['results']
    if meta['total_results'] is None or len(entries) != int(meta['total_results']) or not meta['database_release']:
        raise ValueError(f'{db} catalogue response does not cover its declared results or release')
    for entry in entries:
        key = entry['primaryAccession' if db == 'uniprotkb' else 'uniParcId']
        if key in hits or key not in accessions:
            raise ValueError(f'{db} returned a duplicate or unrelated accession: {key}')
        if db == 'uniprotkb' and entry['entryType'] == 'Inactive':
            archive = entry.get('extraAttributes', {}).get('uniParcId', '')
            if archive and not UNIPARC_ID.fullmatch(archive):
                raise ValueError('UniProt attached an invalid reference archive identifier')
            hits[key] = {'inactive_uniprot_reason': entry['inactiveReason']['inactiveReasonType'],
                         'linked_uniparc_id': archive}
            continue
        version = entry['entryAudit']['sequenceVersion'] if db == 'uniprotkb' else 'stable_UniParc_sequence'
        hits[key] = {'reference_accession': key, 'reference_sequence_version': version,
            **protein_identity(entry['sequence']['value'], entry['sequence']['length'], entry['sequence']['md5']),
            'reference_source': f'https://www.uniprot.org/{db}/{key}'}
    return hits


def checked_records(request, download):
    meta, body = collect(request, download)
    entries = parse_records(meta, body)
    write_json(CACHE / f'{request[0]}.response.json', meta)
    return {**meta, 'returned_unique_accessions': len(entries)}, entries


def verified_references():
    if not RECEIPT.is_file():
        return {}
    receipt = json.loads(RECEIPT.read_bytes())
    for key in ('original_source_crosswalk', 'reference_crosswalk'):
        if digest(ROOT / receipt[key]) != receipt[f'{key}_sha256']:
            raise ValueError(f'The CATNIP reference receipt disagrees with {key}')
    for response in receipt['database_responses']:
        path = ROOT / response['local_path']
        if path.stat().st_size != response['bytes'] or digest(path) != response['sha256']:
            raise ValueError(f'The CATNIP source response differs from the verified file {path.name}')
    if receipt['exact_experimental_constructs_certified']:
        raise ValueError('The reference lookup cannot certify exact experimental constructs')
    return receipt


def run(download):
    source = json.loads(CONSTRUCT_EVIDENCE.read_bytes())
    input_table = ROOT / source['crosswalk_path']
    if digest(input_table) != source['crosswalk_sha256']:
        raise ValueError('The exact panel identifiers differ from the verified original workbook crosswalk')
    panel = read_csv(input_table)
    requests = []
    accessions_by_db = {}
    for db, field in (('uniprotkb', 'accession'), ('uniparc', 'upi'), ('ncbi_protein', '')):
        keys = sorted({row['listed_accession'].strip() for row in panel if namespace(row['listed_accession'].strip()) == db})
        accessions_by_db[db] = len(keys)
        for offset in range(0, len(keys), 16):
            batch = keys[offset:offset + 16]
            url = (f'{NCBI_BASE}?{urlencode(dict(db="protein", id=",".join(batch), rettype="gp", retmode="xml"))}'
                   if db == 'ncbi_protein' else search_url(db, field, batch))
            requests.append((f'{db}_{offset//16 + 1:02d}', db, url, batch))

    CACHE.mkdir(parents=True, exist_ok=True)
    receipts, hits = [], {}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for meta, entries in pool.map(lambda request: checked_records(request, download), requests):
            hits.update(entries)
            receipts.append(meta)
    archived = {key: record['linked_uniparc_id'] for key, record in hits.items() if record.get('linked_uniparc_id')}
    missing_archives = sorted(set(archived.values()) - hits.keys())
    for offset in range(0, len(missing_archives), 16):
        batch = missing_archives[offset:offset + 16]
        meta, entries = checked_records((f'uniparc_inactive_{offset//16 + 1:02d}', 'uniparc',
                                         search_url('uniparc', 'upi', batch), batch), download)
        hits.update(entries)
        receipts.append(meta)
    for key, archive in archived.items():
        if archive in hits:
            hits[key].update(hits[archive])
    if len({row['database_release'] for row in receipts if row['database_release']}) != 1:
        raise ValueError('Database release changed during the reference lookup')

    evidence = []
    for row in panel:
        key = row['listed_accession'].strip()
        record = hits.get(key, {})
        if 'reference_sequence_sha256' in record:
            status = 'verified_public_reference'
        elif not key:
            status = 'no_accession_in_author_table'
        elif record.get('inactive_uniprot_reason'):
            status = 'inactive_accession_without_verified_archive'
        else:
            status = 'accession_not_returned'
        evidence.append({**row, 'normalized_accession': key, 'reference_database': namespace(key),
                         'reference_status': status, **record})
    fields = [*panel[0], 'normalized_accession', 'reference_database', 'reference_status', 'reference_accession',
              'reference_sequence_version', 'reference_length', 'reference_sequence_sha256', 'reference_source',
              'inactive_uniprot_reason', 'linked_uniparc_id']
    write_csv(CROSSWALK, evidence, fields)
    by_status = Counter(row['reference_status'] for row in evidence)
    assay_scope = Counter()
    for row in evidence:
        assay_scope[row['reference_status']] += int(row['assay_rows'])
    result = {'dataset_id': 'A12', 'original_source_crosswalk': relative(input_table),
        'original_source_crosswalk_sha256': source['crosswalk_sha256'], 'reference_crosswalk': relative(CROSSWALK),
        'reference_crosswalk_sha256': digest(CROSSWALK), 'distinct_requested_accessions_by_database': accessions_by_db,
        'enzyme_ids_by_status': dict(by_status), 'observations_by_status': dict(assay_scope),
        'distinct_verified_reference_sequences': len({row['reference_sequence_sha256'] for row in evidence
                                                      if 'reference_sequence_sha256' in row}),
        'retired_uniprot_accessions_with_archive_reference': sum('reference_sequence_sha256' in hits[key] for key in archived),
        'missing_published_identifiers_by_repository': dict(Counter(row['repository'] for row in evidence
                                                                  if not row['normalized_accession'])),
        'public_accessions_not_returned': sorted({row['normalized_accession'] for row in evidence
                                                if row['normalized_accession'] and row['reference_status'] != 'verified_public_reference'}),
        'database_responses': receipts, 'exact_experimental_constructs_certified': 0,
        'scope': 'Reference sequences by author-listed accession. Experimental constructs are uncertified.'}
    write_json(RECEIPT, result)
    print(json.dumps({'enzyme_ids_by_status': by_status, 'observations_by_status': assay_scope,
                      'database_response_count': len(receipts), 'reference_sequences': len(hits)}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--download', action='store_true', help='Download exact-accession catalogue responses if missing')
    run(parser.parse_args().download)
