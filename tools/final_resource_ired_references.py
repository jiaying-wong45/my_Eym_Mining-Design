"""Verify cited A13 sequence references without inferring experimental constructs."""

from collections import Counter
from hashlib import md5
import json
import re
from xml.etree import ElementTree
from zipfile import is_zipfile

from tools.benchmark_data_completion import ROOT, digest, read_csv, relative, write_csv, write_json
from tools.final_resource_catnip_references import protein_identity, response_headers


OUTPUT = ROOT / 'results/final_data_completion'
SOURCES = OUTPUT / 'source_checks'
CACHE = SOURCES / 'A13_literature_accessions'
RECEIPT = OUTPUT / 'a13_literature_reference_receipt.json'
CROSSWALK = OUTPUT / 'a13_literature_reference_crosswalk.csv'
PANEL_SUPPLEMENT = SOURCES / 'A13_nature_media_supplement.pdf'
PANEL_IDENTITIES = SOURCES / 'A13_identity_table_crosswalk.json'
FRANCE = 'https://pure.manchester.ac.uk/ws/portalfiles/portal/62259565/France_et_al_Dibenzazepines_2017_Supporting_Information_Revisions.pdf'
VELIKOGNE = 'https://doi.org/10.1002/cctc.201800607'
ROIBAN = 'https://chemistry-europe.onlinelibrary.wiley.com/doi/suppl/10.1002/cctc.201701379/supinfo/cctc201701379-sup-0001-misc_information.pdf'
MARSHALL = 'https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41557-020-00606-w/MediaObjects/41557_2020_606_MOESM1_ESM.pdf'
MARSHALL_ARCHIVE = 'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7116802/supplementaryFiles'
MARSHALL_ATTACHMENT = 'EMS114756-supplement-Supplementary_material.pdf'
ZHU = 'https://pubs.acs.org/doi/suppl/10.1021/acscatal.7b02628/suppl_file/cs7b02628_si_001.pdf'
RCSB_API = 'https://data.rcsb.org/rest/v1/core/polymer_entity'
DATABASE_URLS = {
    'uniprot_ired_records.json': 'https://rest.uniprot.org/uniprotkb/search?query=%28accession%3AM4ZS15%20OR%20accession%3AM4ZRJ3%20OR%20accession%3AQ4WDZ8%29&fields=accession%2Csequence%2Clength%2Csequence_version%2Corganism_name%2Cxref_embl%2Cxref_pdb&size=20&format=json',
    'ncbi_ired_records.xml': 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=WP_016644884.1%2CBAM99302.1&rettype=gp&retmode=xml',
    'rcsb_4oqy_entity.json': f'{RCSB_API}/4OQY/1',
    'rcsb_6sle_entity.json': f'{RCSB_API}/6SLE/1',
    'france_2017_supplement.pdf': FRANCE,
    'marshall_2021_pmc_xml.xml': 'https://pmc-oa-opendata.s3.amazonaws.com/PMC7116802.1/PMC7116802.1.xml',
}
ATTEMPTS = (
    ('IR0068', 'roiban_2017_supplement.pdf', ROIBAN),
    ('IR0205', 'marshall_2021_springernature.pdf', MARSHALL),
    ('IR0205', 'marshall_2021_epmc_file.pdf', f'https://europepmc.org/articles/PMC7116802/bin/{MARSHALL_ATTACHMENT}'),
    ('IR0205', 'marshall_2021_epmc_archive.zip', MARSHALL_ARCHIVE),
    ('IR0394|IR0395', 'zhu_2017_supplement.pdf', ZHU),
)


def download_record(name, url, required):
    path = CACHE / name
    part = CACHE / (name + '.part')
    headers_path = path.with_suffix('.headers')
    body = path if path.is_file() else part
    headers = response_headers(headers_path) if headers_path.is_file() else {}
    response = int(headers.get('status', '0'))
    if required and (response != 200 or not body.is_file() or not body.stat().st_size):
        raise ValueError(f'The public reference download is incomplete: {name}')
    return {'official_link': url, 'local_path': relative(body), 'bytes': body.stat().st_size if body.is_file() else 0,
            'sha256': digest(body) if body.is_file() else '', 'http_status': response,
            'database_release': headers.get('x-uniprot-release', ''),
            'headers_sha256': digest(headers_path) if headers_path.is_file() else ''}


def downloaded_sources():
    from pypdf import PdfReader

    files = {name: download_record(name, url, True) for name, url in DATABASE_URLS.items()}
    docs = {name: ROOT / record['local_path'] for name, record in files.items()}
    uniprot = {row['primaryAccession']: row for row in json.loads(docs['uniprot_ired_records.json'].read_bytes())['results']}
    if set(uniprot) != {'M4ZS15', 'M4ZRJ3', 'Q4WDZ8'} or not files['uniprot_ired_records.json']['database_release']:
        raise ValueError('UniProt did not return exactly the three cited items and its release marker')
    expected_organisms = {'M4ZS15': 'Streptomyces sp. GF3546', 'M4ZRJ3': 'Streptomyces sp. GF3587',
                          'Q4WDZ8': 'Aspergillus fumigatus'}
    sequences, references = {}, {}
    for key, row in uniprot.items():
        if not row['organism']['scientificName'].startswith(expected_organisms[key]):
            raise ValueError(f'The UniProt source taxon differs from the publication: {key}')
        seq = row['sequence']
        sequences[key] = seq['value']
        references[key] = {**protein_identity(seq['value'], seq['length'], seq['md5']), 'reference_accession': key,
                          'reference_sequence_version': row['entryAudit']['sequenceVersion'],
                          'reference_source': f'https://www.uniprot.org/uniprotkb/{key}/entry'}

    ncbi = {}
    for entry in ElementTree.parse(docs['ncbi_ired_records.xml']).getroot().findall('GBSeq'):
        key = entry.findtext('GBSeq_accession-version', '')
        seq = entry.findtext('GBSeq_sequence', '').upper()
        if key in ncbi:
            raise ValueError(f'GenBank returned a duplicate versioned protein record: {key}')
        ncbi[key] = entry
        sequences[key] = seq
        references[key] = {**protein_identity(seq, int(entry.findtext('GBSeq_length'))), 'reference_accession': key,
                           'reference_sequence_version': key.rsplit('.', 1)[1],
                           'reference_source': f'https://www.ncbi.nlm.nih.gov/protein/{key}'}
    if set(ncbi) != {'WP_016644884.1', 'BAM99302.1'} or sequences['BAM99302.1'] != sequences['M4ZRJ3']:
        raise ValueError('RefSeq and GenBank accession verification failed')
    if (ncbi['WP_016644884.1'].findtext('GBSeq_organism') != 'Streptomyces aurantiacus'
            or ncbi['BAM99302.1'].findtext('GBSeq_organism') != 'Streptomyces sp. GF3587'
            or not any(item['database'] == 'EMBL' and item['id'] == 'AB747176'
                       for item in uniprot['M4ZRJ3']['uniProtKBCrossReferences'])):
        raise ValueError('The versioned reference taxa or published GF3587 CDS cross-reference differ')

    for pdb_id, accession in (('4OQY', 'M4ZS15'), ('6SLE', 'Q4WDZ8')):
        entry = json.loads(docs[f'rcsb_{pdb_id.lower()}_entity.json'].read_bytes())
        names = entry['rcsb_polymer_entity_container_identifiers']
        chain_sequence = ''.join(entry['entity_poly']['pdbx_seq_one_letter_code_can'].split())
        if names['entry_id'] != pdb_id or names['uniprot_ids'] != [accession] or chain_sequence != sequences[accession]:
            raise ValueError(f'PDB entity, accession, or full sequence differs for {pdb_id}')

    pdf = docs['france_2017_supplement.pdf']
    parsed = PdfReader(pdf, strict=True)
    page = ' '.join(parsed.pages[3].extract_text().split())
    if (len(parsed.pages) != 43 or not pdf.read_bytes().rstrip().endswith(b'%%EOF')
            or 'IR92 Streptomyces aurantiacus WP_016644884 IR_7' not in page):
        raise ValueError('The original France supplement does not contain the cited IR_7 accession')
    marshall = docs['marshall_2021_pmc_xml.xml'].read_bytes()
    article = ElementTree.fromstring(marshall)
    attachment = '{http://www.w3.org/1999/xlink}href'
    if (md5(marshall, usedforsecurity=False).hexdigest() != '46e1bf0c31fe28fd2e570c7f779c7c0d'
            or not any(node.get(attachment) == MARSHALL_ATTACHMENT for node in article.iter('media'))):
        raise ValueError('The NIH XML snapshot differs from its archive listing or lacks the attachment metadata')
    for name, record in files.items():
        if docs[name].name.endswith('.part'):
            final = CACHE / name
            docs[name].rename(final)
            record['local_path'] = relative(final)
    return files, references


def run():
    from pypdf import PdfReader

    previous = json.loads((OUTPUT / 'a13_construct_sequence_availability.json').read_bytes())
    panel = json.loads(PANEL_IDENTITIES.read_bytes())
    reference_ids = {
        'IR0041': ('Q4WDZ8', 'https://www.rcsb.org/structure/6SLE', 'PDB 6SLE and UniProt full sequence match'),
        'IR0107': ('M4ZS15', VELIKOGNE, 'Velikogne Table 1 and full sequence match to PDB 4OQY'),
        'IR0392': ('WP_016644884.1', FRANCE, 'France Table of IRED Identities and versioned RefSeq record'),
        'IR0393': ('M4ZRJ3', VELIKOGNE, 'Velikogne Table 1 and full sequence match to GenBank BAM99302.1'),
    }
    article_refs = {'IR0041': '11', 'IR0068': '8', 'IR0107': '4', 'IR0205': '12', 'IR0392': '2', 'IR0393': '4',
                    'IR0394': '9', 'IR0395': '9'}
    unresolved_sources = {'IR0068': ROIBAN, 'IR0205': 'https://doi.org/10.1038/s41557-020-00606-w',
                          'IR0394': ZHU, 'IR0395': ZHU}
    sources, references = downloaded_sources()
    trial = []
    for ids, name, url in ATTEMPTS:
        record = download_record(name, url, False) | {'applies_to': ids, 'archive_verified': False}
        path = ROOT / record['local_path']
        if record['http_status'] == 200 and path.is_file():
            with path.open('rb') as response:
                pdf_payload = response.read(5) == b'%PDF-'
            if pdf_payload or is_zipfile(path):
                raise ValueError('A historical supplement is available and requires a source review')
            if url == MARSHALL_ARCHIVE:
                root = ElementTree.parse(path).getroot()
                record['response_message'] = root.findtext('errMsg', '')
        trial.append(record)

    pdf = PdfReader(PANEL_SUPPLEMENT, strict=True)
    pages = {i: pdf.pages[i - 1].extract_text(extraction_mode='layout') for i in (62, 63)}
    crosswalk = []
    for item in previous['panel_ids']:
        key, page = item['panel_id'], item['publication_appendix_page']
        row, = [line for line in pages[page].splitlines() if re.match(rf'^\s*{key}\b', line)]
        if (row.split()[-1] if key in article_refs else '') != article_refs.get(key, ''):
            raise ValueError(f'The source bibliography index differs for {key}')
        if item['source_alias'] != panel[key]['source_alias_and_organism']:
            raise ValueError(f'The recorded source alias differs for {key}')
        record = {'panel_id': key, 'assay_rows': item['assay_rows'], 'source_alias': item['source_alias'],
                  'source_pdf_page': page, 'source_reference_number': article_refs.get(key, ''),
                  'exact_assayed_construct_verified': False}
        if key in reference_ids:
            accession, link, proof = reference_ids[key]
            record.update(reference_status='verified_public_reference', literature_source=link, evidence=proof,
                          **references[accession])
        elif key in unresolved_sources:
            record.update(reference_status='cited_reference_attachment_unverified', literature_source=unresolved_sources[key],
                          evidence='Panel alias traced to its original citation; no unique sequence linked by the available files.')
        else:
            record.update(reference_status='source_organism_only',
                          evidence='Table S30 has a source organism but no literature alias, accession or reference number.')
        crosswalk.append(record)
    write_csv(CROSSWALK, crosswalk)
    counts = Counter(row['reference_status'] for row in crosswalk)
    observations = Counter()
    for row in crosswalk:
        observations[row['reference_status']] += row['assay_rows']
    receipt = {'dataset_id': 'A13', 'source_panel_supplement': relative(PANEL_SUPPLEMENT),
               'source_panel_supplement_sha256': digest(PANEL_SUPPLEMENT), 'crosswalk': relative(CROSSWALK),
               'crosswalk_sha256': digest(CROSSWALK), 'panel_ids_by_status': dict(counts),
               'assay_rows_by_status': dict(observations), 'expected_original_panel_ids': len(panel),
               'exact_assayed_constructs_verified': 0, 'verified_reference_files': sources, 'attempts': trial}
    write_json(RECEIPT, receipt)
    print(json.dumps({'panel_ids_by_status': counts, 'assay_rows_by_status': observations,
                      'verified_reference_files': len(sources)}, indent=2))


def verified_references():
    if not RECEIPT.is_file():
        return {}
    receipt = json.loads(RECEIPT.read_bytes())
    for key in ('source_panel_supplement', 'crosswalk'):
        if digest(ROOT / receipt[key]) != receipt[f'{key}_sha256']:
            raise ValueError(f'A13 reference evidence differs from the verified {key}')
    for item in receipt['verified_reference_files'].values():
        path = ROOT / item['local_path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'A13 verified reference file differs from its receipt: {path.name}')
    if receipt['exact_assayed_constructs_verified']:
        raise ValueError('The literature lookup cannot certify experimental constructs')
    return receipt


if __name__ == '__main__':
    run()
