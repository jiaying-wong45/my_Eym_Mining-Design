"""Verify Gao 2014 source tables, native reference sequences, and published clone designs."""

from collections import Counter
from hashlib import sha256
from html.parser import HTMLParser
from io import BytesIO
from itertools import product
import json
import re
from textwrap import wrap
from xml.etree import ElementTree
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE_CHECKS = OUTPUT / 'source_checks'
RECEIPT = OUTPUT / 'a00_gao_primary_source_receipt.json'
CONSTRUCTS = OUTPUT / 'a00_gao_construct_provenance.csv'
TABLES = OUTPUT / 'a00_gao_published_assay_tables.csv'
OPTIMA = OUTPUT / 'a00_gao_supplement_optima.csv'
DESIGN_FASTA = OUTPUT / 'a00_gao_reconstructed_tagged_designs.fasta'
ARTICLE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4248878/'
SUPPLEMENT_FILE = 'JB.02194-14_zjb999093377so1.pdf'
SUPPLEMENT = f'https://pmc.ncbi.nlm.nih.gov/articles/instance/4248878/bin/{SUPPLEMENT_FILE}'
BIOSTUDIES = 'https://www.ebi.ac.uk/biostudies/'
BIOSTUDIES_ACCESSION = 'S-EPMC4248878'
SUPPLEMENT_INDEX = 'supp_196_23_4103__index.html'
EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
PANEL = 'A00_Gao_2014/project_reproduction/gao2014_screening.json'
SOURCES = {
    'article': ('A00_PMC_article', 'html', ARTICLE),
    'protein_genbank': ('A00_GenBank_protein_refs', 'fasta', EUTILS + '?db=protein&id='
        'AEE46907.1,AEE46850.1,AEE44289.1,AEE44608.1,AEE47485.1&rettype=fasta&retmode=text'),
    'protein_refseq': ('A00_RefSeq_protein_refs', 'fasta', EUTILS + '?db=protein&id='
        'WP_013771933.1,WP_013771876.1,WP_013769319.1,WP_013769637.1,WP_013772509.1&rettype=fasta&retmode=text'),
    'protein_xml': ('A00_GenBank_protein_xml', 'xml', EUTILS + '?db=protein&id='
        'AEE46907.1,AEE46850.1,AEE44289.1,AEE44608.1,AEE47485.1&rettype=gb&retmode=xml'),
}
QUERY_NAMES = {
    'cellobiose_hydrolysis': ('Table 4', 'Cellobiose (G2)'),
    'sophorose_hydrolysis': ('Table 4', 'Sophorose'),
    'laminaribiose_hydrolysis': ('Table 4', 'Laminaribiose'),
    'xylobiose_hydrolysis': ('Table 4', 'Xylobiose (X2)'),
    'pnp_beta_glucoside_hydrolysis': ('Table 3', 'p-Nitrophenyl-β-d-glucopyranoside'),
}
CODONS = dict(zip((''.join(bases) for bases in product('TCAG', repeat=3)),
                 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG', strict=True))


class ArticleTables(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tables = []
        self.rows = None
        self.row = None
        self.cell = None
        self.sup = False

    def handle_starttag(self, tag, attrs):
        if tag == 'table' and dict(attrs).get('class') == 'content':
            self.rows = []
        elif tag == 'tr' and self.rows is not None:
            self.row = []
        elif tag in {'th', 'td'} and self.row is not None:
            self.cell = []
        elif tag == 'sup':
            self.sup = True

    def handle_endtag(self, tag):
        if tag in {'th', 'td'} and self.cell is not None:
            self.row.append(' '.join(''.join(self.cell).split()))
            self.cell = None
        elif tag == 'tr' and self.row is not None:
            self.rows.append(self.row)
            self.row = None
        elif tag == 'table' and self.rows is not None:
            self.tables.append(self.rows)
            self.rows = None
        elif tag == 'sup':
            self.sup = False

    def handle_data(self, data):
        if self.cell is not None and not self.sup:
            self.cell.append(data)


def evidence_file(stem, extension, url):
    path = SOURCE_CHECKS / f'{stem}.{extension}'
    pending = path.with_suffix('.part')
    content = (pending if pending.is_file() else path).read_bytes()
    return content, {'source_url': url, 'path': path.relative_to(ROOT).as_posix(), 'bytes': len(content),
                     'sha256': sha256(content).hexdigest(), 'pending': pending}


def fasta_records(content):
    records = {}
    for block in content.decode('ascii').split('>')[1:]:
        header, *lines = block.splitlines()
        key = header.partition(' ')[0]
        sequence = ''.join(lines)
        if key in records or not re.fullmatch('[A-Z]+', sequence):
            raise ValueError('Unexpected or repeated NCBI FASTA entry')
        records[key] = sequence
    if not records:
        raise ValueError('NCBI FASTA response contained no sequence records')
    return records


def read_frozen():
    with ZipFile(ASSAYS) as archive:
        panel = json.loads(archive.read(PANEL))
        snapshots = {}
        for ref in panel['proteins']:
            snapshot = archive.read('A00_Gao_2014/uniprot_snapshots/' + ref['snapshot'])
            record, = json.loads(snapshot)['results']
            if sha256(snapshot).hexdigest() != ref['sha256'] or record['primaryAccession'] != ref['accession']:
                raise ValueError('Frozen UniProt snapshot differs from Gao panel evidence')
            snapshots[ref['snapshot'].partition('.')[0]] = record
    return panel, snapshots


def load_cds(content, locus):
    record = next(entry for entry in content if any(q.findtext('GBQualifier_value') == locus
                                                   for q in entry.findall('.//GBQualifier')))
    qualifiers = {q.findtext('GBQualifier_name'): q.findtext('GBQualifier_value') for q in record.findall('.//GBQualifier')}
    coding = qualifiers['coded_by']
    bounds = re.fullmatch(r'(CP002666\.1):(\d+)\.\.(\d+)', coding.removeprefix('complement(').removesuffix(')'))
    if not bounds or qualifiers['transl_table'] != '11' or qualifiers['locus_tag'] != locus:
        raise ValueError(f'Unexpected GenBank coding coordinates for {locus}')
    chromosome, start, end = bounds.groups()
    reverse = coding.startswith('complement(')
    strand = 2 if reverse else 1
    url = (f'{EUTILS}?db=nuccore&id={chromosome}&rettype=fasta&retmode=text'
           f'&seq_start={start}&seq_stop={end}&strand={strand}')
    sequence, item = evidence_file('A00_cds_' + locus, 'fasta', url)
    header, cds = next(iter(fasta_records(sequence).items()))
    expected_header = f'{chromosome}:{"c" if reverse else ""}{end if reverse else start}-{start if reverse else end}'
    if header != expected_header or len(cds) != int(end) - int(start) + 1 or set(cds) - set('ACGT'):
        raise ValueError(f'NCBI CDS data is inconsistent with the requested {locus} coordinates')
    return record.findtext('GBSeq_accession-version'), cds, item


def translate(sequence):
    if len(sequence) % 3:
        raise ValueError('A00 downloaded coding sequence is not in frame')
    return ''.join(CODONS[sequence[start:start + 3]] for start in range(0, len(sequence), 3))


def reconcile_constructs(primer_table, snapshots, genbank, refseq, coordinates):
    rows = []
    assets = []
    designs = {}
    for forward, reverse in zip(primer_table[2::2], primer_table[3::2], strict=True):
        locus, gene_bp, enzyme, _, orient, published_forward = forward
        if orient != 'Forward' or reverse[-2] != 'Reverse':
            raise ValueError('Unexpected orientation in Gao Table 1')
        snapshot = snapshots[locus]
        accession = snapshot['primaryAccession']
        native = snapshot['sequence']['value']
        genbank_id, native_cds, evidence = load_cds(coordinates, locus)
        evidence['verification'] = 'Taxon genome interval and strand checked; translated CDS matched the protein references'
        assets.append(evidence)
        refseq_id, = [r['id'] for r in snapshot['uniProtKBCrossReferences'] if r['database'] == 'RefSeq']
        translated_native = translate(native_cds)
        if (native != genbank[genbank_id] or native != refseq[refseq_id] or not native.startswith('M')
                or translated_native[1:] != native[1:] + '*' or native_cds[:3] not in {'ATG', 'GTG'}):
            raise ValueError(f'Frozen and primary protein references differ for {locus}')
        forward_sequence = ''.join(published_forward.split()).split('CATATG')[1]
        reverse_sequence = ''.join(reverse[-1].split()).split('AAGCTT')[1]
        tag = forward_sequence[:18]
        anneal = forward_sequence[18:]
        reverse_anchor = reverse_sequence[6:].translate(str.maketrans('ACGT', 'TGCA'))[::-1]
        offsets = [offset for offset in (0, 3) if native_cds.startswith(anneal, offset)]
        reverse_matches = reverse_sequence.startswith('TCATCA') and native_cds[:-3].endswith(reverse_anchor)
        reported_length = int(gene_bp.replace(',', ''))
        design = ''
        if len(offsets) == 1 and reverse_matches and reported_length == len(native_cds) and translate(tag) == 'HHHHHH':
            design = translate('ATG' + tag + native_cds[offsets[0]:-3])
            if '*' in design:
                raise ValueError(f'Unexpected stop in the reconstructed Gao design for {locus}')
            designs[locus] = design
        rows.append({'paper_locus_tag': locus, 'paper_enzyme': enzyme, 'uniprot_reference': accession,
            'uniprot_sequence_version': snapshot['entryAudit']['sequenceVersion'], 'genbank_protein': genbank_id,
            'refseq_protein': refseq_id, 'native_sequence_length': len(native),
            'native_sequence_sha256': sha256(native.encode('ascii')).hexdigest(), 'native_cds_length': len(native_cds),
            'paper_cds_length': reported_length, 'forward_reference_anchor_unique': len(offsets) == 1,
            'reverse_reference_anchor_verified': reverse_matches,
            'native_start_codon_retained_after_tag': offsets[0] == 0 if design else '',
            'designed_construct_status': 'reconstructed_from_published_design' if design else 'published_design_conflicts_with_reference',
            'designed_construct_length': len(design) if design else '',
            'designed_construct_sha256': sha256(design.encode('ascii')).hexdigest() if design else '',
            'evidence_scope': 'Authors report insert sequencing. Original plasmid sequence files and purified proteoform are unavailable.'})
    if set(snapshots) != {row['paper_locus_tag'] for row in rows}:
        raise ValueError('Gao reported clone identities do not match the frozen five-enzyme panel')
    return rows, assets, designs


def verify_publisher_supplement(snapshots, constructs):
    from pypdf import PdfReader

    directory, directory_item = evidence_file('A00_BioStudies_listing', 'json',
                                              f'{BIOSTUDIES}api/v1/studies/{BIOSTUDIES_ACCESSION}')
    document = json.loads(directory)
    listing = {item['path']: item['size'] for item in document['section']['files']}
    if document['accno'] != BIOSTUDIES_ACCESSION or set(listing) != {SUPPLEMENT_FILE, SUPPLEMENT_INDEX}:
        raise ValueError('BioStudies Gao 2014 supplement directory differs from the PMC listing')
    directory_item['verification'] = 'Associated file set agrees with the PMC article'
    prefix = f'{BIOSTUDIES}files/{BIOSTUDIES_ACCESSION}/'
    content, pdf = evidence_file('A00_BioStudies_supplement', 'pdf', prefix + SUPPLEMENT_FILE)
    index, index_item = evidence_file('A00_BioStudies_supp_index', 'html', prefix + SUPPLEMENT_INDEX)
    if (len(content) != listing[SUPPLEMENT_FILE] or len(index) != listing[SUPPLEMENT_INDEX]
            or SUPPLEMENT_FILE.encode('ascii') not in index or not content.startswith(b'%PDF-')
            or not content.rstrip().endswith(b'%%EOF')):
        raise ValueError('BioStudies Gao 2014 supplement differs from the listed length or expected format')
    pages = [page.extract_text() for page in PdfReader(BytesIO(content), strict=True).pages]
    if len(pages) != 4 or 'Table S1' not in pages[0] or 'Fig. S2' not in pages[2]:
        raise ValueError('Unexpected sections in the original Gao 2014 PDF')
    pdf.update(expected_bytes=listing[SUPPLEMENT_FILE], verification='Publisher byte count and all four PDF pages verified')
    index_item.update(expected_bytes=listing[SUPPLEMENT_INDEX], verification='Publisher byte count and PDF link verified')

    # Each alignment block repeats the same four labels before the four sequence rows.
    alignment = []
    lines = [line.strip() for line in pages[2].splitlines()]
    for offset, line in enumerate(lines):
        if re.fullmatch(r'Celf_2783\s+:', line):
            segment = lines[offset + 7]
            if not re.fullmatch('[A-Z-]+', segment):
                raise ValueError('The Gao Figure S2 alignment block layout changed')
            alignment.append(segment)
    if ''.join(alignment).replace('-', '') != snapshots['Celf_2783']['sequence']['value']:
        raise ValueError('The complete native Celf_2783 alignment differs from the frozen UniProt sequence')

    enzyme_ids = {row['paper_enzyme']: row['uniprot_reference'] for row in constructs}
    optimum_rows = []
    for label, ph, temp in re.findall(r'^(Cf\w+)\s+([\d.]+)\s+(\d+)\s*[°o]C\s*$', pages[0], re.M):
        enzyme = 'CfBgl3B' if label == 'CfBlg3B' else label
        optimum_rows.append({'source_table': 'Table S1', 'original_enzyme_label': label, 'paper_enzyme': enzyme,
            'reference_accession': enzyme_ids[enzyme], 'optimum_ph': float(ph),
            'optimum_activity_temperature_c': int(temp), 'endpoint': 'activity optimum on pNP glycosides'})
    if {r['reference_accession'] for r in optimum_rows} != set(enzyme_ids.values()) or len(optimum_rows) != 5:
        raise ValueError('The supplemental optimum measurements do not cover all five assayed enzymes')
    return [directory_item, pdf, index_item], optimum_rows


def extract_assays(tables, constructs):
    enzyme_ids = {row['paper_enzyme']: row['uniprot_reference'] for row in constructs}
    rows = []
    table3 = tables[2]
    table4 = tables[3]
    assays = [('Table 3', table3, 1, [name.split(' (')[1].rstrip(')') for name in table3[1]], 'relative_activity_percent'),
              ('Table 4', table4, 2, table4[1], 'qualitative_tlc_grade')]
    for table, matrix, first, names, endpoint in assays:
        for cells in matrix[2:]:
            for enzyme, value in zip(names, cells[first:], strict=True):
                detected = float(value) > 0 if table == 'Table 3' and value != '—' else '+' in value
                if table == 'Table 4' and value not in {'−', '+', '++', '+++', '+/−'}:
                    raise ValueError('Unknown Gao TLC grade')
                rows.append({'source_table': table, 'source_substrate': cells[0], 'reference_accession': enzyme_ids[enzyme],
                    'endpoint': endpoint, 'source_value': value, 'status': 'detected' if detected else 'not_detected',
                    'source_note': 'transglycosylation also reported' if (cells[0], enzyme) == ('Gentiobiose', 'CfBgl3B') else ''})
    kinetics = []
    for name, km, kcat, specificity in tables[4][1:]:
        if name in enzyme_ids and not any((km, kcat, specificity)):
            accession = enzyme_ids[name]
        else:
            kinetics.append({'source_table': 'Table 5', 'source_substrate': name, 'reference_accession': accession,
                'endpoint': 'kinetic_parameter_triplet', 'source_value': '', 'status': 'quantified' if '±' in kcat else 'unavailable',
                'source_note': '', 'km_mM_reported': km, 'kcat_per_second_reported': kcat,
                'specificity_per_mM_second_reported': specificity})
    return rows, kinetics


def verify_historical(panel, assay_rows, kinetics):
    index = {(r['source_table'], r['source_substrate'], r['reference_accession']): r['status'] for r in assay_rows}
    numbers = {(r['source_substrate'], r['reference_accession']): r['kcat_per_second_reported'] for r in kinetics}
    checked = set()
    count_kcat = 0
    for query in panel['queries']:
        table_and_name = QUERY_NAMES[query['id']]
        for accession, label in query['observations'].items():
            key = (*table_and_name, accession)
            if index[key] != label:
                raise ValueError(f'Gao published label changed for {query["id"]}/{accession}')
            checked.add(key)
        for accession, value in query.get('kcat_s_inv', {}).items():
            actual = numbers['pNP-β-d-glucopyranoside', accession]
            if float(actual.partition(' ± ')[0]) != value:
                raise ValueError(f'Gao published kinetic mean differs for {accession}')
            count_kcat += 1
    return checked, count_kcat


def main():
    assets, payloads = [], {}
    for label, args in SOURCES.items():
        payloads[label], item = evidence_file(*args)
        item['verification'] = 'PMC article identity and HTML table structure checked' if label == 'article' else 'NCBI records decoded and cross-verified'
        assets.append(item)
    html = payloads['article'].decode('utf-8')
    if '10.1128/JB.02194-14' not in html or SUPPLEMENT_FILE not in html:
        raise ValueError('Expected Gao 2014 DOI and supplement name are absent from the PMC article')
    parser = ArticleTables()
    parser.feed(html)
    if tuple(len(table) for table in parser.tables) != (12, 11, 12, 13, 18):
        raise ValueError('Unexpected Gao primary article table inventory')
    panel, snapshots = read_frozen()
    constructs, cds, designs = reconcile_constructs(parser.tables[0], snapshots, fasta_records(payloads['protein_genbank']),
                                                     fasta_records(payloads['protein_refseq']),
                                                     list(ElementTree.fromstring(payloads['protein_xml'])))
    supplements, optima = verify_publisher_supplement(snapshots, constructs)
    assay_rows, kinetics = extract_assays(parser.tables, constructs)
    checked, count_kcat = verify_historical(panel, assay_rows, kinetics)
    for row in assay_rows:
        row['in_frozen_panel'] = (row['source_table'], row['source_substrate'], row['reference_accession']) in checked
    assets.extend(cds + supplements)
    for item in assets:
        pending = item.pop('pending')
        if pending.is_file():
            pending.replace(ROOT / item['path'])
    write_csv(CONSTRUCTS, constructs)
    write_csv(TABLES, assay_rows + kinetics)
    write_csv(OPTIMA, optima)
    lines = [line for locus, design in sorted(designs.items())
             for line in (f'>{locus} reconstructed_published_design', *wrap(design, 70))]
    DESIGN_FASTA.write_text('\n'.join(lines) + '\n', encoding='ascii', newline='\n')
    reconstructable = {r['uniprot_reference'] for r in constructs if r['designed_construct_sha256']}
    receipt = {'dataset_id': 'A00', 'primary_article': ARTICLE, 'verified_source_files': assets,
        'native_references_matching_frozen_uniprot_genbank_and_refseq': len(constructs),
        'published_tagged_designs_reconstructed': len(reconstructable),
        'frozen_observations_with_reconstructable_design': sum(acc in reconstructable for _, _, acc in checked),
        'frozen_observations_labels_checked': len(checked), 'frozen_kcat_means_verified': count_kcat,
        'constructs_with_unresolved_primer_conflicts': [r['paper_locus_tag'] for r in constructs if not r['designed_construct_sha256']],
        'article_screening_observations_by_table': dict(Counter(r['source_table'] for r in assay_rows)),
        'additional_screening_observations_outside_frozen_panel': len(assay_rows) - len(checked),
        'published_kinetic_rows': len(kinetics), 'kinetic_rows_with_reported_values': sum(r['status'] == 'quantified' for r in kinetics),
        'assay_constructs_directly_sequenced_in_current_audit': 0, 'frozen_records_modified': False,
        'supplement_url': SUPPLEMENT, 'supplement_downloaded_and_verified': True,
        'supplement_pdf_pages_verified': 4, 'supplemental_native_celf_2783_figure_matches_frozen': True,
        'supplement_activity_optima_records': len(optima),
        'construct_audit': {'path': CONSTRUCTS.relative_to(ROOT).as_posix(), 'sha256': digest(CONSTRUCTS)},
        'local_reconstructed_construct_fasta': {'path': DESIGN_FASTA.relative_to(ROOT).as_posix(), 'sha256': digest(DESIGN_FASTA)},
        'supplement_optima': {'path': OPTIMA.relative_to(ROOT).as_posix(), 'sha256': digest(OPTIMA)},
        'local_source_table_transcription': {'path': TABLES.relative_to(ROOT).as_posix(), 'sha256': digest(TABLES)}}
    write_json(RECEIPT, receipt)
    print('A00 verified primary tables and historical label scope')


if __name__ == '__main__':
    main()
