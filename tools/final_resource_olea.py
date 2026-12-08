"""Verify the original OleA activity source and its relationship to the frozen panel."""

import ast
import base64
from collections import Counter
import csv
from hashlib import sha1, sha256
from io import StringIO
import json
from math import isclose, isfinite
import re
from zipfile import ZipFile

from tools.benchmark_data_completion import ASSAYS, ROOT, digest, relative, write_csv, write_json


OUTPUT = ROOT / 'results/final_data_completion'
SOURCE_CHECKS = OUTPUT / 'source_checks'
RELEASE = SOURCE_CHECKS / 'A07_original_author_release'
REPOSITORY = 'https://github.com/serina-robinson/thiolase-machine-learning'
COMMIT = '8f24cc82a84a8042ae57898745ccb15df942a3fa'
TREE = 'd241ada0c7e4788b846f21a0529b0f8feca92926'
ARCHIVE = 'thiolase-machine-learning-' + COMMIT
AUTHOR_SUMMARY = 'data/machine_learning/20191218_all_cmpnds_avg_log_slopes_for_modeling.csv'
AUTHOR_FASTA = 'data/alignments/73_OleA_JGI_unaligned.fasta'
PUBLISHER = 'https://academic.oup.com/synbio/article/5/1/ysaa004/5847618'
RECEIPT = OUTPUT / 'a07_original_author_release_receipt.json'


def git_blob_id(data):
    return sha1(f'blob {len(data)}\0'.encode('ascii') + data).hexdigest()


def git_blob(leaf, expected):
    path = SOURCE_CHECKS / f'A07_{leaf}.blob.json.part'
    payload = json.loads(path.read_bytes())
    data = base64.b64decode(payload['content'])
    if len(data) != payload['size'] or payload['sha'] != expected or git_blob_id(data) != expected:
        raise ValueError(f'Unverified public Git blob {leaf}')
    return data


def csv_rows(data):
    return list(csv.DictReader(StringIO(data.decode('utf-8-sig'), newline='')))


def verified_members(archive):
    head = json.loads((SOURCE_CHECKS / 'A07_author_commit.json.part').read_bytes())
    tree = json.loads((SOURCE_CHECKS / 'A07_tree_pinned.json.part').read_bytes())
    if head['sha'] != COMMIT or head['commit']['tree']['sha'] != TREE or tree['sha'] != TREE or tree['truncated']:
        raise ValueError('A07 author archive and recursive Git inventory are from different trees')
    if any(entry['type'] not in ('tree', 'blob') for entry in tree['tree']):
        raise ValueError('A07 inventory has a member type that the ZIP audit does not cover')
    blobs = {entry['path']: entry for entry in tree['tree'] if entry['type'] == 'blob'}
    prefix = ARCHIVE + '/'
    members = [member for member in archive.infolist() if not member.is_dir()]
    if any(not member.filename.startswith(prefix) for member in members):
        raise ValueError('A07 archive member is outside the pinned root directory')
    paths = {member.filename.removeprefix(prefix) for member in members}
    if len(paths) != len(members) or paths != blobs.keys():
        raise ValueError('A07 archive files differ from the non-truncated author Git tree')
    for member in members:
        source = blobs[member.filename.removeprefix(prefix)]
        checksum = sha1(f"blob {source['size']}\0".encode('ascii'))
        with archive.open(member) as stream:
            for data in iter(lambda: stream.read(4 * 1024 * 1024), b''):
                checksum.update(data)
        if member.file_size != source['size'] or checksum.hexdigest() != source['sha']:
            raise ValueError(f'Git blob or ZIP member size differs: {member.filename}')
    return blobs


def original_names(fasta, curator_source, author_organisms):
    # Only decode the published curator's literal mappings. Its scripts are never executed.
    module = ast.parse(curator_source)
    names = {'ORG_RE', 'XC_RE', 'MANUAL_SUBSTITUTIONS', 'TAXON_SUBS', 'SEQ_SUBS', 'COMPOUND_SUBS'}
    settings = {node.targets[0].id: ast.literal_eval(node.value) for node in module.body
                if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                and node.targets[0].id in names}
    if settings.keys() != names:
        raise ValueError('Original curator name and sequence mapping is incomplete')
    records, original_map = {}, {}
    for record in fasta.decode('utf-8-sig').split('>')[1:]:
        header, *lines = record.splitlines()
        sequence = ''.join(lines).strip()
        name = re.sub(settings['ORG_RE'], '', header)
        name = re.sub(settings['XC_RE'], '', name).replace('_', ' ').replace('\ufeff', '').strip()
        for match, mapped in settings['MANUAL_SUBSTITUTIONS'].items():
            name = re.sub(match, mapped, name)
        name = settings['TAXON_SUBS'].get(name, name)
        short_name = ' '.join(name.split()[:2])
        if name in author_organisms:
            author_name = name
        elif short_name in author_organisms:
            author_name = short_name
        elif name == 'Pseudoxanthomonas' and 'Pseudoxanthomonas sp.' in author_organisms:
            author_name = 'Pseudoxanthomonas sp.'
        else:
            raise ValueError(f'No author activity identity for the frozen OleA name: {name}')
        if author_name in original_map:
            raise ValueError(f'Author OleA activity identity is ambiguous: {author_name}')
        curated_sequence = settings['SEQ_SUBS'].get(sequence, sequence)
        records[curated_sequence] = author_name
        original_map[author_name] = sequence
    if len(records) != 73 or set(original_map) != set(author_organisms):
        raise ValueError('Original OleA roster did not map one-to-one to the author activity table')
    return records, original_map, settings['COMPOUND_SUBS']


def reconcile(archive, blobs):
    def from_author(path):
        return archive.read(ARCHIVE + '/' + path)

    with ZipFile(ASSAYS) as frozen:
        def from_frozen(path):
            return frozen.read('A07_OleA/' + path)

        source_summary = from_author(AUTHOR_SUMMARY)
        if source_summary != git_blob('log_slopes', blobs[AUTHOR_SUMMARY]['sha']):
            raise ValueError('Author OleA archive and independently fetched activity table disagree')
        originals = csv_rows(source_summary)
        by_pair = {(row['org'], row['substrate']): (index, float(row['activity']))
                   for index, row in enumerate(originals, start=2)}
        if len(by_pair) != len(originals) or any(not isfinite(value) or value < 0 for _, value in by_pair.values()):
            raise ValueError('Duplicate or invalid author OleA activity row')
        fasta = from_author(AUTHOR_FASTA)
        if fasta != from_frozen('raw/73_OleA_JGI_unaligned.fasta.txt'):
            raise ValueError('Author and frozen raw OleA FASTA bytes differ')
        if from_author('data/enzyme_substrate_activity_data.csv') != from_frozen('raw/enzyme_substrate_activity_data.csv'):
            raise ValueError('Author and frozen raw OleA assay bytes differ')
        curator = git_blob('curator_parser', '9d4d86416a3201209f21b8ac73e86eca75c06e35').decode('utf-8-sig')
        roster, exact, aliases = original_names(fasta, curator, {key[0] for key in by_pair})
        compound_rows = csv_rows(from_frozen('raw/final_15_cmpnds_tested.csv'))
        compounds = {row['SMILES']: aliases.get(row['cmpnd_abbrev'], row['cmpnd_abbrev']).replace(' ', '.')
                     for row in compound_rows}
        if len(compounds) != 15 or set(compounds.values()) != {key[1] for key in by_pair}:
            raise ValueError('OleA substrate abbreviations do not match the independently verified author activity table')
        quantitative = {(row['SEQ'], row['SUBSTRATES']): float(row['log_slope'])
                        for row in csv_rows(from_frozen('goldman_processed/olea.csv'))}
        outcomes = []
        for index, row in enumerate(csv_rows(from_frozen('goldman_processed/olea_binary.csv')), start=2):
            key = row['SEQ'], row['SUBSTRATES']
            name = roster[key[0]]
            source_row, value = by_pair.pop((name, compounds[key[1]]))
            detected = value > 0
            if row['Activity'] not in {'0', '1'} or detected != (row['Activity'] == '1'):
                raise ValueError(f'Frozen OleA classification does not match original author row {source_row}')
            recorded = quantitative.pop(key, None)
            if (recorded is not None) != detected or (detected and not isclose(recorded, value, rel_tol=1e-12)):
                raise ValueError(f'Frozen quantitative OleA row does not match original author row {source_row}')
            outcomes.append({'dataset_id': 'A07', 'frozen_csv_row': index, 'author_csv_row': source_row,
                'assay_status': 'detected' if detected else 'not_detected',
                'published_log_activity_for_detected_pair': value if detected else '',
                'curated_sequence_exactly_matches_author_fasta': key[0] == exact[name],
                'author_fasta_sequence_sha256': sha256(exact[name].encode('ascii')).hexdigest(),
                'curated_sequence_sha256': sha256(key[0].encode('ascii')).hexdigest()})
        if by_pair or quantitative:
            raise ValueError('The A07 audit did not pair all author source rows and quantitative values')
    return outcomes


def main():
    RELEASE.mkdir(exist_ok=True)
    final = RELEASE / (ARCHIVE + '.zip')
    partial = SOURCE_CHECKS / 'A07_source_zip.zip.part'
    candidate = final if final.is_file() else partial
    with ZipFile(candidate) as archive:
        members = verified_members(archive)
        cases = reconcile(archive, members)
    if candidate != final:
        candidate.replace(final)
    counts = Counter(row['assay_status'] for row in cases)
    if counts != {'detected': 550, 'not_detected': 545}:
        raise ValueError('The verified OleA label totals differ from the primary paper')
    output = OUTPUT / 'a07_original_activity_crosscheck.csv'
    write_csv(output, cases)
    receipt = {'repository': REPOSITORY, 'paper': PUBLISHER, 'commit': COMMIT, 'tree': TREE,
               'official_archive_link': f'https://codeload.github.com/serina-robinson/thiolase-machine-learning/zip/{COMMIT}',
               'archive_path': relative(final), 'archive_bytes': final.stat().st_size, 'archive_sha256': digest(final),
               'members_verified_by_zip_crc_and_git_blob': len(members),
               'author_xlsx_members': sum(path.endswith('.xlsx') for path in members),
               'primary_assay_table': AUTHOR_SUMMARY, 'primary_assay_table_git_blob': members[AUTHOR_SUMMARY]['sha'],
               'all_frozen_original_classifications_matched': True, 'assays': len(cases), 'label_counts': counts,
               'quantitative_values_matched_without_treating_zero_as_a_rate': counts['detected'],
               'assays_with_different_curated_sequence_from_primary_fasta':
                   sum(not row['curated_sequence_exactly_matches_author_fasta'] for row in cases),
               'frozen_measurements_and_labels_modified': False, 'complete_reactions_inferred': 0,
               'legacy_curator_rewrite_is_not_proof_of_assay_construct_identity': True,
               'assay_crosscheck_path': relative(output), 'assay_crosscheck_sha256': digest(output)}
    write_json(RECEIPT, receipt)
    print(json.dumps(receipt))


if __name__ == '__main__':
    main()
