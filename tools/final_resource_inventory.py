"""Join published file checks, repaired assay records, and model input validation."""

from collections import Counter, defaultdict
import csv
from hashlib import file_digest
import json
from pathlib import Path, PurePosixPath
import re
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile

from tools.benchmark_data_completion import ARCHIVES, ASSAYS, AUDIT, DATASETS, ROOT, digest, read_csv, write_csv, write_json
from tools.final_resource_a02 import AUTHOR_BLOBS
from tools.final_resource_aminotransferase import CROSSWALK as A03_CURATOR_CROSSWALK, RECEIPT as A03_CURATOR_RECEIPT
from tools.final_resource_bkace import PANEL_AUDIT as BKACE_PANEL_AUDIT, RECEIPT as BKACE_RECEIPT
from tools.final_resource_black_publisher_index import RECEIPT as BLACK_INDEX_RECEIPT
from tools.final_resource_catnip_references import RECEIPT as CATNIP_REFERENCE_RECEIPT, verified_references
from tools.final_resource_data import (CYP_REFERENCE_QUERY, DLS_COA_RECEIPT, OUTPUT, PREVIOUS, SOURCE_CHECKS,
                                       get_cyp_references, protein_lots, verified_lot_certificates)
from tools.final_resource_esterase import ARTICLE as ESTERASE_DOI
from tools.final_resource_gao import RECEIPT as GAO_RECEIPT
from tools.final_resource_huang_primary import RECEIPT as HUANG_PRIMARY_RECEIPT
from tools.final_resource_ired_references import RECEIPT as IRED_REFERENCE_RECEIPT, verified_references as verified_ired_references
from tools.final_resource_lewis_primary import RECEIPT as LEWIS_PRIMARY_RECEIPT
from tools.final_resource_olea import RECEIPT as OLEA_RECEIPT
from tools.final_resource_organizyme import RECEIPT as ORGANIZYME_RELEASE
from tools.final_resource_ppest import CSIRO_API
from tools.final_resource_reactzyme_splits import RECEIPT as REACTZYME_SPLITS_RECEIPT
from tools.final_resource_yang_release import ARCHIVE_NAME as OXFORD_GT_ARCHIVE, OUTPUT as OXFORD_GT_RELEASE


PUBLIC = {'D01': 'https://zenodo.org/records/13635807',
          'D02': 'https://github.com/GENTEL-lab/EnzymeCAGE', 'D03': 'https://github.com/GENTEL-lab/EnzymeCAGE',
          'D04': 'https://www.nature.com/articles/s41586-025-09697-2'}
TABLE_DOCUMENTS = {'D01': 'D01_ReactZyme_author_tree.json', 'D02': 'D02_D03_EnzymeCAGE_author_tree.json',
    'D03': 'D02_D03_EnzymeCAGE_author_tree.json', 'D04': 'D04_original_tree.json', 'A00': 'A00_Gao_BioC.json',
    **{f'A{i:02}': 'Goldman_author_git_tree.json' for i in range(1, 11)}, 'A11': 'A11_HaloS_source_listing.html',
    'A12': 'A12_catnip_git_tree.json', 'A13': 'A13_github_release_tree.json', 'A14': 'A14_DOI_metadata.json',
    'A15': 'A15_admet_zenodo.json', 'B01': 'B01_CSIRO_author_metadata.json', 'B02': 'B02_DOI_metadata.json',
    'B03': 'B03_official_download.html', 'B04': 'B04_Zenodo_release.json'}
ENDPOINT_RECHECK = SOURCE_CHECKS / 'official_endpoint_recheck.json'
PUBLIC_ASSET_RECHECK = SOURCE_CHECKS / 'public_asset_endpoint_recheck.json'
CONTINUATION_RECHECK = SOURCE_CHECKS / 'resource_endpoint_continuation.json'
SUPPLIER_DOCUMENT_RECHECK = SOURCE_CHECKS / 'A15_supplier_document_followup.json'
ESTERASE_SOURCE_RECEIPT = SOURCE_CHECKS / 'A01_publisher_supplement_receipt.json'
A03_PUBLISHER_RECEIPT = SOURCE_CHECKS / 'A03_publisher_supplement_receipt.json'
A03_PATENT_RECEIPT = OUTPUT / 'a03_patent_source_receipt.json'
ORIGINAL_DOWNLOAD_FOLLOWUP = SOURCE_CHECKS / 'original_download_followup.json'
SUPPLEMENT_ALTERNATE_ROUTES = SOURCE_CHECKS / 'publisher_supplement_alternate_routes.json'
ESTERASE_ACTIVITY_RECEIPT = OUTPUT / 'a01_esterase_activity_units.json'
ESMC_POCKET_AUDIT = OUTPUT / 'enzymecage_d03_esmc_pocket_audit.json'
KOJIBIOSE_CLASSIFIER = OUTPUT / 'enzymecage_d03_kojibiose_classifier_audit.json'
REACTZYME_ASSETS = SOURCE_CHECKS / 'D01_reactzyme_pretrained_assets.json'
REACTZYME_MAT = SOURCE_CHECKS / 'D01_mat_download_attempts.json'
REACTZYME_MAT_GRAPHS = OUTPUT / 'reactzyme_mat_graph_input_receipt.json'
REACTZYME_AVAILABILITY = SOURCE_CHECKS / 'D01_reactzyme_original_source_availability.json'
CATNIP_CONSTRUCT_AUDIT = SOURCE_CHECKS / 'A12_catnip_construct_source_audit.json'
CYPSTRATE_FULL_HOLDOUT = OUTPUT / 'cypstrate_full_holdout_receipt.json'
CYPSTRATE_UPSTREAM = OUTPUT / 'a14_cypstrate_upstream_receipt.json'
OPENADMET_ENDPOINTS = OUTPUT / 'a15_openadmet_endpoint_reconciliation.json'
ESIBANK_RELEASE_AUDIT = SOURCE_CHECKS / 'D04_zenodo_release_audit.json'
ESIBANK_SUPPLEMENT_RECEIPT = SOURCE_CHECKS / 'D04_publisher_supplements.json'
ESIBANK_DEMO = OUTPUT / 'esibank_author_demo_receipt.json'
ESIBANK_DEMO_CONTEXT = OUTPUT / 'esibank_author_demo_context_receipt.json'
ESIBANK_DEMO_DEPS = SOURCE_CHECKS / 'D04_author_demo_dependency_receipt.json'
ESIBANK_FULL_CONFIG = OUTPUT / 'esibank_config_feature_inventory_receipt.json'
ESIBANK_SUBSTRATE_INPUTS = OUTPUT / 'esibank_substrate_input_recovery.json'
ESIBANK_GROVER_CONTEXT = OUTPUT / 'esibank_grover_context_receipt.json'
ESIBANK_RANDOM_FOLD_WEIGHTS = OUTPUT / 'esibank_archived_random_fold_weights.json'
ESIBANK_DEMO_OVERLAP = OUTPUT / 'esibank_author_demo_a04_overlap.json'
HALOS_KEYS = OUTPUT / 'halos_original_split_key_audit.json'
HALOS_EXPERIMENT = OUTPUT / 'halos_experiment_scope_receipt.json'
HALOS_REVIEW = OUTPUT / 'halos_review_data_receipt.json'
ESIBANK_ORIGINAL_ARTICLE = SOURCE_CHECKS / 'A11_D04_primary_paper/verified_receipt.json'
ESIBANK_SPLIT_INTEGRITY = OUTPUT / 'esibank_split_integrity_receipt.json'
ORIGINAL_ACCESS_RECHECK = SOURCE_CHECKS / 'original_access_recheck/receipt.json'
OFFICIAL_ALTERNATE_ACCESS = SOURCE_CHECKS / 'official_resource_alternative/receipt.json'
D04_PROVIDER_RECHECK = SOURCE_CHECKS / 'D04_public_provider_recheck.json'
YANG_DONOR_FIGURE_RECEIPT = OUTPUT / 'a09_yang_donor_figure_receipt.json'
YANG_ACCEPTOR_FIGURE_RECEIPT = OUTPUT / 'a10_yang_acceptor_figure_receipt.json'
FLASHBIND_INDEX_RECEIPT = OUTPUT / 'esibank_flashbind_index_receipt.json'
CATNIP_WORKBOOK_AUDIT = OUTPUT / 'a12_catnip_workbook_crosscheck_receipt.json'
MODEL_DIRECTORY_FOLLOWUP = SOURCE_CHECKS / 'd01_d04_source_directory_followup.json'
VERIFIED_ORIGINAL_DOWNLOADS = SOURCE_CHECKS / 'verified_resumed_original_downloads.json'
ESIBANK_SPLIT_PUBLISHER_CHECKSUMS = SOURCE_CHECKS / 'resumed_download_channels/D04_split_drive_archive_equivalence.json'
ESIBANK_BASE_PUBLISHER_CHECKSUMS = SOURCE_CHECKS / 'resumed_download_channels/D04_base_tables_drive_archive_equivalence.json'
ESIBANK_INCOMPLETE_TRANSFERS = SOURCE_CHECKS / 'resumed_download_channels/D04_incomplete_original_transfer_receipt.json'
A04_PUBMED_LINKOUT = SOURCE_CHECKS / 'resumed_download_channels/A04_pubmed_linkout_receipt.json'
RESOURCE_REVIEW_STATES = {'blocked_network', 'range_verified_incomplete', 'resumable_download_incomplete',
                          'provider_download_quota', 'source_transfer_failed',
                          'not_public_by_author', 'awaiting_author_source', 'no_public_release_located'}
RESOURCE_MANIFEST_COLUMNS = ('dataset_id', 'resource', 'official_link', 'local_path', 'status', 'local_bytes', 'sha256',
    'expected_files', 'actual_files', 'extraction_state', 'verification', 'attempt_evidence', 'record_id', 'bytes',
    'publisher_checksum', 'member_count', 'expected_bytes', 'reason', 'key', 's3_etag')
RECHECK_PROBES_BY_RESOURCE = {
    'Black et al. RSC supplementary PDF': ('RSC_publisher_',),
    'A15_gentest_catalog.pdf': ('A15_Corning_',),
    'A11_HaloS_source_listing.html': ('A11_drive_',),
    'Complete original split model feature stores': ('D04_drive_', 'D04_author_group'),
    '2023_brenda.tar.gz author structure archive': ('D04_structure_usercontent',),
    'enzyme_features.lmdb': ('D04_enzyme_usercontent',),
    'reaction_features.lmdb': ('D04_reaction_usercontent',),
    'grover_fingerprint.lmdb': ('D04_grover_usercontent',),
}


def attach_public_endpoint_recheck(resource, rechecks):
    prefixes = RECHECK_PROBES_BY_RESOURCE.get(resource['resource'], ())
    matches = [row for row in rechecks if row['probe'].startswith(prefixes)
               and (row['http_status'] >= 400 or row['curl_exit'])]
    if not matches:
        return
    failures = Counter(f"HTTP {row['http_status']}" if row['http_status'] else f"curl={row['curl_exit']}"
                       for row in matches)
    resource['attempt_evidence'] += ' | ' + rel(PUBLIC_ASSET_RECHECK)
    resource['reason'] += '; direct and alternate endpoint recheck: ' + ', '.join(
        f'{status} ({count})' for status, count in sorted(failures.items()))
    fresh = [row for row in load(CONTINUATION_RECHECK, {}).get('requests', [])
             if row.get('resource') == resource['resource'] and (row['http_status'] >= 400 or row['curl_exit'])]
    if fresh:
        resource['attempt_evidence'] += ' | ' + rel(CONTINUATION_RECHECK)
        resource['reason'] += '; follow-up: ' + ', '.join(
            f"HTTP {row['http_status']}" if row['http_status'] else f"curl={row['curl_exit']}" for row in fresh)


def source_file_check(path, receipt):
    """Check cached source assets before assigning a downloaded state."""
    size = path.stat().st_size
    reported_size = receipt.get('bytes')
    if not size or (reported_size and size != reported_size):
        raise ValueError('Cached size differs from the download receipt or the file is empty')
    suffix = path.suffix.lower()
    if suffix == '.json':
        document = json.loads(path.read_bytes())
        if not document or not isinstance(document, (dict, list)):
            raise ValueError('Source JSON is empty or has an unexpected top-level type')
        if isinstance(document, dict) and (
            (document.get('documentation_url') and 'message' in document) or document.get('status') == 'error'
        ):
            raise ValueError('Source returned an API error document')
        return 'JSON decoded and nonempty'
    if suffix == '.xml':
        ElementTree.parse(path)
        return 'XML parsed'
    if suffix == '.zip':
        with ZipFile(path) as archive:
            if not archive.namelist() or archive.testzip() is not None:
                raise ValueError('ZIP archive is empty or has a bad member CRC')
        return 'All ZIP member CRCs checked'
    with path.open('rb') as stream:
        head = stream.read(4096)
        if suffix == '.pdf':
            stream.seek(max(size - 4096, 0))
            if not head.startswith(b'%PDF-') or b'%%EOF' not in stream.read():
                raise ValueError('Missing PDF header or end marker')
            return 'PDF header and end marker verified'
    if suffix == '.html' and re.search(rb'<(?:!doctype\s+html|html\b)', head, re.I):
        return 'HTML document header verified'
    if suffix == '.tsv' and b'\t' in head.partition(b'\n')[0]:
        return 'Tab-delimited header verified'
    raise ValueError(f'Unexpected cached source content for {suffix}')


def oxford_gt_resources():
    receipt_path = OXFORD_GT_RELEASE / 'archive_verification.json'
    release = load(receipt_path, {})
    if not release:
        return []
    archive = ROOT / release['archive_path']
    if (not release['publisher_size_verified'] or not release['zip_member_crcs_verified']
            or archive.stat().st_size != release['bytes'] or digest(archive) != release['sha256']):
        raise ValueError('Oxford GT-Predict archive differs from its verified receipt')
    receipt = rel(receipt_path) + ' | ' + rel(OXFORD_GT_RELEASE / 'download_attempts.json')
    resources = []
    for dataset, book in zip(('A10', 'A09'), release['workbooks'], strict=True):
        resources.append({'dataset_id': dataset, 'resource': archive.name, 'official_link': release['official_link'],
            'local_path': rel(archive), 'expected_bytes': release['bytes'], 'local_bytes': release['bytes'],
            'sha256': release['sha256'], 'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
            'extraction_state': 'archive_in_place', 'attempt_evidence': receipt,
            'verification': f"Publisher byte count and {release['members']} ZIP member CRCs verified",
            'reason': 'Shared Oxford author release for A09 and A10'})
        resources.append({'dataset_id': dataset, 'resource': PurePosixPath(book['member']).name,
            'official_link': release['official_link'], 'local_path': rel(archive) + '#' + book['member'],
            'local_bytes': book['bytes'], 'sha256': book['sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_complete_archive_member', 'extraction_state': 'archive_in_place',
            'verification': 'CRC verified and bytes match the earlier standalone author workbook', 'attempt_evidence': receipt})
        for item in release.get('documents', []):
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'Oxford study PDF differs from its verified receipt: {path.name}')
            verification = f"{item['pages']} PDF pages decoded and SHA-256 verified"
            if item['etag_verified_md5']:
                verification += '; publisher ETag matches MD5'
            resources.append({'dataset_id': dataset, 'resource': item['name'], 'official_link': item['official_link'],
                'local_path': item['local_path'], 'local_bytes': item['bytes'], 'sha256': item['sha256'],
                'expected_files': 1, 'actual_files': 1, 'status': 'verified_publisher_document',
                'extraction_state': 'standalone PDF', 'verification': verification, 'attempt_evidence': receipt})
    external = release.get('a10_external_medicago_audit')
    if external:
        path = ROOT / external['output']
        if digest(path) != external['output_sha256']:
            raise ValueError('A10 external validation label audit differs from the verified receipt')
        resources.append({'dataset_id': 'A10', 'resource': 'Independent Medicago author validation workbook',
            'official_link': release['official_link'], 'local_path': rel(archive) + '#' + external['author_workbook_member'],
            'sha256': external['author_workbook_sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_complete_archive_member', 'extraction_state': 'archive_in_place',
            'verification': 'Measured and predicted cells distinguished; external figure confusion counts reproduced',
            'attempt_evidence': receipt, 'reason': 'External author validation experiment; frozen A10 labels preserved'})
    if donor := verified_yang_donor_figure():
        crosswalk = ROOT / donor['crosswalk']
        resources.append({'dataset_id': 'A09', 'resource': 'Donor assay grades from publisher Figure S3A',
            'official_link': donor['official_link'], 'local_path': rel(crosswalk), 'local_bytes': crosswalk.stat().st_size,
            'sha256': donor['crosswalk_sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_source_metadata', 'extraction_state': 'publisher figure cell crosswalk',
            'verification': f"{donor['grades_agree']}/{donor['matched_coordinates']} figure grades match the workbook",
            'attempt_evidence': rel(YANG_DONOR_FIGURE_RECEIPT),
            'reason': 'Provenance attachment; frozen observations preserved. White cells give no result.'})
        sequences = donor['author_reference_sequences']
        for dataset, counts in sequences['comparison_counts'].items():
            resources.append({'dataset_id': dataset, 'resource': 'GT-Predict author reference FASTA',
                'official_link': sequences['official_link'], 'local_path': sequences['archive'] + '#' + sequences['member'],
                'sha256': sequences['member_sha256'], 'expected_files': 1, 'actual_files': 1,
                'status': 'verified_complete_archive_member', 'extraction_state': 'archive_in_place',
                'verification': f"{counts.get('exact_match', 0)} exact sequence matches after removing terminal stop symbols",
                'reason': 'Published reference sequences; physical assay construct sequences remain unverified',
                'attempt_evidence': rel(YANG_DONOR_FIGURE_RECEIPT)})
    if acceptor := verified_yang_acceptor_figure():
        crosswalk = ROOT / acceptor['crosswalk']
        resources.append({'dataset_id': 'A10', 'resource': 'Acceptor assay grades from publisher Figure S3B',
            'official_link': acceptor['official_link'], 'local_path': rel(crosswalk), 'local_bytes': crosswalk.stat().st_size,
            'sha256': acceptor['crosswalk_sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_source_metadata', 'extraction_state': 'publisher figure cell crosswalk',
            'verification': f"{acceptor['figure_grades_matched_with_worksheet']} figure grades match the worksheet",
            'attempt_evidence': rel(YANG_ACCEPTOR_FIGURE_RECEIPT),
            'reason': 'Separate evidence for frozen grades; cells from the earlier cited study are marked separately.'})
    return resources


def verified_yang_donor_figure():
    receipt = load(YANG_DONOR_FIGURE_RECEIPT, {})
    if receipt and (digest(ROOT / receipt['crosswalk']) != receipt['crosswalk_sha256']
                    or digest(ROOT / receipt['author_reference_sequences']['crosswalk'])
                    != receipt['author_reference_sequences']['crosswalk_sha256']
                    or digest(ROOT / receipt['frozen_observations']) != receipt['frozen_observations_sha256']
                    or receipt['frozen_observations_modified']):
        raise ValueError('A09 published donor crosswalk or frozen observations differ from the verified receipt')
    return receipt


def verified_yang_acceptor_figure():
    receipt = load(YANG_ACCEPTOR_FIGURE_RECEIPT, {})
    if receipt and (digest(ROOT / receipt['crosswalk']) != receipt['crosswalk_sha256']
                    or digest(ROOT / receipt['frozen_observations']) != receipt['frozen_observations_sha256']
                    or digest(ROOT / receipt['prior_overlay']) != receipt['prior_overlay_sha256']
                    or receipt['frozen_observations_modified']):
        raise ValueError('A10 published acceptor crosswalk or frozen observations differ from the verified receipt')
    return receipt


def verified_halos_keys():
    audit = load(HALOS_KEYS, {})
    if audit:
        coverage = audit['fold_coverage']
        if digest(ROOT / coverage['path']) != coverage['sha256']:
            raise ValueError('HaloS archived-fold coverage differs from its verified receipt')
        legacy = load(SOURCE_CHECKS / 'esibank_zenodo_17129896/status.json', {})
        if audit['source_archive_sha256'] != legacy.get('sha256') or audit['full_esibank_features_certified']:
            raise ValueError('The validated feature scope must match the early HaloS release')
    return audit


def verified_halos_experiment():
    audit = load(HALOS_EXPERIMENT, {})
    if audit and (digest(ROOT / audit['pair_crosswalk']) != audit['pair_crosswalk_sha256']
                  or digest(ROOT / audit['overlap_table']) != audit['overlap_table_sha256']
                  or digest(ROOT / audit['frozen_observations']) != audit['frozen_observations_sha256']
                  or audit['frozen_observations_modified']):
        raise ValueError('HaloS publication crosswalk, overlap evidence or frozen labels differ from the receipt')
    return audit


def verified_halos_review():
    audit = load(HALOS_REVIEW, {})
    if not audit:
        return {}
    hub = audit['hub_positive_subset']
    for file in (*audit['verified_downloads'], hub):
        path = ROOT / file['local_path']
        if path.stat().st_size != file['bytes'] or digest(path) != file['sha256']:
            raise ValueError(f"HaloS review file differs from its receipt: {file['resource']}")
    for receipt in (audit, hub):
        if digest(ROOT / receipt['crosswalk']) != receipt['crosswalk_sha256']:
            raise ValueError('The HaloS review crosswalk differs from its receipt')
    if (digest(ASSAYS) != audit['original_assay_archive_sha256'] or audit['replaces_original_archive']
            or audit['predictions_run'] or audit['original_labels_modified']):
        raise ValueError('Review artifacts cannot certify an altered original archive or a new inference run')
    return audit


def verified_esibank_split_integrity():
    receipt = load(ESIBANK_SPLIT_INTEGRITY, {})
    if not receipt:
        return {}
    for name in ('split_summary', 'overlap_summary', 'strict_diagnostic_exclusions', 'source_archive'):
        if digest(ROOT / receipt[name]) != receipt[f'{name}_sha256']:
            raise ValueError(f'ESIBank split audit output differs from its receipt: {name}')
    if receipt['original_splits_modified'] or receipt['native_model_executed']:
        raise ValueError('ESIBank split audit cannot certify model inference or altered splits')
    return receipt


def olea_release_resources():
    release = load(OLEA_RECEIPT, {})
    if not release:
        return []
    archive = ROOT / release['archive_path']
    crosscheck = ROOT / release['assay_crosscheck_path']
    if (archive.stat().st_size != release['archive_bytes'] or digest(archive) != release['archive_sha256']
            or digest(crosscheck) != release['assay_crosscheck_sha256']):
        raise ValueError('Original OleA archive or label evidence differs from its verified receipt')
    return [{'dataset_id': 'A07', 'resource': archive.name, 'official_link': release['official_archive_link'],
             'local_path': rel(archive), 'local_bytes': release['archive_bytes'], 'sha256': release['archive_sha256'],
             'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
             'extraction_state': 'archive_in_place', 'attempt_evidence': rel(OLEA_RECEIPT),
             'verification': f"{release['members_verified_by_zip_crc_and_git_blob']:,} member CRCs and frozen Git blob identities verified",
             'reason': 'Primary author release; assay measurement and label reconciliation recorded separately'}]


def bkace_resources():
    release = load(BKACE_RECEIPT, {})
    if not release:
        return []
    if digest(BKACE_PANEL_AUDIT) != release['panel_audit_sha256']:
        raise ValueError('A08 label reconciliation differs from its verified receipt')
    rows = []
    for item in release['publisher_files']:
        path = ROOT / item['path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'A08 download differs from its verified publisher receipt: {path.name}')
        rows.append({'dataset_id': 'A08', 'resource': item['name'], 'official_link': item['url'],
            'local_path': rel(path), 'local_bytes': item['bytes'], 'expected_bytes': item['bytes'],
            'publisher_checksum': 'MD5 ' + item['publisher_md5'], 'sha256': item['sha256'],
            'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded', 'extraction_state': 'standalone',
            'verification': 'Publisher byte count and MD5 verified. ' + item['verification'],
            'attempt_evidence': rel(BKACE_RECEIPT)})
    return rows


def gao_resources():
    release = load(GAO_RECEIPT, {})
    if not release:
        return []
    for key in ('construct_audit', 'local_source_table_transcription', 'local_reconstructed_construct_fasta', 'supplement_optima'):
        artifact = release[key]
        if digest(ROOT / artifact['path']) != artifact['sha256']:
            raise ValueError(f'Gao 2014 derived evidence differs from the verified receipt: {key}')
    rows = []
    for item in release['verified_source_files']:
        path = ROOT / item['path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'Gao 2014 original source differs from the verified receipt: {path.name}')
        rows.append({'dataset_id': 'A00', 'resource': path.name, 'official_link': item['source_url'],
            'local_path': rel(path), 'local_bytes': item['bytes'], 'expected_bytes': item.get('expected_bytes', ''),
            'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
            'extraction_state': 'standalone', 'verification': item['verification'], 'attempt_evidence': rel(GAO_RECEIPT)})
    return rows


def huang_primary_resources():
    release = load(HUANG_PRIMARY_RECEIPT, {})
    if not release:
        return []
    for key in ('enzyme_hit_count_audit', 'local_threshold_band_evidence'):
        artifact = release[key]
        if digest(ROOT / artifact['path']) != artifact['sha256']:
            raise ValueError(f'Huang primary assay evidence differs from its verified receipt: {key}')
    rows = []
    for item in release['verified_source_files']:
        path = ROOT / item['local_path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'Huang original source differs from its verified receipt: {path.name}')
        rows.append({'dataset_id': 'A02', 'resource': path.name, 'official_link': item['official_link'],
            'local_path': rel(path), 'local_bytes': item['bytes'], 'expected_bytes': item.get('expected_bytes', ''),
            'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
            'extraction_state': 'standalone', 'verification': item['verification'],
            'attempt_evidence': rel(HUANG_PRIMARY_RECEIPT)})
    return rows


def lewis_primary_resources():
    release = load(LEWIS_PRIMARY_RECEIPT, {})
    if not release:
        return []
    for key in ('aggregate_audit', 'local_pair_audit'):
        item = release[key]
        if digest(ROOT / item['path']) != item['sha256']:
            raise ValueError(f'Lewis label provenance differs from its verified receipt: {key}')
    rows = []
    for item in release['verified_source_files']:
        path = ROOT / item['local_path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'Lewis original source differs from its verified receipt: {path.name}')
        rows.append({'dataset_id': 'B02', 'resource': path.name, 'official_link': item['official_link'],
            'local_path': rel(path), 'local_bytes': item['bytes'], 'expected_bytes': item.get('expected_bytes', ''),
            'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
            'extraction_state': 'standalone', 'verification': item['verification'],
            'attempt_evidence': rel(LEWIS_PRIMARY_RECEIPT)})
    return rows


def black_index_resources():
    release = load(BLACK_INDEX_RECEIPT, {})
    if not release:
        return []
    for key in ('discrepancies', 'local_supplier_measurements'):
        item = release[key]
        if digest(ROOT / item['path']) != item['sha256']:
            raise ValueError(f'Black assay evidence differs from its index receipt: {key}')
    rows = []
    for key, url, activity in (
        ('local_index_projection', release['publisher_index_url'], 'RSC indexed screening table values checked'),
        ('indexed_mirror_display', release['indexed_mirror_display']['mirror_index'],
         'Independent indexed display agrees on the rows with frozen label differences'),
    ):
        item = release[key]
        path = ROOT / item['path']
        if digest(path) != item['sha256']:
            raise ValueError(f'Black indexed supplement evidence differs from its receipt: {path.name}')
        rows.append({'dataset_id': 'A04', 'resource': path.name, 'official_link': url, 'local_path': rel(path),
            'local_bytes': path.stat().st_size, 'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_source_metadata', 'extraction_state': 'indexed evidence record', 'verification': activity,
            'attempt_evidence': rel(BLACK_INDEX_RECEIPT)})
    for vendor in release['verified_current_supplier_product_catalog']:
        path = ROOT / vendor['local_path']
        if path.stat().st_size != vendor['bytes'] or digest(path) != vendor['sha256']:
            raise ValueError(f'Black supplier catalogue evidence differs from its receipt: {path.name}')
        rows.append({'dataset_id': 'A04', 'resource': vendor['title'], 'official_link': vendor['official_link'],
            'local_path': rel(path), 'local_bytes': vendor['bytes'], 'sha256': vendor['sha256'],
            'expected_files': 1, 'actual_files': 1, 'status': 'verified_source_metadata',
            'extraction_state': 'standalone', 'verification': 'Full current supplier page and historical catalogue code checked',
            'reason': vendor['primary_sequence_access'], 'attempt_evidence': rel(BLACK_INDEX_RECEIPT)})
    return rows


def aminotransferase_resources():
    release = load(A03_PUBLISHER_RECEIPT, {})
    patent = load(A03_PATENT_RECEIPT, {})
    rows = []
    for item in release.get('verified_doi_metadata', []):
        path = ROOT / item['path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'A03 DOI metadata differs from its verified receipt: {path.name}')
        rows.append({'dataset_id': 'A03', 'resource': path.name, 'official_link': item['source_url'],
            'local_path': rel(path), 'local_bytes': item['bytes'], 'sha256': item['sha256'], 'expected_files': 1,
            'actual_files': 1, 'status': 'verified_source_metadata', 'extraction_state': 'standalone',
            'verification': 'Crossref article and supplement DOI relationship verified',
            'attempt_evidence': rel(A03_PUBLISHER_RECEIPT)})
    if release:
        rows.append({'dataset_id': 'A03', 'resource': release['supplement_filename'], 'official_link': release['supplement_url'],
            'expected_files': 1, 'actual_files': 0, 'status': 'source_transfer_failed', 'extraction_state': 'not_extracted',
            'attempt_evidence': rel(A03_PUBLISHER_RECEIPT), 'reason': release['reason']})
        if patent:
            rows[-1]['attempt_evidence'] += ' | ' + rel(A03_PATENT_RECEIPT)
            rows[-1]['reason'] += ' Two new ACS catalogue routes returned HTTP 403. OpenAlex lists no full-text repository.'
    if patent:
        for key in ('accession_crosswalk', 'observation_crosswalk'):
            table = patent[key]
            if digest(ROOT / table['path']) != table['sha256']:
                raise ValueError(f'A03 primary evidence SHA-256 mismatch for {key}')
        for item in patent['verified_patent_assets']:
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'A03 primary patent differs from its verified receipt: {path.name}')
            rows.append({'dataset_id': 'A03', 'resource': item['resource'], 'official_link': item['official_link'],
                'local_path': rel(path), 'local_bytes': item['bytes'], 'sha256': item['sha256'],
                'publisher_checksum': 'md5:' + item['repository_md5'] if item['repository_md5'] else '',
                'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
                'extraction_state': 'standalone PDF with transcribed accession and assay tables',
                'verification': 'Repository MD5 (during download), SHA-256, publication identity and both tables',
                'reason': 'Primary evidence from authors; journal supplement PDF still missing',
                'attempt_evidence': rel(A03_PATENT_RECEIPT)})
    curator = load(A03_CURATOR_RECEIPT, {})
    if curator:
        if digest(A03_CURATOR_CROSSWALK) != curator['crosswalk_sha256']:
            raise ValueError('A03 curator worksheet reconciliation differs from its verified receipt')
        curator_files = curator['fixed_curator_git_objects'] + curator['inactive_reference_provenance']['validated_records']
        for item in curator_files:
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'A03 curator or reference download differs from its verified receipt: {path.name}')
            verification = 'Fixed Git blob validated' if 'git_blob_sha1' in item else 'UniProt archive relationship checked'
            if item.get('frozen_member_matched_byte_for_byte'):
                verification += ' and matched the archived member byte for byte'
            rows.append({'dataset_id': 'A03', 'resource': path.name, 'official_link': item['official_link'],
                'local_path': rel(path), 'local_bytes': item['bytes'], 'sha256': item['sha256'], 'expected_files': 1,
                'actual_files': 1, 'status': 'verified_downloaded', 'extraction_state': 'standalone',
                'verification': verification, 'attempt_evidence': rel(A03_CURATOR_RECEIPT)})
    return rows


def esibank_release_resources():
    release = load(ESIBANK_RELEASE_AUDIT, {})
    resources = []
    for item in load(ESIBANK_SUPPLEMENT_RECEIPT, []):
        path = ROOT / item['local_path']
        if not path.is_file() or digest(path) != item['sha256']:
            raise ValueError(f"Publisher supplement does not match receipt: {item['file']}")
        for dataset in ('D04', 'A11'):
            resources.append({'dataset_id': dataset, 'resource': item['file'], 'official_link': item['official_link'],
                'local_path': item['local_path'], 'status': 'verified_publisher_document', 'local_bytes': item['bytes'],
                'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1, 'extraction_state': 'standalone',
                'verification': f"{item['pages']} PDF pages parsed; SHA-256 recorded",
                'attempt_evidence': rel(ESIBANK_SUPPLEMENT_RECEIPT)})
    if article := load(ESIBANK_ORIGINAL_ARTICLE, {}):
        path = ROOT / article['path']
        if path.stat().st_size != article['bytes'] or digest(path) != article['sha256']:
            raise ValueError('Institutional copy of the ESIBank article differs from its verified receipt')
        for dataset in ('D04', 'A11'):
            resources.append({'dataset_id': dataset, 'resource': 'Cui et al. article PDF from the authors’ institution',
                'official_link': article['official_link'], 'local_path': rel(path), 'local_bytes': article['bytes'],
                'sha256': article['sha256'], 'expected_files': 1, 'actual_files': 1, 'status': 'verified_publisher_document',
                'extraction_state': 'standalone institutional PDF', 'verification': f"{article['pages']} page streams decoded with article DOI and title verified",
                'reason': 'Laboratory publication server copy; independent of the missing Drive files',
                'attempt_evidence': rel(ESIBANK_ORIGINAL_ARTICLE)})
    if halos := verified_halos_experiment():
        path = ROOT / halos['pair_crosswalk']
        resources.append({'dataset_id': 'A11', 'resource': 'HaloS Table S9 assay scope and archived training crosswalk',
            'official_link': halos['publisher_supplement'], 'local_path': rel(path), 'local_bytes': path.stat().st_size,
            'sha256': halos['pair_crosswalk_sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_source_metadata', 'extraction_state': 'derived publication and archive crosswalk',
            'verification': f"{halos['publisher_table_s9_verified_structures']} published substrate structures verified",
            'reason': 'Assay labels retained independently from the numbered prediction-input placeholders',
            'attempt_evidence': rel(HALOS_EXPERIMENT)})
    if integrity := verified_esibank_split_integrity():
        for key, name in [('split_summary', 'ESIBank official split table membership'),
                          ('overlap_summary', 'ESIBank exact sequence and substrate overlap'),
                          ('strict_diagnostic_exclusions', 'ESIBank strict holdout diagnostic flags')]:
            path = ROOT / integrity[key]
            resources.append({'dataset_id': 'D04', 'resource': name, 'official_link': integrity['official_paper'],
                'local_path': rel(path), 'local_bytes': path.stat().st_size, 'sha256': integrity[f'{key}_sha256'],
                'expected_files': 1, 'actual_files': 1, 'status': 'verified_source_metadata',
                'extraction_state': 'derived partition or identity crosscheck',
                'verification': f"Source rows checked across {integrity['official_partition_files_verified']} original split tables",
                'reason': 'Diagnostic evidence only; official labels and splits preserved.',
                'attempt_evidence': rel(ESIBANK_SPLIT_INTEGRITY)})
    if not release:
        return resources + flashbind_index_resources()
    for item in release['verified_source_revisions']:
        path = ROOT / item['local_path']
        if not path.is_file() or digest(path) != item['sha256']:
            raise ValueError(f"Zenodo source revision differs from receipt: {item['resource']}")
        resources.append({'dataset_id': 'D04', 'status': 'publisher_verified', 'expected_files': 1, 'actual_files': 1,
                          'local_bytes': item['bytes'], 'extraction_state': 'archive_in_place',
                          'verification': f"Publisher MD5 plus {item['member_count']} member CRCs",
                          'attempt_evidence': rel(ESIBANK_RELEASE_AUDIT), **item})
    entry, = release['publisher_versions']['17129896']
    status_path = ROOT / release['september_zip_transfer_status']
    status = load(status_path, {})
    target = status_path.parent / entry['name']
    complete = (status.get('status') == 'publisher_verified' and status.get('zip_member_crc_verified') is True
                and target.is_file() and target.stat().st_size == entry['bytes'])
    resources.append({'dataset_id': 'D04', 'resource': entry['name'] + ' (Zenodo 17129896)', 'official_link': entry['url'],
                      'expected_bytes': entry['bytes'], 'publisher_checksum': entry['checksum'], 'expected_files': 1,
                      'actual_files': int(complete), 'status': 'publisher_verified' if complete else 'range_verified_incomplete',
                      'local_path': rel(target), 'local_bytes': entry['bytes'] if complete else status.get('retained_range_bytes', 0),
                      'sha256': status.get('sha256', ''), 'attempt_evidence': rel(ESIBANK_RELEASE_AUDIT) + ' | ' + rel(status_path),
                      'extraction_state': 'archive_in_place' if complete else 'central directory checked; archive incomplete',
                      'reason': 'Author HaloS features and legacy checkpoints; full ESIBank structure archive absent',
                      'verification': 'Publisher MD5, whole-archive SHA-256 and member CRCs' if complete else
                                      'Complete ZIP central directory checked and verified transfer progress recorded'})
    seven, = release['publisher_versions']['17451062']
    listing = SOURCE_CHECKS / 'D04_202510_7z_members.txt'
    seven_path = SOURCE_CHECKS / 'esibank_zenodo_17451062' / seven['name']
    seven_status = seven_path.parent / 'status.json'
    seven_transfer = load(seven_status, {})
    seven_complete = seven_transfer.get('status') == 'publisher_verified' and seven_transfer.get('seven_zip_stream_verified')
    if seven_complete:
        if (seven_path.stat().st_size != seven['bytes'] or digest(seven_path) != seven_transfer['sha256']
                or seven['checksum'] != 'md5:' + seven_transfer['publisher_md5']):
            raise ValueError('Zenodo 7-Zip release differs from the verified local copy')
        selected, verification = seven_path, 'Publisher MD5, whole-archive SHA-256 and complete 7-Zip member read'
    else:
        selected, verification = listing, 'Verified archive directory only'
    resources.append({'dataset_id': 'D04', 'resource': seven['name'] + ' (Zenodo 17451062)', 'official_link': seven['url'],
                      'local_path': rel(selected), 'local_bytes': selected.stat().st_size, 'expected_bytes': seven['bytes'],
                      'expected_files': 1, 'actual_files': int(bool(seven_complete)),
                      'status': 'publisher_verified' if seven_complete else 'verified_alternate_directory',
                      'extraction_state': 'archive_in_place' if seven_complete else 'directory evidence only',
                      'publisher_checksum': seven['checksum'], 'verification': verification,
                      'sha256': seven_transfer['sha256'] if seven_complete else release['seven_zip_inventory']['listing_sha256'],
                      'attempt_evidence': rel(ESIBANK_RELEASE_AUDIT) + (' | ' + rel(seven_status) if seven_status.is_file() else ''),
                      'reason': 'Published LMDB files are scoped to HaloS; the ESIBank full structure archive is absent'})
    october, = release['publisher_versions']['17459741']
    october_status = SOURCE_CHECKS / 'esibank_zenodo_17459741/status.json'
    october_transfer = load(october_status, {})
    tar = october_status.parent / october['name']
    tar_complete = (october_transfer.get('status') == 'publisher_verified' and october_transfer.get('gzip_stream_crc_verified') is True
                    and tar.is_file() and tar.stat().st_size == october['bytes'])
    transfer_note = october_transfer.get('status', 'only prefix verified')
    resources.append({'dataset_id': 'D04', 'resource': october['name'] + ' (Zenodo 17459741)', 'official_link': october['url'],
                      'local_path': rel(tar), 'local_bytes': october['bytes'] if tar_complete else october_transfer.get('retained_range_bytes', 0),
                      'expected_bytes': october['bytes'], 'expected_files': 1, 'actual_files': int(tar_complete),
                      'status': 'publisher_verified' if tar_complete else 'range_verified_incomplete',
                      'extraction_state': 'archive_in_place' if tar_complete else 'resumable transfer',
                      'publisher_checksum': october['checksum'], 'sha256': october_transfer.get('sha256', ''),
                      'attempt_evidence': rel(ESIBANK_RELEASE_AUDIT) + ' | ' + rel(october_status),
                      'reason': 'Entire archive verified' if tar_complete else f'Full archive remains unverified ({transfer_note})'})
    halo_receipt = status_path.parent / 'halos_verified_members/verified_members.json'
    for member in load(halo_receipt, []):
        path = ROOT / member['local_path']
        if not path.is_file() or digest(path) != member['sha256']:
            raise ValueError(f"HaloS member hash mismatch: {member['member']}")
        resources.append({'dataset_id': 'A11', 'resource': member['member'], 'official_link': entry['url'],
                          'status': 'verified_complete_archive_member', 'local_path': rel(path), 'local_bytes': member['bytes'],
                          'sha256': member['sha256'], 'expected_files': 1, 'actual_files': 1, 'extraction_state': 'extracted',
                          'verification': f"Verified byte range and member CRC {member['crc32']}", 'attempt_evidence': rel(halo_receipt)})
    return resources + flashbind_index_resources()


def flashbind_index_resources():
    receipt = load(FLASHBIND_INDEX_RECEIPT, {})
    if not receipt:
        return []
    downloaded = receipt['range']
    if (receipt['archive_download_complete'] or digest(ROOT / downloaded['path']) != downloaded['sha256']
            or digest(ROOT / receipt['split_crosswalk']) != receipt['split_crosswalk_sha256']
            or digest(ROOT / receipt['official_tables']) != receipt['official_tables_sha256']):
        raise ValueError('FlashBind archive range, split evidence or original index differs from its receipt')

    rows = []
    for entry in receipt['complete_index_members'] + receipt['source_documents']:
        path = ROOT / entry['path']
        if path.stat().st_size != entry['bytes'] or digest(path) != entry['sha256']:
            raise ValueError(f'FlashBind index evidence differs from its receipt: {path.name}')
        rows.append({'dataset_id': 'D04', 'resource': 'FlashBind ' + (entry.get('member') or entry['target_path']),
            'official_link': entry.get('url', receipt['archive_pointer']), 'local_path': rel(path),
            'expected_bytes': entry['bytes'], 'local_bytes': entry['bytes'], 'sha256': entry['sha256'],
            'expected_files': 1, 'actual_files': 1, 'attempt_evidence': rel(FLASHBIND_INDEX_RECEIPT),
            'status': 'verified_complete_archive_member' if 'member' in entry else 'verified_source_metadata',
            'extraction_state': 'complete index member from a partial third-party archive' if 'member' in entry else 'standalone',
            'verification': 'Complete per-file content validated; third-party scope',
            'reason': 'Independent comparison source. This file is not an original EZSpecificity feature store.'})
    return rows


def load(path, default=None):
    return json.loads(path.read_bytes()) if path.is_file() else default


def rel(path):
    return path.relative_to(ROOT).as_posix()


def associate(path):
    if (match := re.match(r'([AB]\d{2})_', path)) and match[1] in DATASETS:
        return match[1]
    lower = path.casefold()
    if path.startswith('Goldman_shared/'):
        if 'gt_' in lower or '/gt_' in lower:
            return 'A09|A10'
        if 'halogenase' in lower:
            return 'A05|A06|B02'
        return '|'.join(f'A{i:02}' for i in range(1, 11))
    return 'shared_metadata'


def current_resources():
    datasets = {r['dataset_id']: r for r in read_csv(AUDIT / 'dataset_manifest.csv')}
    sources = {**PUBLIC, **{d: r['source'] for d, r in datasets.items()}}
    resources = (esibank_release_resources() + oxford_gt_resources() + olea_release_resources()
                 + bkace_resources() + aminotransferase_resources() + gao_resources()
                 + huang_primary_resources() + lewis_primary_resources() + black_index_resources())
    if random_folds := load(ESIBANK_RANDOM_FOLD_WEIGHTS, {}):
        for fold in random_folds['folds']:
            for item in (fold['config'], *fold['checkpoints']):
                path = ROOT / item['path']
                if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                    raise ValueError(f'Archived D04 random-fold file differs from its verified bytes: {path}')
                verification = 'Publisher ZIP member CRC32 and local SHA-256'
                if 'tensors_loaded' in item:
                    verification += f"; {item['tensors_loaded']} model tensors strictly loaded and bitwise verified"
                resources.append({'dataset_id': 'D04', 'resource': f"BRENDA random fold {fold['fold']} {path.name}",
                    'official_link': random_folds['source_record'], 'local_path': item['path'],
                    'sha256': item['sha256'], 'local_bytes': item['bytes'], 'publisher_checksum': 'crc32:' + item['crc32'],
                    'expected_files': 1, 'actual_files': 1, 'status': 'verified_complete_archive_member',
                    'extraction_state': 'extracted and verified', 'verification': verification,
                    'attempt_evidence': rel(ESIBANK_RANDOM_FOLD_WEIGHTS),
                    'reason': 'Official author random split and its matching BRENDA partition'})
    if ired_references := verified_ired_references():
        for name, item in ired_references['verified_reference_files'].items():
            resources.append({'dataset_id': 'A13', 'resource': name, 'official_link': item['official_link'],
                'local_path': item['local_path'], 'sha256': item['sha256'], 'local_bytes': item['bytes'],
                'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded', 'extraction_state': 'standalone',
                'verification': 'Cited accession or publisher document verified against literature cross-reference',
                'attempt_evidence': rel(IRED_REFERENCE_RECEIPT), 'reason': 'Reference provenance for A13 constructs'})
    if upstream := load(CYPSTRATE_UPSTREAM, {}):
        if digest(ROOT / upstream['crosswalk']) != upstream['crosswalk_sha256']:
            raise ValueError('A14 upstream crosswalk SHA-256 mismatch')
        for item in upstream['verified_assets']:
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'A14 upstream asset differs from verified bytes: {path.name}')
            resources.append({'dataset_id': 'A14', 'resource': item['resource'], 'official_link': item['official_link'],
                'local_path': item['local_path'], 'sha256': item['sha256'], 'local_bytes': item['bytes'],
                'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded',
                'extraction_state': '7 CRC-verified CSV members' if path.suffix == '.zip' else 'standalone PDF',
                'verification': item['verification'], 'attempt_evidence': rel(CYPSTRATE_UPSTREAM),
                'reason': 'Upstream literature data provenance for A14'})
    if review := verified_halos_review():
        for file in (*review['verified_downloads'], review['hub_positive_subset']):
            verification = ('Publisher MD5 and local SHA-256' if 'publisher_md5' in file
                            else 'Pinned Hub file Git blob and local SHA-256')
            checksum = (f"md5:{file['publisher_md5']}" if 'publisher_md5' in file else f"git:{file['git_blob_sha1']}")
            resources.append({'dataset_id': 'A11', 'resource': file['resource'], 'official_link': file['official_link'],
                'local_path': file['local_path'], 'sha256': file['sha256'], 'publisher_checksum': checksum,
                'status': 'verified_downloaded', 'local_bytes': file['bytes'],
                'expected_files': 1, 'actual_files': 1, 'extraction_state': 'standalone',
                'verification': verification, 'attempt_evidence': rel(HALOS_REVIEW), 'reason': review['relationship']})
            if file['resource'] == 'all_model_result.csv' and OFFICIAL_ALTERNATE_ACCESS.is_file():
                resources[-1]['attempt_evidence'] += ' | ' + rel(OFFICIAL_ALTERNATE_ACCESS)
    halos_keys = verified_halos_keys()
    if halos_keys:
        for store in halos_keys['feature_stores']:
            resources.append({'dataset_id': 'A11', 'resource': PurePosixPath(store['archive_member']).name,
                'official_link': 'https://zenodo.org/records/17129896', 'local_path': halos_keys['source_archive'] + '#' + store['archive_member'],
                'local_bytes': store['bytes'], 'sha256': store['sha256'], 'expected_files': 1, 'actual_files': 1,
                'status': 'verified_complete_archive_member', 'extraction_state': 'extracted and independently verified',
                'verification': f"{store['entry_count']:,} indexed entries; cached bytes match publisher ZIP member CRC",
                'reason': 'Early HaloS indices only', 'attempt_evidence': rel(HALOS_KEYS)})
    esterase_sources = load(ESTERASE_SOURCE_RECEIPT, {})
    if esterase_sources:
        for item in esterase_sources['verified_metadata_and_code'] + esterase_sources['verified_pdb_structures']:
            path = SOURCE_CHECKS / item['file']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'A01 artifact differs from its verified source receipt: {path.name}')
            validation = f"{item['atom_sites']:,} finite coordinate records; RCSB entry matched" if 'pdb' in item else item['verification']
            resources.append({'dataset_id': 'A01', 'resource': path.name, 'official_link': item['source_url'],
                'local_path': rel(path), 'local_bytes': item['bytes'], 'sha256': item['sha256'], 'expected_files': 1,
                'actual_files': 1, 'status': 'verified_downloaded', 'extraction_state': 'standalone',
                'verification': validation, 'attempt_evidence': rel(ESTERASE_SOURCE_RECEIPT)})
        for suffix, name in (('.s001', 'cb7b00996_si_001.pdf'), ('.s002', 'cb7b00996_si_002.xls')):
            official_link = esterase_sources['doi_resources'][ESTERASE_DOI + suffix]
            if suffix == '.s001':
                if pdf := esterase_sources.get('verified_alternate_supporting_pdf'):
                    path = SOURCE_CHECKS / pdf['file']
                    if path.stat().st_size != pdf['bytes'] or digest(path) != pdf['sha256']:
                        raise ValueError('A01 institutional PDF differs from its verified receipt')
                    resources.append({'dataset_id': 'A01', 'resource': name, 'official_link': official_link,
                        'local_path': rel(path), 'local_bytes': pdf['bytes'], 'sha256': pdf['sha256'],
                        'status': 'verified_alternate_release', 'expected_files': 1, 'actual_files': 1,
                        'extraction_state': 'standalone PDF', 'attempt_evidence': rel(ESTERASE_SOURCE_RECEIPT),
                        'verification': pdf['verification'], 'reason': pdf['reason']})
                    continue
                resources.append({'dataset_id': 'A01', 'resource': name, 'official_link': official_link,
                    'status': 'source_transfer_failed', 'expected_files': 1, 'actual_files': 0,
                    'extraction_state': 'not_extracted', 'attempt_evidence': rel(ESTERASE_SOURCE_RECEIPT),
                    'reason': 'ACS and alternate routes returned HTTP 403 or timed out. The 25-page author copy is viewable via Bangor University.'})
                continue
            activity = load(ESTERASE_ACTIVITY_RECEIPT, {})
            if activity.get('original_raw_measurements_and_labels_verified'):
                resources.append({'dataset_id': 'A01', 'resource': name, 'official_link': official_link,
                    'local_path': activity['workbook_path'], 'local_bytes': activity['workbook_bytes'],
                    'sha256': activity['workbook_sha256'], 'expected_files': 1, 'actual_files': 1,
                    'status': 'verified_alternate_release', 'extraction_state': 'archive_in_place',
                    'verification': 'Verified immutable curator Git blob and checked all S3 measurement cells',
                    'attempt_evidence': rel(ESTERASE_ACTIVITY_RECEIPT),
                    'reason': 'Workbook verified against the curator mirror. Publisher did not provide a checksum.'})
    demo = load(ESIBANK_DEMO, {})
    if demo:
        item = demo['recovered_grover_source']
        path = ROOT / item['path']
        if digest(path) != item['sha256']:
            raise ValueError('Retrieved GROVER functional-group source differs from its verified author blob')
        resources.append({'dataset_id': 'D04', 'resource': path.name, 'status': 'publisher_verified',
            'expected_files': 1, 'actual_files': 1, 'local_bytes': item['bytes'], 'sha256': item['sha256'],
            'publisher_checksum': 'git:' + item['publisher_git_blob'], 'local_path': item['path'],
            'official_link': 'https://api.github.com/repos/antecede/EZSpecificity/git/blobs/' + item['publisher_git_blob'],
            'extraction_state': 'standalone', 'verification': 'Verified author Git blob and local SHA-256',
            'attempt_evidence': rel(ESIBANK_DEMO)})
    for item in load(ESIBANK_DEMO_DEPS, []):
        file = ROOT / item['local_path']
        if file.stat().st_size != item['bytes'] or digest(file) != item['sha256']:
            raise ValueError(f"Published EZSpecificity demo dependency differs from its PyPI receipt: {item['file']}")
        resources.append({'dataset_id': 'D04', 'resource': item['file'], 'status': 'publisher_verified',
            'expected_files': 1, 'actual_files': 1, 'local_bytes': item['bytes'], 'sha256': item['sha256'],
            'publisher_checksum': 'sha256:' + item['sha256'], 'local_path': item['local_path'],
            'official_link': item['official_link'], 'extraction_state': 'standalone',
            'verification': 'Wheel bytes matched the exact PyPI SHA-256 and installed author version',
            'attempt_evidence': rel(ESIBANK_DEMO_DEPS)})
    for item in load(OPENADMET_ENDPOINTS, {}).get('source_assets', []):
        archive_path, member = item['local_path'].split('#', 1)
        with ZipFile(ROOT / archive_path) as archive, archive.open(member) as stream:
            if archive.getinfo(member).file_size != item['bytes'] or file_digest(stream, 'sha256').hexdigest() != item['sha256']:
                raise ValueError(f"OpenADMET archived source differs from the endpoint receipt: {item['file']}")
        checks = 'Publisher MD5, archive member CRC and SHA-256 verified'
        if item.get('publisher_git_blob'):
            checks += '. Git blob verified against the mirrored publisher listing'
        resources.append({'dataset_id': 'A15', 'resource': item['file'], 'status': 'publisher_verified',
            'expected_files': 1, 'actual_files': 1, 'expected_bytes': item['bytes'], 'local_bytes': item['bytes'],
            'local_path': item['local_path'], 'sha256': item['sha256'], 'publisher_checksum': item['publisher_checksum'],
            'official_link': item['official_link'], 'verification': checks, 'extraction_state': 'archive_in_place',
            'attempt_evidence': rel(OPENADMET_ENDPOINTS)})
    for item in load(ORGANIZYME_RELEASE, {}).get('files', []):
        path = ROOT / item['local_path']
        if not path.is_file() or path.stat().st_size != item['local_bytes'] or digest(path) != item['sha256']:
            raise ValueError(f"OrganiZymeDB source file does not match its receipt: {item['file']}")
        resources.append({'dataset_id': 'B03', 'resource': item['file'], 'status': 'publisher_verified',
            'expected_files': 1, 'actual_files': 1, 'extraction_state': 'standalone',
            'attempt_evidence': rel(ORGANIZYME_RELEASE), **{key: value for key, value in item.items() if key != 'file'}})
    a02_receipt_path = OUTPUT / 'a02_structure_reconciliation_receipt.json'
    a02_receipt = load(a02_receipt_path, {})
    if a02_receipt:
        base = {'dataset_id': 'A02', 'expected_files': 1, 'actual_files': 1, 'attempt_evidence': rel(a02_receipt_path)}
        path = SOURCE_CHECKS / 'A02_goldman_reformat_blob.json'
        if digest(path) != a02_receipt['author_script_json_sha256']:
            raise ValueError('A02 reprocessor source file differs from receipt')
        script_git = a02_receipt['author_script_git_blob']
        resources.append({**base, 'resource': 'reformat_phosphatase.py', 'official_link': AUTHOR_BLOBS + script_git,
                          'local_path': rel(path), 'local_bytes': path.stat().st_size, 'sha256': digest(path),
                          'publisher_checksum': f'git:{script_git}', 'status': 'publisher_verified',
                          'verification': 'decoded author script verified against Git blob', 'extraction_state': 'Git API response'})
        for item in a02_receipt['source_archive_members']:
            resources.append({**base, 'resource': item['member'], 'official_link': AUTHOR_BLOBS + item['git_blob'],
                              'local_path': rel(ASSAYS) + '#' + item['member'], 'local_bytes': item['bytes'],
                              'sha256': item['sha256'], 'publisher_checksum': f"git:{item['git_blob']}",
                              'status': 'publisher_verified', 'verification': 'full ZIP member matched author Git blob',
                              'extraction_state': 'archive_in_place'})
        for item in a02_receipt['independent_sources']:
            path = SOURCE_CHECKS / item['file']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f"A02 additional source file differs from receipt: {item['file']}")
            resources.append({**base, 'resource': item['file'], 'official_link': item['url'], 'local_path': rel(path),
                              'local_bytes': item['bytes'], 'sha256': item['sha256'], 'status': 'verified_source_metadata',
                              'verification': 'independent chemical identity source and local SHA-256', 'extraction_state': 'standalone'})
    previous = read_csv(PREVIOUS / 'dataset_download_manifest.csv')
    drive_retries = load(SOURCE_CHECKS / 'drive/retry_results.json', [])
    alternate_receipt = SOURCE_CHECKS / 'D04_alternate_source_checks.json'
    alternate_checks = load(alternate_receipt, {})
    static_checks = {attempt['resource']: attempt for attempt in alternate_checks.get('google_static_probes', [])}
    publisher_followup = SOURCE_CHECKS / 'A14_A15_publisher_followup.json'
    followup = load(publisher_followup, {})
    for row in previous:
        status = row['status']
        title = row['resource']
        resource = {'dataset_id': row['dataset_id'], 'resource': title, 'official_link': row['official_link'],
            'local_path': row['local_path'], 'status': status, 'expected_bytes': row.get('expected_bytes'),
            'publisher_checksum': f"md5:{row['publisher_md5']}" if row.get('publisher_md5') else '', 'sha256': row['sha256'],
            'verification': row.get('verification'), 'extraction_state': 'archive_in_place' if '.zip' in row['local_path'] else 'standalone',
            'attempt_evidence': rel(PREVIOUS / 'dataset_download_manifest.csv'), 'reason': row.get('limitation'),
            'expected_files': row.get('members') or 1, 'actual_files': (row.get('members') or 1) if status.startswith(('verified', 'publisher')) else 0}
        if row['dataset_id'] == 'D04' and status == 'blocked':
            filename = title.split(' author ')[0]
            matched = [x for x in drive_retries if x['resource'] == filename]
            resource['status'] = 'blocked_network'
            if matched:
                attempts = [f"{x['entry']} curl={x['exit']}" for x in matched]
                evidence = rel(SOURCE_CHECKS / 'drive/retry_results.json')
                if filename in static_checks:
                    attempts.append(f"static Google endpoint HTTP {static_checks[filename]['http_status']}")
                    evidence += ' | ' + rel(alternate_receipt)
                if filename == '2023_brenda.tar.gz' and followup.get('d04_additional_probes'):
                    attempts.extend(f"{x['target']} curl={x['curl_exit']}" for x in followup['d04_additional_probes'])
                    evidence += ' | ' + rel(publisher_followup)
                resource.update(reason='; '.join(attempts), attempt_evidence=evidence, actual_files=0)
        elif 'D04_ESIBank' in row['local_path']:
            resource['extraction_state'] = '57 author tables extracted unchanged'
        path = ROOT / row['local_path'].split('#')[0] if row['local_path'] else None
        if path and path.is_file() and not row['sha256']:
            resource['sha256'] = digest(path)
        if path and path.is_file():
            resource['local_bytes'] = path.stat().st_size
        resources.append(resource)
    for alternate in alternate_checks.get('alternate_materials', []):
        path = ROOT / alternate['local_path']
        if not path.is_file() or digest(path) != alternate['sha256']:
            raise ValueError(f"D04 alternate source evidence changed: {alternate['name']}")
        resources.append({'dataset_id': 'D04', 'resource': alternate['name'], 'official_link': alternate['url'],
            'status': 'verified_alternate_metadata', 'local_path': rel(path), 'local_bytes': path.stat().st_size,
            'expected_files': 1, 'actual_files': 1, 'sha256': alternate['sha256'],
            'verification': alternate['classification'], 'extraction_state': 'source metadata only',
            'reason': alternate['reason'], 'attempt_evidence': rel(alternate_receipt)})
    for item in followup.get('resources', []):
        path = ROOT / item['local_path']
        if not path.is_file() or path.stat().st_size != item['local_bytes'] or digest(path) != item['sha256']:
            raise ValueError(f"Publisher evidence changed: {item['resource']}")
        resources.append({**item, 'attempt_evidence': rel(publisher_followup),
                          'extraction_state': 'validated in archive' if path.suffix in {'.zip', '.whl'} else 'standalone'})
    pmc_receipt = SOURCE_CHECKS / 'pmc_cloud_download_receipt.json'
    pmc_downloads = load(pmc_receipt, [])
    pmc_datasets = set()
    for release in pmc_downloads:
        index_path = ROOT / release['index_path']
        if digest(index_path) != release['index_sha256'] or release['jats_supplement_refs_match'] is not True:
            raise ValueError(f"Incomplete PMC release evidence for {release['pmcid']}")
        for item in release['files']:
            path = ROOT / item['local_path']
            if not path.is_file() or path.stat().st_size != item['expected_bytes'] or digest(path) != item['sha256']:
                raise ValueError(f"PMC source file no longer matches verified receipt: {item['key']}")
            resources.append({**item, 'resource': Path(item['key']).name, 'publisher_checksum': f"etag:{item['s3_etag']}",
                              'status': 'publisher_verified', 'expected_files': 1, 'actual_files': 1,
                              'extraction_state': 'standalone', 'attempt_evidence': rel(pmc_receipt)})
        pmc_datasets.add(release['dataset_id'])
    cyp_references = get_cyp_references()
    if cyp_references:
        path = SOURCE_CHECKS / 'A14_cyp_reference_current.tsv'
        for dataset in ('A14', 'A15'):
            resources.append({'dataset_id': dataset, 'resource': path.name, 'official_link': CYP_REFERENCE_QUERY,
                'status': 'verified_source_metadata', 'local_path': rel(path), 'local_bytes': path.stat().st_size,
                'sha256': digest(path), 'expected_files': 1, 'actual_files': 1,
                'verification': f'{len(cyp_references)} reviewed human entries, sequence length and version checked',
                'extraction_state': 'standalone', 'attempt_evidence': rel(path.with_suffix('.headers')),
                'reason': 'Canonical reference sequences only; experimental construct sequence remains unresolved'})
    for item in verified_lot_certificates(protein_lots()).values():
        resources.append({'dataset_id': 'A15', 'resource': f"DLS original certificate for lot {item['lot_number']}",
            'official_link': item['verified_download_url'], 'local_path': item['local_path'],
            'local_bytes': item['bytes'], 'expected_files': 1, 'actual_files': 1, 'sha256': item['sha256'],
            'status': 'verified_publisher_document', 'extraction_state': 'standalone PDF',
            'verification': f"{item['pdf_pages']} PDF pages read; exact assay lot, catalogue and formulation confirmed",
            'attempt_evidence': rel(DLS_COA_RECEIPT) + ' | ' + rel(SOURCE_CHECKS / 'A15_DLS_CoA_lookup_receipt.json'),
            'reason': 'Original supplier certificate does not disclose the complete construct sequence'})
    supplier_followup = load(SUPPLIER_DOCUMENT_RECHECK, {})
    for item in supplier_followup.get('verified_documents', []):
        path = ROOT / item['local_path']
        if digest(path) != item['sha256']:
            raise ValueError(f'Supplier PDF differs from its downloaded receipt: {path.name}')
        source_file_check(path, item)
        resources.append({'dataset_id': 'A15', 'resource': f"DLS corroborating catalogue certificate for lot {item['lot_number']}",
            'official_link': item['official_link'], 'local_path': item['local_path'], 'local_bytes': item['bytes'],
            'expected_files': 1, 'actual_files': 1, 'sha256': item['sha256'],
            'status': 'verified_alternate_metadata', 'extraction_state': 'standalone PDF',
            'verification': f"{item['pdf_pages']} PDF pages rendered and checked; catalogue and supplier formulation confirmed",
            'attempt_evidence': rel(SUPPLIER_DOCUMENT_RECHECK),
            'reason': f"Catalogue evidence only; frozen assay lot is {item['assay_lot']}"})

    third = load(SOURCE_CHECKS / 'archive_fallback_receipt.json', [])
    by_name = {row['resource']: row for row in third}
    for row in load(SOURCE_CHECKS / 'verified_author_assets.json', []):
        dataset = row['study'][:3]
        resource_path = SOURCE_CHECKS / row['resource']
        if 'verified_reused' == row['status'] and not resource_path.is_file():
            continue  # these entries are already tracked as source archive members
        status, reason = row['status'], ''
        if status == 'transfer_unresolved':
            observed = by_name.get('A13_release_codeload.zip', {})
            status = 'verified_alternate_release' if observed.get('status') == 'verified_downloaded' else 'blocked_network'
            if status == 'verified_alternate_release':
                resource_path = SOURCE_CHECKS / observed['resource']
                reason = 'Zenodo transfer stalled; same author v1.0.0 Git tree downloaded and all blobs verified'
            else:
                reason = (row.get('attempts') or [{}])[-1].get('error', '')
        resources.append({'dataset_id': dataset, 'resource': row['resource'], 'official_link': row['url'],
            'status': status, 'reason': reason, 'local_path': rel(resource_path),
            'local_bytes': resource_path.stat().st_size if resource_path.is_file() else 0,
            'expected_files': 1, 'actual_files': int(resource_path.is_file()), 'publisher_checksum': row.get('publisher_checksum'),
            'sha256': digest(resource_path) if resource_path.is_file() else '',
            'verification': 'verified pinned Git contents' if status == 'verified_alternate_release' else 'source receipt and local digest',
            'extraction_state': 'validated in original archive' if resource_path.suffix == '.zip' else 'standalone',
            'attempt_evidence': rel(SOURCE_CHECKS / 'verified_author_assets.json')})
    for entry in third:
        if entry['resource'] in {'A13_release_codeload.zip', 'A15_raw_spectra.zip.tail'}:
            dataset = entry['resource'][:3]
            file = SOURCE_CHECKS / entry['resource']
            resources.append({'dataset_id': dataset, 'resource': entry['resource'], 'official_link': entry['url'],
                'status': entry['status'], 'reason': entry['verification'] + (' ' + entry['error'] if entry['error'] else ''),
                'local_path': rel(file), 'local_bytes': entry['bytes'], 'expected_files': 1,
                'actual_files': int(entry['status'] == 'verified_downloaded'), 'sha256': digest(file) if file.is_file() else '',
                'verification': entry['verification'], 'extraction_state': 'archive in place' if file.suffix == '.zip' else 'range sample',
                'attempt_evidence': rel(SOURCE_CHECKS / 'archive_fallback_receipt.json')})
    raw_spectra = load(SOURCE_CHECKS / 'A15_spectra_zenodo.json', {})
    if raw_spectra:
        entry, = raw_spectra['files']
        target = SOURCE_CHECKS / 'openadmet_raw_spectra' / Path(entry['key']).name
        status_path = target.parent / 'status.json'
        transfer = load(status_path, {})
        verified = (transfer.get('status') == 'publisher_verified'
                    and transfer.get('zip_member_crc_verified') is True
                    and target.is_file() and target.stat().st_size == entry['size'])
        if verified:
            for sample in resources:
                if sample['resource'] == 'A15_raw_spectra.zip.tail':
                    sample.update(status='historical_range_sample',
                                  reason='Initial byte-range probe; full verified archive recorded separately')
        resources.append({'dataset_id': 'A15', 'resource': target.name, 'official_link': entry['links']['self'],
            'expected_bytes': entry['size'], 'publisher_checksum': entry['checksum'], 'expected_files': 1,
            'local_bytes': target.stat().st_size if verified else sum(p.stat().st_size for p in target.parent.glob('*.block')),
            'actual_files': int(verified), 'status': 'publisher_verified' if verified else 'range_verified_incomplete',
            'verification': f"publisher MD5, local SHA-256, and {transfer['member_count']} ZIP member CRCs" if verified else '',
            'local_path': rel(target), 'sha256': transfer.get('sha256', ''), 'attempt_evidence': rel(status_path),
            'reason': '' if verified else 'resumable transfer in progress or incomplete; model inputs use author tables',
            'extraction_state': 'archive_in_place' if verified else 'not_extracted'})
    spectra_tables = SOURCE_CHECKS / 'A15_spectra_tables_verification.json'
    for index in load(spectra_tables, []):
        if not index.get('complete_member_crc_verified'):
            continue
        file = SOURCE_CHECKS / 'openadmet_spectra_tables' / index['resource']
        resources.append({'dataset_id': 'A15', 'resource': index['resource'], 'official_link': index['official_link'],
            'status': 'verified_complete_archive_member', 'local_path': rel(file), 'local_bytes': index['bytes'],
            'sha256': index['sha256'], 'expected_files': 1, 'actual_files': 1,
            'verification': f"complete member verified by provider byte range and ZIP CRC {index['member_crc32']}",
            'extraction_state': 'extracted', 'attempt_evidence': rel(spectra_tables)})
    # Include the attachments and reference registries discovered during the task,
    # with the last actual outcome for each unchanged source filename.
    discoveries = {}
    for receipt in ('first_official_downloads.json', 'second_official_downloads.json',
                    'dataset_source_verification.json', 'corrected_source_probes.json', 'publisher_supplement_fallbacks.json'):
        for probe in load(SOURCE_CHECKS / receipt, []):
            name = probe.get('resource') or probe.get('name')
            if name:
                discoveries[name] = probe, receipt
    for name, (probe, receipt) in discoveries.items():
        if name in TABLE_DOCUMENTS.values() or not re.match(r'[ABD]\d{2}_', name):
            continue
        replaced = (name in {'A12_Author_PMC_oa.xml', 'A13_Author_PMC_oa.xml', 'A13_europepmc_supplements.zip'}
                    and name[:3] in pmc_datasets)
        corrected_cyp = name == 'A14_cyp_reference.tsv' and cyp_references
        if replaced or corrected_cyp:
            resources.append({'dataset_id': name[:3], 'resource': name, 'official_link': probe['url'],
                'status': 'historical_source_replaced', 'expected_files': 1, 'actual_files': 0,
                'attempt_evidence': rel(SOURCE_CHECKS / receipt) + ' | ' + rel(
                    pmc_receipt if replaced else SOURCE_CHECKS / 'A14_cyp_reference_current.headers'),
                'reason': 'Verified versioned PMC full text and all author attachments recorded separately' if replaced else
                          'Corrected UniProt accessions and API fields verified in A14_cyp_reference_current.tsv'})
            continue
        file = SOURCE_CHECKS / name
        alternate = name in {'A12_PMC_supplement.pdf', 'A13_PMC_supplement.pdf', 'A13_ired_paper_supplement.pdf'}
        alternate_path = SOURCE_CHECKS / f'{name[:3]}_nature_media_supplement.pdf'
        if not file.is_file() and alternate and alternate_path.is_file():
            file = alternate_path
        verification = ''
        reason = probe.get('error') or 'source response did not match expected attachment type'
        if file.is_file():
            try:
                file_receipt = probe if file.name == name else discoveries.get(file.name, ({}, None))[0]
                verification = source_file_check(file, file_receipt)
            except (ValueError, BadZipFile, ElementTree.ParseError, OSError) as exc:
                reason = f'Cached source content failed verification: {exc}'
        ok = bool(verification)
        resources.append({'dataset_id': name[:3], 'resource': name, 'official_link': probe['url'],
            'status': ('verified_alternate_release' if file.name != name else 'verified_source_metadata') if ok else 'source_transfer_failed',
            'local_path': rel(file),
            'sha256': digest(file) if ok else '', 'local_bytes': file.stat().st_size if ok else 0,
            'expected_files': 1, 'actual_files': int(ok),
            'extraction_state': 'standalone' if ok else 'not_extracted', 'attempt_evidence': rel(SOURCE_CHECKS / receipt),
            'reason': '' if ok else reason, 'verification': verification})
    for dataset, file in TABLE_DOCUMENTS.items():
        path = SOURCE_CHECKS / file
        if path.is_file():
            verification = source_file_check(path, discoveries.get(file, ({}, None))[0])
            resources.append({'dataset_id': dataset, 'resource': file, 'official_link': sources[dataset],
                'status': 'verified_source_metadata', 'local_path': rel(path), 'local_bytes': path.stat().st_size, 'sha256': digest(path),
                'expected_files': 1, 'actual_files': 1, 'verification': verification,
                'extraction_state': 'standalone', 'attempt_evidence': rel(path)})
    a13_versions = SOURCE_CHECKS / 'A13_release_sequences_crosscheck.json'
    if a13_versions.is_file():
        resources.append({'dataset_id': 'A13', 'resource': 'Mendeley v1/v2 sequence inventories',
            'official_link': 'https://doi.org/10.17632/jn4sfsrz8x.2', 'status': 'verified_source_metadata',
            'local_path': rel(a13_versions), 'local_bytes': a13_versions.stat().st_size, 'sha256': digest(a13_versions),
            'expected_files': 1, 'actual_files': 1, 'verification': 'versions have identical published sequence table SHA-256',
            'extraction_state': 'standalone', 'attempt_evidence': rel(a13_versions)})
    b04_release = load(SOURCE_CHECKS / 'B04_Zenodo_release.json', {})
    if b04_release:
        with ZipFile(ASSAYS) as archive:
            for entry in b04_release['files']:
                key = entry['key']
                if key == 'Code.zip':
                    path = SOURCE_CHECKS / 'B04_Code.zip'
                    receipt = load(SOURCE_CHECKS / 'b04_code_receipt.json', {})
                    valid = path.is_file() and digest(path, 'md5') == entry['checksum'].split(':')[1]
                    resources.append({'dataset_id': 'B04', 'resource': 'Code.zip', 'official_link': entry['links']['self'],
                        'status': 'publisher_verified' if valid else 'blocked_network', 'local_path': rel(path),
                        'expected_bytes': entry['size'], 'publisher_checksum': entry['checksum'],
                        'local_bytes': path.stat().st_size if valid else receipt.get('verified_range_bytes', 0),
                        'expected_files': 1, 'actual_files': int(valid), 'sha256': digest(path) if valid else '',
                        'verification': 'published MD5 verified' if valid else '',
                        'reason': '' if valid else 'publisher transfer has not yielded all verified byte ranges',
                        'extraction_state': 'archive_in_place' if valid else 'not_extracted',
                        'attempt_evidence': rel(SOURCE_CHECKS / 'b04_code_receipt.json'),})
                    continue
                member = 'B04_EnzEngDB/' + key
                with archive.open(member) as stream:
                    computed = file_digest(stream, 'md5').hexdigest()
                if computed != entry['checksum'].split(':')[1]:
                    raise ValueError(f'EnzEngDB cached author archive failed MD5: {key}')
                resources.append({'dataset_id': 'B04', 'resource': key, 'official_link': entry['links']['self'],
                    'status': 'publisher_verified', 'local_path': rel(ASSAYS) + '#' + member,
                    'expected_bytes': entry['size'], 'local_bytes': archive.getinfo(member).file_size,
                    'expected_files': 1, 'actual_files': 1, 'publisher_checksum': entry['checksum'],
                    'verification': 'published MD5 verified by reading cached member', 'extraction_state': 'archive_in_place',
                    'attempt_evidence': rel(SOURCE_CHECKS / 'B04_Zenodo_release.json')})
    rechecked = {(row['dataset_id'], row['resource']): row for row in load(ENDPOINT_RECHECK, [])}
    for resource in resources:
        check = rechecked.get((resource['dataset_id'], resource['resource']))
        if check and resource['status'] in {'blocked_network', 'source_transfer_failed'}:
            resource['reason'] = f"{resource.get('reason', '')} | Latest official recheck: {check['status']} (curl={check['curl_exit']})"
            resource['attempt_evidence'] += ' | ' + rel(ENDPOINT_RECHECK)
    reconcile_catnip_resources(resources)
    reconcile_reactzyme_publication(resources)
    reconcile_cage_resources(resources)
    reconcile_reactzyme_resources(resources)
    reconcile_ppest_resources(resources)
    reconcile_nitrilase_resources(resources)
    reconcile_enzengdb_sources(resources)
    corroborate_failed_asset_sources(resources)
    resources_by_id = {(row['dataset_id'], row['resource']): row for row in resources}
    new_downloads = load(VERIFIED_ORIGINAL_DOWNLOADS, [])
    for item in new_downloads:
        path = ROOT / item['path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f"Newly downloaded original changed after verification: {item['resource']}")
        key = item['dataset_id'], item['resource']
        row = resources_by_id.get(key)
        if row is None:
            row = {'dataset_id': key[0], 'resource': key[1]}
            resources.append(row)
        previous = row.get('attempt_evidence', '')
        row.update(official_link=item.get('source_url', item['url']), local_path=item['path'],
                   status=item.get('status', 'publisher_verified'),
                   sha256=item['sha256'], local_bytes=item['bytes'], expected_bytes=item['bytes'],
                   expected_files=1, actual_files=1, extraction_state='standalone',
                   publisher_checksum=item.get('publisher_crc32c') or (f"md5:{item['publisher_md5']}" if item.get('publisher_md5') else ''),
                   verification=item['verification'], reason=item.get('reason', ''),
                   attempt_evidence=' | '.join(filter(None, (previous, rel(VERIFIED_ORIGINAL_DOWNLOADS)))))
    split_checksums = load(ESIBANK_SPLIT_PUBLISHER_CHECKSUMS, {})
    split_tables_verified = split_checksums.get('counts') == {'verified': 48, 'unverified': 0, 'different': 0}
    if split_tables_verified:
        key = 'D04', 'ESIBank official split table membership'
        if row := resources_by_id.get(key):
            row['verification'] += '; all 48 archived split CSVs match the author Drive file sizes and CRC32C'
            row['attempt_evidence'] += ' | ' + rel(ESIBANK_SPLIT_PUBLISHER_CHECKSUMS)
    base_checksums = load(ESIBANK_BASE_PUBLISHER_CHECKSUMS, {})
    if base_checksums.get('verified') == 5 and split_tables_verified:
        key = 'D04', 'D04_ESIBank_BRENDA_benchmark_tables.zip'
        if row := resources_by_id.get(key):
            row['verification'] = 'Local archive preserving five BRENDA base tables and 48 official split tables; all 53 files checked against author Drive length and CRC32C'
            row['attempt_evidence'] = ' | '.join((rel(ESIBANK_BASE_PUBLISHER_CHECKSUMS), rel(ESIBANK_SPLIT_PUBLISHER_CHECKSUMS)))
    transfer_snapshot = load(ESIBANK_INCOMPLETE_TRANSFERS, {})
    partial_transfers = []
    quota_transfers = []
    for transfer in transfer_snapshot.get('transfers', []):
        key = 'D04', transfer['resource']
        row = resources_by_id.get(key)
        if row and row['status'] in RESOURCE_REVIEW_STATES:
            quota_reported = transfer['state'] == 'provider_download_quota'
            status = 'provider_download_quota' if quota_reported else 'resumable_download_incomplete'
            reason = ('Google Drive reported its original file download quota. The partial file is retained for resuming after the quota clears.'
                      if quota_reported else 'The complete file checksum has yet to pass.')
            row.update(status=status, expected_bytes=transfer['expected_bytes'],
                       local_bytes=transfer['partial_bytes_observed'], publisher_checksum=transfer['publisher_checksum'],
                       extraction_state='partial transfer',
                       reason=f"{reason} Observed at {transfer['status_updated_at']}.")
            row['attempt_evidence'] += ' | ' + rel(ESIBANK_INCOMPLETE_TRANSFERS)
            (quota_transfers if quota_reported else partial_transfers).append(transfer['resource'])
    if any(item['resource'] == 'Official ESIBank BRENDA source directory' for item in new_downloads):
        if row := resources_by_id.get(('D04', 'Complete original split model feature stores')):
            row['reason'] = 'The official BRENDA directory has been downloaded. Some original feature stores are still pending.'
            row['attempt_evidence'] += ' | ' + rel(VERIFIED_ORIGINAL_DOWNLOADS)
            if quota_transfers or partial_transfers:
                status = 'provider_download_quota' if quota_transfers else 'resumable_download_incomplete'
                details = [f"Provider quota for {', '.join(quota_transfers)}."] if quota_transfers else []
                if partial_transfers:
                    details.append(f"Partial transfer retained for {', '.join(partial_transfers)}.")
                row.update(status=status, reason=' '.join(details))
                row['attempt_evidence'] += ' | ' + rel(ESIBANK_INCOMPLETE_TRANSFERS)
    a04_links = load(A04_PUBMED_LINKOUT, {})
    if a04_links.get('status') == 200:
        key = 'A04', 'Black et al. RSC supplementary PDF'
        if row := resources_by_id.get(key):
            if row['status'] in RESOURCE_REVIEW_STATES:
                row['reason'] += ' PubMed LinkOut for PMID 25574524 lists the publisher and the article mirror, with no separate supplement link.'
            row['attempt_evidence'] += ' | ' + rel(A04_PUBMED_LINKOUT)
    return sources, resources


def reconcile_reactzyme_resources(resources):
    release = load(REACTZYME_ASSETS, {})
    for group in ('esm2', 'saprot', 'unimol', 'author_sources'):
        for item in release.get(group, []):
            verified = item['status'] == 'publisher_verified'
            path = ROOT / item['local_path'] if verified else None
            if path and (not path.is_file() or path.stat().st_size != item['expected_bytes'] or digest(path) != item['sha256']):
                raise ValueError(f"ReactZyme asset differs from its verified source: {item['name']}")
            checksum_field = next((f'{kind}:{item[key]}' for kind, key in (
                ('sha256', 'publisher_sha256'), ('git', 'publisher_git_blob'), ('etag', 'publisher_etag')) if item.get(key)), '')
            checked = 'publisher checksum and local SHA-256 verified' if verified else ''
            if item.get('zip_members_crc_verified'):
                checked += f"; {item['zip_members_crc_verified']} checkpoint ZIP members CRC verified"
            resources.append({'dataset_id': 'D01', 'resource': item['name'], 'official_link': item['official_link'],
                'expected_bytes': item['expected_bytes'], 'expected_files': 1, 'actual_files': int(verified),
                'publisher_checksum': checksum_field, 'sha256': item.get('sha256'),
                'local_path': rel(path) if path else '', 'local_bytes': item['received_bytes'],
                'verification': checked, 'extraction_state': 'standalone' if verified else 'partial transfer',
                'status': 'publisher_verified' if verified else 'range_verified_incomplete',
                'reason': '' if verified else 'Published payload kept as partial bytes; see attempted transfers',
                'attempt_evidence': rel(REACTZYME_ASSETS)})
    mat = load(REACTZYME_MAT, {})
    mat_graphs = load(REACTZYME_MAT_GRAPHS, {})
    availability = load(REACTZYME_AVAILABILITY, {})
    if mat:
        evidence, reason = rel(REACTZYME_MAT), mat['reason']
        if availability:
            evidence += ' | ' + rel(REACTZYME_AVAILABILITY)
            reason += ' ' + availability['mat_followup']
        if mat_graphs.get('additional_mat_weight_routes'):
            evidence += ' | ' + rel(REACTZYME_MAT_GRAPHS)
            reason += ' Original metadata and author-port weight routes were also probed without HTTP response bytes.'
        resources.append({'dataset_id': 'D01', 'resource': 'MAT original pretrained_weights.pt',
            'official_link': mat['official_link'], 'status': 'blocked_network', 'expected_files': 1, 'actual_files': 0,
            'attempt_evidence': evidence, 'reason': reason})
    for item in availability.get('resources', []):
        resources.append({'dataset_id': 'D01', 'expected_files': 1, 'actual_files': 0,
                          'attempt_evidence': rel(REACTZYME_AVAILABILITY), **item})
    split_receipt = load(REACTZYME_SPLITS_RECEIPT, {})
    if split_receipt:
        for item, validation in (
                (split_receipt['source'], f"CRC and {split_receipt['source']['git_blobs_verified']} publisher Git blobs verified"),
                (split_receipt['original_zenodo_metadata'], 'Original Zenodo record parsed and shared file MD5 checksums verified')):
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'ReactZyme source differs from its split preparation receipt: {path.name}')
            resources.append({'dataset_id': 'D01', 'resource': path.name, 'expected_files': 1, 'actual_files': 1,
                'status': 'publisher_verified', 'expected_bytes': item['bytes'], 'local_bytes': item['bytes'],
                'sha256': item['sha256'], 'local_path': item['local_path'], 'official_link': item['official_link'],
                'extraction_state': 'archive_in_place' if path.suffix == '.zip' else 'standalone',
                'verification': validation, 'attempt_evidence': rel(REACTZYME_SPLITS_RECEIPT)})


def reconcile_reactzyme_publication(resources):
    receipt = SOURCE_CHECKS / 'D01_NeurIPS_publisher_receipt.json'
    for item in load(receipt, []):
        path = ROOT / item['local_path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'ReactZyme publisher PDF differs from the verification receipt: {path.name}')
        resources.append({'dataset_id': 'D01', 'resource': item['resource'], 'official_link': item['official_link'],
            'local_path': rel(path), 'expected_bytes': item['bytes'], 'local_bytes': item['bytes'],
            'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1, 'status': 'verified_publisher_document',
            'verification': f"{item['pdf_pages']} PDF pages parsed; SHA-256 checked",
            'extraction_state': 'standalone PDF', 'attempt_evidence': rel(receipt)})


def cage_audit_receipt():
    checked = OUTPUT / 'enzymecage_native_input_audit.json'
    return checked if checked.is_file() else OUTPUT / 'enzymecage_input_preflight.json'


def reconcile_cage_resources(resources):
    receipt_path = cage_audit_receipt()
    receipt = load(receipt_path, {})
    if not receipt.get('author_drive_archive'):
        return
    archive = receipt['author_drive_archive']
    source = receipt['author_source']
    rows = [{
        'resource': 'EnzymeCAGE author checkpoint archive', 'official_link': archive['official_link'],
        'local_path': archive['local_path'], 'sha256': archive['sha256'], 'expected_bytes': archive['bytes'],
        'verification': f"{len(archive['members'])} members read with ZIP CRC; five checkpoints match the publisher hub",
        'extraction_state': 'archive_in_place'
    }, {
        'resource': 'EnzymeCAGE author source archive', 'official_link': 'https://github.com/GENTEL-lab/EnzymeCAGE',
        'local_path': source['archive_path'], 'sha256': source['archive_sha256'],
        'verification': 'used native modules and configurations match the publisher Git objects',
        'extraction_state': 'archive_in_place'
    }]
    for checkpoint in receipt['checkpoints']:
        rows.append({'resource': checkpoint['path'], 'official_link': checkpoint['official_link'],
            'local_path': checkpoint['local_path'], 'sha256': checkpoint['sha256'],
            'expected_bytes': checkpoint['size_bytes'], 'publisher_checksum': 'sha256:' + checkpoint['sha256'],
            'verification': 'publisher SHA-256 and all checkpoint ZIP member CRCs',
            'extraction_state': 'standalone checkpoint'})
    esm_path = SOURCE_CHECKS / 'D02_D03_ESMC_600M_receipt.json'
    esm = load(esm_path, {})
    if esm.get('status') == 'publisher_verified':
        rows.append({'resource': 'ESM-C 600M original compatibility-format weights',
            'official_link': esm['official_link'], 'local_path': esm['local_path'], 'sha256': esm['publisher_sha256'],
            'expected_bytes': esm['publisher_bytes'], 'publisher_checksum': 'sha256:' + esm['publisher_sha256'],
            'verification': f"publisher SHA-256 and {esm['crc_verified_member_count']} ZIP member CRCs",
            'extraction_state': 'standalone checkpoint', 'attempt_evidence': rel(esm_path)})
    for row in rows:
        path = ROOT / row['local_path']
        if digest(path) != row['sha256'] or path.stat().st_size != row.get('expected_bytes', path.stat().st_size):
            raise ValueError(f'EnzymeCAGE asset differs from its audited copy: {path.name}')
        for dataset in ('D02', 'D03'):
            resources.append({**row, 'dataset_id': dataset, 'status': 'publisher_verified' if row.get('publisher_checksum')
                              else 'verified_author_release', 'local_bytes': path.stat().st_size,
                              'expected_files': 1, 'actual_files': 1,
                              'attempt_evidence': row.get('attempt_evidence', rel(receipt_path))})


def reconcile_catnip_resources(resources):
    split_path = SOURCE_CHECKS / 'A12_pinned_split_receipt.json'
    for split in load(split_path, {}).get('records', []):
        if not split.get('official_git_blob_download_verified'):
            continue
        path = ROOT / split['local_path']
        if path.stat().st_size != split['bytes'] or digest(path) != split['sha256']:
            raise ValueError(f'Downloaded CATNIP split differs from the verification receipt: {path.name}')
        resources.append({'dataset_id': 'A12', 'resource': split['file'], 'official_link': split['official_git_blob_api_url'],
            'local_path': rel(path), 'local_bytes': split['bytes'], 'expected_bytes': split['bytes'],
            'sha256': split['sha256'], 'publisher_checksum': 'git:' + split['author_git_blob'],
            'expected_files': 1, 'actual_files': 1, 'status': 'publisher_verified',
            'verification': 'canonical author Git blob, SHA-256 and byte match to frozen source ZIP member',
            'extraction_state': 'standalone', 'attempt_evidence': rel(split_path)})
    constructs = load(CATNIP_CONSTRUCT_AUDIT, {})
    for item in constructs.get('source_repository_probes', []):
        path = ROOT / item['local_path']
        if digest(path) != item['sha256']:
            raise ValueError(f'CATNIP source metadata differs from its receipt: {path.name}')
        resources.append({'dataset_id': 'A12', 'resource': path.name, 'official_link': item['url'],
            'local_path': item['local_path'], 'local_bytes': path.stat().st_size, 'sha256': item['sha256'],
            'expected_files': 1, 'actual_files': 1, 'status': 'verified_source_metadata', 'extraction_state': 'standalone',
            'verification': f"Author GitHub API listing parsed with {item['entries']} entries",
            'attempt_evidence': rel(CATNIP_CONSTRUCT_AUDIT)})
    audit = verified_catnip_workbook_audit()
    release_evidence = rel(CATNIP_CONSTRUCT_AUDIT)
    no_file_reason = 'Pinned author path returned HTTP 404. File history and release list had no entries.'
    if audit and all(not version['sequence_named_assets'] for version in audit['hub_revisions'].values()):
        release_evidence += ' | ' + rel(CATNIP_WORKBOOK_AUDIT)
        no_file_reason += f" Neither of the named files appears in the {len(audit['hub_revisions'])} public Hub revision listings."
    for item in constructs.get('author_sequence_asset_transfers', []):
        resources.append({'dataset_id': 'A12', 'resource': item['resource'], 'official_link': item['official_link'],
            'expected_files': 1, 'actual_files': 0, 'status': 'no_public_release_located',
            'reason': no_file_reason, 'attempt_evidence': release_evidence})
    if reference_audit := verified_references():
        for response in reference_audit['database_responses']:
            path = ROOT / response['local_path']
            resources.append({'dataset_id': 'A12', 'resource': path.name, 'official_link': response['official_link'],
                'local_path': response['local_path'], 'local_bytes': response['bytes'], 'sha256': response['sha256'],
                'expected_files': 1, 'actual_files': 1, 'status': 'verified_downloaded', 'extraction_state': 'standalone',
                'verification': f"Complete API response with {response['returned_unique_accessions']} accession records",
                'reason': reference_audit['scope'], 'attempt_evidence': rel(CATNIP_REFERENCE_RECEIPT)})
    if audit:
        path = ROOT / audit['crosswalk']
        resources.append({'dataset_id': 'A12', 'resource': 'CATNIP historical workbook and source assay crosswalk',
            'official_link': audit['hub'], 'local_path': rel(path), 'local_bytes': path.stat().st_size,
            'sha256': audit['crosswalk_sha256'], 'expected_files': 1, 'actual_files': 1,
            'status': 'verified_source_metadata', 'extraction_state': 'derived source-cell crosswalk',
            'verification': f"{audit['reaction_workbook_matching_pairs']}/{audit['frozen_pair_count']} assay pairs linked to the source workbook",
            'reason': 'Source-cell and version differences retained separately from the frozen labels.',
            'attempt_evidence': rel(CATNIP_WORKBOOK_AUDIT)})
    receipt_path = SOURCE_CHECKS / 'A12_catnip_hub_receipt.json'
    receipt = load(receipt_path, {})
    if not receipt:
        return
    current = receipt['snapshots'][0]
    for item in [*receipt['snapshots'], *receipt['records']]:
        if '#' not in item['local_path']:
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f"CATNIP source differs from the verification receipt: {path.name}")
        title = item.get('resource') or f"CATNIP directory at {item['revision'][:7]}"
        reason = (f"{item['scope']}: {item['download_source']}" if 'scope' in item else
                  f"Pinned JSON mirror directory with {item['listed_files']} file entries")
        download_log = ('A12_HF_download_attempts.json' if title.endswith('08292025.xlsx') else
                        'A12_HF_inventory_transfer.json')
        resources.append({'dataset_id': 'A12', 'resource': title, 'official_link': item['official_link'],
            'local_path': item['local_path'], 'local_bytes': item['bytes'], 'expected_bytes': item['bytes'],
            'sha256': item['sha256'], 'publisher_checksum': item.get('publisher_checksum', ''),
            'expected_files': 1, 'actual_files': 1, 'status': 'publisher_verified' if 'resource' in item else 'verified_alternate_metadata',
            'reason': reason, 'verification': 'release bytes and repository checksum' if 'resource' in item else 'immutable revision directory',
            'extraction_state': 'archive_in_place' if '#' in item['local_path'] else 'standalone',
            'attempt_evidence': rel(receipt_path) + ' | ' + rel(SOURCE_CHECKS / download_log)})
    fallback = {'A12_catnip_hf_tree.json': current['local_path'], 'A12_hf_model_card.html': rel(receipt_path),
                'A12_catnip_raw_hf_revision.html': rel(receipt_path)}
    for resource in resources:
        if resource['dataset_id'] != 'A12' or resource['resource'] not in fallback:
            continue
        path = ROOT / fallback[resource['resource']]
        resource.update(status='verified_alternate_metadata', local_path=rel(path), local_bytes=path.stat().st_size,
                        sha256=digest(path), actual_files=1, verification='equivalent revision evidence; original HTML/JSON transfer failed',
                        extraction_state='standalone', reason=resource['reason'] + ' | Official rendered site and pinned mirror corroborated',
                        attempt_evidence=resource['attempt_evidence'] + ' | ' + rel(receipt_path))


def verified_catnip_workbook_audit():
    audit = load(CATNIP_WORKBOOK_AUDIT, {})
    if audit and (digest(ROOT / audit['crosswalk']) != audit['crosswalk_sha256']
                  or digest(ROOT / audit['frozen_observations']) != audit['frozen_observations_sha256']
                  or audit['frozen_observations_modified']):
        raise ValueError('CATNIP workbook crosswalk or frozen source differs from its receipt')
    return audit


def reconcile_ppest_resources(resources):
    receipt_path = OUTPUT / 'b01_csiro_release_verification.json'
    receipt = load(receipt_path, {})
    for row in receipt.get('records', []):
        cached_member = '#' in row['local_path']
        if not cached_member and digest(ROOT / row['local_path']) != row['sha256']:
            raise ValueError(f"CSIRO sidecar differs from the verification receipt: {row['file']}")
        resources.append({'dataset_id': 'B01', 'resource': row['file'],
            'official_link': CSIRO_API + '/files/list',
            'status': 'publisher_verified' if cached_member else 'verified_publisher_document', 'local_path': row['local_path'],
            'expected_bytes': row['bytes'], 'local_bytes': row['bytes'], 'sha256': row['sha256'],
            'publisher_checksum': f"sha256:{row['sha256']}" if cached_member else '',
            'expected_files': 1, 'actual_files': 1, 'verification': row['validation'],
            'extraction_state': 'archive_in_place' if cached_member else 'standalone', 'attempt_evidence': rel(receipt_path)})


def reconcile_nitrilase_resources(resources):
    receipt_path = OUTPUT / 'a04_ordinal_reconciliation_receipt.json'
    receipt = load(receipt_path, {})
    for item in receipt.get('original_asset_records', []):
        resources.append({'dataset_id': 'A04', 'resource': Path(item['member']).name, 'official_link': item['official_link'],
            'status': 'publisher_verified', 'local_path': rel(ASSAYS) + '#' + item['member'], 'local_bytes': item['bytes'],
            'sha256': item['sha256'], 'publisher_checksum': 'git:' + item['git_blob'], 'expected_files': 1, 'actual_files': 1,
            'verification': 'full ZIP member matched author Git object', 'extraction_state': 'archive_in_place',
            'attempt_evidence': rel(receipt_path)})
    for item in receipt.get('verified_independent_resources', []):
        path = ROOT / item['local_path']
        if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
            raise ValueError(f'A04 source artifact differs from the verified file: {path.name}')
        resources.append({'dataset_id': 'A04', 'resource': path.name, 'official_link': item['official_link'],
            'status': 'verified_source_metadata', 'local_path': item['local_path'], 'local_bytes': item['bytes'],
            'sha256': item['sha256'], 'expected_files': 1, 'actual_files': 1, 'extraction_state': 'standalone',
            'verification': 'pinned code object or accession and exact sequence verified', 'attempt_evidence': rel(receipt_path)})
    failed_path = SOURCE_CHECKS / 'A04_black_publisher_attempts.json'
    failed = load(failed_path, {})
    if article := failed.get('article_document'):
        path = ROOT / article['local_path']
        if path.stat().st_size != article['bytes'] or digest(path) != article['sha256']:
            raise ValueError('A04 downloaded article differs from its verified institutional copy')
        resources.append({'dataset_id': 'A04', 'resource': article['resource'], 'official_link': article['official_link'],
            'local_path': article['local_path'], 'status': 'verified_publisher_document', 'local_bytes': article['bytes'],
            'sha256': article['sha256'], 'expected_files': 1, 'actual_files': 1, 'extraction_state': 'standalone PDF',
            'verification': f"{article['pdf_pages']} pages; two independent institutional routes returned identical article bytes",
            'attempt_evidence': rel(failed_path)})
    if failed and not failed['supplement_bytes_verified']:
        resources.append({'dataset_id': 'A04', 'resource': 'Black et al. RSC supplementary PDF',
            'official_link': failed['paper'], 'status': 'source_transfer_failed', 'expected_files': 1, 'actual_files': 0,
            'extraction_state': 'not_extracted', 'attempt_evidence': rel(failed_path),
            'reason': 'Publisher lists the supplement; official and alternative file requests returned HTTP 403 or 404. '
                      'The frozen observations were reconciled using the verified workbook and curator code.'})


def reconcile_enzengdb_sources(resources):
    article_path = SOURCE_CHECKS / 'B04_article_archive_receipt.json'
    article = load(article_path, {})
    if article and (not article['jats_supplement_refs_match'] or
                    digest(ROOT / article['repository_index']) != article['index_sha256']):
        raise ValueError('EnzEngDB article archive and source XML attachments differ from the verified record')
    study_path = SOURCE_CHECKS / 'B04_TrpB_source_receipt.json'
    for receipt_path, source_rows in ((article_path, article.get('files', [])),
                                      (study_path, load(study_path, {}).get('files', []))):
        for item in source_rows:
            path = ROOT / item['local_path']
            expected_bytes = item.get('bytes', item.get('expected_bytes'))
            if path.stat().st_size != expected_bytes or digest(path) != item['sha256']:
                raise ValueError(f'EnzEngDB source file differs from its verified copy: {path.name}')
            validation = item.get('verification', 'institutional size, publisher MD5 and local SHA-256')
            if count := item.get('member_crcs_verified'):
                validation += f'; {count} supplemental ZIP members CRC-verified'
            resources.append({'dataset_id': 'B04', 'resource': item['resource'], 'official_link': item['official_link'],
                'expected_bytes': expected_bytes, 'local_bytes': expected_bytes, 'sha256': item['sha256'],
                'publisher_checksum': item.get('publisher_checksum') or 'etag:' + item['s3_etag'],
                'local_path': item['local_path'], 'status': 'publisher_verified', 'expected_files': 1, 'actual_files': 1,
                'extraction_state': 'verified nested ZIP' if item.get('member_crcs_verified') else 'standalone',
                'verification': validation, 'attempt_evidence': rel(receipt_path)})


def corroborate_failed_asset_sources(resources):
    corning_receipt = SOURCE_CHECKS / 'A15_corning_official_read_audit.json'
    corning = load(corning_receipt, {})
    archive_receipt = SOURCE_CHECKS / 'archive_directory_alternate_attempts.json'
    archive = {row['resource']: row for row in load(archive_receipt, [])}
    archive_names = {'2023_brenda.tar.gz author structure archive': 'D04_structure',
                     'Complete original split model feature stores': 'D04_original_folder',
                     'A15_gentest_catalog.pdf': 'A15_Corning_PDF'}
    followups = {(r['dataset_id'], r['resource']): r for r in load(ORIGINAL_DOWNLOAD_FOLLOWUP, [])}
    flashbind = load(FLASHBIND_INDEX_RECEIPT, {})
    additional = defaultdict(list)
    for check in load(MODEL_DIRECTORY_FOLLOWUP, []):
        if digest(ROOT / check['local_path']) != check['sha256']:
            raise ValueError('Model directory response differs from its follow-up receipt')
        additional[check['dataset_id']].append(check['result'])
    alternatives = defaultdict(list)
    for attempt in load(SUPPLEMENT_ALTERNATE_ROUTES, []):
        alternatives[attempt['dataset_id'], attempt['resource']].append(attempt['http_status'])
    original_rechecks = {(item['dataset_id'], item['resource']): item for item in load(ORIGINAL_ACCESS_RECHECK, [])}
    archive_retry = load(OFFICIAL_ALTERNATE_ACCESS, {}).get('D04_structure_archive', {})
    for row in resources:
        if (row['dataset_id'], row['resource']) == (archive_retry.get('dataset_id'), archive_retry.get('resource')):
            row['attempt_evidence'] += ' | ' + rel(OFFICIAL_ALTERNATE_ACCESS)
            row['reason'] += '; ' + archive_retry['outcome']
        if followup := followups.get((row['dataset_id'], row['resource'])):
            row['attempt_evidence'] += ' | ' + rel(ORIGINAL_DOWNLOAD_FOLLOWUP)
            row['reason'] += '; ' + followup['outcome']
        if statuses := alternatives.get((row['dataset_id'], row['resource'])):
            row['attempt_evidence'] += ' | ' + rel(SUPPLEMENT_ALTERNATE_ROUTES)
            row['reason'] += '; alternate publisher/catalogue routes returned HTTP ' + ', '.join(map(str, statuses))
        if check := original_rechecks.get((row['dataset_id'], row['resource'])):
            row['attempt_evidence'] += ' | ' + rel(ORIGINAL_ACCESS_RECHECK)
            reason = 'HTTP 403 HTML' if check['http_status'] == 403 else 'connection timeout before headers'
            row['reason'] += f'; original access retry returned {reason}'
        if row['dataset_id'] == 'D04' and row['resource'] == 'Complete original split model feature stores' and D04_PROVIDER_RECHECK.is_file():
            row['attempt_evidence'] += ' | ' + rel(D04_PROVIDER_RECHECK)
            row['reason'] += '; the official full directory timed out before HTTP on the latest recheck'
        if (row['dataset_id'], row['resource']) in {('D01', 'MAT original pretrained_weights.pt'),
                                                   ('D04', 'Complete original split model feature stores')}:
            if checks := additional.get(row['dataset_id']):
                row['attempt_evidence'] += ' | ' + rel(MODEL_DIRECTORY_FOLLOWUP)
                row['reason'] += '; ' + ' '.join(dict.fromkeys(checks))
        if flashbind and row['dataset_id'] == 'D04' and row['resource'] in {
            'Complete original split model feature stores', '2023_brenda.tar.gz author structure archive',
            'enzyme_features.lmdb', 'reaction_features.lmdb', 'grover_fingerprint.lmdb'
        }:
            row['attempt_evidence'] += ' | ' + rel(FLASHBIND_INDEX_RECEIPT)
            row['reason'] += '; FlashBind public archive provides matching label indexes and documents different feature formats'
        if row['dataset_id'] == 'A15' and row['resource'] == 'A15_gentest_catalog.pdf' and corning:
            row['attempt_evidence'] += ' | ' + rel(corning_receipt)
            row['reason'] += '; four-page official Corning notice inspected online, file transfer at the current path also returned HTTP 403'
            if SUPPLIER_DOCUMENT_RECHECK.is_file():
                row['attempt_evidence'] += ' | ' + rel(SUPPLIER_DOCUMENT_RECHECK)
        mirror = archive.get(archive_names.get(row['resource']))
        if mirror and mirror['curl_exit'] != 0:
            row['attempt_evidence'] += ' | ' + rel(archive_receipt)
            row['reason'] += f"; alternate archival lookup curl={mirror['curl_exit']}"
    coauthor_path = SOURCE_CHECKS / 'D04_coauthor_public_scope_receipt.json'
    coauthor = load(coauthor_path, {})
    if coauthor:
        for item in coauthor['verified_downloads']:
            path = ROOT / item['local_path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'D04 coauthor evidence differs from its pinned source: {path.name}')
            resources.append({**item, 'dataset_id': 'D04', 'status': 'verified_source_metadata', 'local_bytes': item['bytes'],
                'expected_files': 1, 'actual_files': 1, 'extraction_state': 'standalone', 'verification': 'author source directory and README',
                'attempt_evidence': rel(coauthor_path), 'reason': coauthor['coverage']})
        for row in resources:
            if row['dataset_id'] == 'D04' and row['status'] == 'blocked_network':
                row['attempt_evidence'] += ' | ' + rel(coauthor_path)
                row['reason'] += '; the coauthor repository explicitly excludes the original full stores and structure files'


def all_inventory(resources):
    path_receipt = AUDIT / 'archive_receipt.json'
    if digest(ASSAYS) not in load(path_receipt).values():
        raise ValueError('Assay archive no longer matches the prior verified source inventory')
    for row in read_csv(AUDIT / 'archive_inventory.csv'):
        yield {'dataset_ids': associate(row['path']), 'archive': rel(ASSAYS), 'member': row['path'],
               'bytes': row['bytes'], 'digest': row['sha256'], 'digest_type': 'SHA-256',
               'check_state': row['inspection'], 'availability': 'verified_local_archive_member', 'extracted': False}
    seen = set()
    random_folds = load(ESIBANK_RANDOM_FOLD_WEIGHTS, {})
    extracted_folds = {item['member'] for fold in random_folds.get('folds', [])
                       for item in (fold['config'], *fold['checkpoints'])}
    shared = {'D02-D03_EnzymeCAGE_dataset.zip': 'D02|D03', 'A14_cyp_reference_current.tsv': 'A14|A15',
              OXFORD_GT_ARCHIVE: 'A09|A10', 'yang2018_author_manuscript.pdf': 'A09|A10',
              '41589_2018_154_MOESM1_ESM.pdf': 'A09|A10',
              'D04_springer_MOESM1.pdf': 'A11|D04', 'D04_springer_MOESM2.pdf': 'A11|D04',
              **{name: 'D02|D03' for name in ('cage_ckpts_drive.zip', 'cage_repo.zip', 'esmc_600m_2024_12_v0.pth',
                                             *(f'cage_seed{seed}.pth' for seed in range(40, 45)))}}
    for item in resources:
        if not item.get('local_path') or '#' in item['local_path']:
            continue
        file = ROOT / item['local_path']
        if file == ASSAYS or not file.is_file() or not item['status'].startswith(('verified', 'publisher')):
            continue
        dataset = shared.get(file.name, item['dataset_id'])
        if file in seen:
            continue
        seen.add(file)
        location = rel(file) if file.is_relative_to(ROOT) else file.as_posix()
        yield {'dataset_ids': dataset, 'archive': location, 'member': '', 'bytes': file.stat().st_size,
               'digest': item.get('sha256') or digest(file), 'digest_type': 'SHA-256',
               'check_state': item.get('verification') or 'verified source release SHA-256',
               'availability': 'verified_resource', 'extracted': item.get('extraction_state') == 'extracted and verified'}
        if file.suffix.casefold() == '.zip':
            with ZipFile(file) as source:
                for member in source.infolist():
                    if member.is_dir():
                        continue
                    extracted = dataset == 'D04' and file.name.startswith('D04_ESIBank') and member.filename.endswith('.csv')
                    if file.parent.name == 'esibank_zenodo_17129896':
                        relative = PurePosixPath(member.filename)
                        if '..' not in relative.parts:
                            staged = (OUTPUT / 'model_inputs/A11/halos_original_fold0').joinpath(*relative.parts[1:])
                            extracted = (member.filename in extracted_folds or
                                         staged.is_file() and staged.stat().st_size == member.file_size)
                    yield {'dataset_ids': dataset, 'archive': rel(file), 'member': member.filename, 'bytes': member.file_size,
                        'digest': f'{member.CRC:08x}', 'digest_type': 'CRC32', 'check_state': 'ZIP member of verified release',
                        'availability': 'verified_local_archive_member', 'extracted': extracted}
        elif file.name.endswith('.tar.gz') and file.parent.name == 'esibank_zenodo_17459741':
            for member in load(file.parent / 'verified_members.json', []):
                yield {'dataset_ids': dataset, 'archive': rel(file), 'member': member['member'], 'bytes': member['bytes'],
                       'digest': member.get('sha256', ''), 'digest_type': 'SHA-256' if member.get('sha256') else '',
                       'check_state': 'TAR header and GZIP stream verified', 'availability': 'verified_local_archive_member',
                       'extracted': False}
        elif file.suffix == '.7z' and file.parent.name == 'esibank_zenodo_17451062':
            for member in load(file.parent / 'verified_members.json', []):
                yield {'dataset_ids': dataset, 'archive': rel(file), 'member': member['member'], 'bytes': member['bytes'],
                       'check_state': 'Decoded without 7-Zip archive verification errors',
                       'availability': 'verified_local_archive_member', 'extracted': False}


def write_inventory(resources):
    fields = ('dataset_ids', 'archive', 'member', 'bytes', 'digest', 'digest_type', 'check_state', 'availability', 'extracted')
    counts = Counter()
    with (OUTPUT / 'file_level_inventory.csv').open('w', encoding='utf-8', newline='') as result:
        writer = csv.DictWriter(result, fields, lineterminator='\n')
        writer.writeheader()
        for row in all_inventory(resources):
            for dataset in row['dataset_ids'].split('|'):
                counts[dataset] += 1
            writer.writerow(row)
    return counts


DEPENDENCIES = {
    'R0-Fixed': 'exact reaction ID or EC, archived UniProt/NCBI annotation, independently selected frozen scope',
    'R1': 'fully specified directed Reaction SMILES, RDKit/DRFP, approved reference reaction index',
    'R2/R3': 'independent reference proteins or supported families, frozen sequences, MMseqs2/Pfam-A',
    'R4': 'exact query reaction, fixed protein database and five checkpoint outputs validated per query',
    'R5': 'author EnzymeCAGE weights and sequence/structure feature layout',
    'R6': 'matching official RIVER run environment and input release',
    'R7': 'matching candidate scope for all applicable component outputs',
    'EZSpecificity': 'publisher pair/structure IDs, matching LMDB data, compatibility runtime and native checkpoint',
}


def readiness():
    previous = {(r['dataset_id'], r['method']): r for r in read_csv(PREVIOUS / 'benchmark_readiness_matrix.csv')}
    inputs = Counter(r['dataset_id'] for r in read_csv(OUTPUT / 'model_input_validation.csv'))
    p0_inputs = load(OUTPUT / 'public_benchmark_query_preparation.json', {}).get('datasets', {})
    native_model = load(OUTPUT / 'esibank_native_model_receipt.json', {})
    random_folds = load(ESIBANK_RANDOM_FOLD_WEIGHTS, {})
    author_demo = load(ESIBANK_DEMO, {})
    author_demo_context = load(ESIBANK_DEMO_CONTEXT, {})
    esibank_substrate = load(ESIBANK_SUBSTRATE_INPUTS, {})
    esibank_grover = load(ESIBANK_GROVER_CONTEXT, {})
    if esibank_grover:
        for key in ('halo_controls', 'rekeyed_store', 'rekeyed_crosswalk', 'official_test_grover_coverage'):
            item = esibank_grover[key]
            path = ROOT / item['path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'ESIBank context-verified GROVER data changed: {key}')
    if esibank_substrate:
        assets = [*esibank_substrate['substrate_feature_files'], esibank_substrate['sibling_release_crosswalk'],
                  *(row['output'] for row in esibank_substrate['sibling_release_reference_reuse'].values())]
        for item in assets:
            path = ROOT / item['path']
            if path.stat().st_size != item['bytes'] or digest(path) != item['sha256']:
                raise ValueError(f'ESIBank substrate-input checksum mismatch: {path.name}')
    strict_loaded = sum(checkpoint['strict_loaded'] for checkpoint in native_model.get('checkpoints', []))
    cage = load(cage_audit_receipt(), {})
    cage_loads = sum(row.get('strict_native_load', False) for row in cage.get('checkpoints', []))
    orphan = load(OUTPUT / 'orphan_335_candidate_run.json', {})
    pocket_order = load(OUTPUT / 'enzymecage_pocket_order_audit.json', {})
    esmc_pocket = load(ESMC_POCKET_AUDIT, {})
    classifier = load(KOJIBIOSE_CLASSIFIER, {})
    if classifier and (digest(ESMC_POCKET_AUDIT) != classifier['protein_feature_audit_sha256']
                       or digest(OUTPUT / 'enzymecage_d03_kojibiose_scores.csv') != classifier['scores_sha256']):
        raise ValueError('D03 classifier receipt does not match its feature audit and output scores')
    if orphan and digest(ROOT / orphan['output']) != orphan['output_sha256']:
        raise ValueError('Generated Orphan-335 candidate table differs from the completed run receipt')
    result = []
    for dataset in DATASETS:
        for method, dependency in DEPENDENCIES.items():
            names = ('R2', 'R3') if method == 'R2/R3' else (method,)
            old = [previous[dataset, name] for name in names]
            past = sum(int(r['assays_with_recorded_results']) for r in old)
            state, why = 'incomplete_for_full_dataset', old[0]['reason']
            if dataset == 'D04' and method == 'EZSpecificity' and strict_loaded:
                state = 'blocked_full_feature_stores'
                why = f'57 source tables checked and {strict_loaded} strict CPU model loads verified; full ESIBank features missing.'
                if random_folds:
                    why += (f" Recovered {random_folds['source_checkpoint_count']} checkpoints across four official random folds,"
                            ' including the five verified demo checkpoints for fold 0.')
                if esibank_substrate:
                    why += (f" Author-compatible substrate graphs and Morgan inputs prepared for "
                            f"{esibank_substrate['prepared_graph_and_morgan_indices']:,}/{esibank_substrate['author_reaction_indices']:,} indices.")
                if esibank_grover:
                    why += f" {esibank_grover['esibank_feature_rows_recovered']:,} GROVER inputs recovered with verified batch context."
            elif dataset == 'D04' and method == 'EZSpecificity':
                state, why = ('blocked_features_and_runtime',
                              '57 source tables extracted and checked; full feature stores and author runtime needed')
            elif dataset in {'D02', 'D03'} and method == 'R5' and cage.get('author_drive_archive'):
                coverage = cage['dataset_inputs']['splits'][dataset]['coverage']
                state = 'blocked_author_protein_features'
                why = (f"{cage_loads} original checkpoints strictly loaded. "
                       f"Archive pocket PDB available for {coverage['pocket_pdb_present']}/{coverage['official_rows']} test rows. "
                       "The configured protein GVP and ESM-C caches are absent from the official dataset ZIP.")
                if dataset == 'D02' and orphan:
                    why += f" The author candidate generator produced {orphan['candidate_rows']:,} rows for all 335 queries."
                if pocket_order:
                    status = pocket_order['benchmarks'][dataset]
                    why += (f" Rebuilt GVP and exact pocket positions are available for "
                            f"{status['pair_rows_with_exact_pocket_mapping']:,}/{status['pair_rows_in_scope']:,} input rows. "
                            "Full-scope ESM-C protein and pocket embeddings remain incomplete.")
                if dataset == 'D03' and esmc_pocket.get('complete_for_query'):
                    why += (f" ESM-C CPU features validated for {esmc_pocket['source_pair_rows']} kojibiose pairs."
                            " See the single-query record for its separate runtime status.")
            elif dataset == 'B02' or all(r['status'] == 'not_applicable' for r in old):
                state, why = 'not_applicable_to_original_evaluation', old[0]['reason']
            elif method == 'R1' and dataset in p0_inputs:
                splits = p0_inputs[dataset]['splits']
                for split in splits:
                    if digest(ROOT / split['query_path']) != split['query_sha256']:
                        raise ValueError(f"Prepared official reaction query file changed: {split['query_path']}")
                quantities = ', '.join(f"{r['split']} {r['strict_native_input_queries']}/{r['official_query_groups']}" for r in splits)
                state = 'input_validated_for_frozen_benchmark_subset'
                why = f'Native DRFP query inputs verified: {quantities}. Benchmark ranking or new inference not executed.'
            elif method in {'R0-Fixed', 'R1', 'R4'} and inputs[dataset]:
                state, why = 'input_validated_for_documented_subset', 'model_inputs target files and feature parser receipt; entire dataset still has unmet inputs'
                if method == 'R0-Fixed':
                    n = len(read_csv(OUTPUT / 'model_inputs' / dataset / 'annotation_queries.csv'))
                    if not n:
                        state, why = 'blocked_exact_annotation_ids', 'No validated exact Rhea or EC input entry in this subset'
            elif past:
                state, why = 'historical_subset_only', 'verified earlier runs in original fixed scope'
            result.append({'dataset_id': dataset, 'method': method, 'required_inputs': dependency, 'input_status': state,
                'earlier_assays_with_recorded_results': past, 'new_model_inference_executed': False, 'reason': why})
    if author_demo.get('native_inference_executed'):
        results = author_demo['results']
        if digest(ROOT / results['path']) != results['sha256']:
            raise ValueError('EZSpecificity author-demo inference output differs from its receipt')
        context_note = ''
        if author_demo_context:
            comparison = author_demo_context['output']
            if (digest(ROOT / comparison['path']) != comparison['sha256']
                    or author_demo_context['previous_singleton_scores']['sha256'] != results['sha256']):
                raise ValueError('EZSpecificity context comparison differs from its validated scores')
            context_note = (f" With the author's GROVER batch context, "
                            f"{author_demo_context['author_context_rows_within_tolerance']}/{author_demo_context['rows_compared']} "
                            f"raw logits match the demo within {author_demo_context['absolute_tolerance']:.0e}.")
        result.append({'dataset_id': 'D04', 'method': 'EZSpecificity (author demo)',
            'required_inputs': 'published toy data, real author complexes, ESM2/GROVER and the released original checkpoint',
            'input_status': 'input_validated_and_native_inference_executed_for_demo',
            'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': True,
            'reason': f"Original CPU model scored {author_demo['selected_and_scored_rows']} published demo pairs. "
                      "The author's toy test overlaps A04 and the complete ESIBank test still lacks full feature stores."
                      + context_note})
    if esmc_pocket.get('complete_for_query'):
        scored = classifier.get('author_checkpoint_forward_executed', False)
        result.append({'dataset_id': 'D03', 'method': 'EnzymeCAGE (kojibiose single-query audit)',
                       'required_inputs': 'Enzyme-405 official rows, original checkpoints, published reaction features and reconstructed protein features',
                       'input_status': 'input_validated_and_native_inference_executed_for_subset' if scored else 'input_validated_for_frozen_benchmark_subset',
                       'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': scored,
                       'reason': (f"{esmc_pocket['source_pair_rows']} original kojibiose rows have checked ESM-C features in both pocket layouts. "
                                  + ('Author checkpoints scored both layouts. ' if scored else 'Classifier inference remains unrun for this scope. ')
                                  + 'Full Enzyme-405 evaluation remains unrun.')})
    reactzyme_assets = load(REACTZYME_ASSETS, {})
    for identifier, label, group in (
            ('esm2_150m', 'ReactZyme ESM2 150M encoder', 'esm2'),
            ('esm2_650m', 'ReactZyme ESM2 650M encoder', 'esm2'),
            ('saprot', 'ReactZyme SaProt 650M encoder', 'saprot'),
            ('unimol_weights', 'ReactZyme Uni-Mol molecule encoder', 'unimol')):
        if not reactzyme_assets.get(group):
            continue
        runtime = load(SOURCE_CHECKS / f'D01_{identifier}_runtime.json', {})
        if runtime and runtime['weight_sha256'] not in {r.get('sha256') for r in reactzyme_assets[group]}:
            raise ValueError(f'D01 encoder runtime receipt differs from its verified checkpoint: {identifier}')
        forward = runtime.get('actual_forward_executed', False)
        state = 'native_encoder_synthetic_forward_passed' if forward else 'checkpoint_verified_runtime_incomplete'
        result.append({'dataset_id': 'D01', 'method': label,
            'required_inputs': 'Exact upstream pretrained checkpoint and original encoder configuration',
            'input_status': state, 'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': False,
            'reason': ('CPU synthetic forward verified; full benchmark embeddings and retrieval evaluation remain incomplete.'
                       if forward else 'Asset transfer or runtime probe is recorded separately; no forward result recorded.')})
    if load(REACTZYME_MAT, {}):
        mat_graphs = load(REACTZYME_MAT_GRAPHS, {})
        graph_reason = 'The publisher Drive transfer returned no weights.'
        if mat_graphs:
            for name in ('graph_store', 'failed_component_records', 'molecular_bag_readiness'):
                asset = mat_graphs[name]
                if digest(ROOT / asset['path']) != asset['sha256']:
                    raise ValueError(f'ReactZyme MAT graph preparation file checksum differs: {name}')
            graph_reason += (f" {mat_graphs['component_graphs_verified']:,}/{mat_graphs['components_requested']:,}"
                             ' molecular graph tensors generated for the published positive splits.')
        result.append({'dataset_id': 'D01', 'method': 'ReactZyme MAT encoder',
            'required_inputs': 'Original MAT upstream pretrained_weights.pt and the released ReactZyme featurizer',
            'input_status': 'blocked_original_weight_transfer', 'earlier_assays_with_recorded_results': 0,
            'new_model_inference_executed': False, 'reason': graph_reason})
    reactzyme_splits = load(REACTZYME_SPLITS_RECEIPT, {})
    if reactzyme_splits:
        total = 0
        for split in reactzyme_splits['splits'].values():
            matrix = split['positive_matrix']
            if digest(ROOT / matrix['local_path']) != matrix['sha256']:
                raise ValueError('ReactZyme positive label matrix differs from the verified author split')
            total += split['published_test_rows']
        result.append({'dataset_id': 'D01', 'method': 'ReactZyme author retrieval evaluation',
            'required_inputs': 'author split, trained retrieval checkpoint, benchmark protein and molecule embeddings',
            'input_status': 'official_test_labels_prepared_model_inputs_incomplete',
            'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': False,
            'reason': f'All three splits verified with {total:,} published test rows. Benchmark embeddings and '
                      'the trained retrieval checkpoints remain missing.'})
    native = load(OUTPUT / 'cypstrate_native_receipt.json', {})
    cypstrate_full = load(CYPSTRATE_FULL_HOLDOUT, {})
    if cypstrate_full.get('full_author_holdout_evaluation_executed'):
        for output_name in ('predictions', 'metrics'):
            path = OUTPUT / cypstrate_full[f'{output_name}_path']
            if digest(path) != cypstrate_full[f'{output_name}_sha256']:
                raise ValueError(f'CYPstrate full holdout artifact differs from its verified receipt: {path.name}')
        result.append({'dataset_id': 'A14', 'method': 'CYPstrate 0.1.6 (author release)',
            'required_inputs': 'author wheel and weights, CPython 3.8 with pinned dependencies, official holdout XLS',
            'input_status': 'input_validated_and_full_author_holdout_evaluated',
            'earlier_assays_with_recorded_results': native.get('selected_test_rows', 0), 'new_model_inference_executed': True,
            'reason': f"Both original modes evaluated {cypstrate_full['author_holdout_rows']:,} published pairs. "
                      'Coverage and metrics report abstentions and preprocessing results by isozyme.'})
    elif native.get('native_inference_executed'):
        predictions = OUTPUT / 'cypstrate_native_holdout_subset.csv'
        if not predictions.is_file() or digest(predictions) != native['results_sha256']:
            raise ValueError('CYPstrate native output no longer matches the successful run receipt')
        result.append({'dataset_id': 'A14', 'method': 'CYPstrate 0.1.6 (author release)',
            'required_inputs': 'author wheel and weights; CPython 3.8 with pinned dependencies; test SMILES and isozyme labels',
            'input_status': 'input_validated_and_native_inference_executed_for_subset',
            'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': True,
            'reason': f"Both original prediction modes executed on {native['selected_test_rows']} author holdout rows; full evaluation remains unrun"})
    halos_native = load(OUTPUT / 'halos_native_run_receipt.json', {})
    halos_keys = verified_halos_keys()
    if halos_native.get('native_model_inference_executed'):
        predictions = OUTPUT / 'halos_native_l_tryptophan_scores.csv'
        if not predictions.is_file() or digest(predictions) != halos_native['result_sha256']:
            raise ValueError('HaloS native predictions differ from the original run receipt')
        result.append({'dataset_id': 'A11', 'method': 'EZSpecificity HaloS (author fold 0)',
            'required_inputs': 'verified author Zenodo ZIP, original HaloS checkpoint, source split and precomputed LMDB/NPY features',
            'input_status': 'archived_split_feature_keys_verified_and_native_subset_scored' if halos_keys else
                            'input_validated_and_native_inference_executed_for_subset',
            'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': True,
            'reason': (f"Archived feature keys verified in {halos_keys['partitions_verified']} partitions. "
                       f"Archived checkpoint configurations target fold 0. Native scores exist for {halos_native['scored_rows']} holdout pairs."
                       if halos_keys else f"Native CPU results for {halos_native['scored_rows']} L-tryptophan holdout pairs; "
                                          'both full benchmark evaluations remain unrun')})
    catnip = load(SOURCE_CHECKS / 'A12_catnip_hub_receipt.json', {})
    if catnip:
        catnip_runtime = load(OUTPUT / 'catnip_author_runtime_audit.json', {})
        result.append({'dataset_id': 'A12', 'method': 'CATNIP (author release)',
            'required_inputs': 'pinned author model assets and code, compatible runtime and author evaluation inputs',
            'input_status': 'native_ranker_cpu_smoke_passed' if catnip_runtime else 'verified_author_assets_only',
            'earlier_assays_with_recorded_results': 0, 'new_model_inference_executed': False,
            'reason': ('The original ranker passed a CPU numerical smoke test. The released research script uses labeled '
                       'test-fold neighbors for candidate construction; independent assay inference remains unrun.'
                       if catnip_runtime else
                       'Current distribution verified by file checksums; runtime and official split inference remain unverified')})
    write_csv(OUTPUT / 'dataset_method_readiness.csv', result)
    write_csv(OUTPUT / 'model_dependency_manifest.csv', result)
    return result


def excel_json(summary, method_table, missing, compact_resources):
    def sheet(name, data):
        headings = list(dict.fromkeys(key for row in data for key in row))
        return {'name': name, 'headers': headings, 'rows': [[row.get(k, '') for k in headings] for row in data]}

    write_json(OUTPUT / 'workbook_input.json', [sheet('24组验收', summary), sheet('模型可运行性', method_table),
                                                sheet('下载和校验', compact_resources), sheet('缺项与处理', missing)])


def main():
    sources, resources = current_resources()
    recovered_downloads = {(item['dataset_id'], item['resource']): item for item in load(VERIFIED_ORIGINAL_DOWNLOADS, [])}
    recovered_mat = recovered_downloads.get(('D01', 'MAT original pretrained_weights.pt'))
    recovered_halos_listing = recovered_downloads.get(('A11', 'A11_HaloS_source_listing.html'))
    recovered_d04_directory = recovered_downloads.get(('D04', 'Official ESIBank BRENDA source directory'))
    public_rechecks = load(PUBLIC_ASSET_RECHECK, [])
    for resource in resources:
        if resource['status'] in {'blocked_network', 'source_transfer_failed'}:
            attach_public_endpoint_recheck(resource, public_rechecks)
    counts = write_inventory(resources)
    overviews = {r['dataset_id']: r for r in read_csv(OUTPUT / 'data_completion_coverage.csv')}
    organi = load(ORGANIZYME_RELEASE, {})
    if organi and (digest(OUTPUT / 'assay_label_audit.csv') != organi['frozen_assay_audit_sha256']
                   or digest(ROOT / organi['sequence_evidence_path']) != organi['sequence_evidence_sha256']):
        raise ValueError('B03 sequence evidence was generated from a different frozen assay table')
    method_table = readiness()
    records = []
    catnip_reference_audit = load(CATNIP_REFERENCE_RECEIPT, {})
    ired_reference_audit = load(IRED_REFERENCE_RECEIPT, {})
    cypstrate_upstream_audit = load(CYPSTRATE_UPSTREAM, {})
    a03_patent = load(A03_PATENT_RECEIPT, {})
    mat_graphs = load(REACTZYME_MAT_GRAPHS, {})
    esibank_substrate = load(ESIBANK_SUBSTRATE_INPUTS, {})
    esibank_grover = load(ESIBANK_GROVER_CONTEXT, {})
    esibank_demo_context = load(ESIBANK_DEMO_CONTEXT, {})
    random_folds = load(ESIBANK_RANDOM_FOLD_WEIGHTS, {})
    by_dataset = defaultdict(list)
    for row in resources:
        by_dataset[row['dataset_id']].append(row)
    misses = [r for r in resources if r['status'] in RESOURCE_REVIEW_STATES]
    reactzyme = load(ROOT / 'results/p0_public_benchmarks/reactzyme_baseline.json', {})
    native_meta = {
        'D01': ' / '.join(f"{key.removesuffix('.zip')}={value['positive_test_rows']:,}" for key, value in reactzyme.get('splits', {}).items()),
        'D02': '335 条作者孤儿反应测试配对', 'D03': '15,921 条作者固定测试配对',
        'D04': '48 张原始划分表，计入跨折重复后 8,442,580 行', 'B02': '与 A05/A06 共享来源',
    }
    rechecks = {(row['dataset_id'], row['resource']): row for row in load(ENDPOINT_RECHECK, [])}
    halos_directory_retry = load(OFFICIAL_ALTERNATE_ACCESS, {}).get('A11_official_directory', {})
    bkace = load(BKACE_RECEIPT, {})
    aminotransferase = load(A03_CURATOR_RECEIPT, {})
    gao_source = load(GAO_RECEIPT, {})
    huang_source = load(HUANG_PRIMARY_RECEIPT, {})
    black_index = load(BLACK_INDEX_RECEIPT, {})
    lewis_source = load(LEWIS_PRIMARY_RECEIPT, {})
    lewis_channels = {r['dataset_id']: r for r in lewis_source.get('channel_counts', [])}
    for d in DATASETS:
        state_counts = Counter(r['status'] for r in by_dataset[d])
        coverage = overviews[d]
        document = SOURCE_CHECKS / TABLE_DOCUMENTS[d]
        if d == 'A11' and recovered_halos_listing:
            document = ROOT / recovered_halos_listing['path']
        validated = [r['method'] for r in method_table if r['dataset_id'] == d and r['input_status'].startswith('input_validated')]
        old = [r['method'] for r in method_table if r['dataset_id'] == d and r['earlier_assays_with_recorded_results']]
        dataset_record = {'数据集': d, '原始数据及档案内文件': counts[d], '配套下载和证据项': len(by_dataset[d]),
            '实验记录': int(coverage.get('observations') or 0), '作者评估范围': native_meta.get(d, ''),
            '确证实验序列': int(coverage.get('exact_assay_sequences') or 0),
            '可解析底物': int(coverage.get('substrate_structures') or 0), '可解析产物': int(coverage.get('product_structures') or 0),
            '完整反应': int(coverage.get('complete_reactions') or 0),
            '其中规则推断反应': int(coverage.get('rule_derived_reactions') or 0),
            '实验标签范围': '作者 Benchmark 标签' if d.startswith('D') else '共享 A05/A06 来源，不重复计数' if d == 'B02' else '原始端点及六类状态',
            '已验证输入的检索子集': '、'.join(validated) or '见方法表', '已有历史运行': '、'.join(old) or '见方法表',
            '源文件核查': rel(document) if document.exists() else '已查目录或官链，见下载重试记录',
            '下载受阻资源数': sum(state_counts[s] for s in ('blocked_network', 'range_verified_incomplete',
                                                          'provider_download_quota', 'source_transfer_failed'))}
        if d == 'B03' and organi:
            if dataset_record['实验记录'] != organi['frozen_assay_rows_matched']:
                raise ValueError('B03 frozen assay coverage differs from the official source audit')
            dataset_record['确证实验序列'] = ''
            counts_by_evidence = organi['frozen_sequence_evidence']
            dataset_record['B03 序列证据'] = (
                f"数据库标记明确提供 {counts_by_evidence.get('database_marks_sequence_explicitly_provided', 0):,}，"
                f"文献提供编号 {counts_by_evidence.get('publication_provided_accession', 0):,}，"
                f"明确来源并有附注 {counts_by_evidence.get('database_marks_explicit_with_additional_notes', 0):,}，"
                f"数据库推断 {counts_by_evidence.get('inferred_by_database', 0):,}。见逐条证据审计。")
        if d == 'A08' and bkace:
            if dataset_record['实验记录'] != bkace['legacy_labels_reproduced']:
                raise ValueError('A08 frozen assay count differs from the publisher reconciliation')
            dataset_record.update({'确证实验序列': '', '实验标签范围': '整理者二元标签，已按原规则复现',
                                   '源文件核查': rel(BKACE_RECEIPT)})
        if d == 'A03' and aminotransferase:
            if dataset_record['实验记录'] != aminotransferase['workbook_observations_reconciled']:
                raise ValueError('A03 frozen assay count differs from the curator reconciliation')
            dataset_record.update({'确证实验序列': '', '实验标签范围': '整理者活性值及阈值标签均已逐格复现',
                                   '源文件核查': rel(A03_CURATOR_RECEIPT)})
            if a03_patent:
                dataset_record['作者评估范围'] = f"专利原表核对 {a03_patent['activity_rows_matched_by_accession_and_substrate']} 条"
        if d == 'A00' and gao_source:
            if dataset_record['实验记录'] != gao_source['frozen_observations_labels_checked']:
                raise ValueError('Gao frozen assay count differs from the primary source verification')
            dataset_record.update({'确证实验序列': '', '实验标签范围': '25 条冻结标签已按论文原表复核',
                '作者评估范围': f"原表共 {sum(gao_source['article_screening_observations_by_table'].values())} 条筛选观察",
                '源文件核查': rel(GAO_RECEIPT)})
        if d == 'A02' and huang_source:
            if dataset_record['实验记录'] != huang_source['source_workbook_observations_checked']:
                raise ValueError('Huang frozen assay count differs from the primary source verification')
            dataset_record.update({'确证实验序列': '', '实验标签范围': '已逐格复核按名义阈值生成的冻结标签',
                '作者评估范围': f"原始读数表 {huang_source['source_assay_sheets_checked']} 页，作者汇总有 "
                               f"{huang_source['enzymes_with_published_numeric_counts']} 个数值",
                '源文件核查': rel(HUANG_PRIMARY_RECEIPT)})
        if d == 'A04' and black_index:
            if dataset_record['实验记录'] != black_index['frozen_labels_checked']:
                raise ValueError('Black frozen assay count differs from the publisher index verification')
            dataset_record.update({'确证实验序列': '', '实验标签范围': '冻结标签附原文索引核对',
                '作者评估范围': f"原表另有 {black_index['supplier_identifiers_count']} 个供应商编号",
                '源文件核查': rel(BLACK_INDEX_RECEIPT)})
        if d in lewis_channels:
            channel = lewis_channels[d]
            if dataset_record['实验记录'] != channel['frozen_pair_grid']:
                raise ValueError('Lewis frozen grid size differs from primary source audit')
            dataset_record.update({'实验记录': channel['pairs_with_published_conversion'], '确证实验序列': '',
                '可解析底物': channel['pairs_with_published_conversion'], '实验标签范围': '实报转化与整理补零分开',
                '作者评估范围': f"冻结网格 {channel['frozen_pair_grid']:,} 条",
                '源文件核查': rel(LEWIS_PRIMARY_RECEIPT)})
        if d == 'B02' and lewis_source:
            dataset_record['作者评估范围'] = f"原表实报 {lewis_source['publisher_unique_pairs']} 个去重配对"
            dataset_record['源文件核查'] = rel(LEWIS_PRIMARY_RECEIPT)
        if d == 'D01' and load(REACTZYME_AVAILABILITY, {}):
            dataset_record['D01 未公开或待提供项'] = sum(state_counts[s] for s in (
                'not_public_by_author', 'awaiting_author_source', 'no_public_release_located'))
        records.append(dataset_record)
        folder = OUTPUT / 'dataset_manifests'
        folder.mkdir(exist_ok=True)
        manifest = {'dataset_id': d, 'official_reference': sources[d], 'summary': dataset_record,
                    'resources': by_dataset[d], 'file_inventory_selector': d, 'verification_table': 'file_level_inventory.csv'}
        if d == 'D01' and mat_graphs:
            manifest['mat_graph_preparation_receipt'] = rel(REACTZYME_MAT_GRAPHS)
        if d == 'D04' and esibank_substrate:
            manifest['substrate_input_recovery'] = {'receipt': rel(ESIBANK_SUBSTRATE_INPUTS),
                'prepared': esibank_substrate['prepared_graph_and_morgan_indices'],
                'expected': esibank_substrate['author_reaction_indices'],
                'original_d04_download_complete': esibank_substrate['original_d04_download_complete']}
        if d == 'D04' and esibank_grover:
            manifest['grover_batch_context_recovery'] = {'receipt': rel(ESIBANK_GROVER_CONTEXT),
                'archived_controls': esibank_grover['archive_controls_by_status'],
                'recovered_inputs': esibank_grover['esibank_feature_rows_recovered'],
                'author_inputs': esibank_grover['esibank_author_inputs'],
                'official_test_input_coverage': esibank_grover['official_test_grover_coverage']}
        if d == 'D04' and random_folds:
            manifest['archived_random_fold_checkpoints'] = {'receipt': rel(ESIBANK_RANDOM_FOLD_WEIGHTS),
                'official_random_folds': [fold['fold'] for fold in random_folds['folds']],
                'strictly_loaded_checkpoints': random_folds['source_checkpoint_count'],
                'formal_benchmark_evaluation_executed': random_folds['formal_benchmark_evaluation_executed']}
        if d == 'D04' and esibank_demo_context:
            manifest['author_demo_context_comparison'] = {'receipt': rel(ESIBANK_DEMO_CONTEXT),
                'rows_compared': esibank_demo_context['rows_compared'],
                'rows_within_tolerance': esibank_demo_context['author_context_rows_within_tolerance'],
                'maximum_absolute_logit_difference': esibank_demo_context['author_context_maximum_absolute_difference']}
        if d == 'B03' and organi:
            manifest['official_release_audit'] = rel(ORGANIZYME_RELEASE)
        if d == 'A08' and bkace:
            manifest['official_release_audit'] = rel(BKACE_RECEIPT)
            manifest['sequence_evidence'] = {'scope': 'publisher alignment; exact experimental constructs unconfirmed',
                'unique_publisher_alignment_sequences': bkace['unique_frozen_aligned_sequences'],
                'covered_legacy_observations': bkace['legacy_labels_reproduced'], 'details': rel(BKACE_PANEL_AUDIT)}
        if d == 'A03' and aminotransferase:
            manifest['curator_release_audit'] = rel(A03_CURATOR_RECEIPT)
            manifest['sequence_evidence'] = {'scope': 'curator database references; exact experimental constructs unconfirmed',
                'distinct_reference_accessions': aminotransferase['sequence_reference_accessions'],
                'covered_legacy_observations': aminotransferase['workbook_observations_reconciled'],
                'details': rel(A03_CURATOR_CROSSWALK)}
        if d == 'A03' and a03_patent:
            manifest['primary_activity_evidence'] = {
                'receipt': rel(A03_PATENT_RECEIPT), 'activity': a03_patent['observation_crosswalk'],
                'reference_accessions': a03_patent['accession_crosswalk'], 'comparisons': a03_patent['comparisons']}
        if d == 'A14' and cypstrate_upstream_audit:
            manifest['upstream_substrate_evidence'] = {
                'receipt': rel(CYPSTRATE_UPSTREAM), 'crosswalk': cypstrate_upstream_audit['crosswalk'],
                'tyzack_pair_rows': cypstrate_upstream_audit['tyzack_pair_rows'],
                'cypstrate_workbook_matches': cypstrate_upstream_audit['label_counts_of_distinct_cypstrate_matches'],
                'scope': cypstrate_upstream_audit['match_definition']}
        if d == 'A12' and catnip_reference_audit:
            manifest['sequence_evidence'] = {
                'scope': catnip_reference_audit['scope'], 'details': catnip_reference_audit['reference_crosswalk'],
                'receipt': rel(CATNIP_REFERENCE_RECEIPT), 'enzyme_ids_by_status': catnip_reference_audit['enzyme_ids_by_status'],
                'observations_by_status': catnip_reference_audit['observations_by_status']}
        if d == 'A13' and ired_reference_audit:
            manifest['sequence_evidence'] = {'scope': 'cited public references; exact experimental constructs unconfirmed',
                'details': ired_reference_audit['crosswalk'], 'receipt': rel(IRED_REFERENCE_RECEIPT),
                'panel_ids_by_status': ired_reference_audit['panel_ids_by_status'],
                'assay_rows_by_status': ired_reference_audit['assay_rows_by_status']}
        if d == 'A00' and gao_source:
            manifest['official_release_audit'] = rel(GAO_RECEIPT)
            manifest['sequence_evidence'] = {
                'scope': 'matched native sequence references and reconstructed published tagged designs',
                'native_references_matched': gao_source['native_references_matching_frozen_uniprot_genbank_and_refseq'],
                'published_designs_reconstructed': gao_source['published_tagged_designs_reconstructed'],
                'frozen_observations_with_reconstructable_design': gao_source['frozen_observations_with_reconstructable_design'],
                'design_conflict_loci': gao_source['constructs_with_unresolved_primer_conflicts'],
                'details': gao_source['construct_audit']['path']}
        if d == 'A02' and huang_source:
            manifest['official_release_audit'] = rel(HUANG_PRIMARY_RECEIPT)
            manifest['sequence_evidence'] = {
                'scope': 'frozen UniProt references through the publisher worksheet lookup; exact experimental constructs unconfirmed',
                'source_workbook_assay_sheets': huang_source['source_assay_sheets_checked'],
                'source_cells_with_reference_hash_checked': huang_source['source_workbook_observations_checked']}
        if d == 'A04' and black_index:
            manifest['publisher_index_audit'] = rel(BLACK_INDEX_RECEIPT)
            manifest['sequence_evidence'] = {
                'scope': 'publisher table reference accessions; historical experimental constructs unconfirmed',
                'unique_public_reference_accessions': black_index['unique_uniprot_accessions_in_index_tables'],
                'supplier_codes_without_historical_experimental_sequences': black_index['supplier_identifiers_count']}
        if d in lewis_channels:
            manifest['shared_primary_source'] = {'dataset_id': 'B02', 'receipt': rel(LEWIS_PRIMARY_RECEIPT),
                'history_and_primary_scope': lewis_channels[d], 'local_row_evidence': lewis_source['local_pair_audit']['path']}
        if d == 'B02' and lewis_source:
            manifest['official_release_audit'] = rel(LEWIS_PRIMARY_RECEIPT)
            manifest['shared_historical_datasets'] = sorted(lewis_channels)
        if not document.exists():
            check = rechecks.get((d, TABLE_DOCUMENTS[d]))
            extra = SOURCE_CHECKS / 'archive_directory_alternate_attempts.json'
            archive_lookup = next((row for row in load(extra, []) if row['resource'] == 'A11_original_folder'), {}) if d == 'A11' else {}
            evidence = rel(ENDPOINT_RECHECK if check else SOURCE_CHECKS / 'dataset_source_verification.json')
            reason = (f"Latest official recheck: {check['status']} (curl={check['curl_exit']})" if check else
                      'publisher URL or registry probe did not yield a locally verified document')
            if archive_lookup and archive_lookup['curl_exit'] != 0:
                evidence += ' | ' + rel(extra)
                reason += f"; alternate archival lookup curl={archive_lookup['curl_exit']}"
            if d == halos_directory_retry.get('dataset_id'):
                evidence += ' | ' + rel(OFFICIAL_ALTERNATE_ACCESS)
                reason += '; ' + halos_directory_retry['outcome']
            gap = {'dataset_id': d, 'resource': TABLE_DOCUMENTS[d], 'status': 'source_metadata_requires_review',
                'official_link': check['url'] if check else sources[d],
                'attempt_evidence': evidence, 'reason': reason}
            attach_public_endpoint_recheck(gap, public_rechecks)
            misses.append(gap)
            manifest['source_metadata_gap'] = gap
        write_json(folder / f'{d}.json', manifest)
    resource_fields = list(dict.fromkeys([*RESOURCE_MANIFEST_COLUMNS, *(key for row in resources for key in row)]))
    write_csv(OUTPUT / 'dataset_download_manifest.csv', resources, resource_fields)
    write_csv(OUTPUT / 'download_verification.csv', [r for r in resources if r.get('attempt_evidence')], resource_fields)
    write_csv(OUTPUT / 'all_missing_resources.csv', misses)
    write_csv(OUTPUT / 'dataset_acceptance.csv', records)
    excel_json(records, method_table, misses, resources)
    run = load(OUTPUT / 'data_completion_receipt.json')
    esibank = load(OUTPUT / 'esibank_validation.json')
    native_model = load(OUTPUT / 'esibank_native_model_receipt.json', {})
    esibank_demo = load(ESIBANK_DEMO, {})
    esibank_config = load(ESIBANK_FULL_CONFIG, {})
    esibank_overlap = load(ESIBANK_DEMO_OVERLAP, {})
    if esibank_config and digest(ROOT / esibank_config['inventory']['path']) != esibank_config['inventory']['sha256']:
        raise ValueError('Full EZSpecificity feature-path audit does not match the build receipt')
    halos_lmdb = load(OUTPUT / 'halos_lmdb_key_receipt.json', {})
    halos_native = load(OUTPUT / 'halos_native_run_receipt.json', {})
    halo_release_equivalence = load(OUTPUT / 'halos_release_feature_equivalence.json', [])
    old_releases = load(ESIBANK_RELEASE_AUDIT, {})
    cypstrate = load(OUTPUT / 'cypstrate_native_receipt.json', {})
    cypstrate_full = load(CYPSTRATE_FULL_HOLDOUT, {})
    catnip_constructs = load(CATNIP_CONSTRUCT_AUDIT, {})
    openadmet = load(OPENADMET_ENDPOINTS, {})
    if openadmet and digest(ROOT / openadmet['arithmetic_table_path']) != openadmet['arithmetic_table_sha256']:
        raise ValueError('OpenADMET arithmetic results do not match the endpoint receipt')
    followup = load(SOURCE_CHECKS / 'A14_A15_publisher_followup.json', {})
    pmc_downloads = load(SOURCE_CHECKS / 'pmc_cloud_download_receipt.json', [])
    catnip_hub = load(SOURCE_CHECKS / 'A12_catnip_hub_receipt.json', {})
    catnip_runtime = load(OUTPUT / 'catnip_author_runtime_audit.json', {})
    ppest = load(OUTPUT / 'b01_csiro_release_verification.json', {})
    a04_source = load(OUTPUT / 'a04_ordinal_reconciliation_receipt.json', {})
    special_queries = load(OUTPUT / 'public_benchmark_query_preparation.json', {}).get('datasets', {})
    cage = load(cage_audit_receipt(), {})
    orphan = load(OUTPUT / 'orphan_335_candidate_run.json', {})
    pocket_graph = load(OUTPUT / 'enzymecage_pocket_feature_run.json', {})
    pocket_order = load(OUTPUT / 'enzymecage_pocket_order_audit.json', {})
    spectra_verified = next((row for row in resources if row['dataset_id'] == 'A15'
                             and row['status'] == 'publisher_verified'
                             and row.get('verification', '').endswith('ZIP member CRCs')), None)
    spectra_report = ('A15 的 8.91 GB 公共原始谱图归档已完整下载。已核验发布者 MD5、本地 SHA-256 及全部 ZIP 文件成员 CRC。'
                      if spectra_verified else 'A15 的 8.91 GB 公共原始谱图归档仍待整包和成员校验。')
    d04_alternate_report = ('已复核 Enzoria 和 FlashBind。前者的公开仓库只有 ESIBank 结果表，后者发布的是自身模型的处理产物。'
                            '早先核查的四个静态备用入口均返回 HTTP 404。' if
                            load(SOURCE_CHECKS / 'D04_alternate_source_checks.json', {}) else '')
    report = [ '# 24 组酶数据资源验收', '',
        '验收分为源文件下载与校验、实验记录补齐、原版工具可运行性。三项分别见工作簿与逐组清单。', '',
        f"- 已建立 {len(records)} 组独立清单。文件级清单可按 `dataset_ids` 检查共享档案和各成员。",
        f"- 保留 {run['assays']:,} 条冻结历史记录，包含 A05/A06 整理版的补零配对。B03 新增 {run['new_B03_reaction_rows']} 条有原始产物和守恒验证的反应记录。"
        f"A15 新核对 {run['confirmed_reagent_rows']:,} 条实验的试剂与批次。作者未在协议中提供对应构建体序列。",
        f"- A01 对 {run.get('new_A01_rule_derived_reaction_rows', 0):,} 条已确认底物的简单酯记录补充了守恒的水解目标反应。"
        '规则推断字段独立标注；这些反应产物未计入实验确认产物。',
        f"- 恢复 {run['proposed_labels_preserved']} 条 `proposed` 标签，保留作者来源、原端点及实测数值。",
        f"- 为 {run['checked_native_target_inputs']} 个有既有实验依据的目标实际完成输入解析与 DRFP 特征生成。子集结果保留相应口径。", '',
        '## D04 ESIBank', '',
        f"作者发布的 {esibank['original_tables']['table_count']} 张表已原样解压。"
        f"验证 {esibank['original_tables']['split_file_count']} 个训练、验证和测试表的序列及底物索引范围。"
        f"原版 {len(esibank['original_weights'])} 个检查点做了安全权重读取。",
        ('已访问并保存 Google Drive 作者目录，原始结构和特征文件逐项校验。' if recovered_d04_directory else
         'Google Drive 完整结构归档和特征库仍受连通性阻碍。') + '折表中 `structure_index=-1` 是作者原值。' + d04_alternate_report +
        '检查点读取和索引检查已经完成。完整 ESIBank 划分的原版推理与正式评价尚未执行。', '',
        '## 复核和剩余问题', '',
        '本轮未达到全部资源和全部模型可运行的总验收条件。下载受阻、数据源身份无法落实和模型输入缺失均有独立记录。'
        'A12 的 CATNIP 发布包、A13 同版本作者源代码包、两篇论文的原始补充 PDF 已下载并校验。',
        f"A13 从作者附表确认 {run.get('A13_assay_identities_resolved_in_supplement', 0)} 个原未匹配编号的身份。"
        f"Mendeley v1 与 v2 的序列表 SHA-256 相同，均没有这些编号的确切构建体序列，涉及 "
        f"{run.get('A13_assays_with_unpublished_construct_sequence_in_source_table', 0):,} 条实验记录。", '',
        spectra_report + '现有模型使用作者原始表和孔级读数。', '',
        f"已从原始谱图归档独立提取化合物与板图文件，并核对 {run.get('a15_official_well_rows', 0):,} 条原作者孔级记录。"
        f"其中 {run.get('a15_wells_linked_to_acquisition', 0):,} 条唯一关联到采集批次。"
        f"{run.get('a15_independent_well_agreement_with_previous_crosswalk', 0):,} 个原模型配对的标准结构均得到作者孔级表确认。"
        f"归档化合物表中的 {run.get('a15_pair_structure_disagreements', 0)} 个差异配对保留独立标记。", '',
        '- `unresolved_sequences.csv` 为需要继续核对的实验构建体。',
        '- `unresolved_compounds.csv` 与 `unresolved_reactions.csv` 保留缺项、来源和受影响行数。',
        '- `all_missing_resources.csv` 保留下载或源核查缺项与尝试记录。',
        '- `dataset_method_readiness.csv` 分别说明原有运行、新制备输入和剩余依赖。', '']
    if ired_reference_audit:
        ired_counts, ired_assays = ired_reference_audit['panel_ids_by_status'], ired_reference_audit['assay_rows_by_status']
        report.extend(['## A13 IRED 引用序列复核', '',
            f"沿补表 S30 的原始引文核验 {ired_counts['verified_public_reference']} 个面板编号的公开参考序列，"
            f"覆盖 {ired_assays['verified_public_reference']} 条观察。两条与 RCSB 所存全长序列一致，另有一条由 GenBank 和 UniProt 交叉确认。"
            f"{ired_counts['cited_reference_attachment_unverified']} 个编号仍缺可核对的原始引文补件，"
            f"{ired_counts['source_organism_only']} 个编号只有来源物种。确证实验构建体仍为 0。", '',
            'Marshall 作者稿的 NIH XML 已通过公开云存档 MD5 校验，确认了补件文件名。'
            'Europe PMC 附件接口返回 XML 说明，原条目未纳入其开放附件下载。'
            '逐条参考编号、版本、序列 SHA-256 和下载响应保存在 `a13_literature_reference_crosswalk.csv` 和回执。', ''])
    if followup:
        report.extend(['## A14 与 A15 发布者材料复核', '',
            'A14 从出版方重新取得的 3 个附件均与原始副本逐字节一致。CYPstrate 原版权重由 PyPI 发布的 0.1.6 软件包提供。',
            'A15 供应商目录核实两个试剂的货号、同工酶和制剂类型。批次由作者协议确认，批次对应的完整构建体序列仍缺。', ''])
    if cypstrate_upstream_audit:
        match_counts = cypstrate_upstream_audit['label_counts_of_distinct_cypstrate_matches']
        overlap = cypstrate_upstream_audit['cypstrate_test_overlap_by_tyzack_split']
        report.extend(['## A14 CYPstrate 上游数据归档对照', '',
            f"按 Tyzack 作者预印本中的下载地址补齐并校验 7 张原始表，共 {cypstrate_upstream_audit['tyzack_pair_rows']:,} 条配对。"
            f"使用作者兼容的 RDKit {cypstrate_upstream_audit['rdkit_version']} 完整解析 A14 两个数据表并保留立体化学。"
            f"按相同同工酶和精确结构匹配，A14 训练集有 {sum(match_counts['train'].values()):,} 条、"
            f"留出集有 {sum(match_counts['test'].values()):,} 条可追到该上游归档。"
            f"留出匹配中，{overlap['train'].get('exact_same_isozyme', 0)} 条来自上游训练集，"
            f"{overlap['test'].get('exact_same_isozyme', 0)} 条来自上游测试集。", '',
            '跨研究的历史样本重叠单独记录。逐行索引与原始参考引用保存于 `a14_cypstrate_upstream_crosswalk.csv`。'
            'CypReact 原始训练与测试归档仍未取得，保留站点、Drive 和仓库下载请求的结果。', '',
            '复跑使用 `python -m tools.final_resource_cypstrate_upstream --rdkit-python <CYPstrate 环境的 Python>`。'
            '回执列出三个源文件的下载地址、保存路径及 SHA-256。', ''])
    if organi:
        seq_evidence = organi['frozen_sequence_evidence']
        report.extend(['## B03 OrganiZymeDB 官方全表复核', '',
            f"从官网重新下载 {organi['published_counts']['measurements']:,} 条测量，数据与项目原始归档逐字节一致。"
            f"官方总数与完整导出相符。化合物 API 全部四页共 {organi['published_counts']['compounds']:,} 项。",
            f"逐条核对冻结子集的 {organi['frozen_assay_rows_matched']:,} 条测量。"
            f"数据库标记明确提供 {seq_evidence.get('database_marks_sequence_explicitly_provided', 0):,} 条，"
            f"文献提供编号 {seq_evidence.get('publication_provided_accession', 0):,} 条，"
            f"明确来源并附序列调整等说明 {seq_evidence.get('database_marks_explicit_with_additional_notes', 0):,} 条，"
            f"数据库推断 {seq_evidence.get('inferred_by_database', 0):,} 条。"
            '已从验收表撤下原有的统称确证构建体数字。作者证据类别、测量编号和序列哈希见逐条核对表。',
            '以化合物 API 核对原表缺失结构的记录，未发现可直接补入的结构。普鲁兰多糖的 232-945-1 为 EINECS 编号。'
            '橄榄油为混合物。两者只补充物质身份依据。冻结测量与历史标签保持原样。',
            '复现时将官方 CSV、统计 JSON 和四页化合物 JSON 保存至回执列出的相对路径，'
            '执行 `python -m tools.final_resource_organizyme` 核对已准备的历史数据及下载文件。',
            '`source_checks/B03_official_release_receipt.json` 保留官方下载入口、SHA-256 和核对结果。', ''])
    reactzyme_splits = load(REACTZYME_SPLITS_RECEIPT, {})
    if reactzyme_splits:
        splits = reactzyme_splits['splits']
        report.extend(['## D01 ReactZyme 作者版本和测试标签', '',
            f"原版源码 ZIP 已下载并校验 {reactzyme_splits['source']['git_blobs_verified']} 个 Git 对象和全部文件 CRC。"
            '两个 Zenodo 版本的 9 个共有文件均通过官方 MD5，当前版本另外提供 `saprot_seq.pt`。',
            '三个官方测试划分已生成稀疏阳性矩阵，保存在 `model_inputs/D01/`。其余矩阵格保留未标注状态。'
            '以下按作者的原始分子袋表示统计。', '',
            '| 划分 | 原始测试行 | 唯一阳性配对 | 跨训练与测试的精确配对 | 共同蛋白序列 | 共同分子袋 |',
            '|---|---:|---:|---:|---:|---:|',
            *(f"| {name} | {s['published_test_rows']:,} | {s['positive_matrix']['positives']:,} | "
              f"{s['exact_native_pair_overlap']:,} | {s['exact_sequence_overlap']:,} | {s['exact_author_molecular_bag_overlap']:,} |"
              for name, s in splits.items()), '',
            '原版检索代码会读取未发布的负例文件，评价矩阵只使用测试阳性。准备矩阵时直接读取发布方阳性文件。'
            '作者称原始负例未上传，并曾提出通过邮件分享反应方向元数据。'
            '官方测试的原始研究模型权重和全套嵌入还未取得，未运行正式评分。',
            '文件校验和可复现输入见 `reactzyme_original_split_receipt.json`。'
            '来源查证见 `source_checks/D01_reactzyme_original_source_availability.json`。', ''])
    if run.get('A02_added_substrate_structures'):
        a02 = load(OUTPUT / 'a02_structure_reconciliation_receipt.json')
        report.extend(['## A02 Huang 2015 底物结构恢复', '',
            f"核验原始读数、原始结构、作者重处理脚本及两份结构表的 Git 对象。"
            f"在原始酶序列一致的前提下逐列核对 {a02['proteins_exact_sequence_hash_join']} 个实测值。"
            f"原表 {a02['original_assay_columns']} 个底物名称有 {a02['unique_full_conversion_profile_matches']} 个唯一实测谱匹配。"
            '其余四个名称形成两对化学同义名，作者表的逐酶最大值与原表两列的最大值完全一致。'
            '每个原始实验列及其读数独立保留。', '',
            f"补齐 {run['A02_added_substrate_structures']} 种缺失底物，对应 {run['A02_added_substrate_observations']:,} 条观察。"
            f"底物结构覆盖达到 {run['A02_observations_with_substrates']:,} 条。"
            f"保留 {a02['source_structure_conflicts_kept']} 个已有结构与重处理表差异的原始值并单独存档。"
            f"完整反应映射仍为 {run['A02_observations_with_complete_reaction_mapping']:,} 条。"
            '本次沿用已有反应映射和实验标签，未增加产物和模型推理。', '',
            '逐条证据见 `a02_author_substrate_crosswalk.csv` 与 `a02_author_structure_conflicts.csv`。'
            '复现时从下载清单的 NIST 链接获取 PDF，保存到 `source_checks/A02_nist_alditol_locants.pdf`，'
            '然后运行 `python -m tools.final_resource_data` 和 `python -m tools.final_resource_inventory`。', ''])
    if huang_source:
        report.extend(['## A02 Huang 2015 官方附件与命中口径', '',
            f"BioStudies 列出的 {huang_source['verified_publisher_supplement_count']} 份附件已全部核验。"
            f"补充 PDF 共 {huang_source['verified_supplement_pdf_pages']} 页，两份工作簿与冻结归档逐字节一致。"
            f"按 OD650 严格大于 0.20 的名义规则，从原始工作簿重现 {huang_source['source_workbook_observations_checked']:,} 条冻结标签，"
            f"其中 {huang_source['frozen_label_counts_exactly_reproduced']['detected']:,} 条超过阈值。", '',
            f"论文汇总表提供 {huang_source['enzymes_with_published_numeric_counts']} 个酶的数值命中次数，"
            f"其中 {huang_source['enzymes_matching_published_counts']} 个与逐格重算一致，"
            f"{len(huang_source['efi_ids_with_count_differences'])} 个存在差异。"
            f"另有 {len(huang_source['efi_ids_without_numeric_authored_summary'])} 个原始酶页没有对应的数值汇总，"
            f"其 {huang_source['recomputed_total_hits_for_additional_raw_sheets']} 条名义命中已单独标记。", '',
            f"在论文报告的阈值波动范围 0.17–0.23 内共有 {huang_source['observations_between_cutoff_bounds_inclusive']:,} 条观测。"
            '阈值范围统计用于说明标签敏感性。原始表和历史标签均可单独复核。', '',
            '逐酶结果见 `a02_huang_screen_hit_count_audit.csv`。下载地址、校验值和阈值范围明细位置见 '
            '`a02_huang_primary_source_receipt.json`。复跑命令为 `python -m tools.final_resource_huang_primary`。', ''])
    if lewis_source:
        originals = sum(r['pairs_with_published_conversion'] for r in lewis_channels.values())
        fills = sum(r['zero_filled_pairs'] for r in lewis_channels.values())
        report.extend(['## A05/A06 与 B02 的原始转化率来源', '',
            f"BioStudies 列出的 {lewis_source['verified_publisher_supplements']} 份论文附件已经下载校验。"
            '转化率工作簿和补充 PDF 与冻结归档逐字节一致。序列工作簿的单元格一致。'
            '两份 ChemDraw 原版与整理版字节有差异，已分别记录哈希，结构等价性待验证。', '',
            f"原附表有 {lewis_source['publisher_table_rows']:,} 行实报转化率，合并相同配对后有 "
            f"{lewis_source['publisher_unique_pairs']} 个配对，其中 {originals} 个进入冻结 A05/A06。"
            f"整理者补出的 {fills:,} 个零值单独标记，作者附表未提供这些配对的转化率。"
            '其实际测量状态从这份附表无法判定。验收总表按实报转化率填写实验记录数，'
            'B02 保留共享来源，历史标签继续使用原冻结表。', '',
            '逐组统计见 `b02_lewis_label_provenance_counts.csv`。输入、哈希和本地逐行证据地址见 '
            '`b02_lewis_primary_source_receipt.json`。复跑命令为 `python -m tools.final_resource_lewis_primary`。', ''])
    if a04_source:
        report.extend(['## A04 Black 腈水解酶原始读数', '',
            f"恢复 {a04_source['source_accessions']} 个公开蛋白编号和 {a04_source['source_substrates']} 种底物对应的 "
            f"{a04_source['frozen_rows_reconciled']} 条半定量读数。"
            f"其中 {a04_source['archived_uniparc_references']} 个已停用编号由 UniParc 历史条目确认。"
            f"保留 {a04_source['author_sheet_maximum_disagreement_rows']} 处原始工作表与整理工作表的数值差异。"
            '重现二值化后，既有标签逐条一致。', '',
            f"论文报告 {a04_source['published_screen_total_enzymes']} 种酶的筛选，项目继续使用有公开参考序列的 18 种。"
            '本次补入的是比色读数，未新增产物鉴定或模型预测。原论文已通过两个机构入口取得相同 PDF。'
            '出版方补充 PDF 的失败入口已归档。', ''])
    if black_index:
        archive_recovered = any(item['dataset_id'] == 'A04' and item['resource'] == 'Black et al. RSC supplementary PDF'
                                for item in load(VERIFIED_ORIGINAL_DOWNLOADS, []))
        supplement_note = ('RSC 原始补充 PDF 已从 2022 年的公开存档下载。10 页均可读取，已核对完整传输长度和 SHA-256。'
                           '下载回执见 `source_checks/resumed_download_channels/A04_black_original_archive_verified.json`。'
                           if archive_recovered else '原始补充 PDF 的文件传输仍待完成。见 `a04_rsc_index_reconciliation_receipt.json`。')
        report.extend(['### A04 出版社补件索引核对', '',
            f"RSC 的公开文本索引可读取原补件三张筛选表。核对 {black_index['raw_uniprot_cells_compared']} 个公开编号读数，"
            f"{black_index['raw_cells_exactly_match_legacy']} 个与旧工作簿原始列一致，"
            f"{black_index['raw_cells_with_different_numeric_values']} 个数值不同，"
            f"{black_index['legacy_blanks_with_indexed_value']} 个旧表空格在出版社索引中有值。", '',
            f"与 {black_index['frozen_labels_checked']} 个冻结标签比较，{black_index['binary_matches']} 个一致，"
            f"{black_index['frozen_binary_difference_rows']} 个差异独立登记，且已通过公开镜像索引交叉复核。"
            '原有评估继续使用冻结标签。', '',
            f"供应商表的 {black_index['supplier_identifiers_count']} 个商品编号及 "
            f"{black_index['supplier_measurement_cells_preserved_locally']} 个读数已另存，对应的历史实验蛋白序列待核。"
            f"现行 {len(black_index['verified_current_supplier_product_catalog'])} 份供应商商品页均注明序列由工具包客户申请获取。",
            supplement_note, ''])
    if catnip_hub:
        report.extend(['## A12 CATNIP 文件补齐', '',
            f"作者当前发布目录的 {catnip_hub['current_release_files_verified']} 个文件全部核验。"
            '其中 3 张实验表复用本地原始归档，其余文件从固定版本的公开镜像获取。'
            f"另外取回并校验了 {catnip_hub['historical_files_verified']} 个历史版底物表，包括作者曾从当前目录移除的 2025 年版。"
            '表格已通过 ZIP 成员 CRC 校验。', '',
            '官方入口直连重置、镜像传输和发布校验值均保存在 `source_checks/A12_catnip_hub_receipt.json` 及关联的传输日志。'
            '两份历史表单独保存，实验序列、标签、划分和正式评价的模型运行状态均沿用当前冻结版本。', ''])
    if catnip_runtime:
        split = catnip_runtime['split']
        ranker = catnip_runtime['native_ranker']
        report.extend(['## A12 原始划分与 CATNIP 运行核验', '',
            f"从作者 Git 对象 API 下载并核验 {catnip_runtime['official_split_api_downloads_verified']} 张划分表。"
            f"训练、测试分别包含 {split['saved_train_rows']} 和 {split['saved_test_rows']} 个底物，"
            f"原始编号和 SMILES 的交集分别为 {split['saved_substrate_id_overlap']} 和 {split['saved_exact_smiles_overlap']}。"
            f"公开实验脚本中 {split['script_test_queries_using_labeled_test_neighbors']} 个测试查询使用带已知关联的同分区邻居构造候选，"
            '单独记录这一流程，独立留出评估仍待开展。', '',
            f"使用公开发布的 CatBoost 权重在 CPU 上通过 {ranker['synthetic_probe_vectors']} 组数值兼容测试。"
            '没有运行实验酶与底物配对的预测。环境、源码哈希、划分和检查点证据见 `catnip_author_runtime_audit.json`。', ''])
    if ppest:
        b01_reads = run['B01_thermal_assays_mapped_to_known_target']
        b01_summary = run['B01_summary_replicate_counts_reproduced']
        report.extend(['## B01 PpEST 发布文件与残余活性', '',
            f"CSIRO 固定版本列出 {ppest['official_files']} 个文件。"
            f"复用的 {ppest['publisher_sha256_verified_data_files']} 个原始文件已逐个匹配发布者 SHA-256，"
            f"新增下载并核验 {ppest['supporting_files_downloaded']} 个辅助文件。", '',
            f"将 {b01_reads:,} 条热处理后残余 MaxV 读数连接到已验证的 pNP 丁酸酯水解目标。"
            '60℃ 与 90℃ 均为预处理条件，补全的产物结构对应反应靶标。'
            f"按作者汇总表复现了 {b01_summary:,} 次进入汇总的重复测量及每个蛋白的均值。"
            f"其余 {b01_reads - b01_summary:,} 条原始读数仍保留，未生成阳性或阴性标签。"
            '377 条没有底物与测量值的占位记录继续标为未测。', ''])
    if run.get('B04_primary_source_confirmed_reaction_rows'):
        proof = load(SOURCE_CHECKS / 'B04_article_archive_receipt.json', {})
        trpb = load(SOURCE_CHECKS / 'B04_TrpB_source_receipt.json', {})
        report.extend(['## B04 EnzEngDB 反应还原', '',
            f"已校验 EnzEngDB 论文归档的 {len(proof['files'])} 个文件及 TrpB 原始研究的 {len(trpb['files'])} 个机构文件。"
            f"按原图补水并修正 {run['B04_primary_source_substrate_corrections']} 条遗漏 N-甲基的底物条目。"
            f"{run['B04_primary_source_confirmed_reaction_rows']} 条记录映射到 {run['B04_distinct_verified_TrpB_reaction_targets']} 个守恒的有向反应。"
            '均已生成 DRFP 输入特征，实验标签保持原样。', ''])
    if special_queries:
        report.extend(['## D01–D03 官方划分输入验证', '',
            'D01 用原作者分侧 Rhea 表从分子集合恢复反应，映射只读取分子结构。'
            'D02 和 D03 采用作者原始 SMILES 字段，同一检索任务中的原始表示需相互一致。'
            '以下仅统计实际生成 DRFP 特征的查询。', ''])
        for dataset, summary in special_queries.items():
            covered = '、'.join(f"{row['split']} {row['strict_native_input_queries']}/{row['official_query_groups']}"
                               for row in summary['splits'])
            report.append(f'- {dataset} {covered}')
        water_rule = 'publisher_documented_water_omission'
        if special_queries['D01'].get('publisher_document_receipt_sha256'):
            restored = sum(row['prepared_queries_by_source_rule'].get(water_rule, 0)
                           for row in special_queries['D01']['splits'])
            report.extend(['', f'D01 按 NeurIPS 正文和补充材料记录的省略水分子规则，新增 {restored} 个分区内查询。'
                '只接收能唯一返回作者公开完整反应、并通过元素与电荷守恒验证的记录。'
                '每条恢复记录保留原始 Rhea 编号与匹配规则。'])
        report.extend(['', '原官方正例与二值匹配标签保留。这里的输入覆盖未计为新基线或推理完成。', ''])
    reactzyme = load(REACTZYME_ASSETS, {})
    if reactzyme:
        assets = [row for group in ('esm2', 'saprot', 'unimol') for row in reactzyme.get(group, [])
                  if row['status'] == 'publisher_verified']
        total_bytes = sum(row['expected_bytes'] for row in assets)
        forward = sum(load(SOURCE_CHECKS / f'D01_{kind}_runtime.json', {}).get('actual_forward_executed', False)
                      for kind in ('esm2_150m', 'esm2_650m', 'saprot', 'unimol_weights'))
        report.extend(['## D01 ReactZyme 原版特征资源', '',
            f"从上游发布入口补齐并校验 {len(assets)} 个模型及配置文件，共 {total_bytes:,} 字节。"
            f"另有 {len(reactzyme.get('author_sources', []))} 份作者代码或笔记本匹配固定 Git 对象。"
            'README 列出的 ESM2 150M 和现行 `process_esm.py` 默认的 ESM2 650M 分别核查。'
            'Uni-Mol 使用作者笔记本指定的保留氢原子配置。', '',
            f"{forward} 套编码器完成 CPU 合成输入前向。全量特征和正式检索评估仍待运行。"
            '校验值、运行时记录和本地路径见 `source_checks/D01_reactzyme_pretrained_assets.json` 与 D01 清单。', '',
            '在项目根目录运行 `python -m tools.final_resource_reactzyme_pretrained --download-esm150 '
            '--download-esm650 --download-saprot --download-unimol` 可补齐这批模型资源或复核已有文件。'
            'CPU 前向检查由 `tools.final_resource_reactzyme_runtime` 执行。', ''])
        if recovered_mat:
            report.extend([f"MAT 原版权重已完整下载，共 {recovered_mat['bytes']:,} 字节，Google Drive CRC32C 与本地文件一致。", ''])
        elif load(REACTZYME_MAT, {}):
            report.extend(['MAT 已确认作者公开分享链接，两个正式下载入口均在接收字节前超时。'
                '下载尝试见 `source_checks/D01_mat_download_attempts.json`。', ''])
    if mat_graphs:
        tests = [row for row in mat_graphs['split_counts'] if row['scope'] == 'test']
        report.extend(['## D01 MAT 分子图输入', '',
            f"用固定版本 ReactZyme `process_mat.py` 的预处理函数在本机生成并重读核验 "
            f"{mat_graphs['component_graphs_verified']:,}/{mat_graphs['components_requested']:,} 个分子组分的原版图张量。"
            '输入包括三个官方训练及验证集合和测试集合公开的阳性配对，只有作者定义的通配符替换。'
            '图张量保留 28 维原版节点特征、邻接矩阵和二维坐标距离矩阵。', '',
            *(f"- `{row['split']}` 测试集共 {row['positive_pairs']:,} 条配对，"
              f"{row['graph_ready_positive_pairs']:,} 条已有完整的分子图输入。" for row in tests), '',
            ('原版权重已校验。' if recovered_mat else '原版权重仍未收到。') + '没有生成 MAT 向量或正式检索分数。'
            '复跑用 `python -m tools.final_resource_reactzyme_mat_graphs`，缓存路径和失败记录见 '
            '`reactzyme_mat_graph_input_receipt.json`。', ''])
    if cage.get('author_drive_archive'):
        strict = sum(row.get('strict_native_load', False) for row in cage['checkpoints'])
        report.extend(['## D02 和 D03 原版 EnzymeCAGE 资产', '',
            f"作者 Drive 压缩包的 {len(cage['author_drive_archive']['members'])} 个检查点已逐文件读取并核验 CRC，"
            f"其中 5 个预训练检查点与作者镜像逐字节一致。完成 {strict} 个原版模型类的严格 CPU 加载。", ''])
        for dataset, split in cage['dataset_inputs']['splits'].items():
            coverage = split['coverage']
            report.append(f"- {dataset} 原始测试表 {coverage['official_rows']:,} 行，"
                          f"有同编号口袋 PDB 的为 {coverage['pocket_pdb_present']:,} 行。")
        report.extend(['', '压缩包内的反应指纹、反应中心与 SDF 索引已检查。两套配置引用的三个蛋白特征缓存缺失。'
                       '正式推理尚未执行。逐项覆盖、检查点和运行证据见 `enzymecage_native_input_audit.json`。', ''])
    esm = load(SOURCE_CHECKS / 'D02_D03_ESMC_600M_receipt.json', {})
    if esm.get('status') == 'publisher_verified':
        report.extend([f"已取得用于生成上述蛋白特征的旧版 ESM-C 600M 原版权重，"
                       f"校验了全部 {esm['publisher_bytes']:,} 字节和发布者 SHA-256。"
                       'D02 和 D03 的全量序列和口袋嵌入仍待补齐。', ''])
    token_audit = load(OUTPUT / 'esmc_author_token_alignment.json', {})
    if token_audit:
        if token_audit['source_sha256'] != esm.get('publisher_sha256'):
            raise ValueError('ESM-C runtime proof refers to different downloaded weights')
        report.extend([f"原版 ESM {token_audit['versions']['esm']} 在 CPU 用原版权重完成合成输入前向。"
                       f"输入 {token_audit['synthetic_sequence_length']} 个残基时返回 "
                       f"{token_audit['embedding_shape'][1]} 行嵌入，首尾各有一个特殊标记。"
                       '口袋坐标表使用零基序列位置，映射到原始嵌入表时须加 1。', ''])
    esmc_pocket = load(ESMC_POCKET_AUDIT, {})
    if esmc_pocket.get('complete_for_query'):
        report.extend(['## D03 曲二糖水解口袋特征核验', '',
            f"选取作者冻结测试集的 RHEA:{esmc_pocket['rhea_master_id']}，按反应编号取得全部 "
            f"{esmc_pocket['source_pair_rows']} 条记录，在本机用原版权重计算全长 ESM-C 嵌入。"
            '保留作者包含首尾标记的序列均值。公开特征脚本以零基残基位置直接索引原始嵌入，'
            '按真实残基对齐的口袋切片则对每个位置加 1。', '',
            f"两种取法的 {esmc_pocket['pocket_nodes_checked']:,} 个口袋节点中有 "
            f"{esmc_pocket['pocket_rows_changed']:,} 个特征行发生变化。"
            '两套张量和校验值见 `enzymecage_d03_esmc_pocket_audit.json`。'
            '以 ESM-C 环境运行 `python -m tools.final_resource_cage_esmc_pocket_audit` 可按文件哈希续跑。', ''])
        classifier = load(KOJIBIOSE_CLASSIFIER, {})
        if classifier.get('author_checkpoint_forward_executed'):
            changes = classifier['max_absolute_score_difference_by_seed'].values()
            report.extend([f"以作者模型和原版反应特征为该查询生成 {classifier['score_counts']} 个分数。"
                '每条记录都获得两套特征布局和五个检查点的输出。这个实验用于检查输入处理差异，'
                '完整 Enzyme-405 Benchmark 尚待运行，训练时使用的作者原始蛋白缓存仍未获得。'
                f"每个检查点的最大绝对分数差为 {min(changes):.4f} 到 {max(changes):.4f}。", '',
                '在安装 `enzymecage_cpu_requirements.txt` 的隔离环境中运行 '
                '`python -m tools.final_resource_cage_kojibiose_scores` 可复跑。'
                '逐条分数见 `enzymecage_d03_kojibiose_scores.csv`。'
                '运行清单见 `enzymecage_d03_kojibiose_classifier_audit.json`。', ''])
    if pocket_graph:
        report.extend(['## D02 和 D03 口袋结构特征', '',
            f"审计了两套输入合并后的 {pocket_graph['unique_uid_sequence_records']:,} 条独立编号–序列记录。"
            f"在本机 CPU 用作者的 PDB 读取器和原版 GVP 图代码生成并核验 "
            f"{pocket_graph['GVP_graphs_verified']:,} 个图。每个分片的校验值及缺失状态均可复核。", ''])
        if pocket_order:
            for dataset, panel in pocket_order['benchmarks'].items():
                report.append(f"- {dataset} 的 {panel['pair_rows_with_exact_pocket_mapping']:,}/"
                              f"{panel['pair_rows_in_scope']:,} 行已有严格匹配的口袋位置，"
                              f"其中 {panel['exact_added_by_order_reconciliation']:,} 条独立编号–序列记录通过顺序核对恢复。")
            report.extend(['', '重排仅用于作者残基编号集合相同且坐标和残基编码与已保存 GVP 节点一致的记录。'
                           '原始图与发布序列保持原样，特征重建来自发布结构。'
                           'D02 和 D03 的全量 ESM-C 嵌入和正式评估仍待完成。', ''])
    if orphan:
        posthoc = orphan['posthoc']
        report.extend(['## D02 作者候选生成实际运行', '',
            f"在作者冻结的 2023 年反应库上，{orphan['queries']} 个测试查询完成原版候选生成，"
            f"共 {orphan['candidate_rows']:,} 行，去重后 {orphan['distinct_reaction_candidate_pairs']:,} 对。"
            '候选生成只读取测试表的反应式字段，补充了作者脚本缺失的 Counter 导入。', '',
            f"完成生成后，事后核对命中 {posthoc['official_test_pairs_retained_in_candidates']}/"
            f"{posthoc['official_test_annotated_pairs']} 条作者测试阳性注释配对。"
            '这项统计只反映候选阶段覆盖。原版预测和正式排名指标仍未运行。'
            '本地候选表路径、哈希和输入配置见 `orphan_335_candidate_run.json`。', ''])
    if load(SOURCE_CHECKS / 'A15_corning_official_read_audit.json', {}):
        report.extend(['A15 在线核对了 Corning 原始四页公告，两项货号及共配组分与现有来源一致。'
                       '公告的 PDF 字节下载仍返回 HTTP 403，批次特定的构建体序列仍缺。', ''])
    continuation = load(CONTINUATION_RECHECK, {}).get('requests', [])
    if continuation:
        timeouts = sum(row['curl_exit'] == 28 for row in continuation)
        http_errors = [f"{row['dataset_id']} HTTP {row['http_status']}" for row in continuation if row['http_status'] >= 400]
        report.extend([f"本轮对清单中的 {len(continuation)} 项缺失资源进行了实际请求。"
            f"其中 {timeouts} 个 Google Drive 请求连接超时，另有 {'、'.join(http_errors)}。"
            '返回的响应代码、字节数及响应校验值均见 `source_checks/resource_endpoint_continuation.json`。', ''])
    if run.get('A15_exact_lot_supplier_certificates_verified'):
        report.extend([f"A15 另已下载并核验 {run['A15_exact_lot_supplier_certificates_verified']} 份 DLS 原始批次证书。"
                       '两份证书均明确标出与实验协议一致的货号、批次及共配组分。'
                       '证书不含完整构建体序列，实验序列仍保持未确认。', ''])
    if load(SUPPLIER_DOCUMENT_RECHECK, {}).get('verified_documents'):
        report.extend(['A15 另从 DLS 下载并核验了同货号的 2405307 批次证书。'
                       '该证书补充产品目录证据。OpenADMET 实验采用的 CYP3A4 批次为 2408083，构建体序列仍缺。', ''])
    esterase = load(ESTERASE_ACTIVITY_RECEIPT, {})
    if gao_source:
        report.extend(['## A00 Gao 2014 主文、补件和构建体证据', '',
            '已从 BioStudies 下载原论文列出的补充 PDF 和附件索引，核对了官方字节数和 PDF 四页内容。'
            '补充表 S1 的 5 条最适 pH 和活性最适温度记录已另存。', '',
            f"主文两张筛选表共 {sum(gao_source['article_screening_observations_by_table'].values())} 条。"
            f"逐条复核了冻结的 {gao_source['frozen_observations_labels_checked']} 个标签和 "
            f"{gao_source['frozen_kcat_means_verified']} 个 kcat 均值。"
            f"另外 {gao_source['additional_screening_observations_outside_frozen_panel']} 条筛选观察作为独立来源记录保存。"
            '两种实验端点和原有冻结范围分别保留。', '',
            f"五条天然参考序列在 UniProt、GenBank 和 RefSeq 间一致。"
            f"依据论文引物和对应原始编码区复原 {gao_source['published_tagged_designs_reconstructed']} 个带标签的设计，"
            f"涉及冻结数据中的 {gao_source['frozen_observations_with_reconstructable_design']} 条观察。"
            'Celf_2783 的天然序列已与补件比对图完全匹配。该基因在论文表中的长度与 GenBank 相差 1 bp，'
            '正向引物在参考序列起点附近未通过精确核对，构建体仍未确证。', '',
            '用 `python -m tools.final_resource_gao` 复跑，输入地址与校验值见 `a00_gao_primary_source_receipt.json`。', ''])
    if esterase.get('original_raw_measurements_and_labels_verified'):
        pdf = load(ESTERASE_SOURCE_RECEIPT, {}).get('verified_alternate_supporting_pdf')
        report.extend(['## A01 酯酶实验单位与原始附件', '',
            f"已逐格核对原始工作簿 96 种底物 × 147 个制剂的 {esterase['observations']:,} 条读数和标签。"
            f"其中 {esterase['units_corrected']} 条属于两个商业制剂，单位校正为每克总蛋白。"
            '另有 13,920 条以每克湿菌体计。两种单位的活性值需分别分析。', '',
            '已从 RCSB 下载并解析作者补充表 S4 的 5JD4 和 5DJ3 结构。'
            '5DJ3 的 RCSB 条目分辨率为 2.227 Å，作者表给出 2.30 Å。两项值均已保存。' +
            (f"已下载班戈大学作者补件的完整 {pdf['pages']} 页 PDF，核对了封面、S10 实验单位和 S11 补充表。"
             'ACS 原站传输仍受阻，二者的字节同一性未验证。' if pdf else
             'ACS 补充 PDF 的文件请求仍受阻，班戈大学作者副本可在线查阅。') +
            '逐格核验及下载证据见 `a01_esterase_activity_units.json` 和 `source_checks/A01_publisher_supplement_receipt.json`。', ''])
    oxford = load(OXFORD_GT_RELEASE / 'archive_verification.json', {})
    if oxford:
        report.extend(['## A09 与 A10 牛津大学原版发布包', '',
            f"已下载共享归档，大小 {oxford['bytes']:,} 字节，与机构目录一致。"
            f"全部 {oxford['members']} 个文件通过 ZIP CRC 检查。"
            '两份原始工作簿与此前本地校验本一致。归档包含原版软件和验证资料。', ''])
        if donor := verified_yang_donor_figure():
            states = donor['frozen_figure_state_counts']
            report.extend([f"从出版方补图 S3A 提取 {donor['matched_coordinates']} 个供体筛选格，"
                f"其中 {donor['grades_agree']} 格与归档工作簿等级一致。"
                f"冻结 A09 的 {donor['frozen_observations_matched']} 条记录可逐条追溯，"
                f"原图显示 {states['detected']} 条检出、{states['not_detected']} 条低于检测阈值和 "
                f"{states['no_result_displayed']} 条未展示结果。白格保留为缺失。"
                f"另有 {donor['worksheet_positions_absent_from_frozen_observations']} 个 vvGT1 位置不在冻结观测范围。"
                '冻结标签、模型输入和历史结果保持原样。逐格证据见 `a09_yang_donor_figure_crosswalk.csv`。', ''])
            refs = donor['author_reference_sequences']
            report.extend([f"按冻结数据规则移除作者 FASTA 的 {refs['terminal_stop_marker_count']} 个末尾停止标记后，"
                f"A09 有 {refs['comparison_counts']['A09']['exact_match']} 条、"
                f"A10 有 {refs['comparison_counts']['A10']['exact_match']} 条参考序列与冻结序列完全一致。"
                '核对范围为作者发表的参考序列，完整实验构建体及亲和标签仍待直接证据。'
                '逐条对应见 `a09_a10_yang_reference_sequence_crosswalk.csv`。', ''])
        if external := oxford.get('a10_external_medicago_audit'):
            report.extend([f"原版 Medicago 外部验证工作簿保留 {external['measured_rows']} 条实测记录，"
                f"其中 {external['detected']} 条检出及 {external['not_detected']} 条未检出。"
                f"按编号及原名与冻结 A10 表匹配 {external['matched_frozen_a10_substrate_number_and_exact_name']} 条。"
                '外部实验单独保留，原冻结标签保持原样。'
                '出版方补充 PDF 的大小、MD5 和 41 页内容均已核验。', ''])
        if acceptor := verified_yang_acceptor_figure():
            states = acceptor['frozen_assay_state_counts']
            report.extend([f"补图 S3B 的 {acceptor['figure_grades_matched_with_worksheet']:,} 个格子均匹配工作簿等级。"
                f"冻结 A10 的 {acceptor['frozen_observations_matched']:,} 条位置中，"
                f"图中 {states['detected']:,} 条检出、{states['not_detected']:,} 条低于图示检测阈值、"
                f"{states['no_result_displayed']:,} 条未展示结果。此前缺少作者工作簿表头对应的 "
                f"{acceptor['previously_unverified_count']} 个 UGT71G1 位置均为空白。"
                f"图注明确标出了取自早期论文的底物 82–91，共 {acceptor['earlier_cited_study_frozen_positions']} 个冻结位置。"
                '早期实验来源已逐格登记，筛选条件和原始定量读数仍需独立核对。白格不计作实验阴性。', ''])
    olea_release = load(OLEA_RECEIPT, {})
    if olea_release:
        report.extend(['## A07 OleA 作者归档及活性标签', '',
            f"已下载论文关联作者归档，{olea_release['members_verified_by_zip_crc_and_git_blob']:,} 个文件通过 ZIP CRC 和固定 Git 对象校验。"
            f"其中 {olea_release['author_xlsx_members']} 个文件为 Excel 工作簿。", '',
            f"与项目整理表逐条对照后，{olea_release['assays']:,} 条分类标签和 "
            f"{olea_release['quantitative_values_matched_without_treating_zero_as_a_rate']} 条定量值均一致。"
            '作者的未检出编码保留在标签字段，定量值保持缺失。', '',
            f"有 {olea_release['assays_with_different_curated_sequence_from_primary_fasta']} 条记录使用的整理版序列与作者 FASTA 不同，"
            '已从确证序列计数扣除，并保留两套哈希。活性终点仍为试验报告分子响应，未构造完整反应。'
            '来源与逐条核对记录见 `a07_original_author_release_receipt.json` 和 `a07_original_activity_crosscheck.csv`。', ''])
    if bkace:
        report.extend(['## A08 BKACE 原论文补充附件', '',
            f"出版社列出的 {len(bkace['publisher_files'])} 份文件已全部下载，字节数和 MD5 均核验。"
            '序列比对文件与冻结归档逐字节一致。原筛选工作簿与冻结副本的单元格值全部一致。', '',
            f"按整理者的固定版本脚本规则复核 {bkace['legacy_labels_reproduced']:,} 条历史二元标签。"
            f"其中 {bkace['legacy_positive_labels']} 条阳性，{bkace['legacy_not_detected_labels']:,} 条未检出。"
            f"有 {bkace['legacy_pairs_with_mixed_binary_source_values']} 个配对的中间文件同时含 0 和 1，原规则取最大值。"
            '原始连续读数转换为二元中间文件的过程尚未独立复现。', '',
            f"{bkace['frozen_panel_ids']} 个筛选编号全部在出版社原表中找到，共对应 "
            f"{bkace['unique_frozen_aligned_sequences']} 条不同的比对序列。"
            f"构建体补表有 {bkace['clone_amino_acid_field_status'].get('differs_from_alignment', 0)} 个明确的氨基酸字段"
            f"与比对序列不同。另有 {len(bkace['panel_ids_marked_not_cloned_in_publisher_clone_sheet'])} 个筛选编号"
            '在克隆表中标为未克隆。'
            '验收总表按已验证的作者比对证据记录，实验构建体确证数量留空。'
            '对应行号与证据见 `a08_bkace_panel_reconciliation.csv`。历史实验标签和模型结果保留原样。', '',
            '将出版社附件、对应下载响应头和固定版本整理脚本元数据保存到 `source_checks/`，'
            '执行 `python -m tools.final_resource_bkace` 复核。文件入口和 SHA-256 见 `a08_bkace_publisher_receipt.json`。', ''])
    if load(A03_PUBLISHER_RECEIPT, {}):
        report.extend(['## A03 氨基转移酶来源与标签', '',
            'Crossref 已确认论文附带 1 份 PDF。出版者入口返回 HTTP 403，Figshare DOI 路径返回空响应。'
            '中国科学院的论文目录可访问，页面只链接论文 DOI。'
            '补件的下载失败已登记。', ''])
    if aminotransferase:
        reference = aminotransferase['inactive_reference_provenance']
        report.extend([f"实际下载并校验 {len(aminotransferase['fixed_curator_git_objects'])} 个固定 Git 文件。"
            '活性工作簿、参考序列查询表、定量和二元 CSV 均与冻结归档逐字节一致。'
            f"逐格复现 {aminotransferase['workbook_observations_reconciled']} 条对数活性与历史标签，"
            f"其中 {aminotransferase['binary_class_counts']['1']} 条阳性，"
            f"{aminotransferase['binary_class_counts']['0']} 条在工作簿中原始值为 0。"
            '零值的作者原报范围按可追溯原表逐项记录。', '',
            f"{aminotransferase['sequence_reference_accessions']} 个编号均匹配整理者冻结参考序列。"
            f"停用编号 `{reference['inactive_accession']}` 的 UniParc 记录及 UniSave 历史版均与冻结参考逐残基一致，"
            f"涉及 {reference['observations_using_reference']} 条实验。总表保留参考证据，实验构建体确证数量留空。", '',
            '原始标签和反应映射保持原样。复跑使用 `python -m tools.final_resource_aminotransferase`。'
            '下载链接、哈希与逐格索引见 `a03_curator_release_receipt.json` 和 `a03_curator_assay_crosswalk.csv`。', ''])
    if a03_patent:
        comparisons = a03_patent['comparisons']
        report.extend(['## A03 同作者专利中的活性原表', '',
            '下载并核验 CN111951898A/B 两版全文。两版的图像表支持相同的逐格转录。'
            f"表 3 的 {a03_patent['activity_rows_matched_by_accession_and_substrate']} 条观察可按蛋白编号与底物精确匹配。"
            f"其中 {comparisons.get('exact_reported_value', 0)} 条实报数值一致，"
            f"{comparisons.get('within_published_upper_bound', 0)} 条冻结零值对应作者报告的严格上界 `<0.01 U/mg`。"
            'EcAspAT 与亮氨酸一对的专利原值为 0.04 U/mg，冻结整理值为 0.4 U/mg。两个数值分别留存。', '',
            '表 2 另外列出两个因表达不足而未进入活性表的编号，均单独保留为未测。'
            '完整实验构建体序列仍待核实。ACS 原始补件仍待取得。', '',
            '原始数据来源、图像哈希及逐格差异见 `a03_patent_source_receipt.json` 与 `a03_patent_activity_crosswalk.csv`。'
            '执行 `python -m tools.final_resource_a03_patent` 可复跑核对。', ''])
    if run.get('A14_native_only_structure_rows_audited'):
        report.extend([
            f"A14 的 {run['A14_native_only_structure_rows_audited']} 条既有结构缺项已逐条核对作者表格。"
            '原版兼容环境能读取这些结构，当前 RDKit 在价态校验时拒绝。记录保留在各自适用范围，未改动原始标签。', ''])
    if cypstrate_full.get('full_author_holdout_evaluation_executed'):
        full = cypstrate_full['results_by_mode']['full_coverage']
        best = cypstrate_full['results_by_mode']['best_performance']
        report.extend(['## A14 原版 CYPstrate 完整留出集', '',
            f"两种模式均覆盖作者提交的 {cypstrate_full['author_holdout_rows']:,} 条留出行。"
            f"全覆盖模式返回 {full['classified']:,} 条分类，最佳性能模式返回 {best['classified']:,} 条分类。"
            f"两种模式与此前子集的 {cypstrate_full['matched_previous_subset_outputs']} 个输出逐条一致。", '',
            '| 模式 | 分类覆盖率 | 模型弃权 | 预处理失败 | 已分类准确率 | 已分类 MCC |',
            '|---|---:|---:|---:|---:|---:|',
            *(f"| {name} | {s['coverage']:.2%} | {s['model_abstained']:,} | {s['preprocess_failed']:,} | "
              f"{s['accuracy_classified']:.2%} | {s['mcc_classified']:.3f} |"
              for name, s in cypstrate_full['results_by_mode'].items()), '',
            f"同工酶内，标准化前精确结构重叠 {cypstrate_full['same_isozyme_training_overlap_canonical']} 条，"
            f"经过原版预处理后重叠 {cypstrate_full['same_isozyme_training_overlap_native_preprocessing']} 条。"
            '按同工酶和是否排除可确认的训练重叠分别给出结果。',
            '原版软件包返回的是 MACCS 指纹 Tanimoto 相似度。论文相似性分析采用 Morgan2 指纹。'
            '任务报告按软件发布包的实际实现记录字段。精确构建体序列仍缺。',
            '`cypstrate_full_holdout_metrics.csv`、逐条输出和回执记录了运行范围与校验值。', ''])
    elif cypstrate.get('native_inference_executed'):
        full = cypstrate['results_by_mode']['full_coverage']
        best = cypstrate['results_by_mode']['best_performance']
        report.extend([
            f"A14 的原版 CYPstrate 在隔离环境完成 {cypstrate['selected_test_rows']} 个作者留出配对的两种模式推理。"
            f"全覆盖模式返回 {full['classified']} 条分类，最佳性能模式返回 {best['classified']} 条分类并弃权 {best['abstained']} 条。"
            '运行范围为可核对的临床化合物子集，作者完整留出集尚未评估。', ''])
    if catnip_constructs:
        report.extend(['## A12 CATNIP 实验身份追溯', '',
            f"已把 {catnip_constructs['unresolved_ids_with_exact_panel_row']} 个酶编号逐条定位到原版清单，对应 "
            f"{catnip_constructs['assay_rows_with_identity_evidence']} 条观察。原版工作簿的所有页均未找到完整构建体序列字段。"
            '作者代码引用的序列表和对齐 FASTA 在冻结版本的下载均返回 HTTP 404，对应路径的 Git 历史为空。'
            '当前未恢复确证构建体。', ''])
    if catnip_reference_audit:
        exact_refs = catnip_reference_audit['enzyme_ids_by_status']['verified_public_reference']
        ref_counts = catnip_reference_audit['observations_by_status']
        report.extend([
            f"作者表列出的 {exact_refs} 个数据库编号均已验证，对应 {ref_counts['verified_public_reference']} 条观察。"
            f"其中 {catnip_reference_audit['retired_uniprot_accessions_with_archive_reference']} 个停用 UniProt 编号由数据库直接关联至 UniParc。"
            f"其余 {catnip_reference_audit['enzyme_ids_by_status']['no_accession_in_author_table']} 个条目缺公开编号，"
            f"涉及 {ref_counts['no_accession_in_author_table']} 条观察。"
            '数据库版本、序列长度、SHA-256 与实验构建体状态已写入 `unresolved_sequences.csv` 和 `a12_catnip_reference_accession_crosswalk.csv`。'
            '参考序列仅用于来源核对。', ''])
    if audit := verified_catnip_workbook_audit():
        report.extend(['## A12 作者工作簿历史版本与观测证据', '',
            f"复核公开 Hub 的 {len(audit['hub_revisions'])} 个版本，校验三版底物表的发布者 SHA-256 和工作簿 CRC。"
            f"冻结的 {audit['frozen_pair_count']} 条记录中，{audit['reaction_workbook_matching_pairs']} 条能按底物和酶编号关联到作者反应表。"
            f"其中 {audit['observed_flag_disagreements']} 条观测标记存在差异，均有筛选矩阵的置信度 4 单元格可供交叉核对。"
            '2025 年历史版的底物 17 汇总标记与冻结版不同，对应原始氧化筛选表保留阳性信号。'
            '底物 76 在三版汇总表中均无可核验 SMILES，筛选读数无法确定该文献反应的产物。'
            '逐条来源、行列坐标和版本差异见 `a12_catnip_author_workbook_crosswalk.csv` 及回执。', ''])
    if openadmet:
        report.extend(['## A15 OpenADMET 孔级读数与汇总值', '',
            '冻结归档中的两张反应性表及 README 均通过 Zenodo MD5 验证。'
            '两张反应性表与发布仓库镜像所列 Git 对象一致。旧名 `reactivity_processed.tsv` 和当前 `reactivity.tsv` 内容相同。',
            f"已从 {openadmet['matched_well_rows']:,} 条作者孔级读数复算全部 {openadmet['matched_assay_pairs']:,} 个配对的 7 项发布值。"
            '对照和处理组先按算术平均聚合。对数计算加 1，残留百分比使用原始均值比值。'
            f"其中 {openadmet['uncapped_percent_remaining_above_100']:,} 个配对的残留率超过 100%，保留原始值和标签。", ''])
    if pmc_downloads:
        total_objects = sum(len(release['files']) for release in pmc_downloads)
        total_supplements = sum(len(release['supplement_keys']) for release in pmc_downloads)
        report.extend(['## PMC 现行接口与 UniProt 参考', '',
            f'A12 与 A13 的现行 PMC 云归档共核验 {total_objects} 个文件。原文 XML 引用的 {total_supplements} 个补件全部对应成功。'
            'A13 作者源数据工作簿已校验并读取。', ''])
    if run.get('A14_A15_human_cyp_references_verified'):
        report.extend([f"A14 与 A15 的 {run['A14_A15_human_cyp_references_verified']} 条人源 CYP 参考记录已核验编号、长度、序列版本和 SHA-256。"
                        '具体实验构建体仍需作者或供应商的独立序列证据。', ''])
    if old_releases:
        first = old_releases['first_zip_inventory']
        seven = old_releases['seven_zip_inventory']
        october = old_releases['october_tar_record']
        report.extend(['## D04 早期原版归档与运行环境', '',
            f"已核查 Zenodo 的 {len(old_releases['publisher_versions'])} 个公开版本。"
            f"早期 ZIP 和 7z 的目录分别有 {first['member_count']:,} 和 {seven['member_count']:,} 个成员。"
            '这两版的 LMDB 均属于 HaloS，目录中没有 ESIBank 全量结构归档。', ''])
        if seven.get('inventory_scope') == 'verified complete seven zip archive':
            report.extend([f"Zenodo 17451062 的 7z 已完整下载，MD5 与发布者一致。"
                           f"流式解包校验覆盖 {seven['member_count']:,} 个文件成员。"
                           '结果与先前仅通过目录得到的内容清单一致。', ''])
        if october['inventory_scope'] == 'verified complete tar archive':
            report.extend([f"十月版 TAR 已按发布者 MD5 及 GZIP 校验完整检查，记录 {october['member_count']:,} 个文件。", ''])
            if october['all_lmdb_members_in_halos'] and not october['full_esibank_structure_archive_members']:
                report.extend(['十月版的 LMDB 同样属于 HaloS。归档中没有全量 ESIBank 的结构包。', ''])
    if native_model:
        checkpoints = native_model['checkpoints']
        report.extend([f"原版模型类已经在隔离的本机 CPU 环境中严格加载 {len(checkpoints)} 个检查点。"
                        '逐张量一致性检查已通过。完整推理和正式评估仍需要 D04 原版特征。', ''])
    if esibank_demo.get('native_inference_executed'):
        report.extend(['## D04 作者示例推理与正式特征路径', '',
            f"本机 CPU 使用原版 ESM2、GROVER、作者随包提供的复合体和原版权重，为 {esibank_demo['selected_and_scored_rows']} 条固定苯甲腈配对生成模型分数。"
            f"原单条 GROVER 运行与发布 CSV 的最大绝对分数差为 {esibank_demo['maximum_absolute_difference_from_author_demo']:.6f}。"
            'Windows 环境将结构索引拓宽为作者 Linux 运行时的 64 位整数，保持索引值。'
            '原版源码包缺失的 GROVER 功能团脚本已从作者 Git 对象恢复。', ''])
    if esibank_demo_context:
        report.extend([f"固定模型权重和其他输入，单独恢复作者批次邻接填充宽度后，最大绝对分数差为 "
            f"{esibank_demo_context['author_context_maximum_absolute_difference']:.8f}，"
            f"{esibank_demo_context['author_context_rows_within_tolerance']}/{esibank_demo_context['rows_compared']} 条"
            f"误差均在 {esibank_demo_context['absolute_tolerance']:.0e} 内。两组逐条结果见 `esibank_author_demo_context_scores.csv`。"
            '这些结果用于验收作者示例的数值复现。', ''])
    if esibank_overlap:
        panel = esibank_overlap['scopes']['published_toy_panel']
        test = esibank_overlap['scopes']['published_toy_test']
        report.extend([f"作者示例面板的 {panel['rows']} 条配对和示例测试表的 {test['rows']} 条配对均与 A04 逐条重合。"
            '序列、立体化学结构和源表二分类标签均已核对。该示例适用于原版运行验收，独立验证需另外划分。', ''])
    if esibank_config:
        states = esibank_config['resource_states']
        report.extend([f"全量模型配置为 {esibank_config['author_dataset_groups']} 个数据组指定 "
            f"{esibank_config['author_expected_feature_paths']} 条特征路径。"
            f"早期归档中正好匹配 {states.get('archived_path_requires_exact_key_validation', 0)} 条，"
            f"同组另有 {states.get('early_layout_variant_not_certified', 0)} 条路径不同的文件待核对，"
            f"其余 {states.get('full_artifact_not_located', 0)} 条原始路径未在核对的发行包内找到。"
            '逐路径结果见 `esibank_config_feature_inventory.csv`。', ''])
    if esibank_substrate:
        controls = esibank_substrate['archived_validation']
        copies = esibank_substrate['sibling_release_reference_reuse']
        report.extend(['## D04 预处理输入恢复', '',
            f"用作者代码逐条复核 HaloS 归档的 {controls['original_rows']:,} 条底物图和 Morgan 指纹，数值全部一致。"
            f"按 D04 原始编号生成并重读 {esibank_substrate['prepared_graph_and_morgan_indices']:,}/"
            f"{esibank_substrate['author_reaction_indices']:,} 条底物图和 Morgan 指纹。", '',
            f"在单独的参考库中，从同作者的 HaloS 发布包逐字节转存 "
            f"{copies['halos_reference_esm.lmdb']['counts'].get('copied_exact_input', 0)} 条精确序列对应的 ESM 特征和 "
            f"{copies['halos_reference_grover.lmdb']['counts'].get('copied_exact_input', 0)} 条精确原始 SMILES 对应的 GROVER 特征。"
            '同一输入对应不同文件内容的记录保持待核对。', '',
            f"HaloS 原档中 {controls['original_nonzero_reaction_attention_rows']:,} 条反应位点标注非零。"
            '此次底物图保留原子及键特征，反应位点标签与复合体原件仍缺。D04 原版正式分数尚未生成。', '',
            '复跑使用 `tools.final_resource_esibank_substrate_inputs`。路径、校验值和参考库逐条来源见 '
            '`esibank_substrate_input_recovery.json`。', ''])
    if esibank_grover:
        controls = esibank_grover['archive_controls_by_status']
        tol = esibank_grover['runtime']['atol']
        report.extend(['## D04 GROVER 原版批次上下文复核', '',
            '作者按原始底物表顺序每 32 条成批，按批内最大连接数填充邻接索引。不同填充宽度会改变同一底物的输出。'
            '在资源受限的 CPU 推理中，逐批使用原宽度填充，保持输入分子的原子顺序。', '',
            f"在 HaloS 原始特征库中，{controls.get('within_tolerance', 0):,}/{sum(controls.values()):,} 条"
            f"逐原子向量及汇总向量在绝对误差 {tol:.0e} 内一致。"
            f"D04 的 {esibank_grover['esibank_feature_rows_recovered']:,}/{esibank_grover['esibank_author_inputs']:,} 个编号"
            '通过原始 SMILES 与作者填充宽度共同匹配，从归档逐字节转存到独立参考库。', '',
            '该参考库的源编号、校验值和逐条数值核验记录见 `esibank_grover_context_receipt.json`。'
            'D04 全量 GROVER 文件、原始结构及正式评估仍待完成。', ''])
    if random_folds:
        report.extend(['## D04 原版随机划分检查点', '',
            f"作者 2025 年 9 月归档中已提取随机划分 0–3 折的配置和 {random_folds['source_checkpoint_count']} 个检查点。"
            f"其中第 0 折与后续演示归档逐字节一致，此前验收范围之外新增 {random_folds['additional_checkpoints_relative_to_demo_release']} 个。"
            '各折原始配置与 BRENDA 对应训练、验证、测试表的路径已核对。', '',
            '作者评测程序每折使用主 `best-checkpoint.ckpt`，另外四个版本已单独保存。全部检查点均严格载入并逐张量核验。'
            '正式评测仍缺匹配的蛋白和三维结构特征。见 `esibank_archived_random_fold_weights.json`。', ''])
    if flashbind := load(FLASHBIND_INDEX_RECEIPT, {}):
        test = [r for r in read_csv(ROOT / flashbind['split_crosswalk']) if r['partition'] == 'test']
        report.extend(['## D04 第三方索引下载与划分复核', '',
            f"公开镜像返回 {flashbind['range']['bytes']:,} 字节的归档前缀。"
            f"已从中完整提取并校验 {len(flashbind['complete_index_members'])} 个 JSON 文件。"
            f"其中 {flashbind['matched_official_label_rows']:,} 个结构编号匹配原版主表，"
            '二分类标签、EC、负样本来源 EC 和难度字段逐条一致。',
            f"四折测试子集分别对应 {', '.join(r['alternate_in_official_partition'] for r in test)} 条原版记录。"
            '原版每折均包含额外记录。FlashBind 采用自己的文件格式及特征，当前仅验收已提取的索引。'
            '原版全量复合体和 LMDB 仍有缺口。逐折证据见 `esibank_flashbind_split_crosswalk.csv`。', ''])
    if integrity := verified_esibank_split_integrity():
        both = [r for r in integrity['figures'] if r['scenario'] == 'all']
        enzymes = [r for r in integrity['figures'] if r['scenario'] == 'enzyme']
        report.extend(['## D04 官方划分的精确身份核验', '',
            f"逐条核对 {integrity['official_partition_files_verified']} 张作者训练、验证和测试表，"
            f"累计 {integrity['official_partition_rows_verified_counting_each_copy']:,} 条行次均可在主表定位。"
            f"蛋白目录的 {integrity['datasets']['enzyme_index_count']:,} 个编号对应 "
            f"{integrity['datasets']['distinct_sequences']:,} 条不同序列，"
            f"底物目录的 {integrity['datasets']['substrate_index_count']:,} 个编号对应 "
            f"{integrity['datasets']['distinct_isomeric_structures']:,} 个保留立体信息的结构。", '',
            '同时留出酶和底物的原版划分，四折训练与测试均无底物结构或标准化配对重合。'
            f"按完整蛋白序列核对，四折分别有 {', '.join(str(r['shared_exact_sequences']) for r in both)} 条相同序列。"
            f"单独留出酶的划分中，四折分别有 {', '.join(str(r['shared_normalized_pairs']) for r in enzymes)} 个标准化配对出现在训练及测试两侧。"
            '已单独提供严格留出诊断位置。保留原表和原标签，正式模型评价仍需完整特征。', ''])
    if halos_lmdb:
        report.extend([f"HaloS 反应 LMDB 已按只读模式打开，{halos_lmdb['catalogue_index_keys_matched']} 个目录索引全部找到，"
                        f"另有 {len(halos_lmdb['extra_numeric_indices'])} 个附加键。原版文件和标签均保留。", ''])
    if halo_release_equivalence and all(row['both_releases_byte_identical'] for row in halo_release_equivalence):
        report.extend([f'首版 ZIP 和十月版 TAR 的 {len(halo_release_equivalence)} 个 HaloS LMDB 均逐文件匹配 SHA-256。', ''])
    if halos_native.get('native_model_inference_executed'):
        report.extend([f"A11 使用首版归档中的 HaloS 权重、原始数据读取器和预计算特征，完成作者第 0 折留出集的 "
                        f"{halos_native['scored_rows']} 条 L-色氨酸配对推理。"
                        '完整 HaloS 和全量 ESIBank 评价均未完成。', ''])
    if halos := verified_halos_experiment():
        in_scope = halos['published_scope_labels']
        extra = halos['outside_published_scope_labels']
        fold0, = [row for row in halos['training_overlap_rows'] if row['scope'] == 'publisher_table_s9' and row['fold'] == 0]
        report.extend(['## A11 正文实验范围、标签及存档训练重叠', '',
            f"补表 S9 列出的 {halos['publisher_table_s9_verified_structures']} 个底物在本地目录中的结构逐一匹配。"
            f"对应 {sum(in_scope.values())} 条冻结记录，其中 {in_scope['1']} 条阳性和 {in_scope['0']} 条阴性。"
            f"另外 {sum(extra.values())} 条有实验标签的记录来自 {len(halos['outside_published_scope_short_names'])} 个补表之外的编号。"
            '两种范围单独登记，保留原来的冻结评测。', '',
            f"编号模型输入有 {halos['all_indexed_prediction_rows']} 行，标签列全为零。"
            f"其中 {halos['indexed_rows_without_experimental_label']} 行无独立实验标签，"
            '包括阳性的实验配对也可能在该输入表中为零。实验状态以 `experiment_label.csv` 为准。'
            f"共有 {len(halos['catalogue_alias_groups'])} 组编号共享同一结构索引，"
            f"其中 {sum(r['enzyme_rows_with_label_disagreement'] > 0 for r in halos['catalogue_alias_groups'])} 组存在标签差异。", '',
            f"在论文补表范围内，存档第 0 折训练表有 {fold0['exact_training_overlap']} 条序列和底物结构同时精确匹配的记录。"
            '重叠证据按折保存，标签差异不直接解释为实验错误。报告未用归档重叠推断其他版本权重的训练数据。'
            '逐条记录见 `halos_experiment_pair_crosswalk.csv`，按折统计见 `halos_experiment_archived_overlap.csv`。', ''])
        if primary := halos['main_article_count_crosscheck']:
            report.extend([f"作者机构主文已完成断点续传及 PDF 校验。补表范围内有 "
                f"{halos['published_substrates_without_positive_labels']} 个底物没有阳性配对，与正文一致。"
                f"正文所报 {primary['article_scope_summary']['finetune_reported_top_1_novel_percent']}% Top-1 指标"
                f"对应 {primary['article_scope_summary']['novel_subset_count']} 个新底物，不能套用到 624 或 664 条配对。"
                '本次未复跑该指标。', ''])
    if review := load(HALOS_REVIEW, {}):
        hub = review['hub_positive_subset']
        report.extend(['## A11 后续综述公开数据与原始标签核对', '',
            f"已下载并校验 Zenodo 的 {len(review['verified_downloads'])} 个文件，以及综述作者固定 Hub 版本的阳性配对表。"
            f"Zenodo 表内 {review['deposited_rows']} 条标签有 {review['review_rows_by_status'].get('agrees', 0)} 条"
            '与原始表按完整序列和立体化学结构核对一致。'
            f"其中 {review['review_rows_with_original_table_s9_pair']} 条对应论文补表 S9 的范围。", '',
            f"Hub 阳性表与项目原始表全部 {hub['original_positive_rows']} 条阳性逐项比对，"
            f"原始编号、完整序列、底物结构及标签均一致的有 {hub['exact_original_id_sequence_structure_label_matches']} 条。"
            '已保存两份行号交叉表。综述所列动力学值属于模型输出，原始实验标签和冻结评测输入保持原样。' +
            ('HaloS 原始 Drive 文件目录已下载并核对。' if recovered_halos_listing else 'HaloS 原始 Drive 文件目录仍未获取。') +
            '本轮无新增模型推理。见 `halos_review_data_receipt.json`。', ''])
    halos_keys = verified_halos_keys()
    if halos_keys:
        enzyme_comparison, substrate_comparison = halos_keys['same_offset_full_esibank_comparison']
        report.extend(['## 旧版 HaloS 特征键与 D04 目录隔离', '',
            f"从原版压缩包核验 5 个 LMDB 和 1 个 NPY。HaloS 的 {halos_keys['partitions_verified']} 张划分表覆盖 "
            f"{halos_keys['original_structure_rows']:,} 条原始记录，按四折累计 "
            f"{halos_keys['required_complex_input_covered']:,} 条均具备复合体模式所需的特征键。"
            f"其中测试划分累计 {halos_keys['test_rows_counting_each_fold']:,} 条。", '',
            f"旧版目录的 {enzyme_comparison['offsets_checked']} 个酶编号和 {substrate_comparison['offsets_checked']} 个底物编号"
            '与 D04 同位置的原始条目逐条对照，完全一致的条目数均为 0。'
            f"已定位的 {len(halos_keys['legacy_halos_checkpoint_configurations'])} 份权重配置均对应第 0 折。"
            '旧版特征键通过情况限于 HaloS，D04 正式全量评测仍缺匹配的结构和特征。'
            '本轮未新增模型推理。逐折记录见 `halos_original_split_key_coverage.csv`。', ''])
    (OUTPUT / 'final_completion_report.md').write_text('\n'.join(report), encoding='utf-8', newline='\n')
    print(json.dumps({'independent_manifests': len(records), 'inventory_rows_by_dataset': counts,
                      'resource_records': len(resources), 'resource_review_records': len(misses)}))


if __name__ == '__main__':
    main()
