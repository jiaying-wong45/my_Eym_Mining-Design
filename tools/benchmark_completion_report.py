"""Index completed runs and export the 24-dataset benchmark status workbook inputs."""

from collections import Counter, defaultdict
import json
from zipfile import ZipFile

from tools.benchmark_data_completion import (ARCHIVES, ASSAYS, AUDIT, DATASETS, EZ_DRIVE, EZ_URL,
    METHODS, OUTPUT, PAST, ROOT, digest, read_csv, relative, write_csv, write_json)


def confirmed(path, validated):
    name = path.relative_to(PAST).as_posix()
    if name in validated and validated[name] != digest(path):
        raise ValueError(f'Previously released report differs from verified artifact: {name}')
    return read_csv(path)


def completed_history():
    validation = json.loads((PAST / 'final_validation.json').read_text(encoding='utf-8'))['files']
    results = []
    for directory, regular in [('', 'retrospective/frozen'), ('fixed_a02/open_frozen_v2', 'retrospective/frozen'),
                               ('fixed_a03_li', 'retrospective/fixed'), ('fixed_a03_li/open_frozen_v2', 'retrospective/frozen')]:
        encoding = {'R0': 'R0-Fixed', 'R0_frozen': 'R0-Fixed', 'R0_archived_scope_intersection': 'R0-Fixed',
                    'R0_Rhea_UniProt_NCBI_linked': 'R0-Fixed', 'R0_UniProt_EC_Rhea': 'R0-Fixed',
                    'R1': 'R1', 'R1_curated_strict': 'R1', 'R1_curated': 'R1', 'R1_strict': 'R1',
                    'R2a': 'R2', 'R2b': 'R3', 'R3': 'R4', 'R3_threshold': 'R4', 'R3_score': 'R4',
                    'R3_full_ranked_roster': 'R4', 'R3_threshold_0.5': 'R4',
                    'Full': 'R7'}
        for name in ('experimental_hit_rate', 'recall_at_k', 'precision_at_k', 'mrr_results'):
            path = PAST / directory / f'{name}.csv'
            file_hash = digest(path)
            for row in confirmed(path, validation):
                dataset, legacy = row.get('dataset_id'), row.get('method')
                if not dataset and row.get('mode') == 'open':
                    known = {'30680': ('A00', 'cellobiose_hydrolysis'), '58149': ('A01', 'ethyl_acetate_hydrolysis')}
                    if row.get('rhea') in known:
                        dataset, assay = known[row['rhea']]
                        row = {**row, 'dataset_id': dataset, 'assay_id': assay}
                method = encoding.get(legacy)
                if not method or dataset not in {'A00', 'A01', 'A02', 'A03'}:
                    continue
                # R2 was a merged sequence/family result. Only component-level results get R2 or R3.
                # An unavailable rank is preserved separately from execution of the method itself.
                results.append({**row, 'method': method, 'legacy_method': legacy, 'prior_metric_table': name,
                    'view': regular, 'execution_status': 'reused_verified_result', 'evidence': relative(path),
                    'evidence_sha256': file_hash})
    for name in ('quantitative_topk', 'quantitative_correlations'):
        path = PAST / 'fixed_b01_ppest' / f'{name}.csv'
        file_hash = digest(path)
        for row in confirmed(path, validation):
            method = {'R2a': 'R2', 'R2b': 'R3', 'R3': 'R4', 'R3_raw': 'R4'}.get(row['method'])
            if method:
                results.append({**row, 'dataset_id': 'B01', 'mode': 'fixed_author_quantitative_panel',
                    'method': method, 'legacy_method': row['method'], 'prior_metric_table': name,
                    'execution_status': 'reused_verified_result', 'evidence': relative(path), 'evidence_sha256': file_hash})
    return results


def assets():
    prior = json.loads((ROOT / 'results/p0_public_benchmarks/archive_verification.json').read_text(encoding='utf-8'))
    native = {r['dataset_id']: r for r in read_csv(AUDIT / 'dataset_manifest.csv')}
    archive_sha = digest(ASSAYS)
    download_rows = []
    for dataset in DATASETS:
        if dataset in native:
            original = native[dataset]
            download_rows.append({'dataset_id': dataset, 'resource': original['name'], 'status': 'verified_source_archive',
                                  'local_path': relative(ASSAYS), 'members': original['files'], 'sha256': archive_sha,
                                  'official_link': original['source'], 'verification': 'verified prior snapshot and full SHA-256'})
        elif dataset == 'D01':
            for entry in prior[dataset]['files']:
                path = ARCHIVES / 'ReactZyme' / entry['filename']
                ok = path.is_file() and path.stat().st_size == entry['expected_bytes'] and digest(path, 'md5') == entry['publisher_md5']
                download_rows.append({'dataset_id': dataset, 'resource': entry['filename'], 'status': 'publisher_verified' if ok else 'unverified',
                    'local_path': relative(path), 'expected_bytes': entry['expected_bytes'], 'publisher_md5': entry['publisher_md5'],
                    'sha256': entry['sha256'] if ok else '', 'official_link': entry['source']})
        else:
            entry = prior['D02_D03' if dataset in {'D02', 'D03'} else dataset]
            path = ARCHIVES / entry['filename']
            ok = path.is_file() and path.stat().st_size == entry['bytes'] and digest(path) == entry['sha256']
            download_rows.append({'dataset_id': dataset, 'resource': entry['filename'],
                'members': entry.get('verified_csv_members') or entry.get('verified_zip_members'),
                'status': 'verified_prior_archive' if ok else 'unavailable', 'expected_bytes': entry['bytes'],
                'local_path': relative(path), 'sha256': entry['sha256'] if ok else '', 'official_link': entry['source']})
    model_dir = ARCHIVES / 'EZSpecificity'
    meta = json.loads((model_dir / 'zenodo-17981381.json').read_text(encoding='utf-8'))
    ez_rows = []
    for entry in meta['files']:
        filename = entry['key']
        path = model_dir / filename
        expected_md5 = entry['checksum'].split(':')[1]
        ok = path.is_file() and path.stat().st_size == entry['size'] and digest(path, 'md5') == expected_md5
        partial = model_dir / 'ranges' / filename
        bytes_on_disk = path.stat().st_size if ok else sum(block.stat().st_size for block in partial.glob('*.block'))
        row = {'dataset_id': 'D04', 'resource': filename, 'status': 'publisher_verified' if ok else 'download_incomplete',
            'local_path': relative(path if ok else partial), 'bytes_local': bytes_on_disk, 'expected_bytes': entry['size'],
            'publisher_md5': expected_md5, 'sha256': digest(path) if ok else '', 'official_link': entry['links']['self'],
            'attempts': 'verified local copies first; resumable HTTP byte-range and complete-file MD5',
            'limitation': '' if ok else 'range transfers incomplete; final MD5 and payload availability pending'}
        if filename in {'data.zip', 'saved_model.zip'}:
            row['other_official_source'] = 'https://doi.org/10.5281/zenodo.17861036 (same expected MD5)'
        if ok:
            with ZipFile(path) as archive:
                if damaged := archive.testzip():
                    raise ValueError(f'Publisher archive contains an unreadable ZIP entry: {filename}/{damaged}')
                row['members'] = len(archive.infolist())
                row['verification'] = 'publisher MD5 and ZIP entry CRC checks'
                write_json(OUTPUT / ('ezspecificity_' + path.stem + '_members.json'),
                    [{'member': item.filename, 'bytes': item.file_size, 'zip_crc32': f'{item.CRC:08x}'}
                     for item in archive.infolist()])
        ez_rows.append(row)
    source_drive = 'https://drive.google.com/file/d/1plXDdyUssH1W5UcZpALAVYY2U3IoCuRT/view'
    ez_rows.extend([{'dataset_id': 'D04', 'resource': '2023_brenda.tar.gz author structure archive', 'status': 'blocked',
        'official_link': source_drive, 'other_official_source': EZ_DRIVE, 'attempts': 'official listing and both Google Drive payload endpoints',
        'limitation': 'Google Drive payload probe timed out; no verified archive or authoritative byte count locally'},
        {'dataset_id': 'D04', 'resource': 'Complete original split model feature stores', 'status': 'blocked',
        'official_link': EZ_DRIVE, 'other_official_source': EZ_URL,
        'limitation': 'no full validated split-specific structure, ESM and GROVER caches; toy assets have distinct scope'}])
    probes = model_dir / 'esibank_drive_asset_probes.json'
    if probes.is_file():
        for probe in json.loads(probes.read_bytes()):
            ez_rows.append({'dataset_id': 'D04', 'resource': probe['resource'], 'status': 'blocked',
                'official_link': probe['official_link'], 'expected_bytes': probe['expected_bytes'],
                'other_official_source': EZ_DRIVE, 'attempts': 'author folder metadata and HTTP byte-range probe',
                'limitation': probe['failure'] or 'full file not verified'})
    openadmet = ARCHIVES / 'OpenADMET/inhibition.tsv'
    download_rows.append({'dataset_id': 'A15', 'resource': 'inhibition.tsv (structure crosswalk only)',
        'status': 'publisher_verified', 'local_path': relative(openadmet), 'sha256': digest(openadmet),
        'official_link': 'https://zenodo.org/records/21450795', 'verification': 'publisher MD5 and exact compound batch key'})
    ired = ARCHIVES / 'A13/mendeley_protein_files.json'
    if ired.is_file():
        entries = {row['filename']: row['content_details'] for row in json.loads(ired.read_bytes())}
        publication = entries['IRED_sequences_cavities.csv']
        with ZipFile(ASSAYS) as archive:
            from hashlib import sha256

            member = 'A13_IRED_RedAm/mendeley_v2/IRED_sequences_cavities.csv'
            actual = sha256(archive.read(member)).hexdigest()
        if actual != publication['sha256_hash']:
            raise ValueError('Archived IRED sequence table disagrees with the author release')
        download_rows.append({'dataset_id': 'A13', 'resource': 'IRED_sequences_cavities.csv',
            'status': 'publisher_verified', 'official_link': 'https://doi.org/10.17632/jn4sfsrz8x.2',
            'local_path': relative(ASSAYS) + '#' + member, 'expected_bytes': publication['size'],
            'sha256': actual, 'verification': 'author v2 sequence directory content SHA-256; no separate FASTA listed'})
    write_csv(OUTPUT / 'dataset_download_manifest.csv', [*download_rows, *ez_rows])
    return ez_rows


def readiness(metrics, coverage):
    with ZipFile(ASSAYS) as archive:
        member, = (name for name in archive.namelist() if name.endswith('/huang2015_screening.local.json'))
        huang = json.loads(archive.read(member))
    a02_cells = {row['id']: row['source_cell'] for row in huang['queries']}
    seen = defaultdict(set)
    for row in metrics:
        dataset = row['dataset_id']
        assay = str(row.get('assay_id') or row.get('rhea'))
        if dataset == 'A02':
            assay = a02_cells.get(assay, assay)
        elif dataset == 'A03' and row.get('rhea'):
            assay = str(row['rhea'])
        elif dataset in {'A01', 'B01'}:
            assay = assay.casefold().removesuffix('_hydrolysis').replace('_', ' ')
        seen[dataset, row['method']].add(assay)
    activities = {r['dataset_id']: r for r in coverage}
    matrix = []
    for dataset in DATASETS:
        row = activities[dataset]
        for method in METHODS:
            count = len(seen[dataset, method])
            if count:
                state, reason = 'partial', 'Only assays with explicit result and scope receipts were counted.'
            elif dataset == 'B02':
                state, reason = 'not_applicable', 'Shared A05/A06 raw assay source; no additional independent panel in this workbook.'
            elif dataset == 'D04' and method != 'EZSpecificity':
                state, reason = 'not_applicable', 'Original ESIBank protocol evaluates enzyme–substrate pairs; open reaction retrieval is a different experiment.'
            elif method == 'EZSpecificity':
                state, reason = 'blocked', 'Author inference environment and verified corresponding ESM, GROVER, complex and pair features are required.'
            elif method == 'R5':
                state, reason = 'blocked', 'Applicable native checkpoint and complete structure/feature preparation are not validated for this evaluation.'
            elif method == 'R6':
                state, reason = 'blocked', 'An exact native release and independently validated evaluation inputs are needed.'
            elif method == 'R0':
                state, reason = 'blocked', 'The original pre-fix query/runtime snapshot has not been independently replayed for this scope.'
            elif dataset == 'D01' and method == 'R1':
                state, reason = 'blocked', 'No approved released split pair matched the same complete directed reaction structure; author representation can omit molecules.'
            elif method in {'R1', 'R4'} and not int(row['reaction_after']) and not dataset.startswith('D'):
                state, reason = 'blocked', 'No quality-checked directed reaction for this source assay.'
            elif method in {'R2', 'R3'}:
                state, reason = 'blocked', 'Exact independent reference or relevant family profile not verified for this panel.'
            elif method == 'R7':
                state, reason = 'blocked', 'The input channels and combined output were not verified on the same assay and frozen scope.'
            else:
                state, reason = 'ready', 'Native method not yet executed for this scope; see per-assay input and leakage audit.'
            matrix.append({'dataset_id': dataset, 'method': method, 'status': state,
                'assays_with_recorded_results': count, 'reason': reason})
    return matrix


def report():
    coverage = read_csv(OUTPUT / 'data_coverage_before_after.csv')
    actual = read_csv(OUTPUT / 'drfp_actual_metrics.csv')
    annotation = read_csv(OUTPUT / 'annotation_actual_metrics.csv')
    public = read_csv(OUTPUT / 'public_drfp_metrics.csv')
    historic = completed_history()
    metrics = [*actual, *annotation, *public, *historic]
    write_csv(OUTPUT / 'retrieval_benchmark_results.csv', metrics)
    ez_rows = assets()
    matrix = readiness(metrics, coverage)
    write_csv(OUTPUT / 'benchmark_readiness_matrix.csv', matrix)
    tasks = read_csv(OUTPUT / 'assay_coverage.csv')
    per_target = defaultdict(set)
    for r in metrics:
        per_target[r['dataset_id'], str(r.get('source_assay_id') or r['assay_id'])].add(r['method'])
    task_rows = []
    baselines = {(row['dataset_id'], row['method']): row for row in matrix}
    for task in tasks:
        ds, assay = task['dataset_id'], task['assay_id']
        for method in METHODS:
            base = baselines[ds, method]
            ready = method in {'R1', 'R4'} and int(task.get('reaction_after', 0)) > 0
            status = 'completed' if method in per_target[ds, assay] else 'ready' if ready else 'blocked' if base['status'] == 'partial' else base['status']
            task_rows.append({'dataset_id': ds, 'assay_id': assay, 'method': method, 'status': status,
                'observations': task['observations'], 'reason': 'verified run within recorded scope' if status == 'completed'
                else 'no verified corresponding run for this assay' if base['status'] == 'partial' or ready else base['reason']})
    write_csv(OUTPUT / 'assay_method_readiness.csv', task_rows)
    write_csv(OUTPUT / 'model_inference_manifest.csv', [
        {'model': 'EZSpecificity', 'dataset': 'D04', 'state': 'blocked', 'author_release': EZ_URL,
         'asset_status': '; '.join(f"{r['resource']}={r['status']}" for r in ez_rows),
         'native_environment': 'Ubuntu 22.04; Python 3.10.12; CUDA 12.1; PyTorch-Geometric CUDA ops',
         'dependency_contract': 'author split tables, structure/complex graph, ESM and GROVER, native weights and config',
         'runtime_probe': 'CCI SSH timed out; local Windows has no installed WSL Linux distribution',
         'prediction_executed': False},
        {'model': 'EzHit', 'dataset': 'A00/A01/A02/A03/B01 where recorded', 'state': 'reused_verified_historical_runs',
         'author_release': 'https://github.com/ld139/EzHit', 'asset_status': 'five distinct native checkpoints in original receipts',
         'dependency_contract': 'retain original scope, targets, checkpoint versions and exposure audit',
         'prediction_executed': False, 'evidence': 'results/phase3_ablation_final/scope_and_inputs.json; native prior receipts'},
        {'model': 'EnzymeCAGE', 'dataset': 'D02/D03', 'state': 'blocked', 'prediction_executed': False,
         'dependency_contract': 'original checkpoint and native feature inputs; DRFP is recorded separately as R1'},
        {'model': 'RIVER', 'dataset': '24 datasets', 'state': 'blocked', 'prediction_executed': False,
         'dependency_contract': 'verified release and compatible inputs'}])
    display = {'partial': 'Partial', 'completed': 'Completed', 'ready': 'Pending', 'blocked': 'Blocked', 'not_applicable': 'N/A'}
    grid = [[method, *(display[baselines[ds, method]['status']] + (f" ({baselines[ds, method]['assays_with_recorded_results']})"
              if baselines[ds, method]['status'] == 'partial' else '') for ds in DATASETS)] for method in METHODS[:-1]]

    def worksheet(name, rows):
        headers = list(dict.fromkeys(key for row in rows for key in row))
        measured = {'k', 'eligible_positives', 'recall', 'precision_at_k', 'reciprocal_rank', 'wall_seconds',
            'assays_with_recorded_results', 'positives_known', 'positives_in_scope', 'positive_hits', 'observations',
            'candidates', 'search_space_recall', 'mrr_conservative_ties', 'median_author_mean_maxv', 'members',
            'expected_bytes', 'bytes_local', 'sequence_before', 'sequence_after', 'substrate_before', 'substrate_after',
            'product_before', 'product_after', 'reaction_before', 'reaction_after', 'detected', 'not_detected',
            'unmeasured', 'ambiguous', 'invalid'}

        def cell(row, key):
            value = row.get(key)
            return (int(value) if str(value).isdecimal() else float(value)) if key in measured and value not in (None, '') else (value or '')

        return {'name': name, 'headers': headers, 'rows': [[cell(row, key) for key in headers] for row in rows]}

    overview_metrics = [{key: row.get(key, '') for key in ('dataset_id', 'assay_id', 'method', 'mode', 'view', 'split', 'k',
        'candidates', 'positive_hits', 'positives_known', 'positives_in_scope', 'search_space_recall', 'mrr_conservative_ties',
        'wall_seconds', 'execution_status', 'evidence')} for row in [*actual, *annotation, *public]]
    historical_view = [{key: row.get(key, '') for key in ('dataset_id', 'assay_id', 'method', 'legacy_method',
        'view', 'scope', 'mode', 'prior_metric_table', 'k', 'eligible_positives', 'candidates', 'recall', 'precision_at_k',
        'reciprocal_rank', 'median_author_mean_maxv', 'evidence')} for row in historic]
    write_json(OUTPUT / 'workbook_input.json', [dict(name='Comparison', headers=['Method', *DATASETS], rows=grid),
        worksheet('Coverage', coverage), worksheet('New Runs', overview_metrics), worksheet('Reused Results', historical_view),
        worksheet('Status Reasons', matrix),
        worksheet('Public Model Assets', ez_rows), worksheet('EZSpecificity', [r for r in matrix if r['method'] == 'EZSpecificity'])])
    status_count = Counter(r['status'] for r in matrix if r['method'] != 'EZSpecificity')
    actual_tasks = len({(r['dataset_id'], r['assay_id'], r.get('split')) for r in [*actual, *public]})
    totals = {field: sum(int(r[field]) for r in coverage) for field in coverage[0] if field != 'dataset_id'}
    a01 = [r for r in actual if r['assay_id'] == 'Ethyl acetate' and r['k'] == '10' and r['view'] == 'retrospective_annotations']
    b04 = Counter()
    for row in read_csv(OUTPUT / 'unresolved_reactions.csv'):
        if row['dataset_id'] == 'B04':
            b04[row['reason']] += int(row['assay_rows'])
    text = ['# 24 组测试数据补齐及检索实验', '',
        f"本轮处理 {totals['observations']:,} 条 A/B 原始观察记录，另保留 D01–D04 的作者数据及原始划分。"
        f"基于可复查证据，新执行了 {actual_tasks} 个反应／划分单元的 DRFP 检索，另完成 {len(annotation)} 个冻结范围内的精确注释检索。九种方法覆盖的 216 个组合中，"
        f"{status_count['partial']} 个已有部分结果，{status_count['ready']} 个待运行，{status_count['blocked']} 个受阻，"
        f"{status_count['not_applicable']} 个与原评价协议不适用。", '',
        '| 按观察记录计数 | 补齐前 | 补齐后 |', '| --- | ---: | ---: |']
    for field, title in [('sequence', '实验蛋白序列'), ('substrate', '可解析底物结构'),
                         ('product', '可解析产物结构'), ('reaction', '有来源的完整反应')]:
        text.append(f"| {title} | {totals[field + '_before']:,} | {totals[field + '_after']:,} |")
    text.extend(['', '补齐前的完整反应列记录既有反应字符串数，补齐后要求两侧可解析、反应物与产物变化、元素和电荷守恒。'
        '原样记录仍可在标准化实验表中回查。来源未确认的产物和构建体留空。A13 双底物通过作者编号分别匹配。'
        'A15 只从同批次化合物表导入结构，保留浓度耗减端点。B02 对应 A05/A06 的共同原始实验，未重复计数。', '',
        f"B04 的原始反应记录保留。其中 {b04['element_or_charge_imbalance']} 条元素或电荷不守恒，"
        f"{b04['unchanged_reactants_and_products']} 条反应前后相同，{b04['rdkit_parse_failed']} 条结构无法解析。", '',
        '## 实际运行和证据', '',
        '- 纤维二糖维持 *Cellulomonas fimi* 的 3,760 条序列视图。A01 主实验候选范围为 18,050 条。'
        '历史乙酸乙酯的 8 个精确阳性在这套冻结库外，历史召回为不可评价。A01 本轮逐底物另外使用原始完整 S3 面板。',
        '- D02/D03 使用作者 Rhea 时间快照或官方固定配对，分别运行 1 和 4 个反应。'
        '其 DRFP 分数与 EnzymeCAGE 原版模型成绩分开。D01 核对了三个作者划分，检索范围内未确认可连到完整方向结构的测试配对。',
        '- 严格敏感性分析剔除完全相同的反应或同篇试验来源，学术历史和未核实的来源分别标记。'
        '全库指标只在已知阳性存在于范围内时计算。没有实测活动的蛋白未用来构造阴性。',
        '- 既有 EzHit 的训练暴露、序列同源和反应重叠输入见 `../phase3_ablation_final/testset_audit/` 与各固定面板的原有回执。'
        '本轮新增的是既有实验的结构与反应映射，未增加训练样本。尚需对补齐后新增可用任务做独立模型暴露审计。', '',
        '## EZSpecificity', '',
        '57 张原始数据及划分表保留。资源表逐条保存官方大小、校验状态、下载链接和剩余依赖。'
        '本轮 EZSpecificity 推理未执行，D04 原版成绩为空。远端 CCI SSH 超时，本机 WSL 没有安装 Linux 发行版。', '',
        '## 序列补齐核验', '',
        'CATNIP 的主表提供来源和部分数据库编号。CYPstrate 与 OpenADMET 主要提供同工酶信息。'
        '这些信息尚不能确认实际实验序列。IRED 作者 v2 序列目录目前提供 CSV 和 README，'
        '已核验的实验记录中仍有 10 个编号无法精确匹配。B03/B04 原始序列、突变和构建体字段随记录保留。', '',
        '## 复现', '',
        '需要本地测试集原始压缩包、前次标签审计、冻结蛋白库和 Rhea 索引。'
        '对应 SHA-256 可在 `data_standardization_receipt.json`、`drfp_actual_run.json` 及公开资源清单核对。', '',
        '```powershell',
        '.venv-agent/Scripts/python.exe -m tools.benchmark_completion_download',
        '.venv-agent/Scripts/python.exe -m tools.benchmark_data_completion',
        '.venv-agent/Scripts/python.exe -m tools.benchmark_completion_retrieval',
        'data/tools/compatibility_env/Scripts/python.exe -m tools.benchmark_completion_public',
        '.venv-agent/Scripts/python.exe -m tools.benchmark_completion_report',
        'node tools/build_benchmark_completion_workbook.mjs results/benchmark_data_completion',
        '```', '', '工作簿步骤使用带 `@oai/artifact-tool` 的 Node 环境。', ''])
    if a01:
        text.extend(['乙酸乙酯原始完整 S3 面板的 Top-10 范围核对见 `drfp_actual_metrics.csv`。', ''])
    (OUTPUT / 'completion_report.md').write_text('\n'.join(text), encoding='utf-8', newline='\n')
    print(json.dumps({'actual_assay_split_units': actual_tasks, 'statuses': dict(status_count),
                      'historical_metric_rows': len(historic), 'totals': totals}))


if __name__ == '__main__':
    report()
