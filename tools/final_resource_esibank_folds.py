"""Recover the four author-published EZSpecificity random-fold checkpoints."""

from hashlib import sha256
from io import BytesIO
import json
from tempfile import TemporaryDirectory
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

import torch

from tools.final_resource_esibank_demo import (ARCHIVES, CONFIG, OUTPUT, ROOT, SOURCE_CHECKS, digest, record,
    write_json)
from tools.final_resource_esibank_native import original_model_loader, verify_archives


SOURCE = SOURCE_CHECKS / 'esibank_zenodo_17129896'
OUT = OUTPUT / 'model_inputs/D04/archived_random_fold_models'
RECEIPT = OUTPUT / 'esibank_archived_random_fold_weights.json'
SPLITS = OUTPUT / 'esibank_split_integrity_receipt.json'
CHECKPOINTS = ('best-checkpoint.ckpt', *(f'best-checkpoint-v{i}.ckpt' for i in range(1, 5)))


def published_inputs():
    verify_archives()
    status = json.loads((SOURCE / 'status.json').read_bytes())
    source = SOURCE / 'enzyme_specificity_public.zip'
    if (status['status'] != 'publisher_verified' or status['expected_bytes'] != source.stat().st_size
            or not status['zip_member_crc_verified'] or digest(source) != status['sha256']):
        raise ValueError('The September author release failed its archive verification')
    split = json.loads(SPLITS.read_bytes())
    table = ROOT / split['source_archive']
    if digest(table) != split['source_archive_sha256']:
        raise ValueError('The official ESIBank partition archive has changed')
    return source, status, table, split


def verified_member(bundle, member, target):
    info = bundle.getinfo(member)
    data = bundle.read(info)  # ZipFile verifies the original member CRC.
    if target.exists():
        if target.stat().st_size != info.file_size or digest(target) != sha256(data).hexdigest():
            raise ValueError(f'Existing restored checkpoint or configuration differs: {target}')
    else:
        target.parent.mkdir(parents=True, exist_ok=True)
        part = target.with_suffix('.part')
        part.write_bytes(data)
        part.replace(target)
    return data, {'member': member, 'crc32': f'{info.CRC:08x}', **record(target)}


def inspect_checkpoint(model, checkpoint):
    data = torch.load(BytesIO(checkpoint), map_location='cpu', weights_only=True)
    tensors = data['state_dict']
    model.load_state_dict(tensors, strict=True)
    loaded = model.state_dict()
    if any(not torch.equal(value, tensors[name]) or not torch.isfinite(value).all()
           for name, value in loaded.items()):
        raise ValueError('Strict loading did not preserve the original finite checkpoint values')
    return len(loaded), data.get('epoch'), data.get('global_step')


def main():
    torch.set_num_threads(1)
    source, status, table, split = published_inputs()
    folds = []
    with TemporaryDirectory(prefix='ezspecificity_folds_') as temp, ZipFile(source) as archive, \
            ZipFile(table) as official_split, ZipFile(ARCHIVES / 'saved_model.zip') as current:
        model_class, load_config = original_model_loader(Path(temp))
        current_release = {PurePosixPath(name).name: sha256(current.read(name)).hexdigest()
                           for name in current.namelist() if name.endswith(('.ckpt', '.yml'))}
        for fold in range(4):
            title = f'complete-full-random-all-{fold}-complex'
            base = f'enzyme_specificity_public/saved_model/{title}/run_0/'
            target = OUT / f'fold_{fold}'
            config_path = target / f'{title}.yml'
            _, config_receipt = verified_member(archive, f'{base}{title}.yml', config_path)
            cfg = load_config(str(config_path))
            member_names = {}
            for label, filename in (('train', 'training'), ('val', 'val'), ('test', 'testing')):
                path = cfg.data[f'{label}_data_path'][0]
                expected = f'data/brenda/final_data/random_split/{filename}_datas_{fold}.csv'
                if path != f'{cfg.root_dir.rstrip("/")}/{expected}':
                    raise ValueError(f'Archived model points at a different BRENDA partition: {path}')
                member = f'esisplit_random_{filename}_datas_{fold}.csv'
                member_names[label] = {'author_config_path': expected, 'mirrored_partition_member': member,
                                       'partition_zip_crc32': f'{official_split.getinfo(member).CRC:08x}'}
            model = model_class(cfg).eval().cpu()
            checkpoints = []
            for name in CHECKPOINTS:
                data, item = verified_member(archive, f'{base}models/{name}', target / 'models' / name)
                count, epoch, step = inspect_checkpoint(model, data)
                item.update(tensors_loaded=count, bitwise_values_verified=count, epoch=epoch, global_step=step,
                            author_main_testing_selects=name == 'best-checkpoint.ckpt')
                checkpoints.append(item)
            if fold == 0:
                zero_matches = all(item['sha256'] == current_release[PurePosixPath(item['member']).name]
                                   for item in [config_receipt, *checkpoints])
                if not zero_matches or PurePosixPath(CONFIG).name != config_path.name:
                    raise ValueError('The archived fold 0 differs from the current verified demo release')
            folds.append({'fold': fold, 'config': config_receipt, 'checkpoints': checkpoints,
                          'brenda_random_partitions': member_names, 'representer': cfg.data.representer,
                          'target_dataset': 'D04 ESIBank BRENDA', 'configured_dataset_groups': len(cfg.data.test_data_path),
                          'inference_executed': False})
            print(f'Random fold {fold}: five checkpoints strictly loaded, with the original partition mapping.', flush=True)
    receipt = {'source_record': 'https://zenodo.org/records/17129896', 'source_archive': source.relative_to(ROOT).as_posix(),
               'source_archive_sha256': status['sha256'], 'source_publisher_md5': status['publisher_md5'],
               'partition_archive_sha256': split['source_archive_sha256'], 'folds': folds,
               'fold_0_identical_to_verified_demo_release': zero_matches,
               'source_checkpoint_count': sum(len(fold['checkpoints']) for fold in folds),
               'additional_checkpoints_relative_to_demo_release': len(folds[1:]) * len(CHECKPOINTS),
               'formal_benchmark_evaluation_executed': False,
               'scope': 'Archived official random split only. Author main_testing skips versioned checkpoints.'}
    write_json(RECEIPT, receipt)


if __name__ == '__main__':
    main()
