"""Merge aligned A/B supplement rows into a new file, without modifying the snapshot."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from . import MODELS

KEY = ['dataset_id','subtask','sample_id']
IDENTITY = ['sequence_hash','label_binary','label_continuous','group']


def merge(base, batch):
    """Incoming data must use the same frozen schema, model versions and local group IDs."""
    base = base.set_index(KEY,verify_integrity=True).copy()
    batch = batch.set_index(KEY,verify_integrity=True)
    if not batch.index.isin(base.index).all():
        raise ValueError('Batch includes samples outside the frozen assay')
    old = base.loc[batch.index]
    pd.testing.assert_frame_equal(old[IDENTITY],batch[IDENTITY],check_dtype=False,check_exact=True)
    for model in MODELS:
        if model not in batch:
            continue
        for field in [model, model+'_source']:
            if field not in batch:
                raise ValueError(f'Missing {field}')
        score = batch[model].dropna()
        source = batch.loc[score.index,model+'_source']
        if not np.isfinite(score).all() or source.fillna('').str.strip().isin(['','missing']).any():
            raise ValueError(f'Invalid score or provenance for {model}')
        earlier = old.loc[score.index,model]
        if (earlier.notna() & earlier.ne(score)).any():
            raise ValueError(f'Conflicting {model} scores require adjudication')
        new = earlier[earlier.isna()].index
        if len(new):
            base.loc[new,model] = score.loc[new]
            base.loc[new,model+'_source'] = source.loc[new]
    return base.reset_index()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ['base','batch','output']:
        parser.add_argument(arg,type=Path)
    args=parser.parse_args()
    inputs=[pd.read_csv(path,float_precision='round_trip') for path in (args.base,args.batch)]
    result=merge(*inputs)
    result.to_csv(args.output,index=False,mode='x')
