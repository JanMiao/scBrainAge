"""One-time, user-authorized reference migration with pre-replacement equivalence checks."""
from pathlib import Path
import json
import os
import pickle
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

from scbrainage.constants import CANONICAL_CELL_TYPES
from scbrainage.correction import correct_batch
from scbrainage.prediction import predict_age
from scbrainage.training import train_models

ROOT = Path(__file__).resolve().parents[1]
MAPPING = {'Pineda2021': 'Pineda2024', 'Wamsley2023': 'Wamsley2024'}


def rename(value):
    prefix, sep, rest = value.partition('_')
    return MAPPING.get(prefix, prefix) + sep + rest


def main():
    path = ROOT / 'models/training_reference.pkl'
    with path.open('rb') as f:
        old = pickle.load(f)
    meta = old['metadata']
    assert all(k in set(meta.Dataset) for k in MAPPING), 'Expected old dataset labels absent; do not rerun.'
    assert (meta.SampleID.str.split('_').str[0] == meta.Dataset).all()
    new = dict(old)
    newmeta = meta.copy(deep=True)
    newmeta['Dataset'] = meta.Dataset.replace(MAPPING)
    for column in ('SampleID', 'DonorID'):
        assert meta[column].map(lambda x: isinstance(x, str)).all()
        newmeta[column] = meta[column].map(rename)
        assert meta[column].nunique() == newmeta[column].nunique(), 'ID collision'
    assert newmeta.SampleID.is_unique
    assert (newmeta.SampleID.str.split('_').str[0] == newmeta.Dataset).all()
    assert_frame_equal(meta.drop(columns=['Dataset', 'SampleID', 'DonorID']),
                       newmeta.drop(columns=['Dataset', 'SampleID', 'DonorID']), check_exact=True)
    new['metadata'] = newmeta
    report = {'confirmed_mapping': MAPPING, 'evidence_source': 'Explicit user confirmation in this conversation',
              'reference_level': 'Not applicable: exact identifier replacement; no categorical reference changed',
              'metadata_changed_counts': {}, 'cell_types': {}, 'checks': {}}
    for col in ('Dataset', 'SampleID', 'DonorID'):
        report['metadata_changed_counts'][col] = int((meta[col] != newmeta[col]).sum())
    for ct in CANONICAL_CELL_TYPES:
        entry = old[ct]
        ids = pd.Index([rename(x) for x in entry['SampleID']], name='SampleID')
        assert ids.is_unique and ids.isin(newmeta.SampleID).all()
        frame = pd.DataFrame(entry['X'], index=ids, columns=old['gene_name'])
        assert np.array_equal(frame.to_numpy(), entry['X'], equal_nan=True)
        assert np.array_equal(frame.columns.to_numpy(), old['gene_name'])
        new[ct] = frame
        report['cell_types'][ct] = {'shape': list(frame.shape), 'dtype': str(entry['X'].dtype),
          'changed_ids': int(sum(a != b for a, b in zip(entry['SampleID'], ids)))}
    staging = path.with_suffix('.migration.tmp')
    try:
        with staging.open('wb') as f:
            pickle.dump(new, f, protocol=pickle.HIGHEST_PROTOCOL)
        with staging.open('rb') as f:
            reread = pickle.load(f)
        assert set(old) == set(reread)
        assert np.array_equal(old['gene_name'], reread['gene_name'])
        assert_frame_equal(newmeta, reread['metadata'], check_exact=True)
        for ct in CANONICAL_CELL_TYPES:
            assert_frame_equal(new[ct], reread[ct], check_exact=True)
        report['checks']['full_roundtrip_values_ids_genes_metadata'] = 'PASS'
        # Actual reference profiles: two from each affected dataset plus two other profiles per type.
        values, rows = [], []
        for ct in CANONICAL_CELL_TYPES:
            e = old[ct]
            prefixes = np.array([x.partition('_')[0] for x in e['SampleID']])
            chosen = np.concatenate([np.flatnonzero(prefixes == k)[:2] for k in MAPPING] +
                                    [np.flatnonzero(~np.isin(prefixes, list(MAPPING)))[:2]])
            values.extend(e['X'][chosen])
            for i in chosen:
                m = meta.set_index('SampleID').loc[e['SampleID'][i]]
                rows.append({'SampleID': f'validation_{len(rows)}', 'cell_type': ct,
                             'Age': m.Age, 'BrainDivision': m.BrainDivision})
        pb = ad.AnnData(X=np.array(values), obs=pd.DataFrame(rows, index=[f'v{i}' for i in range(len(rows))]),
                        var=pd.DataFrame(index=old['gene_name']))
        a, ao, asum = correct_batch(pb, reference_path=path, region_column='BrainDivision', age_column='Age')
        b, bo, bsum = correct_batch(pb, reference_path=staging, region_column='BrainDivision', age_column='Age')
        assert np.array_equal(a.X, b.X, equal_nan=True)
        assert_frame_equal(ao, bo, check_exact=True)
        assert_frame_equal(asum, bsum, check_exact=True)
        kwargs = dict(age_model_path=ROOT/'models/EN_logCPM.pkl', loess_model_path=ROOT/'models/EN_loess.pkl', age_column='Age')
        pa, ma = predict_age(a, **kwargs)
        pbpred, mb = predict_age(b, **kwargs)
        assert_frame_equal(pa, pbpred, check_exact=True)
        assert_frame_equal(ma, mb, check_exact=True)
        report['checks']['actual_profiles_batch_correction_and_age_prediction'] = {'status': 'PASS exact equality', 'n_profiles': len(rows)}
        # Small actual-data training regression: same 32 genes, 24 profiles per type, three donor-group folds.
        with tempfile.TemporaryDirectory(prefix='scbrainage-validation-') as td:
            td = Path(td)
            small_old = {'gene_name': old['gene_name'][:32], 'metadata': meta}
            small_new = {'gene_name': old['gene_name'][:32], 'metadata': newmeta}
            for ct in CANONICAL_CELL_TYPES:
                e = old[ct]
                prefixes = np.array([x.partition('_')[0] for x in e['SampleID']])
                chosen = np.concatenate([np.flatnonzero(prefixes == k)[:8] for k in MAPPING] +
                                        [np.flatnonzero(~np.isin(prefixes, list(MAPPING)))[:8]])
                small_old[ct] = {'X': e['X'][chosen, :32], 'SampleID': e['SampleID'][chosen]}
                small_new[ct] = new[ct].iloc[chosen, :32]
                # Exercise label-based alignment, independently of stored column order.
                small_new[ct] = small_new[ct].iloc[:, ::-1]
            for label, payload in [('old', small_old), ('new', small_new)]:
                ref = td/f'{label}.pkl'
                with ref.open('wb') as f: pickle.dump(payload, f)
                train_models(reference_path=ref, output_dir=td/label, min_training_samples=3, n_splits=3)
            for name in ('training_metrics.csv', 'oof_predictions.csv', 'cell_type_summary.csv'):
                left, right = [pd.read_csv(td/label/name) for label in ('old', 'new')]
                for c in ('SampleID', 'DonorID'):
                    if c in left: left[c] = left[c].map(rename)
                assert_frame_equal(left, right, check_exact=True)
            for name in ('age_model.pkl', 'loess_model.pkl'):
                loaded = []
                for label in ('old', 'new'):
                    with (td/label/name).open('rb') as f: loaded.append(pickle.load(f))
                for ct in CANONICAL_CELL_TYPES:
                    if name == 'age_model.pkl':
                        x = small_old[ct]['X']
                        assert np.array_equal(loaded[0][ct].predict(x), loaded[1][ct].predict(x))
                    else:
                        for k in loaded[0][ct]: assert np.array_equal(loaded[0][ct][k], loaded[1][ct][k])
        report['checks']['actual_small_training_reversed_dataframe_columns'] = 'PASS exact equality: OOF, folds, metrics, fitted predictions, LOESS; 24 profiles/type, 32 genes, 3 folds'
        os.replace(staging, path)
        report['output_bytes'] = path.stat().st_size
        (ROOT/'docs/reference-migration-validation.json').write_text(json.dumps(report, indent=2)+'\n')
        print(json.dumps(report, indent=2), flush=True)
    finally:
        staging.unlink(missing_ok=True)


if __name__ == '__main__':
    main()
