"""SEA-AD: bounded-memory annotation/aggregation followed by native scBrainAge APIs."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[k]='4'
os.environ.setdefault('NUMBA_CACHE_DIR','/data/tmp/numba-cache')
from pathlib import Path
import gc, gzip, json, time, resource
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
from scbrainage.annotation import annotate_adata
from scbrainage.constants import CANONICAL_CELL_TYPES
from scbrainage.pseudobulk import make_pseudobulk
from scbrainage.correction import correct_batch
from scbrainage.prediction import predict_age
from scbrainage.utils import load_age_model
import scbrainage

import argparse

parser = argparse.ArgumentParser(
    description="Reproduce the confirmed SEA-AD DFC streaming workflow (80 donors)."
)
parser.add_argument("--input", type=Path, required=True,
                    help="Prepared Xonly h5ad with scDenorm-recovered counts in X")
parser.add_argument("--output-dir", type=Path, required=True)
parser.add_argument("--celltypist-model", type=Path, required=True)
parser.add_argument("--age-model", type=Path, required=True)
parser.add_argument("--loess-model", type=Path, required=True)
parser.add_argument("--reference", type=Path, required=True)
parser.add_argument("--min-cells", type=int, default=40,
                    help="Minimum biological cells per donor/cell-type profile (default: 40)")
args = parser.parse_args()
if args.min_cells < 0:
    parser.error("--min-cells must be zero or positive")
INPUT = args.input
OUT = args.output_dir
CTMODEL = args.celltypist_model
AGE = args.age_model
LOESS = args.loess_model
REF = args.reference
for input_path in (INPUT, CTMODEL, AGE, LOESS, REF):
    if not input_path.is_file():
        parser.error(f"File not found: {input_path}")
if OUT.exists() and any(OUT.iterdir()):
    parser.error("Output directory must be empty; existing results will not be overwritten")
OUT.mkdir(parents=True, exist_ok=True)
CHUNK = 5000
MIN_CELLS = args.min_cells
TYPES=list(CANONICAL_CELL_TYPES)
CONTROL={'Braak 0','Braak I','Braak II'}
START=time.time()

def grouped_sums(x, ids, n_groups):
    valid=ids>=0
    memberships=sp.csr_matrix((np.ones(valid.sum(),dtype=np.float64),(ids[valid],np.flatnonzero(valid))),shape=(n_groups,x.shape[0]))
    sums=(memberships@x).toarray()
    sizes=np.bincount(ids[valid],minlength=n_groups)
    return sums,sizes

# Check aggregation across uneven blocks, invalid labels, and a minimum-cell threshold.
def self_check():
    x=sp.csr_matrix(np.array([[1,0,2],[3,4,0],[0,5,6],[7,0,8],[1,2,0]],dtype=float))
    ids=np.array([0,1,0,-1,1]); combined=np.zeros((3,3)); sizes=np.zeros(3,dtype=np.int64)
    for lo,hi in [(0,2),(2,3),(3,5)]:
        a,b=grouped_sums(x[lo:hi],ids[lo:hi],3);combined+=a;sizes+=b
    expected=np.vstack([np.asarray(x[ids==i].sum(axis=0)).ravel() for i in range(3)])
    assert np.array_equal(combined,expected)
    assert np.array_equal(sizes,[2,2,0])
    assert np.array_equal(sizes>=2,[True,True,False])
    print('[check] block aggregation matches direct whole-matrix sums',flush=True)

self_check()
if (OUT/'run_summary.json').exists() or (OUT/'annotations.tsv.gz').exists():
    raise SystemExit('Existing outputs found; refusing to overwrite')
with h5py.File(INPUT,'r') as f:
    genes=f['var'][f['var'].attrs['_index']].asstr()[:]
    if len(set(genes))!=len(genes): raise ValueError('Duplicate var_names require explicit resolution')
    columns=['Donor ID','Age at Death','Braak','Brain Region']
    obs=pd.DataFrame({k:ad.io.read_elem(f['obs'][k]) for k in columns})
    obs.index=pd.Index(f['obs'][f['obs'].attrs['_index']].asstr()[:],name='cell_id')
    if obs.index.has_duplicates: raise ValueError('Duplicate cell IDs')
    if obs.isna().any().any(): raise ValueError('Missing confirmed metadata')
    for k in ['Age at Death','Braak','Brain Region']:
        if (obs.groupby('Donor ID',observed=True)[k].nunique()!=1).any():
            raise ValueError('Conflicting donor metadata: '+k)
    if set(obs['Brain Region'].astype(str))!={'DFC'}: raise ValueError('Unexpected region')
    allowed_braak = {'Braak 0', 'Braak I', 'Braak II', 'Braak III', 'Braak IV', 'Braak V', 'Braak VI'}
    if not set(obs['Braak'].astype(str)) <= allowed_braak:
        raise ValueError('Unexpected Braak labels; confirm their meaning before proceeding')
    if f['X'].attrs.get('encoding-type') != 'csr_matrix':
        raise ValueError('This example requires CSR counts in X')
    donors=obs['Donor ID'].astype(str).drop_duplicates().tolist()
    donor_index={d:i for i,d in enumerate(donors)}
    dc=obs['Donor ID'].astype(str).map(donor_index).to_numpy()
    donor_metadata=obs.assign(**{'Donor ID':obs['Donor ID'].astype(str)}).drop_duplicates('Donor ID').set_index('Donor ID')
    donor_metadata['UseForMedian']=donor_metadata['Braak'].astype(str).isin(CONTROL)
    donor_metadata.to_csv(OUT/'donor_metadata.csv')
    if len(donors) != 80 or int(donor_metadata['UseForMedian'].sum()) != 6:
        raise ValueError('Expected the confirmed DFC cohort: 80 donors and 6 Braak 0–II controls')
    donor_metadata[donor_metadata['UseForMedian']].to_csv(OUT/'control_donors.csv')
    n_groups=len(donors)*len(TYPES)
    total=np.zeros((n_groups,len(genes)),dtype=np.float64)
    n_cells=np.zeros(n_groups,dtype=np.int64)
    _,model_genes=load_age_model(AGE)
    gene_set=set(genes)
    missing=[g for g in model_genes if g not in gene_set]
    print('[input]',len(obs),'cells;',len(genes),'genes;',len(donors),'donors; controls=6',flush=True)
    print('[genes]',len(model_genes),'requested;',len(missing),'missing',flush=True)
    xp=f['X']; type_index={ct:i for i,ct in enumerate(TYPES)}
    with gzip.open(OUT/'annotations.tsv.gz','wt') as annotation_file:
        for lo in range(0,len(obs),CHUNK):
            hi=min(lo+CHUNK,len(obs))
            ptr=xp['indptr'][lo:hi+1]
            begin,end=int(ptr[0]),int(ptr[-1])
            x=sp.csr_matrix((xp['data'][begin:end],xp['indices'][begin:end],ptr-ptr[0]),shape=(hi-lo,len(genes)))
            chunk=ad.AnnData(X=x,obs=obs.iloc[lo:hi].copy(),var=pd.DataFrame(index=pd.Index(genes)))
            annotated=annotate_adata(chunk,celltypist_model=CTMODEL,chunk_size=CHUNK)
            labels=annotated.obs['scbrainage_cell_type'].astype(str)
            tc=labels.map(type_index).fillna(-1).to_numpy(dtype=int)
            ids=np.where(tc>=0,dc[lo:hi]*len(TYPES)+tc,-1)
            sums,sizes=grouped_sums(x,ids,n_groups)
            total+=sums;n_cells+=sizes
            table=annotated.obs[['Donor ID','celltypist_label','celltypist_score','scbrainage_cell_type']]
            table.to_csv(annotation_file,sep='\t',header=lo==0,index=True)
            if (lo//CHUNK)%10==0:
                np.savez_compressed(OUT/'aggregation_checkpoint.npz',counts=total,n_cells=n_cells,processed_cells=hi)
            print(f'[progress] {hi:,}/{len(obs):,} elapsed={time.time()-START:.0f}s maxRSS={resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}MiB',flush=True)
            del chunk,annotated,x,sums,sizes,table
            gc.collect()

np.savez_compressed(OUT/'aggregation_checkpoint.npz',counts=total,n_cells=n_cells,processed_cells=len(obs))
records=[]
for d in donors:
    for ct in TYPES:
        i=donor_index[d]*len(TYPES)+type_index[ct]
        records.append({'Donor ID':d,'scbrainage_cell_type':ct,'n_cells':int(n_cells[i]),
                        'Age at Death':float(donor_metadata.loc[d,'Age at Death']),
                        'Braak':str(donor_metadata.loc[d,'Braak']),
                        'Brain Region':'DFC','UseForMedian':bool(donor_metadata.loc[d,'UseForMedian']),
                        'retained':bool(n_cells[i]>=MIN_CELLS)})
all_profiles=pd.DataFrame(records)
all_profiles.to_csv(OUT/'cell_counts_by_donor_type.csv',index=False)
keep=n_cells>=MIN_CELLS
retained=all_profiles.loc[keep].copy()
retained.index=pd.Index([f'{d}::{ct}' for d,ct in zip(retained['Donor ID'],retained['scbrainage_cell_type'])])
# Each row below is a preaggregated profile, not a biological cell.
# Apply the confirmed min_cells threshold above, then use native scBrainAge for
# gene alignment and per-cell-type TMM logCPM; update biological n_cells afterward.
profiles=ad.AnnData(X=total[keep],obs=retained,var=pd.DataFrame(index=pd.Index(genes)))
pb,missing=make_pseudobulk(profiles,age_model_path=AGE,sample_column='Donor ID',
                          cell_type_column='scbrainage_cell_type',min_cells=0,
                          age_column='Age at Death',metadata_columns=['Braak','Brain Region','UseForMedian'],
                          missing_genes_output=OUT/'missing_genes.csv')
lookup=retained['n_cells'].to_dict()
pb.obs['n_cells']=[lookup[i] for i in pb.obs_names]
pb.uns['scbrainage_pseudobulk']['min_cells']=MIN_CELLS
pb.uns['scbrainage_pseudobulk']['n_skipped_profiles']=int((~keep).sum())
pb.uns['scbrainage_pseudobulk']['aggregation']='Streaming exact raw-count sums; global donor/cell-type cell threshold before native TMM'
pb.uns['scbrainage_pseudobulk']['input_h5ad']=str(INPUT)
# Check aligned aggregate counts against the retained raw-count sums.
pos={g:i for i,g in enumerate(genes)}
for i,pid in enumerate(pb.obs_names):
    expected=np.array([profiles.X[profiles.obs_names.get_loc(pid),pos[g]] if g in pos else 0 for g in pb.var_names])
    assert np.array_equal(pb.layers['counts'][i],expected),pid
pb.write_h5ad(OUT/'pseudobulk.h5ad',compression='gzip')
if not pb.obs.groupby('cell_type',observed=True)['UseForMedian'].sum().gt(0).all():
    raise ValueError('A retained cell type has no control profiles; requires explicit decision')
pd.DataFrame({'source_region':['DFC'],'target_region':['Frontal']}).to_csv(OUT/'region_mapping.csv',index=False)
corrected,offsets,summary=correct_batch(pb,reference_path=REF,median_subset_column='UseForMedian',
                                    region_column='Brain Region',region_mapping_path=OUT/'region_mapping.csv',
                                    age_column='Age at Death',min_reference_samples=20)
corrected.write_h5ad(OUT/'corrected.h5ad',compression='gzip')
offsets.to_csv(OUT/'batch_offsets.csv',index=False)
summary.to_csv(OUT/'batch_correction_summary.csv',index=False)
for tag,arr in [('uncorrected',pb),('corrected',corrected)]:
    predictions,metrics=predict_age(arr,age_model_path=AGE,loess_model_path=LOESS,
                                  sample_column='Donor ID',age_column='Age at Death')
    predictions.to_csv(OUT/f'predictions_{tag}.csv',index=False)
    if metrics is not None: metrics.to_csv(OUT/f'metrics_{tag}.csv',index=False)
report={'status':'complete','scbrainage_version':scbrainage.__version__,'input':str(INPUT),
        'n_cells':len(obs),'n_donors':len(donors),'n_controls':6,'control_definition':'Braak 0/I/II',
        'age_unit':'year','sample_column':'Donor ID','gene_source':'var_names','region_mapping':{'DFC':'Frontal'},
        'celltypist_model':str(CTMODEL),'age_model':str(AGE),'loess_model':str(LOESS),'batch_reference':str(REF),
        'min_cells':MIN_CELLS,'chunk_size':CHUNK,'retained_profiles':len(pb.obs),'skipped_profiles':int((~keep).sum()),
        'missing_model_genes':len(missing),'elapsed_seconds':round(time.time()-START,1),
        'peak_rss_MiB':round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,1),
        'aggregation_equivalence_checked':True,'count_alignment_checked':True}
(OUT/'run_summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print('[done]',json.dumps(report),flush=True)
