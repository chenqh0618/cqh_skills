"""Create audit tables from the exact released blocks, with explicit observation units."""
from collections import defaultdict
from pathlib import Path
import pandas as pd
import numpy as np
import h5py
from anndata.io import read_elem
from sources import tab
from ref_store import protect_outputs,read
from taxonomy import parent,PARENT
def ledger(root,out):
    protect_outputs(root,out)
    blocks=[];links=[];deposits=[]
    table=lambda p:pd.read_table(p,low_memory=False,keep_default_na=False)
    registry=table(out/'registry.tsv.gz')
    support=table(out/'support.tsv.gz')
    profiled=set(support[support.id.isin(registry[registry.has_profile].id)].block)
    for p in sorted((root/'sample_profiles').glob('*.h5ad')):
        ds=p.stem
        with h5py.File(p) as f:
            q=read_elem(f['obs'])
        for k in q:
            if k not in ('cells','kept'):q[k]=q[k].astype(str)
        if q.unit_type.nunique()!=1 or not q.dataset.eq(ds).all():raise ValueError('Dataset not homogeneous '+ds)
        q['in_registry']=q.index.isin(profiled)
        q['reference_cells']=q.cells.where(q.in_registry,0)
        q['known']=q.l1.isin(['Immune','Epithelial','Endothelial','Stromal'])
        q['rejection']=np.select([~q.kept,~q.known,~q.in_registry],['skipped_or_unassigned','outside_taxonomy','insufficient_specificity_or_support'],default='represented')
        q['block']=q.index
        if any(parent(ds,t)!=k for t,k in zip(q.source_label,q.l2)):raise ValueError('Stale taxonomy profile: '+ds)
        index=['study','cohort','dataset','annotation','role','stage','assay','source_label','l1','l2','kind','rejection']
        links.append(q.groupby(index,dropna=False).agg(units=('unit','nunique'),observations=('cells','sum'),
            blocks=('cells','size'),profiled=('reference_cells','sum')).reset_index())
        fields=[k for k in q if k not in ['source_label','l2','l1','kind','kept','in_registry','cells','known','reference_cells','rejection','block']]
        group=q.groupby(fields,dropna=False).agg(observations=('cells','sum'),profiled=('reference_cells','sum'),
             label_blocks=('cells','size')).reset_index()
        if int(group.observations.sum())!=int(q.cells.sum()):raise ValueError('Manifest coverage '+ds)
        blocks.append(group)
        with h5py.File(root/'processed'/p.name) as f:
            n,g=f['X'].attrs['shape'];genes=read_elem(f['var']).index
            if len(genes)!=g or not genes.is_unique or n!=q.cells.sum():raise ValueError('Shape mismatch '+ds)
            # Deterministic read-back of original sparse rows. Each release matrix is also fully hashed.
            k=min(12,n)
            pos=np.linspace(0,n-1,k,dtype=int);x=f['X'];scale=read_elem(f['uns/input_scale'])
            for i in pos:
                start,end=x['indptr'][i:i+2];values=x['data'][start:end]
                if not len(values) or values.min()<=0 or not np.isfinite(values).all():raise ValueError('Invalid retained matrix '+ds)
                if scale=='counts' and not np.array_equal(values,np.round(values)):raise ValueError('Expected raw counts '+ds)
        role='|'.join(sorted(set(q.role)))
        matched=registry[registry.dataset.eq(ds)&registry.has_profile]
        deposits.append(dict(dataset=ds,study=q.study.iloc[0],cohort=q.cohort.iloc[0],unit_type=q.unit_type.iloc[0],
            units=q.unit.nunique(),samples=q.sample_id.nunique(),libraries=q.library_id.nunique(),
            observations=int(q.cells.sum()),gene_symbols=len(genes),represented=int(q.reference_cells.sum()),input_scale=scale,
            expression_profiles=len(matched),assay='|'.join(sorted(set(q.assay))),role=role,checked_rows=k))
    blocks=pd.concat(blocks,ignore_index=True)
    tab(pd.concat(links,ignore_index=True),out/'label_crosswalk.tsv.gz')
    tab(blocks,out/'sample_index.tsv.gz')
    tab(pd.DataFrame(deposits),out/'dataset_summary.tsv')
    fields=['study','cohort','dataset','stage','assay','condition','tumor','smoking','quit_basis','unit_type','role']
    tab(blocks.groupby(fields,dropna=False).agg(source_units=('unit','nunique'),samples=('sample_id','nunique'),
        observations=('observations','sum'),represented=('profiled','sum')).reset_index(),out/'clinical_coverage.tsv')
    # One row per recorded unit. Keep conflicting values, never impute dose or a quitting date.
    def collapse(v):
        return '|'.join(sorted(set(str(k) for k in v if pd.notna(k) and str(k)))) or 'unknown'
    fields=['cohort','unit','donor_id','unit_type']
    show=['study','dataset','stage','assay','role','condition','tumor','smoking','quit_basis','quit_year','quit_months','pack_years',
          'age','age_unit','sex','site','method','severity','emphysema','lung_function','fev1_fvc_pct','cohort_arm']
    units=blocks.groupby(fields,dropna=False)[[k for k in show if k in blocks]].agg(collapse).reset_index()
    tab(units,out/'source_units.tsv.gz')
    print('inventoried',len(deposits),'datasets and',len(units),'source units',flush=True)
if __name__=='__main__':
    import sys
    ledger(Path(sys.argv[1]),Path(sys.argv[2]))
