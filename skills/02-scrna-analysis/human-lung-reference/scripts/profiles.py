"""Donor, sample, compartment and cell annotation profiles, plus disjoint validation blocks."""
import argparse, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from sources import normalize,tab
from ref_store import protect_outputs
from taxonomy import parent,PARENT,kind
SKIP_LABELS={'na','unknown','unclassified','undetermined','doublet','doublets','multiplet','mixed populations','low quality','nan','excluded','undetermined cells'}
def profile(root,ds):
    path=root/'processed'/(ds+'.h5ad')
    out=root/'sample_profiles'/(ds+'.h5ad')
    protect_outputs(out,root/'calibration',root/'provenance/qc')
    a=ad.read_h5ad(path)
    counts=a.uns['input_scale']=='counts'
    m=a.obs.copy()
    # Avoid depending on physical H5AD row order or unused categorical levels.
    for k in m:m[k]=m[k].astype(str)
    fields=['dataset','study','cohort','donor_id','sample_id','library_id','unit_type','condition','stage','age','age_unit',
            'sex','site','method','assay','smoking','smoking_original','quit_months','quit_basis','pack_years',
            'severity','lung_function','tumor','annotation','role','enrichment','source_label']
    for k in ('fev1_fvc_pct','fev1_L','fev1_pct_predicted','emphysema','birth_ga','hlca_age','epoch','age_range','pmi_hours','fev1_pct','fvc_pct','fev1_fvc','lesion_pathology','meta_donors','gold_mean','fev1_fvc_mean','dlco_pct_mean','fev1_pct_mean','pack_years_mean','postmenstrual_weeks','years_smoked','quit_year','quit_original','laa_pct','cohort_arm','steroids','condition_basis'):
        if k in m:fields.append(k)
    if m[fields].isna().any().any():raise ValueError('missing fields in '+ds)
    # A unit-level count is not a donor count for metacells or unassigned pools.
    m.loc[(m.smoking=='former')&m.quit_basis.eq('unknown'),'quit_basis']='former_only'
    by=m.groupby(fields,observed=True,dropna=False,sort=True)
    codes=by.ngroup().to_numpy()
    q=by.size().reset_index(name='cells')
    if q.cells.sum()!=len(m) or not np.array_equal(np.bincount(codes),q.cells):raise ValueError('block size mismatch')
    q['unit']=q.cohort+'|'+q.donor_id
    q['l2']=[parent(ds,t) for t in q.source_label]
    q['l1']=[PARENT.get(t,'Unresolved') for t in q.l2]
    q['kind']=[kind(t,l) for t,l in zip(q.l2,q.source_label)]
    if ds=='GSE310058':
        q.loc[q.source_label.str.contains(r'_(?:div|ifit|HSP|p21|inflam|i)$',case=False),'kind']='state'
    q['kept']=~q.source_label.str.casefold().isin(SKIP_LABELS)&~q.source_label.str.contains(r'\(nasal\)|^Multiplet|^Doublet|^LowQuality|^Low_quality|^donor specific doublet',case=False)
    valid=q.kept.to_numpy()[codes]
    q.index=pd.Index([f'{ds}_b{i:06}' for i in range(len(q))],name='block')
    if not valid.all():tab(q.loc[~q.kept],root/'provenance/qc'/(ds+'.skipped.tsv'),True)
    print('profiles',ds,a.shape,'blocks',len(q),'excluded',int((~valid).sum()),flush=True)
    # Do not use the query data to choose the fingerprint panel.
    if counts and not m.unit_type.eq('meta_sample').all():
        panel=Path(__file__).resolve().parents[1]/'references'/'fingerprint_genes.txt'
        genes=pd.Index(panel.read_text().splitlines());loc=a.var_names.get_indexer(genes)
        ok=loc>=0
        # Stable exact UMI sketches, with unmatched genes zero only in duplicate detection.
        hashes=[]
        for i in range(0,a.n_obs,4096):
            z=a.X[i:i+4096][:,loc[ok]].tocsr()
            z.indices=np.flatnonzero(ok).astype('i4')[z.indices]
            z.sort_indices()
            for p,e in zip(z.indptr[:-1],z.indptr[1:]):
                if e-p<40:hashes.append('');continue
                h=hashlib.blake2b(digest_size=16)
                h.update(z.indices[p:e].astype('<i4').tobytes());h.update(z.data[p:e].astype('<f4').tobytes())
                hashes.append(h.hexdigest())
        tab(pd.DataFrame({'umi_hash':hashes,'row':np.arange(len(m)),'unit':q.unit.to_numpy()[codes]}),root/'calibration'/(ds+'.hash.tsv.gz'))
    x=normalize(a.X) if counts else a.X
    W=sparse.csr_matrix((np.ones(len(m),np.float32)/q.cells.to_numpy(dtype='f4')[codes],
        (codes,np.arange(len(m)))),shape=(len(q),len(m)))
    mu=(W@x).tocsr()
    binary=sparse.csr_matrix((np.ones(x.nnz,dtype='f4'),x.indices,x.indptr),shape=x.shape)
    frac=(W@binary).tocsr()
    del binary
    # Fixed subsample of real cells for calibration and marker diagnostics.
    picks=[]
    rng=np.random.default_rng(312)
    for _,ix in m.groupby(['donor_id','condition','stage','assay','source_label'],observed=True,sort=True).indices.items():
        picks.extend(rng.choice(ix,size=min(100,len(ix)),replace=False))
    picks=np.sort(np.asarray(picks,dtype=int))
    obs=pd.DataFrame({'block':q.index.to_numpy()[codes[picks]],'library_size':np.asarray(a.X[picks].sum(1)).ravel(),
                      'n_genes':np.diff(x.indptr)[picks]},index=a.obs_names[picks])
    for col in ['block']:obs[col]=pd.Categorical(obs[col])
    sm=ad.AnnData(x[picks],obs=obs,var=a.var.copy())
    sm.uns['input_scale']='log1p_CP10K'
    sm.write_h5ad(root/'calibration'/(ds+'.subset.h5ad'),compression='gzip',compression_opts=1)
    for k in q:
        if k not in ['cells','kept']:q[k]=pd.Categorical(q[k].astype(object))
    r=ad.AnnData(mu,obs=q,var=a.var.copy(),layers={'fraction':frac})
    r.uns.update(input_scale=str(a.uns['input_scale']),scale='mean_log1p_CP10K',species='Homo sapiens')
    r.write_h5ad(out.with_suffix('.tmp'),compression='gzip',compression_opts=1)
    out.with_suffix('.tmp').replace(out)
    print('finished',ds,sm.shape,flush=True)

def read_blocks(root,ds):
    a=ad.read_h5ad(Path(root)/'sample_profiles'/(ds+'.h5ad'))
    q=a.obs.copy()
    for k in q:
        if k not in ['cells','kept']:q[k]=q[k].astype(str)
    return a,q

def sample(root,ds,q):
    a=ad.read_h5ad(Path(root)/'calibration'/(ds+'.subset.h5ad'))
    sub=a.obs.join(q,on='block')
    if sub.source_label.isna().any():raise ValueError('missing blocks')
    return a.X,a.var_names,sub

def audit_duplicates(root):
    fps=[]
    for p in sorted((root/'calibration').glob('*.hash.tsv.gz')):
        d=pd.read_table(p,keep_default_na=False);d['dataset']=p.name.split('.')[0]
        fps.append(d.loc[d.umi_hash!=''])
    tab(pd.DataFrame([{'dataset':v.dataset.iloc[0],'tested':len(v)} for v in fps if len(v)]),root/'calibration/fingerprint_coverage.tsv')
    x=pd.concat(fps,ignore_index=True)
    dup=x.loc[x.umi_hash.duplicated(keep=False)].copy()
    dup['cohort']=dup.unit.str.split('|',regex=False).str[0]
    dup['between_dataset']=dup.groupby('umi_hash').dataset.transform('nunique')>1
    dup['between_cohort']=dup.groupby('umi_hash').cohort.transform('nunique')>1
    tab(dup.sort_values('umi_hash'),root/'calibration/repeated_fingerprints.tsv.gz')
    print('duplicate fingerprints',len(dup),int(dup.between_cohort.sum()))
    print(dup[dup.between_cohort].groupby(['dataset','unit']).size().sort_values(ascending=False).head(25))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('names',nargs='*');p.add_argument('--audit',action='store_true')
    arg=p.parse_args(); protect_outputs(arg.root)
    if arg.audit:audit_duplicates(arg.root)
    else:
        for ds in arg.names or sorted(p.stem for p in (arg.root/'processed').glob('*.h5ad')):profile(arg.root,ds)
