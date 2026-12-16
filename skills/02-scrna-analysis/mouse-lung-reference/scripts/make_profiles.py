"""Mean log-expression and non-zero fractions per observed reference block and original label."""
import argparse,json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import sparse
import anndata as ad, h5py
from taxonomy import *
from reconstruct import read_norm
from ref_store import protect_outputs

def verify_overlap(root):
    protect_outputs(root/'provenance')
    a,ga,ma=read_norm(root/'processed/GSE124872.h5ad')
    b,gb,mb=read_norm(root/'processed/GSE141259_WholeLung.h5ad')
    key=lambda m:pd.Index(m.source_block.astype(str)+'|'+m.origin_bc.astype(str))
    ka,kb=key(ma),key(mb)
    ia=ka.get_indexer(kb);ok=ia>=0
    if not np.array_equal(ok,mb.shared_aging=='yes'):raise ValueError('overlap flags')
    g=ga.intersection(gb)
    def counts(s):
        with h5py.File(root/'processed'/f'{s}.h5ad','r') as f:
            q=f['layers/counts']
            return sparse.csr_matrix((q['data'][:],q['indices'][:],q['indptr'][:]),shape=tuple(q.attrs['shape']))
    x=counts('GSE124872')[ia[ok]][:,ga.get_indexer(g)]
    y=counts('GSE141259_WholeLung')[ok][:,gb.get_indexer(g)]
    same=np.array((x-y).getnnz(axis=1))==0
    if not same.all():raise ValueError('overlapping barcode with discordant counts')
    pd.DataFrame({'aging':ma.index[ia[ok]],'injury':mb.index[ok],'shared_genes':len(g),'identical':same}).to_csv(
        root/'provenance/reused_cells.tsv.gz',sep='\t',index=False)
    print('Verified overlap',same.sum(),len(g),flush=True)

def make(task):
    root,ds,br=task
    protect_outputs(root/'provenance', root/'sample_profiles')
    key=source_key(ds,br)
    m=source_frame(root,ds,br)
    dest=root/'sample_profiles'/f'{key}.h5ad'
    mapping=CROSS if br=='original' else CANDIDATES[ds]
    unknown=set(m.source_label)-set(mapping)-EXCLUDE
    if unknown:raise ValueError((ds,unknown))
    m['proposed']=m.source_label.map(mapping).fillna('excluded')
    m['l1']=m.proposed.map(lambda v:PARENT.get(v,v))
    m['l2']=m.proposed.map(lambda v:v if v in PARENT else '')
    m['duplicate']='no' if 'shared_aging' not in m else m.shared_aging
    m['branch']=br
    by=['study','dataset','branch','unit','unit_kind','model','arm','time','tissue','source_label','evidence','l1','l2','duplicate']
    group=m.groupby(by,sort=True,dropna=False,observed=True)
    obs=group.size().reset_index(name='cells')
    obs.index=pd.Index([key+'|'+str(i) for i in range(len(obs))],name='profile_id')
    i=group.ngroup().to_numpy()
    assert np.array_equal(obs.cells.to_numpy(),np.bincount(i))
    obs.to_csv(root/'provenance'/f'{key}.by_unit.tsv.gz',index=False,sep='\t')
    x,g,t=read_norm(root/'processed'/f'{ds}.h5ad')
    if not t.index.equals(m.index):raise ValueError(ds+' cell order')
    q=sparse.csr_matrix((1/obs.cells.to_numpy(dtype='f4')[i],(i,np.arange(len(i)))),shape=(len(obs),len(m)))
    mean=(q@x).toarray().astype('f4',copy=False)
    x.data.fill(1)
    detection=(q@x).toarray().astype('f4',copy=False)
    np.clip(detection,0,1,out=detection)
    if mean.max()==0 or not np.all(np.isfinite(mean)):raise ValueError(key)
    a=ad.AnnData(mean,obs=obs,var=pd.DataFrame(index=pd.Index(g,name='gene')),layers={'fraction':detection})
    tmp=dest.with_suffix('.tmp.h5ad')
    a.write_h5ad(tmp,compression='gzip',compression_opts=2);tmp.replace(dest)
    print(key,mean.shape,len(m),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('--workers',type=int,default=2)
    p.add_argument('--only',nargs='*')
    a=p.parse_args();root=a.root
    protect_outputs(root/'sample_profiles')
    verify_overlap(root)
    (root/'sample_profiles').mkdir(exist_ok=True)
    with ProcessPoolExecutor(a.workers) as pool:
        list(pool.map(make,[(root,d,b) for d,b in parts(root) if not a.only or d in a.only]))
