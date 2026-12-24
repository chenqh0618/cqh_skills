"""Rank-based UCell components and study-local subtype calls on unintegrated RNA."""
from pathlib import Path
import argparse, json, os
import numpy as np
import pandas as pd
from scipy import sparse
import anndata as ad
from map_reference import input_matrix
from taxonomy import CLASSES,PARENT,FAMILY
from identity_model import STAGES
from ref_store import resolve,read,dump,digest,verify,protect_outputs

def ranked_block(x,k):
    # Ranks for observed entries. Zeros are all beyond maxRank for a complete transcriptome.
    v=x.tocsr(copy=True)
    v.sum_duplicates();v.eliminate_zeros()
    if not v.nnz:return v
    rows=np.repeat(np.arange(v.shape[0],dtype=np.int32),np.diff(v.indptr))
    order=np.lexsort((-v.data,rows));vals=v.data[order]
    start=np.flatnonzero(np.r_[True,(vals[1:]!=vals[:-1])|(rows[1:]!=rows[:-1])])
    ends=np.r_[start[1:],len(order)]
    avg=(start+ends+1)*.5-v.indptr[rows[start]]
    v.data[order]=np.repeat(np.maximum(k-avg,0.),ends-start)
    v.eliminate_zeros()
    return v

def component_set(g,records,k):
    matrix=[];n=[];audit=[]
    for r in records:
        v={'id':r['id'],'study':r['study'],'name':r['name']}
        for pos in ['positive','negative']:
            seq=r[pos];ix=g.get_indexer(seq)
            matrix.append(ix[ix>=0]);n.append(len(seq))
            v[pos+'_n']=len(seq);v[pos+'_matched']=int((ix>=0).sum())
            v[pos+'_missing']='|'.join(np.asarray(seq,dtype=str)[ix<0])
        ok=all(v[t+'_matched']>=.5*v[t+'_n'] for t in ['positive','negative']) and (v['positive_matched']+v['negative_matched']>0)
        v['usable']=bool(ok and (len(r['positive'])<=1 or v['positive_matched']>=2) and (len(r['negative'])<=1 or v['negative_matched']>=2))
        audit.append(v)
    n=np.asarray(n)
    if np.any(n>=k):raise ValueError('Signature too long for maxRank')
    col=np.repeat(np.arange(len(matrix)),[len(t) for t in matrix])
    denom=n*k-n*(n+1)*.5
    return sparse.csr_matrix((1/denom[col],(np.concatenate(matrix),col)),shape=(len(g),len(matrix))),pd.DataFrame(audit)

def score(x,g,ids,pack,out,scope='',k=1500,stage='adult'):
    protect_outputs(out)
    verify(pack)
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    if len(g)<2*k:raise ValueError('Complete unintegrated RNA required, not HVG-only input')
    records=[a for a in read(pack/'registry.json') if (not scope or a['cellclass']==scope) and (stage=='all' or a['stage']==stage)]
    if not records:raise ValueError('unknown or empty scope')
    W,audit=component_set(g,records,k)
    if not audit.usable.any():raise ValueError('No usable human signature. Check species and gene coverage.')
    a=np.empty((len(ids),W.shape[1]),np.float32)
    for i in range(0,len(ids),420):
        ranked=ranked_block(x[i:i+420],k)
        a[i:i+420]=(ranked@W).toarray()
    P=a[:,::2].copy();N=a[:,1::2].copy()
    del a
    scores=P-N
    for j,r in enumerate(records):
        if not audit.usable.iloc[j]:
            scores[:,j]=np.nan;P[:,j]=np.nan;N[:,j]=np.nan
            continue
        if r['method']=='gene':
            scores[:,j]=x[:,g.get_loc(r['positive'][0])].toarray().ravel()
    audit['variable']=np.ptp(scores,axis=0)>1e-8
    audit.to_csv(out/'score_coverage.tsv',sep='\t',index=False)
    sid=pd.Index([r['id'] for r in records],name='signature_id')
    adata=ad.AnnData(scores,obs=pd.DataFrame(index=pd.Index(ids,name='cell_id')),
                     var=audit.drop(columns='id').set_axis(sid),layers={'positive':P,'negative':N})
    adata.uns['score_definition']='positive UCell minus negative UCell. Single gene entries store log expression in X. Missing features get rank maxRank, inadequate coverage is NA.'
    adata.uns.update(stage=stage,max_rank=k,species='Homo sapiens',version=read(pack/'manifest.json')['version'])
    adata.uns['registry_sha256']=digest(pack/'registry.json')
    adata.uns['manifest_sha256']=digest(pack/'manifest.json')
    dest=out/'states.h5ad'
    adata.write_h5ad(dest.with_suffix('.tmp.h5ad'),compression='gzip',compression_opts=2)
    dest.with_suffix('.tmp.h5ad').replace(dest)
    print('scored',scope,adata.shape,int(audit.usable.sum()),int(audit.variable.sum()),flush=True)
    return adata

def eligible(parent,labels):
    allowed={parent}|{s for s,v in FAMILY.items() if v==parent}
    if parent=='Blood_EC':allowed.update(['gCap','aCap','Arterial_EC','Venous_EC'])
    return np.isin(labels,list(allowed))

def call_subtypes(scored,pack,assignments,out):
    protect_outputs(out)
    groups=read(pack/'subtypes.json')
    qc=read(Path(assignments).parent/'mapping.json')
    if qc.get('manifest_sha256')!=digest(pack/'manifest.json'):raise ValueError('mapping and reference versions do not match')
    if scored.uns.get('registry_sha256')!=digest(pack/'registry.json'):raise ValueError('score registry mismatch')
    m=pd.read_csv(assignments,sep='\t',keep_default_na=False,index_col='cell_id',usecols=['cell_id','reference_label'],dtype=str)
    if not m.index.is_unique or set(m.index)!=set(scored.obs_names):raise ValueError('score and identity cell IDs differ')
    m=m.loc[scored.obs_names]
    data=[];summ=[]
    for group in groups:
        if group['stage']!=qc['stage']:continue
        refs=group['ids'];col=scored.var_names.get_indexer(refs)
        if (col<0).any():continue
        ix=np.flatnonzero(eligible(group['parent'],m.reference_label.to_numpy()))
        if not len(ix):continue
        a=np.asarray(scored.X[ix][:,col],dtype=float)
        mask=np.isfinite(a).all(1)
        for j,r in enumerate(refs):
            a[:,j]=(a[:,j]-group['location'][j])/group['scale'][j]
        a[~mask]=0.
        top=a.argmax(1)
        gap=a.max(1)-np.partition(a,-2,axis=1)[:,-2]
        matched=np.asarray(refs)[top]
        enabled=np.asarray(group['enabled'])[top]
        valid=mask & enabled & (gap>=np.asarray(group['min_gap'])[top]) & (a.max(1)>=np.asarray(group['min_score'])[top])
        data.append(pd.DataFrame(dict(cell_id=m.index[ix],comparison=group['key'],model=group['model'],
                         dataset=group['dataset'],parent=group['parent'],evidence=group['grade'],top=matched,
                         call=np.where(valid,matched,'unknown'),z_score=a.max(1),gap=gap,all_features_usable=mask)))
        summ.append(dict(key=group['key'],parent=group['parent'],total=len(ix),assigned=int(valid.sum())))
    columns=['cell_id','comparison','model','dataset','parent','evidence','top','call','z_score','gap','all_features_usable']
    df=pd.concat(data,ignore_index=True) if data else pd.DataFrame(columns=columns)
    df.to_csv(out/'subtypes.tsv.gz',index=False,sep='\t',float_format='%.7g')
    dump(out/'subtype_coverage.json',summ)
    print('study-specific subtype groups',len(summ),'calls',int((df.call!='unknown').sum()),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--reference');p.add_argument('--version');p.add_argument('--layer',default='counts')
    p.add_argument('--stage',choices=[*STAGES,'all'])
    p.add_argument('--scope',choices=CLASSES,default='',help='Restrict signature columns to a lineage. Retains every input cell.');p.add_argument('--assignments',type=Path)
    a=p.parse_args();pack=resolve(a.reference,a.version)
    if a.assignments:
        qc=read(a.assignments.parent/'mapping.json')
        if qc.get('manifest_sha256')!=digest(pack/'manifest.json'):p.error('mapping and requested reference differ')
        if qc.get('assignments_sha256')!=digest(a.assignments):p.error('assignments changed')
        if a.stage not in (None,'all',qc['stage']):p.error('identity stage differs')
        if a.stage is None:a.stage=qc['stage']
        if qc.get('input_sha256') and (qc['input_sha256']!=digest(a.input) or qc.get('layer')!=a.layer):
            p.error('query input or layer differs from mapping')
    if (a.out/'states.h5ad').exists():p.error('select a new score destination')
    z=score(*input_matrix(a.input,a.layer),pack,a.out,a.scope,stage=a.stage or 'adult')
    dump(a.out/'scoring.json',dict(input_sha256=digest(a.input),layer=a.layer,stage=a.stage or 'adult',scope=a.scope,manifest_sha256=digest(pack/'manifest.json'),n_cells=z.n_obs,n_signatures=z.n_vars))
    if a.assignments:call_subtypes(z,pack,a.assignments,a.out)
