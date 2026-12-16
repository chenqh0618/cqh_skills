"""Study-balanced identity templates. Labels and features do not depend on query conditions or clusters."""
from pathlib import Path
from ref_store import protect_outputs
import argparse, json, re
import numpy as np
import pandas as pd
from scipy import sparse
from taxonomy import CLASSES,PARENT,EXCLUDED,HOLD

ANCHORS={'GSE124872':'young','GSE168299':'RA','GSE218813':'Saline',
         'GSE141259_WholeLung':'PBS','GSE141259_HighResolution':'PBS',
         'GSE262927':'Baseline','GSE303713':'RA'}
# A broad call and its child must never compete in the same confusion matrix.
MERGE={'CD4_T':'T_cell','CD8_T':'T_cell','GammaDelta_T':'T_cell','Vascular_SMC':'Smooth_muscle'}
SKIP={'Blood_EC','Dendritic_cell','Monocyte','Macrophage','Secretory','Fibroblast',''}
IGNORE={'Activated AT2 cells','AT2 activated','Ciliated activated','Club activated','Other Activated Club Cells (1)',
        'MHC-II+ Club','Krt5','CS AM 1','CS AM 2','CS AM 3','CS IM','Mki67+ AM','M2 macrophages','Fn1+_macrophage'}
BLOCK_RE=r'(?i)^(mt-|rps|rpl|hb[ab]-|ig[hkln][vj]|gm\d|xist$|malat1$|ercc|egfp|tdtomato|creert2|ensembl|ensmusg)'
def targets(m):
    return m.l2.astype(str).replace(MERGE)
def norm(a):
    a=np.asarray(a,dtype=np.float32)
    b=a-a.mean(1,keepdims=True)
    return b/np.maximum(np.linalg.norm(b,axis=1,keepdims=True),1e-9)
def profile_fit(mu,meta,genes,refine=True):
    import numpy as np
    # Average samples equally in a study, subsequently average normalized study similarities.
    def means(idx):return np.vstack([mu[i].mean(axis=0) for i in idx])
    idx=meta.groupby(['study','label'],sort=True).indices
    proto=means(list(idx.values()))
    info=pd.DataFrame(list(idx),columns=['study','label'])
    size=meta.groupby('label').agg(n=('cells','sum'),units=('uid','nunique'))
    valid=set(size.index[(size.n>=8)&(size.units>=2)])
    mask=info.label.isin(valid).to_numpy()
    proto=proto[mask];info=info[mask].reset_index(drop=True)
    if not len(proto):raise ValueError('no training identities')
    by=info.groupby('label',sort=True).indices
    types=np.array(list(by))
    centers=np.vstack([proto[ix].mean(0) for ix in by.values()])
    delta=centers-centers.mean(0)
    # Per-label feature selection repeated inside every fold.
    choose=np.unique(np.argsort(-delta,axis=1,kind='stable')[:,:32])
    profiles=proto[:,choose]
    model=dict(genes=np.asarray(genes[choose],dtype=str),labels=info.label.to_numpy(dtype=str),
                study=info.study.to_numpy(dtype=str),means=profiles.astype('f4'),profiles=norm(profiles),types=types)
    if refine:
        # Endothelial templates share strong pan-vascular RNA. Select genes by differences
        # within this lineage. Only refine the second stage of a positive EC prediction.
        use=cls_for(types)=='Endothelial'
        local=centers[use]
        baseline=local.mean(0)
        local_delta=(local-baseline)/np.sqrt(.04+baseline)
        sel=np.unique(np.argsort(-local_delta,axis=1,kind='stable')[:,:48])
        model.update(ec_genes=np.asarray(genes[sel],dtype=str),ec_profiles=proto[:,sel].astype('f4'),
                     ec_weights=(.04+baseline[sel]).astype('f4')**-.5)
    return model

def ec_logistic(model,x,val,g):
    """Study, cell type and block balanced. Use only reference cells from this fold."""
    from sklearn.linear_model import LogisticRegression
    rows=(val.l1=='Endothelial')&val.l2.isin(model['types'])
    y=val.loc[rows]
    w=1./y.groupby(['study','l2','uid']).uid.transform('size').to_numpy()
    w/=y.groupby(['study','l2']).uid.transform('nunique').to_numpy()
    w/=y.groupby('l2').study.transform('nunique').to_numpy()
    xx=x[rows.to_numpy()][:,g.get_indexer(model['ec_genes'])]
    fit=LogisticRegression(C=.25,max_iter=500,tol=1e-6).fit(xx,y.l2.to_numpy(),sample_weight=w/w.mean())
    assert np.array_equal(fit.classes_,model['types'][cls_for(model['types'])=='Endothelial'])
    model.update(ec_coef=fit.coef_,ec_intercept=fit.intercept_,ec_fill=np.asarray(xx.mean(0)).ravel())

def discriminate(x,genes,model,source_calls=False):
    base=pd.Index(genes)
    loc=base.get_indexer(model['genes'])
    ok=loc>=0
    if ok.mean()<.70:raise ValueError(f"Only {ok.sum()}/{len(loc)} classifier genes available; need 70%")
    # Missing genes are removed on both sides, never interpreted as measured zero.
    q=x[:,loc[ok]].toarray() if sparse.issparse(x) else x[:,loc[ok]]
    p=model['profiles'] if ok.all() else norm(model['means'][:,ok])
    raw=norm(q)@p.T
    types=model['types']
    tags=model['labels'];stud=model['study']
    scores=np.column_stack([raw[:,tags==k].mean(1) for k in types])
    initial=scores.copy()
    idx=np.argmax(scores,axis=1);rows=np.arange(len(idx))
    cls=np.array([PARENT[t] for t in types])
    best=types[idx];l1=cls[idx]
    peak=scores[rows,idx]
    # Separate lineage and within-lineage margins.
    other=cls[None,:]!=l1[:,None]
    second=np.where(other,-1.,scores)
    second[rows,idx]=-1.
    l2gap=peak-second.max(1)
    l1gap=peak-np.where(other,scores,-1.).max(1)
    l1score=peak.copy()
    if 'ec_genes' in model and (l1=='Endothelial').any():
        hit=np.flatnonzero(l1=='Endothelial')
        loc=base.get_indexer(model['ec_genes'])
        keep=loc>=0
        if keep.mean()<.7:raise ValueError('insufficient vascular reference features')
        wts=model['ec_weights'][keep]
        sub=x[hit][:,loc[keep]]
        if sparse.issparse(sub):sub=sub.toarray()
        est=norm(sub*wts)@norm(model['ec_profiles'][:,keep]*wts).T
        ec=cls=='Endothelial'
        j=np.flatnonzero(ec)
        fine=np.column_stack([est[:,tags==t].mean(1) for t in types[j]])
        if 'ec_coef' in model:
            from scipy.special import softmax
            logits=sub@model['ec_coef'][:,keep].T+model['ec_intercept']
            if not keep.all():logits+=model['ec_fill'][~keep]@model['ec_coef'][:,~keep].T
            fine=softmax(logits,axis=1)
        win=fine.argmax(1)
        best[hit]=types[j[win]]
        peak[hit]=fine.max(1)
        scores[np.ix_(hit,j)]=fine
        l2gap[hit]=peak[hit]-np.partition(fine,-2,axis=1)[:,-2]
        second[hit]=-1.
        second[np.ix_(hit,j)]=fine
        second[hit,j[win]]=-1.
        raw[np.ix_(hit,cls_for(tags)=='Endothelial')]=est[:,cls_for(tags)=='Endothelial']
        raw[np.ix_(hit,cls_for(tags)!='Endothelial')]=-2.
    out=pd.DataFrame({'l1_top':l1,'l2_top':best,'similarity':peak,'l1_similarity':l1score,'l1_gap':l1gap,'l2_gap':l2gap,
                      'l2_runner_up':types[second.argmax(1)]})
    if source_calls:
        for k in CLASSES:
            out['lineage_'+k]=initial[:,cls==k].max(1)
        support=np.zeros(len(rows),dtype=int);n=np.zeros(len(rows),dtype=int)
        for study in sorted(set(stud)):
            use=(stud==study)
            w=raw[:,use].argmax(1)
            pred=tags[use][w]
            missing=raw[:,use].max(1)<-1.
            pred[missing]='unknown'
            out[study+'_top']=pred
            out[study+'_similarity']=raw[rows,np.flatnonzero(use)[w]]
            # Only compare sources that actually cover the proposed label and a sibling.
            out.loc[missing,study+'_similarity']=np.nan
            cover=np.isin(best,[z for z in tags[use] if np.sum(cls_for(tags[use])==PARENT[z])>1])
            n+=cover;support+=cover&(pred==best)
        out['comparable_studies']=n;out['agreeing_studies']=support
        out['agreement']=np.divide(support,n,out=np.full(len(n),np.nan),where=n>0)
    return out,scores
def cls_for(labels):return np.array([PARENT[k] for k in labels])

def select_rule(m,level,label):
    positive=m[level].to_numpy()==label
    called=m[level+'_top'].to_numpy()==label
    # A rare type with inadequate independent support gets no default fine call.
    m0=m[positive]
    row=dict(level=level,label=label,n_true=int(positive.sum()),n_called=int(called.sum()),
             units=m0.uid.nunique(),sources=m0.study.nunique(),studies=','.join(sorted(m0.study.unique())),
             min_similarity=2.,min_gap=2.,enabled=False,accepted=0,precision=np.nan,recall=0.)
    if called.sum()<10 or positive.sum()<10 or row['units']<3 or not (positive&called).any():return row
    hits=positive[called];sim=m['l1_similarity' if level=='l1' else 'similarity'].to_numpy()[called];gap=m[level+'_gap'].to_numpy()[called]
    # Optimize recall subject to precision and non-degenerate support on held-out blocks.
    best=(-1,-1.)
    bins=np.linspace(0,.98,36)
    floor=max(1e-6,float(np.quantile(sim[hits],.01)))
    gap_min=max(1e-6,float(np.quantile(gap[hits],.01)))
    for lo in np.unique(np.r_[floor,np.maximum(floor,np.quantile(sim,bins))]):
        t=sim>=lo
        gs=np.unique(np.r_[gap_min,np.maximum(gap_min,np.quantile(gap,bins))])
        mask=t[:,None]&(gap[:,None]>=gs)
        nums=mask.sum(0);tp=mask[hits].sum(0);prec=tp/np.maximum(nums,1)
        valid=(nums>=10)&(prec>=.90)
        if not valid.any():continue
        for j in np.flatnonzero(valid):
            rank=(tp[j],prec[j])
            if rank>best:
                best=rank
                row.update(min_similarity=float(lo),min_gap=float(gs[j]),enabled=True,accepted=int(nums[j]),
                           precision=float(prec[j]),recall=float(tp[j]/positive.sum()))
    return row
def apply_calls(df,rules,force_compat=True):
    result=df.copy()
    for level in ('l1','l2'):
        tab=rules[rules.level==level].set_index('label')
        k=result[level+'_top']
        score=result['l1_similarity' if level=='l1' else 'similarity']
        accept=(score>=k.map(tab.min_similarity))&(result[level+'_gap']>=k.map(tab.min_gap))&k.map(tab.enabled).eq(True)
        result[level]=k.where(accept,'unknown')
        result[level+'_reason']=np.select([~k.map(tab.enabled).eq(True),score<k.map(tab.min_similarity),
                          result[level+'_gap']<k.map(tab.min_gap)],['not_calibrated','low_similarity','small_gap'],default='accepted')
        result[level+'_calibration_ppv']=k.map(tab.precision).where(accept)
    if force_compat:
        mismatch=result.l1.eq('unknown')&result.l2.ne('unknown')
        result.loc[mismatch,'l2']='unknown';result.loc[mismatch,'l2_reason']='lineage_rejected'
        result.loc[mismatch,'l2_calibration_ppv']=np.nan
    return result

def build_training(root):
    import anndata as ad
    from reconstruct import read_norm
    models=[];genes=None;arrays=[]
    for ds,arm in ANCHORS.items():
        a=ad.read_h5ad(root/'sample_profiles'/f'{ds}.h5ad')
        q=a.obs.astype({'cells':'int64'}).copy()
        q['label']=targets(q)
        select=(q.arm==arm)&(q.duplicate!='yes')&~q.source_label.isin(IGNORE)&~q.label.isin(SKIP)
        q=q.loc[select].copy()
        q['uid']=q.study.astype(str)+'|'+q.unit.astype(str)
        if not (q.tissue=='lung').all():raise ValueError(ds+' extrapulmonary identity input')
        genes=a.var_names if genes is None else genes.intersection(a.var_names)
        models.append((a,q))
    genes=genes[~genes.str.match(BLOCK_RE)&~genes.isin(EXCLUDED)]
    if len(genes)<4500:raise ValueError(f'{len(genes)} common features')
    qc=[];vc=[];xm=[];rng=np.random.default_rng(312)
    for a,q in models:
        ds=str(q.dataset.iloc[0])
        x,g,md=read_norm(root/'processed'/f'{ds}.h5ad')
        if ds=='GSE303713':
            from taxonomy import source_frame
            md=source_frame(root,ds,'original')
        groups=md.groupby(['unit','source_label'],observed=True).indices
        mu=a[q.index,genes].X
        for (u,t),ix in q.groupby(['uid','label'],sort=True,observed=True).indices.items():
            sub=q.iloc[ix]
            b=np.concatenate([groups[(v.unit,v.source_label)] for v in sub.itertuples()])
            assert len(b)==sub.cells.sum()
            pick=rng.choice(b,min(len(b),100),replace=False)
            qc.append(dict(study=sub.study.iloc[0],uid=u,label=t,cells=len(b),dataset=ds))
            arrays.append(np.average(mu[ix],axis=0,weights=sub.cells.values.astype(float)).astype('f4'))
            vc.append(pd.DataFrame({'cell_id':md.index[pick],'uid':u,'study':sub.study.iloc[0],'l2':t,'l1':PARENT[t]}))
            xm.append(x[pick][:,g.get_indexer(genes)])
        del x
    meta=pd.DataFrame(qc);val=pd.concat(vc,ignore_index=True)
    if val.cell_id.duplicated().any():raise ValueError('validation overlap')
    return np.stack(arrays),meta,genes,sparse.vstack(xm,format='csr'),val

def train(root,out,refine='logistic'):
    protect_outputs(root/'calibration', out)
    out.mkdir(exist_ok=True,parents=True)
    mu,m,g,x,val=build_training(root)
    m.to_csv(out/'training_blocks.tsv.gz',index=False,sep='\t',compression={'method':'gzip','mtime':0})
    print('training',mu.shape,x.shape,m.groupby('study').uid.nunique().to_dict(),flush=True)
    full=profile_fit(mu,m,g,refine)
    if refine=='logistic':ec_logistic(full,x,val,g)
    assert not ((set(full['genes'])|set(full.get('ec_genes',[])))&EXCLUDED)
    np.savez_compressed(out/'identity.npz',**full)
    predicts=[]
    for field in ['uid','study']:
        preds=[]
        for group,j in val.groupby(field).indices.items():
            valid=m[field]!=group
            model=profile_fit(mu[valid],m.loc[valid],g,refine)
            if refine=='logistic':
                inside=(val[field]!=group).to_numpy()
                ec_logistic(model,x[inside],val[inside],g)
            z,_=discriminate(x[j],g,model)
            z.index=val.index[j];z['supported']=val.loc[j,'l2'].isin(model['types'])
            preds.append(z)
        predictions=val.join(pd.concat(preds,verify_integrity=True)).sort_index()
        predictions['holdout']=field
        predicts.append(predictions)
    # Pooled myeloid material is useful for source agreement, never treated as independent mice.
    oof=predicts[0]
    oof=oof[oof.study!='GSE303713']
    rules=pd.DataFrame([select_rule(oof,l,k) for l,ks in [('l1',CLASSES),('l2',full['types'])] for k in ks])
    tests=[]
    for stream in predicts:
        truth=stream.rename(columns={'l1':'actual_l1','l2':'actual_l2'})
        rr=apply_calls(truth,rules)
        for level in ['l1','l2']:
            for (method,study),h in rr.groupby(['holdout','study']):
                for k,group in h.groupby('actual_'+level):
                    pred=h[level]==k
                    tp=int((group[level]==k).sum())
                    tests.append(dict(level=level,label=k,held_out=method,study=study,actual=len(group),
                                called=int(pred.sum()),correct=tp,rejected=int(group[level].eq('unknown').sum()),
                                precision=tp/pred.sum() if pred.any() else np.nan,recall=tp/len(group),
                                eligible_label=bool(group.supported.all()) if level=='l2' else True))
        rr.to_csv(root/'calibration'/('predictions_'+stream.holdout.iloc[0]+'.tsv.gz'),sep='\t',index=False)
    tests=pd.DataFrame(tests)
    tests.to_csv(out/'transfer.tsv',sep='\t',index=False)
    sv=tests[(tests.held_out=='study')&tests.eligible_label&tests.study.ne('GSE303713')].groupby(['level','label']).agg(
        tested_studies=('study','nunique'),held_correct=('correct','sum'),held_total=('actual','sum')).reset_index()
    rules=rules.merge(sv,how='left',on=['level','label'])
    rules['transfer_recall']=rules.held_correct/rules.held_total
    rules['evidence']=np.select([~rules.enabled,rules.tested_studies.fillna(0)<2,rules.transfer_recall.fillna(0)<.3],
        ['unresolved','within_source_only','weak_transfer'],default='cross_study')
    rules.to_csv(out/'calibration.tsv',sep='\t',index=False)
    print(rules[['label','n_true','units','accepted','precision','recall','transfer_recall','evidence']].round(3).to_string(index=False))
    return rules

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--vascular',choices=['flat','cosine','logistic'],default='logistic')
    args=p.parse_args();train(args.root,args.out,False if args.vascular=='flat' else args.vascular)
