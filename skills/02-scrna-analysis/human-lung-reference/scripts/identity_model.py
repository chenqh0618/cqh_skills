"""Stage-specific human identities. No query labels or clinical fields enter fitting."""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from taxonomy import CLASSES, PARENT, FAMILY, EXCLUDED, parent
from ref_store import protect_outputs
STAGES=['adult','fetal','pediatric']
# Avoid competition between coarse labels and their children.
MERGE={'CD4_T':'T_cell','CD8_T':'T_cell','Airway_SMC':'Smooth_muscle','Vascular_SMC':'Smooth_muscle'}
SKIP={'unknown','Stromal_other','Endothelial_other','Immune_other','Epithelial_other','Aberrant_basaloid',
      'Transitional_alveolar','AT0','HSPC','DC_migratory'}
BLOCK=r'(?i)^(MT-|RPS|RPL|HB[ABDG]|IG[HKL][VJD]|MALAT1$|XIST$|TSIX$|RPS4Y|DDX3Y|KDM5D|EIF1AY|UTY$|ERCC|ENSG|AC\d|AL\d|LINC\d|HSP[A-Z]\d|FOS[B]?($|L)|JUN[BD]?$|EGR1$)'
def filename(stage):
    if stage not in STAGES:raise ValueError('Unknown developmental stage')
    return 'identity'+('' if stage=='adult' else '_'+stage)+'.npz'

def norm(z):
    z=z.astype('f4',copy=False);z=z-z.mean(axis=1,keepdims=True)
    return z/np.maximum(np.linalg.norm(z,axis=1,keepdims=True),1e-8)

def fit(means,meta,g):
    groups=meta.groupby(['study','label'],observed=True,sort=True).indices
    proto=np.stack([means[ix].mean(axis=0) for ix in groups.values()])
    rows=pd.DataFrame(list(groups),columns=['study','label'])
    count=meta.groupby('label').agg(units=('uid','nunique'),n=('cells','sum'))
    valid=set(count.index[(count.units>=2)&(count.n>=12)])
    keep=rows.label.isin(valid).to_numpy();proto=proto[keep];rows=rows[keep]
    group=rows.groupby('label',sort=True).indices
    if len(group)<2:raise ValueError('insufficient reference labels')
    types=np.array(list(group),dtype=str)
    centers=np.stack([proto[ix].mean(axis=0) for ix in group.values()])
    classes=np.array([PARENT[t] for t in types])
    global_mean=centers.mean(0)
    # Shared and within-lineage signal. Select genes afresh for every fold.
    features=[]
    for i,t in enumerate(types):
        local=centers[classes==classes[i]].mean(0)
        contrast=(centers[i]-.55*local-.45*global_mean)/np.sqrt(.04+global_mean)
        features.extend(np.argsort(-contrast,kind='stable')[:40])
    sel=np.unique(features)
    w=1/np.sqrt(.08+global_mean[sel])
    return dict(genes=np.asarray(g[sel],dtype=str),means=proto[:,sel].astype('f4'),weights=w.astype('f4'),
                labels=rows.label.to_numpy(dtype=str),study=rows.study.to_numpy(dtype=str),types=types)

def fit_refiners(model,x,genes,val,stage):
    """Study-balanced ridge logistic discriminants conditional on the top lineage."""
    from sklearn.linear_model import LogisticRegression
    ix=genes.get_indexer(model['genes'])
    modtypes=model['types']
    for k in CLASSES:
        if stage=="fetal" and k!="Epithelial":continue
        tag=np.array([t for t in modtypes if PARENT[t]==k])
        if len(tag)<3:continue
        sel=val.l2.isin(tag).to_numpy()
        if not sel.any():continue
        v=val.loc[sel]
        w=1./v.groupby(['study','l2','uid']).uid.transform('size').to_numpy()
        w/=v.groupby(['study','l2']).uid.transform('nunique').to_numpy()
        w/=v.groupby('l2').study.transform('nunique').to_numpy()
        # Temper small-cell-block weights to reduce leverage of rare noisy labels.
        w=np.sqrt(w)
        sub=x[sel][:,ix]
        lr=LogisticRegression(C=.08,max_iter=2000,tol=5e-5).fit(sub,v.l2.to_numpy(),sample_weight=w/w.mean())
        if not np.array_equal(tag,lr.classes_):raise ValueError('classifier ordering')
        model[k+'_coef']=lr.coef_.astype('f4')
        model[k+'_bias']=lr.intercept_.astype('f4')
        model[k+'_fill']=np.asarray(sub.mean(0)).ravel().astype('f4')

def refine(model,q,ok,types,cls,l1,initial):
    from scipy.special import softmax
    scores=initial.copy()
    for k in CLASSES:
        if k+'_coef' not in model:continue
        rows=np.flatnonzero(l1==k)
        cols=np.flatnonzero(cls==k)
        if not len(rows):continue
        coef=model[k+'_coef']
        logits=q[rows]@coef[:,ok].T+model[k+'_bias']
        if not ok.all():logits+=model[k+'_fill'][~ok]@coef[:,~ok].T
        scores[np.ix_(rows,cols)]=softmax(logits,axis=1)
    return scores


def discriminate(x,genes,model,source_calls=False):
    loc=pd.Index(genes).get_indexer(model['genes']);ok=loc>=0
    if ok.mean()<.7:raise ValueError(f'Insufficient human identity features {ok.sum()}/{len(ok)}; need 70%')
    q=x[:,loc[ok]]
    q=q.toarray() if sparse.issparse(q) else q
    w=model['weights'][ok]
    raw=norm(q*w)@norm(model['means'][:,ok]*w).T
    types=model['types'];labels=model['labels']
    scores=np.column_stack([raw[:,labels==t].mean(1) for t in types])
    cls=np.array([PARENT[t] for t in types])
    win=scores.argmax(1); rows=np.arange(len(win))
    l1=cls[win];l2=types[win];peak=scores[rows,win]
    same=cls[None,:]==l1[:,None]
    other=np.where(same,-1.,scores)
    initial=scores
    scores=refine(model,q,ok,types,cls,l1,initial)
    win=np.where(same,scores,-1.).argmax(1)
    l2=types[win]
    refined_peak=scores[rows,win]
    runner=np.where(same,scores,-1.)
    runner[rows,win]=-1.
    data={'l1_top':l1,'l2_top':l2,'l1_similarity':peak,'similarity':refined_peak,'l1_gap':peak-other.max(1),
          'l2_gap':refined_peak-runner.max(1),'l2_runner_up':np.where(same.sum(1)>1,types[runner.argmax(1)],'none')}
    if source_calls:
        for k in CLASSES:data['lineage_'+k]=initial[:,cls==k].max(1,initial=-1)
        num=np.zeros(len(win),int);den=np.zeros(len(win),int)
        for study in np.unique(model['study']):
            ix=model['study']==study;names=labels[ix];s=raw[:,ix]
            best=names[s.argmax(1)];data[study+'_top']=best;data[study+'_similarity']=s.max(1)
            available=[t for t in names if sum(PARENT[z]==PARENT[t] for z in names)>1]
            comparable=np.isin(l2,available)
            num+=comparable&(best==l2);den+=comparable
        data.update(comparable_studies=den,agreeing_studies=num,agreement=np.divide(num,den,out=np.full(len(win),np.nan),where=den>0))
    return pd.DataFrame(data),initial

def select_rule(m,level,label):
    positive=m[level].to_numpy()==label
    called=m[level+'_top'].to_numpy()==label
    # Reject candidates that cannot be calibrated across donors.
    m0=m[positive]
    row=dict(level=level,label=label,n_true=int(positive.sum()),n_called=int(called.sum()),
             units=m0.uid.nunique(),sources=m0.study.nunique(),studies=','.join(sorted(m0.study.unique())),
             min_similarity=2.,min_gap=2.,enabled=False,accepted=0,precision=np.nan,recall=0.)
    if called.sum()<10 or positive.sum()<10 or row["units"]<3 or not (positive&called).any():return row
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


def aligned(src,g,x):
    """Select the same ordered features for all classifiers."""
    loc=src.get_indexer(g)
    if np.min(loc)<0:raise ValueError('Missing training features')
    return x[:,loc]

def target(k,stage):
    k=MERGE.get(k,k)
    if stage=='fetal' and k in ('gCap','aCap'):return 'Capillary_EC'
    if stage!='adult':
        k=FAMILY.get(k,k) if k in ['Classical_monocyte','Nonclassical_monocyte','AM','IM','MoMac','cDC1','cDC2','pDC'] else k
    return k

def training(root,stage,sets):
    from profiles import read_blocks,sample
    records=[];genes=None
    for ds in sets:
        a,q=read_blocks(root,ds)
        sel=q.role.eq('train')&q.stage.eq(stage)&q.kept
        if not sel.any():continue
        if not ((q.condition[sel]=='Healthy')&(q.tumor[sel]=='no')&(q.unit_type[sel]=='donor')).all():
            raise ValueError('invalid anchor '+ds)
        q['label']=q.l2.map(lambda k:target(k,stage))
        sel&=~q.label.isin(SKIP)&~q.kind.isin(['transition','state'])
        if not sel.any():continue
        sel&=q.cells>=3
        records.append((ds,q,sel))
        genes=a.var_names if genes is None else genes.intersection(a.var_names)
    if not records:raise ValueError(stage+' missing training cohorts')
    y=pd.concat([q[sel] for _,q,sel in records])
    fine={FAMILY[k] for k in y.label if k in FAMILY}
    genes=genes[~genes.str.match(BLOCK)&~genes.isin(EXCLUDED)]
    if len(genes)<5000:raise ValueError(stage+' sparse gene intersection')
    arrays=[];meta=[];cells=[];matrix=[]
    for ds,q,sel in records:
        a,_=read_blocks(root,ds);sel=sel&~q.label.isin(fine)
        x,g,m=sample(root,ds,q)
        use=m.block.isin(q.index[sel])
        v=m.loc[use,['block','unit','cohort','label','assay']].copy()
        v.columns=['block','uid','study','l2','assay'];v['l1']=v.l2.map(PARENT)
        v['cell_id']=v.index
        cells.append(v);matrix.append(aligned(g,genes,x[use.to_numpy()]))
        sub=q.loc[sel].copy()
        mu=aligned(a.var_names,genes,a.X[sel.to_numpy()])
        for (u,t),ix in sub.groupby(['unit','label']).indices.items():
            h=sub.iloc[ix]
            arrays.append(np.average(mu[ix].toarray(),axis=0,weights=h.cells.to_numpy(dtype='f4')))
            meta.append(dict(study=h.cohort.iloc[0],uid=u,label=t,cells=int(h.cells.sum()),dataset=ds))
    meta=pd.DataFrame(meta);val=pd.concat(cells,ignore_index=True)
    mtx=sparse.vstack(matrix,format='csr')
    rng=np.random.default_rng(541)
    # Equal per-donor-per-type validation cap, including across library repeats.
    ix=np.sort(np.concatenate([rng.choice(j,min(len(j),100),replace=False) for j in val.groupby(['uid','l2']).indices.values()]))
    val=val.iloc[ix].reset_index(drop=True)
    if val.cell_id.duplicated().any():raise ValueError('overlapping validation cells')
    print('training',stage,len(genes),len(val),meta.groupby('study').uid.nunique().to_dict(),flush=True)
    return np.stack(arrays),meta,genes,mtx[ix],val

def metrics(rr,mode,stage):
    output=[]
    for level in ['l1','l2']:
        y='actual_'+level
        for study,h in rr.groupby('study'):
            for k in sorted((set(h[y])|set(h[level]))-{'unknown'}):
                tp=int((h[y].eq(k)&h[level].eq(k)).sum());n=int(h[y].eq(k).sum());p=int(h[level].eq(k).sum())
                rej=int((h[y].eq(k)&h[level].eq('unknown')).sum())
                output.append(dict(stage=stage,level=level,label=k,held_out=mode,study=study,actual=n,called=p,correct=tp,
                    rejected=rej,precision=tp/p if p else np.nan,recall=tp/n if n else np.nan,
                    eligible_label=level=='l1' or bool(n and h.loc[h[y].eq(k),'supported'].all())))
    return pd.DataFrame(output)

def train(root,out,stage,sets):
    # The optimizer is sensitive to floating-point reduction order. Pin BLAS to the
    # release settings used for each stage, including the held-out calibrations.
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1 if stage=='pediatric' else 2,user_api='blas'):
        return _train(root,out,stage,sets)

def _train(root,out,stage,sets):
    from sources import tab
    protect_outputs(out,root/'calibration')
    out.mkdir(exist_ok=True,parents=True)
    mu,m,g,x,val=training(root,stage,sets)
    full=fit(mu,m,g)
    if stage in ('adult','fetal'):fit_refiners(full,x,g,val,stage)
    if set(full['genes'])&EXCLUDED:raise ValueError('marker leakage')
    np.savez_compressed(out/filename(stage),**full)
    m['stage']=stage
    uid2fold={}
    for i,(study,u) in enumerate(m.groupby('study').uid.unique().items()):
        uid2fold.update({d:(j+i)%5 for j,d in enumerate(sorted(u))})
    m['donor_fold']=m.uid.map(uid2fold)
    val['donor_fold']=val.uid.map(uid2fold)
    tab(m,out/(stage+'.training.tsv.gz'))
    if m.study.nunique()<2:raise ValueError(stage+': at least two studies required')
    streams={}
    for field in ['donor_fold','study']:
        parts=[]
        for group,idx in val.groupby(field).indices.items():
            keep=m[field]!=group
            model=fit(mu[keep],m.loc[keep],g)
            if stage in ('adult','fetal'):
                inside=val[field].ne(group)
                fit_refiners(model,x[inside.to_numpy()],g,val.loc[inside],stage)
            for start in range(0,len(idx),2048):
                ix=idx[start:start+2048]
                p,_=discriminate(x[ix],g,model)
                p.index=ix;p['supported']=val.loc[ix,'l2'].isin(model['types'])
                parts.append(p)
        streams[field]=val.join(pd.concat(parts,verify_integrity=True))
    oof=streams['donor_fold']
    rules=pd.DataFrame([select_rule(oof,l,k) for l,ks in [('l1',CLASSES),('l2',full['types'])] for k in ks])
    tests=[]
    for field,h in streams.items():
        rr=apply_calls(h.rename(columns={'l1':'actual_l1','l2':'actual_l2'}),rules)
        tab(rr,root/'calibration'/f'{stage}.oof.{field}.tsv.gz')
        tests.append(metrics(rr,field,stage))
    tests=pd.concat(tests,ignore_index=True)
    tab(tests,out/(stage+'.transfer.tsv'))
    sv=tests[tests.held_out.eq('study')&tests.eligible_label&tests.actual.gt(0)].groupby(['level','label']).agg(
        tested_studies=('study','nunique'),held_correct=('correct','sum'),held_total=('actual','sum')).reset_index()
    rules=rules.merge(sv,how='left',on=['level','label'])
    rules['transfer_recall']=rules.held_correct/rules.held_total
    rules['evidence']=np.select([~rules.enabled,rules.tested_studies.fillna(0)<2,rules.transfer_recall.fillna(0)<.3],
        ['unresolved','within_source_only','weak_transfer'],default='cross_study')
    rules['stage']=stage
    rules.to_csv(out/(stage+'.calibration.tsv'),sep='\t',index=False)
    print(rules[['label','units','precision','recall','transfer_recall','evidence']].round(3).to_string(index=False),flush=True)
    return rules
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path);p.add_argument('stage',choices=STAGES)
    p.add_argument('datasets',nargs='+');args=p.parse_args()
    train(args.root,args.out,args.stage,args.datasets)
