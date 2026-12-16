"""Calibrate mutually exclusive study-local subtypes on held-out publication blocks."""
import argparse,json
from pathlib import Path
from collections import defaultdict
import pandas as pd
import numpy as np
from taxonomy import source_frame,source_key,CLASS
from reconstruct import read_norm
from score_states import component_set,ranked_block
from ref_store import dump,read,protect_outputs
from concurrent.futures import ProcessPoolExecutor

def choose(k,y,score,gap,guess,units):
    ix=guess==k
    if not ix.any():return False,0.,0.,0,0
    v=score[ix];d=gap[ix]
    gold=y[ix]==k
    best=(-1,0)
    out=(False,0.,0.,0,0)
    if (y==k).sum()<10 or len(set(units[y==k]))<2:return out
    for a in np.unique(np.quantile(v,np.linspace(0,.95,22))):
        for b in np.unique(np.quantile(d,np.linspace(0,.95,22))):
            yes=(v>=a)&(d>=b)&(d>1e-7)
            tp=int((gold&yes).sum());n=int(yes.sum())
            if tp>=8 and tp>=.9*n and (tp,tp/n)>best and len(set(units[ix][yes&gold]))>=2:
                best=(tp,tp/n);out=(True,float(a),float(max(1.e-7,b)),n,tp)
    return out

def one(job):
    root,ds,pairs=job
    x,g,obs=read_norm(root/'processed'/f'{ds}.h5ad')
    cfg=[];audit=[]
    for (grade,model,parent),records in pairs:
        b='candidate' if grade=='candidate' or ds=='GSE211335' else 'original'
        md=source_frame(root,ds,b)
        if not obs.index.equals(md.index):raise ValueError(ds)
        names=[r['original'] for r in records]
        eligible=md[md.source_label.isin(names)&md.model.eq(model)]
        key='|'.join([model,ds,grade,parent])
        if not len(eligible):raise ValueError('empty '+key)
        rng=np.random.default_rng(744)
        idx=[]
        for v in eligible.groupby(['unit','source_label']).indices.values():
            idx.extend(rng.choice(v,min(len(v),120),replace=False))
        sub=eligible.iloc[idx]
        rows=md.index.get_indexer(sub.index)
        W,check=component_set(g,records,1500)
        if (rows<0).any():raise ValueError('bad indices')
        st=np.vstack([(ranked_block(x[rows[i:i+400]],1500)@W).toarray() for i in range(0,len(rows),400)])
        st=st[:,::2]-st[:,1::2]
        y=np.array([names.index(t) for t in sub.source_label]);units=sub.unit.to_numpy()
        z=np.zeros_like(st)
        for u in sorted(set(units)):
            take=units==u
            ref=st[~take]
            if len(ref):z[take]=(st[take]-ref.mean(0))/np.maximum(ref.std(0),.005)
        guess=z.argmax(1);scores=z.max(1);margin=scores-np.partition(z,-2,axis=1)[:,-2]
        group=dict(key=key,model=model,dataset=ds,parent=parent,grade=grade,ids=[r['id'] for r in records],
                   location=st.mean(0).tolist(),scale=np.maximum(st.std(0),.005).tolist(),enabled=[],min_score=[],min_gap=[])
        for i,r in enumerate(records):
            valid,lo,gap,n,tp=choose(i,y,scores,margin,guess,units)
            group['enabled'].append(bool(valid and check.usable.all()))
            group['min_score'].append(lo);group['min_gap'].append(gap)
            audit.append(dict(key=key,id=r['id'],original=r['original'],calibrated=group['enabled'][-1],cells=int((y==i).sum()),
                       positives=tp,calls=n,precision=tp/n if n else None,recall=tp/max(1,int((y==i).sum())),
                       min_score=lo,min_gap=gap,unit_kind=str(sub.unit_kind.iloc[0]),
                       limitation='Same study marker set. Held-out normalization only. Not an independent accuracy estimate.'))
        cfg.append(group)
    print(ds,len(cfg),sum(sum(c['enabled']) for c in cfg),flush=True)
    return cfg,audit

def fit(root,out,workers=3):
    protect_outputs(out)
    groups=defaultdict(lambda:defaultdict(list))
    for r in read(out/'registry.json'):
        if r['grade'] not in ['author','candidate'] or r['kind']!='subtype' or len(r['parents'])!=1 or not r['rankable']:continue
        parent=r['parents'][0];ds=r['dataset']
        if parent in ('CD4_T','CD8_T','GammaDelta_T','Treg'):parent='T_cell'
        if parent in ('Airway_SMC','Vascular_SMC'):parent='Smooth_muscle'
        groups[ds][(r['grade'],r['model'],parent)].append(r)
    jobs=[]
    for ds,items in groups.items():
        use=[(k,v) for k,v in items.items() if len(v)>=2]
        if use:jobs.append((root,ds,use))
    with ProcessPoolExecutor(workers) as pool: results=list(pool.map(one,jobs))
    cfg=[g for c,rows in results for g in c]
    dump(out/'subtypes.json',cfg)
    pd.DataFrame([a for _,rows in results for a in rows]).to_csv(out/'subtype_calibration.tsv',sep='\t',index=False)
    print('groups',len(cfg),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path);p.add_argument('--workers',type=int,default=3)
    a=p.parse_args();fit(a.root,a.out,a.workers)
