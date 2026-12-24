"""Descriptive calibration among sibling labels only. Signatures remain within-study."""
from pathlib import Path
from collections import defaultdict
import argparse
import numpy as np
import pandas as pd
from ref_store import protect_outputs,read,dump
from profiles import sample,read_blocks
from score_states import component_set,ranked_block,eligible
from taxonomy import FAMILY
from identity_model import target
from sources import tab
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


def calibrate(root,out):
    protect_outputs(out)
    dsets=defaultdict(lambda:defaultdict(list))
    cal=pd.read_table(out/'calibration.tsv')
    for r in read(out/'registry.json'):
        if r['rankable'] and r['stage']!='unknown':
            dsets[r['dataset']][r['comparison']].append(r)
    results=[];audit=[]
    for ds,groups in dsets.items():
        _,q=read_blocks(root,ds)
        x,g,m=sample(root,ds,q)
        for key,records in groups.items():
            if len(records)<2:continue
            first=records[0];stage=first['stage']
            names=[a['original'] for a in records]
            parent=target(first['parents'][0],stage)
            if len(set(names))!=len(names):raise ValueError('type collision '+key)
            sel=m.stage.eq(stage)&m.assay.eq(first['assay'])&m.condition.eq(first['condition'])&m.source_label.isin(names)
            v=m.loc[sel];rows=np.flatnonzero(sel)
            W,coverage=component_set(g,records,1500)
            if not len(v):raise ValueError('empty comparison')
            st=np.vstack([(ranked_block(x[rows[i:i+400]],1500)@W).toarray() for i in range(0,len(rows),400)])
            st=st[:,::2]-st[:,1::2]
            y=pd.Index(names).get_indexer(v.source_label);units=v.unit.to_numpy()
            if np.any(y<0):raise ValueError('bad member')
            z=np.zeros_like(st)
            for u in np.unique(units):
                take=units==u;ref=st[~take]
                if len(ref):z[take]=(st[take]-ref.mean(0))/np.maximum(ref.std(0),.005)
            guess=z.argmax(1);scores=z.max(1);margin=scores-np.partition(z,-2,axis=1)[:,-2]
            possible=cal.loc[(cal.stage==stage)&cal.level.eq('l2')&cal.evidence.eq('cross_study'),'label']
            parent_ok=bool(eligible(parent,possible.to_numpy()).any())
            group=dict(key=key,model=first['model'],dataset=ds,stage=stage,parent=parent,grade=first['grade'],
                ids=[r['id'] for r in records],location=st.mean(0).tolist(),scale=np.maximum(st.std(0),.005).tolist(),
                enabled=[],min_score=[],min_gap=[])
            for i,r in enumerate(records):
                valid,lo,gap,n,tp=choose(i,y,scores,margin,guess,units)
                group['enabled'].append(bool(valid and coverage.usable.all() and parent_ok))
                group['min_score'].append(lo);group['min_gap'].append(gap)
                audit.append(dict(key=key,id=r['id'],original=r['original'],calibrated=group['enabled'][-1],
                     cells=int((y==i).sum()),donors=len(set(units[y==i])),positives=tp,calls=n,precision=tp/n if n else None,
                     recall=tp/max(1,int((y==i).sum())),min_score=lo,min_gap=gap,parent_eligible=parent_ok,
                     limitation='Within-study markers; leave-donor scaling only.'))
            results.append(group)
    dump(out/'subtypes.json',results)
    tab(pd.DataFrame(audit),out/'subtype_calibration.tsv')
    print('comparisons',len(results),'calibrated',sum(sum(g['enabled']) for g in results),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();calibrate(a.root,a.out)
