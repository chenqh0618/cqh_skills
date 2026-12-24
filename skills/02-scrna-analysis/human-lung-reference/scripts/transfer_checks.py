"""Freeze-first sensitivity checks in diseased and surgical material, reported separately."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import anndata as ad
from ref_store import read,protect_outputs
from taxonomy import CLASSES,PARENT,parent
from profiles import read_blocks,sample
from sources import tab,normalize
from identity_model import apply_calls,discriminate,filename,target
from score_states import ranked_block,component_set

# Exclude nested data and computational projections. Some studies also supplied healthy anchors.
SETS=['GSE136831','GSE171541','GSE173896','GSE131907','GSE171524','GSE135893',
      'Emphysema_immune','Emphysema_structural','Rustam_preT','GSE222374','BPD']
def secondary(root,pack,out):
    protect_outputs(out)
    out.mkdir(parents=True,exist_ok=True)
    cal=pd.read_table(pack/'calibration.tsv')
    stats=[];labels=[]
    for ds in SETS:
        stage='pediatric' if ds=='BPD' else 'adult'
        with np.load(pack/filename(stage),allow_pickle=False) as f:model=dict(f)
        rules=cal[cal.stage.eq(stage)]
        main=set(rules.loc[rules.level.eq('l2')&rules.evidence.eq('cross_study'),'label'])
        a=ad.read_h5ad(root/'processed'/(ds+'.h5ad'),backed='r')
        meta=a.obs
        ok=meta.stage.eq(stage)&meta.role.eq('support')&meta.annotation.eq('author')
        idx=np.flatnonzero(ok)
        if not len(idx):raise ValueError('No supplementary test '+ds)
        chunks=[]
        for j in range(0,len(meta),4096):
            keep=ok.iloc[j:j+4096].to_numpy()
            if not keep.any():continue
            x=a.X[j:j+4096][keep]
            if a.uns['input_scale']=='counts':x=normalize(x)
            chunks.append(discriminate(x,a.var_names,model)[0])
        a.file.close()
        p=apply_calls(pd.concat(chunks,ignore_index=True),rules)
        p['reference_label']=p.l2.where(p.l2.isin(main),'unknown')
        m=meta.iloc[idx].astype(str).reset_index(drop=True)
        if len(m)!=len(p):raise ValueError('row mismatch')
        base=m.source_label.map({k:parent(ds,k) for k in m.source_label.unique()})
        p['truth1']=base.map(PARENT).fillna('unknown')
        p['truth2']=base.map(lambda k:target(k,stage))
        p['source_label']=m.source_label;p['donor_id']=m.donor_id
        for (assay,cond,cancer),block in m.groupby(['assay','condition','tumor'],sort=True).indices.items():
            sel=p.iloc[block];n=len(sel)
            key=[ds,stage,assay,cond,cancer]
            for level,truth,ref,gold in [('l1','truth1','l1',set(CLASSES)),('l2','truth2','reference_label',main)]:
                comparable=sel[truth].isin(gold)
                s=sel.loc[comparable].copy()
                s['called']=s[ref].ne('unknown');s['correct']=s[ref].eq(s[truth])
                donor=s.groupby('donor_id').agg(n=('called','size'),calls=('called','sum'),tp=('correct','sum'))
                calls=int(s.called.sum());tp=int(s.correct.sum())
                stats.append(key+[level,n,sel.donor_id.nunique(),len(s),len(donor),calls,tp,tp/calls if calls else None,
                                  tp/len(s) if len(s) else None,(donor.tp/donor.n).median() if len(s) else None,
                                  int(sel.loc[~comparable,ref].ne('unknown').sum())])
                for lab,q in s.groupby(truth):
                    pred=s[ref].eq(lab).sum();hits=q.correct.sum()
                    labels.append(key+[level,lab,len(q),q.donor_id.nunique(),pred,hits,int((~q.called).sum()),
                                      hits/pred if pred else None,hits/len(q)])
        print('secondary',ds,len(p),flush=True)
    a0=['dataset','stage','assay','condition','tumor','level']
    tab(pd.DataFrame(stats,columns=a0+'total units comparable comparable_units called correct precision recall median_unit_recall noncomparable_called'.split()),
        out/'secondary_summary.tsv')
    tab(pd.DataFrame(labels,columns=a0+'label actual units predicted correct rejected precision recall'.split()),out/'secondary_labels.tsv')

def smoke_candidate(root,pack,out):
    """Transfer only. The new cell identities are predictions. Remove classifier genes in a sensitivity analysis."""
    protect_outputs(out)
    refs=[r for r in read(pack/'registry.json') if r['study']=='CessationMeta']
    with np.load(pack/filename('adult'),allow_pickle=False) as f:features=set(f['genes'])
    ds='GSE302339'
    a,q=read_blocks(root,ds);x,g,m=sample(root,ds,q)
    use=m.kept&m.stage.eq('adult')&m.smoking.isin(['never','current','former'])
    m=m.loc[use];x=x[use.to_numpy()]
    records=[];units=[]
    for setting in ['all_features','exclude_model_genes']:
        panel=[]
        for r in refs:
            entry=dict(r)
            if setting=='exclude_model_genes':
                for key in ['positive','negative']:entry[key]=[k for k in r[key] if k not in features]
            if len(entry['positive'])+len(entry['negative'])>=3:panel.append(entry)
        W,c=component_set(g,panel,1500)
        score=np.vstack([(ranked_block(x[i:i+400],1500)@W).toarray() for i in range(0,len(m),400)])
        score=score[:,::2]-score[:,1::2]
        for j,r in enumerate(panel):
            t=r['parents'][0]
            if not c.usable.iloc[j] or t in ['Epithelial_other','Immune_other','Stromal_other','Endothelial_other','Transitional_alveolar','Macrophage','Fibroblast','T_cell','DC','ILC']:continue
            pair=r['name'].split(' · ')[-1].split(' vs ')
            select=m.l2.eq(t)&m.smoking.isin(pair)
            d=m.loc[select,['cohort_arm','unit','smoking']].assign(score=score[select.to_numpy(),j])
            counts=d.groupby(['cohort_arm','unit','smoking']).score.agg(['mean','size']).reset_index()
            for arm,b in counts[counts['size']>=15].groupby('cohort_arm'):
                test,ref=[b.loc[b.smoking==k,'mean'].to_numpy() for k in pair]
                if min(len(test),len(ref))<3:continue
                if not b.unit.is_unique:raise ValueError('non-independent smoking strata')
                delta=test.mean()-ref.mean()
                folds=np.r_[(test.sum()-test)/(len(test)-1)-ref.mean(),test.mean()-(ref.sum()-ref)/(len(ref)-1)]
                records.append([ds,setting,arm,r['id'],r['name'],t,len(test),len(ref),delta,folds.min(),folds.max(),folds.min()>0,
                                c.positive_matched.iloc[j],c.negative_matched.iloc[j]])
                for v in b.itertuples():units.append([ds,setting,arm,r['id'],v.unit,v.smoking,v.mean,v.size])
    tab(pd.DataFrame(records,columns='dataset setting cohort_arm id signature parent n_test n_ref delta min_leave_one max_leave_one positive_all_folds positive_genes negative_genes'.split()),out/'smoking_projected.tsv')
    tab(pd.DataFrame(units,columns='dataset setting cohort_arm id unit smoking score cells'.split()),out/'smoking_projected_units.tsv.gz')
    print('secondary smoking',len(records),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['root','pack','out']:p.add_argument(name,type=Path)
    a=p.parse_args()
    secondary(a.root,a.pack,a.out)
    smoke_candidate(a.root,a.pack,a.out)
