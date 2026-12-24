"""Frozen-model validation on public cohorts; no threshold estimation in this file."""
import argparse, csv,json
from pathlib import Path
import pandas as pd
import numpy as np
import anndata as ad
from taxonomy import PARENT,CLASSES,HOLD,FAMILY
from profiles import read_blocks,sample
from sources import tab,normalize
from identity_model import filename,STAGES,discriminate,apply_calls,target
from score_states import ranked_block,component_set
from ref_store import protect_outputs,read,digest
def evaluate(root,pack,out,ds,stage,mode='external'):
    # All reference annotations are used only after computing predictions.
    with np.load(pack/filename(stage),allow_pickle=False) as f:model=dict(f)
    rules=pd.read_table(pack/'calibration.tsv')
    rules=rules[rules.stage.eq(stage)]
    a=ad.read_h5ad(root/'processed'/(ds+'.h5ad'))
    meta=a.obs.copy()
    take=meta.role.eq(mode)&meta.stage.eq(stage)
    if not take.any():raise ValueError('empty test: '+ds)
    selected=np.flatnonzero(take)
    x=a.X[selected]
    g=a.var_names
    if a.uns['input_scale']=='counts':x=normalize(x)
    res=pd.concat([discriminate(x[i:i+2048],g,model)[0] for i in range(0,len(selected),2048)],ignore_index=True)
    res=apply_calls(res,rules)
    credible=rules.loc[(rules.level=='l2')&(rules.evidence=='cross_study'),'label']
    res['ref']=res.l2.where(res.l2.isin(credible),'unknown')
    m=meta.iloc[selected].reset_index(drop=True)
    from taxonomy import parent
    truth=m.source_label.astype(str).map(lambda k:parent(ds,k))
    res['actual_1']=truth.map(PARENT).fillna('unknown')
    res['actual_2']=truth.map(lambda k:target(k,stage))
    res['unit']=m.donor_id.astype(str);res['cell_id']=meta.index[selected];res['source_label']=m.source_label.astype(str)
    res['n_genes']=np.diff(x.indptr)
    res['library_id']=m.library_id.astype(str);res['assay']=m.assay.astype(str)
    res['stage']=stage;res['dataset']=ds
    res['condition']=m.condition.astype(str)
    res['feature_coverage']=np.isin(model['genes'],g).mean()
    tab(res,out/(ds+'.external.tsv.gz'))
    train=pd.read_table(pack/'training_blocks.tsv.gz')
    u=set((m.cohort.astype(str)+'|'+res.unit).tolist())
    if u&set(train.uid) or ds in train.dataset.values:raise ValueError(ds+' test overlaps training')
    tables=[];summary=[]
    for level,key,column in [('l1','actual_1','l1'),('l2','actual_2','ref')]:
        gold=CLASSES if level=='l1' else list(credible)
        ok=res[key].isin(gold)
        tested=res[ok]
        for group,t in [('Overall',tested),*list(tested.groupby('unit'))]:
            total=len(t);called=t[column]!='unknown'
            correct=t[column].eq(t[key])
            summary.append([ds,stage,level,group,int(ok.sum()) if group=='Overall' else total,
                int(len(res) if group=='Overall' else res.unit.eq(group).sum()),int(called.sum()),int(correct.sum()),
                float(correct.sum()/called.sum()) if called.any() else None,float(correct.mean()) if total else None,
                float(1-called.mean()) if total else None])
        for lab in gold:
            t=tested.loc[tested[key]==lab];called=tested[column].eq(lab)
            if not len(t) and not called.any():continue
            tp=t[column].eq(lab).sum()
            tables.append([ds,stage,level,lab,len(t),called.sum(),tp,t[column].eq('unknown').sum(),
                           tp/called.sum() if called.any() else None,tp/len(t) if len(t) else None,t.unit.nunique()])
        conf=res.groupby([key,column],observed=True).size().reset_index(name='cells')
        tab(conf,out/(ds+'.'+level+'.confusion.tsv'))
    return summary,tables

def smoke_test(root,pack,out):
    # These validation cohorts are outside the published three-study derivation.
    refs=[r for r in read(pack/'registry.json') if r['study']=='CessationMeta']
    records=[];units=[]
    for ds in ['Banovich','Madissoon2019','GSE171541','VieiraBraga','Lafyatis']:
        a,q=read_blocks(root,ds);x,g,m=sample(root,ds,q)
        W,cover=component_set(g,refs,1500)
        sel=m.condition.isin(['Healthy','NonTumor'])&m.stage.eq('adult')&m.smoking.isin(['current','never','former'])&m.kept
        x=x[sel.to_numpy()];md=m.loc[sel].copy()
        if not len(md):continue
        scores=np.vstack([(ranked_block(x[i:i+400],1500)@W).toarray() for i in range(0,x.shape[0],400)])
        v=scores[:,::2]-scores[:,1::2]
        for j,r in enumerate(refs):
            if not cover.usable.iloc[j]:continue
            t=r['parents'][0]
            # Restrict to direct homologous label matches. Do not compare pooled coarse lineages.
            if t in ('Epithelial_other','Immune_other','Stromal_other','Endothelial_other','Transitional_alveolar','Macrophage','Fibroblast','T_cell','DC','ILC'):continue
            conds=r['name'].split(' · ')[-1].split(' vs ')
            rows=md.l2.eq(t)&md.smoking.isin(conds)
            a0=md.loc[rows,['unit','smoking']].assign(score=v[rows.to_numpy(),j]).groupby(['unit','smoking']).score.agg(['mean','size']).reset_index()
            a0=a0[a0['size']>=15]
            vals=[a0.loc[a0.smoking==c,'mean'].to_numpy() for c in conds]
            if min(map(len,vals))<3:continue
            u,b=vals
            effect=u.mean()-b.mean()
            leave=np.r_[(u.sum()-u)/(len(u)-1)-b.mean(),u.mean()-(b.sum()-b)/(len(b)-1)]
            records.append([ds,r['id'],r['name'],t,len(u),len(b),effect,leave.min(),leave.max(),bool(leave.min()>0),
                            cover.positive_matched.iloc[j],cover.negative_matched.iloc[j]])
            for rec in a0.itertuples():units.append([ds,r['id'],rec.unit,rec.smoking,rec.mean,rec.size])
    tab(pd.DataFrame(records,columns='dataset id signature parent n_test n_ref delta min_leave_one max_leave_one positive_all_folds positive_genes negative_genes'.split()),out/'smoking_transfer.tsv')
    tab(pd.DataFrame(units,columns='dataset id unit smoking score cells'.split()),out/'smoking_units.tsv.gz')
    print('External smoking contrasts',len(records),flush=True)

def marker_tests(root,out):
    # A separate feature set, measured only. Use the underlying log-normalized expression not the signed scores.
    data=[]
    for path in sorted((root/'sample_profiles').glob('*.h5ad')):
        ds=path.stem
        a,m=read_blocks(root,ds)
        if not m.role.eq('train').any():continue
        for (stage,assay),ix in m.loc[m.role.eq('train')].groupby(['stage','assay']).groups.items():
            v=m.loc[ix].copy();v['label']=v.l2.map(lambda k:target(k,stage))
            for label,seq in HOLD.items():
                if not v.label.eq(label).any():continue
                gg=[k for k in seq.split() if k in a.var_names]
                if not gg:continue
                b=a[v.index,gg].X.toarray()
                for j,gene in enumerate(gg):
                    matched=[]
                    for u,idx in v.groupby('unit').indices.items():
                        d=v.iloc[idx];x=b[idx,j]
                        positive=d.label.eq(label).to_numpy()
                        rest=d.l1.eq(PARENT[label]).to_numpy()&~positive
                        if not positive.any() or not rest.any():continue
                        matched.append(np.average(x[positive],weights=d.cells[positive])-np.average(x[rest],weights=d.cells[rest]))
                    if matched:data.append((ds,stage,assay,label,gene,len(matched),np.mean(matched),np.mean(np.asarray(matched)>0)))
    tab(pd.DataFrame(data,columns='dataset stage assay l2 held_out_gene paired_donors mean_delta fraction_positive'.split()),out/'heldout_markers.tsv')

def validate(root,pack,out,external):
    protect_outputs(out)
    out.mkdir(exist_ok=True,parents=True)
    rows=[];labs=[]
    for name,stage in external:
        print('external',name,stage,flush=True)
        s,t=evaluate(root,pack,out,name,stage)
        rows.extend(s);labs.extend(t)
    z=pd.DataFrame(rows,columns='dataset stage level unit comparable total called correct precision recall rejection'.split())
    tab(z,out/'external_summary.tsv')
    tab(pd.DataFrame(labs,columns='dataset stage level label actual called correct rejected precision recall donors'.split()),out/'external_labels.tsv')
    print(z[z.unit=='Overall'].round(3).to_string(index=False),flush=True)
    marker_tests(root,out)
    smoke_test(root,pack,out)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('pack',type=Path);p.add_argument('out',type=Path)
    p.add_argument('tests',nargs='+',help='Dataset=stage')
    a=p.parse_args();validate(a.root,a.pack,a.out,[entry.split('=') for entry in a.tests])
