"""Compare transferable identities, study-local subtypes and continuous RNA signals.

The scoring unit is a mouse/sample. Only a fixed, ordered set of cells can be used
across the embeddings of one job. No inference about ancestry is made.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import rankdata
from evaluation_metrics import cross_unit, vote, evaluate_space, classification

BROAD={'Blood_EC':['aCap','gCap','Venous_EC','Arterial_EC'],
 'Monocyte':['Classical_monocyte','Nonclassical_monocyte'],
 'Macrophage':['AM','IM'],'Secretory':['Club','Goblet'],
 'Fibroblast':['Alveolar_fibroblast','Adventitial_fibroblast','Peribronchial_fibroblast','Myofibroblast'],
 'Dendritic_cell':['cDC1','cDC2','pDC'],'T_cell':['CD4_T','CD8_T','GammaDelta_T','Treg'],
 'Smooth_muscle':['Airway_SMC','Vascular_SMC'],'Venous_EC':['Systemic_venous_EC','Pulmonary_venous_EC']}

def applicable(r,label):
    if not r['parents']:return True
    return any(k==label or label in BROAD.get(k,[]) or k in BROAD.get(label,[]) for k in r['parents'])

def corr(a,b):
    # Rank columns independently, with average ties. Constant features have no rho.
    z=rankdata(a,axis=0);u=rankdata(b,axis=0)
    z-=z.mean(0);u-=u.mean(0)
    den=np.sqrt((z*z).sum(0)*(u*u).sum(0))
    return np.divide((z*u).sum(0),den,out=np.full(a.shape[1],np.nan),where=den>0)

def load_panel(directory,pack,panel,scope):
    """Panel has unique cell_id, unit, label (empty string for unresolved) and parent."""
    import anndata as ad
    directory=Path(directory);pack=Path(pack)
    if not panel.cell_id.is_unique:raise ValueError('panel must contain unique IDs')
    meta=panel.reset_index(drop=True).copy()
    a=ad.read_h5ad(directory/'states.h5ad',backed='r')
    digest=hashlib.sha256((pack/'registry.json').read_bytes()).hexdigest()
    if a.uns['registry_sha256']!=digest:raise ValueError('reference scores use a different registry')
    if 'manifest_sha256' in a.uns and a.uns['manifest_sha256']!=hashlib.sha256((pack/'manifest.json').read_bytes()).hexdigest():
        raise ValueError('reference scores use different pack weights')
    ix=a.obs_names.get_indexer(meta.cell_id)
    if (ix<0).any() or not a.obs_names.is_unique:raise ValueError('Unmatched or duplicate cells')
    order=np.argsort(ix)
    x=a.X[ix[order],:][np.argsort(order)].astype('f8')
    ids=a.var_names
    a.file.close()
    registry={r['id']:r for r in json.loads((pack/'registry.json').read_text())}
    features=[];audit=[]
    for lab,sub in meta[meta.label.ne('')].groupby('label',sort=True):
        if sub.parent.nunique()!=1:raise ValueError('labels require a unique parent')
        keep=[]
        for j,id_ in enumerate(ids):
            r=registry[id_]
            if r['cellclass']!=sub.parent.iloc[0] or not applicable(r,lab):continue
            z=x[sub.index,j]
            reason=r['limit']
            if not np.isfinite(z).all():reason='source features missing'
            elif np.ptp(z)==0:reason='constant in population'
            elif len(z)<20 or sub.unit.nunique()<3:reason='fewer than 20 cells or 3 units'
            audit.append(dict(population=lab,id=id_,n_cells=len(z),n_units=sub.unit.nunique(),reason=reason))
            if not reason:keep.append(j)
        if keep:features.append((lab,sub.index.to_numpy(),np.asarray(keep,dtype=int)))
    cov=pd.DataFrame(audit)
    calls=pd.read_csv(directory/'subtypes.tsv.gz',sep='\t',keep_default_na=False,dtype=str,
                      usecols=['cell_id','comparison','model','dataset','parent','evidence','call'])
    subgroups=[];subaudit=[]
    for name,d in calls[calls.call.ne('unknown')].groupby('comparison'):
        if not d.cell_id.is_unique:raise ValueError('duplicate subtype call in one study context')
        a=d.set_index('cell_id').reindex(meta.cell_id).call
        keep=np.flatnonzero(a.notna().to_numpy()&meta.label.ne('').to_numpy()&meta.label.isin([d.parent.iloc[0]]+BROAD.get(d.parent.iloc[0],[])).to_numpy())
        y=a.to_numpy()[keep]
        units=meta.unit.to_numpy()[keep]
        eligible=[]
        for v in np.unique(y):
            if (y==v).sum()>=20 and len(set(units[y==v]))>=3:eligible.append(v)
        subaudit.append(dict(comparison=name,cells=len(y),labels=len(eligible),eligible=len(eligible)>=2))
        if len(eligible)<2:continue
        mask=np.isin(y,eligible)
        subgroups.append((name,keep[mask],y[mask],d.parent.iloc[0]))
    return dict(meta=meta,scope=scope,ids=ids.to_numpy(),x=x,registry=registry,features=features,
                coverage=cov,subgroups=subgroups,subaudit=pd.DataFrame(subaudit))

def compare_space(coords,payload,space,cfg,*,identity=True):
    """Results stay disaggregated. No averaging across treatment models or studies."""
    md=payload['meta'];k=cfg.get('k',20)
    metrics=[]
    def emit(metric,value,scope='summary',**detail):
        if 'stratum'in detail:detail['stratum']=json.dumps(detail['stratum'],sort_keys=True)
        metrics.append(dict(space=space,metric=metric,value=value,scope=scope,**detail))
    parents=md[md.label.ne('')].set_index('label').parent.to_dict()
    if identity:evaluate_space(coords,md,cfg,parents,emit)
    # Broad-lineage F1 is only meaningful in a joint multi-class embedding.
    known=np.flatnonzero(~md.parent.isin(['','unknown']).to_numpy())
    if not payload['scope'] and md.parent.iloc[known].nunique()>1:
        y=md.parent.to_numpy()[known];u=md.unit.to_numpy()[known]
        idx=cross_unit(coords[known],u,k);valid=idx[:,0]>=0
        if valid.any():
            classification(y[valid],vote(y,idx[valid]),u[valid],{n:'all' for n in set(y)},cfg,
                lambda metric,value,scope='summary',**d:emit('l1_'+metric,value,scope,**d))
        else:emit('l1_macro_f1',np.nan,reason='not enough cross-unit neighbors')
    else:emit('l1_macro_f1',np.nan,reason='single lineage input' if payload['scope'] else 'fewer than two assigned lineages')
    for name,ix,y,lab in payload['subgroups']:
        u=md.unit.to_numpy()[ix]
        idx=cross_unit(coords[ix],u,k)
        ok=idx[:,0]>=0
        if not ok.any():continue
        pred=vote(y,idx[ok])
        def subtype(metric,value,scope='summary',**d):
            if metric in ('macro_f1','f1','recall') and scope!='delete_unit':
                emit('subtype_'+metric,value,scope,comparison=name,**d)
        classification(y[ok],pred,u[ok],{s:lab for s in set(y)},cfg,subtype)
    details=[];effects=[]
    for lab,ix,cols in payload['features']:
        u=md.unit.to_numpy()[ix]
        nn=cross_unit(coords[ix],u,k);ok=nn[:,0]>=0
        if not ok.any():continue
        z=payload['x'][ix][:,cols]
        weights=sparse.csr_matrix((np.repeat(1./k,ok.sum()*k),
            (np.repeat(np.arange(ok.sum()),k),nn[ok].ravel())),shape=(ok.sum(),len(ix)))
        pred=weights@z
        obs=z[ok];unit=u[ok]
        sids=payload['ids'][cols]
        unit_rows=[]
        for owner in np.unique(unit):
            take=unit==owner;n=int(take.sum())
            rho=corr(obs[take],pred[take]) if n>=3 else np.full(len(cols),np.nan)
            a=obs[take].mean(0);b=pred[take].mean(0)
            details.append(pd.DataFrame(dict(space=space,population=lab,id=sids,unit=owner,cells=n,
                                             rho=rho,observed=a,predicted=b)))
            unit_rows.append((owner,a,b))
        contrast=cfg.get('contrast')
        if not contrast:continue
        factors=[*contrast.get('strata',[]),contrast['group']]
        design=md[['unit',*factors]].drop_duplicates()
        if not design.unit.is_unique:raise ValueError('independent unit has inconsistent treatment or strata')
        design=design.set_index('unit').loc[[r[0] for r in unit_rows]].reset_index()
        values=np.stack([r[1:] for r in unit_rows])
        splits=design.groupby(factors[:-1],sort=True).indices if len(factors)>1 else {'all':np.arange(len(design))}
        for group,positions in splits.items():
            treatment=design[contrast['group']].to_numpy()
            i=positions[treatment[positions]==contrast['test']]
            j=positions[treatment[positions]==contrast['control']]
            if min(len(i),len(j))<2:continue
            observed,reconstructed=values[i].mean(0)-values[j].mean(0)
            effects.append(pd.DataFrame(dict(space=space,population=lab,id=sids,stratum=str(group),n_test=len(i),n_control=len(j),
                observed=observed,reconstructed=reconstructed,delta=reconstructed-observed)))
    return (pd.DataFrame(metrics),
            pd.concat(details,ignore_index=True) if details else pd.DataFrame(columns=['space','population','id','unit','cells','rho','observed','predicted']),
            pd.concat(effects,ignore_index=True) if effects else pd.DataFrame(columns=['space','population','id','stratum','n_test','n_control','observed','reconstructed','delta']))

def rank_signals(states,effects,registry,min_units=3,rho_tolerance=.01):
    """Use only common mouse support for each signal across the compared spaces."""
    def empty():
        return (pd.DataFrame(columns=['population','id','space','rho','mean_abs_shift','units','model','study','dataset','grade','kind','name','rank']),
                pd.DataFrame(columns=['model','study','grade','population','space','rho','mean_abs_shift','programs','near_best','rank']))
    if not len(states):return empty()
    z=states.pivot(index=['population','id','unit'],columns='space',values='rho').dropna()
    pair=['population','id']
    agg=z.groupby(level=pair).mean()
    counts=z.groupby(level=pair).size()
    agg=agg.loc[counts>=min_units]
    if agg.empty:return empty()
    eff=effects.pivot(index=['population','id','stratum'],columns='space',values='delta').reindex(columns=agg.columns).dropna()
    shifts=eff.abs().groupby(level=pair).mean()
    ranks=agg.stack().rename('rho').reset_index()
    if len(shifts):ranks=ranks.join(shifts.stack().rename('mean_abs_shift'),on=pair+['space'])
    else:ranks['mean_abs_shift']=np.nan
    ranks=ranks.join(counts.rename('units'),on=pair)
    attrs=pd.DataFrame([{k:r[k] for k in ('id','model','study','dataset','grade','kind','name')} for r in registry.values()])
    ranks=ranks.merge(attrs,on='id',validate='many_to_one')
    ranks['rank']=ranks.groupby(pair).rho.rank(ascending=False,method='min')
    # Never count dozens of near-identical cluster signatures as separate studies.
    group=['model','study','grade','population','space']
    out=ranks.groupby(group).agg(rho=('rho','mean'),mean_abs_shift=('mean_abs_shift','mean'),programs=('id','nunique')).reset_index()
    ids=group[:-1]
    out['near_best']=out.rho>=out.groupby(ids).rho.transform('max')-rho_tolerance
    out=out.sort_values([*ids,'near_best','mean_abs_shift','rho','space'],ascending=[True]*len(ids)+[False,True,False,True])
    out['rank']=out.groupby(ids).cumcount()+1
    return ranks,out
