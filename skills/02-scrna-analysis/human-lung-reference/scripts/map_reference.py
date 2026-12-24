"""Map fixed RNA using the compact study-balanced classifiers. No graph or condition inputs."""
import argparse, json, sys
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import sparse
from identity_model import discriminate,apply_calls
from taxonomy import PARENT,CLASSES,HOLD
from sources import symbols,normalize
from prepare_symbols import validate_species,safe_counts,EMPTY
from identity_model import filename,STAGES

def input_matrix(path,layer='counts'):
    import anndata as ad
    a=ad.read_h5ad(path,backed='r')
    try:
        ids=a.obs_names.copy();genes=a.var_names.copy()
        validate_species(a)
        genes=genes.str.strip()
        unresolved=genes.str.match(r'^ENSG[0-9]+') | genes.isin(EMPTY)
        if unresolved.any():
            raise ValueError(f'{int(unresolved.sum())} features without human gene symbols. Run prepare_symbols.py on counts with the matching --gene-table or --var-column. After confirming annotation use --from-names for remaining placeholders.')
        if len(genes)<3000:raise ValueError('Require full RNA features, not marker panel or selected HVGs')
        if layer in ('counts','log1p'):arr=a.X
        else:
            key=layer.removeprefix('layer:')
            if key not in a.layers:raise ValueError('Missing raw count layer '+key)
            arr=a.layers[key]
        x=arr[:]
        if not sparse.issparse(x):x=sparse.csr_matrix(x)
        if layer=='log1p' and not genes.is_unique:raise ValueError('merge duplicate symbols before normalization')
        x=x.tocsr()
        if layer!='log1p':
            safe_counts(x)
        elif x.data.min(initial=0)<0 or not np.isfinite(x.data).all():
            raise ValueError('Expected finite, nonnegative log1p RNA values')
        x.sum_duplicates();x.eliminate_zeros()
        if layer=='log1p':
            totals=np.expm1(x.astype('f4')).sum(axis=1).A1
            if not np.allclose(totals[totals>0],1e4,rtol=.05):raise ValueError('Expected log1p CP10K in X')
        x,genes=symbols(x.astype('f4',copy=False),genes,layer=='log1p')
        if x.data.min(initial=0)<0 or not np.isfinite(x.data).all():raise ValueError('non-negative unintegrated RNA required')
        if layer!='log1p':x=normalize(x)
        return x,genes,ids
    finally:a.file.close()

def run(x,g,ids,pack,out,stage='adult'):
    from ref_store import verify, protect_outputs
    protect_outputs(out)
    verify(pack)
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    rules=pd.read_csv(pack/'calibration.tsv',sep='\t')
    rules=rules.loc[rules.stage.eq(stage)]
    with np.load(pack/filename(stage),allow_pickle=False) as archive:
        model=dict(archive)
    support=rules[rules.level=='l2'].set_index('label').evidence
    chunks=[];scores=[]
    for lo in range(0,len(ids),3000):
        p,z=discriminate(x[lo:lo+3000],g,model,True)
        chunks.append(p);scores.append(z)
    d=apply_calls(pd.concat(chunks,ignore_index=True),rules)
    d.index=pd.Index(ids,name='cell_id')
    d['stage']=stage
    d['tier']=d.l2_top.map(support)
    d['reference_parent']=d.l1
    d['reference_label']=d.l2.where(d.tier=='cross_study','unknown')
    d['reference_reason']=d.l2_reason.where(d.l2.eq('unknown')|d.tier.eq('cross_study'),d.tier)
    # Report external performance next to the observed label counts, without changing any call.
    ext=pd.read_table(pack/'external_labels.tsv')
    ext=ext.loc[(ext.stage==stage)&(ext.level=='l2')].copy()
    ext['query_cells']=ext.label.map(d.reference_label.value_counts()).fillna(0).astype(int)
    ext.to_csv(out/'external_evidence.tsv',sep='\t',index=False,float_format='%.7g')
    s=np.vstack(scores)
    d['score_method']=d.l1_top.map({k:'within-lineage logistic probability' if k+'_coef' in model else 'centroid correlation' for k in CLASSES})
    d.to_csv(out/'assignments.tsv.gz',sep='\t',float_format='%.8g')
    v={str(k):s[:,j] for j,k in enumerate(model['types'])}
    for k in CLASSES:
        v[k]=d['lineage_'+k].to_numpy()
    v.update({'Similarity':d.l1_similarity.to_numpy(),'L2_score':d.similarity.to_numpy(),'L1_margin':d.l1_gap.to_numpy(),'L2_margin':d.l2_gap.to_numpy()})
    me=[];held={}
    for k in model['types']:
        genes=HOLD.get(k,'').split()
        covered=[t for t in genes if t in g]
        if covered:held['heldout_'+k]=np.asarray(x[:,g.get_indexer(covered)].mean(1)).ravel()
        me.append([k,','.join(genes),','.join(covered)])
    pd.DataFrame(held,index=d.index).to_csv(out/'heldout.tsv.gz',sep='\t',float_format='%.7g')
    pd.DataFrame(me,columns=['label','heldout','detected_features']).to_csv(out/'marker_coverage.tsv',sep='\t',index=False)
    np.savez_compressed(out/'identity_scores.npz',genes=np.array(list(v)),values=np.column_stack(list(v.values())).astype('f4'),
                        cells=np.asarray(ids,dtype=str))
    qc=dict(stage=stage,species='Homo sapiens',cells=len(d),features=len(g),identity_features=len(model['genes']),available=int(np.isin(model['genes'],g).sum()),
            missing=list(map(str,model['genes'][~np.isin(model['genes'],g)])),l1=d.l1.value_counts().to_dict(),
            l2=d.l2.value_counts().to_dict(),reference_label=d.reference_label.value_counts().to_dict())
    if (pack/'manifest.json').exists():
        import hashlib
        qc['version']=json.loads((pack/'manifest.json').read_text())['version']
        qc['manifest_sha256']=hashlib.sha256((pack/'manifest.json').read_bytes()).hexdigest()
    (out/'mapping.json').write_text(json.dumps(qc,indent=2,ensure_ascii=False))
    print(qc['reference_label'],flush=True)
    return d
def main():
    from ref_store import resolve
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--layer',default='counts',help='counts for X counts, log1p for normalized X, otherwise a raw count layer name (layer:counts for the named counts layer)')
    p.add_argument('--stage',choices=STAGES,default='adult')
    p.add_argument('--reference');p.add_argument('--version')
    a=p.parse_args();base=resolve(a.reference,a.version)
    if (a.out/'assignments.tsv.gz').exists():p.error('select an empty mapping destination')
    if a.stage=='adult':
        print('Adult L2 does not include neutrophils. Check possible monocyte confusion with review_myeloid.py after scoring.',file=sys.stderr)
    run(*input_matrix(a.input,a.layer),base,a.out,a.stage)
    from ref_store import read,dump,digest
    qc=read(a.out/'mapping.json')
    qc.update(layer=a.layer,input_sha256=digest(a.input),assignments_sha256=digest(a.out/'assignments.tsv.gz'))
    dump(a.out/'mapping.json',qc)
if __name__=='__main__':main()
