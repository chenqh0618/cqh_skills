"""Aggregate animal-level carrier counts with both mouse-equal and pooled frequencies."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from common import Profile,check,digest,json_out,read_json
from hotspot_counts import LEVELS,COHORTS,METRICS
from summarize import get,put


def load_counts(p):
    meta=get(p.project/p.cfg['sample_info']).reset_index(drop=True)
    check(meta['sample'].is_unique,'Duplicate animal metadata')
    animals=meta['sample'].tolist()
    arrays,unit_counts,refs,receipts={},{},{},{}
    seen=set()
    for lib,info in p.libs.items():
        directory=p.cache/lib
        done=read_json(directory/'hotspot_counts.json')
        file=directory/'hotspot_counts.npz'
        check(digest(file)==done['result_sha256'],f'{lib}: hotspot cache mismatch')
        receipts[lib]=dict(sqlite_sha256=done['stamp']['database_sha256'],run=done['stamp']['run_signature'],
                           evidence_sha256=done['stamp']['inputs'],counts_sha256=done['result_sha256'])
        ref=done['stamp']['reference']; tar=info['target'].upper()
        check(ref==p.reference(lib) and done['stamp']['samples']==info['samples'],f'{lib}: bad target/sample reference')
        if tar not in arrays:
            refs[tar]=ref
            dims=(len(animals),len(LEVELS),len(COHORTS))
            arrays[tar]=np.zeros((*dims,len(METRICS),len(ref)),dtype=np.int64)
            unit_counts[tar]=np.zeros(dims,dtype=np.int64)
        check(ref==refs[tar],f'{lib}: mixed reference sequences')
        with np.load(file) as data:
            for k,sample in enumerate(info['samples']):
                check((sample,tar) not in seen and sample in animals,f'{sample}/{tar}: non-unique mapping')
                seen.add((sample,tar))
                i=animals.index(sample)
                arrays[tar][i]=data['counts'][:,:,k]
                unit_counts[tar][i]=data['units'][:,:,k]
    check(len(seen)==len(meta)*len(arrays),'Incomplete animal-target grid')
    return meta,refs,arrays,unit_counts,receipts


def animal_references(p,meta):
    """References in precisely the animal order used by the count arrays."""
    by_key={(s,p.libs[lib]['target'].upper()):ref for lib in p.libs for s,ref in p.sample_references(lib).items()}
    return {t:[by_key[s,t] for s in meta['sample']] for t in sorted({k[1] for k in by_key})}


def group_members(meta):
    yield 'overall','all',list(meta.index)
    for mode,keys in [('sample',['sample']),('condition',['treat']),('time',['treat_time']),
                      ('time_condition',['treat_time','treat'])]:
        for key,rows in meta.groupby(keys,sort=False):
            yield mode,' / '.join(map(str,key if isinstance(key,tuple) else (key,))),list(rows.index)


def summary_parts(meta,ref,arr,target,sample_refs=None):
    # arr axes: animal, layer, cohort, metric, reference position.
    pos=np.arange(1,len(ref)+1)
    ref_array=np.asarray([list(seq) for seq in (sample_refs or [ref]*len(meta))])
    for mode,label,indices in group_members(meta):
        letters=ref_array[indices]
        composition={b:(letters==b).sum(axis=0) for b in 'ACGT'}
        bases=['/'.join(b for b in 'ACGT' if composition[b][j]) for j in range(len(ref))]
        cg=(letters=='C')|(letters=='G')
        subset=arr[indices]
        for layer_i,layer in enumerate(LEVELS):
            for cohort_i,cohort in enumerate(COHORTS):
                cube=subset[:,layer_i,cohort_i]
                den=cube[:,0]
                covered_mice=(den>0).sum(axis=0)
                covered_units=den.sum(axis=0)
                for i,(mutation,coords) in enumerate([('all','anchor'),('all','affected'),('lineage','SNV')],1):
                    num=cube[:,i]
                    carriers=num.sum(axis=0)
                    ratios=np.divide(num,den,out=np.zeros(den.shape),where=den>0)
                    mean=np.divide(ratios.sum(axis=0),covered_mice,out=np.full(len(ref),np.nan),where=covered_mice>0)
                    pooled=np.divide(carriers,covered_units,out=np.full(len(ref),np.nan),where=covered_units>0)
                    yield pd.DataFrame(dict(grouping=mode,group=label,target=target,layer=layer,cohort=cohort,
                        mutation=mutation,coordinate=coords,pos=pos,ref=bases,group_mice=len(indices),
                        **{'ref_'+b+'_mice':v for b,v in composition.items()},lineage_eligible_mice=(cg & (den>0)).sum(axis=0),
                        covered_mice=covered_mice,mutant_mice=(num>0).sum(axis=0),covered_units=covered_units,
                        mutant_units=carriers,mouse_mean_frequency=mean,pooled_frequency=pooled))


def run(p):
    meta,refs,arrays,units,receipts=load_counts(p)
    per_animal=animal_references(p,meta)
    sample_qc=get(p.tables/'sample_target_qc.tsv').set_index(['sample','target'])
    sites=get(p.tables/'sites.tsv.gz').set_index(['sample','target','pos']).sort_index()
    cells=get(p.tables/'cell_target_qc.tsv.gz',usecols=['sample','target','status','reads','umis','C>T','G>A'])
    passed=cells[cells.status=='pass'].groupby(['sample','target']).agg(
        reads=('reads','sum'),umis=('umis','sum'),cells=('reads','size'),ct=('C>T','sum'),ga=('G>A','sum'))
    frames=[]; ranks=[]; totals={}; sample_names=meta['sample'].tolist()
    for tar,arr in arrays.items():
        ref=refs[tar]
        totals[tar]={}
        for layer_i,layer in enumerate(LEVELS):
            totals[tar][layer]=dict(zip(COHORTS,map(int,units[tar][:,layer_i].sum(axis=0))))
        for j,sample in enumerate(sample_names):
            k=(sample,tar)
            b=sites.loc[k].sort_index()
            cell=arr[j,2,0]
            check(np.array_equal(b.covered_cells,cell[0]) and np.array_equal(arr[j,2,0],arr[j,2,1]),f'{k}: cell denominators')
            check((cell[1]<=b[['SNV','INS','DEL']].sum(axis=1).to_numpy()).all()
                  and (cell[1]>=b[['SNV','INS','DEL']].max(axis=1).to_numpy()).all(),f'{k}: cell anchors')
            cut=passed.reindex([k],fill_value=0).iloc[0]
            check(cell[3].sum()==cut.ct+cut.ga,f'{k}: lineage cell SNVs')
            check(np.array_equal(units[tar][j,:,0],sample_qc.loc[k,['reads','umis','pass']].to_numpy()) and
                  np.array_equal(units[tar][j,:,1],cut[['reads','umis','cells']].to_numpy()),f'{k}: cohort totals')
            for l,layer in enumerate(LEVELS):
                for c,cohort in enumerate(COHORTS):
                    frames.append(pd.DataFrame(dict(sample=sample,condition=meta.at[j,'treat'],time=meta.at[j,'treat_time'],
                        target=tar,layer=layer,cohort=cohort,pos=b.index.to_numpy(),ref=list(per_animal[tar][j]),
                        in_analysis_interval=b.in_analysis_interval.to_numpy(),
                        cohort_units=int(units[tar][j,l,c]),**dict(zip(METRICS,arr[j,l,c])))))
    put(p,'hotspot_sample_counts.tsv.gz',pd.concat(frames,ignore_index=True))
    # Stream one group and definition at a time to avoid materializing ~1.6 M long rows in memory.
    import gzip
    outfile=p.tables/'hotspot_group_frequencies.tsv.gz'
    temp=outfile.with_suffix('.partial')
    import io
    first=True; nrows=0
    with temp.open('wb') as binary,gzip.GzipFile(filename='',fileobj=binary,mode='wb',compresslevel=2,mtime=0) as zipped,io.TextIOWrapper(zipped,encoding='utf-8',newline='') as out:
        for tar,arr in arrays.items():
            for f in summary_parts(meta,refs[tar],arr,tar,per_animal[tar]):
                f.to_csv(out,sep='\t',index=False,header=first,na_rep='NA',float_format='%.12g')
                first=False; nrows+=len(f)
                r=f.iloc[0]
                if r.grouping=='overall' and r.layer=='cell' and r.cohort=='stage':
                    eligible=f[f.lineage_eligible_mice>0] if r.mutation=='lineage' else f
                    ranked=eligible.dropna(subset=['mouse_mean_frequency']).sort_values(
                        ['mouse_mean_frequency','pos'],ascending=[False,True])
                    if len(ranked): ranks.append(ranked.iloc[0].to_dict())
    temp.replace(outfile)
    total_units={l:sum(x[l]['stage'] for x in totals.values()) for l in LEVELS}
    json_out(p.validation/'hotspots.json',dict(status='passed',units=totals,stage_totals=total_units,
             animal_targets=len(sample_qc),sample_rows=sum(map(len,frames)),group_rows=nrows,
             leading_cell_sites=ranks,libraries=receipts))


if __name__=='__main__':
    run(Profile(sys.argv[1]))
