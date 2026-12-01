"""Reconcile evidence at cell resolution before aggregating animal and cell-type results."""
from collections import Counter
from pathlib import Path
import shutil
import sys

import numpy as np
import pandas as pd

from common import Profile, check, digest, json_out, read_json
from events import SIX, SUBS, fold

KEY = ['sample','barcode']
TYPE = ['cellclass','celltype']
TARGETS = ['HMF9','HMF10']
CALLS = ['neither','hmf9_only','hmf10_only','both']
ARM = ['time','condition']
BURDENS = ['mut_0','mut_1','mut_2_4','mut_5_9','mut_10_19','mut_20plus']


def get(path, **opts):
    return pd.read_csv(path,sep='\t',**opts)


def put(p, name, data):
    data.to_csv(p.tables/name,sep='\t',index=False,na_rep='NA',float_format='%.9g',
                compression={'method':'gzip','compresslevel':2,'mtime':0} if name.endswith('.gz') else None)


def div(a,b):
    return a/b.where(b!=0)


def same(left,right,keys,cols):
    a = left.set_index(keys).sort_index()
    b = right.set_index(keys).sort_index()
    check(a.index.is_unique and b.index.is_unique and a.index.equals(b.index), f'Mismatched keys: {keys}')
    for col in cols:
        check(np.array_equal(a[col].to_numpy(),b[col].to_numpy()), f'Reconciliation failed: {col}')


def collect(p,name):
    return pd.concat([get(p.cache/l/(name+'.tsv.gz')) for l in p.libs],ignore_index=True)


def read_tables(p):
    paths = dict(annot=p.units['annotations']/'outputs/tables/cell_annotations.tsv.gz',
                 grid=p.units['annotations']/'outputs/tables/sample_celltype_counts.tsv',
                 sample=p.project/p.cfg['sample_info'],
                 dual=p.evidence/'outputs/tables/cell_hmf9_hmf10.tsv.gz',
                 calls=p.units['calls']/'outputs/tables/cell_barcode_calls.tsv.gz',
                 call_by_sample=p.units['calls']/'outputs/tables/sample_distribution.tsv',
                 totals=p.evidence/'outputs/tables/sample_target_summary.tsv',
                 flow=p.evidence/'outputs/tables/ccs_mix_read_flow.tsv',
                 recovery=p.units['distribution']/'outputs/tables/sample_cell_recovery.tsv',
                 lengths=p.units['distribution']/'outputs/tables/read_length_summary.tsv',
                 bins=p.units['distribution']/'outputs/tables/sample_cell_bins.tsv')
    inputs={k:dict(path=str(v.relative_to(p.project)) if v.is_relative_to(p.project) else str(v),
                   sha256=digest(v)) for k,v in paths.items()}
    for k in ('lengths','bins','recovery'):
        shutil.copyfile(paths[k],p.tables/paths[k].name)
    json_out(p.validation/'table_inputs.json',inputs)
    return paths


def stratify(base, grid, sums, extra):
    """Complete sample × type cells, then retain pooled counts with explicit grouping labels."""
    dims=['sample']+TYPE+extra
    full=grid.copy()
    if extra:
        full=full.merge(base[extra].drop_duplicates(),how='cross')
    size=base.groupby(dims,as_index=False,dropna=False)[sums].sum()
    annotated=full.merge(size,on=dims,how='left',validate='1:1')
    annotated[sums]=annotated[sums].fillna(0).astype('int64')
    nonempty=base[base.cellclass.notna()]
    def group(frame, keys):
        return frame.groupby(keys,as_index=False,dropna=False)[sums].sum()
    levels=[]
    for cohort,level,frame in [('whitelist','overall',group(base,['sample']+extra)),
                               ('annotated','overall',group(annotated,['sample']+extra)),
                               ('annotated','cellclass',group(annotated,['sample','cellclass']+extra)),
                               ('annotated','celltype',annotated)]:
        part=frame.assign(cohort=cohort,level=level)
        for dim in TYPE:
            if dim not in part: part[dim]=''
        levels.append(part)
    check(nonempty.shape[0] == annotated['cells'].sum(), 'Annotation grid discarded cells')
    sample=pd.concat(levels,ignore_index=True)
    return sample


def roll(sample, meta, sums, extra):
    sample=sample.merge(meta,on='sample',validate='m:1')
    identity=['cohort','level']+TYPE+extra
    parts=[sample.assign(grouping='sample')]
    for name,dims in [('all',[]),('time',['time']),('condition',['condition']),('time_condition',ARM)]:
        f=sample.groupby(identity+dims,as_index=False,dropna=False)[sums].sum().assign(grouping=name)
        parts.append(f)
    out=pd.concat(parts,ignore_index=True)
    return out[['grouping','sample',*ARM,'batch',*identity,*sums]]


def quality(p, paths):
    summaries, hist = [], []
    for lib,m in p.libs.items():
        r=read_json(p.cache/(lib+'.raw.json'))
        target=m['target'].upper()
        c=Counter(r['counts'])
        keys=('reads','bases','rq_reads','np_reads','qual_reads','qual_bases','reads_q20','reads_q30','bases_q20','bases_q30')
        rec=dict(library=lib,target=target,**{key:c[key] for key in keys})
        for field in ['rq','np','qual']:
            rec[field+'_missing_reads']=c['reads']-c[field+'_reads']
            rec[field+'_missing_read_fraction']=rec[field+'_missing_reads']/c['reads'] if c['reads'] else np.nan
        for label,den in [('reads','rq_reads'),('bases','qual_bases')]:
            for threshold in ('q20','q30'):
                rec[label+'_'+threshold+'_fraction']=c[label+'_'+threshold]/c[den] if c[den] else np.nan
        rec['missing_quality_bases']=c['bases']-c['qual_bases']
        rec['missing_quality_base_fraction']=rec['missing_quality_bases']/c['bases'] if c['bases'] else np.nan
        for name in ('length','passes','qv'):
            total=sum(r[name].values())
            for k,v in r[name].items():
                hist.append((lib,target,name,k,v,total))
            if name in ('passes','length') and total:
                bins=sorted((int(k),v) for k,v in r[name].items())
                cumul=np.cumsum([v for k,v in bins])
                for quant in (5,50,95):
                    rec[name+'_p'+str(quant)]=bins[int(np.searchsorted(cumul,np.ceil(total*quant/100)))][0]
        summaries.append(rec)
    quality=pd.DataFrame(summaries)
    flow=get(paths['flow']).rename(columns={'ccs_mix':'library'})
    flow['target']=flow.target.str.upper()
    stages=['input_ccs_reads','mapped_primary_reads','alignment_retained_reads','sample_assigned_reads','whitelist_matched_reads']
    for prev, stage in zip(stages,stages[1:]):
        flow[stage+'_of_previous']=div(flow[stage],flow[prev])
        flow[stage+'_of_input']=div(flow[stage],flow[stages[0]])
    combined=flow.merge(quality,on=['library','target'],validate='1:1')
    check((combined.reads==combined.input_ccs_reads).all(),'Raw reads disagree with E02')
    put(p,'library_qc.tsv',combined)
    put(p,'raw_histograms.tsv.gz',pd.DataFrame(hist,columns=['library','target','metric','bin','reads','valid_reads']))
    return combined


def per_cell(p,paths,meta,ann,grid):
    d=collect(p,'cells').merge(ann,on=KEY,how='left',validate='m:1')
    check(len(d)==len(d.drop_duplicates(KEY+['target'])), 'Repeated sample-barcode-target')
    check(d.cellclass.notna().sum()==len(ann)*2,'Annotation join failed')
    dual=get(paths['dual']).rename(columns={'cell_id':'barcode'})
    calls=get(paths['calls'],usecols=KEY+['current_call','depth3_call','reads10_call','variant1_call'])
    check(len(calls.merge(ann,on=KEY,validate='1:1'))==len(calls)==len(ann),'E05 cell keys')
    for target in TARGETS:
        t=target.lower()
        x=d[d.target==target].set_index(KEY).sort_index()
        y=dual.set_index(KEY).sort_index()
        check(x.index.equals(y.index),'Whitelist mismatch')
        for col,field in [('reads','n_reads'),('umis','n_umis')]: 
            check((x[col]==y[t+'_'+field]).all(),f'{t}: {col}')
        pass_=x.status.eq('pass')
        if p.revised_calls:
            for name,values in [('status',x.status),('n_accepted_variants',x.events.fillna(0))]:
                dual[t+'_'+name]=values.reindex(pd.MultiIndex.from_frame(dual[KEY])).to_numpy()
        else:
            check((x.status==y[t+'_status']).all() and (x.loc[pass_,'events']==y.loc[pass_,t+'_n_accepted_variants']).all(), f'{t}: calls')
    d['covered_fraction']=d.covered_bases/d.analysis_length
    put(p,'cell_target_qc.tsv.gz',d.merge(meta,on='sample',validate='m:1'))
    codes=pd.DataFrame({**{k:dual[k] for k in KEY},'cells':1}).merge(ann,on=KEY,how='left',validate='1:1')
    rule_parts=[]
    for rule in ['current','depth3','reads10','variant1']:
        flags=[]
        for target in TARGETS:
            prefix=target.lower()+'_'
            active=dual[prefix+'status'].eq('pass')
            if rule=='depth3': active &= (dual[prefix+'n_umis']>=3)|(dual[prefix+'n_reads']>=3)
            if rule=='reads10': active &= dual[prefix+'n_reads']>=10
            if rule=='variant1': active &= dual[prefix+'n_accepted_variants']>=1
            flags.append(active.to_numpy().astype('int8'))
        outcomes=np.array(CALLS)[flags[0]+2*flags[1]]
        at=codes[KEY].assign(call=outcomes).merge(calls,on=KEY,validate='1:1')
        if p.revised_calls:
            trans=at.merge(meta[['sample','time','condition']],on='sample',validate='m:1')
            trans=trans.groupby(['sample','time','condition',rule+'_call','call']).size().reset_index(name='cells').rename(columns={rule+'_call':'original_call','call':'adapted_call'})
            put(p,'transitions_'+rule+'.tsv',trans)
        else:
            check((at.call==at[rule+'_call']).all(), 'E05 cell call mismatch: '+rule)
        for cat in CALLS: codes[cat]=(outcomes==cat).astype('int8')
        sums=['cells',*CALLS]
        sample=stratify(codes,grid,sums,[])
        rule_parts.append(roll(sample,meta,sums,[]).assign(rule=rule))
    out=pd.concat(rule_parts,ignore_index=True)
    out['any']=out.hmf9_only+out.hmf10_only+out.both
    for cat in CALLS+['any']: out['frac_'+cat]=div(out[cat],out.cells)
    e05=get(paths['call_by_sample'],keep_default_na=False)
    same(out[(out.grouping=='sample')&(out.cohort=='annotated')],e05.rename(columns={
        'n_cells':'cells',**{'n_'+col:col for col in CALLS}}),['sample','rule','level',*TYPE],['cells'] if p.revised_calls else ['cells',*CALLS])
    put(p,'dual_detection.tsv.gz',out)
    return d


def target_statistics(p,d,meta,grid):
    d['cells']=1
    for status in ('pass','no_matched_reads','low_coverage','ambiguous','no_coverage'):
        d[status]=d.status.eq(status).astype('int8')
    check((d[['pass','no_matched_reads','low_coverage','ambiguous','no_coverage']].sum(axis=1)==1).all(),
          'Unknown consensus status')
    d['matched_cells']=d.reads.gt(0).astype('int8')
    d['zero_events']=d.events.eq(0).astype('int8')
    d['mutated_cells']=d.events.gt(0).astype('int8')
    d['SNV']=d[SUBS].sum(axis=1)
    d['INDEL']=d.INS+d.DEL
    d['lineage']=d['C>T']+d['G>A']
    d['other_SNV']=d.SNV-d.lineage
    d['non_lineage']=d.other_SNV+d.INDEL
    categories=['events','SNV','INS','DEL','INDEL','lineage','other_SNV','non_lineage']
    for k in SIX: d['fold_'+k]=d[[x for x in SUBS if fold(*x.split('>'))==k]].sum(axis=1)
    for k in categories[1:]+SUBS: d['cells_'+k]=d[k].gt(0).astype('int8')
    for k,lo,hi in zip(BURDENS,[0,1,2,5,10,20],[0,1,4,9,19,np.inf]):
        d[k]=d.events.between(lo,hi).astype('int8')
    d['pass_covered_bp']=d.covered_bases*d['pass']
    d['pass_ref_bp']=d.analysis_length*d['pass']
    sums=['cells','matched_cells','pass','no_matched_reads','low_coverage','ambiguous','no_coverage',
          'zero_events','mutated_cells','reads','umis','singletons','pass_covered_bp','pass_ref_bp',
          *categories,*SUBS,*['fold_'+k for k in SIX],*['cells_'+k for k in categories[1:]+SUBS],*BURDENS]
    # Each animal contributes exactly one row for each target and cell-type denominator.
    sample=stratify(d,grid,sums,['target'])
    out=roll(sample,meta,sums,['target'])
    for col,den,num in [('pass_fraction','cells','pass'),('mutated_fraction','pass','mutated_cells'),
                        ('reads_per_umi','umis','reads'),('singleton_fraction','umis','singletons'),
                        ('coverage_of_pass','pass_ref_bp','pass_covered_bp')]:
        out[col]=div(out[num],out[den])
    for k in categories: out[k+'_per_pass']=div(out[k],out['pass'])
    for k in categories[1:]: out[k+'_share']=div(out[k],out.events)
    for k in ['SNV','INS','DEL','lineage','other_SNV','non_lineage']:
        out[k+'_carrier_fraction']=div(out['cells_'+k],out['pass'])
    check((out[SUBS].sum(axis=1)==out.SNV).all() and
          (out[['fold_'+k for k in SIX]].sum(axis=1)==out.SNV).all() and
          (out[BURDENS].sum(axis=1)==out['pass']).all() and (out.lineage+out.non_lineage==out.events).all(),
          'Stratum event conservation')
    put(p,'target_strata.tsv.gz',out)
    return out


def effects(p,out,dual,groups):
    idx=['cohort','level',*TYPE,'target','time','metric']
    cols=['pass_fraction','mutated_fraction','events_per_pass','SNV_per_pass','INS_per_pass','DEL_per_pass',
          'lineage_per_pass','other_SNV_per_pass','lineage_share','non_lineage_per_pass']
    animal=out[out.grouping=='sample'].melt(id_vars=idx[:-1]+['sample','condition'],value_vars=cols,
                                             var_name='metric',value_name='value')
    curr=dual[(dual.grouping=='sample')&(dual.rule=='current')].assign(target='any_target')
    det=curr.melt(id_vars=idx[:-1]+['sample','condition'],value_vars=['frac_any','frac_both'],
                  var_name='metric',value_name='value')
    a=pd.concat([animal,det],ignore_index=True)
    pct=~a.metric.str.endswith('per_pass')
    a['unit']=np.where(pct,'percent','events_per_pass_cell')
    a.loc[pct,'value']*=100
    put(p,'animal_metrics.tsv.gz',a)
    m=a.groupby(idx+['condition','unit'],dropna=False).value.agg(['count','mean','min','max']).reset_index()
    control,case=groups
    def arm(name):
        return m[m.condition==name].drop(columns='condition').rename(columns={k:name+'_'+k for k in ('count','mean','min','max')})
    comp=arm(control).merge(arm(case),on=idx+['unit'],validate='1:1')
    comp['difference']=comp[case+'_mean']-comp[control+'_mean']
    comp.loc[comp.unit.eq('percent'),'unit']='percentage_points'
    put(p,'treatment_effects.tsv.gz',comp)


def spectra(p,out):
    s=collect(p,'signatures')
    summaries=[]
    for subset,col in [('all_pass','cells'),('full_reference','full_coverage_cells')]:
        for (sample,target),g in s.groupby(['sample','target']):
            sizes=g.loc[g.signature_id!='zero',col]
            summaries.append([sample,target,subset,int(g[col].sum()),int(g.loc[g.signature_id=='zero',col].sum()),
                              int((sizes>0).sum()),int((sizes==1).sum()),int(sizes[sizes>=2].sum()),int(sizes.max()) if len(sizes) else 0])
    sig=pd.DataFrame(summaries,columns=['sample','target','subset','pass_cells','zero_cells','distinct_nonempty',
                                       'singleton_combinations','cells_in_shared','largest_nonempty'])
    pairs=out[(out.grouping=='sample')&(out.cohort=='whitelist')][['sample','target','pass','zero_events']]
    cross=pairs[['sample','target']].merge(pd.DataFrame({'subset':['all_pass','full_reference']}),how='cross')
    sig=cross.merge(sig,how='left',validate='1:1').fillna(0)
    same(sig[sig.subset=='all_pass'],pairs.rename(columns={'pass':'pass_cells','zero_events':'zero_cells'}),
         ['sample','target'],['pass_cells','zero_cells'])
    check((sig.zero_cells+sig.singleton_combinations+sig.cells_in_shared==sig.pass_cells).all(),'Signature counts')
    put(p,'signature_summary.tsv',sig)
    s['mean_covered_bases']=s.covered_bases_sum/s.cells
    s['mean_umis']=s.umis_sum/s.cells
    put(p,'signature_combinations.tsv.gz',s.sort_values(['sample','target','cells','signature_id'],ascending=[True,True,False,True]))
    ctx=collect(p,'contexts')
    for k in ['sites','support','indels','umi_depth']: put(p,k+'.tsv.gz',collect(p,k))
    totals=ctx.groupby(['sample','target'],as_index=False).events.sum().rename(columns={'events':'SNV'})
    same(totals,out[(out.grouping=='sample')&(out.cohort=='whitelist')],['sample','target'],['SNV'])
    eligible=ctx[ctx.channel!='boundary'].groupby(['sample','target']).events.sum().rename('eligible_snv')
    ctx=ctx.join(eligible,on=['sample','target'])
    ctx['fraction_of_classified_snv']=div(ctx.events,ctx.eligible_snv).where(ctx.channel!='boundary')
    ctx['per_million_opportunities']=div(ctx.events,ctx.opportunities)*1e6
    put(p,'sbs96.tsv.gz',ctx)


def update_mutation_bins(p,d):
    path=p.tables/'sample_cell_bins.tsv'
    bins=get(path)
    for (sample,target),sites in d.groupby(['sample','target']):
        hit=(bins['sample']==sample)&(bins.target==target)&(bins.metric=='mutations')
        for i,r in bins[hit].iterrows():
            if r.bin_label=='no_consensus':
                count=int(sites.events.isna().sum())
            else:
                upper=r.max_inclusive if pd.notna(r.max_inclusive) else np.inf
                count=int(sites.events.between(r.min_inclusive,upper).sum())
            bins.at[i,'n_cells']=count
            bins.at[i,'fraction_of_whitelist_cells']=count/len(sites)
        check(bins.loc[hit,'n_cells'].sum()==len(sites),'Adapted mutation bins')
    put(p,path.name,bins)


def run(p):
    paths=read_tables(p)
    meta=get(paths['sample']).rename(columns={'treat_time':'time','treat':'condition'})
    check(meta['sample'].is_unique and set(meta.condition)==set(p.cfg['groups']), 'Animal metadata')
    ann=get(paths['annot'],usecols=KEY+TYPE)
    check(not ann.duplicated(KEY).any() and not ann.isna().any().any(),'Invalid annotated cell keys/types')
    grid_count=get(paths['grid'])
    grid=grid_count[['sample',*TYPE]].copy()
    check(not grid.duplicated().any(),'Duplicate annotation grid key')
    d=per_cell(p,paths,meta,ann,grid)
    if p.revised_calls:
        update_mutation_bins(p,d)
    out=target_statistics(p,d,meta,grid)
    sample=out[out.grouping=='sample']
    same(sample[(sample.target==TARGETS[0])&(sample.level=='celltype')],grid_count.rename(columns={'n_cells':'cells'}),
         ['sample',*TYPE],['cells'])
    expected=get(paths['totals']).rename(columns={'whitelist_cells':'cells','matched_reads':'reads','pass_cells':'pass',
                                                  'pass_cells_with_accepted_variants':'mutated_cells'})
    expected.target=expected.target.str.upper()
    same(sample[sample.cohort=='whitelist'],expected,['sample','target'],['cells','reads','umis'] if p.revised_calls else ['cells','reads','umis','pass','mutated_cells'])
    dual=get(p.tables/'dual_detection.tsv.gz',keep_default_na=False,na_values=['NA'])
    for k in TYPE: dual[k]=dual[k].fillna('')
    effects(p,out,dual,p.cfg['groups'])
    spectra(p,out)
    q=quality(p,paths)
    recovery=get(paths['recovery'])
    base=sample[sample.cohort=='whitelist'].merge(recovery,on=['sample','target'],validate='1:1')
    check((base.reads==base.cell_matched_reads).all(),'Sample read recovery')
    largest=get(p.tables/'umi_depth.tsv.gz').groupby(['sample','target']).reads_per_umi.max().rename('max_reads_in_one_umi')
    base=base.join(largest,on=['sample','target'])
    base['max_umi_fraction']=div(base.max_reads_in_one_umi,base.reads)
    put(p,'sample_target_qc.tsv',base[['library','sample','time','condition','batch','target','sample_assigned_reads',
        'cell_matched_reads','cell_fraction_of_assigned','cells','matched_cells','pass','reads','umis','singletons',
        'reads_per_umi','singleton_fraction','max_reads_in_one_umi','max_umi_fraction','coverage_of_pass','mutated_cells','events','events_per_pass']])
    checks=read_json(p.units['distribution']/'outputs/validation/counts.json')
    totals=dict(input_ccs_reads=int(q.reads.sum()),sample_assigned_reads=int(q.sample_assigned_reads.sum()),
                cell_matched_reads=int(base.reads.sum()),whitelist_cells=int(len(d)//2))
    check(all(checks[k]==v for k,v in totals.items()),'E06 totals')
    json_out(p.validation/'reconciliation.json',dict(**totals,annotated_cells=len(ann),animal_targets=len(base),
             events=int(base.events.sum()),pass_cell_targets=int(base['pass'].sum()),call_rules=4,
             animal_type_grid=len(grid),checks='passed'))


if __name__=='__main__':
    run(Profile(sys.argv[1]))
