"""Independent checks of raw carriers, coordinate handling and group aggregation."""
import numpy as np
import pandas as pd
from common import check,read_json
from hotspot_counts import event_intervals, LEVELS
from summarize import get


def verify_hotspots(p):
    # Three overlapping events at one anchor. Deletion covers the next two positions.
    anchor,affected,lineage=event_intervals([(2,'C','T','SNV'),(2,'C','CA','INS'),
                                             (2,'CGT','C','DEL')],'ACGT')
    check(anchor==((1,2),) and affected==((1,4),) and lineage==((1,2),),'Anchor/affected union')
    anchor,affected,lineage=event_intervals([(2,'CGT','C','DEL')],'ACGT')
    check(anchor==((1,2),) and affected==((2,4),) and not lineage,'Pure deletion footprint')
    audit=read_json(p.validation/'hotspots.json')
    samples=get(p.tables/'hotspot_sample_counts.tsv.gz')
    check(not samples.duplicated(['target','sample','layer','cohort','pos']).any(),'Duplicate sample site')
    check((samples.lineage<=samples.all_anchor).all() and (samples.lineage<=samples.all_affected).all() and
          (samples[['all_anchor','all_affected']].max(axis=1)<=samples.covered).all() and
          (samples.covered<=samples.cohort_units).all() and (samples.lineage>=0).all(),'Invalid unit counts')
    check(samples.loc[~samples.ref.isin(['C','G']),'lineage'].sum()==0,'Unexpected lineage reference base')
    ns=samples[samples.pos==1].groupby(['layer','cohort']).cohort_units.sum()
    prior=read_json(p.validation/'reconciliation.json')
    umis=int(get(p.tables/'sample_target_qc.tsv').umis.sum())
    for level,n in zip(LEVELS,[prior['cell_matched_reads'],umis,prior['pass_cell_targets']]):
        check(ns[level,'stage']==audit['stage_totals'][level]==n, 'E02 unit totals: '+level)
    sites={1,2,800}
    sites.update(r['pos'] for r in audit['leading_cell_sites'])
    ref=samples[samples.pos.isin(sites)].copy()
    rows=0; inspected=0
    # Reconstruct the exported group values directly from the independent sample table.
    choices=[('overall',[]),('sample',['sample']),('condition',['condition']),('time',['time']),
             ('time_condition',['time','condition'])]
    tables=[]
    keys=['grouping','group','target','layer','cohort','pos','mutation','coordinate']
    for mode,dims in choices:
        local=ref.assign(group=ref[dims].astype(str).agg(' / '.join,axis=1) if dims else 'all')
        for mutation,coords,col in [('all','anchor','all_anchor'),('all','affected','all_affected'),('lineage','SNV','lineage')]:
            sub=local.assign(freq=local[col]/local.covered.replace(0,np.nan),mut=local[col],cov=local.covered,
                             supports=local[col].gt(0),valid=local.covered.gt(0))
            b=sub.groupby(['group','target','layer','cohort','pos'],as_index=False).agg(
                mouse_mean_frequency=('freq','mean'),mutant_units=('mut','sum'),covered_units=('cov','sum'),
                mutant_mice=('supports','sum'),covered_mice=('valid','sum'),group_mice=('sample','size'))
            b['pooled_frequency']=b.mutant_units/b.covered_units.replace(0,np.nan)
            tables.append(b.assign(grouping=mode,mutation=mutation,coordinate=coords))
    truth=pd.concat(tables,ignore_index=True).set_index(keys).sort_index()
    selected=[]
    for chunk in pd.read_csv(p.tables/'hotspot_group_frequencies.tsv.gz',sep='\t',chunksize=120000):
        rows+=len(chunk)
        check((chunk.covered_mice<=chunk.group_mice).all() and (chunk.mutant_mice<=chunk.covered_mice).all(),
              'Invalid mouse support')
        subset=chunk[chunk.pos.isin(sites)]
        selected.append(subset)
    actual=pd.concat(selected).set_index(keys).sort_index()
    check(truth.index.equals(actual.index) and actual.index.is_unique,'Group frequency grid')
    for col in truth.columns:
        check(np.allclose(truth[col],actual[col],equal_nan=True,atol=1e-12,rtol=1e-10),f'Group export {col}')
    check(rows==audit['group_rows'] and len(samples)==audit['sample_rows'],'Hotspot export sizes')
    return dict(hotspot_site_rows=len(samples),hotspot_group_rows=rows,hotspot_crosschecked_group_rows=len(actual))
