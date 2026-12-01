"""Inspect the strict read-frequency calibration and compare to the original reference run."""
from collections import Counter
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd

from common import Profile,check,digest,json_out,read_json,rows
from summarize import get,put,div
from figures import save,set_style
import matplotlib.pyplot as plt

FOCUS=[737,738,739,743,745,754]


def sequence_counts(run):
    counts=Counter()
    for r in rows(run/'cell_consensus.aligned.tsv.gz'):
        if r['status']=='pass':
            seq=r['aligned_sequence']
            for pos in FOCUS: counts[r['sample'],pos,seq[pos-1]]+=1
    return counts


def compare(p):
    index=p.unit/p.cfg['sample_reference_manifest']
    refs=get(index)
    check(not refs.duplicated(['sample','target']).any(),'Repeated adapted FASTA')
    base=[]; changes=[]; states=[]; bases={}; dual_data=[]
    for lib,meta in p.libs.items():
        old=p.run_dir(lib);new=p.call_dir(lib);t=meta['target'].upper()
        original=p.analysis_interval(lib, original=True)
        interval=p.analysis_interval(lib)
        table=get(new/'reference_counts.tsv.gz')
        inside=table.pos.between(*interval)
        if 'in_analysis_interval' in table:
            check(table.in_analysis_interval.eq(inside).all(),f'{lib}: reference interval mismatch')
        table['in_analysis_interval']=inside
        check(table.loc[~inside,['covered','changed']].eq(0).all().all(),f'{lib}: excluded calibration evidence')
        base.append(table)
        changes.append(get(new/'change_support.tsv'))
        fields=['sample','cell_key','cell_id','status','n_reads','n_umis','n_singletons','covered_bases','covered_fraction','n_accepted_variants','n_conflicting_variants']
        before=get(old/'cell_stats.tsv',usecols=fields).set_index('cell_key').sort_index()
        after=get(new/'cell_stats.tsv',usecols=fields).set_index('cell_key').sort_index()
        dual_data.append(after.reset_index()[['cell_key','sample','cell_id','status','covered_fraction','n_accepted_variants','n_conflicting_variants']].assign(target=t))
        stable=['sample','cell_id','n_reads','n_umis','n_singletons']
        if interval==original:
            stable.append('covered_bases')
        elif original[0]<=interval[0] and interval[1]<=original[1]:
            check(after.covered_bases.le(before.covered_bases).all(),f'{lib}: narrowed interval gained coverage')
        check(before[stable].equals(after[stable]),f'{lib}: cell identity/depth changed')
        for s,g in after.groupby('sample'):
            if interval==original and int(refs[(refs['sample']==s)&(refs.target==t)].n_changes.iloc[0])==0:
                check(g.equals(before.loc[g.index]),f'{s}: no-change sample drift')
        tr=pd.DataFrame(dict(sample=after['sample'],old_status=before.status,new_status=after.status))
        tr=tr.assign(original_start=original[0],original_end=original[1],analysis_start=interval[0],analysis_end=interval[1])
        states.append(tr.groupby(['sample','old_status','new_status','original_start','original_end','analysis_start','analysis_end']).size().rename('cells').reset_index().assign(target=t))
        if t=='HMF9':bases.update({(lib,tag):sequence_counts(run) for tag,run in [('old',old),('new',new)]})
    dual=get(p.evidence/'outputs/tables/cell_hmf9_hmf10.tsv.gz').set_index('cell_key')
    for tar,calls in pd.concat(dual_data).groupby('target'):
        update=calls.set_index('cell_key').reindex(dual.index)
        check(update.cell_id.equals(dual.cell_id) and update['sample'].equals(dual['sample']),'Dual target identity')
        for field in ['status','covered_fraction','n_accepted_variants','n_conflicting_variants']:
            dual[tar.lower()+'_'+field]=update[field]
    dual['both_pass']=dual.hmf9_status.eq('pass')&dual.hmf10_status.eq('pass')
    dual['any_pass']=dual.hmf9_status.eq('pass')|dual.hmf10_status.eq('pass')
    put(p,'cell_hmf9_hmf10.tsv.gz',dual.reset_index())
    b=pd.concat(base,ignore_index=True);ch=pd.concat(changes,ignore_index=True)
    keys=['sample','target','pos','old_ref','new_ref']
    check(not b.duplicated(keys[:3]).any() and (b[['A','C','G','T','DEL']].sum(axis=1)==b.covered).all(),'Base census')
    chosen=b.changed==1
    for nt in 'ACGT':
        expected=b.in_analysis_interval&(b.old_ref!=nt)&(10*b[nt]>9*b.covered)
        check(((chosen&(b.new_ref==nt))==expected).all(),'Strict threshold '+nt)
    check((b.loc[~chosen,'new_ref']==b.loc[~chosen,'old_ref']).all(),'Reference fidelity')
    ch=ch.merge(b.loc[chosen,keys+['library','covered',*'ACGT','DEL']],on=keys,how='outer',indicator=True,validate='1:1')
    check(ch._merge.eq('both').all(),'Changed-site evidence mismatch');ch=ch.drop(columns='_merge')
    check((ch.covered==ch.cover_reads).all() and (ch.support_umis<=ch.cover_umis).all() and
          (ch.support_cells<=ch.cover_cells).all() and (ch.support_umis>=ch.support_cells).all(),'Molecular evidence')
    ch['alt_fraction']=ch.support_reads/ch.cover_reads
    ch['largest_umi_share_of_support']=ch.max_umi_support_reads/ch.support_reads
    ch['few_supporting_umis']=ch.support_umis<=2
    ch['few_supporting_cells']=ch.support_cells<=2
    ch['majority_support_one_umi']=2*ch.max_umi_support_reads>ch.support_reads
    ch['mice_adopting_same_alt']=ch.groupby(['target','pos','new_ref'])['sample'].transform('nunique')
    put(p,'reference_base_counts.tsv.gz',b)
    put(p,'reference_changes.tsv',ch.sort_values(['target','pos','sample']))
    put(p,'cell_status_transitions.tsv',pd.concat(states,ignore_index=True))
    # Original sample evidence must correspond to this exact frozen population.
    prior=p.units['baseline_qc']/'outputs/tables'
    old=get(prior/'sample_target_qc.tsv')
    new=get(p.tables/'sample_target_qc.tsv')
    nonkeys=['pass','mutated_cells','events','events_per_pass']
    comp=old[['sample','target',*nonkeys,'reads','umis']].merge(new[['sample','target',*nonkeys,'reads','umis']],
        on=['sample','target'],suffixes=('_old','_new'),validate='1:1')
    check(len(comp)==len(refs) and (comp.reads_old==comp.reads_new).all() and (comp.umis_old==comp.umis_new).all(),'Comparison depth')
    comp=comp.merge(refs[['sample','target','n_changes']],on=['sample','target'],validate='1:1')
    for col in nonkeys:comp[col+'_difference']=comp[col+'_new']-comp[col+'_old']
    put(p,'sample_reference_comparison.tsv',comp)
    hot_fields=['sample','target','pos','layer','covered','all_anchor','all_affected','lineage']
    def stage(path):
        h=get(path)
        if 'in_analysis_interval' not in h:
            h['in_analysis_interval']=True
        return h[h.cohort.eq('stage')][hot_fields+['in_analysis_interval']]
    h=stage(prior/'hotspot_sample_counts.tsv.gz').merge(stage(p.tables/'hotspot_sample_counts.tsv.gz'),
        on=['sample','target','pos','layer'],suffixes=('_old','_new'),validate='1:1')
    hc=h[h.layer.isin(['read','umi'])]
    nested={}
    for (sample,target),g in hc.groupby(['sample','target']):
        old_pos=set(g.loc[g.in_analysis_interval_old.eq(1),'pos'])
        new_pos=set(g.loc[g.in_analysis_interval_new.eq(1),'pos'])
        nested[sample,target]=old_pos<=new_pos or new_pos<=old_pos
        if old_pos==new_pos:
            check(g.covered_new.eq(g.covered_old).all(),f'{sample}/{target}: read or UMI coverage drift')
        elif new_pos<=old_pos:
            check(g.covered_new.le(g.covered_old).all(),f'{sample}/{target}: narrowed interval gained coverage')
        elif old_pos<=new_pos:
            check(g.covered_old.le(g.covered_new).all(),f'{sample}/{target}: widened interval lost coverage')
    cal=h[h.layer=='read'].merge(b,on=['sample','target','pos'],validate='1:1')
    check(len(cal)==len(b) and (cal.covered==cal.covered_new).all(),'Calibration denominators')
    # All-SNV read support per allele on the old and new reference must recover
    # mapped C>T/G>A counts even when a sample changes reference direction.
    for col,refcol in [('lineage_old','old_ref'),('lineage_new','new_ref')]:
        counts=np.where(cal[refcol]=='C',cal['T'],np.where(cal[refcol]=='G',cal['A'],0))
        # For nested windows, equal depths at a position imply the same set of callable reads.
        shared=cal.set_index(['sample','target']).index.map(nested).to_numpy(dtype=bool)
        mask=(shared & cal.covered_old.eq(cal.covered_new)) if col=='lineage_old' else np.ones(len(cal),dtype=bool)
        check(np.array_equal(cal.loc[mask,col],counts[mask]),'Read lineage reconciliation '+col)
    h=h.merge(b[['sample','target','pos','old_ref','new_ref']],on=['sample','target','pos'],validate='m:1')
    put(p,'hotspot_reference_comparison.tsv.gz',h)
    focus=[]
    for _,r in b[b.target.eq('HMF9')&b.pos.isin(FOCUS)].iterrows():
        row=dict(sample=r['sample'],target=r.target,pos=r.pos,old_ref=r.old_ref,new_ref=r.new_ref,
                 reads=r.covered,old_base_reads=r[r.old_ref],adapted_base_reads=r[r.new_ref])
        for tag in ['old','new']:
            cnt=bases[r.library,tag]
            for symbol in 'ACGT-N':row[f'{tag}_cell_{symbol}']=cnt[r['sample'],r.pos,symbol]
        focus.append(row)
    focus=pd.DataFrame(focus).merge(comp[['sample','target',*[c+'_'+tag for c in nonkeys for tag in ['old','new']]]],
                                    on=['sample','target'],validate='m:1')
    put(p,'hmf9_reference_sites.tsv',focus)
    with zipfile.ZipFile(p.tables/'sample_references.zip','w',compression=zipfile.ZIP_DEFLATED) as bundle:
        bundle.write(index,'index.tsv')
        for r in refs.itertuples(): bundle.write(index.parent/r.fasta,r.fasta)
    json_out(p.validation/'reference_comparison.json',dict(status='passed',references=len(refs),sample_positions=len(b),
        changes=len(ch),strong_single_umi=int(ch.majority_support_one_umi.sum()),unchanged=int((refs.n_changes==0).sum()),
        original_qc_sha256=digest(prior/'sample_target_qc.tsv'),reference_index_sha256=digest(index),
        reads=int(comp.reads_new.sum()),umis=int(comp.umis_new.sum())))
    figure(p,refs,ch,comp)
    return ch,comp,focus


def figure(p,refs,ch,comp):
    set_style()
    fig,axes=plt.subplots(2,2,figsize=(12.2,7.2),layout='constrained')
    for j,target in enumerate(['HMF9','HMF10']):
        g=ch[ch.target==target]
        sites=g.groupby('pos')['sample'].nunique()
        ax=axes[0,j];ax.vlines(sites.index,0,sites,color='#186956',lw=1.5);ax.scatter(sites.index,sites,s=11,color='#186956')
        ax.set_xlim(1,1170);ax.set_ylim(0,refs[refs.target==target]['sample'].nunique()+1)
        ax.set(xlabel='原参考坐标（bp）',ylabel='采用替换的小鼠数',title=target+' · 跨鼠重现')
        z=comp[comp.target==target].sort_values('sample')
        ax=axes[1,j];xx=np.arange(len(z))
        ax.vlines(xx,z.events_per_pass_new,z.events_per_pass_old,color='#abb9b7',lw=1)
        ax.scatter(xx,z.events_per_pass_old,c='#7c5e97',s=19,label='原参考')
        ax.scatter(xx,z.events_per_pass_new,c='#08735f',marker='x',s=26,label='样本参考')
        ax.set_xticks(xx,z['sample'],rotation=62,ha='right',fontsize=8)
        ax.set_ylabel('接受事件数 / 通过细胞');ax.legend(frameon=False)
    save(p,fig,'sample_reference_changes')


if __name__=='__main__':compare(Profile(sys.argv[1]))
