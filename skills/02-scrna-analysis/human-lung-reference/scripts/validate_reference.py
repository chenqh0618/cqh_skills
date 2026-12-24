"""Audit expression axes, source evidence, frozen classifiers and donor isolation offline."""
import argparse,json,hashlib
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from ref_store import resolve,verify,digest,read,centroids,PUBLIC
from taxonomy import PARENT,EXCLUDED,CLASSES
from identity_model import filename,STAGES
from configure_reference import full_inventory

def check(flag,message):
    if not flag:raise ValueError(message)

def audit(pack,full=False):
    m=verify(pack)
    table=lambda n:pd.read_table(pack/n,keep_default_na=False,low_memory=False)
    records=read(pack/'registry.json')
    ids={r['id']:r for r in records}
    studies=table('studies.tsv')
    check(studies.study.is_unique and len(studies)==m['study_records'],'Study inventory')
    check(len(ids)==len(records)==m['entries'],'Entry count')
    check(list(ids)==table('registry.tsv.gz').id.tolist(),'Flat record order')
    labels=set(studies.study)
    models=read(pack/'models.json')
    markers=table('markers.tsv.gz')
    lookup=markers[markers.used==1].groupby(['id','direction'],sort=False).gene.agg(list).to_dict()
    for k,r in ids.items():
        check(r['study'] in labels and r['source'] and r['model'] in models,'Invalid provenance '+k)
        check(all(PARENT[t]==r['cellclass'] for t in r['parents']),'Lineage conflict '+k)
        check(r['grade'] in ('author','atlas','candidate','paper'),'Invalid grade '+k)
        pos,neg=r['positive'],r['negative']
        check(len(pos)+len(neg)==len(set(pos+neg))>0,'Duplicate or empty marker set '+k)
        check(lookup.get((k,'+'),[])==pos and lookup.get((k,'-'),[])==neg,'Marker order '+k)
        check(bool(r['comparison'])==r['rankable'],'Comparison '+k)
        if r['grade']=='paper':check(not r['has_profile'] and r['donors'] is None,'Signature only '+k)
        if r['unit_type']!='donor':check(r['donors'] is None and not r['rankable'],'Pseudo-replication '+k)
    with centroids(pack) as f:
        axis,genes=f['ids'],f['genes']
        mu=f['means'];frac=f['detection'];var=f['variance']
        shape=(m['profiles'],m['centroid_genes'])
        check(mu.shape==frac.shape==var.shape==f['standardized'].shape==shape,'Centroid dimensions')
        check(len(set(genes))==len(genes)==mu.shape[1],'Gene axis')
        check(list(axis)==[k for k,r in ids.items() if r['has_profile']],'Profile membership')
        check(np.nanmin(mu)>=0 and np.isfinite(mu).any(axis=1).all() and not np.isinf(mu).any(),'Mean matrix')
        check(np.nanmin(frac)>=0 and np.nanmax(frac)<=1.001 and np.nanmin(var)>=0,'Detection/variance range')
        for i,k in enumerate(axis):
            if ids[k]['unit_type']=='meta_sample':check(np.isnan(frac[i]).all(),'Metacell detection')
            if ids[k]['blocks']==1:check(np.isnan(var[i]).all(),'Singleton variance')
        # The R reader consumes a transposed TSV.
        index=0
        for chunk in pd.read_table(pack/'centroids.tsv.gz',index_col=0,dtype={'gene':str},keep_default_na=False,
                                   na_values=[''],chunksize=256):
            check(chunk.columns.tolist()==list(axis) and chunk.index.tolist()==list(genes[index:index+len(chunk)]),'TSV axes')
            check(np.allclose(chunk.to_numpy('f4'),mu[:,index:index+len(chunk)].T,rtol=1e-5,equal_nan=True),'TSV values')
            index+=len(chunk)
        check(index==len(genes),'TSV incomplete')
    support=table('support.tsv.gz')
    check(set(support.id)=={k for k,r in ids.items() if r['grade']!='paper'},'Missing support')
    public=m.get('distribution')==PUBLIC
    if not public:check(not support[['id','block']].duplicated().any(),'Repeated block')
    check(not support.method.str.contains('brush|washing|lavage|blood|sputum|nasal|organoid',case=False).any(),'Non-tissue sample')
    h=support[support.role=='train']
    check((h.condition.eq('Healthy')&h.tumor.eq('no')&h.unit_type.eq('donor')&h.stage.isin(STAGES)).all(),'Invalid training tissue')
    dur=support[support.quit_months!='unknown']
    check((dur.smoking.eq('former')&dur.quit_basis.eq('cross_sectional_duration')&pd.to_numeric(dur.quit_months).gt(0)).all(),'Cessation duration')
    reported=support[support.quit_basis.eq('calendar_year_only')]
    check(reported.quit_months.eq('unknown').all() and reported.smoking.eq('former').all()
          and reported.quit_year.astype(str).str.fullmatch(r'(19|20)\d{2}').all(),'Quit year versus duration')
    if public:
        if full or (pack/'SHA256SUMS').exists():
            raise ValueError('Select a local full reference to audit donor-level files')
        train=table('training_summary.tsv')
        training_units=train.groupby('stage').units.sum().to_dict()
        check(training_units==m['training_units'], 'Training summary')
        duration_donors=m['duration_donors']
        check((support.blocks>0).all() and (support.cells>0).all(),'Empty support group')
        check(not support.duplicated(subset=support.columns.drop(['cells','blocks'])).any(),'Repeated support group')
        check(not set(support)&{'donor_id','sample_id','library_id','source_units','block','age','sex'},'Unexpected identifier')
        for k,n in support.groupby('id').cells.sum().items():
            check(n==ids[k]['cells'],'Aggregate support count '+k)
        check(table('label_crosswalk.tsv.gz').observations.sum()==table('dataset_summary.tsv').observations.sum(),'Label crosswalk')
    else:
        check(dur[dur.dataset=='GSE173896'].donor_id.nunique()==13,'Watanabe clinical support')
        check(reported.source_units.nunique()==26,'Quit-year units')
        train=table('training_blocks.tsv.gz')
        check(set(train.uid).issubset(set(h.source_units)),'Training support')
        check(train.groupby(['stage','uid']).donor_fold.nunique().eq(1).all(),'Donor leakage')
        check(not set(train.uid)&set(support.loc[support.role=='external','source_units']),'External overlap')
        selection=table('sample_index.tsv.gz')
        check(selection.observations.sum()==table('dataset_summary.tsv').observations.sum(),'Sample ledger')
        is_training=selection.role.eq('train')
        check((selection[is_training].condition.eq('Healthy')&selection[is_training].tumor.eq('no')&
               selection[is_training].unit_type.eq('donor')).all(),'Healthy anchor eligibility')
        check(not selection.loc[selection.dataset.eq('GSE270667'),'sample_id'].str.contains('organi',case=False).any(),'Organoid in tissue')
        check(not selection.loc[selection.dataset.eq('GSE304561'),'library_id'].isin(['GSM'+str(j) for j in range(9152863,9152870)]).any(),'Spatial observations')
        check(set(selection[selection.dataset.eq('GSE310058')].unit_type)=={'pool'},'Unlinked nuclear RNA')
        cross=table('label_crosswalk.tsv.gz')
        check(cross.observations.sum()==selection.observations.sum(),'Label crosswalk')
        summaries=support.groupby('id').agg(cells=('cells','sum'),units=('source_units','nunique'))
        for k,n,u in summaries.itertuples():
            check(n==ids[k]['cells'] and u==ids[k]['blocks'],'Support counts '+k)
        training_units=train.groupby('stage').uid.nunique().to_dict()
        duration_donors=dur.source_units.nunique()
    for row in table('frozen_models.tsv').itertuples():
        check(digest(pack/row.file)==row.sha256,'Frozen digest '+row.file)
    cal=table('calibration.tsv')
    tiers={}
    for stage in STAGES:
        q=cal[cal.stage==stage]
        check(set(q[q.level=='l1'].label)==set(CLASSES),'Missing lineage '+stage)
        with np.load(pack/filename(stage),allow_pickle=False) as f:
            check(not set(f['genes'])&EXCLUDED,'Held-out gene leakage '+stage)
            check(set(f['types'])==set(q.loc[q.level=='l2','label']),'Missing calibration '+stage)
            check(set(f['study'])==set(train[train.stage==stage].study),'Model sources '+stage)
            check(f['means'].shape==(len(f['labels']),len(f['genes'])),'Model shape '+stage)
        z=q[(q.level=='l2')&(q.evidence=='cross_study')]
        check(z.enabled.all() and pd.to_numeric(z.tested_studies).ge(2).all(),'Weak transfer enabled '+stage)
        tiers[stage]=len(z)
    subtype=read(pack/'subtypes.json');seen=set()
    for group in subtype:
        k=group['key'];multi=group['ids']
        check(k and k not in seen and len(multi)>=2 and all(ids[v]['comparison']==k for v in multi),'Subtype membership')
        check(all(len(group[x])==len(multi) for x in ['location','scale','enabled','min_score','min_gap']),'Subtype axes')
        seen.add(k)
    ext=table('external_summary.tsv')
    check(set(ext.stage)==set(STAGES) and (ext.correct<=ext.called).all() and (ext.called<=ext.comparable).all() and (ext.comparable<=ext.total).all(),'Test denominators')
    res=dict(version=m['version'],sha256=digest(pack/'manifest.json'),study_records=len(studies),definitions=len(ids),
        profiles=len(axis),genes=len(genes),evidence=dict(Counter(r['grade'] for r in records)),training_units=training_units,
        cross_study_types=tiers,external_datasets=sorted(set(ext.dataset)),duration_donors=duration_donors,subtype_comparisons=len(seen))
    if public:
        res['distribution']=PUBLIC
        res['donor_audit']='Source release only. Donor overlap and duration counts cannot be rechecked here.'
    if (pack/'SHA256SUMS').is_file() or full:
        res['full']=full_inventory(pack,m,hash_all=full)
        res['matrix_checks']=audit_matrices(pack,support,train)
        check(res['full']['processed']==res['matrix_checks']['datasets']==res['full']['group_profiles'],'Full inventory mismatch')
        check(digest(pack/'myeloid_review.tsv')==digest(pack/'calibration/validation/myeloid_review.tsv'),'Myeloid review copy')
        comparison=table('myeloid_review.tsv')
        subset=comparison[comparison.donor.eq('Overall')]
        check(set(subset.dataset)=={'GSE178360','Rustam_T','Rustam_preT','GSE171541','GSE173896'},'Myeloid comparison sources')
        check((subset.neutrophils>=subset.neutrophils_called_mono+subset.neutrophils_rejected).all(),'Myeloid counts')
        check(pd.to_numeric(subset.auc_pair).between(0,1).all(),'Pair AUC')
        res['myeloid_check']=dict(groupings=len(subset),studies=4)
        dup=table('calibration/repeated_fingerprints.tsv.gz')
        check(not dup.between_cohort.any(),'Potential donor overlap between releases')
        overlap=set(dup[dup.between_dataset].dataset)
        check(overlap.issubset({'Emphysema_AT2','Emphysema_structural'}),'Undocumented nested source')
        res['duplicate_check']=dict(informative=table('calibration/fingerprint_coverage.tsv').tested.sum().item(),
            across_cohorts=int(dup.between_cohort.sum()),nested=int(dup.loc[dup.between_dataset,'umi_hash'].nunique()))
    return res

def audit_matrices(pack,support,training):
    import h5py
    from anndata.io import read_elem
    matrices=pd.read_table(pack/'matrices.tsv')
    counts=Counter()
    for ds,s in matrices.groupby('dataset'):
        check(len(s)==2 and len(set(s.branch))==2,'Pairs '+ds)
        columns={}
        for row in s.itertuples():
            f=pack/row.path
            check(f.stat().st_size==row.bytes,'Size '+ds)
            with h5py.File(f,'r') as h:
                check(tuple(h['X'].attrs['shape'])==(row.rows,row.genes),'Shape '+ds)
                genes=read_elem(h['var']).index
                check(genes.is_unique and len(genes)==row.genes,'Feature axes '+ds)
                columns[row.branch]=genes
                if row.branch=='processed':
                    size=row.rows;counts[row.unit_type]+=size
                    check(h['X/indptr'].shape[0]==size+1 and h['X/indptr'][-1]==h['X/data'].shape[0],'CSR offsets '+ds)
                else:
                    m=read_elem(h['obs'])
                    ss=support[support.dataset==ds].drop_duplicates(subset=['block']).set_index('block')
                    check(m.index.is_unique and set(ss.index).issubset(set(m.index)),'Profile support '+ds)
                    check(np.array_equal(m.loc[ss.index,'cells'].to_numpy(),ss.cells.to_numpy()),'Cell totals '+ds)
                    check(set(training[training.dataset==ds].uid).issubset(set(m.loc[m.role=='train','unit'])),'Invalid training unit '+ds)
        check(columns['processed'].equals(columns['sample_profiles']) and int(m.cells.sum())==size,'Profile input mismatch '+ds)
    return dict(rows_by_unit_type=dict(counts),datasets=matrices.dataset.nunique())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference');p.add_argument('--version');p.add_argument('--full',action='store_true',help='Also hash the complete installation')
    a=p.parse_args();pack=resolve(a.reference,a.version)
    print(json.dumps(audit(pack,a.full),ensure_ascii=False,indent=2))
