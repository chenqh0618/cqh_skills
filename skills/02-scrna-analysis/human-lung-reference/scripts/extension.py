"""Host RNA from additional public tissue cohorts without reusable cell annotations.

These projections are supplementary. They are never anchors or independent identity benchmarks.
"""
from pathlib import Path
import gzip,io,re,tarfile,shutil,tempfile
import h5py
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits
from anndata.io import read_elem
from identity_model import discriminate,apply_calls,filename
import sources as z
from sources import tab
PUBLIC=[296912,279570,319646,168191,270667,269390,302339,304561,227691]
def clinical(n):
    src=(z.PRO/'geo'/f'{n}.gsm').read_text()
    if any('!Sample_organism_ch1 = Homo sapiens' not in s for s in src.split('^SAMPLE = ')[1:]):
        raise ValueError('Unexpected source species')
    d=z.gsm(n).reset_index().set_index('gsm')
    present={s.splitlines()[0]:bool(re.search(r'!Sample_supplementary_file_1 = (?!NONE)\S+',s)) for s in src.split('^SAMPLE = ')[1:]}
    h=pd.DataFrame(index=d.index)
    h['library_id']=d.index;h['sample_id']=d.title;h['donor_id']=d.title
    h['age']=d.get('age','unknown')
    h['sex']=d.Sex.str.lower().replace({'m':'male','f':'female'}) if 'Sex' in d else 'unknown'
    h['stage']=z.stage_age(pd.to_numeric(h.age,errors='coerce'))
    h['method']='tissue';h['site']='lung';h['tumor']='unknown';h['smoking']='unknown'
    h['unit_type']='donor';h['smoking_original']=d.get('smoking status','unknown')
    h['included']=pd.Series(present)
    if n==302339:
        h['donor_id']=d['subject identity']
        h['method']='lung surgery';h['tumor']='mixed_surgical'
        h['smoking_original']=d.smoke;h['smoking']=d.smoke.str.lower()
        h['pack_years']=d.packyear;h['quit_original']=d.quitdate
        year=d.quitdate.str.fullmatch(r'(19|20)\d\d') & d.smoke.eq('Former')
        h['quit_year']=d.quitdate.where(year,'unknown')
        h['quit_basis']=np.select([year,d.smoke.eq('Former')],['calendar_year_only','former_only'],default='unknown')
        h['severity']=d.gold;h['lung_function']=d.fev1;h['fev1_fvc_pct']=d['fev1/fvc']
        h['emphysema']=d['lobe emphysema'];h['laa_pct']=d['lobe emphysema_severity_laa%']
        h['cohort_arm']=d['subject group'];h['condition']=d.copd.replace({'Control':'non_COPD'})
        h['site']=d.lobe;h['steroids']=d.steroids;h['platform']='10x 5prime v2'
        if h.included.sum()!=65 or d[h.included]['subject identity'].nunique()!=56:raise ValueError('Polverino keys')
    if n==304561:
        is_spatial={s.splitlines()[0]:('Spatial transcriptomics' in s.split('!Sample_data_processing')[0])
                    for s in src.split('^SAMPLE = ')[1:]}
        h['included']&=~pd.Series(is_spatial)
        if h.included.sum()!=17:raise ValueError('Visium filter')
        # Only pool suffixes that explicitly share a parent ID and all recorded clinical values.
        h['donor_id']=d.title.str.replace(r'^IR_(?:LL|RL)_(\d{3}).*',r'IR_\1',regex=True)
        h['condition']=d['disease state'].replace({'Normal':'non_COPD'})
        h['smoking']=d['smoking status'].map({'Current Smoker':'current','Former Smoker':'former','Non Smoker':'non_smoker'})
        h['tumor']='no';h['method']='donor_lung';h['site']='parenchymal, peribronchial and subpleural'
        h['unit_type']='source_group';h['platform']='10x'
    if n==270667:
        h['included']&=d.title.str.contains(', Tissue, scRNA',regex=False)
        h['donor_id']=d.title.str.split(',').str[0];h['method']='surgical_resection';h['site']='peripheral lung'
        h['tumor']='distant';h['condition']=d.title.str.split(', ').str[1].replace({'Control':'NonTumor'})
        h['severity']=d['gold grade'];h['pack_years']=d['pack years'].replace('-','unknown')
        h['smoking']=d['smoking status'].map({'Ex':'former','current':'current','Never':'never'})
        if h.included.sum()!=6:raise ValueError('GSE270667 tissue')
    if n==269390:
        h['condition']='COPD';h['method']='lung_explant';h['site']='distal lung';h['smoking']='former'
        h['smoking_original']='former (series design)';h['tumor']='no'
    if n==279570:
        h['donor_id']=d.title.str.split(',').str[0]
        h['condition']=np.where(d.title.str.startswith('COPD'),'COPD','non_COPD')
        h['severity']=np.where(h.condition.eq('COPD'),'mild_or_moderate','unknown')
        h['platform']='Microwell'
    if n==296912:
        h['condition']=np.where(d['diseases state'].str.startswith('COPD'),'COPD','non_COPD')
        h['method']='surgical_resection';h['severity']=d['diseases state']
        h['unit_type']='specimen';h['tumor']='surgical_unknown'
    if n==319646:
        h['smoking']=d['smoking status'].map({'Non Smoker':'non_smoker','Current Smoker':'current','Unknown':'unknown'})
        h['condition']=d['disease state'].replace({'Normal':'HIV_negative','HIV+':'HIV_positive'})
        h['method']='frozen tissue';h['assay']='scRNA_fixed';h['platform']='10x Fixed RNA'
    if n==168191:
        h['included']&=d.tissue.eq('Peripheral lung')
        h['donor_id']=d.title.str.extract(r'^((?:Donor|COPD) \d+)',expand=False)
        h['condition']=d.diagnosis;h['site']='peripheral lung'
        h['method']=np.where(h.condition.eq('Healthy'),'donor_lung','lung_explant')
        h['tumor']='no'
        if h.included.sum()!=15 or h[h.included].donor_id.nunique()!=9:raise ValueError('Burns site keys')
        h['included']&=h.condition.eq('COPD')
    if n==227691:
        h['condition']=np.where(d['disease state'].eq('no COPD'),'NonTumor','COPD')
        h['severity']=d['disease state']
        h['method']='surgical_resection';h['tumor']='distant'
    if n==222374:
        h['condition']=d['disease state'];h['tumor']='no';h['site']='lung parenchyma'
        h['method']=np.where(h.condition.eq('Healthy'),'donor_lung','lung_explant')
        h['enrichment']='EpCAM positive'
    if 'quit_basis' not in h:h['quit_basis']=np.where(h.smoking.eq('former'),'former_only','unknown')
    take=h[h.included]
    if take[['donor_id','smoking','condition']].isna().any().any():raise ValueError('Unknown category '+str(n))
    if (take.groupby('donor_id')[['age','sex','condition','smoking']].nunique()>1).any().any():raise ValueError('Donor conflict '+str(n))
    tab(h,z.PRO/'qc'/f'GSE{n}_clinical_link.tsv')
    return take.drop(columns='included')

def read_h5(stream):
    with h5py.File(stream,'r') as f:
        if 'matrix' in f:
            v=f['matrix'];g=v['features']
            feat=pd.DataFrame({'id':g['id'].asstr()[:],'symbol':g['name'].asstr()[:],'kind':g['feature_type'].asstr()[:]})
        elif len(f)==1:
            v=next(iter(f.values()))
            feat=pd.DataFrame({'id':v['genes'].asstr()[:],'symbol':v['gene_names'].asstr()[:],'kind':'Gene Expression'})
        else:raise ValueError('Unsupported 10x layout')
        x=sparse.csr_matrix((v['data'][:],v['indices'][:],v['indptr'][:]),shape=tuple(v['shape'][:])[::-1])
        bc=pd.Index(v['barcodes'].asstr()[:] if x.shape[0] else [],dtype=str)
        keep=feat.kind.eq('Gene Expression')
        return x[:,keep.to_numpy()],feat.loc[keep,['id','symbol']].reset_index(drop=True),bc

def read_nested(stream):
    with tarfile.open(fileobj=stream,mode='r:gz') as bundle:
        pieces={}
        for member in bundle:
            nm=Path(member.name).name
            if not member.isfile() or nm.startswith(('.','_')):continue
            t=nm.split('.')[0]
            if t not in ('features','barcodes','matrix'):continue
            if t in pieces:raise ValueError('Repeated nested file')
            fh=bundle.extractfile(member)
            if nm.endswith('.gz'):fh=gzip.GzipFile(fileobj=fh)
            if t=='matrix':
                with threadpool_limits(limits=3):pieces[t]=mmread(fh).astype('f4').T.tocsr()
            else:pieces[t]=pd.read_table(fh,header=None,keep_default_na=False)
        g=pieces['features'];valid=g.iloc[:,2].eq('Gene Expression') if len(g.columns)>2 else pd.Series(True,index=g.index)
        return pieces['matrix'][:,valid.to_numpy()],g.loc[valid].iloc[:,:2].reset_index(drop=True),pd.Index(pieces['barcodes'][0])

def inputs(n,meta):
    path=z.RAW/f'GSE{n}_RAW.tar'
    if n==227691:
        yield from barcoded_archive(path,meta)
        return
    if n in [270667,269390,279570]:
        if n==269390:
            # GEO omitted the separator before each component.
            with tarfile.open(path) as tar:
                for gsm in meta.index:
                    def one(suffix):
                        files=[m for m in tar if m.name.startswith(gsm+'_') and m.name.endswith(suffix)]
                        if len(files)!=1:raise ValueError(gsm+' '+suffix)
                        return gzip.GzipFile(fileobj=tar.extractfile(files[0]))
                    with threadpool_limits(limits=3):x=mmread(one('matrix.mtx.gz')).astype('f4').T.tocsr()
                    g=pd.read_table(one('features.tsv.gz'),header=None,keep_default_na=False)
                    ids=pd.read_table(one('barcodes.tsv.gz'),header=None)[0]
                    yield gsm,x,g,pd.Index(ids)
        else:
            for name,x,g,bc in z.read10x(path,lambda v:v.split('_')[0] in meta.index):
                yield name.split('_')[0],x,g,pd.Index(bc)
        return
    with tarfile.open(path) as tar:
        for member in tar:
            gsm=Path(member.name).name.split('_')[0]
            if gsm not in meta.index or not member.isfile():continue
            stream=tar.extractfile(member)
            if n in [302339,296912,168191]:
                yield (gsm,*read_h5(stream))
            elif n in [304561,319646]:
                yield (gsm,*read_nested(stream))
            else:raise ValueError('Unknown RNA input '+str(n))


def barcoded_archive(path,meta):
    """Assign GSE227691 barcode lists only after a one-to-one match to expressed GEM partitions."""
    from scipy.optimize import linear_sum_assignment
    raw=z.RAW
    g=pd.read_table(raw/'GSE227691_features.tsv.gz',header=None,keep_default_na=False)
    if not g[0].str.startswith('ENSG').all() or len(g)!=33694:raise ValueError('GSE227691 human feature conflict')
    with threadpool_limits(limits=3):x=mmread(raw/'GSE227691_matrix.mtx.gz').astype('f4').T.tocsr()
    cells=np.diff(x.indptr)
    if x.shape!=(8847360,len(g)):raise ValueError('barcode partitions')
    by={}
    with tarfile.open(path) as tar:
        for member in tar:
            if not member.isfile():continue
            gsm=Path(member.name).name.split('_')[0]
            s=pd.read_csv(gzip.GzipFile(fileobj=tar.extractfile(member)),header=None)[0]
            if not s.str.endswith('-1').all() or not s.is_unique:raise ValueError(gsm)
            by[gsm]=pd.Index(s.str.removesuffix('-1'))
    if set(by)!=set(meta.index):raise ValueError('missing GEM sample')
    matches={};support=[]
    with gzip.open(raw/'GSE227691_barcodes.tsv.gz','rt') as f:
        for slot,bc in enumerate(pd.read_table(f,header=None,chunksize=737280),1):
            if len(bc)!=737280 or not bc[0].str.endswith('-'+str(slot)).all():raise ValueError('unexpected GEM segment')
            ids=pd.Index(bc[0].str.removesuffix('-'+str(slot)))
            if not ids.is_unique:raise ValueError('GEM barcode collision')
            for gsm,keys in by.items():
                pos=ids.get_indexer(keys)
                if (pos<0).any():raise ValueError('barcode not in GEM library')
                loc=pos+(slot-1)*len(ids)
                matches[gsm,slot]=loc
                support.append([gsm,slot,len(keys),np.count_nonzero(cells[loc]),np.sum(cells[loc]>=200),np.median(cells[loc])])
    d=pd.DataFrame(support,columns='gsm slot n nonempty above_200 median_features'.split())
    a=d.pivot(index='gsm',columns='slot',values='above_200')
    i,j=linear_sum_assignment(-a.to_numpy())
    a0=a.to_numpy();setmap={a.index[k]:int(a.columns[h]) for k,h in zip(i,j)}
    d['matched']=d.gsm.map(setmap)==d.slot
    tab(d,z.PRO/'qc'/'GSE227691_gem_check.tsv')
    if len(i)!=12 or not (np.argmax(a0,axis=1)[i]==j).all() or not (np.argmax(a0,axis=0)[j]==i).all():
        raise ValueError('ambiguous GEM match')
    selected=d[d.matched]
    if (selected.nonempty<.95*selected.n).any() or (selected.above_200<.5*selected.n).any() or (np.sort(a0,axis=1)[:,-2]>.2*a0[i,j]).any():
        raise ValueError('insufficient barcode evidence')
    for gsm in meta.index:
        slot=setmap[gsm]
        yield gsm,x[matches[gsm,slot]],g,by[gsm]+'-'+str(slot)

def annotate(n,modeldir):
    name='GSE'+str(n)
    d=clinical(n)
    with np.load(Path(modeldir)/filename('adult'),allow_pickle=False) as f:model=dict(f)
    rules=pd.read_table(Path(modeldir)/'adult.calibration.tsv')
    credible=rules[(rules.level=='l2')&rules.evidence.eq('cross_study')].label
    data=[];meta=[];features=[];stats=[]
    for gsm,x,g,bc in inputs(n,d):
        if not bc.is_unique or x.shape!=(len(bc),len(g)):raise ValueError(gsm+' invalid matrix')
        if len(g)<7500:raise ValueError('sparse gene features')
        x=x.tocsr();x.sum_duplicates();x.eliminate_zeros()
        gene=g.iloc[:,1].astype(str)
        key=pd.Index(g.iloc[:,0].astype(str))
        if n==168191:
            # COPD4 has gene symbols in both feature columns. Align only single-copy names.
            valid=~gene.duplicated(keep=False)&gene.notna()
            x=x[:,valid.to_numpy()];gene=gene[valid];key=pd.Index(gene)
        if not key.is_unique:raise ValueError('ambiguous features '+gsm)

        counts=np.asarray(x.sum(1)).ravel()
        mt=np.asarray(x[:,gene.str.startswith('MT-').to_numpy()].sum(1)).ravel()/np.maximum(1,counts)
        keep=(np.diff(x.indptr)>=300)&(mt<=.2)
        if not keep.any():
            stats.append([gsm,len(bc),len(gene),int((counts>0).sum()),0,int(gene.str.startswith('MT-').sum()),None,None])
            print(name,gsm,'no cells passed',len(bc),flush=True)
            continue
        features.append(pd.Series(gene.to_numpy(),index=key,name=gsm))
        a=pd.DataFrame({k:val for k,val in d.loc[gsm].items()},index=gsm+'|'+bc[keep])
        a['source_barcode']=bc[keep]
        data.append(x[keep].astype('f4'));meta.append(a)
        stats.append([gsm,len(bc),len(gene),int((counts>0).sum()),int(keep.sum()),int(gene.str.startswith('MT-').sum()),
                      np.median(counts[keep]),np.median(mt[keep])])
        print(name,gsm,len(bc),int(keep.sum()),flush=True)
    if set(d.index)!=set(r[0] for r in stats) or len(d)!=len(stats) or not features:raise ValueError('unexpected tissue coverage '+name)
    common=pd.concat(features,axis=1,join='inner')
    common=common[common.nunique(axis=1)==1]
    if len(common)<7500:raise ValueError('feature intersection '+name)
    ix=common.index;genes=common.iloc[:,0].to_numpy()
    mats=[x[:,q.index.get_indexer(ix)] for x,q in zip(data,features)]
    del data
    x=sparse.vstack(mats,format='csr');del mats
    m=pd.concat(meta,verify_integrity=True);del meta
    zs,sym=z.symbols(x,genes)
    predictions=[]
    for start in range(0,len(m),2048):
        part=z.normalize(zs[start:start+2048])
        calls,_=discriminate(part,sym,model)
        predictions.append(apply_calls(calls,rules))
    result=pd.concat(predictions,ignore_index=True).set_axis(m.index)
    result['reference_label']=result.l2.where(result.l2.isin(credible),'unknown')
    m['source_label']=result.reference_label;m['predicted_top']=result.l2_top
    m['label_parent']=result.l1
    audit=pd.DataFrame(stats,columns='gsm submitted features nonempty qc mitochondrial_features median_umi median_mt_fraction'.split()).set_index('gsm')
    audit['accepted']=m.source_label.ne('unknown').groupby(m.library_id).sum().reindex(audit.index,fill_value=0)
    audit['common_features']=len(sym);audit['model_coverage']=np.isin(model['genes'],sym).mean()
    tab(audit,z.PRO/'qc'/(name+'_map.tsv'),True)
    tab(result[['l1','l2','l2_top','reference_label','l1_reason','l2_reason','similarity','l2_gap']],z.PRO/'qc'/(name+'_predictions.tsv.gz'),True)
    z.save(name,x,genes,m,gene_ids=ix,role='candidate',annotation='candidate')
    print('mapped',name,len(m),int(audit.accepted.sum()),len(sym),flush=True)

def build(modeldir,numbers=PUBLIC):
    for n in numbers:annotate(n,modeldir)


def hu_emphysema():
    """Use the complete primary-epithelium annotation. Infer unmatched controls only at study level."""
    n=222374;meta=clinical(n);rows=[];links={}
    with tempfile.TemporaryDirectory(dir=z.WORK) as temp:
        path=Path(temp)/'annotated.h5ad'
        with gzip.open(z.RAW/'GSE222374_annoted_fullSize.h5ad.gz') as src,path.open('wb') as out:
            shutil.copyfileobj(src,out)
        data=ad.read_h5ad(path)
        m=data.obs.copy()
        barcode=m.index.str.split('_').str[-1]
        with tarfile.open(z.RAW/'GSE222374_RAW.tar') as tf:
            for item in tf:
                if not item.isfile():continue
                gsm=item.name.split('_')[0]
                with gzip.GzipFile(fileobj=tf.extractfile(item)) as src,path.open('wb') as out:shutil.copyfileobj(src,out)
                with h5py.File(path) as f:bc=read_elem(f['obs']).index.str.replace('-1$','',regex=True)
                count=m.assign(overlap=barcode.isin(bc)).groupby('identifier',observed=True).overlap.agg(['size','sum']).sort_values('sum',ascending=False)
                top=count.index[0];num=count.iloc[0]
                if num['sum']<.98*num['size'] or count.iloc[1]['sum']>.1*num['size'] or top in links:raise ValueError('Hu link '+gsm)
                links[top]=gsm;rows.append([top,gsm,len(bc),*num.tolist(),int(count.iloc[1]['sum'])])
    if set(links.values())!=set(meta.index) or m.identifier.nunique()!=10:raise ValueError('Hu sample count')
    tab(pd.DataFrame(rows,columns='source gsm raw author matched next'.split()),z.PRO/'qc/GSE222374_link.tsv')
    q=pd.DataFrame(index=m.index);q['donor_id']=m.identifier.astype(str)
    q['sample_id']=q.donor_id;q['library_id']=q.donor_id.map(links).fillna(q.donor_id)
    for k in ['condition','age','sex','method']:q[k]=q.library_id.map(meta[k])
    if q.loc[q.condition=='COPD','donor_id'].nunique()!=6:raise ValueError('Hu cases')
    # The paper states 6 cases and 4 controls. Three controls have no individual GSM in this release.
    q['condition_basis']=np.where(q.condition.isna(),'inferred_control_from_complement','GSM')
    q['condition']=q.condition.fillna('non_COPD').replace({'Healthy':'non_COPD'})
    q['method']=q.method.fillna('control_lung')
    q['stage']=np.where(q.age.notna(),'adult','unknown')
    q['source_label']=m.cell_type
    z.save('GSE222374',data.X,data.var_names,q,site='lung parenchyma',role='support',tumor='no',enrichment='EpCAM positive')
