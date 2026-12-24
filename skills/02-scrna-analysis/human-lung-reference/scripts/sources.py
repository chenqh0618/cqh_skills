"""Read only tissue-resolved RNA and attach explicit evidence and biological units."""
import re, gzip, tarfile, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import h5py
from scipy import sparse
from anndata.io import read_elem
from scipy.io import mmread
from threadpoolctl import threadpool_limits
from ref_store import protect_outputs, clinical_file

def setup(root,cache):
    global BASE,RAW,PRO,WORK,PROC
    BASE=Path(root);WORK=Path(cache)
    protect_outputs(BASE,WORK)
    RAW=BASE/'raw';PRO=BASE/'provenance';PROC=BASE/'processed'
    for p in [RAW,PRO,PROC,WORK,PRO/'qc']:p.mkdir(parents=True,exist_ok=True)

def tab(df,p,idx=False):
    df.to_csv(p,sep='\t',index=idx,float_format='%.8g',
              compression={'method':'gzip','mtime':0} if str(p).endswith('.gz') else None)

def textval(v):
    return v.astype('string').fillna('unknown').replace({'':'unknown','nan':'unknown','NaN':'unknown','NA':'unknown','N/A':'unknown'})

def reorder(x,old,new,axis=0):
    ix=pd.Index(old).get_indexer(new)
    if (ix<0).any():raise ValueError(f'unmatched axis {axis}: {list(new[ix<0][:3])}')
    return x[ix] if axis==0 else x[:,ix]

def normalize(x):
    x=x.astype('f4',copy=True).tocsr()
    c=np.asarray(x.sum(1)).ravel()
    x.data*=np.repeat(1e4/np.maximum(c,1),np.diff(x.indptr))
    np.log1p(x.data,out=x.data)
    return x

def symbols(x,names,log=False):
    names=pd.Index(names).astype('string').str.strip()
    valid=~names.isna() & ~names.isin(['','NA','nan','None','unknown','-']) & ~names.str.match(r'^ENS(G|MUSG)\d+',na=False)
    if log and not names[valid].is_unique:raise ValueError('cannot collapse duplicated log values')
    g=names[valid].unique().astype(str)
    take=np.flatnonzero(valid)
    if g.size==len(take):
        return (x if valid.all() else x[:,take]),g
    mat=sparse.csr_matrix((np.ones(len(take),dtype='f4'),(take,g.get_indexer(names[valid]))),shape=(len(names),len(g)))
    return (x@mat).tocsr(),g

def save(name,x,genes,meta,*,input_scale='counts',gene_ids=None,**vals):
    m=meta.copy()
    if x.shape!=(len(m),len(genes)) or not len(m) or not m.index.is_unique:
        raise ValueError((name,x.shape,len(m),len(genes),m.index.duplicated().sum()))
    for k,v in vals.items():m[k]=v
    m['dataset']=name
    for col,default in dict(study=name,sample_id=m.donor_id,assay='scRNA',annotation='author',
            role='support',smoking='unknown',smoking_original='unknown',age='unknown',age_unit='years',
            sex='unknown',pack_years='unknown',quit_months='unknown',quit_basis='unknown',
            severity='unknown',lung_function='unknown',tumor='unknown',site='lung',method='tissue',unit_type='donor',
            enrichment='unknown',cohort=name).items():
        if col not in m:m[col]=default
    if 'library_id' not in m:m['library_id']=m.sample_id
    if 'original' not in m:m['original']=m.source_label
    for k in m:m[k]=textval(m[k])
    if not set(m.stage).issubset({'adult','pediatric','fetal','unknown'}):raise ValueError('invalid stage')
    train=m.role.eq('train')
    if not (m.tumor[train].eq('no')&m.condition[train].eq('Healthy')&m.stage[train].ne('unknown')&m.unit_type[train].eq('donor')&m.donor_id[train].ne('unknown')).all():
        raise ValueError('invalid training donor '+name)
    m.index=pd.Index(name+'|'+m.index.astype(str),name='cell_id')
    if not sparse.issparse(x):x=sparse.csr_matrix(x)
    x=x.astype('f4',copy=False).tocsr()
    x.sum_duplicates();x.eliminate_zeros();x.sort_indices()
    if x.data.min(initial=0)<0 or not np.isfinite(x.data).all():raise ValueError(name+' invalid RNA')
    if input_scale=='counts':
        for j in range(0,x.nnz,10000000):
            z=x.data[j:j+10000000]
            if np.max(np.abs(np.rint(z)-z),initial=0)>1e-4:raise ValueError(name+' noninteger counts')
    elif input_scale!='log1p_CP10K':raise ValueError('unknown scale')
    x,g=symbols(x,genes,input_scale!='counts')
    t=pd.DataFrame({'input':gene_ids if gene_ids is not None else genes,'symbol':np.asarray(genes)})
    t['kept']=t.symbol.isin(g)
    tab(t,PRO/'qc'/f'{name}.genes.tsv.gz')
    ok=np.diff(x.indptr)>0
    if not ok.all():
        tab(m.loc[~ok],PRO/'qc'/f'{name}.empty.tsv.gz',True);m=m.loc[ok];x=x[ok]
    x.sort_indices()
    for k in m:m[k]=pd.Categorical(m[k].astype(object))
    a=ad.AnnData(x,obs=m,var=pd.DataFrame(index=pd.Index(g,name='gene')))
    a.uns.update(input_scale=input_scale,species='Homo sapiens',barcode_prefix=name+'|')
    print('write',name,a.shape,'nnz',x.nnz,'donors/units',m.donor_id.nunique(),'labels',m.source_label.nunique(),flush=True)
    p=PROC/(name+'.h5ad')
    a.write_h5ad(p.with_suffix('.tmp'),compression='gzip',compression_opts=1)
    p.with_suffix('.tmp').replace(p)
    sample_table(m,PRO/'qc'/f'{name}.samples.tsv')
    tab(m.groupby(['condition','source_label'],observed=True).size().reset_index(name='cells'),PRO/'qc'/f'{name}.labels.tsv')

def sample_table(m,path):
    omit=['author_id','original_cluster','ontology_id','ontology_label','original','source_label','hlca_label',
          'label_parent','predicted_top','cellref','metacell_size','source_barcode','metacell_donors']
    tab(m.drop(columns=omit,errors='ignore').drop_duplicates(),path)

def load_frame(o,keys):
    return pd.DataFrame({k:read_elem(o[k]) for k in keys},index=pd.Index(o[o.attrs['_index']].asstr()[:]))

def stage_age(y):
    return np.select([y.ge(18).fillna(False),y.between(0,18,inclusive='left').fillna(False)],['adult','pediatric'],default='unknown')

def cx(filename):
    with h5py.File(RAW/filename,'r') as f:
        d=read_elem(f['obs']);var=read_elem(f['raw/var'])
        if not d.tissue_type.astype(str).eq('tissue').all():raise ValueError('CX tissue type')
        x=read_elem(f['raw/X']).tocsr()
    m=pd.DataFrame(index=d.index)
    m['donor_id']=d.donor_id;m['sex']=d.sex;m['site']=d.tissue
    m['assay']=d.suspension_type.map({'cell':'scRNA','nucleus':'snRNA'})
    if m.assay.isna().any():raise ValueError('unknown CX suspension')
    m['platform']=d.assay;m['ontology_label']=d.cell_type;m['ontology_id']=d.cell_type_ontology_term_id
    m['age']=d.development_stage.astype(str).str.extract('^([0-9]+)-year-old',expand=False)
    m['age_original']=d.development_stage;m['stage']=stage_age(pd.to_numeric(m.age))
    m['condition']=d.disease.astype(str).replace({'normal':'Healthy','pulmonary emphysema':'Emphysema'})
    return x,var,d,m

def cxsave(name,x,var,m,**kwargs):
    save(name,x,var.feature_name.to_numpy(),m,gene_ids=var.index,**kwargs)

def barnes():
    """The deposited Barnes leukocyte object reuses the 12 donors selected for He."""
    x,g,d,m=cx('CXec329_77559.h5ad')
    if not d.tissue.eq('lung').all() or not d.disease.eq('normal').all():raise ValueError('Barnes tissue')
    he=pd.read_table(PRO/'qc/HeFetal.samples.tsv').donor_id
    if len(set(d.donor_id)&set(he))!=12:raise ValueError('Barnes overlap')
    reason=np.select([d.donor_id.isin(he),d.donor_id.eq('pooled'),d.domain.eq('Artifact 1'),d.broad_type.eq('Others'),
        d.celltype.isin(['Megk','Megk progenitor'])],['overlap_He','pool','artifact','off_target','megakaryocyte'],default='retain')
    tab(d.assign(reason=reason).groupby(['donor_id','project','reason'],observed=True).size().reset_index(name='cells'),
        PRO/'qc/Barnes_filter.tsv')
    use=reason=='retain'
    m['age']=d.development_stage.astype(str).str.extract(r'(\d+)',expand=False)
    if not d.development_stage[use].astype(str).str.contains('post-fertilization').all():raise ValueError('unexpected fetal stage')
    m['source_label']=d.celltype;m['label_parent']=d.broad_type
    m['library_id']=pd.Index(d.index).str.split('-Imm_',n=1).str[-1]
    m['sample_id']=d.donor_id.astype(str)+'_'+d.project.astype(str)
    m['project']=d.project;m['primary_record']=d.is_primary_data
    cxsave('Barnes',x[use],g,m.loc[use].copy(),stage='fetal',age_unit='PCW',role='support',method='dissection',
         enrichment='leukocyte',condition='Healthy',tumor='no')

def pediatric_injury():
    x,g,d,m=cx('CX3a5db_271381.h5ad')
    wang=pd.read_table(PRO/'qc/Wang.samples.tsv').donor_id
    if not d.tissue.eq('middle lobe of right lung').all():raise ValueError('BPD site')
    use=d.is_primary_data.astype(bool)
    if not d.donor_id.isin(wang).eq(~use).all():raise ValueError('BPD overlap has changed')
    m['source_label']=d.author_cell_type
    m['cellref']=d['CellRef-level3'];m['label_parent']=d.lineage_level1
    m['sample_id']=d.sample_id;m['library_id']=d.sample_id
    m['condition']=d.author_disease.map({'control':'Healthy','chronic BPD':'BPD_chronic',
       'healed BPD':'BPD_healed','active evolving BPD':'BPD_active_evolving'})
    m['age']=d.age;m['age_unit']=d['age-unit']
    m['birth_ga']=d.ga.astype(str)+' weeks';m['severity']=d.author_disease
    m['postmenstrual_weeks']=d.pma
    m['role']=np.where(d.author_disease.eq('control'),'external','support')
    if m.condition.isna().any() or not m.condition.eq('Healthy').eq(d.disease.eq('normal')).all():raise ValueError('BPD condition')
    tab(d.groupby(['donor_id','is_primary_data','author_disease','age','age-unit'],observed=True).size().reset_index(name='nuclei'),PRO/'qc/BPD_filter.tsv')
    tab(d.groupby(['author_cell_type','CellRef-level3'],observed=True).size().reset_index(name='nuclei'),PRO/'qc/BPD_author_vs_atlas.tsv')
    cxsave('BPD',x[use.to_numpy()],g,m.loc[use].copy(),stage='pediatric',method='donor_lung')


def correct_age(m):
    # LMEX0000004388 donor table separates age since birth and gestational age at birth.
    y={'D032':3,'D046':3,'D062':4,'D088':1,'D122':31,'D139':3,'D150':1,'D175':29,'D231':33}
    ga={'D062':'31w4d','D088':'31w3d','D150':'29w0d','D032':'40w','D046':'40w','D139':'40w'}
    if not set(m.donor_id).issubset(y):raise ValueError('unexpected Wang donor')
    m['hlca_age']=m.age;m['age']=m.donor_id.astype(str).map(y)
    m['age_unit']=np.where(m.donor_id.isin(['D062','D088','D150']),'day','years')
    m['birth_ga']=m.donor_id.astype(str).map(ga)

def hlca(path,only=None):
    """Split the exact full CELLxGENE asset by contributing cohort and retained site."""
    with h5py.File(path,'r') as f:
        keys='study dataset sample donor_id lung_condition tissue tissue_coarse_unharmonized tissue_detailed_unharmonized tissue_sampling_method suspension_type smoking_status age_or_mean_of_age_range age_range development_stage sex core_or_extension ann_finest_level original_ann_nonharmonized ann_level_1'.split()
        d=load_frame(f['obs'],keys)
        v=f['raw/var'];g=read_elem(v['feature_name']);ens=v['_index'].asstr()[:]
        if not d.index.is_unique:raise ValueError('HLCA duplicate barcodes')
        core=d.core_or_extension.eq('core')
        par=d.tissue_coarse_unharmonized.eq('parenchyma')&d.tissue_sampling_method.eq('donor_lung')
        names={'Banovich_Kropski_2020':'Banovich','Meyer_2019':'Madissoon2019','Teichmann_Meyer_2019':'VieiraBraga','Lafyatis_Rojas_2019':'Lafyatis','Misharin_2021':'Misharin','Misharin_Budinger_2018':'Reyfman','Krasnow_2020':'Travaglini','Barbry_Leroy_2020':'Deprez','Regev_2021':'Delorey','Schiller_2021':'Schiller2021','Schiller_2020':'Schiller2020','Sun_2020':'Wang'}
        select=core&par&d.study.isin(names)
        select|=core&d.study.eq('Krasnow_2020')&d.tissue_sampling_method.eq('surgical_resection')&d.tissue_detailed_unharmonized.str.contains('lobe',na=False)
        select|=core&d.study.eq('Barbry_Leroy_2020')&d.tissue_sampling_method.eq('biopsy')&d.tissue_coarse_unharmonized.eq('Intermediate Bronchi')&d.tissue_detailed_unharmonized.str.contains('lobe',na=False)
        select|=~core&d.study.isin(['Sun_2020','Regev_2021','Schiller_2020','Schiller_2021'])&d.tissue.eq('lung')&d.tissue_sampling_method.isin(['autopsy','autopsy_cryopreserved','donor_lung_cryopreserved','surgical_resection','lung_explant'])
        select|=~core&d.study.eq('Misharin_Budinger_2018')&d.lung_condition.eq('IPF')&d.tissue_sampling_method.isin(['lung_explant','biopsy_cryopreserved'])
        count=d.assign(selected=select).groupby(['study','dataset','lung_condition','tissue','tissue_sampling_method','core_or_extension','selected'],observed=True,dropna=False).size().reset_index(name='cells')
        tab(count,PRO/'qc'/'hlca_filter.tsv')
        print('HLCA',select.sum(),'selected',flush=True)
        a=f['raw/X'];ptr=a['indptr'][:]
        if tuple(a.attrs['shape'])!=(len(d),len(g)):raise ValueError('HLCA shape')
        ids={names[k]:np.flatnonzero((d.study.eq(k)&select).to_numpy()) for k in names if not only or names[k] in only}
        parts={k:[] for k in ids}
        for i in range(0,len(d),40000):
            end=min(i+40000,len(d))
            loc={k:v[(v>=i)&(v<end)]-i for k,v in ids.items()}
            if not any(map(len,loc.values())):continue
            lo,hi=ptr[i],ptr[end]
            x=sparse.csr_matrix((a['data'][lo:hi],a['indices'][lo:hi],(ptr[i:end+1]-lo).astype('i4')),shape=(end-i,len(g)))
            for k,j in loc.items():
                if len(j):parts[k].append(x[j])
        for name,idx in ids.items():
            x=sparse.vstack(parts.pop(name),format='csr')
            b=d.iloc[idx]
            m=pd.DataFrame(index=b.index)
            m['donor_id']=b.donor_id.astype(str).str.split('483747',n=1).str[-1]
            m['sample_id']=b['sample'];m['library_id']=b['dataset'].astype(str)+'|'+b['sample'].astype(str)
            m['age']=b.age_or_mean_of_age_range;m['age_range']=b.age_range;m['stage']=stage_age(m.age)
            m['sex']=b.sex;m['smoking_original']=b.smoking_status
            m['smoking']=b.smoking_status.map({'active':'current','never':'never','former':'former'})
            m['method']=b.tissue_sampling_method;m['site']=b.tissue.astype(str)
            known=b.tissue_detailed_unharmonized.notna()
            m.loc[known,'site']=b.loc[known,'tissue_detailed_unharmonized'].astype(str)
            m['hlca_label']=b.ann_finest_level;m['original']=b.original_ann_nonharmonized
            m['source_label']=textval(m.hlca_label).where(core.iloc[idx],textval(m.original))
            m['annotation']=np.where(core.iloc[idx],'consensus','author_via_atlas')
            m['tumor']=np.where(b.lung_condition.eq('Healthy (tumor adjacent)'),'adjacent',np.where(b.lung_condition.eq('Healthy'),'no','unknown'))
            m['condition']=b.lung_condition.astype(str).replace({'Healthy (tumor adjacent)':'NonTumor','End-stage lung fibrosis, unknown etiology':'PF_other'})
            m['role']=np.where(core.iloc[idx]&m.condition.eq('Healthy')&m.stage.eq('adult'),'train','support')
            if name=='Wang':m['role']=np.where(m.stage=='pediatric','train','support')
            m['assay']=b.suspension_type.map({'cell':'scRNA','nucleus':'snRNA'})
            m['origin']=b.study
            if name=='Wang':correct_age(m)
            m['quit_basis']=np.where(m.smoking=='former','former_only','unknown')
            save(name,x,g,m,gene_ids=ens)
            del x

def gsm(n):
    rows=[]
    for s in (PRO/'geo'/f'{n}.gsm').read_text().split('^SAMPLE = ')[1:]:
        record={'gsm':s.splitlines()[0],'title':re.search(r'!Sample_title = ([^\n]+)',s)[1]}
        record.update(dict(re.findall(r'!Sample_characteristics_ch1 = ([^:\n]+): (.*)',s)))
        rows.append(record)
    return pd.DataFrame(rows).set_index('title')

def read_text_counts(path,accept=None):
    """Gene by barcode, keep only requested tissue before concatenation."""
    blocks=[];genes=[];rows=[]
    with gzip.open(path,'rb') as stream:
        header=pd.Index(stream.readline().decode().rstrip().split('\t')[1:])
        take=header.isin(accept) if accept is not None else np.ones(len(header),bool)
        for line in stream:
            gene,values=line.rstrip().split(b'\t',1)
            arr=np.fromstring(values,dtype=np.int32,sep='\t')
            if len(arr)!=len(header):raise ValueError('matrix row length')
            genes.append(gene.decode());rows.append(arr[take])
            if len(rows)==200:
                blocks.append(sparse.csr_matrix(np.stack(rows)));rows=[]
        if rows:blocks.append(sparse.csr_matrix(np.stack(rows)))
    return sparse.vstack(blocks,format='csr').T.tocsr(),pd.Index(genes),header[take]

def xlsx_rows(path,sheet=1):
    """Read tabular values in an Excel XML sheet. Avoid platform-specific workbook properties."""
    import zipfile, xml.etree.ElementTree as ET
    with zipfile.ZipFile(path) as z:
        ss=[''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in z.namelist() else []
        with z.open(f'xl/worksheets/sheet{sheet}.xml') as src:
            for _,r in ET.iterparse(src):
                if r.tag.split('}')[-1]!='row':continue
                row={}
                for c in r.findall('{*}c'):
                    k=re.sub(r'\d','',c.get('r',''))
                    v=c.findtext('{*}v')
                    if c.get('t')=='s':v=ss[int(v)]
                    if c.get('t')=='inlineStr':v=''.join(c.itertext())
                    row[k]=v
                yield int(r.attrib['r']),row
                r.clear()

def read10x(path,subset=None):
    """Handle GEO tar archives without extracting unchecked file paths."""
    from collections import defaultdict
    triplets=defaultdict(dict)
    with tarfile.open(path) as tar:
        for member in tar:
            if not member.isfile():continue
            key=Path(member.name).name
            r=re.match(r'(.+?)[._-](barcodes|features|genes|matrix)\.(mtx|tsv|txt)(\.gz)?$',key)
            if r:triplets[r[1]][r[2]]=member
        for name,pieces in sorted(triplets.items()):
            if subset and not subset(name):continue
            def fh(k):
                v=tar.extractfile(pieces[k])
                return gzip.GzipFile(fileobj=v) if pieces[k].name.endswith('.gz') else v
            with threadpool_limits(limits=3):x=mmread(fh('matrix')).astype('f4').T.tocsr()
            feats=pd.read_table(fh('features' if 'features' in pieces else 'genes'),header=None)
            ids=pd.read_table(fh('barcodes'),header=None)[0]
            if x.shape!=(len(ids),len(feats)):raise ValueError('10x dimensions')
            yield name,x,feats,ids


def wang_bd():
    """Link BD nucleotide triplets against the nine count fingerprints per subindex."""
    d=pd.read_table(RAW/'GSE171541_CellType_Metadata.txt.gz')
    parts=d.cell_id.str.rsplit('_',n=1,expand=True)
    donor=parts[0];num=parts[1].astype(int)
    x,g,ids=read_text_counts(RAW/'GSE171541_UMI_count.txt.gz')
    bars=pd.Series(ids).str.split('_',expand=True)
    if not (bars[0]==donor).all():raise ValueError('BD sample order')
    seq=bars[1].str.split('.',expand=True)
    # For last-well 96 the submitted sequence carries to the next second well.
    code=num-1+96*(num%96==0)
    rebuilt=0;cross=[]
    for j,div in enumerate([9216,96,1]):
        expected=pd.crosstab(code//div%96,donor)
        actual=pd.crosstab(seq[j],bars[0])
        lut={tuple(v):i for i,v in zip(expected.index,expected.values)}
        if len(lut)!=96 or len(actual)!=96:raise ValueError('ambiguous BD digit')
        link={s:lut[tuple(v)] for s,v in zip(actual.index,actual.values)}
        if len(set(link.values()))!=96:raise ValueError('not bijective')
        rebuilt+=seq[j].map(link)*div
        cross.extend((j,k,v) for k,v in link.items())
    if not np.array_equal(rebuilt,code) or not ids.is_unique:raise ValueError('BD mismatched triplets')
    tab(pd.DataFrame(cross,columns=['position','segment','digit']),PRO/'qc/BD_decoder.tsv')
    m=pd.DataFrame(index=ids);m['donor_id']=donor.values;m['source_label']=d.cell_type.values;m['author_id']=d.cell_id.values
    a=gsm(171541)
    a.index=a.index.str.replace('_','.',regex=False).str.replace('COPD','copd.o',regex=False)
    for src,dest in [('age','age'),('group','smoking_original'),('gsm','library_id')]:m[dest]=m.donor_id.map(a[src])
    m['smoking']=m.smoking_original.map({'smoker':'current','non-smoker':'never'})
    m['condition']=m.donor_id.map(a.disease).replace({'healthy':'NonTumor'})
    if m.isna().any().any():raise ValueError('missing BD metadata')
    hist=next((PRO/'literature').glob('12931_2022_2293_MOESM7*'))
    clinical=pd.DataFrame([r for i,r in xlsx_rows(hist) if i>1]).set_index('A')
    clinical.index=clinical.index.str.replace('ctrl_old','ctl.o').str.replace('ctrl_young','ctl.y').str.replace('COPD','copd.o')
    if not m.age.eq(m.donor_id.map(clinical.C)).all() or not m.smoking.eq(m.donor_id.map(clinical.G.map({'Active':'current','Never':'never'}))).all():
        raise ValueError('Huang supplement link')
    m['sex']=m.donor_id.map(clinical.B.str.lower())
    m['severity']=m.donor_id.map(clinical.D.map({'Yes (II)':'GOLD_II','Yes (III)':'GOLD_III','No':'non_COPD'}))
    m['lesion_pathology']=m.donor_id.map(clinical.E)
    m['tumor']=np.where(m.lesion_pathology.eq('Adenocarcinoma'),'distant','distant_lesion')
    save('GSE171541',x,g,m,stage='adult',method='surgical_resection',platform='BD Rhapsody')

def kim():
    d=pd.read_table(RAW/'GSE131907_Lung_Cancer_cell_annotation.txt.gz',index_col=0)
    d=d[d.Sample_Origin.eq('nLung')]
    t=pd.DataFrame([r for i,r in xlsx_rows(RAW/'GSE131907_Lung_Cancer_Feature_Summary.xlsx') if r.get('D')=='nLung']).set_index('C')
    x,g,ids=read_text_counts(RAW/'GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz',d.index)
    if len(ids)!=len(d) or not set(d.Sample)==set(t.index):raise ValueError('Kim samples')
    m=d.loc[ids,['Sample','Cell_type.refined','Cell_subtype']].copy()
    m.columns=['sample_id','label_parent','source_label']
    for field,col in {'age':'G','sex':'F','smoking_original':'H','donor_id':'B'}.items():m[field]=m.sample_id.map(t[col])
    m['smoking']=m.smoking_original.map({'Cur':'current','Ex':'former','Never':'never'})
    m['quit_basis']=np.where(m.smoking=='former','former_only','unknown')
    save('GSE131907',x,g,m,condition='NonTumor',tumor='distant',stage='adult',method='surgical_resection')

def clinical_adams(m):
    path=next((PRO/'literature').glob('41467_2022_28062_MOESM7*'))
    tbl={r['B']:r for i,r in xlsx_rows(path,11) if i>=4 and r.get('A') in ['COPD','Control']}
    t=pd.DataFrame.from_dict(tbl,orient='index')
    check=m.donor_id.isin(t.index)
    if not m.loc[check,'condition'].eq(m.loc[check,'donor_id'].map(t.A.replace({'Control':'Healthy'}))).all():
        raise ValueError('Sauler link')
    ref=clinical_file('adams_donors.tsv')
    full=pd.read_table(ref,dtype=str,index_col='donor_id')
    if set(m.donor_id)!=set(full.index) or not m.condition.eq(m.donor_id.map(full.disease.replace({'Control':'Healthy'}))).all():
        raise ValueError('Adams donor crosswalk')
    z=full.join(t,how='inner')
    if not (z.sex.str[0].eq(z.C)&z.age.eq(z.D)&z.ever.str[0].eq(z.E)&z.disease.eq(z.A)).all():
        raise ValueError('Adams vs Sauler conflict')
    for k,c in {'pack_years':'F','fev1_pct':'G','fvc_pct':'H','fev1_fvc':'I'}.items():m[k]=m.donor_id.map(t[c])
    m['age']=m.donor_id.map(full.age)
    m['sex']=m.donor_id.map(full.sex.str.lower())
    m['ever_smoker']=m.donor_id.map(full.ever.str[0])
    m['lung_function']=m.fev1_pct
    m['smoking_original']=m.ever_smoker.map({'Y':'ever','N':'never'})
    m['smoking']=m.ever_smoker.map({'N':'never','Y':'ever_unspecified'})
    m['stage']=stage_age(pd.to_numeric(m.age,errors='coerce'))
    copd=check&m.condition.eq('COPD')
    if m.donor_id[copd].nunique()!=17:raise ValueError('Sauler COPD link')
    m.loc[copd,'smoking']='former'
    m['quit_basis']=np.where(copd,'former_only','unknown')
    m['severity']=np.where(copd,'advanced_emphysema','unknown')
    m['emphysema']=np.where(copd,'yes','unknown')
    print('Adams full:',len(full),'matched to Sauler:',m.donor_id[check].nunique(),'of',len(t))
    return m

def sparse_geo(n):
    if n==136831:
        d=pd.read_table(RAW/'GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz',index_col=0)
        ids=pd.read_table(RAW/'GSE136831_AllCells.cellBarcodes.txt.gz',header=None)[0]
        genes=pd.read_table(RAW/'GSE136831_AllCells.GeneIDs.txt.gz')
        g=genes.iloc[:,1];e=genes.iloc[:,0]
        mtx=RAW/'GSE136831_RawCounts_Sparse.mtx.gz'
        ok=~d.CellType_Category.isin(['Multiplet','Low_Quality','LowQuality'])&~d.Manuscript_Identity.str.contains('Multiplet|Low.?Quality',case=False,na=False)
        m=d.loc[ok,['Subject_Identity','Library_Identity','Disease_Identity','Manuscript_Identity','Subclass_Cell_Identity','CellType_Category']].copy()
        m.columns=['donor_id','sample_id','condition','source_label','original','label_parent']
        m['condition']=m.condition.replace({'Control':'Healthy'})
        m['role']=np.where(m.condition.eq('Healthy'),'external','support')
        m['method']=np.where(m.condition.eq('Healthy'),'donor_lung','lung_explant')
        m['tumor']='no'
        cohort='Adams';m=clinical_adams(m)
    else:
        d=pd.read_csv(RAW/'GSE135893_IPF_metadata.csv.gz',index_col=0)
        ids=pd.read_table(RAW/'GSE135893_barcodes.tsv.gz',header=None)[0]
        g=pd.read_table(RAW/'GSE135893_genes.tsv.gz',header=None)[0];e=None
        mtx=RAW/'GSE135893_matrix.mtx.gz'
        m=d.loc[d.Status=='Disease',['Sample_Name','orig.ident','Diagnosis','celltype','population']].copy()
        m.columns=['donor_id','sample_id','condition','source_label','label_parent']
        m['method']='lung_explant'
        cohort='Banovich'
        h=pd.read_csv(PRO/'literature/aba1972_Table_S2.csv',dtype=str).dropna(subset=['Sample_Name'])
        h=h[h.Diagnosis!='Control']
        by=h.groupby('Sample_Name')
        if set(m.donor_id)!=set(by.groups):raise ValueError('Habermann missing donors')
        for c,k in [('Gender','sex'),('Age','age'),('Tobacco','smoking_original'),('Diagnosis','source_diagnosis')]:
            m[k]=m.donor_id.map(by[c].agg(lambda v:v.iloc[0] if v.nunique()==1 else 'unknown'))
        if not m.condition.eq(m.source_diagnosis).all():raise ValueError('Habermann diagnosis conflict')
        m['age_range']=m.donor_id.map(by.Age.agg(lambda v:'-'.join(sorted(set(v))) if v.nunique()>1 else 'unknown'))
        m['sex']=m.sex.map({'M':'male','F':'female'})
        m['smoking']=m.smoking_original.map({'Y':'ever_unspecified','N':'never'})
        if not pd.to_numeric(h.Age).ge(18).all():raise ValueError('Habermann age')
        m['tumor']='no'
    with threadpool_limits(limits=4):x=mmread(mtx).astype('f4').T.tocsr()
    if x.shape!=(len(ids),len(g)):raise ValueError(str(n)+' MTX axes')
    x=reorder(x,ids,m.index)
    if n==136831:
        observed=np.asarray(x.sum(1)).ravel()
        expected=d.loc[m.index,'nUMI'].to_numpy()
        corr=np.corrcoef(expected,observed)[0,1]
        check=pd.DataFrame([dict(matrix_umis=int(observed.sum(dtype='f8')),metadata_umis=int(expected.sum()),cells=len(m),
            exact_matches=int((observed==expected).sum()),pearson=corr,median_absolute_difference=np.median(np.abs(observed-expected)))])
        print('Adams RNA concordance',check.to_dict(orient='records'))
        tab(check,PRO/'qc'/'Adams_RNA_check.tsv')
        if corr<.99:raise ValueError('Adams RNA discordance')
    tab(pd.DataFrame({'excluded':d.index.difference(m.index)}),PRO/'qc'/f'GSE{n}_excluded.tsv.gz')
    save('GSE'+str(n),x,g,m,cohort=cohort,gene_ids=e,**({'stage':'adult'} if n==135893 else {}))


def sweden():
    d=pd.read_table(RAW/'Sw_meta.tsv',index_col=0)
    d=d.loc[~d.SampleName.str.contains('trachea',case=False)&~d.indiv_annotations.isin(['doublet'])].copy()
    x,g,ids=read_text_counts(RAW/'Sw_exprMatrix.tsv.gz',d.index)
    if len(ids)!=len(d):raise ValueError('missing Swedish cell')
    d=d.loc[ids]
    if not np.all(d.nCount_RNA==np.asarray(x.sum(1)).ravel()):raise ValueError('Swedish counts')
    m=d[['donor','SampleName','name','age','sex','indiv_annotations','chemistry']].copy()
    m.columns=['donor_id','sample_id','library_id','age','sex','source_label','platform']
    save('GSE215895',x,g,m,stage='fetal',age_unit='PCW',tumor='no',method='dissection',condition='Healthy',role='train')

def newborn():
    x,g,d,m=cx('CX28e9d_5499.h5ad')
    m['source_label']=d.author_cell_type;m['original_cluster']=d.author_cluster
    m['birth_ga']=d.author_GA_at_birth
    cxsave('Newborn',x,g,m,stage='pediatric',age='1',age_unit='day',role='external',
        condition='No_known_lung_disease',comorbidity='congenital_anomaly',tumor='no',method='donor_lung')

def emphysema():
    for size,branch in [('18386','structural'),('35699','immune')]:
        x,g,d,m=cx('CX03cdc_'+size+'.h5ad')
        if not d.tissue.eq('alveolus of lung').all():raise ValueError('emphysema site')
        m['source_label']=d.celltype;m['original_cluster']=d.seurat_clusters
        m['sample_id']=m.donor_id.astype(str)+'_'+branch
        cxsave('Emphysema_'+branch,x,g,m,study='GSE196638',cohort='GSE196638',enrichment=branch,method='distal_fragment')

def signaling():
    x,g,d,m=cx('CX03cdc_3662.h5ad')
    m['source_label']=d.celltype;m['role']='nested';m['sample_id']=m.donor_id.astype(str)+'_AT2'
    cxsave('Emphysema_AT2',x,g,m,study='GSE196638',cohort='GSE196638',enrichment='AT2 subset',method='distal_fragment')

def melms():
    x,g,d,m=cx('CXe4c9e_116313.h5ad')
    raw=pd.read_table(RAW/'GSE171524_lung_metaData.txt.gz',skiprows=[1],index_col=0,low_memory=False)
    raw=raw.loc[d.index]
    if not raw.index.equals(m.index) or not raw.organ__ontology_label.eq('lung').all():raise ValueError('Melms mismatched metadata')
    m['donor_id']=raw.donor_id.replace({'L04covaddon':'L04cov'})
    m['sample_id']=raw.biosample_id
    m['condition']=raw.group.replace({'Control':'Healthy'})
    m['source_label']=raw.cell_type_fine;m['label_parent']=raw.cell_type_intermediate
    m['age']=raw.age;m['pmi_hours']=raw.pmi_h
    m['role']='support';m['method']=np.where(m.condition.eq('COVID-19'),'autopsy','control_lung')
    cxsave('GSE171524',x,g,m)

def peddev():
    with h5py.File(RAW/'PedDev_CellRef2.h5ad') as f:
        d=read_elem(f['obs']);x=read_elem(f['layers/counts']).tocsr();g=read_elem(f['var']).index
    lib=pd.read_table(RAW/'PedDev_library_metadata.tsv').set_index('library_id')
    if not d.donor_id.astype(str).eq(d.library_id.astype(str).map(lib.donor_id)).all():raise ValueError('PedDev link')
    sel=d.tissue.eq('Distal').to_numpy()
    m=d.loc[sel,['donor_id','library_id','age','age_unit','sex','tissue','celltype','cell_state','cell_enrichment','developmental_stage']].copy()
    m.columns=['donor_id','library_id','age','age_unit','sex','site','label_parent','source_label','enrichment','epoch']
    m['stage']=np.where(m.epoch.eq('Adult'),'adult','pediatric')
    m['role']=np.where(m.stage=='pediatric','train','support')
    m['sample_id']=m.donor_id
    save('PedDev',x[sel],g,m,condition='Healthy',tumor='no',method='donor_lung',annotation='author_subsample')

def seurat(path,key,rscript):
    import subprocess
    wd=WORK/('R'+key)
    subprocess.run([rscript,'--vanilla',str(Path(__file__).with_name('extract_seurat.R')),str(path),str(wd)],check=True)
    return read_seurat_files(wd,key)

def read_seurat_files(wd,key):
    d=pd.read_table(wd/'obs.tsv',index_col=0,low_memory=False)
    g=pd.Index((wd/'genes.txt').read_text().splitlines())
    read=lambda k,code:np.fromfile(wd/k,dtype='<'+code)
    x=sparse.csr_matrix((read('x','f4'),read('i','i4'),read('p','i4')),shape=(len(d),len(g)))
    x.eliminate_zeros()
    if 'nCount_RNA' in d and not np.allclose(d.nCount_RNA,np.asarray(x.sum(1)).ravel(),rtol=.001):
        print('Warning: stored nCount_RNA differs from current RNA counts in',key)
    return x,g,d

def distal(rscript):
    """The RNA data in the RDS can be noninteger. Link labels to the raw GEO H5 counts."""
    md=[]
    for branch in ['epi','endo','mes','immune_platelet']:
        _,_,d=seurat(next(RAW.glob('GSE178360_'+branch+'.*gz')),branch,rscript)
        md.append(pd.DataFrame(dict(donor_id=d.condition,source_label=d.cell_type,label_parent=d.get("lineage",branch),
                 barcode=d.index.str.replace(r'_\d+$','',regex=True),branch=branch),index=d.index))
    d=pd.concat(md,verify_integrity=True);rows=[];mat=[];features=[]
    with tarfile.open(RAW/'GSE178360_RAW.tar') as tar:
        for member in tar:
            if not member.name.endswith('filtered_feature_bc_matrix.h5'):continue
            gsm,unit=re.match(r'(GSM[0-9]+)_(DD[0-9]+[A-Z])_?filtered',Path(member.name).name).groups()
            sel=d[d.donor_id.eq(unit)].copy()
            with h5py.File(tar.extractfile(member),'r') as f:
                z=f['matrix'];bc=pd.Index(z['barcodes'].asstr()[:])
                x=sparse.csr_matrix((z['data'][:],z['indices'][:],z['indptr'][:]),shape=tuple(z['shape'][:])[::-1])
                g=pd.Index(z['features/name'].asstr()[:])
                e=z['features/id'].asstr()[:]
            features.append(pd.Series(g,index=e,name=unit))
            if not len(sel) or not sel.barcode.is_unique or not sel.barcode.isin(bc).all():raise ValueError('Murthy barcode mismatch '+unit)
            mat.append(x[bc.get_indexer(sel.barcode)])
            sel['library_id']=gsm;rows.append(sel.drop(columns='barcode'))
    m=pd.concat(rows,verify_integrity=True)
    if len(m)!=len(d):raise ValueError('not all cells linked')
    common=pd.concat(features,axis=1,join='inner')
    common=common[common.nunique(axis=1)==1]
    if len(common)<20000:raise ValueError('insufficient common genes')
    e=common.index;genes=common.iloc[:,0].to_numpy()
    mat=[x[:,f.index.get_indexer(e)] for x,f in zip(mat,features)]
    tab(common,PRO/'qc'/'Murthy_shared_features.tsv.gz',True)
    m['age']=m.donor_id.map({'DD046Q':45,'DD047Q':20,'DD073R':21})
    save('GSE178360',sparse.vstack(mat,format='csr'),genes,m,method='microdissection',site='distal airways',
         condition='Healthy',stage='adult',gene_ids=e,role='external',tumor='no')

def fetal_he():
    x,g,d,m=cx('CX2d2e2_71752.h5ad')
    use=d.dissection.isin(['Whole-lung','Distal'])
    if not d.tissue.eq('lung').all():raise ValueError('mixed gestational tissue')
    m['site']=d.dissection;m['library_id']=d.batch;m['sample_id']=m.donor_id.astype(str)+'|'+d.dissection.astype(str)
    m['source_label']=d.new_celltype;m['label_parent']=d.broad_celltype;m['enrichment']=d.chemistry
    m['age']=d.development_stage.astype(str).str.extract(r'(\d+)',expand=False)
    m['age_unit']=np.where(d.development_stage.astype(str).str.contains('Carnegie'),'Carnegie_stage','PCW')
    cxsave('HeFetal',x[use.to_numpy()],g,m[use].copy(),stage='fetal',role='train',condition='Healthy',tumor='no',method='dissection')

def rustam():
    x,g,d,m=cx('CX4f30b_115788.h5ad')
    m['source_label']=d.author_cell_type;m['site']=d.tissue_free_text
    m['sample_id']=d.sample_id;m['library_id']=d.library_id
    m['condition']=m.condition.replace({'chronic obstructive pulmonary disease':'COPD'})
    m['method']=d.sample_source
    for code,site in [('preT','distal pre-terminal airways'),('T','terminal bronchoalveolar')]:
        sel=m.site.eq(site)
        if code=='T' and m.loc[sel,'condition'].ne('Healthy').any():raise ValueError('Rustam origin')
        cxsave('Rustam_'+code,x[sel.to_numpy()],g,m[sel].copy(),study='Rustam',cohort='Rustam')


def watanabe():
    x,g,d,m=cx('CXdc4cd_57918.h5ad')
    tab1=next((PRO/'literature').glob('*mmc2.xlsx'))
    meta={r['D']:r for i,r in xlsx_rows(tab1) if i>=18 and str(r.get('D','')).startswith('JK')}
    if set(meta)!={'JK06','JK11','JK12','JK26','JK29'}:raise ValueError('smoking supplement mismatch')
    desc=gsm(173896)
    m['sample_id']=d.sample_id;m['library_id']=d.library_ID_repository
    if not m.library_id.astype(str).eq(m.donor_id.astype(str).map(desc.gsm)).all():raise ValueError('GEO Watanabe libraries')
    m['source_label']=d.author_cell_type
    m['condition']=m.condition.map({'Healthy':'NonTumor','chronic obstructive pulmonary disease':'COPD'})
    m['smoking']='unknown';m['smoking_original']='unknown';m['quit_months']='unknown'
    m['pack_years']='unknown';m['quit_basis']='unknown'
    for unit,rec in desc.iterrows():
        ix=m.donor_id.eq(unit)
        state=rec['disease'] if pd.notna(rec.get('disease')) else rec['cell type']
        if 'non-copd smokers' in state.lower():m.loc[ix,'smoking']='ever_unspecified'
        if 'never smokers' in state.lower():m.loc[ix,'smoking']='never'
        m.loc[ix,'smoking_original']=state
        if unit in meta:
            r=meta[unit];history=r['G']
            if not m.age[ix].astype(int).eq(int(r['E'])).all() or not m.sex[ix].astype(str).eq(r['F'].lower()).all():raise ValueError('demographic conflict '+unit)
            if history=='Never':
                if m.smoking[ix].iloc[0]!='never':raise ValueError('smoking conflict')
                continue
            py,delta,units=re.match(r'([\d.]+) pack-years \(smoking cessation for (\d+) (months|years)\)',history).groups()
            m.loc[ix,'smoking_original']=history;m.loc[ix,'smoking']='former'
            m.loc[ix,'pack_years']=py
            m.loc[ix,'quit_months']=str(int(delta)*(12 if units=='years' else 1))
            m.loc[ix,'quit_basis']='cross_sectional_duration'
    full=pd.read_table(clinical_file('watanabe_lung.tsv'),dtype=str).set_index('donor_id')
    ids=m.donor_id.astype(str)
    if set(ids)!=set(full.index):raise ValueError('Watanabe incomplete clinical keys')
    for k in ('condition','age','sex','smoking','quit_months','pack_years'):
        known=~m[k].isin(['unknown','ever_unspecified'])
        if not m.loc[known,k].astype(str).eq(ids[known].map(full[k])).all():raise ValueError('Watanabe mismatch '+k)
    for k in ['smoking','pack_years','quit_months','fev1_fvc_pct','fev1_L','fev1_pct_predicted','emphysema']:
        m[k]=ids.map(full[k])
    m['quit_basis']=np.where(m.smoking.eq('former'),'cross_sectional_duration','unknown')
    m['lung_function']=m.fev1_pct_predicted
    cxsave('GSE173896',x,g,m,method='surgical_resection',site='peripheral lung',tumor='uninvolved')

def tb(modeldir):
    """Host tissue only. Project frozen adult templates on unannotated human samples."""
    from identity_model import discriminate,apply_calls,filename
    modeldir=Path(modeldir)
    with np.load(modeldir/filename('adult'),allow_pickle=False) as archive:model=dict(archive)
    rules=pd.read_table(modeldir/'adult.calibration.tsv')
    eligible=set(rules.loc[(rules.level=='l2')&(rules.evidence=='cross_study'),'label'])
    rows=[];mats=[];audit=[]
    fields=[]
    with tarfile.open(RAW/'GSE192483_RAW.tar') as tar:
        for member in tar:
            if member.name.endswith('.features.tsv.gz'):
                f=pd.read_table(gzip.GzipFile(fileobj=tar.extractfile(member)),header=None,keep_default_na=False)
                fields.append(pd.Series(f.iloc[:,1].values,index=f.iloc[:,0].values,name=member.name))
    intersection=pd.concat(fields,axis=1,join='inner')
    intersection=intersection.loc[intersection.nunique(axis=1)==1]
    features=intersection.iloc[:,0].reset_index()
    tab(intersection,PRO/'qc'/'TB_shared_features.tsv.gz',True)
    if len(features)<20000:raise ValueError('TB features')
    for nm,x,g,bc in read10x(RAW/'GSE192483_RAW.tar'):
        s=nm.split('_')[-1]
        idx=pd.Index(g.iloc[:,0]).get_indexer(features.iloc[:,0])
        if np.any(idx<0):raise ValueError('TB ID intersection')
        x=x[:,idx];g=features
        raw=np.asarray(x.sum(1)).ravel()
        mt=np.asarray(x[:,g.iloc[:,1].str.startswith('MT-').to_numpy()].sum(1)).ravel()/np.maximum(raw,1)
        keep=(np.diff(x.indptr)>=300)&(mt<=.2)
        x=x[keep];bc=bc[keep]
        z,symbol=symbols(x,g.iloc[:,1]);z=normalize(z)
        scores=pd.concat([discriminate(z[i:i+3000],symbol,model)[0] for i in range(0,z.shape[0],3000)],ignore_index=True)
        mapped=apply_calls(scores,rules)
        label=mapped.l2.where(mapped.l2.isin(eligible),'unknown')
        m=pd.DataFrame(dict(donor_id=s[:-1],sample_id=s,library_id=nm,source_label=label.to_numpy(),predicted_top=mapped.l2_top.to_numpy(),
            condition=('TB_high' if s.endswith('H') else 'TB_low')),index=pd.Index(s+'_'+bc.astype(str)))
        audit.append([s,len(keep),int(keep.sum()),int(label.ne('unknown').sum())])
        rows.append(m);mats.append(x)
    if len(rows)!=11:raise ValueError('expected 11 tissue samples')
    tab(pd.DataFrame(audit,columns=['sample','input','QC','accepted']),PRO/'qc'/'GSE192483_map.tsv')
    save('GSE192483',sparse.vstack(mats,format='csr'),features.iloc[:,1],pd.concat(rows,verify_integrity=True),
         gene_ids=features.iloc[:,0],stage='unknown',role='candidate',method='surgical_resection',annotation='candidate')

def ltrc():
    """Stream public RNA by sequencing pool. Clinical phenotypes are controlled."""
    from tempfile import TemporaryDirectory
    genes=None;data=[];meta=[]
    with TemporaryDirectory(dir=WORK) as tmp:
        folder=Path(tmp)
        with tarfile.open(RAW/'GSE310058_COPD_snRNA-seq.tar.gz','r|gz') as tar:
            for m in tar:
                if not m.isfile():continue
                parts=Path(m.name).parts;pool=parts[1];name=parts[-1]
                if name not in ('cell_metadata.tsv','barcodes.tsv.gz','features.tsv.gz','matrix.mtx.gz'):continue
                if not re.fullmatch('[A-Za-z0-9_-]+',pool):raise ValueError(pool)
                sub=folder/pool;sub.mkdir(exist_ok=True)
                with (sub/name).open('wb') as out:shutil.copyfileobj(tar.extractfile(m),out)
                if len(list(sub.iterdir()))<4:continue
                d=pd.read_table(sub/'cell_metadata.tsv',index_col=0)
                bc=pd.read_table(sub/'barcodes.tsv.gz',header=None)[0]
                g=pd.read_table(sub/'features.tsv.gz',header=None)
                with threadpool_limits(limits=3):x=mmread(sub/'matrix.mtx.gz').astype('f4').T.tocsr()
                if genes is not None and not genes.equals(g):raise ValueError(pool+' feature mismatch')
                genes=g
                if not bc.is_unique or not d.index.is_unique or x.shape!=(len(bc),len(g)):raise ValueError('bad triplet')
                if not d.index.isin(bc).all() and (pool+'_'+bc).isin(d.index).all():bc=pool+'_'+bc
                x=reorder(x,bc,d.index)
                if not np.allclose(d.nCount_RNA,np.asarray(x.sum(1)).ravel(),rtol=.001):raise ValueError(pool+' count disagreement')
                q=d[['sample_id','cell','cell2']].copy()
                q.columns=['sample_id','source_label','label_parent']
                q['donor_id']=pool;q['library_id']=pool
                meta.append(q);data.append(x);print('LTRC',pool,x.shape,flush=True)
                shutil.rmtree(sub)
        m=pd.concat(meta,verify_integrity=True)
        x=sparse.vstack(data,format='csr');del data
        save('GSE310058',x,genes.iloc[:,1],m,gene_ids=genes.iloc[:,0],assay='snRNA',unit_type='pool',
             stage='adult',method='frozen tissue',condition='COPD_mixed',role='pooled',study='LTRC',cohort='LTRC')


def madissoon():
    x,g,d,m=cx('CXc1241_193108.h5ad')
    # 'Mix' can include trachea even when the coarse portal name says lung.
    lobe=d.tissue.isin(['lower lobe of left lung','upper lobe of left lung'])&d.Location_long.isin(['Lower Left Lobe','Upper left lobe'])
    bronchi=d.tissue.eq('bronchus')&d.Location_long.str.endswith('with surrounding parenchyma')
    kept=lobe|bronchi
    if not d.disease[kept].eq('normal').all() or d.Loc_true[kept].eq('a_Trachea').any():raise ValueError('location')
    tab(d.assign(selected=kept).groupby(['donor_id','Loc_true','Location_long','suspension_type','selected'],
        observed=True,dropna=False).size().reset_index(name='cells'),PRO/'qc/Madissoon2022_filter.tsv')
    m['age_range']=d['Age range'];m['smoking_original']=d['Smoking status']
    m['smoking']=d['Smoking status'].map({'current':'current','past':'former'})
    m.loc[d['Smoking status'].eq('non')&d['Years smoking'].eq(0),'smoking']='never'
    m['years_smoked']=d['Years smoking'];m['site']=d.Location_long
    m['source_label']=d.Celltypes;m['label_parent']=d.Celltypes_master_high
    m['sample_id']=d.ID;m['library_id']=d.Sample;m['enrichment']=d.Protocol_plot
    for name,take in [('Madissoon2022_lobe',lobe),('Madissoon2022_bronchus',bronchi)]:
        cxsave(name,x[take.to_numpy()],g,m.loc[take].copy(),study='Madissoon2022',cohort='Madissoon2022',
           stage='adult',role='support',method='donor_lung',condition='Healthy',tumor='no')


def meta_ltrc():
    """Keep the LungMAP aggregate release separate from the GEO nuclear RNA."""
    with h5py.File(RAW/'COPD_metacells.metasample.h5ad') as f:
        d=read_elem(f['obs']);g=read_elem(f['var']);x=read_elem(f['X']).tocsr()
        if read_elem(f['uns/metacell_params'])['cell_state_source']!='HLCA':raise ValueError('Unexpected ontology')
    t=pd.read_table(RAW/'COPD_metasample_metadata.tsv').set_index('meta_sample')
    if not t.index.is_unique or not t.Taxon.eq('homo sapiens').all():raise ValueError('Metasample table')
    unit=d.meta_sample.astype(str);tall=t.loc[unit].set_axis(d.index)
    if set(unit)!=set(t.index) or not d.groupby('meta_sample',observed=True).size().reindex(t.index).eq(t.n_metacells).all():
        raise ValueError('Metasample counts')
    for k in ['pool','stratum','copd_status','cancer_status']:
        if not d[k].astype(str).eq(tall[k].astype(str)).all():raise ValueError('Mixed covariates '+k)
    if not d.meta_sample_n_donors.eq(tall.n_donors_in_meta_sample).all():raise ValueError('Metasample cardinality')
    if not d.n_counts.eq(np.asarray(x.sum(1)).ravel()).all():raise ValueError('Metacell counts')
    if not g.index.equals(pd.Index(g.gene_symbols)):raise ValueError('Metacell symbols')
    m=pd.DataFrame(index=d.index)
    m['donor_id']=unit;m['sample_id']=unit;m['library_id']=d.pool;m['sex']=d.sex
    m['source_label']=d.cell_state;m['original']=d.cell_type;m['label_parent']=d.superclass
    m['ontology_id']=d.cell_ontology_id;m['meta_donors']=tall.n_donors_in_meta_sample
    m['metacell_donors']=d.n_donors;m['metacell_size']=d.n_cells
    m['age']=tall.age_years;m['age_unit']='years_group_mean'
    for key,src in [('gold_mean','gold_ordinal'),('fev1_fvc_mean','fev1_fvc_ratio'),
            ('dlco_pct_mean','dlco_percent_predicted'),('fev1_pct_mean','fev1_percent_predicted'),
            ('pack_years_mean','smoking_pack_years')]:
        m[key]=tall[src]
    m['smoking_original']=d.smoking_status.astype(str).where(d.smoking_status__homogeneous,'mixed_pool')
    m['smoking']=m.smoking_original.map({'former':'pooled_former','never':'pooled_never','mixed_pool':'pooled_mixed'})
    m['severity']=('pool_'+d.copd_gold_stage.astype(str)).where(d.copd_gold_stage__homogeneous,'mixed_pool')
    m['method']=d.sampling_method.astype(str).where(d.sampling_method__homogeneous,'mixed_lung_surgery')
    for name,flag in [('LTRC_meta_cancer','cancer'),('LTRC_meta_nocancer','no cancer')]:
        ix=d.cancer_status.eq(flag);cancer=flag=='cancer'
        cond=np.where(d.loc[ix,'copd_status'].eq('COPD'),'COPD','NonTumor' if cancer else 'non_COPD')
        save(name,x[ix.to_numpy()],g.index,m.loc[ix].copy(),study='LTRC',cohort='LTRC',assay='snRNA_metacell',
             stage='adult',site='lung lobe',annotation='metacell',unit_type='meta_sample',role='aggregate',
             tumor='cancer_history' if cancer else 'no',condition=cond)
    tab(d.groupby(['copd_status','cancer_status','smoking_status__homogeneous','n_donors','n_cells'],observed=True).size().reset_index(name='metacells'),
        PRO/'qc/LTRC_meta_groups.tsv')


def lungmap():
    """Link the two releases by exact within-library barcode sets, exclude PedDev reuse."""
    data=pd.read_table(RAW/'Cell.Metadata.txt',index_col=0,dtype=str)
    tissue=data[(data['Dataset.MetaData']=='UPenn_LungMAP')&(data['Lung-Region']=='Parenchyma')&(data['Disease-Status']=='Control')]
    with h5py.File(RAW/'LungMAP_HumanLung_CellRef.v1.1.h5ad') as f:
        allobs=read_elem(f['obs']);d=allobs.loc[allobs.Dataset=='UPenn_LungMAP']
        bcs=d.index.str.split('_').str[-1]
        by=d.groupby('DataID').indices
        aliases={};trace=[]
        for key,rows in tissue.groupby('Source-Donor-ID'):
            flags=bcs.isin(rows.index.str.split('_').str[-1])
            match=sorted([(int(flags[v].sum()),code,len(v)) for code,v in by.items()],reverse=True)
            n,link,num=match[0]
            if n!=len(rows) or n!=num or n==match[1][0] or link in aliases:raise ValueError('UPenn library link')
            aliases[link]=key
            trace.append([key,link,num,match[1][0]])
        if set(aliases)!=set(by):raise ValueError('UPenn library set')
        lib=pd.read_table(RAW/'PedDev_library_metadata.tsv')
        retained=d.Age.ge(18)&~d.DataID.isin(lib.library_id)
        trace=pd.DataFrame(trace,columns='side_id library size alternate_overlap'.split())
        trace['retained']=trace.library.isin(d.DataID[retained])
        tab(trace,PRO/'qc/LungMAP_libraries.tsv')
        # The Burns GEO control libraries are represented in LungMAP. Do not use those twice.
        rows=[]
        with tarfile.open(RAW/'GSE168191_RAW.tar') as bundle:
            for member in bundle:
                if not member.isfile() or 'donor' not in member.name or 'periph' not in member.name:continue
                with h5py.File(bundle.extractfile(member)) as v:
                    g=next(iter(v.values()))
                    ids=pd.Index(g['barcodes'].asstr()[:]).str.replace(r'-1$','',regex=True)
                    flags=bcs.str.replace(r'-1$','',regex=True).isin(ids)
                    match=sorted([(int(flags[t].sum()),code,len(t)) for code,t in by.items()],reverse=True)
                    n,link,num=match[0]
                    rows.append([member.name,link,n,num,len(ids),match[1][0],n==num])
        tab(pd.DataFrame(rows,columns='burns_library nearest_lungmap shared lungmap_rows burns_rows next_best exact_subset'.split()),PRO/'qc/LungMAP_Burns.tsv')
        d=d[retained]
        var=f['raw/var/_index'].asstr()[:];x=read_elem(f['raw/X'])[allobs.index.get_indexer(d.index)].tocsr()
    m=d[['DonorID','DataID','Age','Sex','celltype_level3','celltype_level3_fullname','lineage_level1']].copy()
    m.columns=['donor_id','library_id','age','sex','source_label','original','label_parent']
    m['sample_id']=m.library_id.map(aliases)
    m['sex']=m.sex.map({'F':'female','M':'male'})
    counts=np.asarray(x.sum(1)).ravel()
    print('LungMAP total-count correlation',np.corrcoef(counts,d.nCount_RNA)[0,1])
    save('LungMAP',x,var,m,stage='adult',annotation='consensus',role='support',method='donor_lung',
         site='lung parenchyma',condition='Healthy',tumor='no')


def fetal_quach(rscript):
    path=next(RAW.glob('GSE264407*dataset*.rds'))
    x,g,d=seurat(path,'quach',rscript)
    quach_counts(x,g,d)

def quach_counts(x,g,d):
    """Use integer weeks supported by sample_name, sample_week, orig.ident and GEO. Preserve the conflicting field."""
    from taxonomy import PARENT,parent
    submitted=gsm(264407)
    week=d['orig.ident'].str.extract(r'^GW(\d{2})',expand=False)
    if not (week.eq(d.sample_name.str.extract(r'^GW_(\d{2})',expand=False)) & week.eq(d.sample_week.str.replace('week_',''))).all():
        raise ValueError('Quach sample week')
    audit=d[['orig.ident','sample_name','sample_week','gestational_week','gender','group']].drop_duplicates().copy()
    audit['week_used']=week[audit.index]
    if len(audit)!=20 or sorted(audit.week_used)!=sorted(submitted.age.str.replace('GW ','')):
        raise ValueError('Quach GSM ages')
    audit['conflict']=audit.gestational_week.ne('GW '+audit.week_used)
    m=d[['orig.ident','sample_name','gender','batch_number','cell_type','all_cell_type','gestational_week','group']].copy()
    m.columns=['library_id','sample_id','sex','batch','label_parent','source_label','age_original','epoch']
    m['donor_id']=m.library_id.replace({'GW18D':'GW18_pair','GW18P':'GW18_pair'})
    m['age']=week;m['sex']=m.sex.str.lower()
    if m.donor_id.nunique()!=19 or m.groupby('donor_id').sex.nunique().max()!=1:raise ValueError('Fetal tissue units')
    audit['donor_unit']=m.donor_id.loc[audit.index]
    audit['cells']=audit['orig.ident'].map(d['orig.ident'].value_counts())
    tab(audit,PRO/'qc/GSE264407_weeks.tsv')
    labels=m.source_label.map({k:PARENT.get(parent('GSE264407',k),'unresolved') for k in m.source_label.unique()})
    if not labels.eq(m.label_parent.replace({'Schwann':'unresolved'})).all():raise ValueError('Quach lineage')
    if not np.array_equal(d.nCount_RNA.to_numpy(),np.asarray(x.sum(1)).ravel()):
        raise ValueError('Quach unintegrated counts')
    save('GSE264407',x,g,m,stage='fetal',condition='Healthy',age_unit='GW',method='dissection',
         tumor='no',role='external')
