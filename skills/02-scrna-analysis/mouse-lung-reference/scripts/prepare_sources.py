"""Convert public mouse matrices to sample-aware H5AD. Species and features are explicit."""
import argparse, gc, gzip, io, json, os, re, tarfile, tempfile, zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from ref_store import protect_outputs
import numpy as np
import pandas as pd
import h5py, anndata as ad
from scipy import sparse
from scipy.io import mmread
from threadpoolctl import threadpool_limits

FILES=Path(__file__).resolve().parents[1]/'references'

def lines(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)) as f:
        return [line.rstrip('\r\n') for line in f]

def mtx(p):
    with threadpool_limits(limits=2):
        return mmread(p).tocsr().astype(np.float32)

def features(x, genes):
    """Collapse duplicate symbols on count scale, rejecting missing feature names."""
    genes=pd.Index(genes).astype(str)
    if x.shape[1]!=len(genes) or any(not v or v in ('nan','<NA>') for v in genes):
        raise ValueError('feature names missing or dimensions inconsistent')
    x=x.tocsr().astype(np.float32,copy=False)
    if genes.has_duplicates:
        key, uniq=pd.factorize(genes,sort=False)
        agg=sparse.csr_matrix((np.ones(len(key),np.float32),(np.arange(len(key)),key)),(len(key),len(uniq)))
        x=x@agg;genes=uniq
    x.eliminate_zeros();x.sort_indices()
    return x,genes

def scale(x):
    v=x.copy().astype('f4',copy=False)
    depth=np.asarray(x.sum(axis=1,dtype=np.float64)).ravel()
    if np.any(depth<=0) or not np.isfinite(depth).all():raise ValueError('invalid depth')
    for i in range(0,len(depth),1500):
        end=min(i+1500,len(depth))
        v.data[v.indptr[i]:v.indptr[end]]*=np.repeat((1e4/depth[i:end]).astype('f4'),np.diff(v.indptr[i:end+1]))
    np.log1p(v.data,out=v.data)
    return v

def one(root,pattern):
    z=list(root.glob(pattern))
    if len(z)!=1:raise ValueError(f'{pattern} needs one file: {z}')
    return z[0]

def chars(x):
    return np.asarray(x).astype(str)
def tabledata(x):
    if isinstance(x,pd.Series):return x.fillna('').astype(str).to_numpy()
    if isinstance(x,pd.Index):return x.astype(str).to_numpy()
    return x
def meta(ids,unit,model,arm,time,label,tissue='lung',unit_kind='sample',evidence='author',**other):
    ids=pd.Index(ids).astype(str)
    if ids.has_duplicates or ids.isna().any() or '' in ids:raise ValueError('bad local IDs')
    fields=dict(unit=unit,model=model,arm=arm,time=time,source_label=label,tissue=tissue,
                unit_kind=unit_kind,evidence=evidence,**other)
    return pd.DataFrame({k:tabledata(v) for k,v in fields.items()},index=ids.rename(None)).fillna('').astype(str)

def read_dense(p,sep='\t',skip=1,rows=None):
    """Matrix text with one or two row label columns, converted in bounded blocks."""
    def split(s):return s.rstrip().replace('"','').split(sep)
    with gzip.open(p,'rt') as f:
        head=split(f.readline())
        names=[];blocks=[];batch=[]
        for line in f:
            parts=line.split(sep,skip)
            if rows is not None and parts[0] not in rows:continue
            names.append(parts[skip-1].strip('"'))
            batch.append(parts[skip])
            if len(batch)>=192:
                blocks.append(parse(batch,sep));batch=[]
        if batch:blocks.append(parse(batch,sep))
    x=sparse.vstack(blocks,format='csr')
    if len(head)==x.shape[1]+skip:head=head[skip:]
    if x.shape!=(len(names),len(head)):raise ValueError(str((p,x.shape,len(head))))
    return x,names,head
def parse(batch,sep):
    a=np.fromstring(sep.join(s.strip() for s in batch),dtype=np.float32,sep=sep)
    return sparse.csr_matrix(a.reshape(len(batch),-1))
def h5mat(raw):
    with h5py.File(raw,'r') as f:
        m=f['matrix'] if 'matrix' in f else f['mm10']
        key=m['features'] if 'features' in m else m
        gene=chars(key['name'][:] if 'name' in key else key['gene_names'][:])
        bc=chars(m['barcodes'][:])
        x=sparse.csr_matrix((m['data'][:].astype(np.float32),m['indices'][:],m['indptr'][:]),shape=(len(bc),len(gene)))
        if 'feature_type' in key:
            keep=chars(key['feature_type'][:])=='Gene Expression'
            x=x[:,keep];gene=gene[keep]
    x,gene=features(x,gene)
    return x,gene,bc

def pool(inputs):
    parts=[];genes=pd.Index([]);md=[]
    for x,gs,m in inputs:
        x,gs=features(x,gs)
        if len(m)!=x.shape[0]:raise ValueError('metadata alignment')
        genes=genes.union(gs,sort=False)
        parts.append((x,gs));md.append(m)
    aligned=[]
    for x,gs in parts:
        if not gs.equals(genes):
            idx=genes.get_indexer(gs)
            x=sparse.csr_matrix((x.data,idx[x.indices].astype('i4'),x.indptr),shape=(x.shape[0],len(genes)))
        aligned.append(x)
    return sparse.vstack(aligned,format='csr'),genes,pd.concat(md,verify_integrity=True)

class Adapter:
    def __init__(self,root,study):
        protect_outputs(root/'processed', root/'provenance')
        self.root=root;self.study=study;self.d=root/'raw'/study;self.log=[]
    def file(self,pat):return one(self.d,pat)
    def save(self,part,x,genes,m,layer='counts',note='',already_log=False):
        x,genes=features(x,genes)
        if m.index.has_duplicates or x.shape[0]!=len(m):raise ValueError('duplicate id or dimensions')
        if x.data.min(initial=0)<0 or not np.isfinite(x.data).all():raise ValueError('invalid values')
        valid=np.diff(x.indptr)>0
        excluded=int((~valid).sum())
        if excluded:
            m.index[~valid].to_series().to_csv(self.root/'provenance'/f'{part}.empty.tsv',index=False)
            x=x[valid];m=m.iloc[valid].copy()
        m=m.copy()
        m["source_cell"]=m.index
        miss=m.source_label.isin(["","nan","unassigned","NA"])
        m.loc[miss,"source_label"]="unassigned"
        m.loc[miss,"evidence"]="unassigned"
        m.index=pd.Index([part+'|'+a for a in m.index],name='cell_id')
        m['study']=self.study;m['dataset']=part
        if m.unit.eq('').any() or m.source_label.isna().any():raise ValueError('incomplete annotation')
        m['n_features']=np.diff(x.indptr);m['library_sum']=np.asarray(x.sum(axis=1,dtype='f8')).ravel()
        norm=x if already_log else scale(x)
        a=ad.AnnData(norm,obs=m,var=pd.DataFrame(index=pd.Index(genes,name='gene')))
        if not already_log:a.layers[layer]=x
        a.uns['input_layer']=layer;a.uns['processing_note']=note
        a.uns['scale']='author_log' if already_log else 'log1p_1e4'
        dest=self.root/'processed'/f'{part}.h5ad'
        tmp=dest.with_suffix('.tmp.h5ad')
        a.write_h5ad(tmp,compression='gzip',compression_opts=1)
        with h5py.File(tmp,'r') as check:
            if tuple(check['X'].attrs['shape'])!=x.shape or len(check['obs/n_features'])!=len(m):raise ValueError('metadata readback')
        tmp.replace(dest)
        m.to_csv(self.root/'provenance'/f'{part}.cells.tsv.gz',sep='\t')
        self.log.append(dict(study=self.study,dataset=part,n_cells=len(m),n_genes=len(genes),nnz=x.nnz,
            n_blocks=m.unit.nunique(),n_labels=m.source_label.nunique(),input_layer=layer,n_empty=excluded,note=note))
        print(self.log[-1],flush=True)
    def GSE124872(self):
        d=pd.read_csv(self.file('*metadata*'),index_col=0)
        s=pd.Index(lines(self.root/'provenance/GSE124872.cells'))
        gs=lines(self.root/'provenance/GSE124872.genes')
        b=s.str.split(':').str[-1]
        assert b.equals(d.index.str.split(':').str[-1])
        assert d.groupby(s.str.split(':').str[0]).identifier.nunique().max()==1
        x=mtx(self.file('*.mtx.gz')).T.tocsr()
        assert np.all(np.asarray(x.sum(1)).ravel()==d.nUMI)
        m=meta(d.index,d.identifier,'Healthy_aging',np.where(d.grouping=='3m','young','old'),d.grouping,d.celltype,
               source_block=d.identifier,origin_bc=b,author_cluster=d.cluster,unit_kind='library')
        self.save(self.study,x,gs,m,note='RData genes, MTX confirmed identical; library and barcode suffix verified')
    def GSE168299(self):
        d=pd.read_csv(self.file('*Processed*'),index_col=0)
        bc=pd.read_csv(self.file('*barcodes*')).x
        assert np.array_equal(bc,d.index)
        m=meta(bc,d['orig.ident'],'Cigarette_smoke',np.where(d.smokers=='smoker','CS','RA'),'10mo',d.cell_types,
               sex=d.sex,author_cluster=d.seurat_clusters,unit_kind='mouse')
        x=mtx(self.file('*.mtx.gz')).T
        v=np.asarray(x.sum(0)).ravel()
        print('processed sum range',np.quantile(x.sum(axis=1).A1,[0,.5,1]),'values',np.quantile(x.data[::1000],[0,.5,1]),flush=True)
        self.save(self.study,x,pd.read_csv(self.file('*features*')).x,m,'provided_expression',
          'Published processed matrix, not raw UMIs. Within-cell library rescaling and log1p for relative profiles.')
    def GSE141259(self):
        for branch in ('WholeLung','HighResolution'):
            short=branch=='WholeLung'
            path=lambda v:self.file('*'+branch+'_'+v+'*')
            d=pd.read_csv(path('cellinfo'),sep=',' if short else '\t',index_col=0)
            bc=pd.Index(lines(path('barcodes')))
            assert d.index.is_unique and set(d.index)==set(bc)
            d=d.loc[bc];genes=lines(path('genes'))
            x=mtx(path('rawcounts'))
            if x.shape[1]==len(bc):x=x.T
            if short:
                block=d['orig.ident'];b=bc.str.split(':').str[-1];time=d.identifier.str.split('_').str[-1]
                m=meta(bc,block,'Bleomycin',np.where(d.grouping=='PBS','PBS','Bleo'),time,d['cell.type'],
                       source_block=block,origin_bc=b,parent_author=d.metacelltype,author_cluster=d['res.2'],unit_kind='library')
                age=pd.read_csv(self.root/'provenance/GSE124872.cells.tsv.gz',sep='\t')
                repeated=set(age.source_block+'|'+age.origin_bc)
                m['shared_aging']=np.where((m.source_block+'|'+m.origin_bc).isin(repeated),'yes','no')
            else:
                m=meta(bc,d.sample_id,'Bleomycin',np.where(d.time_point.str.contains('PBS'),'PBS','Bleo'),d.time_point,
                       d.cell_type,source_block=d.identifier,parent_author=d.meta_celltype,author_cluster=d.louvain_cluster)
            self.save(self.study+'_'+branch,x,genes,m,note='Whole lung shares some control cells with aging, excluded from ID training' if short else 'High-resolution epithelial series')
    def GSE218813(self):
        d=pd.read_csv(self.file('*meta*')).set_index('cell')
        bc=pd.Index(lines(self.file('*barcode*')))
        assert bc.equals(d.index)
        gs=[s.split('\t')[1] for s in lines(self.file('*features*'))]
        m=meta(bc,d['sample'],'Elastase',d.treatment,'endpoint',d.harmony_cell_type_cluster,experiment=d.expt)
        self.save(self.study,mtx(self.file('*.mtx.gz')).T,gs,m)
    def GSE210341(self):
        d=pd.read_csv(self.file('*metadata*'),index_col=0)
        bc=pd.Index(lines(self.file('*barcode*')))
        assert d.index.is_unique and set(bc)==set(d.index)
        d=d.loc[bc]
        gs=[s.split('\t')[1] for s in lines(self.file('*genes*'))]
        m=meta(bc,d['sample'],'Bleomycin',d.treatment,d.Day,'unassigned',evidence='unassigned',unit_kind='mouse')
        self.save(self.study,mtx(self.file('*.mtx.gz')).T,gs,m,note='12 demultiplexed samples from the public CellPlex table')
    def GSE104154(self):
        with zipfile.ZipFile(self.file('*.xlsx')) as z:
            ss=[''.join(s.itertext()) for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
            def sheet(n):
                rows=ET.fromstring(z.read(f'xl/worksheets/sheet{n}.xml')).findall('.//{*}row')
                return [[ss[int(c.findtext('{*}v'))] if c.attrib.get('t')=='s' else c.findtext('{*}v') for c in tr.findall('{*}c')] for tr in rows[1:]]
            groups=dict(sheet(1));lookup={b.replace('.','-'):l for b,l in sheet(2)+sheet(3)}
        x,gs,bc=read_dense(self.file('*raw.csv.gz'),',',2)
        assert set(lookup)<=set(bc)
        u=[groups[b.split('-')[-1]] for b in bc]
        labs=[lookup.get(b,'unassigned') for b in bc]
        t=[s.split('_')[0] for s in u]
        m=meta(bc,t,'Bleomycin',np.where(np.array(t)=='d0','Untreated','Bleo'),t,labs,sort_bin=u,
             evidence=np.where(np.array(labs)=='unassigned','unassigned','author'),unit_kind='time_pool')
        self.save(self.study,x.T,gs,m,note='Sorted fractions are not animal replicates; Excel barcodes .1-.6 converted to -1 through -6')

    def GSE103354(self):
        for kind in ('droplet','fullLength'):
            x,gs,bc=read_dense(self.file('*Trachea_'+kind+'*'))
            u=[b.split('_')[0 if kind=='droplet' else 1] for b in bc]
            labels=[b.split('_')[-1] for b in bc]
            m=meta(bc,u,'Tracheal_homeostasis','WT','steady',labels,'trachea','mouse',
                   region=[b.split('_')[2] if kind=='fullLength' else 'trachea' for b in bc])
            self.save(self.study+'_'+kind,x.T,gs,m,layer='counts' if kind=='droplet' else 'provided_TPM',
                      note='Cell phenotypes parsed from author column suffix; full-length and droplet not independent studies')
    def GSE102580(self):
        d=pd.read_csv(self.file('*meta_filtered_counts_mouse*'),comment='#',sep='\t',index_col=0)
        def inputs():
            for f,t in d.groupby('raw_data_file'):
                a,bc,genes=read_dense(self.file('*_'+f),rows=set(t.barcode))
                assert len(set(bc))==len(bc)==len(t) and set(bc)==set(t.barcode)
                t=t.set_index('barcode').loc[bc].reset_index()
                assert np.all(np.asarray(a.sum(1)).ravel()==t.UMIFM)
                yield a,genes,meta(t.unique_library_id+'|'+t.barcode,t.mouse_id,'Polidocanol',
                    np.where(t.timepoint=='uninjured','Uninjured','Injury'),t.timepoint,
                    t.clusters_Fig2,'trachea','mouse',fig1=t.clusters_Fig1,library=t.unique_library_id)
        x,genes,m=pool(inputs())
        assert len(m)==len(d)
        self.save(self.study,x,genes,m,note='Only mouse libraries. Figure 2 all-arm clusters; Fig. 1 stored separately for uninjured cells.')
    def tens(self):
        with tarfile.open(self.file('*.tar')) as f:
            for m in f:
                if m.isfile() and m.name.endswith('.h5'):
                    with io.BytesIO(f.extractfile(m).read()) as h:
                        x,g,b=h5mat(h)
                    yield m.name,x,g,b
    def GSE128944(self):
        def inputs():
            for f,x,g,b in self.tens():
                u=f.split('_')[0]
                arm='Flu' if 'flu' in f else 'Uninjured'
                sort='EC' if '_endo_' in f else 'Resident'
                m=meta(u+'|'+pd.Index(b),u,'Influenza',arm,'endpoint','unassigned',
                       evidence='unassigned',sorting=sort,unit_kind='library')
                yield x,g,m
        self.save(self.study,*pool(inputs()),note='EC-sorted baseline and resident samples are distinct isolation protocols.')
    def GSE211335(self):
        d=pd.read_csv(self.file('*Global*gz'),index_col=0)
        ec=pd.read_csv(self.file('*Endothelial*gz'),index_col=0)
        assert set(ec.index)<=set(d.index) and d.loc[ec.index,'Annotation'].equals(ec.Annotation)
        assert (d.loc[ec.index,'Sample'].str.replace('DTP','DPT')==ec.Sample).all()
        assert d.groupby('Annotation').Sample.nunique().max()==1
        def inputs():
            for f,x,g,b in self.tens():
                p='Pool'+f.split('_')[2]
                t=d[d['orig.ident']==p]
                ids=p+'_'+pd.Index(b).str.replace(r'-1$','',regex=True)
                assert ids.is_unique and t.index.isin(ids).all()
                sub=x[ids.get_indexer(t.index)]
                label='Global '+t.seurat_clusters.astype(str)
                common=t.index.intersection(ec.index)
                label.loc[common]='EC '+ec.loc[common].seurat_clusters.astype(str)
                time=t.Sample.str.replace('DTP','DPT').str.replace('DPT_','').replace('Ctrl','0d')
                assert (time==t.Annotation.str[3:].astype(int).map(lambda n:['0d','3d','5d','7d'][(n-1)%4])).all()
                yield sub,g,meta(t.index,t.Annotation,'Endothelial_ablation',np.where(time=='0d','Ctrl','DT'),time,label,
                    evidence='author_cluster',unit_kind='multiplexed_sample',pool=p,global_cluster=t.seurat_clusters,
                    raw_condition=t.Sample)
        x,g,m=pool(inputs())
        assert len(m)==len(d)
        self.save(self.study,x,g,m,note='Global plus nested endothelial clustering (one membership per cell). DTP_7d aligned by MULTI-seq ID to DPT_7d.')
    def GSE303713(self):
        def inputs():
            for f,x,g,b in self.tens():
                u=f.split('_')[0]
                t=re.search(r'(12week_8rest|12week|4week)',f)[1]
                sort='AM' if 'AMs' in f else 'myeloid'
                arm=re.search(r'_(RA|CS)(?:_|\.)',f)[1]
                trace=re.search(r'tomato_(positive|negative)',f)
                model='Smoking_cessation' if t.endswith('rest') else 'Cigarette_smoke'
                m=meta(u+'|'+pd.Index(b),u,model,arm,t,'unassigned',evidence='unassigned',
                       unit_kind='sorted_pool',fraction=trace[1] if trace else 'mixed',sorting=sort)
                yield x,g,m
        self.save(self.study,*pool(inputs()),note='Ms4a3 lineage-sorted public libraries; GSM and sort fractions do not establish individual animals.')
    def GSE262927(self):
        d=pd.read_csv(self.file('*CellMeta*'),low_memory=False)
        ids=d['orig.ident'].str.extract(r'(?:scRNA-)(\d+)',expand=False)
        assert ids.notna().all()
        skipped=[]
        def inputs():
            for f,x,g,b in self.tens():
                number=re.search(r'scRNA-(\d+)',f)[1]
                u=f.split('_')[0];t=d[ids==number]
                if not len(t):
                    skipped.append((u,number,len(b)));continue
                ix=pd.Index(b).str.replace(r'-[0-9]+$','',regex=True)
                assert ix.is_unique and t.cb.is_unique and t.cb.isin(ix).all(),(u,t.shape,ix[:2],t.cb.head())
                sub=x[ix.get_indexer(t.cb)]
                yield sub,g,meta(u+'|'+t.cb,t['orig.ident'],'Influenza',np.where(t.sacrifice_day==0,'Baseline','PR8'),
                    t.sacrifice_day.astype(str)+'d',t.celltype,sex=t.sex,lineage=t.lineage,source_subtype=t.subtype,
                    trace=t.trace_call,experimental_group=t.experimental_group,unit_kind='sample')
        x,g,m=pool(inputs())
        assert len(m)==len(d)
        pd.DataFrame(skipped,columns=['gsm','id','cells']).to_csv(self.root/'provenance/262927_extra.tsv',sep='\t',index=False)
        self.save(self.study,x,g,m,note='GEO cell annotations joined by orig.ident and unambiguous within-library barcode; other libraries tracked separately')
    def LungMAP_CellRef(self):
        a=ad.read_h5ad(self.file('*.h5ad'))
        d=a.obs
        x=a.raw.X;g=a.raw.var_names
        with h5py.File(self.file('*.h5ad'),'r') as f:
            g=pd.Index(chars(f['raw/var/_index'][:]))
            assert g.equals(pd.Index(chars(f['var/features'][:]))) and 'Sftpc' in g
            assert np.allclose(x.sum(1).A1,d.nCount_RNA,rtol=1e-5)
        print('CellRef raw',x.shape,list(g[:6]),x.data[:10],d['orig.ident'].unique(),d['DataID'].unique(),flush=True)
        u=d['DataID'].astype(str)+'|'+d['orig.ident'].astype(str)+'|'+d['Time'].astype(str)
        m=meta(d.index,u,'Development','Normal',d.Time,d.celltype_level3_fullname,unit_kind='library',
               level1=d.celltype_level1,level2=d.celltype_level2,level3=d.celltype_level3,author_lineage=d.lineage_level1)
        self.save(self.study,x,g,m,note='LungMAP mouse v1.1 downloadable object; level 3 full names, age-stratified.')

    def pulse(self):
        def inputs():
            with tarfile.open(self.file('*.tar')) as f:
                for entry in f.getnames():
                    if '_Tp' not in entry or not entry.endswith('_matrix.mtx.gz'):continue
                    base=entry.removesuffix('_matrix.mtx.gz')
                    gsm,tp,rep,sort=base.split('_')
                    def content(k):
                        return gzip.decompress(f.extractfile(base+'_'+k+'.gz').read())
                    b=pd.Index(content('barcodes.tsv').decode().splitlines())
                    g=[r.split('\t')[1] for r in content('genes.tsv').decode().splitlines()]
                    x=mtx(io.BytesIO(content('matrix.mtx'))).T
                    m=meta(gsm+'|'+b,tp+'_'+rep,'Tracheal_homeostasis','PulseSeq',tp,'unassigned',
                        'trachea','reported_replicate',evidence='unassigned',sorted_fraction=sort,library=gsm)
                    yield x,g,m
        x,g,m=pool(inputs())
        self.save('GSE103354_PulseSeq',x,g,m,note='PulseSeq libraries. Paired fractions share a replicate; other M1-M6 in TAR are not counted twice.')

    def tracing(self):
        # Ki67 reporter time course is already handled by GSE262927.
        def inputs():
            for f,x,g,b in self.tens():
                num=int(re.search(r'scRNA-(\d+)',f)[1])
                if num not in [249,250,251,288,289,290,291,292]:continue
                lineage='KitMCM' if num<=251 else ('Car4Cre' if num<=289 else 'EdnrbCre')
                u=f.split('_')[0]
                yield x,g,meta(u+'|'+pd.Index(b),u,'Influenza','PR8','19d','unassigned',
                    unit_kind='sample',evidence='unassigned',reporter=lineage)
        x,g,m=pool(inputs())
        assert m.unit.nunique()==8
        self.save('GSE262927_Tracing',x,g,m,note='8 non-Ki67 GSMs absent from the main author annotation; distinct reporter arms, identity inferred only as candidates.')

def prepare(cache,study):
    a=Adapter(cache,study)
    if study=='GSE103354_PulseSeq':
        a=Adapter(cache,'GSE103354');a.pulse()
    elif study=='GSE262927_Tracing':
        a=Adapter(cache,'GSE262927');a.tracing()
    else:getattr(a,study)()
    (a.root/'provenance'/(study+'.json')).write_text(json.dumps(a.log,ensure_ascii=False,indent=2,default=int))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path);p.add_argument('study')
    args=p.parse_args();prepare(args.cache,args.study)
