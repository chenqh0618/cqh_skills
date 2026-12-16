"""Compile model × study × identity records and sample-balanced RNA prototypes."""
import argparse, collections, csv, hashlib, json, math, os, re, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from taxonomy import *
from ref_store import dump, digest, protect_outputs
from identity_model import norm,BLOCK_RE

def ts(d,path):
    pd.DataFrame(d).to_csv(path,index=False,sep='\t',float_format='%.7g',na_rep='NA',
             compression={'method':'gzip','mtime':0} if str(path).endswith('.gz') else None)
def unique(s):return list(dict.fromkeys(s))
def uid(*fields):
    return 'ml_'+hashlib.sha256('\x1f'.join(fields).encode()).hexdigest()[:14]
def clean(g):
    return [str(x) for x in unique(g) if isinstance(x,str) and x.strip() and not re.search(BLOCK_RE,x) and
            x not in ('NA','None','GFP','tdTomato','unknown') and not re.search(r'\s',x)]
def context(label,ds,target):
    if label in ('Cell_cycle','Mki67+_proliferating_cells','Mki67+ proliferating cells','Mki67+/Top2a+ proliferating cells'):
        return 'Unresolved',[]
    if label in ('Proliferation (1)','Mki67+ Proliferation'):return 'Epithelial',[]
    cls=PARENT.get(target,target)
    return cls,(TARGETS.get(label) or ([target] if target in PARENT else []))
def aliases(label,targets):
    search={'AT1':['AEC1','ATI','alveolar type 1'],'AT2':['AEC2','ATII','alveolar type 2'],
            'aCap':['CAP2','Aerocyte_capillary_EC','aerocyte'],'gCap':['CAP1','General_capillary_EC','general capillary'],
            'PNEC':['pulmonary neuroendocrine'],'Lymphatic_EC':['LEC','Lymphatic'],
            'GammaDelta_T':['γδ T','gamma delta T'],'B_cell':['B lymphocyte'],'T_cell':['T lymphocyte'],
            'Airway_SMC':['ASMC','Airway_smooth_muscle'],'Vascular_SMC':['VSMC','Vascular_smooth_muscle']}
    al=[name for t in targets for name in search.get(t,[ALIASES.get(t,'')])]
    if re.search('Ionocyte|Foxi1',label,re.I):al+=['Ionocyte','离子细胞']
    if re.search('hillock|Krt4/13',label,re.I):al+=['hillock','Krt4','Krt13']
    if re.search('inflammatory fibroblast|Saa3',label,re.I):al+=['inflammatory fibroblast']
    if re.search('iCAP|injury.induced capillary',label,re.I):al+=['iCAP','injury-induced capillary']
    if re.search('interferon|IFN|ISG',label,re.I):al+=['IFN','interferon']
    if re.search('Krt8|ADI|Alveolar.transitional|Alveolar transition',label,re.I):al+=['Krt8+ ADI','DATP','PATS','transitional alveolar']
    if re.search('Prolifer|Mki67|cycli|Top2a',label,re.I):al+=['cycling','proliferation','增殖']
    if re.search('ciliat',label,re.I):al+=['Ciliated','纤毛']
    if re.search('Club',label,re.I):al+=['Club','Clara']
    if 'AT2 (6)' in label:al+=['mouse ATII-6','asATII similarity']
    if 'PNEC' in label or 'neuroendocrine' in label.lower():al+=['PNEC']
    return unique(x for x in al if x)

class Builder:
    def __init__(self,root,out):
        protect_outputs(out)
        self.root=root;self.out=out
        out.mkdir(exist_ok=True,parents=True)
        self.paper=json.loads((root/'provenance/paper_sets.json').read_text())
        self.registry=[];self.seq=[];self.census=[];self.profile={};self.excluded=[];self.provenance=[]
        self.contributing=set()
    def push(self,ds,model,label,grade,cls,targets,category,pos,neg,location,detail,counts,*,name=None,
             note='',matrix=None,score_source='derived',units=None,total=None):
        study=study_key(ds)
        rid=uid(study,ds,model,grade,label,location)
        full_pos=clean(pos);full_neg=[k for k in clean(neg) if k not in full_pos]
        if not full_pos and not full_neg:note+=' No valid marker set.'
        positive=full_pos[:30];negative=full_neg[:15]
        if not positive:negative=[]
        if not counts:counts=[]
        for rec in counts:
            self.census.append(dict(id=rid,study=study,model=model,original=label,**rec))
        un=int(units) if units is not None else None
        n=int(total) if total is not None else None
        reason=''
        if cls in ('Other','Unresolved'):reason='No unique pulmonary parent'
        elif not positive:reason='No positive marker'
        elif n is not None and n<10:reason='Fewer than 10 source cells'
        elif grade=='atlas' and not n:reason='No published barcode support'
        elif un is not None and un<2:reason='One reference block'
        elif len(positive)<2:reason='Single marker only'
        if grade=='atlas' and any('larynx' in r.get('tissue','').lower() for r in counts):
            l=sum(r['cells'] for r in counts if r['tissue']=='larynx')
            note+=f' Larynx {l}/{n} ({l/n:.1%}).'
            if l/n>.5:reason=reason or 'Majority larynx, descriptive only for distal lung'
        if grade=='atlas' and not reason:reason='Composite reference, exploratory only'
        if not counts and grade=='paper' and not note:note='Published gene set only. No per-cell support inferred.'
        row=dict(id=rid,study=study,dataset=ds,model=model,cellclass=cls,parents=targets,
            original=label,name=name or label,aliases=aliases(label,targets),kind=category,grade=grade,
            evidence=score_source,source=location,detail=detail,cells=n,blocks=un,positive=positive,negative=negative,
            full_positive=len(full_pos),full_negative=len(full_neg),method='signed_UCell' if negative else
              ('UCell' if len(positive)>1 else ('gene' if positive else 'unavailable')),
            has_profile=matrix is not None,rankable=not bool(reason),limit=reason,note=note.strip())
        self.registry.append(row)
        for direction,items,selected in [('+',full_pos,positive),('-',full_neg,negative)]:
            for j,gene in enumerate(items):
                self.seq.append((rid,direction,gene,j+1,int(gene in selected)))
        if matrix is not None:self.profile[rid]=matrix
    def author_key(self,ds,label):
        # Preserve labels exactly in the registry. Only use verified annotation equivalences.
        alt={'AT2 (6)':'AT2 (6) (PPE specific)','AM (PBS)':'AMs (PBS)','AM (Bleo)':'AMs (Bleo)',
             'Activated AT2 cells':'activated AT2','Krt8 ADI':'Krt8+ ADI','T cell subset':'T-cell subset',
             'red_blood_cells':'red blood cells'}
        keys={k.lower():k for k in self.paper['lookup']}
        for lab in [label,alt.get(label,'')]:
            if (ds+'|'+lab).lower() in keys:return keys[(ds+'|'+lab).lower()]
        return ds+'|'+label
    def source(self,ds,branch):
        key=source_key(ds,branch)
        a=ad.read_h5ad(self.root/'sample_profiles'/(key+'.h5ad'))
        m=a.obs.copy().reset_index(drop=True);g=a.var_names
        m['cells']=m.cells.astype(int)
        labels={};sums={}
        # Within a model keep biological conditions and all source units visible.
        for (model,label),q in m.groupby(['model','source_label'],observed=True):
            model=str(model);label=str(label)
            if label in EXCLUDE:
                self.excluded.append(dict(dataset=ds,branch=branch,model=model,label=label,cells=q.cells.sum(),reason='quality or no linked label'))
                continue
            target=str(q.l2.iloc[0] or q.l1.iloc[0])
            if ds=='GSE211335' and label.startswith('EC '):
                target={'EC 2':'aCap','EC 4':'Venous_EC','EC 5':'Arterial_EC'}.get(label,'gCap')
            cls,targets=context(label,ds,target)
            mus=a.X[q.index];fs=a.layers['fraction'][q.index]
            # One row per source unit/label. Multiple arms in a unit use cell-weighted means first.
            if q.unit.duplicated().any():
                ix=q.groupby('unit',observed=True).indices
                def avg(v):return np.vstack([np.average(v[z],axis=0,weights=q.cells.to_numpy()[z]) for z in ix.values()])
                mus=avg(mus);fs=avg(fs)
            mean=mus.mean(0);pct=fs.mean(0)
            var=mus.var(0,ddof=1) if len(mus)>1 else np.full(len(g),np.nan,dtype='f4')
            labels[model,label]=(cls,targets,mean,pct,var,q)
        grouped=collections.defaultdict(list)
        for (model,label),(cls,targets,mean,pct,var,q) in labels.items():
            grouped[model].append((cls,targets,label,mean))
        for (model,label),(cls,targets,mean,pct,var,q) in labels.items():
            peers=[v for c,t,n,v in grouped[model] if n!=label and c==cls and (not targets or set(t)&set(targets))]
            siblings=len(peers)>0
            if not peers:peers=[v for c,t,n,v in grouped[model] if n!=label and c==cls]
            if not peers:peers=[v for _,_,n,v in grouped[model] if n!=label]
            other=np.mean(peers,axis=0) if peers else np.zeros_like(mean)
            delta=mean-other
            weight=delta/np.sqrt(.03+other)
            choices=np.argsort(-weight,kind='stable')
            pos=clean(g[choices[(delta[choices]>.025)&(pct[choices]>.04)]])[:35]
            neg=clean(g[np.argsort(delta)[delta[np.argsort(delta)]<-.05]])[:10] if siblings else []
            marker=pos[0] if pos else 'low contrast'
            grade='candidate' if branch=='candidate' else 'author'
            src='Deposited cell annotations' if grade=='author' else 'Reconstructed expression groups'
            detail='Sample-balanced within-parent difference' if siblings and targets else 'Sample-balanced contrast to other labels'
            ev='derived_from_labels';kind_name=kind(label);name=label;note=''
            if grade=='candidate':
                ev='reconstructed'
                name=label+' · '+NAMES.get(ds,{}).get(label,marker+'-high '+(targets[0] if targets else cls))
                note='Local ID, exploratory marker interpretation. Not a transferred author name.'
                if marker in ('Mki67','Pclaf','Cenpf','Ube2c','Top2a','Birc5') or ds=='GSE210341' and label in ('M1','M2','M7','M8'):kind_name='state'
                if ds=='GSE211335':
                    src='Deposited cluster number'
                    if label.startswith('EC '):
                        grade='author';src='Godoy · Fig. 4–5 and deposited EC clusters'
                        ev='author_cluster';note='Author cluster number and vascular identity. Marker score derived here.'
                        name=label+' · '+targets[0]+({'EC 1':' · regenerative zones','EC 7':' · cycling'}.get(label,''))
                        if label in ('EC 1','EC 7'):kind_name='state'
                if ds in ('GSE103354_PulseSeq','GSE303713'):note+=' Parallel re-clustering of overlapping cells. No independent vote.'
            if grade=='author':
                tag=self.author_key(ds,label)
                hint=self.paper['lookup'].get(tag)
                if hint and len(clean(hint['positive']))>=3:
                    self.contributing.add(tag)
                    if not tag.endswith('|'+label):note+=' Publication marker label: '+hint['original']+'.'
                    pos=hint['positive'];neg=hint['negative'];ev=hint['evidence'];detail=hint['location']
                if ds=='GSE103354_PulseSeq':src='Montoro · Table 9'
                if ds=='GSE303713':
                    src='Hering · Supplementary Data 1, Fig. 4a'
                    note+=' Only unique matched barcode, treatment, time and four-expression checks. Sorted pools, not animal IDs.'
            if cls=='Unresolved' and kind_name=='state':
                if ds in ['GSE103354_PulseSeq','GSE218813','GSE141259_HighResolution']:cls='Epithelial'
            if label=='AT2 (6)' and ds=='GSE218813':note+=' Mouse ATII-6 in Hu et al. Fig. 3. Similarity to human asATII does not establish ancestry.'
            if ds=='GSE141259_WholeLung' and (q.duplicate=='yes').any():note+=' Control cells also in GSE124872. Not independent evidence.'
            if ds=='GSE104154':note+=' Sorted fractions from two time groups. No animal-level replication inferred.'
            if ds.startswith('GSE103354') or ds=='GSE102580':note+=' Trachea. Distal interpretation requires orthogonal evidence.'
            if ds=='LungMAP_CellRef':note+=' Developmental E16.5–P28. No adult identity vote.'
            if ds=='GSE262927' and label=='AF2':note+=' Original AF2 retained at stromal level due to mural-cell marker overlap.'
            if ds=='GSE168299' and label.startswith('EC_capillary'):note+=' A = aCap, B = gCap by concordant RNA marker patterns.'
            counts=[]
            for (arm,time,tissue),block in q.groupby(['arm','time','tissue'],observed=True):
                counts.append(dict(arm=arm,time=time,tissue=tissue,cells=int(block.cells.sum()),blocks=block.unit.nunique(),
                       unit_kind=str(block.unit_kind.iloc[0]),source_units='|'.join(sorted(set(block.unit.astype(str))))))
            self.push(ds,model,label,grade,cls,targets,kind_name,pos,neg,src,detail,counts,name=name,note=note,
                      matrix=(g,mean,pct,var),score_source=ev,units=q.unit.nunique(),total=q.cells.sum())
    def adult(self):
        folder=self.root/'raw/LungMAP_Adult'
        df=pd.read_csv(next(folder.glob('*Airway.tsv')),sep='\t',index_col=0)
        d=pd.read_csv(next(folder.glob('*clusters.tsv')),sep='\t')
        assert df.shape==(4687,94) and d.barcode.is_unique and len(d)==156315
        d['src']=d.barcode.str.partition('.')[2]
        origin=pd.read_csv(ROOT/'atlas_origins.tsv',sep='\t').set_index('gsm')
        d['site']=d.src.map(origin.source).fillna('unknown')
        d['site']=d.site.map(lambda x:'lung' if 'lung' in x.lower() and 'post injury' not in x else x)
        d['study_origin']=d.src.map(origin.accession).fillna('unspecified')
        d['condition']=d.src.map(origin.title).fillna('not resolved')
        d['period']=d.src.map(origin.characteristics).str.extract(r'age: (.*?)(?: genotype:| treatment:| cell type:|$)',expand=False).fillna('NA')
        assert set(df.columns)-set(d.Population)=={'Ionocyte-like'}
        for k in df:
            v=df[k].to_numpy('f4')
            q=d[d.Population==k]
            z=(v-df.mean(axis=1).to_numpy())/np.sqrt(.05+df.mean(axis=1).to_numpy())
            ix=np.argsort(-z)
            pos=clean(df.index[ix[z[ix]>.05]])[:35]
            ref=[]
            for (arm,time,site),t in q.groupby(['condition','period','site']):
                ref.append(dict(arm=arm,time=time,tissue=site,cells=len(t),blocks=t.src.nunique(),
                    unit_kind='source ID',source_units='|'.join(sorted(set(t.src)))))
            cls,targets=context(k,'LungMAP_Adult',CROSS[k])
            self.push('LungMAP_Adult','Adult_atlas',k,'atlas',cls,targets,kind(k),pos,[],
                'scALABLE · Adult Lung/Airway v1.0','Author expression vector, top positive differences within atlas',
                ref,note='Mixed-source centroid. No raw expression or independent animal vote.',
                matrix=(df.index,v,None,None),score_source='atlas_profile',units=q.src.nunique(),total=len(q))
    def extras(self):
        studies=def_table().set_index('study')
        extras=list(self.paper['extra'])
        # The supplement lists both AM (Bleo) and AMs (Bleo). The deposited labels
        # contain only the former. These distinct signatures must not share barcodes.
        for name,parent in [('AMs (Bleo)','AM'),('recruited monocytes','Monocyte')]:
            key='GSE141259_WholeLung|'+name
            if key in self.paper['lookup'] and key not in self.contributing:
                extras.append(dict(self.paper['lookup'][key],parent=parent,kind='state',
                    note='Separate supplementary marker list without an exact cell-label match. No barcode membership assigned.'))
                self.contributing.add(key)
        for q in extras:
            ds=q['dataset'];label=q['original'];t=q['parent'];cls=PARENT.get(t,t)
            parents=[t] if t in PARENT else []
            model=studies.loc[study_key(ds),'family']
            info=[]
            if label.startswith('Louvain r2 · '):
                m=pd.read_csv(self.root/'provenance/GSE141259_HighResolution.cells.tsv.gz',sep='\t')
                t=m[m.author_cluster==int(label.split(' · ')[1])]
                markers=set(q['positive'][:40])
                # An index alone does not prove that the author's matrix uses the same partition.
                if len(t):
                    top=t.source_label.value_counts()
                    q['note']+=' Author metadata at this index: '+top.index[0]+' ('+str(int(top.iloc[0]))+'/'+str(len(t))+'). Numbering alone cannot verify cluster equivalence.'
            self.push(ds,model,label,'paper',cls,parents,q['kind'],q['positive'],q['negative'],
                     q['location'],'Marker signature without assumed cell membership',[],note=q['note'],score_source=q['evidence'])
    def finish(self):
        d=self.out
        self.registry.sort(key=lambda a:(a['model'],a['study'],a['dataset'],a['grade'],a['original']))
        if len(set(r['id'] for r in self.registry))!=len(self.registry):raise ValueError('duplicate reference ID')
        dump(d/'registry.json',self.registry)
        ts([{k:'|'.join(v) if isinstance(v,list) else v for k,v in r.items()} for r in self.registry],d/'registry.tsv.gz')
        ts(self.census,d/'support.tsv.gz')
        ts(self.excluded,d/'exclusions.tsv')
        ts(pd.DataFrame(self.seq,columns=['id','direction','gene','rank','used']),d/'markers.tsv.gz')
        ts(def_table(),d/'studies.tsv')
        ts([{'l1':v,'l2':k,'family':FAMILY.get(k,''),'alias':ALIASES.get(k,''),'heldout':HOLD.get(k,''),
             'coarse':int(k in BROAD)} for k,v in PARENT.items()],d/'taxonomy.tsv')
        dump(d/'models.json',MODELS)
        for filename in ['sources.tsv','atlas_origins.tsv','supplements.tsv']:shutil.copyfile(ROOT/filename,d/filename)
        with np.load(d/'identity.npz') as model:genes=set(model['genes'])|set(model.get('ec_genes',[]))
        for r in self.registry:
            genes.update(r['positive']);genes.update(r['negative'])
        genes=pd.Index(sorted(genes))
        values=np.full((len(self.profile),len(genes)),np.nan,dtype='f4')
        fraction=values.copy();variance=values.copy()
        ids=list(self.profile)
        for i,k in enumerate(ids):
            g,m,r,v=self.profile[k];loc=g.get_indexer(genes);ok=loc>=0
            values[i,ok]=m[loc[ok]]
            if r is not None:fraction[i,ok]=r[loc[ok]]
            if v is not None:variance[i,ok]=v[loc[ok]]
        centered=values-np.nanmean(values,axis=1,keepdims=True)
        centered/=np.maximum(np.sqrt(np.nansum(centered**2,axis=1,keepdims=True)),1e-9)
        np.savez_compressed(d/'centroids.npz',genes=np.asarray(genes,str),ids=np.asarray(ids,str),means=values,
                            detection=fraction,variance=variance,standardized=centered)
        ts(pd.DataFrame(values.T,columns=ids).assign(gene=genes)[['gene']+ids],d/'centroids.tsv.gz')
        print('Registry',len(self.registry),'profiles',values.shape,'support',len(self.census),
              'retained publication marker lists',len(self.contributing),flush=True)
        unlinked=set(self.paper['lookup'])-self.contributing
        if unlinked-{'GSE141259_WholeLung|unassigned'}:raise ValueError(f'Unexplained unmatched markers: {unlinked}')
        print('Excluded non-biological marker sets',unlinked)
    def compile(self):
        for name,branch in parts(self.root):
            print('Profiles',name,branch,flush=True)
            self.source(name,branch)
        self.adult();self.extras();self.finish()
if __name__=='__main__':
    import sys
    Builder(Path(sys.argv[1]),Path(sys.argv[2])).compile()
