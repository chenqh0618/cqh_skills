"""Extract the mouse-specific author signatures and lookup-only subclusters. Use source table and figure locations for traceability."""
from collections import defaultdict
import os,sys,json,re
from pathlib import Path
from ref_store import protect_outputs
import pandas as pd
import numpy as np
from taxonomy import CROSS,PARENT,CLASSES,study_key
import openpyxl
def clean(v):
    return list(dict.fromkeys(x.strip() for x in v if isinstance(x,str) and x.strip() and x not in ['NA','NaN','-','null']))
def extract(root):
    protect_outputs(root/'provenance')
    p=root/'provenance';lit=p/'literature'
    catalogue={};extra=[]
    def sheet(glob,name=0):
        file=next(lit.glob(glob))
        wb=openpyxl.load_workbook(file,read_only=True,data_only=True)
        w=wb.worksheets[name] if isinstance(name,int) else wb[name]
        data=list(w.iter_rows(values_only=True));wb.close()
        return data
    def add(ds,label,where,genes,neg=(),*,parent=None,kind='program',note='',evidence='published_marker_table'):
        item=dict(dataset=ds,original=str(label),location=where,positive=clean(genes),
                  negative=clean(neg),kind=kind,note=note,evidence=evidence)
        if parent is None:
            catalogue[ds+'|'+str(label)]=item
        else:
            item['parent']=parent
            extra.append(item)
    def collect(ds,where,d,gene,code,value,cut=None,names={}):
        pairs=defaultdict(list)
        for r in d:
            if len(r)<=max(code,gene,value) or not isinstance(r[gene],str) or not isinstance(r[value],(float,int)):continue
            if cut is not None and (not isinstance(r[cut],(float,int)) or r[cut]>.05):continue
            if r[value]>0:pairs[str(r[code])].append((r[value],r[gene]))
        for k,v in pairs.items():
            add(ds,names.get(k,k),where,[x[1] for x in sorted(v,reverse=True)])
    collect('GSE124872','Angelidis · Table S1',sheet('41467_2019*MOESM4*')[1:],7,6,2,5)
    collect('GSE141259_WholeLung','Strunz · Supplementary Table 1',sheet('41467_2020*MOESM4*',1)[1:],0,7,2,5)
    ren={'AT1 cells':'AT1','AT2 cells':'AT2','Krt8 ADI':'Krt8+ ADI','activated AT2':'AT2 activated',
         'activated ciliated cells':'Ciliated activated','activated club cells':'Club activated','basal cells':'Basal',
         'ciliated cells':'Ciliated','club cells':'Club','goblet cells':'Goblet','neuroendocrine cells':'Neuroendocrine',
         'proliferation':'Mki67+ Proliferation'}
    collect('GSE141259_HighResolution','Strunz · Table 3, cell_types_2',sheet('41467_2020*MOESM6*','cell_types_2')[1:],1,6,2,5,ren)
    ext=catalogue.pop('GSE141259_HighResolution|other activated club cells',None)
    if ext:
        ext.update(parent='Club',kind='state');extra.append(ext)
    for res in (2,4):
        rows=sheet('41467_2020*MOESM6*','resolution_'+str(res))[1:]
        groups=defaultdict(list)
        for r in rows:
            if r[5]<=.05 and r[3]>0:groups[int(r[6])].append(r[1])
        for cluster,genes in groups.items():
            add('GSE141259_HighResolution','Louvain r%d · %d'%(res,cluster),
                 'Strunz · Table 3, resolution_'+str(res),genes,parent='Epithelial',
                 note='Published marker list. Cluster IDs are local to this resolution. No membership inferred.')
    collect('GSE218813','Hu · Table 5, mouse columns F–I',sheet('ERJ*Table_5.xlsx')[2:],5,8,6,7)
    # Original mouse CellRef labels mapped by code, not by human ontology.
    ref=pd.read_csv(p/'LungMAP_CellRef.cells.tsv.gz',sep='\t').drop_duplicates(['level3','source_label'])
    look=dict(zip(ref.level3,ref.source_label));data=defaultdict(list)
    for row in sheet('41467_2023*MOESM8*')[3:]:
        if row[0] is not None:data[row[0]].append(row[1])
    for k,v in data.items():
        if k in look:add('LungMAP_CellRef',look[k],'Guo · Data S6, '+k,v)
    for i,typ in [(1,'droplet'),(2,'fullLength'),(8,'PulseSeq')]:
        file=next(lit.glob(f'*Sup_Table_{i}.xlsx'))
        wb=openpyxl.load_workbook(file,read_only=True,data_only=True)
        for sh in wb.worksheets[1:]:
            label=sh.title.replace('-','.') if i==8 else sh.title
            rows=list(sh.iter_rows(values_only=True))[6:]
            add('GSE103354_'+typ,label,'Montoro · Table %s, %s'%(i,sh.title),
                [r[0] for r in rows if isinstance(r[4],(int,float)) and r[4]>0])
        wb.close()
    consensus=sheet('*Sup_Table_3.xlsx')
    for i,k in enumerate(consensus[7]):
        if k:add('GSE103354_droplet',k+' consensus','Montoro · Table 3',[r[i] for r in consensus[8:]],parent=CROSS[k])
    rows=sheet('*Sup_Table_7.xlsx')
    for i,k in enumerate(rows[7][:4]):
        add('GSE103354_droplet',k,'Montoro · Table 7',[r[i] for r in rows[9:]],parent='Epithelial',
            kind='transition',note='Pseudotime association, not a directional or lineage test.')
    r=sheet('*Sup_Table_6.xlsx')[9:]
    add('GSE103354_droplet','Krt4+/Krt13+ hillock','Montoro · Table 6',
        [v[0] for v in r if isinstance(v[4],(float,int)) and v[4]<.05 and isinstance(v[2],(float,int)) and v[2]>0],parent='Epithelial',kind='state')
    r=sheet('*Sup_Table_5.xlsx')[7:]
    for z,t in [(1,'Proximal'),(-1,'Distal')]:
        add('GSE103354_fullLength',t+' trachea Club','Montoro · Table 5',
            [v[0] for v in r if isinstance(v[4],(float,int)) and v[4]<.05 and isinstance(v[2],(float,int)) and v[2]*z>0],parent='Club')
    r=sheet('*957799*3.xlsx')
    for i in [0,2]:
        add('GSE104154',r[2][i],'Xie · Table S2',[v[i] for v in r[3:]],parent='Stromal',kind='program',note='MP signature by time, not an independent mouse comparison.')
    dot=sheet('42003*MOESM4*','Fig. 4b')
    groups=defaultdict(list)
    for r in dot[2:]:
        if len(r)>6 and isinstance(r[6],(int,float)) and r[6]>0:groups[r[5]].append((r[6],r[4]))
    for k,v in groups.items():
        add('GSE303713',k,'Hering · Fig. 4b positive scaled average',
            [a[1] for a in sorted(v,reverse=True)],evidence='figure_markers')
    # Explicit article-derived directions. No fictitious cell counts or fate calls.
    for spec in [
        ('GSE128944','maEC','Blood_EC','Vwf Vcam1','','Fig. 2'),
        ('GSE128944','miEC','gCap','Gpihbp1 Plvap','','Fig. 2'),
        ('GSE128944','Car4-high EC / REC','aCap','Car4 Cd34 Kdr Ednrb','','Fig. 2'),
        ('GSE128944','Proliferative EC / PEC','Endothelial','Top2a Prc1 Pecam1','','Fig. 5'),
        ('GSE211335','Apln+ Procr+ gCap','gCap','Apln Procr','','Figs. 4–6'),
        ('GSE262927','Injury-induced capillary · iCAP','Endothelial','Sparcl1 Ntrk2 Gpihbp1 Kit Ifngr1','Ednrb Car4','Fig. 6'),
        ('GSE262927','Alveolar transition · Krt8/Cldn4','Epithelial','Krt8 Cldn4','','Fig. 3'),
        ('GSE210341','Fibrotic fibroblast','Fibroblast','Cthrc1 Col1a1','','Fig. 2'),
        ('GSE210341','Inflammatory fibroblast','Fibroblast','Cxcl12 Saa3 Lcn2','','Fig. 2'),
        ('GSE210341','Stress-activated fibroblast · p21','Fibroblast','Cdkn1a','','Fig. 2'),
        ('GSE303713','Smoke-associated AM markers','AM','Spp1 Gpnmb Mmp12 Wfdc17','','Fig. 4a')]:
        ds,k,parent,genes,neg,where=spec
        add(ds,k,where,genes.split(),neg.split(),parent=parent,kind='state',evidence='paper_markers',
            note='Curated from genes named in the publication. Does not encode lineage, fate or a validated classifier.')
    out=p/'paper_sets.json'
    out.write_text(json.dumps(dict(lookup=catalogue,extra=extra),ensure_ascii=False,indent=2))
    print(len(catalogue),len(extra),flush=True)
if __name__=='__main__':extract(Path(sys.argv[1]))
