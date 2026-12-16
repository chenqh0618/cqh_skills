"""Verified links between author worksheets and raw deposited mouse barcodes."""
import json, os, re, argparse
from pathlib import Path
from ref_store import protect_outputs
import numpy as np
import pandas as pd
import openpyxl
from reconstruct import read_norm
def sheet(p,n,start,cols):
    wb=openpyxl.load_workbook(p,data_only=True,read_only=True)
    try:
        rows=wb[n].iter_rows(min_row=start,max_col=cols,values_only=True)
        return pd.DataFrame(list(rows))
    finally:wb.close()
def link(root):
    protect_outputs(root/'provenance')
    p=root/'provenance'; lit=p/'literature'
    def data(name):return pd.read_csv(p/(name+'.cells.tsv.gz'),sep='\t').set_index('cell_id')
    d=sheet(next(lit.glob('*Sup_Table_9.xlsx')),'Individual cell lineage labels',3,6)
    m=data('GSE103354_PulseSeq')
    ids=m.source_cell.str.split('|',regex=False).str[-1]+'_'+m.unit.str.replace('_Rep','_R')+'_'+m.sorted_fraction
    assert d[5].is_unique and ids.is_unique and set(d[5])<=set(ids) and len(d)==66265
    pulse=d.set_index(5)[4].reindex(ids).set_axis(m.index)
    pulse.dropna().rename('source_label').to_csv(p/'GSE103354_PulseSeq.author.tsv.gz',sep='\t')
    print('Pulse matched',pulse.notna().sum(),pulse.value_counts().to_dict(),flush=True)
    d=sheet(next(lit.glob('42003*MOESM4*')),'Fig. 4a',3,11)
    d.columns=['blank','original','umap1','umap2','label','week','treatment','Spp1','Gpnmb','Mmp12','Wfdc17']
    d['arm']=d.treatment.map({'Tobacco smoke':'CS','Room air':'RA'})
    d['time']=d.week.map({4:'4week',12:'12week',20:'12week_8rest'})
    assert d.arm.notna().all() and d.time.notna().all() and len(d)==59177
    d['key']=d.original.str[:16]+'|'+d.arm+'|'+d.time
    m=data('GSE303713')
    m['key']=m.source_cell.str.split('|',regex=False).str[-1].str[:16]+'|'+m.arm+'|'+m.time
    d['reason']=np.select([~d.key.isin(m.key),d.key.duplicated(False)|d.key.isin(m.key[m.key.duplicated(False)])],
                           ['absent','nonunique'],default='unique')
    unique=d[d.reason=='unique'].copy()
    matched=m.reset_index().set_index('key').loc[unique.key].set_index('cell_id')
    assert len(matched)==len(unique) and matched.index.is_unique
    assert np.array_equal(matched.arm,unique.arm) and np.array_equal(matched.time,unique.time)
    x,genes,obs=read_norm(root/'processed/GSE303713.h5ad')
    markers=['Spp1','Gpnmb','Mmp12','Wfdc17']
    assert genes.get_indexer(markers).min()>=0
    v=x[obs.index.get_indexer(matched.index)][:,genes.get_indexer(markers)].toarray()
    w=unique[markers].to_numpy(dtype=float)
    agreement=(((v>0)==(w>0)).all(1))
    print('matched',len(matched),'detection match',agreement.mean(),'continuous match',np.isclose(v,w,atol=.005).all(1).mean(),flush=True)
    d.loc[unique.index[~agreement],'reason']='expression_mismatch'
    selected=matched[agreement].copy()
    selected['source_label']=unique.label.to_numpy()[agreement]
    selected['paper_cell_id']=unique.original.to_numpy()[agreement]
    assert selected.index.is_unique
    selected[['source_label','paper_cell_id']].to_csv(p/'GSE303713.author.tsv.gz',sep='\t')
    d.groupby(['time','arm','label','reason']).size().reset_index(name='cells').to_csv(p/'GSE303713.pairing.tsv',sep='\t',index=False)
    print(d.reason.value_counts().to_dict(),selected.source_label.value_counts().to_dict())
    h=sheet(next(lit.glob('42003*MOESM4*')),'Fig. 4b',3,7)
    print(h.iloc[:3],h[5].unique())
if __name__=='__main__':
    import sys
    link(Path(sys.argv[1]))
