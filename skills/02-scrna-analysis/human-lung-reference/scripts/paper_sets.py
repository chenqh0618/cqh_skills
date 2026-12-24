"""Curated human-tissue signatures. Membership in the original cell sets is not inferred."""
import csv, re, zipfile, io
import pandas as pd
import numpy as np
from sources import xlsx_rows
from taxonomy import PARENT,parent,kind
from identity_model import BLOCK

def ok(g):
    return isinstance(g,str) and 0<len(g)<=60 and not re.match(BLOCK,g) and not re.search(r'[\t /\|]',g) and g!='nan'
def signed(seq,limit=30):
    out=[]
    for g in seq:
        if ok(g) and g not in out:out.append(g)
        if len(out)==limit:break
    return out

def signatures(root):
    lit=root/'provenance/literature'
    def book(pattern):return next(lit.glob('*'+pattern+'*xlsx'))
    def f(ds,c,model,t,k,p,n,source,detail,stage='adult'):
        p=signed(p);n=[v for v in signed(n) if v not in p]
        if not p and not n:return
        yield dict(dataset=ds,study=ds,name=c,original=c,model=model,stage=stage,
            condition=model,grade='paper',kind=k,parents=[t],cellclass=PARENT[t],positive=p,negative=n,
            method='rank' if len(p)+len(n)>1 or not p else 'gene',has_profile=False,rankable=False,
            comparison='',blocks=None,cells=None,donors=None,annotation='paper',unit_type='not_applicable',
            limit='已发表基因表，未回连逐细胞成员。',source=source,detail=detail,
            evidence='paper_markers' if k=='subtype' else 'paper_signature')
    # Tables S4-S6: q<0.05 supplied. Sort positive and negative effects independently.
    names={'AM':'AM','moAM':'MoMac','naLM':'Macrophage','cMono':'Classical_monocyte','ncMono':'Nonclassical_monocyte',
        'DC1':'cDC1','DC2':'cDC2','DC3':'DC','mregDC':'DC_migratory','T CD4':'CD4_T','T Naive':'T_cell',
        'T Reg':'CD4_T','T CD8':'CD8_T','T CD8 Cytotoxic':'CD8_T','T Other':'T_cell','NKT':'Immune_other',
        'ILC1':'ILC','ILC2':'ILC','ILC3':'ILC','AT1-AT2':'Transitional_alveolar',
        'Ciliated-Club-Goblet':'Epithelial_other','Fibroblast MFAP5':'Fibroblast','Fibroblast SPINT2':'Fibroblast',
        'Fibroblast WIF1':'Fibroblast','Capillary General':'gCap','Capillary Aerocyte':'aCap','Artery':'Arterial_EC',
        'Vein':'Venous_EC'}
    for i,contrast in [(5,'current vs never'),(6,'former vs current'),(7,'former vs never')]:
        z=next(lit.glob('*mmc'+str(i)+'.zip'))
        with zipfile.ZipFile(z) as fh:d=pd.read_table(fh.open('mmc'+str(i)+'.tsv'))
        if not np.allclose(d.iloc[:,5]-d.iloc[:,4],d.log2fc,atol=1e-4,rtol=1e-4):
            print('Check mean vs fitted coefficient: ',contrast,((d.iloc[:,5]-d.iloc[:,4])*d.log2fc<0).sum())
        for label,q in d.groupby('cell_class'):
            t=names.get(label,parent('CessationMeta',label))
            if t not in PARENT:raise ValueError('metadata cell '+str(label))
            h=q.loc[(q.qval<.05)&(q.log2fc.abs()>.2)&q.gene.map(ok)].sort_values(['log2fc','gene'],ascending=[False,True])
            if len(h)<3:continue
            yield from f('CessationMeta',label+' · '+contrast,'Smoking' if i==5 else 'Cessation',t,'program',
                       h[h.log2fc>0].gene,h[h.log2fc<0].gene.iloc[::-1],z.name+' / mmc'+str(i)+'.tsv / '+label,
                       'S'+str(i-1)+'，横断面比较。按原表 q<0.05 且 |log2FC|>0.2，分方向取效应最大的至多 30 基因。三项来源复用，不能据此判断恢复、持续或因果。')
    # LTRC supplementary Table 1 is a cell type marker table, not a GOLD or disease contrast.
    lt=book('2480_MOESM4')
    data=pd.DataFrame([r for i,r in xlsx_rows(lt,2) if i>=3])
    lut={'ABC':'Aberrant_basaloid','Artery':'Arterial_EC','B/Plasma':'Immune_other','CD4':'CD4_T','CD8':'CD8_T',
          'DC_div':'DC','Deutorosome':'Deuterosomal','Endo_div':'Endothelial_other','Fibroblast_Adventitial':'Adventitial_fibroblast',
          'Fibroblast_Alveolar':'Alveolar_fibroblast','Fibroblast_PB':'Peribronchial_fibroblast','MAIT':'T_cell',
          'mDC':'DC','Secretory/Club':'Secretory','Systemic':'Systemic_EC','T_div':'T_cell','Vein':'Venous_EC'}
    for lab,h in data.groupby('G'):
        t=lut.get(lab,'Fibroblast' if lab.startswith('Fibroblast') else parent('LTRC',lab))
        v=h.loc[(pd.to_numeric(h.F,errors='coerce')<.05)&(pd.to_numeric(h.C,errors='coerce')>0)].copy()
        v['score']=pd.to_numeric(v.C)*(pd.to_numeric(v.D)-pd.to_numeric(v.E)).clip(lower=0)
        yield from f('LTRC',lab,'COPD',t,kind(t,lab),v[v.score>0].sort_values('score',ascending=False,kind='stable').A,[],
            lt.name+' / Supplemental Table 1 / '+lab,'LTRC 细胞标签的正向 marker，调整 P<0.05，按平均 log2FC × 阳性检出率差排序。与疾病严重度效应分开。')
    # Published fetal subtype markers. Omit excluded Schwann and unsupported lineages.
    ft=book('50281_MOESM4')
    assignments={
      1:'Endothelial_other Capillary_EC Endothelial_other Lymphatic_EC Venous_EC aCap gCap Arterial_EC Lymphatic_EC Capillary_EC',
      5:'Immune_other Monocyte Macrophage Macrophage Macrophage B_cell Immune_other cDC2 Monocyte Plasma_cell B_cell Macrophage DC pDC T_cell Immune_other Immune_other Immune_other',
      7:'Fibroblast Fibroblast Early_mesenchyme Fibroblast Peribronchial_fibroblast Airway_SMC Fibroblast Vascular_SMC Chondrocyte Stromal_other',
      9:'Bud_tip Epithelial_other Ciliated Bud_tip Epithelial_other Early_airway Early_airway Epithelial_other Secretory Deuterosomal Early_airway PNEC Epithelial_other Epithelial_other Basal Club Epithelial_other Secretory Basal'}
    for sheet,labels in assignments.items():
        rows=list(xlsx_rows(ft,sheet));header=rows[0][1]
        if len([v for v in header.values() if v])!=len(labels.split()):raise ValueError('Quach headers')
        for (col,label),t in zip(header.items(),labels.split()):
            genes=[r.get(col) for _,r in rows[1:]]
            if len(signed(genes))<2:continue
            yield from f('GSE264407',label.strip(),'Fetal',t,kind(t,label),genes,[],
                ft.name+' / sheet '+str(sheet)+' / '+col,'原始胎肺 marker 列，保留来源顺序，最多 30 个可用基因。','fetal')
    # The Sauler source sheet has only negative avg_logFCs. Preserve the actual direction.
    at=book('28062_MOESM7')
    rows=[r for i,r in xlsx_rows(at,2) if i>4 and r.get('F') and r.get('E') and float(r['E'])<.05]
    rows=sorted(rows,key=lambda r:abs(float(r['B'])),reverse=True)
    yield from f('Sauler2022','AT2B · Figure 2E','COPD','AT2','program',
        [r['F'] for r in rows if float(r['B'])>0],[r['F'] for r in rows if float(r['B'])<0],at.name+' / Figure 2E / A:F',
        '按原表 avg_logFC 方向保留，只有负向基因。检出这些基因时分数降低，不能用低表达直接判为 AT2B。')
    # IPF contrasts restricted to parenchymal subsets, no additional study votes.
    ip=book('2327_MOESM3')
    for i,t in [(11,'Alveolar_fibroblast'),(12,'AM')]:
        cases=[r for j,r in xlsx_rows(ip,i) if j>1 and r.get('C') and r.get('E') and float(r['E'])<.05]
        cases=sorted(cases,key=lambda r:abs(float(r['B'])),reverse=True)
        yield from f('HLCA','IPF · '+t,'IPF',t,'program',[r['A'] for r in cases if float(r['C'])>0],
            [r['A'] for r in cases if float(r['C'])<0],ip.name+' / Table 13'+('a' if i==11 else 'b'),
            '原表调整 P<0.05，以 Wilcoxon 分数绝对值排序、按 logFC 分方向。整合图谱与组成队列不独立。')


    # Emphysema with tumor-adjacent sampling. Use S3 published subtype genes, not the re-used controls.
    z=next(lit.glob('ijms-27-07807-s001.zip'))
    with zipfile.ZipFile(z) as archive:
        inside=next(k for k in archive.namelist() if k.startswith('Table S3 '))
        hu=io.BytesIO(archive.read(inside))
    parents=('AT2 Ciliated AT1 Goblet Club AT2 Basal Systemic_EC gCap aCap Lymphatic_EC Arterial_EC Venous_EC '
             'Adventitial_fibroblast Mesothelial Alveolar_fibroblast Alveolar_fibroblast Smooth_muscle '
             'CD8_T Immune_other CD8_T ILC T_cell CD4_T CD8_T CD4_T CD4_T AM AM IM Classical_monocyte AM DC_migratory '
             'AM cDC2 Nonclassical_monocyte Macrophage AM Plasma_cell Plasma_cell B_cell').split()
    for row,v in xlsx_rows(hu):
        if not 4<=row<=44:continue
        original=v['B'].strip()
        # The top ten are distributed across columns D:M. Retain unambiguous lineage genes first.
        lineage=[g for g in re.split(r'[,.\s]+',v.get('C','')) if g and g not in ('MARKS','SERPINF')]
        primary=[v.get(col) for col in 'DEFGHIJKLM']
        yield from f('Hu2026',original,'Emphysema',parents[row-4],'subtype',lineage+primary,[],
            z.name+' / S3 / row '+str(row),'肺气肿癌旁组织。作者谱系标记与前十标记合并，剔除无法确认的符号。分型样本少。')
