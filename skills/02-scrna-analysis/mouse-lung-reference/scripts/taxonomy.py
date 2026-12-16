"""Mouse lung vocabulary, explicit aliases, evidence and study-specific assignments."""
from collections import defaultdict
from pathlib import Path
import re
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[1]/'references'
VERSION='1.0'
CLASS={
 'Epithelial':'AT1 AT2 Club Ciliated Goblet Basal PNEC Tuft Ionocyte Secretory',
 'Endothelial':'gCap aCap Arterial_EC Pulmonary_venous_EC Systemic_venous_EC Lymphatic_EC Venous_EC Blood_EC',
 'Stromal':'Alveolar_fibroblast Adventitial_fibroblast Peribronchial_fibroblast Myofibroblast Pericyte Airway_SMC Vascular_SMC Mesothelial Fibroblast Smooth_muscle',
 'Immune':'AM IM Classical_monocyte Nonclassical_monocyte cDC1 cDC2 pDC CD4_T CD8_T Treg GammaDelta_T NK_cell NKT_like ILC B_cell Plasma_cell Neutrophil Eosinophil Basophil Mast_cell Macrophage Monocyte Dendritic_cell T_cell'}
CLASSES=list(CLASS)
PARENT={k:p for p,v in CLASS.items() for k in v.split()}
FAMILY={'Club':'Secretory','Goblet':'Secretory','AM':'Macrophage','IM':'Macrophage',
        'Classical_monocyte':'Monocyte','Nonclassical_monocyte':'Monocyte',
        'cDC1':'Dendritic_cell','cDC2':'Dendritic_cell','pDC':'Dendritic_cell',
        'Airway_SMC':'Smooth_muscle','Vascular_SMC':'Smooth_muscle',
        'Pulmonary_venous_EC':'Venous_EC','Systemic_venous_EC':'Venous_EC',
        **{k:'T_cell' for k in ['CD4_T','CD8_T','Treg','GammaDelta_T']},
        **{k:'Fibroblast' for k in ['Alveolar_fibroblast','Adventitial_fibroblast','Peribronchial_fibroblast','Myofibroblast']}}
BROAD=set(FAMILY.values())|{'Blood_EC'}
# Validation markers are kept out of classifiers, including alias feature unions.
HOLD={
'AT1':'Ager Aqp5','AT2':'Sftpc Abca3','Club':'Scgb1a1 Cyp2f2','Ciliated':'Foxj1 Tmem212',
'Goblet':'Muc5b Agr2','Basal':'Krt5 Trp63','PNEC':'Chga Ascl1','Tuft':'Trpm5 Pou2f3',
'Ionocyte':'Foxi1 Cftr','aCap':'Car4 Ednrb','gCap':'Gpihbp1 Aplnr','Arterial_EC':'Gja5 Efnb2',
'Venous_EC':'Slc6a2 Nr2f2','Lymphatic_EC':'Prox1 Flt4','Pericyte':'Rgs5 Higd1b',
'Alveolar_fibroblast':'Npnt Col13a1','Adventitial_fibroblast':'Pi16 Col14a1','Peribronchial_fibroblast':'Hhip Aspn',
'Mesothelial':'Msln Upk3b','Smooth_muscle':'Acta2 Myh11','Myofibroblast':'Postn Cthrc1',
'AM':'Marco Plet1','IM':'C1qa C1qb','B_cell':'Cd79a Ms4a1','T_cell':'Cd3d Cd3e','CD4_T':'Cd4 Il7r','CD8_T':'Cd8a Cd8b1',
'NK_cell':'Ncr1 Klrb1c','Plasma_cell':'Mzb1 Jchain','Mast_cell':'Kit Cpa3','Neutrophil':'Retnlg Csf3r',
'Basophil':'Mcpt8 Cd200r3','Eosinophil':'Epx Prg2','Classical_monocyte':'Ly6c2 Ccr2','Nonclassical_monocyte':'Nr4a1 Treml4',
'cDC1':'Xcr1 Clec9a','cDC2':'Cd209a Clec10a','pDC':'Siglech Tcf4','Treg':'Foxp3 Il2ra',
'GammaDelta_T':'Trdc Trgc1','ILC':'Il7r Rora','Vascular_SMC':'Cnn1 Myh11','Airway_SMC':'Actg2 Tagln',
'Macrophage':'Fcgr1 Adgre1','Monocyte':'Csf1r Ly6c2','Dendritic_cell':'Flt3 Zbtb46','Fibroblast':'Dcn Pdgfra',
'Secretory':'Scgb1a1 Muc5b','Blood_EC':'Cdh5 Pecam1','Pulmonary_venous_EC':'Slc6a2 Prss23','Systemic_venous_EC':'Col15a1 Vwa1',
'NKT_like':'Cd3d Nkg7'}
EXCLUDED=set(' '.join(HOLD.values()).split())
ALIASES={
'gCap':'CAP1 General_capillary_EC general capillary','aCap':'CAP2 Aerocyte_capillary_EC aerocyte',
'AT1':'AEC1 ATI alveolar type 1','AT2':'AEC2 ATII alveolar type 2','Club':'Clara',
'PNEC':'pulmonary neuroendocrine','AM':'Alveolar_macrophage','IM':'Interstitial_macrophage',
'Airway_SMC':'ASMC Airway_smooth_muscle','Vascular_SMC':'VSMC Vascular_smooth_muscle',
'Tuft':'Brush','Lymphatic_EC':'LEC Lymphatic','GammaDelta_T':'γδ T','B_cell':'B lymphocyte','T_cell':'T lymphocyte'}
MODELS={'Healthy_aging':'稳态与衰老','Adult_atlas':'成年肺及气道综合图谱','Development':'肺发育',
        'Cigarette_smoke':'香烟烟雾暴露','Smoking_cessation':'停止烟雾暴露','Bleomycin':'博来霉素损伤',
        'Elastase':'弹性蛋白酶肺气肿','Tracheal_homeostasis':'气管稳态与示踪','Polidocanol':'聚多卡醇气道损伤',
        'Influenza':'流感及修复','Endothelial_ablation':'靶向内皮消融'}
# Missing or ambiguous coarse source labels are deliberately not forced to a fine identity.
CROSS={}
def link(anchors):
    for target,series in anchors.items():
        assert target in PARENT or target in CLASSES or target in ['Other','Unresolved']
        for lab in series.split('|'):
            if lab in CROSS and CROSS[lab]!=target:raise ValueError(lab)
            CROSS[lab]=target
for k in PARENT: CROSS[k]=k
link({
'AT1':'Type1_pneumocytes|AT1 cells|AT1 (1)|Alveolar type 1 cell',
'AT2':'Type_2_pneumocytes|AT2 cells|AT2 activated|Activated AT2 cells|Alveolar type 2 cell|'+'|'.join('AT2 (%d)'%k for k in range(1,7)),
'Club':'Club_cells|Club cells|Club activated|Club (1)|Other Activated Club Cells (1)|MHC-II+ Club|Non-Nasal Club|Nasal Club|Club (hillock-associated)',
'Goblet':'Goblet_cells|Goblet cells|Goblet (1)|Goblet.1|Goblet.2|Goblet.progenitor',
'Ciliated':'Ciliated_cells|Ciliated cells|Ciliated activated|Ciliated cell subset|Ciliated (1)|Ciliated cell|Pre-ciliated|Deuterosomal cell|Ciliated-1|Ciliated-2',
'Basal':'Basal cell|Cycling Basal (homeostasis)|Cycling Basal (regeneration)|Krt5|Suprabasal|SMG Basal Duct|'+'|'.join(f'Basal-{k}' for k in range(1,8)),
'PNEC':'Neuroendocrine|Pulmonary neuroendocrine cell',
'Tuft':'Brush|Tuft.1|Tuft.2|Tuft.progenitor','Ionocyte':'Ionocytes|Ionocyte-like',
'Secretory':'Secretory cell|Secretory 1|SMG serous|Serous-1|Serous-2|RAS|RAS-like',
'Epithelial':'Krt8+ ADI|Krt8 ADI|AT1/AT2|Sox9+/Id2+ epithelial cell|AT1_AT2|Alveolar_transitional|Club to ciliated|Krt4/13+|Proliferating',
'Blood_EC':'vascular_endothelial_cells|Vcam1+_endothelial_cells|Capillary_endothelial_cells|VECs|Vcam1+ VECs|CECs',
'Endothelial':'Endothelial|Endothelial progenitor cell',
'gCap':'EC_capillary_B|CAP1|Capillary 1 cell|CAP1a|CAP1b','aCap':'EC_capillary_A|CAP2|Capillary 2 cell',
'Arterial_EC':'EC_arterial|Arterial_endothelium|Arterial endothelial cell|AEC-1|AEC-2',
'Venous_EC':'EC_venous|Venous_endothelium|Venous endothelial cell|VEC-1|VEC-2',
'Systemic_venous_EC':'SVEC-1|SVEC-2','Lymphatic_EC':'LECs|LEC|lymphatic_endothelial_cells|EC_lymphatic|Lymphatic_endothelium|Lymphatic endothelial cell',
'Alveolar_fibroblast':'Fibroblasts_alveolar|AF1|Alveolar fibroblast 1|Col13a1|Lipofibroblast|Lipofibroblasts',
'Adventitial_fibroblast':'Fibroblasts_adventitial|Col14a1','Peribronchial_fibroblast':'Fibroblasts_peribronchial',
'Stromal':'Proliferative mesenchymal progenitor cell|Mesprogenitors|PDGFrb|AF2|Fibromyocytes|Chondrocyte|eChrond',
'Fibroblast':'Interstitial_Fibroblast|Fibroblasts|Alveolar fibroblast 2|'+'|'.join('AF2'+k for k in 'abcdefg'),
'Myofibroblast':'Myofibroblasts|Secondary crest myofibroblast|SCMF-1|SCMF-2',
'Pericyte':'Pericyte-1|Pericyte-2|Pericyte-3',
'Mesothelial':'Mesothelial_cells|Methothelial|Mesothelial cells|Activated mesothelial cells|Mesothelium|Mesothelial cell',
'Airway_SMC':'Airway smooth muscle cell|ASMC-1|ASMC-2','Vascular_SMC':'Vascular smooth muscle cell|VSMC|VSMC-1','Smooth_muscle':'SMCs|SMC|Smooth_muscle_cells',
'B_cell':'B|B cell|B-lymphocytes|B_lymphocyte|B_cells|B memory|pre-B','Plasma_cell':'Plasma cells|Plasma_cells|Plasma cell',
'T_cell':'T|T cell|T-lymphocytes|T_lymphocyte|T cell subset|Themis+ T-lymphocytes|immature T',
'CD4_T':'Cd4+_T_cells|CD4+ T cell|CD4 T cell','CD8_T':'CD8+_T_cells|CD8+ T cell|CD8 T cell',
'GammaDelta_T':'Gamma-Delta_T_cells','Treg':'T regulatory cell|Treg-1|Treg-2',
'NK_cell':'NK|NK cells|Natural killer cell|Natural_Killer_cells|cytotoxic NK',
'Immune':'Lymphoid|ILC-NK|NK_T_cytotoxic','ILC':'Innate lymphoid cell',
'AM':'Alveolar_macrophage|Alveolar macrophage|A. macrophage (1)|AM (Bleo)|AM (PBS)|aMAC|AM-1|AM-2|AM-3|AM 1|AM 2|AM 3|CS AM 1|CS AM 2|CS AM 3|Mki67+ AM',
'IM':'Interstitial_macrophages|Interstitial macrophage|Cd163-/Cd11c+ IMs|Cd163+/Cd11c- IMs|iMAC|IM-1|IM-2|IM-3|CS IM',
'Macrophage':'Recruited macrophages|M2 macrophages|Resolution macrophages|Fn1+ macrophages|Fn1+_macrophage|M',
'Monocyte':'iMON|Inflammatory monocyte|Inflammatory Mo|Resident Mo|Monocyte-like cells|Inflammatory monocytes',
'Classical_monocyte':'cMON|cMono|classical_monocyte_(Ly6c2+)|Classical monocytes 1',
'Nonclassical_monocyte':'pMON|ncMono|non-classical_monocyte_(Ly6c2-)|Non-classical monocytes (Ly6c2-)|Non-classical Monocytes',
'cDC1':'Cd103+/Cd11b-_dendritic_cells|Cd103+ DCs|Classical DC subset 1|cDC1a|cDC1b|cDC1c|cDC1d',
'cDC2':'CD209+/Cd11b+_dendritic_cells|Classical DC subset 2|DC Cd209a+',
'Dendritic_cell':'DCs|DC (1)|Ccl17+ DCs|Ccl17+/Cd103-/Cd11b-_dendritic_cells|DC_mature|maDC|Mature DC subset|Migratory DC|maDC-1|maDC-2|maDC-3|Classical DC|DC Ccl22+|DC Mki67+',
'Neutrophil':'NG|Neutrophils|Neu-1|Neu-2|Neu-3','Eosinophil':'Eosinophils','Basophil':'Basophils','Mast_cell':'Mast|Mast cell',
'Other':'Megakaryocytes|Erythrocyte|red_blood_cells|Megakaryocyte/Platelet|Platelet-Meg|Schwann|Kupffer',
'Unresolved':'Mki67+ proliferating cells|Mki67+/Top2a+ proliferating cells|Mki67+_proliferating_cells|Cell_cycle|Mki67+ Proliferation|Proliferation (1)'})
EXCLUDE={'unassigned','excluded_qc','Multiplet','low_quality_cells','Low quality cells','','NA'}
TARGETS={'Krt8+ ADI':['AT2','AT1'],'Krt8 ADI':['AT2','AT1'],'Alveolar_transitional':['AT2','AT1'],
         'Club to ciliated':['Club','Ciliated'],'AT1/AT2':['AT2','AT1'],'AT1_AT2':['AT2','AT1'],
         'Krt4/13+':['Basal','Club'],'AT2 activated':['AT2'],'MHC-II+ Club':['Club']}
def parents(label):
    if label in TARGETS:return TARGETS[label]
    key=CROSS[label]
    return [key] if key in PARENT else []
def kind(label):
    if label in TARGETS and len(TARGETS[label])>1:return 'transition'
    if re.search(r'(?i)activat|cycling|proliferat|mki67|cell_cycle|inflam|recruited|resolution macroph|cs am|cs im|mhc-ii|bleo|deuterosomal|pre-ciliated|progenitor',label):
        return 'state'
    return 'subtype'


# Series aligned to cluster IDs, reviewed against reconstructed/*.markers.tsv. The descriptions
# are hypotheses about RNA, not substitutions for missing author annotations.
CANDIDATES={
'GSE128944':dict(zip(['L%02d'%n for n in range(19)],
'gCap Arterial_EC aCap Venous_EC Alveolar_fibroblast Ciliated AT1 Alveolar_fibroblast Stromal Lymphatic_EC AT2 Unresolved Immune Fibroblast gCap aCap Peribronchial_fibroblast Adventitial_fibroblast Mesothelial'.split(),strict=True)),
'GSE210341':dict(zip(['M%d'%n for n in range(11)],
'Alveolar_fibroblast Fibroblast Fibroblast Fibroblast Smooth_muscle Adventitial_fibroblast Peribronchial_fibroblast Stromal Stromal Pericyte Mesothelial'.split(),strict=True)),
'GSE262927_Tracing':dict(zip(['L%02d'%n for n in range(27)],
'gCap Endothelial T_cell AT2 Mesothelial Alveolar_fibroblast Adventitial_fibroblast gCap B_cell Immune Alveolar_fibroblast Macrophage Lymphatic_EC Endothelial Peribronchial_fibroblast Smooth_muscle AT1 aCap Pericyte Alveolar_fibroblast Venous_EC Arterial_EC Unresolved Basal Ciliated Neutrophil Unresolved'.split(),strict=True)),
'GSE211335':dict(zip(['EC '+str(n) for n in range(8)]+['Global '+str(n) for n in range(21) if n not in (0,8,11)],
'gCap Endothelial aCap gCap Venous_EC Arterial_EC Endothelial Endothelial B_cell T_cell Neutrophil Macrophage AM NK_cell Fibroblast Monocyte AT2 Dendritic_cell Epithelial Unresolved Pericyte Mesothelial AT1 Other Basophil Other'.split(),strict=True)),
'GSE303713':dict(zip(['L%02d'%n for n in range(21)],
'NK_cell Immune Dendritic_cell Macrophage Classical_monocyte T_cell NK_cell IM Nonclassical_monocyte Dendritic_cell Endothelial B_cell Dendritic_cell NK_cell Unresolved Basophil AM Unresolved AM Neutrophil Plasma_cell'.split(),strict=True)),
'GSE103354_PulseSeq':dict(zip(['L%02d'%n for n in range(19)],
'Epithelial Basal Epithelial Epithelial Basal Epithelial Basal Club Immune Basal Tuft Secretory Immune Club PNEC Ciliated Ciliated Ionocyte Epithelial'.split(),strict=True))
}
NAMES={'GSE210341':dict(zip(['M%d'%n for n in range(11)],'Alveolar-like|Fibrotic-like|Inflammatory-like|C4b+ fibroblast|Smooth muscle-like|Adventitial-like|Peribronchial-like|Stress-like|Cycling|Pericyte-like|Mesothelial-like'.split('|')))}
def verified_clusters(dataset,labels):
    """Bind local numbers only to the exact cell memberships reviewed for this version."""
    import hashlib,json
    registry=json.loads((ROOT/'reconstructed_membership.json').read_text())[dataset]
    match={z['sha256']:key for key,z in registry.items()}
    if labels.isna().any() or not labels.index.is_unique:raise ValueError(dataset+' invalid reconstruction IDs')
    order={}
    for key,idx in labels.groupby(labels).groups.items():
        fingerprint=hashlib.sha256(('\n'.join(sorted(idx))+'\n').encode()).hexdigest()
        if fingerprint not in match:
            raise ValueError(dataset+' changed cluster membership. Inspect markers and revise the candidate map for a distinct release.')
        order[key]=match[fingerprint]
    if len(order)!=len(match):raise ValueError(dataset+' incomplete reconstruction')
    if any(k!=v for k,v in order.items()):print(dataset,'reconciled exact cluster permutation:',order,flush=True)
    return labels.map(order)

def source_frame(root,dataset,branch):
    folder=root/'provenance'
    m=pd.read_csv(folder/f'{dataset}.cells.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
    if branch=='candidate':
        r=pd.read_csv(root/'reconstructed'/f'{dataset}.tsv.gz',sep='\t',index_col=0)
        if not r.index.is_unique or set(r.index)!=set(m.index):raise ValueError(dataset+' candidate ID mismatch')
        m['source_label']=verified_clusters(dataset,r.loc[m.index,'local_cluster'])
        m['evidence']='candidate'
    elif dataset in ('GSE303713','GSE103354_PulseSeq'):
        sub=pd.read_csv(folder/f'{dataset}.author.tsv.gz',sep='\t',index_col=0,keep_default_na=False)
        assert sub.index.is_unique and sub.index.isin(m.index).all()
        m.loc[sub.index,'source_label']=sub.source_label
        m.loc[sub.index,'evidence']='author_supplement'
    return m
def study_key(dataset):
    if dataset.startswith('LungMAP'):return dataset
    return dataset.split('_')[0]
def source_key(dataset,branch):
    return dataset if branch=='original' else dataset+'_candidate'
def parts(root):
    for f in sorted((root/'processed').glob('*.h5ad')):
        if '.tmp.' in f.name:continue
        if f.stem not in ('GSE128944','GSE211335','GSE210341','GSE262927_Tracing'):
            yield f.stem,'original'
        if f.stem in CANDIDATES:yield f.stem,'candidate'
def safe_slug(s):
    return re.sub('[^a-zA-Z0-9_]+','_',s).strip('_')
def def_table():
    d=pd.read_csv(ROOT/'definitions.tsv',sep='\t',keep_default_na=False)
    d['paper']=d.doi.map(lambda k:k if k.startswith('https://') else 'https://doi.org/'+k)
    d['data_url']=d.study.map(lambda k:'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+k if k.startswith('GSE') else
                      ('https://www.lungmap.net/dataset/?dataset_id=LMEX0000004397&view=downloads' if k.endswith('CellRef') else 'https://github.com/SalomonisLab/altanalyze3/tree/7eb69f0d3e370fa8a733da41729238e515120e25/altanalyze3/components/cellHarmony/flask/references/Mouse/Lung/Adult-Lung-Airway'))
    return d
