"""Human identities and source-specific terminology. Only exact, curated relations are used."""
import re
from pathlib import Path
import csv
CLASSES=['Epithelial','Endothelial','Stromal','Immune']
TYPES={
'Epithelial': 'AT1 AT2 AT0 Transitional_alveolar Basal Suprabasal Club Secretory TRB_secretory Goblet Ciliated Deuterosomal PNEC Ionocyte Tuft Hillock SMG_serous SMG_mucous SMG_duct Aberrant_basaloid Epithelial_other Bud_tip Stalk Early_airway Late_tip Alveolar_progenitor',
'Endothelial':'aCap gCap Arterial_EC Venous_EC Systemic_EC Lymphatic_EC Capillary_EC Endothelial_other Immature_EC',
'Stromal':'Alveolar_fibroblast Adventitial_fibroblast Peribronchial_fibroblast Subpleural_fibroblast Fibroblast Myofibroblast Pericyte Smooth_muscle Mesothelial Chondrocyte Stromal_other Airway_SMC Vascular_SMC Early_mesenchyme',
'Immune':'AM IM MoMac Macrophage Classical_monocyte Nonclassical_monocyte Monocyte cDC1 cDC2 DC_migratory pDC DC Mast Neutrophil Eosinophil Basophil B_cell Plasma_cell T_cell CD4_T CD8_T NK ILC HSPC Immune_other',
}
PARENT={t:k for k,z in TYPES.items() for t in z.split()}
FAMILY={t:group for group,names in {
 'Macrophage':'AM IM MoMac','Monocyte':'Classical_monocyte Nonclassical_monocyte','DC':'cDC1 cDC2 pDC DC_migratory',
 'Fibroblast':'Alveolar_fibroblast Adventitial_fibroblast Peribronchial_fibroblast Subpleural_fibroblast',
 'T_cell':'CD4_T CD8_T','Smooth_muscle':'Airway_SMC Vascular_SMC',
 'Secretory':'Club TRB_secretory Goblet','Capillary_EC':'aCap gCap'}.items() for t in names.split()}
# Diagnostic genes withheld from all identity fits.
HOLD={'AT1':'AGER AQP5','AT2':'SFTPC ABCA3','Club':'SCGB1A1','TRB_secretory':'SCGB3A2','Basal':'KRT5 TP63',
 'Ciliated':'FOXJ1 PIFO','Goblet':'MUC5AC','PNEC':'ASCL1','Ionocyte':'FOXI1','aCap':'EDNRB HPGD',
 'gCap':'GPIHBP1 FCN3','Arterial_EC':'GJA5','Venous_EC':'ACKR1','Systemic_EC':'COL15A1','Lymphatic_EC':'PROX1',
 'Alveolar_fibroblast':'NPNT','Adventitial_fibroblast':'PI16','Pericyte':'RGS5','Smooth_muscle':'MYH11','Mesothelial':'MSLN',
 'AM':'FABP4 PPARG','IM':'FOLR2','Monocyte':'FCN1 VCAN','T_cell':'CD3D CD3E','NK':'GNLY','Mast':'TPSAB1',
 'B_cell':'MS4A1 CD79A','Plasma_cell':'MZB1','cDC1':'CLEC9A','cDC2':'CD1C','pDC':'CLEC4C','Neutrophil':'CSF3R'}
EXCLUDED=set(' '.join(HOLD.values()).split())
ALIASES={
 'AT1':'ATI|AEC1|alveolar type 1|肺泡一型','AT2':'ATII|AEC2|alveolar type 2|肺泡二型','TRB_secretory':'pre-TB secretory|terminal respiratory bronchiole secretory|细支气管分泌',
 'AM':'Alveolar macrophage|肺泡巨噬细胞','IM':'Interstitial macrophage|间质巨噬细胞','MoMac':'Monocyte-derived macrophage|单核来源巨噬细胞',
 'aCap':'Aerocyte|Aerocyte_capillary_EC','gCap':'General_capillary_EC|General capillary',
 'Club':'Clara|Club_secretory','DC':'Dendritic_cell','NK':'NK_cell','Mast':'Mast_cell','Transitional_alveolar':'PATS|ADI|DATP|过渡态',
 'Aberrant_basaloid':'aberrant basaloid|异常基底样'}
# Parent links are for retrieval; an author's state is not equated to a lineage.
BASE={}
def key(x):
    return re.sub(r'\s+',' ',x.strip().replace('_',' ')).casefold()
def define(parent,names):
    for name in names.split('|'):
        k=key(name)
        if k in BASE and BASE[k]!=parent:raise ValueError(name)
        BASE[k]=parent
for t in PARENT:define(t,t)
define('AT1','ATI|AT-1 cells|alveolar type 1 cells|Alveolar epithelial type 1 cells|AT1 cells|AEC1|AT1 epithelial cell')
define('AT2','ATII|AT-2 cells|alveolar type 2 cells|Alveolar epithelial type 2 cells|AT2 proliferating|AT2 cells|AEC2|AT2 epithelial cell')
define('AT0','AT1/AT2-like|AT2/Club-like')
define('Transitional_alveolar','KRT8+ PATS/ADI/DATPs|Transitional AT2|preAT-1 cells|pre AT-1 cells')
define('Basal','Basal cells|KRT5 Basal cells|Basal resting')
define('Suprabasal','Suprabasal cells')
define('Club','Club (non-nasal)|Club cells')
define('TRB_secretory','pre-TB secretory|TRB secretory cells')
define('Secretory','SCGB3A2+|SCGB3A2+ SCGB1A1+|MUC5B+|Secretory cells')
define('Ciliated','Multiciliated (non-nasal)|Ciliated cells|Multiciliated|Multiciliated cells')
define('Deuterosomal','Differentiating Ciliated cells|Differentiating Ciliated')
define('Goblet','Goblet (bronchial)|Goblet (subsegmental)|goblet cells|MUC5AC+ High')
define('PNEC','Neuroendocrine|pulmonary neuroendocrine cells|NE|Neuroendocrine cells')
define('Hillock','Hillock-like')
define('SMG_serous','SMG serous (bronchial)')
define('Epithelial_other','Epithelial|Proliferating epithelial|Proliferating Epithelial Cells|KRT5-/KRT17+')
define('aCap','EC aerocyte capillary|Capillary Aerocytes|Cap-A EC|Aerocyte')
define('gCap','EC general capillary|Cap-B EC|General capillary')
define('Capillary_EC','Capillary 1|Capillary 2|VE Capillary A|VE Capillary B')
define('Arterial_EC','EC arterial|VE Arterial|Artery EC|arteries|Art EC')
define('Venous_EC','EC venous pulmonary|veins|Vein EC|VE Venous')
define('Systemic_EC','EC venous systemic|bronchial vessel|Bro EC|VE Peribronchial')
define('Lymphatic_EC','Lymphatic EC differentiating|Lymphatic EC mature|Lymphatic EC proliferating|Lymphatics|Lym EC|Lymphatic|Lymphatic Endothelial Cells|Lymphatic ECs')
define('Endothelial_other','Endothelial|Endothelial cells|Stalk-like ECs|Tip-like ECs|EPCs|Tumor ECs')
define('Alveolar_fibroblast','Alveolar fibroblasts|Lipofibroblast')
define('Adventitial_fibroblast','Adventitial fibroblasts|AdvF (PI16+)|AdvF (SFRP2+)')
define('Subpleural_fibroblast','Subpleural fibroblasts')
define('Peribronchial_fibroblast','Peribronchial fibroblasts')
define('Fibroblast','Fibroblasts|matrix fibroblast 1|matrix fibroblast 2|HAS1 High Fibroblasts|PLIN2+ Fibroblasts|Inflammatory fibroblast 1|Inflammatory fibroblast 3|Proliferative fibroblast|COL13A1+ matrix FBs|COL14A1+ matrix FBs|FB-like cells')
define('Myofibroblast','Myofibroblasts')
define('Pericyte','Pericytes|Pericytes activated')
define('Smooth_muscle','Smooth Muscle Cells|SMC|SMCs|Smooth muscle FAM83D+|SM activated stress response')
define('Airway_SMC','airway smooth muscle')
define('Vascular_SMC','vascular smooth muscle')
define('Mesothelial','Mesothelium|Meso|Mesothelial cells')
define('Chondrocyte','chondrocytes')
define('Stromal_other','stromal cells|Pericytes/ Smooth Muscle|SMC+Fibroblasts|Transitional Lipo/Myo')
define('AM','Alveolar macrophages|Macrophage Alveolar|Alveolar Mph CCL3+|Alveolar Mph MT-positive|Alveolar Mph proliferating|AM activated|AM activated state|AM groundstate|Alveolar Mac')
define('IM','Interstitial Mph perivascular|Interstitial macrophages|F13A1 Macrophages')
define('MoMac','Monocyte-derived Mph|mo-Mac')
define('Macrophage','Macrophages|Pleural Mac|SPP1 Macrophages|Macrophage CD163hi MERTKhi|Macrophage LDB2hi OSMRhi YAP1hi|Macrophage PPARGhi CD5Lhi|Macrophage VCANhi FCN1hi|Macrophage metabolically active|Proliferating Macrophages')
define('Monocyte','Monocytes|Inflammatory monocytes CD14hiCD16hi')
define('Classical_monocyte','cMonocyte|Mono Class|Classical monocytes')
define('Nonclassical_monocyte','ncMonocyte|Mono NC|Non-classical monocytes')
define('DC','Dendritic cells|DC Langerhans|DC EREG|DC IGSF21|cDCs|CD163+CD14+ DCs|CD207+CD1a+ LCs')
define('cDC1','DC1|mDC1|CD141+ DCs')
define('cDC2','DC2|mDC2|CD1c+ DCs')
define('pDC','Plasmacytoid DCs|pDCs')
define('DC_migratory','Migratory DCs|DC Mature|Activated DCs')
define('T_cell','T|T cells|T cells proliferating|Proliferating T cells|CD8+/CD4+ Mixed Th')
define('CD4_T','CD4 T cells|T Regulatory|CD4+ T cells metabolically active|CD4+ Treg|CD4 M/E|CD4 Na|Natural CD4 T-cells|CD4+ Th|Exhausted Tfh|Naive CD4+ T|Treg')
define('CD8_T','CD8 T cells|T Cytotoxic|CD8+ T cells|CD8 M/E|CD8 Na|Natural CD8 T-cells|Memory/Effector CD8 T-cells|CD8 low T|Cytotoxic CD8+ T|Exhausted CD8+ T|Naive CD8+ T')
define('B_cell','B|B cells|Follicular B cells|GC B cells in the DZ|GrB-secreting B cells|MALT B cells')
define('Plasma_cell','Plasma cells|B Plasma|Plasmablasts|Plasma cells PRDM1/BLIMP hi|Plasma cells PRDM1/BLIMP int')
define('Mast','Mast cells|Mast cell')
define('NK','Natural killer cells|NK cells')
define('ILC','ILC A|ILC B')
define('HSPC','Hematopoietic stem cells')
define('Neutrophil','Neu|Neutrophils')
define('Immune_other','Proliferating immune|NK/NKT')
SPECIFIC={('Wang','Cap1'):'gCap',('Wang','Cap2'):'aCap'}
RECS=Path(__file__).resolve().parent.parent/'references'
if (RECS/'source_labels.tsv').exists():
    with (RECS/'source_labels.tsv').open(encoding='utf-8') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['parent'] not in PARENT and r['parent']!='unknown':raise ValueError(r)
            SPECIFIC[r['dataset'],r['label']]=r['parent']
def parent(ds,label):
    return SPECIFIC.get((ds,label),BASE.get(key(label),'unknown'))
def kind(t,label):
    if t in ('AT0','Transitional_alveolar','Aberrant_basaloid') or re.search(r'transition|KRT5-/KRT17',label,re.I):return 'transition'
    if re.search(r'prolif|activated|metabolically|MT-positive|CCL3\+|stress|MKI67|cycling|senesc|dividing|interferon',label,re.I):return 'state'
    return 'subtype'


define('AM','Alveolar Macrophage')
define('IM','Interstitial Macrophage')
define('DC','Dendritic cell')
define('B_cell','Activated B cells')
define('NK','NK cell')
define('MoMac','Monocyte-derived macrophages|Transitioning MDM')
define('CD4_T','CD4+ T cells|Tregs')
define('Immune_other','Cycling NK/T cells')
define('Epithelial_other','Airway mucous|Cycling epithelial|ECM-high epithelial|Basal/Club')
define('Club','Airway club')
define('Ciliated','Airway ciliated')
define('Goblet','Airway goblet')
define('Basal','Airway basal')
define('Tuft','Tuft-like')
define('Adventitial_fibroblast','Adventitial FB')
define('Alveolar_fibroblast','Alveolar FB')
define('Fibroblast','Matrix fibroblast|Distal fibroblast|Proximal fibroblast|Intermediate pathological FB|Pathological FB|Other FB|Mesothelial FB')
define('Stromal_other','Stromal cell')
define('Smooth_muscle','Smooth muscle cell')
define('Arterial_EC','Arterial endothelial cells')
define('Venous_EC','Pulmonary venous endothelial cells')
define('Systemic_EC','Systemic venous endothelial cells')
define('Endothelial_other','Endothelial cells (general)|Endothelial cells (other)|Inflamed endothelial cells')
define('Capillary_EC','Capillary endothelial cells')
define('AT1','AT1 epithelial')
define('AT2','AT2 epithelial')
