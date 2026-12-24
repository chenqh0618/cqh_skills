"""Compile tissue-resolved profiles, signed markers and traceable study-specific programs."""
from pathlib import Path
from collections import Counter,defaultdict
import hashlib, csv, json, argparse, re, gzip
import pandas as pd
import numpy as np
from sources import tab
from profiles import read_blocks
from taxonomy import PARENT,CLASSES,FAMILY,ALIASES,HOLD,kind
from identity_model import STAGES,BLOCK
from ref_store import protect_outputs,read,dump,digest
from paper_sets import signatures
MODELS={'Adult':'成人肺','Fetal':'胎肺发育','Pediatric':'出生后发育','Smoking':'吸烟','Cessation':'既往吸烟与停烟',
        'NonTumor':'癌旁与远癌','COPD':'慢阻肺','Emphysema':'肺气肿','IPF':'特发性肺纤维化','ILD':'其他间质性肺病',
        'COVID-19':'新冠肺组织','TB':'肺结核组织','BPD':'支气管肺发育不良','HIV':'HIV 相关肺组织','Control':'对照组织','LTRC':'COPD 混合供体'}
META=['dataset','study','stage','condition','site','assay','method','enrichment','donor_id','sample_id','library_id',
      'unit_type','sex','age','age_unit','tumor','smoking','smoking_original','pack_years','quit_months','quit_basis','severity','lung_function','role','cells']
def model_name(cond,stage):
    if cond=='HIV_positive':return 'HIV'
    if cond.startswith('BPD_'):return 'BPD'
    if cond=='COPD_mixed':return 'LTRC'
    if cond in ['COPD','Emphysema','NonTumor','COVID-19','IPF','BPD']:return cond
    if cond in ['ILD','PF_other','NSIP','cHP','Sarcoidosis','HP']:return 'ILD'
    if cond.startswith('TB'):return 'TB'
    if cond in ['Healthy','No_known_lung_disease']:return {'adult':'Adult','pediatric':'Pediatric','fetal':'Fetal'}.get(stage,'Control')
    return 'Control'

def data_key(r):
    s='|'.join(str(r[k]) for k in ['dataset','grade','stage','model','condition','name','assay','source'])
    return 'HLR1_'+hashlib.sha256(s.encode('utf8')).hexdigest()[:14]

def unit_summary(q,mu,det,ix):
    sub=q.iloc[ix]
    groups=sub.groupby('unit',sort=True).indices
    def avg(x):
        return np.stack([np.average(x[ix[j]],axis=0,weights=sub.cells.to_numpy('f4')[j]) for j in groups.values()])
    m=avg(mu);d=avg(det)
    return dict(mean=m.mean(0),freq=d.mean(0),var=m.var(0,ddof=1) if len(m)>1 else np.full(m.shape[1],np.nan,dtype='f4'),
                n=len(m),cells=int(sub.cells.sum()),units=list(groups),matrix=m)

class Compiler:
    def __init__(self,root,out,studies):
        self.root=root;self.out=out;self.studies=studies
        self.rows=[];self.support=[];self.markers=[];self.vector={}
        self.skipped=[];self.contrasts=[];self.panel=Counter()
    def add(self,r,meta=None,values=None,rank=None):
        r.setdefault('assay','paper')
        t=r['parents'][0]
        aliases=ALIASES.get(t,'').split('|') if t in ALIASES else []
        if t in FAMILY:aliases.append(FAMILY[t])
        r['aliases']=list(dict.fromkeys(aliases))
        r['accessions']=self.studies.get(r['study'],{}).get('accession','').split('|')
        r['id']=data_key(r)
        r['score_eligible']=bool(r['positive'] or r['negative'])
        if not r['score_eligible']:raise ValueError(r['name'])
        self.rows.append(r)
        if meta is not None:
            tabular=meta[META+[k for k in ('emphysema','fev1_fvc_pct','fev1_L','fev1_pct_predicted','birth_ga','age_range','pmi_hours','fev1_pct','fvc_pct','fev1_fvc','lesion_pathology','meta_donors','gold_mean','fev1_fvc_mean','dlco_pct_mean','fev1_pct_mean','pack_years_mean','postmenstrual_weeks','years_smoked','quit_year','quit_original','laa_pct','cohort_arm','steroids','condition_basis') if k in meta]].copy()
            tabular['id']=r['id'];tabular['arm']=tabular.condition
            tabular['time']=tabular.quit_months
            tabular['tissue']=tabular.site;tabular['blocks']=1
            tabular['source_units']=meta.unit;tabular['block']=meta.index
            self.support.append(tabular)
        if values is not None:self.vector[r['id']]=values
        for direction,k in [('+','positive'),('-','negative')]:
            self.panel.update(r[k])
            ranked=rank[direction] if rank else [(g,None) for g in r[k]]
            for j,(gene,stat) in enumerate(ranked):
                self.markers.append((r['id'],direction,j+1,gene,stat,int(gene in r[k]),r['evidence']))

    def dataset(self,ds):
        a,q=read_blocks(self.root,ds)
        # The grouping code uses physical block indices, not pandas row positions after filtering.
        q['offset']=np.arange(len(q))
        q=q[q.kept].copy()
        if not len(q):raise ValueError('no labels '+ds)
        mu=a.X.toarray()[q.offset];det=a.layers['fraction'].toarray()[q.offset]
        rawgenes=a.var_names
        g=np.asarray(rawgenes,dtype=str)
        valid=~rawgenes.str.match(BLOCK)&rawgenes.str.match('^[a-zA-Z0-9][a-zA-Z0-9.\\-]+$')
        valid=np.asarray(valid,dtype=bool)
        observed=np.asarray(mu.max(axis=0)>0) if ds in ['Banovich','Deprez','Reyfman','Misharin','Lafyatis','Wang','Madissoon2019','VieiraBraga','Travaglini','Delorey','Schiller2020','Schiller2021'] else np.ones(len(g),bool)
        totals={}
        groups=['stage','assay','condition','source_label']
        for key,ix in q.groupby(groups,sort=True).indices.items():
            h=unit_summary(q,mu,det,ix);h.update(ix=ix,l1=q.l1.iloc[ix[0]],l2=q.l2.iloc[ix[0]])
            totals[key]=h
        refs=defaultdict(list)
        for key,h in totals.items():
            if h['cells']>=3:
                refs[key[:3]+(h['l1'],)].append(key);refs[key[:3]].append(key)
        def ranked(delta,mask,cut=55):
            seen=np.flatnonzero(mask&valid&(delta>1e-6))
            pick=seen[np.argsort(-delta[seen],kind='stable')[:cut]]
            return [(g[j],float(delta[j])) for j in pick]
        for key,h in totals.items():
            stage,assay,cond,label=key;t=h['l2'];cls=h['l1']
            rest=[j for j in refs[key[:3]+(cls,)] if j!=key]
            broad=[j for j in refs[key[:3]] if j!=key]
            if not broad or h['cells']<3 or t not in PARENT:
                self.skipped.append((ds,stage,assay,cond,label,h['cells'],'unmapped_label' if t not in PARENT else 'insufficient_cells_or_comparator'))
                continue
            if not rest:rest=broad
            def mean(keys,k):return np.stack([totals[j][k] for j in keys]).mean(0)
            bg=.7*mean(rest,'mean')+.3*mean(broad,'mean')
            db=.7*mean(rest,'freq')+.3*mean(broad,'freq')
            delta=(h['mean']-bg)/np.sqrt(.04+bg+h['mean'])
            rank={'+':ranked(delta,h['freq']>.06),'-':ranked(-delta,db>.06,30)}
            if len(rank['+'])<2:
                self.skipped.append((ds,stage,assay,cond,label,h['cells'],'insufficient_specific_markers'))
                continue
            b=q.iloc[h['ix']];unit=b.unit_type.iloc[0];ann=b.annotation.iloc[0]
            grade={'consensus':'atlas','candidate':'candidate','metacell':'atlas','transferred':'atlas'}.get(ann,'author')
            model=model_name(cond,stage)
            k=b.kind.iloc[0]
            supported=h['n']>=2 and h['cells']>=20 and unit=='donor'
            issue=[]
            if unit!='donor':issue.append('非独立供体，仅描述')
            if unit=='meta_sample':issue.append('多人聚合值，临床均值不对应个体')
            if unit=='pool':issue.append('公开测序池缺乏逐供体疾病和肿瘤背景，不能按表型拆分')
            if h['n']<2:issue.append('仅一个来源单位')
            if h['cells']<20:issue.append('少于 20 个观测')
            if b.tumor.isin(['adjacent','distant','uninvolved']).any():issue.append('肿瘤手术的非肿瘤组织')
            if b.tumor.eq('distant_lesion').any():issue.append('含病灶远端取材，病理见样本表')
            if b.tumor.eq('cancer_history').any():issue.append('合并肿瘤背景的肺组织，取材距离未定')
            if b.role.eq('nested').any():issue.append('与原图谱有成员重叠')
            if ann=='author_subsample':issue.append('浏览版按供体和亚型抽样，不能据此估计比例')
            if b.tumor.isin(['mixed_surgical','surgical_unknown']).any():issue.append('手术肺组织，个体肿瘤背景未能完全拆分')
            if grade=='candidate':issue.append('本地冻结模型推断的候选，不能作独立注释验证')
            if stage=='unknown':issue.append('年龄阶段未核实')
            if 'condition_basis' in b and b.condition_basis.eq('inferred_control_from_complement').any():issue.append('病例匹配后按队列构成推定其余对照')
            if ds=='GSE227691':issue.append('样本页基因组版本矛盾，矩阵基因 ID 为人源，文库分区经条码核对')
            if ds=='GSE302339':issue.append('如有戒烟年份，尚不能换算为时长')
            if ds=='GSE304561':issue.append('按可识别的重复编号合并，仍可能存在复用')
            if ds=='GSE319646':issue.append('固定探针法，低深度样本剔除较多')
            if ds=='GSE222374':issue.append('EpCAM 富集样本')
            comparison='|'.join([ds,stage,assay,cond,t]) if k=='subtype' and stage!='unknown' and supported and grade!='candidate' else ''
            r=dict(dataset=ds,study=b.study.iloc[0],stage=stage,assay=assay,condition=cond,
                model=model,grade=grade,kind=k,name=label,original=label,parents=[t],cellclass=cls,
                positive=[v[0] for v in rank['+'][:30]],negative=[v[0] for v in rank['-'][:15]],
                evidence='unit_balanced_label_difference',annotation=ann,comparison=comparison,rankable=bool(comparison),
                unit_type=unit,blocks=h['n'],cells=h['cells'],donors=h['n'] if unit=='donor' else None,
                limit='。'.join(issue),has_profile=True,method='rank',source=ds+'.h5ad / source_label / '+label,
                detail='按来源单位等权的表达均值与同谱系和同组其它标签的差异。标签来源与本地计算的 marker 分别记录。')
            vec=(rawgenes,np.where(observed,h['mean'],np.nan),np.where(observed,h['freq'],np.nan) if unit!='meta_sample' else np.full(len(g),np.nan,'f4'),np.where(observed,h['var'],np.nan))
            self.add(r,b,vec,rank)
        # Candidate programs are donor contrasts, not author clusters. Avoid the compositional
        # confounding of combining subjects across studies, assays, stages or cancer context.
        def contrast(idx,mask1,mask0,tag,model):
            ix=np.asarray(idx)
            parts=[]
            for use in [mask1,mask0]:
                take=ix[use]
                if len(take)<3:return
                v=q.iloc[take]
                counts=v.groupby('unit').cells.transform('sum').to_numpy()
                take=take[counts>=15]
                if not len(take):return
                h=unit_summary(q,mu,det,take)
                if h['n']<3:return
                parts.append((h,take))
            (h,i),(j,u)=parts
            if set(h['units'])&set(j['units']):return
            delta=h['mean']-j['mean']
            sd=np.sqrt(.02+h['var']+j['var'])
            effect=delta/sd
            stable=(np.abs(delta)>.09)&(np.abs(effect)>.35)
            # No single donor can reverse the selected direction.
            for z,sign in [(h,-1),(j,1)]:
                extreme=np.where(delta>=0,(z['matrix']*sign).min(0),(z['matrix']*sign).max(0))
                leave=delta+(extreme-z['mean']*sign)/(z['n']-1)
                stable&=(leave*delta)>0
            pos=ranked(effect,stable&(h['freq']>.08),40);neg=ranked(-effect,stable&(j['freq']>.08),40)
            if min(len(pos),len(neg))<3:return
            b=q.iloc[np.r_[i,u]];v=b.iloc[0];t=v.l2;cls=v.l1
            r=dict(dataset=ds,study=v.study,stage=v.stage,assay=v.assay,condition=tag,model=model,grade='candidate',kind='program',
                name=v.source_label+' · '+tag,original=v.source_label,parents=[t],cellclass=cls,
                positive=[r[0] for r in pos[:20]],negative=[r[0] for r in neg[:20]],annotation='local_contrast',
                comparison='',rankable=False,blocks=h['n']+j['n'],cells=int(b.cells.sum()),donors=h['n']+j['n'],unit_type='donor',
                evidence='donor_contrast',has_profile=False,method='rank',source=ds+'.h5ad / '+v.source_label+' / '+tag,
                detail=f'比较两组供体 {h["n"]} 与 {j["n"]} 人。逐一留供体后方向不变的候选，未经显著性检验。',limit='横断面描述，年龄、性别、吸烟与疾病可能混杂。')
            self.add(r,b,None,{'+':pos,'-':neg})
            self.contrasts.append((r['id'],ds,v.source_label,tag,h['n'],j['n'],','.join(h['units']),','.join(j['units'])))
        for _,ix in q.groupby(['stage','assay','source_label','tumor'],sort=True).indices.items():
            s=q.iloc[ix]
            if s.stage.iloc[0] not in ('adult','unknown') or s.l2.iloc[0] not in PARENT or not s.unit_type.eq('donor').all():continue
            if s.role.isin(['nested','candidate']).any():continue
            for cond in s.condition.unique():
                sub=s.condition.eq(cond).to_numpy()
                for left,right in [('current','never'),('former','never'),('former','current')]:
                    if cond not in ['Healthy','NonTumor']:continue
                    contrast(ix,sub&s.smoking.eq(left).to_numpy(),sub&s.smoking.eq(right).to_numpy(),left+' vs '+right,
                             'Cessation' if left=='former' else 'Smoking')
            if ds=='GSE173896':
                months=pd.to_numeric(s.quit_months,errors='coerce')
                copd=s.condition.eq('COPD')
                former=s.smoking.eq('former')
                contrast(ix,(copd&months.ge(24)).to_numpy(),(copd&months.eq(2)).to_numpy(),
                    'COPD former 24–180 mo vs 2 mo','Cessation')
                contrast(ix,(copd&former).to_numpy(),(s.condition.eq('NonTumor')&former).to_numpy(),
                    'COPD vs NonTumor among former','COPD')
                continue
            for cond in ('COPD','IPF','COVID-19','Emphysema'):
                for control in ('Healthy','NonTumor'):
                    contrast(ix,s.condition.eq(cond).to_numpy(),s.condition.eq(control).to_numpy(),cond+' vs '+control,model_name(cond,'adult'))
        print('compiled',ds,len(totals),'labels, cumulative entries',len(self.rows),flush=True)

    def finish(self):
        out=self.out
        for r in signatures(self.root):self.add(r)
        if len({r['id'] for r in self.rows})!=len(self.rows):raise ValueError('duplicate entry')
        members=Counter(r['comparison'] for r in self.rows if r['comparison'])
        for r in self.rows:
            if members[r['comparison']]<2:r['rankable']=False;r['comparison']=''
        dump(out/'registry.json',self.rows)
        flat=pd.DataFrame([{k:('|'.join(v) if isinstance(v,list) else v) for k,v in r.items()} for r in self.rows])
        for k in ['blocks','cells','donors']:flat[k]=flat[k].astype('Int64')
        tab(flat,out/'registry.tsv.gz')
        tab(pd.concat(self.support,ignore_index=True),out/'support.tsv.gz')
        tab(pd.DataFrame(self.markers,columns=['id','direction','rank','gene','stat','used','evidence']),out/'markers.tsv.gz')
        tab(pd.DataFrame(self.skipped,columns=['dataset','stage','assay','condition','original','cells','reason']),out/'exclusions.tsv')
        tab(pd.DataFrame(self.contrasts,columns=['id','dataset','label','contrast','n_test','n_reference','test_units','reference_units']),out/'contrasts.tsv')
        dump(out/'models.json',MODELS)
        labels=[(PARENT[k],k,FAMILY.get(k,''),ALIASES.get(k,''),HOLD.get(k,'')) for k in PARENT]
        tab(pd.DataFrame(labels,columns=['l1','l2','family','alias','heldout']),out/'taxonomy.tsv')
        # Compact matrix prioritizes recurring signature genes; full profiles retain all measured symbols.
        mandatory=set(' '.join(HOLD.values()).split())
        for r in self.rows: mandatory.update(r['positive'][:3])
        available=set().union(*(set(v[0]) for v in {id(z[0]):z for z in self.vector.values()}.values()))
        keep=mandatory&available
        for t,n in sorted(self.panel.items(),key=lambda q:(-q[1],q[0])):
            if t in available:keep.add(t)
            if len(keep)>=5000:break
        genes=pd.Index(sorted(keep));ids=list(self.vector)
        fields={k:np.full((len(ids),len(genes)),np.nan,'f4') for k in ['means','detection','variance']}
        cache={}
        for j,(ix,v) in enumerate(self.vector.items()):
            if id(v[0]) not in cache:cache[id(v[0])]=v[0].get_indexer(genes)
            loc=cache[id(v[0])];ok=loc>=0
            for k,val in zip(fields,v[1:]):fields[k][j,ok]=val[loc[ok]]
        means=fields['means']
        z=means-np.nanmean(means,axis=1,keepdims=True)
        fields['standardized']=z/np.maximum(np.sqrt(np.nansum(z*z,axis=1,keepdims=True)),1e-8)
        np.savez_compressed(out/'centroids.npz',genes=np.asarray(genes,dtype=str),ids=np.array(ids),**fields)
        tab(pd.DataFrame(means.T,index=genes.rename('gene'),columns=ids),out/'centroids.tsv.gz',True)
        print('profiles',means.shape,'definitions',len(self.rows),'contrasts',len(self.contrasts),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('out',type=Path);p.add_argument('--datasets',nargs='+')
    args=p.parse_args();protect_outputs(args.out);args.out.mkdir(parents=True,exist_ok=True)
    sp=Path(__file__).resolve().parent.parent/'references'/'studies.tsv'
    with sp.open() as f:studies={r['study']:r for r in csv.DictReader(f,delimiter='\t')}
    comp=Compiler(args.root,args.out,studies)
    for ds in args.datasets or sorted(p.stem for p in (args.root/'sample_profiles').glob('*.h5ad')):comp.dataset(ds)
    comp.finish()
