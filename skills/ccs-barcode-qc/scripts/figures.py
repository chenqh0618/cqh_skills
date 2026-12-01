"""Offline scientific figures; all values come from the delivered tables."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib import font_manager
import numpy as np
import pandas as pd

from common import Profile
from events import CHANNELS, SIX, SUBS
from summarize import TARGETS, CALLS, get

C=['#14665e','#ba5734','#486b9c','#8d789d','#cbc4b3','#5e7380','#b28231','#363e46']
CLASS={'Epithelial':'上皮','Endothelial':'内皮','Immune':'免疫','Stromal':'基质'}
RULE={'current':'通过共识','depth3':'UMI ≥3 或 reads ≥3','reads10':'reads ≥10','variant1':'共识含突变'}


def set_style():
    font=font_manager.findfont(font_manager.FontProperties(family=['Noto Sans CJK SC','Noto Sans CJK JP']), fallback_to_default=False)
    plt.rcParams.update({'font.family':font_manager.FontProperties(fname=font).get_name(),
                         'font.size':10.2,'axes.titlesize':12,'axes.titleweight':'bold','axes.labelsize':10.2,
                         'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#bac2c1',
                         'text.color':'#203331','axes.labelcolor':'#203331','axes.unicode_minus':False,
                         'figure.facecolor':'white','savefig.facecolor':'white'})


def save(p,fig,name):
    fig.savefig(p.figures/(name+'.png'),dpi=160,bbox_inches='tight',pad_inches=.10)
    plt.close(fig)


def heat(fig,ax,values,x,y,title,unit='',limits=(None,None),cmap='viridis'):
    palette=plt.get_cmap(cmap).copy()
    palette.set_bad('#dedfdc')
    im=ax.imshow(np.asarray(values,dtype=float),aspect='auto',interpolation='nearest',cmap=palette,
                 vmin=limits[0],vmax=limits[1])
    ax.set_xticks(range(len(x)),x,rotation=55,ha='right',rotation_mode='anchor',fontsize=9)
    ax.set_yticks(range(len(y)),y,fontsize=9)
    ax.set_title(title,loc='left')
    cb=fig.colorbar(im,ax=ax,pad=.015,shrink=.80,aspect=22)
    cb.set_label(unit)
    return im


def seq_figures(p):
    q=get(p.tables/'library_qc.tsv').sort_values('library')
    hist=get(p.tables/'raw_histograms.tsv.gz',dtype={'bin':str})
    fig,axes=plt.subplots(1,3,figsize=(13.5,4),layout='constrained')
    for metric,ax,xlabel in zip(['length','passes','qv'],axes,['读长（bp，对数轴）','完整 passes（对数轴）','read QV（有限值，向下取整）']):
        for i,lib in enumerate(q.library):
            h=hist[(hist.library==lib)&(hist.metric==metric)&(hist.bin!='rq=1')].copy()
            h['x']=h.bin.astype(int)
            h=h.sort_values('x')
            if len(h):
                ax.step(h.x,h.reads.cumsum()/h.reads.sum()*100,where='post',lw=1.5,c=C[i%len(C)],label=lib)
        if metric!='qv': ax.set_xscale('symlog',linthresh=1)
        ax.set_xlabel(xlabel); ax.set_ylim(0,102); ax.grid(axis='y',alpha=.2)
    axes[0].set_ylabel('累计 reads（%）')
    axes[1].legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,-.24),frameon=False,fontsize=9)
    save(p,fig,'raw_distributions')
    fig,axes=plt.subplots(1,2,figsize=(12,4.3),layout='constrained')
    keys=['input_ccs_reads','mapped_primary_reads','alignment_retained_reads','sample_assigned_reads','whitelist_matched_reads']
    for i,r in enumerate(q.itertuples()):
        axes[0].plot(range(5),[getattr(r,k)/r.reads*100 for k in keys],'.-',ms=6,lw=1.3,c=C[i%8],label=r.library)
    axes[0].set_xticks(range(5),['原始','靶标比对','过滤通过','样本分配','细胞匹配'])
    axes[0].set_ylabel('占原始 CCS（%）'); axes[0].set_title('逐库保留率',loc='left')
    axes[0].legend(ncol=2,frameon=False,fontsize=8.4)
    vals=q[['reads_q20_fraction','reads_q30_fraction','bases_q20_fraction','bases_q30_fraction']].to_numpy()*100
    heat(fig,axes[1],vals,['reads Q20','reads Q30','碱基 Q20','碱基 Q30'],q.library,'质量达标比例','%',(0,100),'YlGnBu')
    for i,row in enumerate(vals):
        for j,v in enumerate(row):
            if np.isfinite(v): axes[1].text(j,i,f'{v:.1f}',ha='center',va='center',color='white' if v>65 else '#192522',fontsize=9)
    save(p,fig,'library_flow')
    sq=get(p.tables/'sample_target_qc.tsv')
    length=get(p.tables/'read_length_summary.tsv')
    fig,axes=plt.subplots(2,2,figsize=(13,6.5),layout='constrained')
    for ax,(name,title) in zip(axes.flat,[('cell_fraction_of_assigned','细胞匹配 / 样本分配（%）'),
                                          ('singleton_fraction','单 read UMI / 全部 UMI（%）'),
                                          ('reads_per_umi','平均 reads / UMI'),('p50_bp','原始读长中位数（bp）')]):
        if name=='p50_bp':
            for i,(scope,z) in enumerate(length.groupby('scope')):
                for j,(target,x) in enumerate(z.groupby('target')):
                    x=x.sort_values('sample')
                    ax.plot(x['sample'],x[name],marker=['o','x'][j],ls='none',c=C[2*i+j],label=target+' · '+scope,ms=4)
            ax.legend(ncol=2,fontsize=7.8,frameon=False)
        else:
            for i,target in enumerate(TARGETS):
                x=sq[sq.target==target].sort_values('sample')
                ax.plot(x['sample'],x[name]*(100 if 'fraction' in name else 1),marker=['o','x'][i],ls='none',c=C[i],label=target)
            ax.legend(fontsize=9,frameon=False)
        ax.set_title(title,loc='left'); ax.tick_params(axis='x',labelrotation=60,labelsize=8); ax.grid(axis='y',alpha=.18)
    save(p,fig,'sample_recovery')
    fig,ax=plt.subplots(figsize=(11.5,3.4),layout='constrained')
    for i,target in enumerate(TARGETS):
        z=sq[sq.target==target].sort_values('sample')
        ax.scatter(z['sample'],100*z.max_umi_fraction,c=C[i],marker=['o','x'][i],label=target,s=30)
    ax.set_yscale('log'); ax.set_ylabel('最大单 UMI 组占匹配 reads（%）')
    ax.grid(axis='y',alpha=.2); ax.tick_params(axis='x',labelrotation=55,labelsize=9)
    ax.legend(frameon=False)
    save(p,fig,'umi_concentration')


def cells(p,t,d):
    fig,axes=plt.subplots(1,2,figsize=(11.5,3.6),layout='constrained')
    colors=['#bcbeb8',C[0],C[1],'#475a89']
    for ax,cohort in zip(axes,['whitelist','annotated']):
        part=d[(d.grouping=='all')&(d.cohort==cohort)&(d.level=='overall')].set_index('rule').loc[list(RULE)]
        left=np.zeros(len(part))
        for k,col,name in zip(CALLS,colors,['均未通过','仅 HMF9','仅 HMF10','双靶标']):
            val=part['frac_'+k]*100
            ax.barh(list(RULE.values()),val,left=left,color=col,label=name,height=.64)
            left+=val.to_numpy()
        ax.invert_yaxis(); ax.set_xlim(0,100); ax.set_xlabel('占本总体细胞（%）')
        ax.set_title('白名单细胞' if cohort=='whitelist' else '已注释细胞',loc='left')
    axes[1].legend(ncol=4,loc='upper right',bbox_to_anchor=(1,-.24),fontsize=8,frameon=False)
    save(p,fig,'consensus_rules')
    sub=t[(t.grouping=='sample')&(t.level=='celltype')].copy()
    sub['label']=sub.cellclass.map(lambda v: CLASS.get(v,v))+' · '+sub.celltype
    for metric,title,unit,scale,limit in [('pass_fraction','共识检出率','注释细胞 %',100,(0,100)),
                                            ('events_per_pass','突变负担','事件 / 通过细胞',1,(0,None)),
                                            ('lineage_share','lineage 类事件占比','全部事件 %',100,(0,100))]:
        fig,axes=plt.subplots(1,2,figsize=(16,9.6),layout='constrained')
        lim=(0, sub[metric].max()*scale) if limit[1] is None else limit
        for ax,target in zip(axes,TARGETS):
            m=sub[sub.target==target].pivot(index='label',columns='sample',values=metric)*scale
            heat(fig,ax,m,m.columns,m.index,target+' · '+title,unit,lim,'YlGnBu')
        save(p,fig,'types_'+metric)
    q=get(p.tables/'cell_target_qc.tsv.gz',usecols=['target','status','covered_fraction'])
    fig,ax=plt.subplots(figsize=(9.5,3),layout='constrained')
    for i,target in enumerate(TARGETS):
        x=q[(q.target==target)&(q.status=='pass')].covered_fraction.sort_values().to_numpy()
        if len(x): ax.plot(x*100,100*np.arange(1,len(x)+1)/len(x),c=C[i],label=target)
    ax.set_xlabel('每个通过共识细胞的有效区间覆盖（%）'); ax.set_ylabel('累计通过细胞（%）')
    ax.legend(frameon=False); ax.grid(alpha=.2)
    save(p,fig,'coverage')


def contrasts(p,t):
    animal=get(p.tables/'animal_metrics.tsv.gz')
    comp=get(p.tables/'treatment_effects.tsv.gz')
    months=sorted(animal.time.unique(),key=lambda x:int(x.rstrip('M')))
    control,case=p.cfg['groups']
    fig,axes=plt.subplots(2,2,figsize=(12,6.5),layout='constrained')
    for row,(metric,label) in enumerate([('pass_fraction','白名单细胞共识检出率（%）'),('events_per_pass','每个通过细胞的接受事件数')]):
        for ax,target in zip(axes[row],TARGETS):
            x=animal[(animal.cohort=='whitelist')&(animal.target==target)&(animal.metric==metric)]
            y=comp[(comp.cohort=='whitelist')&(comp.target==target)&(comp.metric==metric)].set_index('time')
            for i,grp in enumerate([control,case]):
                for j,month in enumerate(months):
                    values=x[(x.condition==grp)&(x.time==month)].value.dropna().to_numpy()
                    if not len(values): continue
                    mid=j+(i-.5)*.28
                    ax.vlines(mid,min(values),max(values),lw=1,color=C[i])
                    ax.scatter(mid+np.linspace(-.045,.045,len(values)),values,s=27,c=C[i],label=grp if j==0 else None)
                    ax.hlines(values.mean(),mid-.09,mid+.09,lw=2,color=C[i])
            ax.set_title(target+' · '+label,loc='left',fontsize=11)
            ax.set_xticks(range(len(months)),[m+'\nΔ '+format(y.at[m,'difference'],'+.1f') for m in months])
            ax.grid(axis='y',alpha=.2); ax.legend(frameon=False,ncol=2,fontsize=8)
    save(p,fig,'animal_effects')
    x=comp[(comp.level=='celltype') & (comp.metric=='events_per_pass')].copy()
    x['label']=x.cellclass.map(lambda v: CLASS.get(v,v))+' · '+x.celltype
    span=x.difference.abs().max()
    fig,axes=plt.subplots(1,2,figsize=(11.8,9.3),layout='constrained')
    for ax,target in zip(axes,TARGETS):
        m=x[x.target==target].pivot(index='label',columns='time',values='difference').reindex(columns=months)
        heat(fig,ax,m,months,m.index,target+' · 同期组均值差','事件 / 通过细胞',(-span,span),'RdBu_r')
    save(p,fig,'types_treatment')


def mutations(p,t):
    a=t[(t.cohort=='whitelist')&(t.grouping=='all')].set_index('target')
    fig,axes=plt.subplots(1,3,figsize=(13.3,3.5),layout='constrained',gridspec_kw={'width_ratios':[1.7,1,.85]})
    for ax,keys,cols,ttl in [(axes[0],SUBS,SUBS,'参考方向 · 12 类 SNV'),(axes[1],SIX,['fold_'+v for v in SIX],'互补折叠 · 6 类 SNV'),
                             (axes[2],['SNV','INS','DEL'],['SNV','INS','DEL'],'全部接受事件')]:
        for i,tar in enumerate(TARGETS):
            vals=a.loc[tar,cols].to_numpy(dtype=float)
            ax.bar(np.arange(len(keys))+(i-.5)*.38,vals/vals.sum()*100 if vals.sum() else vals,
                   width=.38,color=C[i],label=tar)
        ax.set_xticks(range(len(keys)),keys,rotation=50,ha='right'); ax.set_title(ttl,loc='left')
        ax.set_ylabel('事件占比（%）'); ax.legend(frameon=False,fontsize=8)
    save(p,fig,'spectrum')
    x=get(p.tables/'sbs96.tsv.gz')
    x=x[x.channel!='boundary'].groupby(['target','channel'])[['events','opportunities']].sum().reset_index()
    fig,axes=plt.subplots(2,2,figsize=(13,5.8),layout='constrained')
    x['event_percent']=x.events/x.groupby('target').events.transform('sum')*100
    x['rate']=x.events/x.opportunities.replace(0,np.nan)*1e6
    for i,(k,unit) in enumerate([('event_percent','事件 %'),('rate','事件 / 百万机会')]):
        for ax,tar in zip(axes[i],TARGETS):
            ar=x[x.target==tar].set_index('channel').reindex(CHANNELS)[k].to_numpy().reshape(6,16)
            heat(fig,ax,ar,[a+'·'+b for a in 'ACGT' for b in 'ACGT'],SIX,tar+' · SBS96',unit,(0,x[k].max()),'YlGnBu')
    save(p,fig,'sbs96')
    sites=get(p.tables/'sites.tsv.gz').groupby(['target','pos'],as_index=False).sum(numeric_only=True)
    fig,axes=plt.subplots(3,2,figsize=(13.5,6.7),layout='constrained',sharex=True)
    for j,tar in enumerate(TARGETS):
        z=sites[sites.target==tar]
        for ax,values,label,col in [(axes[0,j],z.acgt_cells,'位点可评估细胞数',C[0]),(axes[1,j],z.SNV/z.acgt_cells.replace(0,np.nan)*100,'SNV 携带率（%）',C[1]),
                                    (axes[2,j],z.support_umis/(z.SNV+z.INS+z.DEL).replace(0,np.nan),'每事件平均支持 UMI',C[2])]:
            ax.plot(z.pos,values,lw=.8,c=col)
            ax.set_ylabel(label); ax.grid(axis='y',alpha=.18)
        axes[0,j].set_title(tar,loc='left'); axes[-1,j].set_xlabel('参考坐标（1-based）')
    save(p,fig,'positions')
    fig,axes=plt.subplots(1,3,figsize=(13,3.2),layout='constrained')
    for ax,table,col,count,group,title in [(axes[0],'indels','length_bp','events','type','INDEL 长度（bp）'),
                   (axes[1],'support','support_umis','events','type','接受事件的支持 UMI 数'),
                   (axes[2],'umi_depth','reads_per_umi','umi_groups','target','每 UMI 的 reads 数')]:
        z=get(p.tables/(table+'.tsv.gz')).groupby([group,col],as_index=False)[count].sum()
        for i,(label,h) in enumerate(z.groupby(group)):
            ax.plot(h[col],h[count],'.',ms=3.3,c=C[i],label=label)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel(title)
        ax.set_ylabel('UMI 组数' if table=='umi_depth' else '事件数'); ax.legend(frameon=False,fontsize=9)
    save(p,fig,'molecule_support')


def combos(p):
    x=get(p.tables/'signature_summary.tsv')
    fig,axes=plt.subplots(2,2,figsize=(13.5,6),layout='constrained',sharex=True)
    for i,subset in enumerate(['all_pass','full_reference']):
        for ax,target in zip(axes[i],TARGETS):
            h=x[(x.subset==subset)&(x.target==target)].sort_values('sample')
            left=np.zeros(len(h))
            for col,color,lab in [('zero_cells',C[4],'零事件'),('singleton_combinations',C[2],'组合仅见于一个细胞'),('cells_in_shared',C[0],'组合见于多个细胞')]:
                v=h[col].to_numpy()/h.pass_cells.replace(0,np.nan).to_numpy()*100
                ax.bar(h['sample'],v,bottom=left,width=.8,color=color,label=lab)
                left+=v
            ax.set_ylim(0,100); ax.set_title(target+(' · 全部通过' if i==0 else ' · 有效区间完整覆盖'),loc='left')
            ax.set_ylabel('该子集细胞（%）'); ax.tick_params(axis='x',labelrotation=65,labelsize=8)
    axes[0,0].legend(frameon=False,fontsize=8,ncol=3,loc='lower left',bbox_to_anchor=(0,1.15))
    save(p,fig,'shared_combinations')
    detail=get(p.tables/'signature_combinations.tsv.gz',usecols=['sample','target','signature_id','cells'])
    fig,axes=plt.subplots(1,2,figsize=(11.4,3.3),layout='constrained',sharey=True)
    for ax,tar in zip(axes,TARGETS):
        for sample,h in detail[(detail.target==tar)&(detail.signature_id!='zero')].groupby('sample'):
            freq=h.cells.sort_values(ascending=False).to_numpy()
            ax.plot(np.arange(1,len(freq)+1),freq,lw=.85,c=C[0],alpha=.38)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('样本内非空组合频次排名')
        ax.set_title(tar,loc='left')
    axes[0].set_ylabel('携带该组合的细胞数')
    save(p,fig,'signature_ranks')


def run(p):
    set_style()
    t=get(p.tables/'target_strata.tsv.gz')
    d=get(p.tables/'dual_detection.tsv.gz')
    seq_figures(p); cells(p,t,d); contrasts(p,t); mutations(p,t); combos(p)


if __name__=='__main__':
    run(Profile(sys.argv[1]))
