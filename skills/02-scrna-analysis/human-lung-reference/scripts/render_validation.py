"""Vector summary of public checks. The PDF contains no private query data."""
from pathlib import Path
import argparse,os
import pandas as pd
import numpy as np
from ref_store import protect_outputs

def render(pack,path):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import Rectangle
    from matplotlib.font_manager import FontProperties,findfont
    from matplotlib.colors import LinearSegmentedColormap
    protect_outputs(path)
    path.parent.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update({'pdf.fonttype':42,'font.size':11})
    font=Path(os.environ.get('HLR_CJK_FONT','/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'))
    if not font.is_file():font=Path(findfont('Noto Sans CJK SC',fallback_to_default=False))
    fallback=Path('/usr/share/fonts/truetype/droid/DroidSansFallbackFull.ttf')
    prop=(FontProperties(family=['DejaVu Sans',FontProperties(fname=fallback).get_name()])
          if fallback.is_file() and not os.environ.get('HLR_CJK_FONT') else FontProperties(fname=font))
    ink='#103c3b';teal='#087a70';burn='#ae5115';grey='#4b6467';wash='#f2f7f6'
    def tb(name):return pd.read_table(pack/(name+'.tsv'),keep_default_na=True)
    def word(x,y,s,size=11,c=ink,ha='left',bold=False):
        return fig.text(x,y,s,ha=ha,va='center',color=c,fontproperties=prop.copy(),fontsize=size,
                        fontweight='bold' if bold else 'normal')
    def box(x,y,w,h,color):
        fig.add_artist(Rectangle((x,y),w,h,fc=color,lw=0,transform=fig.transFigure,zorder=-2))
    def page(title,sub,i):
        nonlocal fig
        fig=plt.figure(figsize=(12.5,8.35))
        box(0,.988,1,.012,teal)
        word(.047,.932,title,21,ink,bold=True)
        word(.047,.882,sub,12,grey)
        word(.95,.933,'人肺组织单细胞参考  /  v1.0',11,teal,'right')
        box(.045,.076,.91,.0018,'#cedddb')
        word(.047,.043,'公开队列复核   ·   同一供体的多肺叶或技术重复不增加供体数',10,grey)
        word(.95,.043,f'{i}   /   3',10,grey,'right')
    fig=None
    ext=tb('external_summary');exlab=tb('external_labels');extra=tb('secondary_labels')
    cases=[('GSE136831','成人供肺'),('GSE178360','成人远端气道'),('BPD','婴儿对照'),('Newborn','一日龄新生儿'),('GSE264407','胎肺')]
    rows=ext[ext.unit=='Overall'].set_index(['dataset','level'])
    with PdfPages(path,metadata={'Title':'人肺组织单细胞参考 v1.0 公开验证','Creator':'human-lung-reference','CreationDate':None}) as pdf:
        page('同一套标签在不同阶段的适用范围','L1 为四大谱系，L2 为达到主要证据标准的细分身份。各队列按相应阶段的冻结模型分别测试。',1)
        for k,level in enumerate(['l1','l2']):
            yy=.823-k*.322
            word(.047,yy,'L1   大谱系' if k==0 else 'L2   细分身份',14,teal,bold=True)
            for j,label in enumerate(['可比范围','已判定一致率','召回率']):
                word(.445+j*.177,yy,label,11,teal)
            word(.392,yy,'可比 / 全部',11,teal,'right')
            for i,(ds,title) in enumerate(cases):
                y=yy-.057-i*.051
                row=rows.loc[(ds,level)]
                if i%2==0:box(.044,y-.023,.912,.046,wash)
                word(.052,y,title,11)
                word(.188,y,ds,10,grey)
                word(.393,y,f'{int(row.comparable):,} / {int(row.total):,}',10.5,ink,'right')
                for j,val in enumerate([row.comparable/row.total,row.precision,row.recall]):
                    x=.445+j*.177
                    cc=teal if val>=.6 else burn
                    box(x,y-.005,.092,.01,'#dae6e4');box(x,y-.005,val*.092,.01,cc)
                    word(x+.102,y,'>99.9%' if .9995<val<1 else f'{val:.1%}',10.6,cc)
        word(.05,.178,'可比范围为原标签可对照的观测比例。已判定一致率以可比且通过拒识阈值者为分母，召回率以全部可比观测为分母。',11,grey)
        word(.05,.13,'婴儿对照与一日龄新生儿结果差异明显。胎肺细分标签仅覆盖部分原始分群，芽尖和早期气道祖细胞常被拒识。',11.5,burn)
        pdf.savefig(fig);plt.close(fig)

        page('成人肺的细分身份需要逐类核对','方格内为对应作者标签的召回百分比。括号为作者标注的可比观测数。空格表示没有该类直接对照。',2)
        diagnoses=[('GSE136831','对照','供肺'),('GSE178360','远端气道','成人'),('GSE136831','COPD','COPD'),('GSE136831','IPF','IPF'),
                   ('Rustam_preT','COPD','COPD'),('GSE171524','COVID-19','尸检单核')]
        shortlist=['AT1','AT2','Basal','Club','Ciliated','TRB_secretory','Arterial_EC','Venous_EC',
                   'Adventitial_fibroblast','Myofibroblast','Smooth_muscle','AM','Classical_monocyte','T_cell','NK']
        labels=['AT1','AT2','基底细胞','Club','纤毛细胞','TRB 分泌群','动脉内皮','静脉内皮','外膜成纤维','肌成纤维','平滑肌','肺泡巨噬','经典单核','T 细胞','NK']
        cmap=LinearSegmentedColormap.from_list('tissue',['#fbe3c6','#edf2eb','#72b8ad','#075950'])
        left=.191;width=.126
        for i,lab in enumerate(labels):word(left-.017,.747-.041*i,lab,10.5,ink,'right')
        for j,(ds,cond,title) in enumerate(diagnoses):
            if j<2:d=exlab.query("dataset == @ds and level == 'l2'")
            else:d=extra.query("dataset == @ds and condition == @cond and level == 'l2'")
            x=left+j*width
            word(x+width/2,.827,ds,10.5,grey,'center')
            word(x+width/2,.792,cond if j<2 else title,11,ink,'center')
            for i,t in enumerate(shortlist):
                y=.747-.041*i;q=d[(d.label==t)&(d.actual>0)]
                if not len(q):box(x+.002,y-.019,width-.004,.038,'#f5f7f7');continue
                n=int(q.actual.sum());r=q.correct.sum()/n
                box(x+.002,y-.019,width-.004,.038,cmap(r))
                word(x+.5*width,y,f'{100*r:.0f}  ({n:,})',10.3,'white' if r>.78 else ink,'center')
        word(.05,.123,'前两列为留出的外部队列。疾病列为补充核查，不能与健康对照或不同平台直接合并。小样本和作者词表差异会影响单格结果。',10.7,grey)
        pdf.savefig(fig);plt.close(fig)

        page('吸烟程序的方向能否在其他队列重现','每项比较按同一来源、类型和分组汇总到供体。两组均至少有 3 人，每人至少有 15 个该类观测。',3)
        direct=tb('smoking_transfer');more=tb('smoking_projected')
        groups=[('Banovich  ·  供肺，共识标签',direct),('GSE302339  ·  非 COPD，模型标签',
          more[(more.setting=='all_features')&more.cohort_arm.eq('patients with no history of COPD')]),
          ('GSE302339  ·  非肺气肿型 COPD，模型标签',more[(more.setting=='all_features')&more.cohort_arm.eq('patients with nonemphysematous COPD')])]
        for j,val in enumerate(['当前 vs 从未','既往 vs 当前','既往 vs 从未']):word(.425+.178*j,.797,val,12,teal)
        for i,(lab,data) in enumerate(groups):
            y=.713-.125*i
            box(.045,y-.052,.909,.105,wash if i%2==0 else '#fbfcfa')
            word(.054,y,lab,11.4)
            for j,cmp in enumerate(['current vs never','former vs current','former vs never']):
                s=data[data.signature.str.endswith(' · '+cmp)];n=len(s);x=.425+.178*j
                if not n:word(x,y,'不可评估',10.7,grey);continue
                pos=int((s.delta>0).sum());robust=int(s.positive_all_folds.sum())
                word(x,y+.018,f'同向 {pos} / {n}',12,ink)
                word(x,y-.019,f'留一仍同向 {robust} / {n}',10,teal)
        word(.05,.333,'“同向”指按已发表方向计算的签名均值差大于零。“留一仍同向”要求分别删去任一供体后方向不变。',11,grey)
        word(.05,.284,'分母为该来源能检验的签名数。不同来源的条目覆盖不同，模型推断身份有额外不确定性。',11,grey)
        box(.048,.137,.004,.103,burn)
        word(.069,.218,'明确停烟时长来自 GSE173896 的 13 名手术供体。只有戒烟年份时无法换算月数。',12,burn)
        word(.069,.169,'这些检验不能证明停烟带来的恢复、持续效应或因果关系。',12,burn)
        pdf.savefig(fig);plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pack',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();render(a.pack,a.out)
