"""Render shareable overall plots and a stand-alone, offline animal/position explorer."""
from pathlib import Path
import html
import json

import matplotlib.pyplot as plt
import numpy as np

from common import read_json
from figures import save, set_style
from hotspot_tables import load_counts, animal_references


def menu(key,label,choices):
    opts=''.join('<option value="'+v+'">'+t+'</option>' for v,t in choices)
    return f'<label data-hs="{key}-wrap">{label}<select data-hs="{key}">{opts}</select></label>'


def data_table(field,columns):
    header=''.join(f'<th>{c}</th>' for c in columns)
    return f'<div class="scroll"><table><thead><tr>{header}</tr></thead><tbody data-hs="{field}"></tbody></table></div>'


def overview(p,refs,arrays):
    set_style()
    targets=sorted(refs,key=lambda k:int(k[3:]))
    fig,axes=plt.subplots(3,len(targets),figsize=(12,6.3),squeeze=False,sharex='col',sharey=True,layout='constrained')
    for k,target in enumerate(targets):
        n=len(refs[target]);x=np.arange(1,n+1)
        for l,(name,color) in enumerate(zip(['read','UMI','cell'],['#246692','#bf6226','#167468'])):
            ax=axes[l,k]
            a=arrays[target][:,l,0]
            den=a[:,0];valid=den>0
            summed=np.divide(a[:,1],den,where=valid,out=np.zeros_like(den,dtype=float)).sum(axis=0)
            frequency=np.divide(summed,valid.sum(axis=0),where=valid.any(axis=0),out=np.full(n,np.nan))
            ax.vlines(x,0,100*frequency,colors=color,lw=.65);ax.set_xlim(1,n);ax.set_ylim(0,103)
            ax.grid(axis='y',alpha=.2)
            if k==0:ax.set_ylabel(name+' 频率（%）')
            if l==0:ax.set_title(target,loc='left')
            if l==2:ax.set_xlabel('参考坐标（bp）')
    save(p,fig,'hotspots_overall')


def render(p):
    meta,refs,arrays,_,_=load_counts(p)
    audit=read_json(p.validation/'hotspots.json')
    overview(p,refs,arrays)
    top=[row for row in audit['leading_cell_sites'] if row['mutation']=='lineage']
    top.sort(key=lambda r:int(r['target'][3:]))
    initial=int(top[0]['pos']) if top else 1
    payload=dict(animals=meta.rename(columns={'treat':'condition','treat_time':'time'})[['sample','condition','time']].to_dict('records'),
                 references=refs,sample_references=animal_references(p,meta) if p.adapted else None,conditions=p.cfg['groups'],initial_position=initial,
                 counts={tar:np.stack([cube[:,0,0],cube[:,1,0],cube[:,2,0],cube[:,0,1],cube[:,1,1]],axis=1).tolist()
                         for tar,cube in arrays.items()})
    menus=''.join([menu('target','靶标',[]),menu('grouping','样本范围',[('overall','整体'),('sample','单只小鼠'),
                 ('condition','处理'),('time','时间'),('time_condition','同月两组并列')]),menu('slice','选择分组',[]),
                 menu('cohort','三层纳入对象',[('stage','各层有效数据'),('pass_cells','同一批通过细胞')]),
                 menu('mutation','突变口径',[('all','所有突变'),('lineage','仅 lineage')]),
                 menu('coordinate','INDEL 坐标',[('anchor','事件左锚点'),('affected','受影响碱基')]),
                 menu('weight','分组频率',[('mean','小鼠等权'),('pooled','单位池化')])])
    style="""<style>.hs-box select,.hs-box input,.hs-box button{font:inherit}.hs-box button{cursor:pointer;color:#105a54;background:#fff;border:1px solid #aabdb8;border-radius:4px;padding:2px 9px}.hs-box button:focus-visible,.hs-box select:focus-visible{outline:2px solid #15675b}.hs-box label{display:inline-flex}.hs-box [hidden]{display:none!important}.hs-controls{padding:9px 10px;background:#e8efeb;margin:10px 0}.hs-panels{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(385px,100%),1fr));gap:10px}.hs-panel{min-width:0;background:white;padding:9px;border:1px solid #d4ded8}.hs-panel h4{margin:0;font-size:16px}.hs-box canvas{width:100%;display:block}.hs-box table{background:white;width:100%;font-variant-numeric:tabular-nums}.hs-box .scroll{overflow-x:auto}.hs-box h4{margin:13px 0 5px}.hs-box [data-hs=pos]{width:85px}.hs-box button:hover{background:#e3f0eb}.hs-box .hs-tools{display:flex;align-items:center;flex-wrap:wrap;gap:5px;margin:10px 0}</style>"""
    numbers=audit['stage_totals']
    intro=f'<p>逐位点比较 {numbers["read"]:,} 条已匹配 reads、{numbers["umi"]:,} 个 UMI 组及 {numbers["cell"]:,} 个通过共识的细胞–靶标记录。沿每个靶标独立编号。默认展示每只小鼠先算频率、再对有覆盖小鼠等权平均的结果。</p>'
    ranges=sorted({(p.libs[lib]['target'].upper(),*p.analysis_interval(lib)) for lib in p.libs})
    intro+='<p>本次调用的有效区间（原参考坐标）为 '+ '，'.join(f'{t} {a}–{b}' for t,a,b in ranges)+'。区间外的频率显示为 NA。</p>'
    if p.adapted:
        intro+='<p>频率相对于各自的样本参考。相同坐标的参考组成随分组变化；lineage 按每只小鼠的新参考判断。总体均值和池化分母包含全部有覆盖的鼠或单位。</p>'
    examples=[]
    types=[('all','anchor',1,'所有突变 · 锚点'),('lineage','SNV',3,'仅 lineage')]
    for target in sorted(refs,key=lambda k:int(k[3:])):
        for mutation,coords,col,label in types:
            entry=next((r for r in audit['leading_cell_sites'] if r['target']==target and
                        r['mutation']==mutation and r['coordinate']==coords),None)
            if entry is None:
                continue
            j=int(entry['pos'])-1
            ratios=[]
            for layer in range(3):
                den=arrays[target][:,layer,0,0,j]
                num=arrays[target][:,layer,0,col,j]
                valid=den>0
                ratios.append(f'{(num[valid]/den[valid]).mean():.2%}' if valid.any() else 'NA')
            examples.append([target,label,f'{j+1} · {entry["ref"]}',*ratios,
                             f'{entry["mutant_units"]:,} / {entry["covered_units"]:,}',
                             f'{entry["mutant_mice"]} / {entry["covered_mice"]}'])
    heads=['靶标','口径','位置 · 参考','read','UMI','cell','突变 / 覆盖细胞','检出 / 覆盖鼠']
    intro+='<details><summary>对照整体细胞层最高频位点在三层中的频率</summary><p>各层有效数据、小鼠等权；每个靶标和突变口径摘录 cell 层排名首位，频率列分别在各层计算。</p><div class="scroll"><table><tr>'+''.join(f'<th>{h}</th>' for h in heads)+'</tr>'+''.join('<tr>'+''.join(f'<td>{html.escape(v)}</td>' for v in row)+'</tr>' for row in examples)+'</table></div></details>'
    note='<p>曲线与排名按当前权重计算。计数栏始终给出突变单位数 / 覆盖单位数。各层有效数据纳入全部白名单匹配 reads 和 UMI，cell 限此靶标通过共识的细胞；同一批通过细胞视图也把 read 和 UMI 限定在这些细胞。单鼠及低覆盖位点均可上榜。</p>'
    totals=data_table('site-stats',['组别','层次','小鼠等权','单位池化','突变单位 / 覆盖单位','检出鼠 / 覆盖鼠'])
    animal=data_table('animal-stats',['小鼠','read 频率 · 突变 / 覆盖','UMI 频率 · 突变 / 覆盖','cell 频率 · 突变 / 覆盖'])
    ranks=data_table('ranking',['坐标','参考碱基','当前频率','突变单位 / 覆盖单位','检出鼠 / 覆盖鼠'])
    focus=menu('focus','查看此组的排名、热图和小鼠计数',[])
    layer=menu('layer','排名与热图层次',[('2','cell'),('1','UMI'),('0','read')])
    method="""<details><summary>频率、坐标和排名怎样计算？</summary><p>read 使用 E02 经碱基质量过滤的逐 read 证据。UMI 使用本层合并覆盖区间和投票接受的变异。cell 使用通过共识的细胞，参考投影里的 A/C/G/T 和有证据的删除均算覆盖，N 为未覆盖。有覆盖且零突变记 0，无覆盖记 NA。</p><p>所有突变包括 SNV、INS、DEL。锚点视图中 INDEL 归上游 1-based 左锚点；受影响碱基视图中删除归实际删掉的每一个位置，插入保留在左锚点。同单位同位点的多个事件计一次。仅 lineage 指参考方向 C→T 和 G→A，两种视图共用同一条 lineage 轨道及覆盖分母。A/T 位点在有覆盖时 lineage 计数为 0，lineage 榜限 C/G 位点。</p><p>以有效小鼠为单位的均值和合并单位的频率分别导出。排名按全精度频率降序，并列按坐标升序；默认列前 20。reads 可被超深 UMI 主导，且 E02 的 lineage 共识阈值与其他变异不同。4M、6M 同期处理与混库重合，组间曲线作描述性比较。</p></details>"""
    js=(Path(__file__).with_name('hotspot_explorer.js')).read_text()
    encoded=json.dumps(payload,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c')
    widget=(style+'<div data-hotspot-explorer class="hs-box">'+intro+'<div class="hs-controls">'+menus+'</div>'+note+
        '<div class="hs-panels" data-hs="panels"></div><p><small>点击轨道或热图可定位。上三行是突变频率，横轴上的灰点为无覆盖。底部为三层覆盖单位总数，纵坐标按 log₁₀(1 + 覆盖数) 绘制。</small></p>'+
        '<div class="hs-controls">'+focus+layer+'</div>'+
        '<h3>样本 × 位点热图</h3><small data-hs="heat-legend"></small><canvas data-hs="heat" aria-label="所选层次的逐鼠热点频率"></canvas>'+
        '<h3>查位点证据</h3><div class="hs-tools"><button type="button" data-hs="prev" aria-label="上一个位点">−1</button><label>参考位置 <input data-hs="pos" aria-label="参考位置" type="number" min="1" step="1"></label><button type="button" data-hs="next" aria-label="下一个位点">+1</button></div>'+
        '<h4 data-hs="site-title"></h4>'+totals+'<details><summary>展开所选组逐只小鼠的三层计数</summary>'+animal+'</details>'+
        '<h3>原始频率前 20 位</h3><small data-hs="rank-scope"></small>'+ranks+method+
        '<p><a href="../outputs/tables/hotspot_sample_counts.tsv.gz">逐样本、逐位点计数</a> · <a href="../outputs/tables/hotspot_group_frequencies.tsv.gz">分组频率、分子与分母</a> · <a href="../outputs/validation/hotspots.json">来源与计数核验</a></p>'+
        '<script type="application/json">'+encoded+'</script><script>'+js+'</script></div>')
    return widget,top
