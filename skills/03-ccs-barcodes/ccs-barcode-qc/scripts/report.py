"""Build the Chinese offline HTML from the tables. Figures and the stratum explorer are embedded."""
import base64
import html
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from common import Profile, read_json
from figures import CLASS
from hotspot_report import render as hotspot_explorer
from summarize import TARGETS, get

CSS = """
*{box-sizing:border-box}html{scroll-behavior:smooth}body{margin:0;background:#f4f5f1;color:#162c2b;font:16px/1.68 system-ui,'Noto Sans CJK SC',sans-serif}main{max-width:1170px;margin:auto;padding:20px clamp(14px,4vw,48px) 60px}header{padding:20px 0 15px;border-bottom:3px solid #14665e}h1{font-size:clamp(25px,3.3vw,40px);line-height:1.22;margin:8px 0}h2{font-size:25px;line-height:1.4;margin:0 0 12px}h3{font-size:18px;margin:19px 0 7px}p{margin:8px 0 14px}nav{display:flex;flex-wrap:wrap;gap:4px 17px;margin:12px 0}a{color:#0c635e;text-underline-offset:3px}section{padding:24px 0;border-bottom:1px solid #bac9c4;scroll-margin-top:12px}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(165px,1fr));gap:12px;margin:17px 0}.cards div,figure,.lookup{margin:0;background:white;border:1px solid #d5deda;border-radius:6px;padding:12px}.cards b{display:block;font-size:24px;line-height:1.3}.note{border-left:4px solid #c17948;padding:8px 13px;background:#f8eee4}figure{margin:14px 0 18px}figure img{width:100%;height:auto;display:block}figcaption,small{color:#435c58}figcaption{font-size:14px;margin-top:6px}details{margin:12px 0}summary{cursor:pointer;font-weight:650;color:#165953}.scroll{overflow:auto}table{border-collapse:collapse;min-width:65%;font-variant-numeric:tabular-nums;font-size:14px}th,td{padding:6px 9px;text-align:right;white-space:nowrap;border-bottom:1px solid #e0e6e2}th{background:#e6eeea}th:first-child,td:first-child{text-align:left}label{display:inline-flex;gap:4px;align-items:center;margin:2px 12px 9px 0}select{max-width:min(340px,85vw);padding:5px 8px;font:inherit;color:#203b37}code{background:#e8eeea;overflow-wrap:anywhere}li{margin:3px 0}.lookup tbody td:last-child{min-width:140px}.stack{display:flex;height:11px;background:#e9ece9}.stack span{height:100%}.legend{display:inline-block;padding:0 5px;border-left:9px solid;margin:0 6px}td.alleles{white-space:normal;overflow-wrap:anywhere;text-align:left;font:12px/1.4 monospace}.datasets{columns:2;column-gap:28px}@media(max-width:700px){.datasets{columns:1}main{padding:12px}.cards b{font-size:20px}}
"""
TABLES={
'hotspot_sample_counts.tsv.gz':'热点：逐样本、位点和证据层的覆盖与携带者计数',
'hotspot_group_frequencies.tsv.gz':'热点：整体及各组的小鼠等权、池化频率与分母',
'heatmap_cell_bins.tsv.gz':'四项热图的逐格细胞数、分母及原始百分比',
'read_length_spectra_by_bp.tsv.gz':'raw、靶标主比对与分配到样本的逐 bp 读长频数',
'read_length_density_10bp.tsv.gz':'读长密度图的 10 bp 频数、总数与每 bp 密度',
'library_qc.tsv':'各文库质量、缺失率与处理流向','raw_histograms.tsv.gz':'文库读长、passes、QV 全频数',
'sample_target_qc.tsv':'样本 × 靶标有效产量与细胞质量','sample_cell_recovery.tsv':'样本分配到细胞匹配',
'read_length_summary.tsv':'样本已分配与细胞匹配 reads 的读长分位数','umi_depth.tsv.gz':'每 UMI 的 reads 数频数',
'sample_cell_bins.tsv':'白名单细胞 reads、UMI、突变数分箱','cell_target_qc.tsv.gz':'逐细胞 × 靶标深度、覆盖、状态、12 类 SNV 与签名',
'dual_detection.tsv.gz':'四种口径的双靶标检出数量和比例','target_strata.tsv.gz':'各分层的分母、细胞数、事件计数和负担分箱',
'animal_metrics.tsv.gz':'逐鼠指标与可评估范围','treatment_effects.tsv.gz':'同期组均值、范围、有效鼠数及处理差',
'sbs96.tsv.gz':'样本 × 靶标 SBS96 与覆盖机会数','sites.tsv.gz':'逐位点事件、覆盖细胞和支持 UMI',
'support.tsv.gz':'细胞级接受事件的支持 UMI 频数','indels.tsv.gz':'插入与缺失长度分布',
'signature_summary.tsv':'逐鼠非空组合数、共享细胞与全覆盖复核','signature_combinations.tsv.gz':'组合完整等位变化、携带细胞与覆盖证据'}
esc=lambda value:html.escape(str(value),quote=True)


def table(headers, records):
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+esc(h)+'</th>' for h in headers)+'</tr></thead><tbody>'+''.join(
        '<tr>'+''.join('<td>'+esc(v)+'</td>' for v in row)+'</tr>' for row in records)+'</tbody></table></div>'


def figure(p,name,caption):
    path=p.figures/(name+'.png')
    data=base64.b64encode(path.read_bytes()).decode()
    return f'<figure><img loading="lazy" alt="{esc(caption)}" src="data:image/png;base64,{data}"><figcaption>{esc(caption)}　<a href="../outputs/figures/{name}.png">原图</a></figcaption></figure>'


def details(label,body):
    return f'<details><summary>{esc(label)}</summary>{body}</details>'


def section(key,title,body):
    return f'<section id="{key}"><h2>{esc(title)}</h2>{body}</section>'


def page(title,body):
    return '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+esc(title)+'</title><style>'+CSS+'</style></head><body><main>'+body+'</main></body></html>'


def length_section(p, sample_qc):
    spectra=get(p.tables/'read_length_spectra_by_bp.tsv.gz',keep_default_na=False)
    by_library=spectra[spectra.scope.isin(['raw','mapped'])]
    medians={}
    for (lib,scope),part in by_library.groupby(['library','scope']):
        b=part.sort_values('length_bp')
        medians[lib,scope]=int(b.loc[2*b.n_reads.cumsum()>=b.n_reads.sum(),'length_bp'].iloc[0])
    comparable=[lib for lib in p.libs if (lib,'mapped') in medians]
    text='<p>每条曲线以本组全部 reads 为分母。横轴取原始 CCS 整条 read 的长度，每 10 bp 一档。主图展示 0–3,000 bp；展开全范围图可查看低频长尾。</p>'
    if comparable:
        lib=max(comparable,key=lambda k:abs(medians[k,'raw']-medians[k,'mapped']))
        text+=f'<p>原始与靶标比对 reads 的中位读长变化最大的是 {esc(lib)}，从 {medians[lib,"raw"]:,} bp 变为 {medians[lib,"mapped"]:,} bp。</p>'
    text+=figure(p,'length_bam_focus','每个面板为一个 CCS BAM。raw 为全库，mapped 为该库比对至指定靶标的主记录，两条曲线各自归一化。')
    text+=details('展开逐 BAM 全读长范围',figure(p,'length_bam_full','全范围沿用相同密度，纵轴使用对称对数刻度显示低频读长。'))
    text+='<h3>最终分配到每只小鼠的 reads</h3><p>每个面板为一只小鼠，两条曲线分别来自 HMF9 与 HMF10 文库。图例中的 n 为分配到该样本的 reads 数，包含未匹配到细胞的 reads。</p>'
    for i,month in enumerate(sorted(sample_qc.time.unique(),key=lambda m:int(m.rstrip('M')))):
        name='length_sample_'+month
        charts=figure(p,name+'_focus',month+' · 同期样本的分配读长密度，面板内各靶标分别归一化。')
        charts+=details('展开 '+month+' 全读长范围',figure(p,name+'_full',month+' · 全范围。纵轴使用对称对数刻度，保留长尾 reads。'))
        text+=f'<details class="density-month" data-month="{esc(month)}"'+(' open' if i==0 else '')+'><summary>'+esc(month)+' 样本读长密度</summary>'+charts+'</details>'
    text+='<p><a href="../outputs/tables/read_length_spectra_by_bp.tsv.gz">逐 bp 频数</a> · <a href="../outputs/tables/read_length_density_10bp.tsv.gz">10 bp 密度数据</a></p>'
    return section('read-lengths','CCS 文库与样本的读长密度',text)


def explorer(frame):
    d=frame.copy()
    d['subset']=np.where(d.cohort=='whitelist','白名单总体','注释总体')
    c=d.level.eq('cellclass'); t=d.level.eq('celltype')
    d.loc[c|t,'subset']=d.loc[c|t,'cellclass']
    d.loc[t,'subset']=d.loc[t,'cellclass']+' / '+d.loc[t,'celltype']
    label={'all':'全部','sample':'样本','time':'月份','condition':'处理','time_condition':'月份 × 处理'}
    d['label']=d['sample'].fillna('')
    for level,keys in [('time',['time']),('condition',['condition']),('time_condition',['time','condition'])]:
        idx=d.grouping==level
        d.loc[idx,'label']=d.loc[idx,keys].astype(str).agg(' · '.join,axis=1)
    d.loc[d.grouping=='all','label']='全部'
    d.grouping=d.grouping.map(label)
    cols=['target','subset','grouping','label','cells','pass','mutated_cells','events','lineage','other_SNV','INS','DEL']
    payload=d[cols].to_json(orient='values',force_ascii=False).replace('<',r'\u003c')
    return """<div class="lookup"><label>靶标<select id="tar"></select></label><label>细胞范围<select id="subset"></select></label><label>按<select id="grouping"></select></label>
<p>单元格显示计数。事件构成按全部接受事件归一化。
<span class="legend" style="border-color:#14665e">lineage</span><span class="legend" style="border-color:#486b9c">其他 SNV</span><span class="legend" style="border-color:#b28231">INS</span><span class="legend" style="border-color:#ba5734">DEL</span></p>
<div class="scroll"><table><thead><tr><th>分组</th><th>细胞分母</th><th>有共识</th><th>检出率</th><th>含突变的细胞</th><th>接受事件</th><th>每通过细胞</th><th>事件构成</th></tr></thead><tbody id="values"></tbody></table></div></div>
<script type="application/json" id="strata">"""+payload+"""</script><script>
const records=JSON.parse(document.getElementById('strata').textContent);
const access=id=>document.getElementById(id);
function menu(id,values,initial){const s=access(id);for(const v of values)s.add(new Option(v,v));s.value=initial;s.addEventListener('change',render)}
menu('tar',[...new Set(records.map(r=>r[0]))].sort(),'HMF9');
menu('subset',[...new Set(records.map(r=>r[1]))],'白名单总体');
menu('grouping',['样本','月份 × 处理','月份','处理','全部'],'样本');
function rate(k,n){if(!n)return 'NA';const v=100*k/n;return v>0&&v<0.01?'<0.01%':v.toFixed(2)+'%'}
function render(){const body=access('values');body.replaceChildren();
for(const [tar,sub,grp,label,n,pass,mut,events,lin,snv,ins,del] of records){
if(tar!==access('tar').value||sub!==access('subset').value||grp!==access('grouping').value)continue;
const row=body.insertRow();for(const x of [label,n,pass,rate(pass,n),mut,events,pass?(events/pass).toFixed(2):'NA'])row.insertCell().textContent=typeof x==='number'?x.toLocaleString():x;
const td=row.insertCell();if(!events){td.textContent='NA';continue}const stack=document.createElement('div');stack.className='stack';td.append(stack);
for(const [v,color,name] of [[lin,'#14665e','lineage'],[snv,'#486b9c','其他 SNV'],[ins,'#b28231','INS'],[del,'#ba5734','DEL']]){const bar=document.createElement('span');bar.style.width=100*v/events+'%';bar.style.background=color;bar.title=name+' '+v.toLocaleString();stack.append(bar)}
}}
render();</script>"""


def reference_section(p):
    audit=read_json(p.validation/'reference_comparison.json')
    ch=get(p.tables/'reference_changes.tsv')
    comp=get(p.tables/'sample_reference_comparison.tsv')
    focus=get(p.tables/'hmf9_reference_sites.tsv')
    ranks=read_json(p.validation/'hotspots.json')['leading_cell_sites']
    summary=[]
    for target in ('HMF9','HMF10'):
        z=comp[comp.target==target]; c=ch[ch.target==target]
        summary.append([target,len(z),len(c),c.pos.nunique(),f'{z.pass_old.sum():,} → {z.pass_new.sum():,}',
              f'{z.events_old.sum():,} → {z.events_new.sum():,}',f'{z.events_old.sum()/z.pass_old.sum():.2f} → {z.events_new.sum()/z.pass_new.sum():.2f}'])
    body=f'<p>以匹配白名单的 reads 为依据，为 {audit["references"]} 个样本 × 靶标各构建一份参考。单个替代碱基的支持 reads 严格超过位点有效覆盖的 90% 时写入 FASTA。分母包含有证据的缺失。深度、坐标和两级共识门槛沿用原流程。</p>'
    if any(p.analysis_interval(lib)!=p.analysis_interval(lib,original=True) for lib in p.libs):
        body+='<p>这次对照同时改变了参考碱基和有效区间。通过细胞数和事件负担的差异包含两项影响。</p>'
    universal=ch[(ch.target=='HMF9')&(ch.mice_adopting_same_alt==comp[comp.target=='HMF9']['sample'].nunique())].drop_duplicates(['pos','old_ref','new_ref']).sort_values('pos')
    if len(universal):
        names='、'.join(f'{r.pos} {r.old_ref}→{r.new_ref}' for r in universal.itertuples())
        body+=f'<p><strong>全部 HMF9 样本共同采用 {esc(names)}。</strong> 每一项均在该只小鼠自己的 reads 中独立达到阈值。</p>'
    body+=table(['靶标','样本参考数','样本内替换数','涉及坐标数','通过细胞（旧 → 新）','接受事件（旧 → 新）','事件 / 通过细胞（旧 → 新）'],summary)
    body+=figure(p,'sample_reference_changes','上排显示同一坐标有多少只鼠采用替换，下排逐鼠比较通过细胞的平均接受事件数。')
    recurrent=ch.groupby(['target','pos','old_ref','new_ref'],as_index=False).agg(mice=('sample','nunique'),min_alt=('alt_fraction','min'),max_alt=('alt_fraction','max'))
    recurrent=recurrent.sort_values(['mice','target','pos'],ascending=[False,True,True])
    body+=details('查看全部采用位置及跨鼠重现',table(['靶标','坐标','原 REF → 新 REF','采用鼠数','采用样本内 read 支持范围'],
        [[r.target,r.pos,r.old_ref+' → '+r.new_ref,r.mice,f'{r.min_alt:.2%} – {r.max_alt:.2%}'] for r in recurrent.itertuples()]))
    flagged=ch[ch.majority_support_one_umi].sort_values('largest_umi_share_of_support',ascending=False)
    body+=f'<h3>哪些替换集中于单个 UMI？</h3><p>{len(flagged)} 项替换有超过一半的 ALT reads 来自一个细胞内的同一 UMI。支持 UMI 和细胞指至少含一条支持 ALT 的 read。各位置均按同一 reads 阈值写入。高频碱基是本批观测到的背景候选，胚系来源需独立证据。</p>'
    if len(flagged):
        body+=table(['样本','靶标','替换','支持 reads / 覆盖','支持 UMI / 覆盖','支持细胞 / 覆盖','最大 UMI 占 ALT reads'],
            [[r.sample,r.target,f'{r.pos} {r.old_ref}→{r.new_ref}',f'{r.support_reads:,} / {r.cover_reads:,}',
              f'{r.support_umis:,} / {r.cover_umis:,}',f'{r.support_cells:,} / {r.cover_cells:,}',f'{r.largest_umi_share_of_support:.2%}'] for r in flagged.itertuples()])
    body+='<h3>HMF9 四个位点的残余原参考 G</h3><p>下表各比例先在单只小鼠内计算，再对有覆盖的小鼠等权平均。旧共识中的 A 是原来的 G→A 调用；校正后保留该 G 的 reads 才能为 A→G 提供证据。新参考投影为 A 的细胞中也含证据不足以调用其他等位的细胞。</p>'
    trace=[]
    for pos in [737,738,743,745]:
        g=focus[(focus.pos==pos)&(focus.old_ref=='G')&(focus.new_ref=='A')]
        if g.empty:continue
        old_cov=g.pass_old-g.old_cell_N;new_cov=g.pass_new-g.new_cell_N
        trace.append([pos,len(g),f'{(g.adapted_base_reads/g.reads).mean():.3%}',f'{(g.old_base_reads/g.reads).mean():.3%}',
                      f'{(g.old_cell_A/old_cov.where(old_cov>0)).mean():.3%}',f'{(g.new_cell_G/new_cov.where(new_cov>0)).mean():.3%}',
                      f'{int(new_cov.sum()):,}'])
    body+=table(['坐标','改为 A 的鼠数','read A','残余 read G','旧 cell G→A','新 cell A→G','新共识覆盖细胞数'],trace)
    body+='<h3>校正后仍可见的热点</h3>'
    body+=table(['靶标','口径','峰值坐标','样本 REF','cell 等权频率','检出 / 覆盖鼠'],
        [[r['target'],'lineage' if r['mutation']=='lineage' else '全部事件锚点',r['pos'],r['ref'],f'{r["mouse_mean_frequency"]:.2%}',f'{r["mutant_mice"]} / {r["covered_mice"]}'] for r in ranks if r['coordinate']!='affected'])
    links={'sample_references.zip':'样本参考 FASTA 与索引','reference_changes.tsv':'全部替换及其支持证据','reference_base_counts.tsv.gz':'逐位点 A/C/G/T/DEL 计数',
           'hmf9_reference_sites.tsv':'HMF9 六个坐标逐样本新旧对照','sample_reference_comparison.tsv':'逐样本负担与通过数',
           'cell_status_transitions.tsv':'共识状态变化','hotspot_reference_comparison.tsv.gz':'三层热点新旧全坐标对照','cell_hmf9_hmf10.tsv.gz':'校正后逐细胞双靶标调用'}
    body+='<p>'+' · '.join(f'<a href="../outputs/tables/{k}">{label}</a>' for k,label in links.items())+'</p>'
    import os
    run_links=[]
    for lib in sorted(p.libs):
        root=p.call_dir(lib)
        cols=[('read_evidence.tsv.gz','read 等位证据'),('umi_stats.tsv.gz','UMI 深度与覆盖'),('umi_variants.tsv.gz','UMI 候选及投票'),
              ('cell_stats.tsv','细胞状态'),('cell_variants.tsv.gz','细胞候选及投票'),('cell_consensus.aligned.tsv.gz','参考投影'),
              ('cell_consensus.fasta.gz','通过细胞 FASTA')]
        links=' · '.join(f'<a href="{esc(os.path.relpath(root/name,p.unit/"reports"))}">{label}</a>' for name,label in cols)
        run_links.append(f'<li>{esc(lib)}　{links}</li>')
    body+=details('按文库下载校正后的共识 FASTA 和逐层证据','<ul>'+''.join(run_links)+'</ul>')
    ref_index=esc(os.path.relpath(p.unit/p.cfg["sample_reference_manifest"],p.unit/"reports"))
    body+=f'<p><a href="hotspots.html">交互查询校正后热点与参考组成</a> · <a href="{ref_index}">每个样本 FASTA 及其校验和</a></p>'
    return section('sample-references','样本参考采用了哪些碱基？',body)


def report(p):
    q=get(p.tables/'library_qc.tsv')
    info=read_json(p.validation/'reconciliation.json')
    st=get(p.tables/'sample_target_qc.tsv')
    d=get(p.tables/'dual_detection.tsv.gz')
    t=get(p.tables/'target_strata.tsv.gz')
    sig=get(p.tables/'signature_summary.tsv')
    ss=get(p.tables/'signature_combinations.tsv.gz')
    ctx=get(p.tables/'sbs96.tsv.gz')
    effects=get(p.tables/'treatment_effects.tsv.gz')
    all_t=t[(t.grouping=='all')&(t.cohort=='whitelist')].set_index('target')
    def called(cohort):
        return d[(d.grouping=='all')&(d.cohort==cohort)&(d.level=='overall')&(d.rule=='current')].iloc[0]
    ac,wc=called('annotated'),called('whitelist')
    small=st.loc[st.cell_fraction_of_assigned.idxmin()]
    low=small['sample']+' / '+small.target
    other=st[(st['sample']==small['sample'])&(st.target!=small.target)].iloc[0]
    default_fig=lambda k,s:figure(p,k,s)
    csum=q[['input_ccs_reads','mapped_primary_reads','alignment_retained_reads','sample_assigned_reads','whitelist_matched_reads']].sum()
    loss=csum.iloc[:-1].to_numpy()-csum.iloc[1:].to_numpy()
    stages=['原始 CCS','靶标主比对','比对过滤通过','分配到样本','匹配到细胞']
    i=int(loss.argmax())
    insight=f'最大的 read 损失在“{stages[i]}”至“{stages[i+1]}”，减少 {loss[i]:,} 条。'
    limits=f'{low} 的细胞匹配为 {int(small.cell_matched_reads):,} / {int(small.sample_assigned_reads):,} 条（{small.cell_fraction_of_assigned:.2%}），同鼠 {other.target} 为 {other.cell_fraction_of_assigned:.2%}。'
    nav='<nav>'+''.join(f'<a href="#{k}">{v}</a>' for k,v in [('sequencing','测序与回收'),('read-lengths','读长密度'),('cell','细胞共识'),('sample-heatmaps','细胞热图'),('strat','类型与样本'),('effect','处理差异'),('variants','突变谱'),('hotspots','突变热点'),('signatures','共享组合'),('delivery','数据下载')])+'<a href="method.html">统计方法</a></nav>'
    cards=[('原始 CCS reads',f'{q.reads.sum():,}'),('白名单任一靶标通过',f'{int(wc["any"]):,}'),('注释细胞任一靶标通过',f'{int(ac["any"]):,}'),('接受的细胞级事件',f'{info["events"]:,}')]
    if p.adapted: nav=nav.replace('<nav>','<nav><a href="#sample-references">样本参考与新旧对照</a>')
    title='样本参考校正后的 HMF barcode 质量' if p.adapted else 'HMF barcode 测序与细胞共识质量'
    head='<header><h1>'+title+'</h1>'+f'<p>{len(q)} 个 CCS 文库 · {st["sample"].nunique()} 只小鼠 · HMF9 / HMF10</p>'+nav+'</header>'
    body=head+'<div class="cards">'+''.join(f'<div><b>{v}</b>{k}</div>' for k,v in cards)+'</div>'
    if p.adapted:body+=reference_section(p)
    body+=f'<p>{insight} {limits}</p>'
    body+=f'<p>全白名单回收率为 {int(wc["any"]):,} / {int(wc.cells):,}（{wc.frac_any:.2%}）；已注释细胞为 {int(ac["any"]):,} / {int(ac.cells):,}（{ac.frac_any:.2%}）。两者分别回答测序回收和有注释细胞可用性。</p>'
    stages_table=[]
    for j,(_,v) in enumerate(csum.items()):
        stages_table.append([stages[j],f'{v:,}',f'{v/csum.iloc[0]:.2%}',f'{v/csum.iloc[j-1]:.2%}' if j else '—'])
    seq=f'<p>共 {q.bases.sum()/1e9:.2f} Gb。各库 read Q30 比例为 {q.reads_q30_fraction.min():.2%} 至 {q.reads_q30_fraction.max():.2%}，碱基 Q30 比例为 {q.bases_q30_fraction.min():.2%} 至 {q.bases_q30_fraction.max():.2%}。前者按 read 的预测准确率统计，后者按 QUAL 中每个碱基的质量统计。</p>'
    seq+=default_fig('library_flow','左图为各步骤相对输入的保留率。右图同一格中的分子和分母均为 reads 或均为碱基。')
    seq+=details('核对各库标签与碱基质量缺失率',table(['文库','rq 缺失 reads','np 缺失 reads','QUAL 缺失 reads','缺质量碱基'],
        [[r.library,f'{r.rq_missing_read_fraction:.3%}',f'{r.np_missing_read_fraction:.3%}',f'{r.qual_missing_read_fraction:.3%}',f'{r.missing_quality_base_fraction:.3%}'] for r in q.itertuples()]))
    seq+=details('逐步核对 reads 数及分母',table(['处理阶段','reads','占输入','占上一步'],stages_table))
    h=get(p.tables/'raw_histograms.tsv.gz')
    exact=h[(h.metric=='qv')&(h.bin=='rq=1')].reads.sum()
    seq+=details('读长、完整 passes 与有限 QV 的全量分布',default_fig('raw_distributions',f'每库单独归一化；rq=1 的 {exact:,} 条 reads 可计入 Q30，另列在频数表，未进入有限 QV 曲线。'))
    seq+=f'<p>匹配细胞后，按样本、靶标、细胞和 UMI 序列共得到 {st.umis.sum():,} 个 UMI 组。{low} 有 {int(small.umis):,} 个 UMI 组，其中 {int(small.singletons):,} 个仅由一条 read 支持。</p>'
    seq+=default_fig('sample_recovery','每个样本分别显示两靶标。右下比较样本分配 read 与匹配细胞 read 的原始读长中位数。')
    high=st.nlargest(2,'max_umi_fraction')
    lead='、'.join(f'{r["sample"]} / {r["target"]}（{r["max_umi_fraction"]:.2%}）' for _,r in high.iterrows())
    seq+=f'<h3>匹配 reads 是否集中在单个 UMI？</h3><p>最大单 UMI 组占比最高的两个样本 × 靶标是 {lead}。每个组只贡献一个观测分子；解读这些组合的测序深度时，同时查看 UMI 数和覆盖细胞数。</p>'
    seq+=default_fig('umi_concentration','每点是同一样本同一靶标内最大单个细胞–UMI 组的 reads 数，除以该样本该靶标的全部匹配 reads。纵轴为对数。')
    body+=section('sequencing','从原始 CCS 到有效分子',seq)
    body+=length_section(p,st)
    cell=table(['靶标','白名单','匹配细胞','通过共识','通过且零事件','通过且有突变','平均参考覆盖'],[
        [tar,*[f'{int(all_t.at[tar,k]):,}' for k in ['cells','matched_cells','pass','zero_events','mutated_cells']],f'{all_t.at[tar,"coverage_of_pass"]:.2%}'] for tar in TARGETS])
    cell+=default_fig('consensus_rules','四行独立筛选。同一靶标在通过共识后再应用行中条件；双阳性要求两靶标各自通过该条件。')
    cell+='<h3 id="sample-heatmaps">每个样本的细胞 reads、UMI、突变数与共识覆盖</h3><p>格内数字是细胞数，颜色表示本样本内的原始百分比，按对数色阶放大低占比的差异。白底 0 表示该档有零个细胞，灰底 NA 表示分母为零。</p>'
    cell+=default_fig('cell_reads','每细胞匹配 reads，分母为本样本全部白名单细胞。0 档包含未匹配细胞。')
    cell+=details('查看每细胞 UMI 数',default_fig('cell_umis','白名单分母。每个细胞在两个靶标内分别计分子组。'))
    cell+=details('查看每细胞接受突变数',default_fig('cell_mutations','白名单分母。0 档指通过共识且零事件，未获共识单列。'))
    cell+=details('查看通过细胞的共识覆盖率',default_fig('cell_coverage','每列分母为该样本该靶标通过共识的细胞。覆盖率按本次调用的有效区间计，约 94% 附近使用细分档，100% 独立成档。')+
                  default_fig('coverage','两靶标的总体累计曲线给出参考覆盖不超过横坐标值的通过细胞比例。'))
    cell+='<p><a href="../outputs/tables/heatmap_cell_bins.tsv.gz">下载四项热图的逐格计数、分母与百分比</a></p>'
    body+=section('cell','多少细胞获得了可用共识？',cell)
    ct=d[(d.grouping=='all')&(d.level=='cellclass')&(d.rule=='current')].sort_values('frac_any',ascending=False)
    celltype=table(['细胞大类','注释分母','任一靶标通过','双靶标通过','任一通过比例'],[[CLASS.get(r.cellclass,r.cellclass),f'{r.cells:,}',f'{r.any:,}',f'{r.both:,}',f'{r.frac_any:.2%}'] for r in ct.itertuples()])
    celltype+='<h3>按样本、类型、处理或时间查询</h3>'+explorer(t)
    celltype+=details('查看全部细胞类型 × 样本热图', ''.join(default_fig(k,cap) for k,cap in [
        ('types_pass_fraction','细胞类型内该靶标通过数 / 注释细胞数。灰格表示分母为零。'),
        ('types_events_per_pass','每个通过细胞的平均事件数，含通过且零事件的细胞。'),
        ('types_lineage_share','lineage 类占全部接受事件的百分比；灰格缺少可用事件分母。')]))
    body+=section('strat','哪些细胞类型获得了 barcode？',celltype)
    ctrl,cs=p.cfg['groups']
    flags=[]
    for month,h in st.groupby('time'):
        disjoint=all(not (set(z[z.condition==ctrl].library)&set(z[z.condition==cs].library)) for _,z in h.groupby('target'))
        if disjoint: flags.append(month)
    confl='、'.join(flags)
    effect='<p>每个点代表一只小鼠，短横线为组均值，竖线为组内范围。Δ 为同月处理组均值减对照组均值。没有可评估细胞的小鼠在相应负担指标中记 NA。</p>'
    if flags: effect+=f'<p class="note">{esc(confl)} 的同期两组在两个靶标均来自不同文库，处理与文库效应无法拆开。处理时长还应结合批次解读。</p>'
    effect+=default_fig('animal_effects','分母是每只小鼠的白名单细胞或通过共识的细胞。检出率差以百分点表示，突变负担差以事件 / 通过细胞表示。')
    er=effects[(effects.cohort=='whitelist')&(effects.metric=='events_per_pass')]
    effect+=details('逐月核对均值差和有效小鼠数',table(['月份','靶标',ctrl+' 均值',cs+' 均值','差值','有效鼠数（对照 / 处理）'],
       [[r['time'],r['target'],f'{r[ctrl+"_mean"]:.2f}',f'{r[cs+"_mean"]:.2f}',f'{r["difference"]:+.2f}',f'{r[ctrl+"_count"]} / {r[cs+"_count"]}'] for _,r in er.iterrows()]))
    effect+=details('查看各细胞类型的同期处理差',default_fig('types_treatment','每种细胞类型先在鼠内计算平均突变负担，再比较同期组均值。灰色为无法计算差值；逐格有效动物数见处理差表。'))
    body+=section('effect','同期 CS 与 control 相差多少？',effect)
    var=table(['靶标','SNV','INS','DEL','lineage 类 / 全部事件','每通过细胞事件数'],[
        [tar,*[f'{int(all_t.at[tar,k]):,}' for k in ['SNV','INS','DEL']],f'{all_t.at[tar,"lineage_share"]:.2%}',f'{all_t.at[tar,"events_per_pass"]:.2f}'] for tar in TARGETS])
    var+=default_fig('spectrum','左、中图分母为通过共识的细胞中全部接受 SNV；右图分母含 SNV、插入和缺失。参考方向 C→T、G→A 在中图合并为 C→T。')
    var+='<p>lineage 是项目对替换类型的标记。E02 对这类事件使用较高投票权重及不同接受阈值，因此观察到的占比同时反映记录过程和调用规则。</p>'
    top=ctx[ctx.channel!='boundary'].groupby(['target','channel']).events.sum()
    channels='；'.join(f'{tar} 为 {esc(top.loc[tar].idxmax())}（{top.loc[tar].max():,} 次）' for tar in TARGETS)
    var+=f'<h3>三核苷酸上下文谱</h3><p>按事件次数，两靶标最高的通道分别为 {channels}。边界或上下文无法归类的 SNV 共 {ctx[ctx.channel=="boundary"].events.sum():,} 次。</p>'
    var+=default_fig('sbs96','横轴依次是中心位点左侧和右侧的参考碱基。上排为 96 个通道的事件构成，下排为每百万个相应可评估中心机会的检出次数。灰格为零机会。')
    var+=details('定位热点、缺失和分子支持',default_fig('positions','坐标均基于各自靶标。SNV 携带率的分母为该中心有 A/C/G/T 的通过细胞。平均支持 UMI 以锚定该位点的接受事件为分母。')+
                 default_fig('molecule_support','仅在出现过的取值绘点，横纵轴为对数。插入、缺失长度以碱基计，每个接受事件各计一次。'))
    body+=section('variants','哪些突变类型和上下文最常见？',var)
    widget,leading=hotspot_explorer(p)
    headline='<p>整体 cell 层的 lineage 频率按小鼠等权排名。'+ '；'.join(
        f'{esc(r["target"])} 首位为 {int(r["pos"])} {esc(r["ref"])}{"→T" if r["ref"]=="C" else "→A" if r["ref"]=="G" else "（按样本参考）"}（{r["mouse_mean_frequency"]:.2%}，有覆盖的 {r["covered_mice"]} 只中有 {r["mutant_mice"]} 只检出）'
        for r in leading)+'。</p>' if leading else ''
    main_figure=default_fig('hotspots_overall','整体、各层有效数据、事件锚点、小鼠等权。三层纵轴均为单位携带频率。')
    body+=section('hotspots','Barcode 的哪些位置反复出现突变？',
                  '<p><a href="hotspots.html">单独打开离线热点页</a></p>'+headline+main_figure+widget)
    hotspot_title='样本参考校正后的逐位点突变热点' if p.adapted else 'Barcode 逐位点突变热点'
    (p.unit/'reports/hotspots.html').write_text(page(hotspot_title,
        '<header><h1>'+hotspot_title+'</h1><a href="results.html#hotspots">返回本次结果</a></header>'+headline+widget+
        details('查看两靶标的三层总体频率图',main_figure)))
    sg=sig.groupby(['target','subset']).sum(numeric_only=True)
    combin=table(['靶标','覆盖子集','通过细胞','零事件细胞','非空组合¹','仅一个细胞的组合¹','共享组合中的细胞'],
        [[tar,'全部通过' if sub=='all_pass' else '有效区间完整覆盖',*[f'{int(r[k]):,}' for k in ['pass_cells','zero_cells','distinct_nonempty','singleton_combinations','cells_in_shared']]] for (tar,sub),r in sg.iterrows()])
    combin+='<p>¹ 先在每只小鼠、每个靶标内计数，再加总。不同鼠即使观察到同一组合也分别统计。有效区间完整覆盖子集很小时，仅凭这些细胞难以评估常见组合在完整序列上是否一致。</p>'
    combin+=default_fig('shared_combinations','比较零事件、单次出现和重复出现的非空组合所覆盖的细胞。下排只保留有效区间完整覆盖细胞，并在该子集内重新判定共享。无细胞的栏留空。')
    combin+=details('非空组合排名与各样本最高频组合',default_fig('signature_ranks','每条曲线为一只小鼠，按携带细胞数从高到低排列非空组合。横纵轴均为对数。')+
        top_combinations(ss))
    body+=section('signatures','同一只小鼠内有多少细胞共享突变组合？',combin)
    datasets='<ul class="datasets">'+''.join(f'<li><a href="../outputs/tables/{k}">{v}</a></li>' for k,v in TABLES.items())+'</ul>'
    body+=section('delivery','下游使用与数据下载',f'<p>进行细胞类型比较时使用注释总体，核查回收时使用白名单总体。{esc(low)} 的低回收限制该样本该靶标的突变比较。共享组合可用于选择要复核的靶序列，其克隆来源需独立证据。</p>'+datasets+
                  '<a href="../outputs/validation/reconciliation.json">计数核验</a> · <a href="method.html">方法与字段说明</a>')
    (p.unit/'reports/results.html').write_text(page(title,body))
    method(p)


def top_combinations(frame):
    top=frame[frame.signature_id!='zero'].sort_values(['sample','target','cells','signature_id'],ascending=[True,True,False,True]).groupby(['sample','target']).head(1)
    text='<p>列出每个样本、靶标中携带细胞最多的一个非空组合；并列时按组合标识排序。完整频数表保留并列组合。</p><div class="scroll"><table><tr><th>样本</th><th>靶标</th><th>携带细胞</th><th>其中全覆盖</th><th>接受等位变化（1-based）</th></tr>'
    for r in top.itertuples():
        text+=f'<tr><td>{esc(r.sample)}</td><td>{esc(r.target)}</td><td>{r.cells:,}</td><td>{r.full_coverage_cells:,}</td><td class="alleles">{esc(r.accepted_alleles)}</td></tr>'
    return text+'</table></div>'


def method(p):
    text='<header><h1>统计方法与分母</h1><a href="results.html">返回结果报告</a></header>'
    text+=section('inputs','从原始 BAM 到细胞证据','<p>按运行注册表定位已完成且核验通过的文库。原始质量统计和靶标比对读长回查分别按库流式读取并缓存结果。核对 BAM 大小、修改时间和记录数。核对参考 FASTA 与实际运行记录的 SHA256。按样本与保留后缀的矩阵 barcode 连接白名单及注释。</p><p><a href="../outputs/validation/table_inputs.json">统计表来源与指纹</a> · <a href="../outputs/validation/provenance.json">版本、文库与输入</a></p>')
    text+=section('quality','分子与质量','<p>rq 是 CCS read 预测准确率。有效 rq ≥0.99 或 ≥0.999 分别计作 read Q20、Q30。rq=1 单独记录；有限 QV 为 −10 log₁₀(1−rq)。QUAL 中 Phred ≥20 或 ≥30 的碱基另以有效碱基数为分母。np 为插入片段完整测序次数，读长和 np 分位数取 nearest rank。缺失字段只影响其自身分母。匹配后以样本、细胞、靶标和 UMI 序列划分分子组。<a href="https://pacbiofileformats.readthedocs.io/en/13.1/BAM.html">PacBio BAM 规范</a></p>')
    text+=section('cells','细胞检出与负担','<p>白名单包含零 reads 细胞。注释分析限有注释的细胞，celltype 保留所属 cellclass。同一细胞可分别得到两个靶标的共识。current 表示 pass；depth3 表示 pass 且该靶标 UMI ≥3 或 reads ≥3；reads10 表示 pass 且 reads ≥10；variant1 表示 pass 且有接受事件。各规则独立应用。每种规则均按细胞汇总四类互斥结果。</p><p>分层表中的 pass_fraction 分母为该格全部细胞；events_per_pass 和 mutated_fraction 分母为该靶标通过共识的细胞，含零事件。cells_* 是事件携带细胞数。*_share 的分母为全部接受事件。NA 表示缺少分母或无法评估。mut_0 至 mut_20plus 记录突变负担分箱，技术状态记录 no_matched_reads、no_coverage、low_coverage、ambiguous、pass。</p>')
    text+=section('distributions','热图分箱与读长密度','<p>reads、UMI、突变分箱沿用 E06。共识覆盖以通过细胞的 covered_bases / analysis_length 计算，整数比较确定边界。区间含下限、不含上限，100% 单列。全部面板用同一对数百分比色阶，格内为原始整数。</p><p>按文库及 read ID 在原始 BAM 找到 E02 标记 unmapped 的主记录，按 bp 从全库频数扣除，得到过滤前的靶标主比对读长频数。样本读长取 E06 的 sample_assigned 频数。三个阶段均使用完整的原始 read 长度。10 bp 分箱为 (0,10]、(10,20] 等。每档密度 = 该档 reads 数 / 该曲线全部 reads 数 / 10 bp，完整曲线的面积为 1。0–3,000 bp 主视图沿用同一分母。<a href="../outputs/validation/length_sources.json">文库审计与样本频数输入指纹</a></p>')
    if p.adapted:
        text+=section('sample-reference-method','样本参考与重新调用','<p>先固定 E02 的匹配 read、cell、UMI、链向和原始坐标，再按本次有效区间提取覆盖和变异。每个样本、靶标单独从逐 read 覆盖与原始变异还原 A/C/G/T/DEL。每个观察单位在每个位点只计一次。在有效区间内，只要单个非 REF 碱基的计数 ×10 大于覆盖 ×9 即替换。插入和删除保留为事件。以新样本序列重编码每条 read，包括原 REF 成为 ALT 以及改写跨替换位点的 INDEL 锚点与 REF。UMI 使用该位置覆盖 reads 的实际支持数重算加权投票，cell 再使用有覆盖的 UMI 重算。每一步沿用原有门槛，包括 cell 置信门槛。SBS96 及其机会数使用每个样本实际的新序列，组合在样本和靶标内比较。分组热点保留原坐标并展示各新 REF 的动物数，按各自 REF 判定 lineage。<a href="../outputs/validation/reference_comparison.json">新旧参考对账</a></p>')
    params=[]
    for lib in p.libs:
        z=read_json(p.run_dir(lib)/'run_manifest.json')['config']['consensus']
        first,last=p.analysis_interval(lib)
        params.append([lib,f'{first}–{last}',last-first+1,z['min_covered_frac'],z['lineage_weight'],z['lineage_min_frac'],z['other_min_frac'],z['strong_umi_min_reads'],z['weak_min_umis']])
    text+=section('events','突变、覆盖机会与共享组合','<p>仅统计 pass 细胞中标为接受、无冲突的事件，以坐标、REF、ALT、类型在单个细胞和靶标内核对唯一。SNV、INS、DEL 分列；INDEL=INS+DEL。lineage 为参考方向 C→T 和 G→A。沿用上游左锚定 INDEL 表示，事件位置为 1-based。</p>'+details('逐库查看上游实际共识参数',table(['文库','有效区间（原坐标）','有效长度（bp）','最低覆盖','lineage 权重','lineage 阈值','其他阈值','强支持 UMI 组 reads 门槛','支持 UMI 数门槛'],params))+
        '<p>SBS96 取实际靶标参考的两侧碱基，中心为 A/G 时反向互补三联体及 ALT。一个机会为一名通过细胞在该参考三联体中心观察到 A/C/G/T；N 及删除的中心排除。每个中心为三种可能替换各提供一个机会。机会校正值是每百万覆盖机会的观察数。有效区间边界的 SNV 单列，不计三联体机会。<a href="https://cancer.sanger.ac.uk/signatures/sbs/">SBS96 定义</a></p><p>相同小鼠和靶标中，排序后的全部接受等位变化完全相同即为同一观测组合。有效区间完整覆盖复核要求区间内每个参考碱基有覆盖证据，包含有证据的删除。组合共享可能受覆盖缺口、等价 INDEL 表示和重复出现的编辑影响。组合明细保留完整等位变化、细胞数、覆盖碱基总和及 UMI 总和。</p>')
    text+=section('hotspots','逐位点突变热点','<p>每个靶标按自己的 1-based 参考坐标统计。read 使用通过实验条码匹配的 E02 逐 read 覆盖和直接变异证据，UMI 使用分子组覆盖并集和已接受变异，cell 使用通过该靶标共识的细胞。删除有证据的参考区段计为覆盖。分别计算所有有效单位及限定到同一批通过细胞的结果。INS 归于左锚点；DEL 有事件左锚点和实际缺失碱基两种视图。同一单位、同一坐标，无论含多少种事件均只计一次。lineage 取 C→T 和 G→A，仅 C/G 位置参与该榜排名。</p><p>先计算各鼠原始分子/分母，再取有覆盖动物的等权均值，或跨鼠先相加分子、分母后求比。两种频率均保留覆盖鼠数和检出鼠数。零覆盖为 NA，原始频率排名包含小分母结果。<a href="hotspots.html">离线热点页</a> · <a href="../outputs/validation/hotspots.json">数据库指纹和计数核验</a></p>')
    text+=section('compare','动物是处理比较的单位','<p>每个时间、细胞类型和靶标先在小鼠内计算指标，再对同组有效动物等权计算均值与范围。差值为处理减对照。无细胞或无共识的格子按指标保留 NA，导出实际贡献小鼠数。结果页另提供池化计数，适合查分母与构成。对混库与处理重合的时点仅作描述性解释。</p>')
    (p.unit/'reports/method.html').write_text(page('统计方法与分母',text))


if __name__=='__main__':
    report(Profile(sys.argv[1]))
