"""Independent tasks for each treatment model, study, evidence stream and population."""
import json
import numpy as np
import pandas as pd
from reference_metrics import load_panel,compare_space,rank_signals

GRADES={'author':'作者标签','paper':'文献签名','atlas':'图谱','candidate':'重建候选'}
def task_list(programs,study,subtypes,models,info,tolerance=.01):
    def row(key,rank,ev,track,details=None):
        src=info[key]
        return dict(candidate=key,record=src.get('record'),params=src['params'],
                    status='组内首位' if rank==1 else f'第 {int(rank)} 位',
                    evidence=ev,details=details or [],reference_id=track)
    tasks=[]
    def tag(m,s,g,p):
        return ' · '.join((models.get(m,m),s,GRADES.get(g,g),p))
    for comparison,group in subtypes.groupby('comparison'):
        model,dataset,grade,parent=comparison.split('|')
        title='L3 亚型 · '+tag(model,dataset,grade,parent)
        rows=[]
        for v in group.sort_values(['rank','space']).head(10).itertuples():
            if not np.isfinite(v.value):continue
            rows.append(row(v.space,v.rank,
                f'宏平均 F1 {v.value:.3f} · {int(v.labels)} 个亚型，{int(v.cells):,} 个细胞，{int(v.units)} 个独立单位',
                'subtype:'+comparison))
        if rows:tasks.append(dict(title=title,purpose='state',rows=rows,
                note='同一研究、同一证据层和父类内的互斥调用。仅在可接受的亚型中计算跨样本预测，拒识细胞不作负例。'))
    bykey={k:v for k,v in programs.groupby(['model','study','grade','population'])}
    for key,group in study.groupby(['model','study','grade','population']):
        per_program=bykey[key]
        track=per_program.groupby('id').rho.mean().idxmax()
        rows=[]
        for v in group.sort_values('rank').head(10).itertuples():
            shift=f'效应绝对偏移 {v.mean_abs_shift:.4f}' if np.isfinite(v.mean_abs_shift) else '无共同条件对比'
            evidence=f'平均 ρ {v.rho:.3f} · {shift} · {int(v.programs)} 个签名'
            details=[]
            for m in per_program[per_program.space==v.space].sort_values('rho',ascending=False).itertuples():
                details.append(f'{m.name} · {m.dataset} · ρ {m.rho:.3f} · {int(m.units)} 个独立单位')
            result=row(v.space,v.rank,evidence,track,details)
            result['reference_population']=key[-1]
            if group.rho.max()<=0:result['status']='相关性不足'
            rows.append(result)
        name=per_program.loc[per_program.id==track,'name'].iloc[0]
        note=(f'按样本计算 ρ，签名等权。距最高值 ≤ {tolerance:g} 时优先保留同期组间差异。'
              f'定位后显示组内跨策略平均相关最高的签名「{name}」，其他签名可在 Reference 切换。')
        if group.rho.max()<=0:note+=' 全部方案的平均相关非正，仅列出结果。'
        tasks.append(dict(title='L3 连续评分 · '+tag(*key),purpose='state',note=note,rows=rows))
    return tasks

def assess(inp,panel,report,info,out):
    ctx=inp.reference
    pack=ctx['pack'];cfg=inp.cfg
    payload=load_panel(ctx['folder'],pack,panel,ctx['scope'])
    data=[compare_space(inp.coordinates(s),payload,s['id'],cfg,identity=False)
          for s in inp.spaces if s.get('status','completed')=='completed' and not s.get('graph_only')]
    if not data:raise ValueError('No completed space for reference evaluation')
    metrics,states,effects=[pd.concat(frames,ignore_index=True) for frames in zip(*data)]
    values,by_study=rank_signals(states,effects,payload['registry'],cfg['min_units'],cfg['rho_tolerance'])
    columns=['comparison','space','value','rank','cells','labels','units']
    sub=metrics[(metrics.metric=='subtype_macro_f1')&(metrics.scope=='summary')].dropna(subset=['value']).copy()
    if len(sub):
        sub['rank']=sub.groupby('comparison').value.rank(method='min',ascending=False)
        sub=sub[columns]
    else:sub=pd.DataFrame(columns=columns)
    report['coverage']+=' · Mouse Lung Reference v'+ctx['qc']['version']
    report['notes']=[*report['notes'],'统一身份仅纳入跨研究校准通过的 L2。按样本和父类汇总，单一谱系不估计 L1 F1。'
        'L3 在处理模型、研究、证据等级与适用群体内单独比较，不能从相似性推断谱系来源。']
    l1=metrics.loc[(metrics.metric=='l1_macro_f1')&(metrics.scope=='summary')].dropna(subset=['value'])
    if not l1.empty:
        rows=[dict(candidate=v.space,record=info[v.space].get('record'),params=info[v.space]['params'],
                   status='L1',evidence=f'跨样本宏平均 F1 {v.value:.4f}',reference_id='L1') for v in l1.nlargest(10,'value').itertuples()]
        report['tasks'].append(dict(title='统一身份 · L1',purpose='identity',note='按已识别的谱系评价，含 L2 拒识细胞。',rows=rows))
    if not cfg['states']:report['tasks']=[z for z in report['tasks'] if z['purpose']!='state']
    models=json.loads((pack/'models.json').read_text())
    report['tasks']+=task_list(values,by_study,sub,models,info,cfg['rho_tolerance'])
    tables={'reference_metrics.tsv.gz':(metrics,'L1 与亚型指标'),'states.tsv.gz':(states,'L3 逐样本'),
            'effects.tsv.gz':(effects,'同期条件效应'),'state_by_signal.tsv.gz':(values,'L3 单签名排名'),
            'state_by_study.tsv.gz':(by_study,'L3 分研究排名'),'subtypes.tsv':(sub,'研究内亚型'),
            'subtypes_support.tsv':(payload['subaudit'],'亚型覆盖'),'signal_population_coverage.tsv':(payload['coverage'],'评分覆盖')}
    for file,(d,title) in tables.items():
        if not len(d.columns):continue
        d.to_csv(out/file,sep='\t',index=False,float_format='%.10g',na_rep='NA')
        report['links'].append({'path':file,'label':title})
    (out/'reference_version.json').write_text(json.dumps(ctx['qc'],indent=2,ensure_ascii=False)+'\n')
    report['links'].append({'path':'reference_version.json','label':'参考版本与覆盖'})
