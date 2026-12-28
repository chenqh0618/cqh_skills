'use strict'
{
  const I=window.runIndex,$=id=>document.getElementById(id),{esc,fmt,state,target,cut}=Tree
  const groups=I.groups,built=groups.filter(g=>g.state==='built')
  $('title').textContent=I.label
  document.title=I.label+' · 结果与下载'
  $('subtitle').textContent=I.consensus_method+'   /   '+I.methods.map(Tree.methodName).join(' + ')+'   /   '+I.version
  const metrics=[
    ['样本',I.samples.length],['入树细胞（去重）',I.builtCells],['建树组',built.length],
    ['UFBoot 已收敛',built.filter(g=>g.convergence==='converged').length],
    ['未收敛',built.filter(g=>g.convergence==='not_converged').length],
    ['末端不足',groups.length-built.length]]
  $('metrics').innerHTML=metrics.map(([label,n],i)=>`<div class="${i===4&&n?'attention':''}"><b>${fmt(n)}</b>${label}</div>`).join('')
  $('annotations').innerHTML=I.samples.map(s=>`<tr><td>${esc(s.sample)}</td>${['input_cells','matched','unmatched','selected','any_pass'].map(k=>`<td>${fmt(s[k])}</td>`).join('')}</tr>`).join('')
  $('annotationNote').textContent=`选中为已匹配且属于指定类型的细胞。任一通过按样本跨靶标去重。另有 ${fmt(I.other_sample_rows)} 行属于范围外样本。`+
    (I.unavailable_types.length?'未关联到输入 ID 的类型有 '+I.unavailable_types.join('、')+'。':'')
  $('references').innerHTML=I.references.map(r=>`<tr><td>${esc(r.sample)}</td><td><a download href="${r.file}">${esc(r.target)}</a></td><td>${r.source==='provided'?'输入参考':'全样本重估'}</td><td>${fmt(r.passed)}</td><td>${r.changes===null?'NA':r.changes}</td><td class="${r.zero_reference_support?'attention':''}">${r.zero_reference_support}</td><td class="${['ok','unspecified'].includes(r.upstream_status)?'':'attention'}">${esc(r.upstream_status)}</td></tr>`).join('')
  $('tables').innerHTML=I.tables.map(([file,label])=>`<a download href="tables/${file}" title="${file}">${esc(label)} ↘</a>`).join('')
  const filterKeys=['sample','analysis_celltype','target','threshold','convergence']
  const display=(k,v)=>k==='target'?target(v):k==='threshold'?cut(v):k==='convergence'?state[v]:v
  for(const k of filterKeys){
    const select=$(k)
    select.add(new Option('全部',''))
    for(const v of new Set(groups.map(g=>g[k])))select.add(new Option(display(k,v),v))
    select.onchange=render
  }
  $('reset').onclick=()=>{for(const k of filterKeys)$(k).value='';render()}
  const dual=I.methods.length===2
  const titles=['样本','细胞组合','靶标','替换','入选细胞','单倍型','混合类型末端','模型','尝试','UFBoot',...I.methods.map(m=>Tree.methodName(m)+' · 枝'+(dual?'':' / 多叉')), ...dual?['共有枝']:[],'查看']
  $('columns').innerHTML='<tr>'+titles.map(s=>'<th>'+s+'</th>').join('')+'</tr>'
  function render(){
    const selected=groups.filter(g=>filterKeys.every(k=>!$(k).value||$(k).value===g[k]))
    $('nGroups').textContent=selected.length+' / '+groups.length+' 组'
    $('groups').innerHTML=selected.map(g=>{
      const built=g.state==='built',link='atlas.html?id='+encodeURIComponent(g.id)
      const cols=[esc(g.sample),esc(g.analysis_celltype),esc(target(g.target)),cut(g.threshold),fmt(g.cells),fmt(g.haplotypes),fmt(g.mixed_tips),
        built?'G'+g.gamma+(g.boundary_warning||g.fit_boundary?' <span class="attention" title="模型边界提示">†</span>':''):'—',
        g.attempts,`<span class="tag ${g.convergence}">${state[g.convergence]}</span>`]
      for(const m of I.methods){
        const t=g.trees[m]
        cols.push(t?`<a href="${link}&method=${m}">${fmt(t.nodes)}${dual?'':' / '+fmt(t.multifurcations)}</a>`:'—')
      }
      if(dual)cols.push(built?fmt(g.shared):'—')
      cols.push(`<a href="${link}">${built?'打开树':'原因'} ↗</a>`)
      return '<tr>'+cols.map(x=>`<td>${x}</td>`).join('')+'</tr>'
    }).join('')
  }
  $('caption').textContent='枝数仅统计非平凡内部枝。† 表示选中搜索或拟合有模型边界提示。仅有三个末端的组没有可检验内部枝。'+
      (I.unbuilt_combinations.length?'输入中缺少指定靶标的组合有 '+I.unbuilt_combinations.map(v=>v.join(' / ')).join('、')+'。':'')
  render()
}
