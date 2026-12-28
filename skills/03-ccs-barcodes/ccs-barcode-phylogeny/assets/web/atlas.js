'use strict'
{
  const I=window.runIndex,$=id=>document.getElementById(id)
  const {esc,fmt,cut,target,methodName,state}=Tree
  const views={classic:'矩形 · ML 枝长',circular:'圆形 · 等高拓扑',topology:'矩形 · 原始拓扑'}
  const reasons={no_annotated_cells:'该样本中没有所选类型的注释',no_passing_cells:'所选细胞未取得所需靶标的通过序列',no_qualifying_cells:'没有细胞达到定向替换门槛',single_haplotype:'只有一个单倍型及 REF'}
  const fields=['sample','analysis_celltype','target','threshold']
  const q=new URLSearchParams(location.search)
  const viewport=$('viewport')
  const colors=new Map(I.colors)
  let original=I.groups.find(g=>g.id===q.get('id'))||I.groups.find(g=>g.id===I.example)||I.groups[0]
  let payload=null,group,obj,data,image,mode,zoom=1,selected
  function options(id,values,preferred,format=x=>x){
    const select=$(id)
    select.replaceChildren(...values.map(v=>new Option(format(v),v)))
    select.value=values.includes(preferred)?preferred:values[0]
  }
  function showError(err){
    $('notice').className='attention'
    $('notice').textContent=err.message||String(err)
    $('ready').hidden=true
  }
  function format(k,v){
    return k==='threshold'?cut(v):k==='target'?target(v):v
  }
  function selectGroup(next){
    original=next
    payload=null
    selected=null
    $('ready').hidden=true
    $('notice').className=''
    $('notice').textContent='正在载入数据…'
    for(const k of fields){
      const rows=k==='sample'?I.groups:I.groups.filter(g=>g.sample===original.sample)
      options(k,[...new Set(rows.map(g=>g[k]))],original[k],v=>format(k,v))
    }
    const title=fields.map(k=>format(k,original[k])).join(' · ')
    document.title=title+' · '+I.label
    $('source').innerHTML=`<b>${fmt(original.cells)} 个细胞 · ${fmt(original.haplotypes)} 个单倍型</b> <a download href="${original.raw}">细胞 FASTA</a> <a download href="${original.hap}">单倍型 FASTA</a>`
    $('state').innerHTML=`<span class="tag ${original.convergence}">${state[original.convergence]}</span>`
    if(original.state!=='built'){
      $('notice').textContent=`${reasons[original.reason]}。含 REF 共 ${original.tips_incl_REF} 个末端，未建树。`
      return
    }
    const script=document.createElement('script')
    script.src='data/'+original.id+'.js'
    script.onload=()=>script.remove()
    script.onerror=()=>{showError(new Error('缺少分组文件 '+script.src));script.remove()}
    document.body.appendChild(script)
  }
  window.loadTree=incoming=>{
    if(incoming.id!==original.id)return
    payload=incoming
    refresh(true)
  }
  for(const k of fields){
    $(k).onchange=()=>{
      const candidates=I.groups.filter(g=>g[k]===$(k).value && (k==='sample'||g.sample===original.sample))
      const score=g=>fields.reduce((n,f)=>n+Number(g[f]===original[f]),0)
      selectGroup(candidates.sort((a,b)=>score(b)-score(a))[0])
    }
  }
  for(const [key,d] of [['prev',-1],['next',1]]){
    $(key).onclick=()=>selectGroup(I.groups[(I.groups.indexOf(original)+d+I.groups.length)%I.groups.length])
  }
  options('method',I.methods,q.get('method'),methodName)
  function layout(){
    options('view',Tree.layouts($('method').value),$('view').value||q.get('view'),v=>views[v])
  }
  layout()
  $('method').onchange=()=>{layout();selected=null;refresh(true)}
  for(const k of ['view','fold','sh','uf','labels']){
    $(k).onchange=()=>refresh(k==='view')
  }
  function refresh(resetZoom){
    if(!payload)return
    const m=$('method').value,ml=m==='polytomy'
    const custom=$('fold').value==='custom'
    $('shWrap').hidden=!custom||(!ml&&I.methods.length===1)
    $('shWrap').title='仅用于近零枝折叠树及其跨树配对'
    $('ufWrap').hidden=!custom
    try{
      const rule=Collapse.rule($('fold').value,I.methods.length===2||ml?$('sh').value:0,$('uf').value)
      const result=Collapse.pair(original,payload,rule)
      group=result.group
      obj={...group,...group.trees[m]}
      data={edges:result.trees[m],tips:payload.tips,folded:!!rule}
      mode=$('view').value
      const label=$('labels').value
      $('labels').options[0].textContent=rule?'全部保留枝':ml?'双 ≥50%':'全部共识枝'
      $('labels').options[1].textContent=ml?'仅 80/95':'仅 UF ≥95%'
      image=Tree.draw(obj,data,mode,I,true,label)
      viewport.innerHTML=image.markup
      $('criterion').textContent=Collapse.describe(rule,m)+(rule?' · 移除 '+obj.removed+' 条':'')+
          '　内部枝 '+obj.nodes+' · 多叉 '+obj.multifurcations+(I.methods.length===2?' · 共有 '+group.shared:'')
      const legend=I.colors.filter(([t])=>Object.values(data.tips).some(h=>h.counts.some(c=>c[0]===t)))
      $('legend').innerHTML=legend.map(([t,c])=>`<span><i style="background:${c}"></i>${esc(t)}</span>`).join('')+
        (I.methods.length===2?'<span><i style="background:#08756e"></i>共有枝</span><span><i style="background:#664e99"></i>特有枝</span>':'')
      $('source').innerHTML=`<b>${fmt(group.cells)} 个细胞 · ${fmt(group.haplotypes)} 个单倍型</b>
        <a href="${group.raw}" download>细胞 FASTA</a><a href="${group.hap}" download>单倍型 FASTA</a>
        <a href="${obj.tree_file}" download>原始树</a><a href="${obj.rooted}" download>完整定根树</a>
        ${ml?'':`<a href="${obj.fitted}" download>拟合树</a>`}<a href="${group.prefix}.ufboot" download>UFBoot 树集</a>`
      const note=[`G${obj.gamma} · UFBoot ${fmt(obj.ufboot)} 次`]
      if(obj.convergence==='not_converged')note.push('全部候选均未收敛，保留 G4 的 2000 次结果')
      if(obj.boundary_warning||obj.fit_boundary)note.push('模型参数触及边界')
      if(obj.convergence==='no_internal_branch')note.push('仅三个末端，不评价内部枝支持')
      $('notice').textContent=note.join('　/　')
      $('notice').className=obj.convergence==='not_converged'?'attention':''
      $('history').innerHTML='<table><thead><tr><th>模型</th><th>重复</th><th>相关</th><th>收敛</th></tr></thead><tbody>'+
        group.history.map(r=>`<tr class="${r.selected?'chosen':''}"><td><a href="${r.prefix}.log" target="_blank">G${r.gamma} ↗</a></td><td>${r.ufboot}</td><td>${esc(r.last_corr)}</td><td>${r.convergence==='converged'?'是':r.convergence==='not_converged'?'否':'—'}</td></tr>`).join('')+
        '</tbody></table><p class="note">高亮为选中轮次。点击模型打开日志，按程序警告判定收敛。</p>'
      $('ready').hidden=false
      if(resetZoom)fit()
      else setZoom(zoom)
      inspect(image.by[selected]?selected:'INGROUP')
    }catch(e){$('notice').className='attention';$('notice').textContent=e.message}
  }

  function setZoom(z){
    zoom=Math.max(.005,Math.min(4,z))
    const svg=viewport.querySelector('svg')
    svg.style.width=image.W*zoom+'px'
    svg.style.height=image.H*zoom+'px'
    $('zoom').textContent=+(100*zoom).toFixed(1)+'%'
  }
  function fit(){
    setZoom(Math.min(1,(viewport.clientWidth-8)/image.W,mode==='circular'?(viewport.clientHeight-8)/image.H:1))
    viewport.scrollTo(0,0)
  }
  $('fit').onclick=fit
  $('expand').onclick=()=>{
    const full=$('board').classList.toggle('wide')
    $('expand').textContent=full?'收起':'展开'
    $('expand').setAttribute('aria-pressed',String(full))
    fit()
  }
  $('zoom').onclick=()=>setZoom(1)
  for(const [k,scale] of [['plus',1.25],['minus',.8]]){
    $(k).onclick=()=>{
      const x=(viewport.scrollLeft+viewport.clientWidth/2)/zoom
      const y=(viewport.scrollTop+viewport.clientHeight/2)/zoom
      setZoom(zoom*scale)
      viewport.scrollTo(x*zoom-viewport.clientWidth/2,y*zoom-viewport.clientHeight/2)
    }
  }

  function inspect(id,locate=false){
    const n=image.by[id]
    if(!n||id==='ROOT')return
    selected=id
    viewport.querySelectorAll('.selected').forEach(el=>el.classList.remove('selected'))
    viewport.querySelectorAll('[data-b="'+id+'"]').forEach(el=>el.classList.add('selected'))
    if(locate){
      setZoom(Math.max(zoom,.72))
      viewport.scrollTo(n.x*zoom-viewport.clientWidth/2,n.y*zoom-viewport.clientHeight/2)
    }
    const elements=$('detail')
    if(id==='REF'){
      elements.innerHTML='<h3>REF</h3><p>样本参考外群。定根时平分参考枝，REF 不计入细胞数。</p>'
      return
    }
    const tip=data.tips[id]
    const members=image.leaves.slice(n.first,n.last+1).flatMap(t=>data.tips[t.id].members)
    const counts=new Map()
    for(const [, ,type] of members)counts.set(type,(counts.get(type)||0)+1)
    const composition=[...counts].sort((a,b)=>b[1]-a[1]).map(([t,c])=>
       `<div class="composition"><span><i style="background:${colors.get(t)}"></i>${esc(t)}</span><b>${fmt(c)}</b></div>`).join('')
    elements.innerHTML=`<h3>${id} <small>${fmt(n.n)} 个细胞</small></h3>
      <p>${n.last-n.first+1} 个单倍型 · ML 枝长 ${(+n.l).toPrecision(5)}</p>
      ${n.s?`<p>${n.sh==null?'':'SH-aLRT '+n.sh+'% · '}UFBoot ${n.pct}%<br>${n.hits} / ${group.ufboot} 次支持</p>`:''}
      ${n.partner?`<button id="partner">对照树 ${n.partner} ↗</button>`:''}
      ${composition}
      ${tip?`<p>缺测 N × ${tip.nN}　缺口 × ${tip.nGap}</p><p class="mutations">${esc(tip.mut.replaceAll(',',', '))}</p>`:''}
      <details ${tip?'open':''}><summary>成员明细　${fmt(members.length)}</summary>
      <div class="members">${members.slice(0,120).map(([k,c,t])=>`<p title="${esc(k)}">${esc(c)}<br><small>${esc(t)}</small></p>`).join('')}</div>
      ${members.length>120?'<small>预览前 120 个成员</small>':''}
      <button id="memberList">下载全部成员 TSV</button></details>`
    if(n.partner)$('partner').onclick=()=>{
      $('method').value=obj.method==='polytomy'?'consensus50':'polytomy'
      layout();refresh(true);inspect(n.partner,true)
    }
    $('memberList').onclick=()=>download([['cell_key','cell_id','celltype'],...members].map(r=>r.join('\t')).join('\n')+'\n',id+'.members.tsv')
  }
  viewport.addEventListener('click',e=>{
    const branch=e.target.closest('[data-b]')
    if(branch)inspect(branch.dataset.b)
  })
  $('find').onsubmit=e=>{
    e.preventDefault()
    const s=$('search').value.trim()
    const id=Object.hasOwn(image.by,s.toUpperCase())?s.toUpperCase():Object.keys(data.tips).find(h=>data.tips[h].members.some(([k,c])=>k===s||c===s))
    if(id&&id!=='ROOT')inspect(id,true)
    else $('detail').textContent='当前树中未找到该标识。'
  }
  function download(content,name,mime='text/tab-separated-values'){
    const a=document.createElement('a')
    const url=URL.createObjectURL(new Blob([content],{type:mime+';charset=utf-8'}))
    a.href=url
    a.download=[group.id,obj.method,mode,group.fold?.tag||'full',name].join('.')
    a.click()
    setTimeout(()=>URL.revokeObjectURL(url),5000)
  }
  $('svg').onclick=()=>download(Tree.draw(obj,data,mode,I,false,$('labels').value).markup,'tree.svg','image/svg+xml')
  $('nwk').onclick=()=>download(Collapse.newick(image.root,mode==='classic'?'l':mode==='circular'?'u':null),'tree.nwk','text/plain')
  $('tsv').onclick=()=>{
    const columns=['group','method','node','parent','children','cells','length_ml','original_length_ml','length_display','sh_alrt','ufboot_pct','hits','replicates','partner']
    const lines=image.nodes.slice(1).map(n=>[group.id,obj.method,n.id,n.p,n.kids.length,n.n,n.l,n.originalLength??n.l,n.u,n.sh,n.pct,n.hits,n.s?obj.ufboot:null,n.partner])
    download([columns,...lines].map(r=>r.map(v=>v??'NA').join('\t')).join('\n')+'\n','nodes.tsv')
  }
  selectGroup(original)
}
