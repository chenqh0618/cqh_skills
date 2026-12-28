/* Pure, reversible projections of both REF-oriented trees. Never change the input data. */
'use strict'
const Collapse=(()=>{
  const presets={standard:[50,50],strict:[80,95]}
  const validPct=v=>v!==null && String(v).trim()!=='' && Number.isFinite(+v) && +v>=0 && +v<=100 &&
      Math.abs(+v*100-Math.round(+v*100))<1e-8
  function rule(name,sh,uf){
    if(!name || name==='off')return null
    if(Object.hasOwn(presets,name))[sh,uf]=presets[name]
    else if(name!=='custom')throw Error('Unknown support preset')
    if(!validPct(sh)||!validPct(uf))throw Error('请输入 0–100 之间的百分比，最多两位小数。')
    return {name,sh:+sh,uf:+uf,tag:`${name}_SH${+sh}_UF${+uf}`}
  }
  function describe(r,method){
    if(!r)return '未折叠'
    if(method==='consensus50')return r.uf<=50?'UFBoot > 50%（原共识）':`UFBoot ≥ ${r.uf}%`
    return `SH-aLRT ≥ ${r.sh}% 且 UFBoot ≥ ${r.uf}%`
  }
  // Compare integer counts with hundredths of one percentage point, including exact ties.
  function passes(e,r,b,ml){
    if(!Number.isInteger(e.hits)||e.hits<0||e.hits>b||!Number.isInteger(b)||b<=0||
       (ml && !Number.isFinite(e.sh)))throw Error('Invalid support at '+e.id)
    const meetsUF=e.hits*10000>=Math.round(r.uf*100)*b
    return meetsUF && (ml?Math.round(e.sh*100)>=Math.round(r.sh*100):2*e.hits>b)
  }

  function project(edges,r,b,ml){
    const parent=new Map([['ROOT',{id:'ROOT',carry:0}]])
    const kept=[],ids=new Set(),height=new Map(),degree=new Map()
    let original=0
    // A removed edge forwards its nearest retained parent and its accumulated length
    // to every child. An accepted edge consumes the sum exactly once on each path.
    for(const e of edges){
      const to=parent.get(e.p)
      if(!to)throw Error('Missing parent '+e.p)
      const internal=!!e.s
      if(e.l==null||!Number.isFinite(+e.l)||+e.l<0)throw Error('Invalid ML length '+e.id)
      const length=Number(e.l)+to.carry
      if(internal){
        original++
        if(!passes(e,r,b,ml)){
          parent.set(e.id,{id:to.id,carry:length})
          continue
        }
        ids.add(e.id)
      }
      const edge={...e,originalParent:e.p,originalLength:e.l,p:to.id,
                  l:to.carry?String(+length.toPrecision(15)):e.l}
      if(internal){
        const pct=+(e.hits*100/b).toFixed(2)
        edge.pct=edge.uf=pct
        edge.s=ml?e.sh+'/'+pct:String(pct)
      }
      kept.push(edge)
      parent.set(e.id,{id:e.id,carry:0})
      degree.set(edge.p,(degree.get(edge.p)||0)+1)
    }
    // Source is in preorder. Height is the longest remaining path to a tip, in edges.
    for(let i=kept.length-1;i>=0;i--){
      const e=kept[i]
      height.set(e.p,Math.max(height.get(e.p)||0,1+(height.get(e.id)||0)))
    }
    const total=height.get('ROOT')
    for(const e of kept)e.u=String((height.get(e.p)-(height.get(e.id)||0))/total)
    const sizes=[...degree.values()]
    return {edges:kept,ids,stats:{original_nodes:original,removed:original-ids.size,nodes:ids.size,
        annotated:ids.size,multifurcations:sizes.filter(n=>n>2).length,max_children:Math.max(...sizes),
        exact_ge95:kept.filter(e=>e.pct>=95).length}}
  }

  function pair(source,payload,r){
    if(!r||source.state!=='built')return {group:source,trees:payload.trees}
    const projections={}
    const group={...source,trees:{},fold:r},trees={}
    for(const [m,edges] of Object.entries(payload.trees)){
      projections[m]=project(edges,r,source.ufboot,m==='polytomy')
    }
    for(const [m,own] of Object.entries(projections)){
      const other=projections[m==='polytomy'?'consensus50':'polytomy']
      let shared=0
      for(const e of own.edges){
        if(e.partner && !other?.ids.has(e.partner))e.partner=''
        if(e.partner)shared++
      }
      group.trees[m]={...source.trees[m],...own.stats,criterion:describe(r,m)}
      trees[m]=own.edges
      if(other)group.shared=shared
    }
    return {group,trees}
  }
  function newick(root,key){
    function serialize(n){
      const text=n.kids.length?'('+n.kids.map(serialize).join(',')+')'+(n.s||''):n.id
      return text+(n===root?';\n':key===null?'':':'+n[key])
    }
    return serialize(root)
  }
  return {rule,describe,pair,newick}
})()
if(typeof module!=='undefined')module.exports=Collapse
