/* Render the same SVG used by the interactive viewer, without a browser or network. */
'use strict'
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict')
const root=process.cwd()
const Tree=require(path.join(root,'web/tree.js'))
const read=(filename,prefix,suffix)=>{
  const text=fs.readFileSync(filename,'utf8').trim()
  assert(text.startsWith(prefix)&&text.endsWith(suffix),filename)
  return JSON.parse(text.slice(prefix.length,-suffix.length))
}
const index=read('data/index.js','window.runIndex=',';')
const rows=['id\tmethod\tlayout\ttips\tlabels\twidth\theight\tfile']
fs.mkdirSync('figures',{recursive:true})
for(const g of index.groups){
  if(g.state!=='built')continue
  const data=read('data/'+g.id+'.js','window.loadTree(',');')
  assert.equal(data.id,g.id)
  for(const m of index.methods){
    const obj={...g,...g.trees[m]}
    for(const mode of Tree.layouts(m)){
      const result=Tree.draw(obj,{tips:data.tips,edges:data.trees[m]},mode,index)
      assert.equal(result.leaves.length,g.tips_incl_REF)
      assert.equal(result.nodes.length,g.tips_incl_REF+2+obj.nodes)
      assert(!/(?:x|y|width|height)="(?:NaN|Infinity|undefined)"/.test(result.markup))
      fs.writeFileSync(obj[mode],result.markup)
      rows.push([g.id,m,mode,result.leaves.length,result.nodes.filter(n=>n.mark).length,
                 result.W,result.H,obj[mode]].join('\t'))
    }
  }
}
fs.writeFileSync('tables/figures.tsv',rows.join('\n')+'\n')
