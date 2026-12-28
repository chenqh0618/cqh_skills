/* Shared SVG renderer for the offline viewer and all stand-alone figures. */
'use strict'
const Tree = (() => {
  const ink='#152f43', gray='#496272', pale='#dce6e9', green='#046d69', ref='#273746'
  const fmt = n=>Number(n).toLocaleString('en-US')
  const f = x=>Number(x.toFixed(4))
  const esc = s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')
  const width = n=>f(2.1+1.4*Math.log(n))
  const state = {converged:'已收敛',not_converged:'未收敛',no_internal_branch:'无可检验内部枝',not_estimable:'末端不足'}
  const target = s=>s.replace('_',' + ')
  const cut = s=>s==='ge1'?'≥ 1':'≥ 2'
  const methodName=m=>m==='polytomy'?'近零枝折叠':'多数规则共识'
  const layouts=method=>method==='consensus50'?['classic','topology','circular']:['classic','circular']
  const compactLabel = (id,n)=>id==='REF'?'REF  外群':`${id}  ×${fmt(n)}`
  const support=(n)=>n.s?(n.sh===null?'UFBoot '+n.s+'%':'SH / UF '+n.s+'%'):''
  const shared='#08756e', unique='#664e99'
  const deg=180/Math.PI

  function model(d,topology=false){
    const by={}, root={id:'ROOT', l:'0', u:'0', kids:[], depth:0, radius:0}
    const nodes=[root], leaves=[]
    by.ROOT=root
    for(const e of d.edges){
      const p=by[e.p]
      if(!p || by[e.id]) throw Error('Unexpected edge '+e.id)
      if(e.l==null || !Number.isFinite(+e.l) || +e.l<0)throw Error('Invalid ML length '+e.id)
      const n={...e, kids:[], depth:p.depth+(topology?1:Number(e.l)), radius:p.radius+Number(e.u)}
      p.kids.push(n)
      by[e.id]=n
      nodes.push(n)
      if(n.s){
        n.strong=n.sh===null?n.pct>=95:n.sh>=80&&n.uf>=95
        n.mark=d.folded||n.sh===null||n.sh>=50&&n.uf>=50
      }
      n.tip=n.id[0]==='H'
      if(n.tip||n.id==='REF'){
        n.first=n.last=leaves.length
        leaves.push(n)
      }
    }
    if(!d.edges.length) return {by,leaves,nodes,root}
    for(let i=nodes.length-1;i>=0;i--){
      const n=nodes[i]
      if(n.kids.length>=2){
        n.first=n.kids[0].first
        n.last=n.kids.at(-1).last
      }else if(n.kids.length!==0 || n.first===undefined) throw Error('Invalid tree at '+n.id)
    }
    return {by,leaves,nodes,root}
  }

  // Folded views can have arbitrary thresholds. Place labels for the actual geometry
  // using an ink density grid and a spatial index of protected nodes and placed boxes.
  const labelWidth=s=>16+[...s].reduce((a,c)=>a+(/\d/.test(c)?12.9:7.3),0)
  function placeLabels(marked,nodes,{circle,cx,cy,R,y0,ylast,W,H}){
    if(!marked.length)return
    const step=Math.max(6,Math.ceil(Math.sqrt(W*H/3000000))), stride=Math.ceil(W/step)+2
    const grid=new Int32Array(stride*(Math.ceil(H/step)+2))
    function ink(x,y){
      grid[(1+Math.floor(y/step))*stride+1+Math.floor(x/step)]++
    }
    function segment(x,y,X,Y){
      const steps=Math.max(1,Math.ceil(Math.hypot(X-x,Y-y)/step))
      for(let j=0;j<=steps;j++)ink(x+(X-x)*j/steps,y+(Y-y)*j/steps)
    }
    const bins=new Map(),key=(x,y)=>Math.floor(x/128)+1000*Math.floor(y/128)
    function register(x,y,w,h){
      const b=key(x,y)
      if(!bins.has(b))bins.set(b,[])
      bins.get(b).push({x,y,w,h})
    }
    function near(x,y){
      const out=[],center=key(x,y)
      for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++){
        const entries=bins.get(center+a+b*1000)
        if(entries)out.push(...entries)
      }
      return out
    }
    for(const n of nodes){
      if(n.start)segment(...n.start,n.x,n.y)
      if(!n.kids.length)continue
      register(n.x,n.y,7,7)
      const a=n.kids[0],b=n.kids.at(-1)
      if(!circle)segment(n.x,a.y,n.x,b.y)
      else if(n.r){
        const steps=Math.ceil((b.th-a.th)*n.r/step)
        for(let j=0;j<=steps;j++){
          const t=a.th+(b.th-a.th)*j/steps
          ink(cx+n.r*Math.cos(t),cy+n.r*Math.sin(t))
        }
      }
    }
    for(let i=stride+1;i<grid.length;i++)if(i%stride)grid[i]+=grid[i-1]+grid[i-stride]-grid[i-stride-1]
    function cost(x,y,hw){
      const a=Math.floor((x-hw)/step),b=Math.floor((x+hw)/step)+1
      const c=Math.floor((y-12)/step)*stride,d=(Math.floor((y+12)/step)+1)*stride
      return grid[d+b]-grid[d+a]-grid[c+b]+grid[c+a]
    }
    const ordered=marked.map(n=>({n,neighbors:near(n.x,n.y).length})).sort((a,b)=>b.neighbors-a.neighbors)
    for(const {n} of ordered){
      const w=labelWidth(n.s),hw=w/2
      let best=Infinity
      const tryAt=(x,y)=>{
        if(circle){
          if(Math.hypot(Math.abs(x-cx)+hw,Math.abs(y-cy)+12)>R-6)return
        }else if(x-hw<9 || x+hw>1121 || y<y0-8 || y>ylast+10)return
        const dist=Math.hypot(Math.max(0,Math.abs(n.x-x)-hw),Math.max(0,Math.abs(n.y-y)-12))
        const score=dist+Math.min(105,cost(x,y,hw)*12)
        if(score>=best)return
        const neighbors=near(x,y)
        if(neighbors.some(p=>Math.abs(x-p.x)<hw+p.w+4 && Math.abs(y-p.y)<16+p.h))return
        const ex=Math.max(x-hw+2,Math.min(n.x,x+hw-2)),ey=Math.max(y-10,Math.min(n.y,y+10))
        let crossed=false
        for(let j=1;j<8&&!crossed;j++){
          const X=n.x+(ex-n.x)*j/8,Y=n.y+(ey-n.y)*j/8
          crossed=neighbors.some(p=>p.w>7&&Math.abs(X-p.x)<p.w+2&&Math.abs(Y-p.y)<p.h+2)
        }
        const loss=score+(crossed?110:0)
        if(loss<best){best=loss;n.label={x,y,w}}
      }
      for(let j=0;j<36;j++){
        const dx=hw+12+12*j,dy=24+j*13
        for(const sign of [-1,1]){
          tryAt(n.x+sign*dx,n.y)
          tryAt(n.x+sign*dx,n.y+.7*dy)
          tryAt(n.x+sign*dx,n.y-.7*dy)
          tryAt(n.x,n.y+sign*dy)
          tryAt(n.x+dx*.65,n.y+sign*dy)
          tryAt(n.x-dx*.65,n.y+sign*dy)
        }
        if(best<22 || j>=7 && best<Infinity)break
      }
      if(!n.label){
        // A large cluster of very short edges may need a broader search.
        const xmin=circle?cx-R:10,xmax=circle?cx+R:1120
        for(let y=circle?cy-R:y0;y<=(circle?cy+R:ylast);y+=29){
          for(let x=xmin+hw;x<=xmax-hw;x+=w+5)tryAt(x,y)
        }
      }
      if(!n.label)throw Error('No free label position for '+n.id)
      register(n.label.x,n.label.y,hw,12)
    }
  }

  function draw(g,d,mode,index,interactive=false,labels='joint'){
    if(!layouts(g.method).includes(mode))throw Error('Unexpected layout '+mode)
    const topology=mode==='topology'
    const m=model(d,topology)
    const {by,leaves,nodes,root}=m, num=leaves.length
    if(num!==g.tips_incl_REF || !num) throw Error('Incorrect tip count for '+g.id)
    const con=g.method==='consensus50'
    const paired=index.methods.length===2
    const colors=new Map(index.colors)
    const types=new Set(Object.values(d.tips).flatMap(t=>t.counts.map(c=>c[0])))
    const legendEntries=index.colors.filter(([t])=>types.has(t))
    function tipColor(id){
      const counts=d.tips[id].counts
      return counts.length===1?colors.get(counts[0][0]):'#425e78'
    }
    const truncate=(text,n)=>[...text].length>n?[...text].slice(0,n-1).join('')+'…':text
    const circle=mode==='circular', lines=[]
    const R0=num<=50?324:Math.max(510,Math.ceil(num*27/(2*Math.PI)))
    const R=num<=50?400:R0
    const band=Math.max(26,Math.round(.042*R))
    const fontSize=num<=36?26:num<=50?23:num<=100?21:num<180?19:17
    let west=R+band+15, east=west, north=west, south=west
    if(circle) for(const n of leaves){
      const name=compactLabel(n.id,n.n).replace(/ +/g,' ')
      const size=fontSize*[...name].reduce((v,t)=>v+(' ,'.includes(t)?.36:/[0-9]/.test(t)?.71:'外群'.includes(t)?1.05:.86),0)
      const th=((n.first+n.last+1)/num-.5)*Math.PI
      const reach=R+band+21+size
      const dx=Math.cos(th)*reach,dy=Math.sin(th)*reach
      west=Math.max(west,Math.ceil(28-dx));east=Math.max(east,Math.ceil(28+dx))
      north=Math.max(north,Math.ceil(28-dy));south=Math.max(south,Math.ceil(28+dy))
    }
    const W=circle?Math.max(1310,east+west):1550
    const scale=W/1480
    const dy=num>=60?30:num>=13?34:num>=7?44:60

    function text(x,y,v,size=17,fill=ink,weight=400,a='start',extra=''){
      lines.push(`<text x="${f(x)}" y="${f(y)}" font-size="${f(size)}" font-weight="${weight}" fill="${fill}" text-anchor="${a}"${extra}>${esc(v)}</text>`)
    }
    function rect(x,y,w,h,color,r=0,extra=''){
      lines.push(`<rect x="${f(x)}" y="${f(y)}" width="${f(w)}" height="${f(h)}" rx="${f(r)}" fill="${color}"${extra}/>`)
    }
    function line(x,y,X,Y,c=gray,w=1.7,extra=''){
      lines.push(`<path d="M${f(x)} ${f(y)}L${f(X)} ${f(Y)}" stroke="${c}" stroke-width="${f(w)}" fill="none"${extra}/>`)
    }
    function dot(x,y,r,c,extra=''){
      lines.push(`<circle cx="${f(x)}" cy="${f(y)}" r="${r}" fill="${c}"${extra}/>`)
    }
    function header(){
      lines.push(`<g class="head" transform="scale(${scale})">`)
      rect(0,0,1480,5,green)
      text(30,46,truncate(g.sample+'  /  '+g.analysis_celltype,28)+'   ·   '+target(g.target),24,ink,700)
      text(1450,46,methodName(g.method)+'   /   '+(circle?'圆形等高拓扑':topology?'矩形拓扑':con?'固定拓扑 ML 枝长':'ML 枝长'),22,ink,700,'end')
      text(30,82,`C→T、G→A  ${cut(g.threshold)}    ·    ${fmt(g.cells)} 个细胞    ·    ${fmt(g.haplotypes)} 个单倍型 + REF    ·    ${fmt(g.mixed_tips)} 个混合类型末端`,19,gray,500)
      text(1450,82,`G${g.gamma}   /   UFBoot ${fmt(g.ufboot)}   ·   ${state[g.convergence]}`,19,g.convergence==='not_converged'?'#ad3a24':green,600,'end')
      line(30,99,1450,99,pale,1.3)
      const legend=paired?[[shared,'两树共有枝'],[unique,'此树特有枝']]:[['#506b80','内部枝']]
      legend.push([ref,'REF 外群'])
      legend.forEach(([color,label],i)=>{
        const x=30+182*i
        line(x,124,x+33,124,color,3.5,color===ref?' stroke-dasharray="7 4"':'')
        text(x+42,130,label,17,ink,600)
      })
      text(648,130,'末端枝宽对应细胞数',17,gray,600)
      for(const [j,n] of [1,5,10,25].entries()){
        const a=925+130*j
        line(a,124,a+39,124,'#425e78',width(n))
        text(a+49,130,n,17,ink,600)
      }
      const title=g.fold?g.criterion+' · 折叠 '+g.removed+' 条':con?'标注精确 UFBoot 百分比':'标注 SH-aLRT / 精确 UFBoot'
      text(30,165,title+(labels==='none'?' · 标签隐藏':labels==='high'?' · 仅高支持':''),17,gray,500)
      text(1450,165,`内部枝 ${fmt(g.nodes)}    ·    多叉节点 ${fmt(g.multifurcations)}    ·    最大子节点数 ${fmt(g.max_children)}`,17,ink,600,'end')
      let x=30,y=199
      for(const [name,color] of legendEntries){
        const short=truncate(name,46), w=46+[...short].reduce((a,c)=>a+(c.charCodeAt(0)>255?18:12),0)
        if(x+w>1450){x=30;y+=29}
        lines.push(`<g><title>${esc(name)}</title>`)
        rect(x,y-14,20,15,color,2)
        text(x+28,y,short,17,ink,500)
        lines.push('</g>')
        x+=w
      }
      line(30,y+17,1450,y+17,pale,1.2)
      lines.push('</g>')
      return Math.ceil((y+18)*scale)
    }

    const top=interactive?0:header()
    const cx=(W+west-east)/2, cy=top+north
    const y0=top+62, ylast=y0+(num-1)*dy
    const H=circle?top+north+south:ylast+109
    const left=99, right=1106, maxDepth=Math.max(...leaves.map(n=>n.depth))
    const xscale=(right-left)/maxDepth
    const point=(r,a)=>[cx+r*Math.cos(a),cy+r*Math.sin(a)]
    const at=(n,r)=>point(r,n.th)
    if(!(xscale>0 && isFinite(xscale))) throw Error('Invalid length range')
    if(circle){
      for(const n of nodes){
        n.th=((n.first+n.last+1)/num-.5)*Math.PI
        n.r=n.radius*R
        const [x,y]=at(n,n.r)
        n.x=x;n.y=y
      }
      lines.push(`<circle cx="${cx}" cy="${cy}" r="${R+5}" fill="none" stroke="${pale}" stroke-width="1.2"/>`)
    }else{
      for(let i=nodes.length-1;i>=0;i--){
        const n=nodes[i]
        n.y=n.kids.length?(n.kids[0].y+n.kids.at(-1).y)/2:y0+n.first*dy
        n.x=left+xscale*n.depth
      }
      const base=10**Math.floor(Math.log10(maxDepth/5))
      const step=topology?Math.ceil(maxDepth/7):[1,2,2.5,5,10].map(v=>v*base).find(v=>v>=maxDepth/7)
      lines.push('<g class="axes">')
      rect(1127,top+7,W-1147,ylast-top+22,'#f2f7f8',8)
      for(let j=0;j<=Math.floor(maxDepth/step);j++){
        const x=left+j*step*xscale, label=Number((j*step).toPrecision(6)).toString()
        line(x,y0-21,x,ylast+23,'#e2e9ec',1)
        text(x,y0-33,label,15.5,gray,500,'middle')
        text(x,ylast+52,label,15.5,gray,500,'middle')
      }
      text((left+right)/2,ylast+87,topology?'距展示根的边数（仅表示拓扑）':'每个位点的期望替换数',17,gray,500,'middle')
      for(const [x,v] of [[1138,'类型'],[1197,'单倍型'],[1341,'细胞'],[1403,'突变'],[1518,'缺测 %']]){
        text(x,y0-33,v,16,gray,600,x>1200?'end':'start')
      }
      for(let j=4;j<num-1;j+=5){
        const y=y0+dy*(j+.5)
        line(left,y,W-24,y,pale,1)
      }
      for(const t of leaves) line(t.x+4,t.y,1118,t.y,'#becbd0',1.1,' stroke-dasharray="2.8 5"')
      lines.push('</g>')
    }
    function connector(p){
      const a=p.kids[0],b=p.kids.at(-1)
      if(circle){
        if(!p.r) return
        const [x,y]=at(a,p.r),[X,Y]=at(b,p.r)
        lines.push(`<path d="M${f(x)} ${f(y)}A${f(p.r)} ${f(p.r)} 0 ${+(b.th-a.th>Math.PI)} 1 ${f(X)} ${f(Y)}" stroke="#95aab6" fill="none" stroke-width="1.7"/>`)
      }else line(p.x,a.y,p.x,b.y,'#95aab6',1.7)
    }
    lines.push('<g class="joins">')
    for(const n of nodes) if(n.kids.length) connector(n)
    lines.push('</g>')
    function terminal(n){
      const {id,y,th}=n
      const weight=n.n>1?700:500
      if(n.tip){
        let offset=0
        for(const [type,count] of d.tips[id].counts){
          const color=colors.get(type)
          const lo=offset/n.n,hi=(offset+count)/n.n
          if(!color)throw Error('Missing type color')
          lines.push(`<g class="segment" data-count="${count}"><title>${esc(type)} × ${count}</title>`)
          if(circle){
            const half=Math.min(.88*Math.PI/num,11/(R+9))
            const a=R+10+lo*band,b=R+10+hi*band
            const points=[point(a,th-half),point(b,th-half),point(b,th+half),point(a,th+half)]
            lines.push(`<polygon points="${points.map(v=>v.map(f).join(',')).join(' ')}" fill="${color}" class="tile"/>`)
          }else{
            rect(1138+lo*46,y-8,(hi-lo)*46,16,color,0,' class="tile"')
          }
          offset+=count
          lines.push('</g>')
        }
        if(offset!==n.n)throw Error('Incorrect membership '+id)
        if(!circle)dot(n.x,y,2.6,tipColor(id),' class="endmark"')
      }
      if(circle){
        const [tx,ty]=at(n,R+band+21)
        const flip=Math.cos(th)<-1e-8
        const angle=th*deg+(flip?180:0)
        text(0,5.7,compactLabel(id,n.n),fontSize,ink,weight,flip?'end':'start',
             ` class="tiptext" transform="translate(${f(tx)} ${f(ty)}) rotate(${f(angle)})"`)
        return
      }
      const base=y+5.7
      text(1197,base,id,19,ink,weight)
      if(!n.tip){
        text(1341,base,'—',17,gray,500,'end')
        text(1518,base,'外群',16,gray,500,'end')
        return
      }
      const tip=d.tips[id]
      text(1341,base,fmt(n.n),18,ink,weight,'end')
      text(1403,base,tip.nMut,18,gray,500,'end')
      const miss=100*(tip.nN+tip.nGap)/g.length
      text(1518,base,miss.toFixed(1),18,miss>50?'#ab3d26':gray,500,'end')
    }
    lines.push('<g class="branches">')
    for(const n of nodes.slice(1)){
      const p=by[n.p]
      const [x,y]=circle?at(n,p.r):[p.x,n.y]
      n.start=[x,y]
      const id=n.id
      const name=id==='REF'?'REF · 样本参考外群':`${id}   ${fmt(n.n)} 个细胞   ${support(n)}${n.partner?'  / 对应 '+n.partner:''}`
      const w=n.tip?width(n.n):id==='REF'?2.6:1.9
      const kind=n.tip?'tip':id==='REF'?'ref':'internal'
      const color=n.tip?tipColor(id):id==='REF'?ref:!n.s||!paired?'#506b80':n.partner?shared:unique
      lines.push(`<g id="${id}" data-b="${id}" class="branch ${kind}"${interactive?` style="--w:${w}px"`:''} data-cells="${n.n}" data-degree="${n.kids.length}"><title>${esc(name)}</title>`)
      line(x,y,n.x,n.y,color,w,id==='REF'?' class="edge" stroke-dasharray="8 4"':' class="edge"')
      if(n.kids.length>2)dot(n.x,n.y,3.7,color,' class="fork"')
      if(interactive){
        line(x,y,n.x,n.y,'transparent',Math.max(11,w),' class="hit"')
        if(!circle && !n.kids.length) rect(1128,n.y-13,W-1147,26,'transparent',0,' class="hit"')
      }
      if(!n.kids.length) terminal(n)
      lines.push('</g>')
    }
    lines.push('</g>')
    dot(root.x,root.y,4.8,ink,' stroke="white" stroke-width="1.3"')

    const marked=nodes.filter(n=>n.mark && labels!=='none' && (labels!=='high'||n.strong))
    placeLabels(marked,nodes,{circle,cx,cy,R,y0,ylast,W,H})
    lines.push('<g class="support">')
    for(const n of marked){
      const {x,y,w}=n.label
      const endX=Math.max(x-w/2+2,Math.min(n.x,x+w/2-2)),endY=Math.max(y-10,Math.min(n.y,y+10))
      line(n.x,n.y,endX,endY,n.strong?ink:'#607885',1.3,` class="leader${n.strong?' strong':''}"`)
    }
    for(const n of marked){
      const {x,y,w}=n.label
      lines.push(`<g class="badge${n.strong?' strong':''}" data-b="${n.id}" data-support="${n.s}"><title>${n.id} · ${n.s}</title>`)
      dot(n.x,n.y,4.4,n.strong?ink:'#607885',' stroke="white" stroke-width="1.2"')
      rect(x-w/2,y-12,w,24,n.strong?ink:'white',5,` stroke="${n.strong?ink:'#607885'}" stroke-width="1.1"`)
      text(x,y+6.3,n.s,18,n.strong?'white':ink,700,'middle')
      lines.push('</g>')
    }
    lines.push('</g>')
    const title=`${g.sample} · ${g.analysis_celltype} · ${target(g.target)} · ${cut(g.threshold)} · ${methodName(g.method)} · ${circle?'圆形树':'矩形树'}${g.fold?' · '+g.criterion:''}`
    const markup=`<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${esc(title)}" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family="DejaVu Sans, Noto Sans CJK SC, Microsoft YaHei, sans-serif" fill="${ink}">
<title>${esc(title)}</title>
<desc>末端色条为各类型的成员比例。末端枝宽等于 2.1 加 1.4 乘以细胞数的自然对数。内部枝等宽。REF 为外群。</desc>
<rect width="${W}" height="${H}" fill="white"/>
${lines.join('\n')}
</svg>\n`
    return {markup,W,H,top,cx,cy,R,band,left,right,xscale,dy,y0,ylast,...m}
  }
  return {draw,model,layouts,esc,fmt,cut,target,width,state,methodName,support}
})()
if(typeof module!=='undefined') module.exports=Tree
