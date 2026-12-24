// Two independent selectors share the frozen RGB data, zoom and the current embedding.
function createReferencePanel(index, loader, redraw, go) {
  const el=(tag,text='')=>{const node=document.createElement(tag);node.textContent=text;return node;};
  const get=id=>document.getElementById(id);
  if(index.explorer) {
    const a=el('a','打开离线参考目录 ↗');
    a.href=index.explorer;a.id='ref-catalogue';a.target='_blank';a.rel='noopener';a.style.color='#096e67';
    get('description').append('　',a);
  }
  const levels={L1:'L1 · 谱系',L2:'L2 · 稳定类型',QC:'置信度和拒识',Source:'单来源诊断',L3:'L3 · 连续评分',Subtype:'L3 · 互斥亚型'};
  const grades={author:'作者标签',paper:'文献签名',atlas:'图谱',candidate:'重建候选'};
  const kinds={state:'状态',subtype:'亚型',program:'程序',transition:'过渡状态'};
  const tracks=new Map(index.tracks.map(t=>[t.id,t]));
  const recordSpaces=new Map(Object.entries(index.space_map||{}).flatMap(([space,ids])=>ids.map(id=>[id,space])));
  const colors=['#007a78','#dd7132','#5759aa','#b53267','#459b42','#3686cc','#a6871a','#8d53ae','#4b6276','#cc4750','#458875','#8f6048','#375abb','#ba479e','#83ac2e','#a05432','#186384','#5b994a','#b84529','#405f55','#80528d','#2cabbc'];
  const groupColor=(t,i)=>['unknown','不适用','outside','unresolved'].includes(t.categories[i])?'#bec9cd':colors[i%colors.length];
  const sideUI={};
  function fill(node,pairs,value) {
    node.replaceChildren();
    for(const [key,title] of pairs) {
      const opt=el('option',title);opt.value=key;node.append(opt);
    }
    if(pairs.some(x=>x[0]===value))node.value=value;
    node.disabled=!pairs.length;
  }
  for (const s of ['left','right']) {
    const canvas=get(s+'-canvas'),block=el('div'),legend=el('div');
    block.className='ref-tools';legend.className='ref-key';
    block.hidden=true;legend.hidden=true;
    canvas.closest('figure').before(block);
    canvas.after(legend);
    const ui=sideUI[s]={block,legend};
    function control(key,title,tag='select',wide=false) {
      const label=el('label',title),item=el(tag);label.append(item);block.append(label);
      item.id=s+'-ref-'+key;label.htmlFor=item.id;
      if(wide)label.className='ref-wide';
      ui[key]=item;
      return item;
    }
    control('layer','参考层级 · v'+index.version);
    const query=control('q','检索原名、别名或基因','input');
    query.type='search';query.placeholder='如 Krt8、AT2 或 GSE…';
    control('model','处理模型');control('study','研究');
    control('parent','父类型');control('grade','证据来源');
    control('track','着色条目','select',true);
    const note=el('div');note.className='ref-note ref-wide';block.append(note);ui.note=note;
    const best=el('div');best.className='ref-best ref-wide';block.append(best);ui.best=best;
    const detail=el('details');detail.className='ref-wide';block.append(detail);ui.detail=detail;
    fill(ui.layer,Object.entries(levels).filter(([key])=>index.tracks.some(t=>t.layer===key)),'L2');
    for(const control of [ui.layer,ui.model,ui.study,ui.grade,ui.parent,ui.q,ui.track]){
      control.addEventListener(control===ui.q?'input':'change',()=>{
        if(control===ui.layer) {query.value='';ui.model.value='';ui.study.value='';ui.parent.value='';ui.grade.value='';}
        if(control===ui.model) {ui.study.value='';ui.parent.value='';ui.grade.value='';}
        if(control===ui.study) {ui.parent.value='';ui.grade.value='';}
        if(control!==ui.track)sync(s);
        ui.population=null;
        redraw(s);
      });
    }
    sync(s,'L2');
  }
  let wait=0;
  function align(){
    cancelAnimationFrame(wait);
    wait=requestAnimationFrame(()=>{
      const blocks=[sideUI.left.block,sideUI.right.block];
      for(const b of blocks)b.style.marginBottom='8px';
      if(window.innerWidth<=900||blocks.some(b=>b.hidden))return;
      const bottoms=blocks.map(b=>b.getBoundingClientRect().bottom);
      blocks.forEach((b,i)=>b.style.marginBottom=(8+Math.max(...bottoms)-bottoms[i])+'px');
    });
  }
  window.addEventListener('resize',align);
  for(const ui of Object.values(sideUI))ui.detail.addEventListener('toggle',align);
  function sync(s,key=null) {
    const ui=sideUI[s],selected=tracks.get(key);
    if (selected){ui.layer.value=selected.layer;ui.q.value='';}
    const l3=['L3','Subtype'].includes(ui.layer.value);
    let options=index.tracks.filter(t=>t.layer===ui.layer.value);
    for(const field of ['model','study','parent','grade']){
      ui[field].parentElement.hidden=!l3;
      if(!l3)continue;
      const values=t=>field==='parent'?t.parents:[t[field]];
      const list=[...new Set(options.flatMap(values))].sort();
      const names=field==='model'?index.models:field==='grade'?grades:{};
      const target=selected?(field==='parent'?'':selected[field]):ui[field].value;
      fill(ui[field],[['','全部 · '+list.length],...list.map(v=>[v,names[v]||v])],target);
      if (ui[field].value)options=options.filter(t=>values(t).includes(ui[field].value));
    }
    const words=ui.q.value.trim().toLowerCase().split(/\s+/);
    options=options.filter(t=>{
      const text=[t.name,t.original,t.dataset,t.study,t.id,t.grade,kinds[t.kind],index.models[t.model],
                  ...(t.aliases||[]),...(t.parents||[]),...(t.positive||[]),...(t.negative||[])].join(' ').toLowerCase();
      return words.every(w=>text.includes(w));
    });
    fill(ui.track,options.map(t=>[t.id,l3?[t.name,t.dataset,grades[t.grade],kinds[t.kind]].join(' · '):t.name]),key||ui.track.value);
    if(!options.length)fill(ui.track,[['','没有匹配的条目']],'');
    ui.track.disabled=!options.length;
  }
  function explain(ui,t,current){
    const parts=[t.method==='UCell'?t.caption.replace('UCell 正向 − 负向','UCell 正向'):t.caption];
    if (t.layer==='L3')parts.unshift(index.models[t.model]+' / '+t.study+' / '+grades[t.grade]+' / '+(t.parents.join('、')||'无统一父类'));
    if(t.limit)parts.push('仅供查阅 · '+t.limit);
    if(!t.categories)parts.push(t.valid?'有效 '+t.valid.toLocaleString()+' 个细胞，使用固定色阶':'当前 RNA 特征覆盖不足，缺值保留为灰色');
    ui.note.textContent=parts.filter(Boolean).join('　');
    ui.best.replaceChildren();
    ui.best.hidden=!t.ranks?.length;
    if(t.ranks?.length){
      const rank=t.ranks.find(v=>v.population===ui.population)||t.ranks[0];
      if(t.ranks.length>1) {
        const pop=el('select');pop.setAttribute('aria-label','排名适用类型');
        fill(pop,t.ranks.map(z=>[z.population,z.population]),rank.population);ui.best.append(pop);
        pop.onchange=()=>{ui.population=pop.value;explain(ui,t,current)};
      } else ui.best.append(el('span',rank.population));
      const values=rank.values,space=recordSpaces.get(current),r=values[space];
      const choices=Object.keys(values).sort((a,b)=>values[a][0]-values[b][0]||a.localeCompare(b));
      const winner=choices[0];
      ui.best.append(el('span',r?rank.metric+' '+r[1].toFixed(3)+' · 第 '+r[0]+' / '+choices.length+' 位':'当前空间无共同支持'));
      const button=el('button',values[winner][1]<=0?'查看最高相关':'定位组内首位');
      button.type='button';button.title=winner;button.onclick=()=>go(index.space_map[winner][0]);ui.best.append(button);
    }
    ui.detail.hidden=!t.dataset;ui.detail.replaceChildren();
    if(t.dataset){
      ui.detail.append(el('summary','来源、处理条件与签名'));
      ui.detail.append(el('p',[t.dataset,t.original,t.id].filter(Boolean).join(' · ')));
      if(t.aliases?.length)ui.detail.append(el('p','别名　'+t.aliases.join(' · ')));
      if(t.support?.length){
        const table=el('table');
        for(const a of [['处理组','时间','细胞','分组','单位'],...t.support]){
          const row=el('tr');
          for(const v of a)row.append(el(table.children.length?'td':'th',String(v)));
          table.append(row);
        }
        ui.detail.append(table);
      }else if(t.layer==='L3')ui.detail.append(el('p','无逐细胞分组证据，保留来源定义。'));
      if(t.positive?.length)ui.detail.append(el('p','正向　'+t.positive.join(' ')));
      if(t.negative?.length)ui.detail.append(el('p','负向　'+t.negative.join(' ')));
    }
  }
  async function draw(side,id,embedding,active){
    const ui=sideUI[side],t=tracks.get(ui.track.value);
    ui.legend.replaceChildren();
    if(!t){ui.note.textContent='可清空检索词或放宽筛选条件。';ui.detail.hidden=ui.best.hidden=true;throw Error('没有匹配条目。');}
    explain(ui,t,id);align();
    const [coords,block]=await Promise.all([loader.load(index.coordinates[id][embedding]),loader.load(t.url)]);
    if(!active())return;
    const xy=loader.positions(coords);
    const canvas=get(side+'-canvas');
    paint(canvas,xy,block.data,t,ui.legend);
    const label=[id,embedding,t.name,t.dataset,t.grade?grades[t.grade]:''].filter(Boolean).join(' · ');
    canvas.hidden=false;canvas.setAttribute('aria-label','放大 '+label);
    get(side+'-caption').textContent=label;
    get(side+'-loading').hidden=true;
  }

  function paint(canvas,xy,data,t,legend){
    const n=index.n_cells,cat=t.categories;
    if (data.byteLength!==n*(cat?2:4))throw Error('细胞数与数据长度不符。');
    const w=1024,side=956;
    canvas.width=w;canvas.height=1110;
    const ctx=canvas.getContext('2d');
    if(!ctx)throw Error('需要支持 Canvas 的浏览器');
    ctx.fillStyle='white';ctx.fillRect(0,0,w,1110);
    ctx.fillStyle='#173944';ctx.font='600 34px system-ui,sans-serif';ctx.textAlign='center';
    ctx.fillText(t.name,w/2,40,w-28);
    const point=n<20000?6:n<60000?5:4;
    const draw=i=>ctx.fillRect(32+Math.round(side*xy.xs[i]),51+Math.round(side*xy.ys[i]),point,point);
    const groups=cat?cat.map(()=>[]):Array.from({length:257},()=>[]);
    let paint;
    if (cat){
      for(let i=0;i<n;i++){
        const k=data.getUint16(2*i,true);
        if(!groups[k])throw Error('类别索引越界。');
        groups[k].push(i);
      }
      paint=cat.map((_,i)=>groupColor(t,i));
      const order=cat.map((_,i)=>i).sort((a,b)=>t.counts[b]-t.counts[a]);
      for(const k of order){
        if(groups[k].length!==t.counts[k])throw Error('类别计数不一致。');
        const swatch=el('i');swatch.style.background=paint[k];
        const txt=el('span',cat[k]+' '+t.counts[k].toLocaleString());txt.prepend(swatch);legend.append(txt);
      }
      ctx.fillStyle='#435b65';ctx.font='26px system-ui,sans-serif';
      ctx.fillText(index.scope+'  ·  '+n.toLocaleString()+' cells  ·  '+cat.length+' categories',512,1066,983);
      order.sort((a,b)=>Number(paint[b]==='#bec9cd')-Number(paint[a]==='#bec9cd'));
      for(const k of order){ctx.fillStyle=paint[k];for(const cell of groups[k])draw(cell)}
    }else{
      const [lo,hi]=t.limits;
      const stops=lo<0&&hi>0?[[41,77,160],[144,182,223],[230,235,236],[243,152,84],[154,33,50]]:
                    [[219,230,235],[143,204,200],[38,159,157],[32,104,149],[53,36,111]];
      paint=Array.from({length:256},(_,i)=>{
        const p=i/255*4,k=Math.min(3,Math.floor(p));
        return 'rgb('+stops[k].map((v,j)=>Math.round(v+(p-k)*(stops[k+1][j]-v))).join(',')+')';
      });
      for(let i=0;i<n;i++){
        const score=data.getFloat32(4*i,true);
        const k=!Number.isFinite(score)?256:hi===lo?128:Math.max(0,Math.min(255,Math.round((score-lo)*255/(hi-lo))));
        groups[k].push(i);
      }
      ctx.fillStyle='#c8cdd1';for(const i of groups[256])draw(i);
      let order=Array.from({length:256},(_,i)=>i);
      if(lo<0&&hi>0)order.sort((a,b)=>Math.abs(a-127.5)-Math.abs(b-127.5));
      for(const k of order){ctx.fillStyle=paint[k];for(const i of groups[k])draw(i)}
      if(t.valid && hi>lo){
        for(let i=0;i<256;i++){ctx.fillStyle=paint[i];ctx.fillRect(256+2*i,1033,2,21);}
        ctx.font='25px system-ui,sans-serif';ctx.fillStyle='#324e58';
        for(const v of [0,.5,1])ctx.fillText((lo+v*(hi-lo)).toFixed(3),256+512*v,1085);
      }else{
        ctx.fillStyle='#435b65';ctx.font='26px system-ui,sans-serif';ctx.fillText(t.valid?'常量 '+lo.toFixed(3):'无有效分数',512,1066);
      }
    }
  }
  return {draw,visible(s,on){sideUI[s].block.hidden=sideUI[s].legend.hidden=!on;align();},
          mirror(from,to){
            const ui=sideUI[from];
            sideUI[to].population=ui.population;
            if(ui.track.value)sync(to,ui.track.value);
          },
          select(s,key,population){sideUI[s].population=population||null;sync(s,key);}};
}
