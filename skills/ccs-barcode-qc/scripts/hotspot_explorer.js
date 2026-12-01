(() => {
  'use strict';
  const root=document.querySelector('[data-hotspot-explorer]');
  const data=JSON.parse(root.querySelector('script[type="application/json"]').textContent);
  const node=id=>root.querySelector('[data-hs="'+id+'"]');
  const levels=['reads','UMI','cell'], colors=['#246692','#bf6226','#167468'];
  const fmt=n=>n.toLocaleString('en-US');
  function percent(v) {
    if (!Number.isFinite(v)) return 'NA';
    if (v>0 && v<0.000001) return '<0.0001%';
    return (100*v).toLocaleString('en-US',{maximumFractionDigits:v<.01?4:2})+'%';
  }
  function options(select,values,previous) {
    select.replaceChildren(...values.map(([value,label])=>new Option(label,value)));
    if (values.some(([v])=>v===previous)) select.value=previous;
  }
  const all=data.animals.map((_,i)=>i);
  const months=[...new Set(data.animals.map(r=>r.time))];
  const groups=data.conditions;
  let currentPos=1, views=[], focus=0, ref='', drawQueue=[];
  function menus() {
    const mode=node('grouping').value, select=node('slice'), prev=select.value;
    const choices=mode==='sample'?data.animals.map(r=>[r.sample,r.sample]):
      mode==='condition'?groups.map(g=>[g,g]):mode==='overall'?[['all','全部小鼠']]:months.map(t=>[t,t]);
    options(select,choices,prev);select.disabled=mode==='overall';
    node('coordinate').disabled=node('mutation').value==='lineage';
    node('focus-wrap').hidden=mode!=='time_condition';
  }
  function membership() {
    const mode=node('grouping').value, v=node('slice').value;
    if(mode==='time_condition') return groups.map(g=>({name:v+' · '+g,indices:all.filter(i=>data.animals[i].time===v&&data.animals[i].condition===g)}));
    const ids=mode==='overall'?all:all.filter(i=>data.animals[i][mode]===v);
    return [{name:mode==='overall'?'全部小鼠':v,indices:ids}];
  }
  function baseAt(i,j){
    return data.sample_references?data.sample_references[node('target').value][i][j]:ref[j];
  }
  function referenceAt(view,j,verbose=false){
    const comp={};for(const i of view.indices){const b=baseAt(i,j);comp[b]=(comp[b]||0)+1;}
    return Object.keys(comp).sort().map(b=>verbose?b+'×'+comp[b]:b).join('/');
  }
  function counts(i,l) {
    const ix=node('cohort').value==='pass_cells' && l<2?l+3:l;
    return data.counts[node('target').value][i][ix];
  }
  function mutationColumn() {
    return node('mutation').value==='lineage'?3:node('coordinate').value==='affected'?2:1;
  }
  function summarize(group) {
    const col=mutationColumn();
    return levels.map((_,l)=>{
      const series=Array.from({length:ref.length},()=>({covered:0,mutant:0,coveredMice:0,mutantMice:0,mean:0}));
      for(const i of group.indices){
        const [den,num]=[counts(i,l)[0],counts(i,l)[col]];
        for(let j=0;j<ref.length;j++){
          if(!den[j]) continue;
          const r=series[j];r.covered+=den[j];r.mutant+=num[j];r.coveredMice++;
          r.mutantMice+=Number(num[j]>0);r.mean+=num[j]/den[j];
        }
      }
      for(const r of series){
        r.mean=r.coveredMice?r.mean/r.coveredMice:NaN;
        r.pooled=r.covered?r.mutant/r.covered:NaN;
        r.frequency=node('weight').value==='mean'?r.mean:r.pooled;
      }
      return series;
    });
  }
  function cell(row,value) {row.insertCell().textContent=value;}
  function selectPos(pos) {
    currentPos=Math.max(1,Math.min(ref.length,Math.round(pos)||1));node('pos').value=currentPos;
    drawSelection();
  }
  function resetViews() {
    menus();ref=data.references[node('target').value];
    node('pos').max=ref.length;
    views=membership().map(group=>({...group,series:summarize(group)}));
    const focusSelect=node('focus');options(focusSelect,views.map((v,i)=>[String(i),v.name]),focusSelect.value);
    focus=Number(focusSelect.value)||0;
    const container=node('panels');container.replaceChildren();drawQueue=[];
    for(const v of views){
      const frame=document.createElement('div');frame.className='hs-panel';
      const title=document.createElement('h4');title.textContent=v.name+' · '+v.indices.length+' 只小鼠';
      const canvas=document.createElement('canvas');canvas.setAttribute('aria-label',v.name+'三层位点频率和覆盖深度');
      canvas.style.height='389px';frame.append(title,canvas);container.append(frame);
      makeClickable(canvas,53,16);drawQueue.push(()=>profile(canvas,v));
    }
    chooseFocus();
  }
  function chooseFocus(){
    focus=Number(node('focus').value)||0;
    const selected=views[focus];
    const l=Number(node('layer').value);
    const rowsEligible=j=>selected.indices.some(i=>'CG'.includes(baseAt(i,j))&&counts(i,l)[0][j]>0);
    const filtered=selected.series[l].map((r,j)=>({r,pos:j+1})).filter(({r,pos})=>
      Number.isFinite(r.frequency)&&(node('mutation').value!=='lineage'||rowsEligible(pos-1)));
    filtered.sort((a,b)=>b.r.frequency-a.r.frequency||a.pos-b.pos);
    const top=node('ranking');top.replaceChildren();
    for(const {r,pos} of filtered.slice(0,20)){
      const row=top.insertRow(),td=row.insertCell(),btn=document.createElement('button');
      btn.type='button';btn.textContent=pos;btn.onclick=()=>selectPos(pos);td.append(btn);
      for(const v of [referenceAt(selected,pos-1),percent(r.frequency),fmt(r.mutant)+' / '+fmt(r.covered),
                      r.mutantMice+' / '+r.coveredMice])cell(row,v);
    }
    if(!filtered.length){const td=top.insertRow().insertCell();td.colSpan=5;td.textContent='当前选择无可排名的覆盖位点';}
    node('rank-scope').textContent=selected.name+' · '+levels[l]+' · 有覆盖的适用位点 '+fmt(filtered.length)+' 个';
    selectPos(currentPos);
  }
  function canvas2d(canvas,height){
    const w=Math.max(260,Math.floor(canvas.getBoundingClientRect().width));
    const dpr=Math.min(2,window.devicePixelRatio||1);
    canvas.width=Math.round(w*dpr);canvas.height=Math.round(height*dpr);
    const ctx=canvas.getContext('2d');ctx.scale(dpr,dpr);ctx.fillStyle='white';ctx.fillRect(0,0,w,height);
    ctx.font='12px system-ui, sans-serif';return [ctx,w];
  }
  function ticks(ctx,L,R,y){
    ctx.fillStyle='#475b56';ctx.textAlign='center';
    const tickValues=[1,...Array.from({length:Math.floor((ref.length-1)/250)},(_,i)=>(i+1)*250),ref.length];
    for(const p of tickValues){const x=L+(p-1)*(R-L)/(ref.length-1);ctx.fillText(String(p),x,y);}
    ctx.textAlign='left';
  }
  function line(ctx,x1,y1,x2,y2,col){
    ctx.strokeStyle=col;ctx.beginPath();ctx.moveTo(x1,y1);ctx.lineTo(x2,y2);ctx.stroke();
  }
  function makeClickable(canvas,left,right){
    function position(event){
      const rect=canvas.getBoundingClientRect(),width=rect.width-left-right;
      return Math.max(1,Math.min(ref.length,1+Math.round((event.clientX-rect.left-left)*(ref.length-1)/width)));
    }
    canvas.onclick=e=>selectPos(position(e));
    canvas.onmousemove=e=>{const p=position(e);canvas.title=p+' bp（单击查看计数）';};
  }
  function profile(canvas,view){
    const [ctx,w]=canvas2d(canvas,389),L=53,R=w-16;
    const at=j=>L+j*(R-L)/(ref.length-1);
    const maxDepth=Math.max(1,...views.flatMap(v=>v.series.map(layer=>layer.reduce((m,r)=>Math.max(m,r.covered),0))));
    const exp=Math.max(1,Math.ceil(Math.log10(1+maxDepth)));
    view.series.forEach((series,l)=>{
      const top=15+l*88, bottom=top+62;
      ctx.fillStyle=colors[l];ctx.textAlign='left';ctx.fillText(levels[l],L+4,top-3);
      [0,.5,1].forEach(f=>{const y=bottom-62*f;line(ctx,L,y,R,y,'#dee7e3');ctx.fillStyle='#53645d';ctx.textAlign='right';ctx.fillText(Math.round(100*f)+'%',L-4,y+3);});
      ctx.textAlign='left';
      for(let j=0;j<ref.length;j++){
        const r=series[j],x=at(j);
        if(!r.covered){ctx.fillStyle='#c4c9c5';ctx.fillRect(x,bottom-1,1,3);}
        else if(r.frequency>0) line(ctx,x,bottom,x,bottom-62*r.frequency,colors[l]);
      }
    });
    const bottom=347,top=290;
    ctx.fillStyle='#354840';ctx.fillText('覆盖数',2,top-9);
    for(let e=0;e<=exp;e+=Math.ceil(exp/3)){
      const y=bottom-(bottom-top)*e/exp;
      line(ctx,L,y,R,y,'#dee7e3');ctx.fillStyle='#53645d';ctx.textAlign='right';
      ctx.fillText(e===0?'0':'10^'+e,L-4,y+3);
    }ctx.textAlign='left';
    view.series.forEach((layer,l)=>{
      ctx.strokeStyle=colors[l];ctx.beginPath();
      layer.forEach((r,j)=>{const y=bottom-(bottom-top)*Math.log10(1+r.covered)/exp;
        if(j)ctx.lineTo(at(j),y);else ctx.moveTo(at(j),y);});
      ctx.stroke();
    });
    ctx.setLineDash([3,3]);line(ctx,at(currentPos-1),12,at(currentPos-1),bottom,'#773d59');ctx.setLineDash([]);
    ticks(ctx,L,R,369);ctx.fillStyle='#364c43';ctx.textAlign='center';ctx.fillText('参考坐标（bp）',(R+L)/2,386);
  }
  function heatmap() {
    const v=views[focus], l=Number(node('layer').value),col=mutationColumn();
    const canvas=node('heat'),rowH=15,h=18+rowH*v.indices.length+30;
    canvas.style.height=h+'px';
    const [ctx,w]=canvas2d(canvas,h),L=76,R=w-16,dx=(R-L)/ref.length;
    const colorscale=node('heat-legend');
    colorscale.textContent=v.name+' · '+levels[l]+' · 灰色为无覆盖，白色为 0，深青色为 100%（平方根色阶）';
    v.indices.forEach((i,r)=>{
      const y=13+r*rowH;
      ctx.fillStyle='#34483e';ctx.textAlign='right';ctx.fillText(data.animals[i].sample,L-5,y+11);ctx.textAlign='left';
      const series=counts(i,l);
      for(let j=0;j<ref.length;j++){
        const den=series[0][j],num=series[col][j],f=den?Math.sqrt(num/den):0;
        ctx.fillStyle=den?'rgb('+[255-235*f,255-150*f,255-156*f].map(Math.round).join(',')+')':'#c4c9c5';
        ctx.fillRect(L+j*dx,y,dx+.18,rowH-1);
      }
    });
    const x=L+(currentPos-1)*dx;line(ctx,x,11,x,h-31,'#89374e');
    ticks(ctx,L,R,h-8);makeClickable(canvas,L,16);
  }
  function drawSelection(){
    const j=currentPos-1, v=views[focus];
    node('site-title').textContent=node('target').value+' · 位点 '+currentPos+' · 参考组成 '+referenceAt(v,j,true)+
      (node('mutation').value==='lineage'&&!v.indices.some(i=>'CG'.includes(baseAt(i,j)))?'（非 lineage 靶碱基）':'');
    const stats=node('site-stats');stats.replaceChildren();
    for(const g of views){g.series.forEach((layer,l)=>{
      const r=layer[j], row=stats.insertRow();
      [g.name,levels[l],percent(r.mean),percent(r.pooled),fmt(r.mutant)+' / '+fmt(r.covered),r.mutantMice+' / '+r.coveredMice].forEach(x=>cell(row,x));
    });}
    const per=node('animal-stats');per.replaceChildren();
    for(const i of v.indices){
      const row=per.insertRow();cell(row,data.animals[i].sample+(data.sample_references?' · REF '+baseAt(i,j):''));
      for(let l=0;l<3;l++){
        const d=counts(i,l), den=d[0][j],num=d[mutationColumn()][j];
        cell(row,percent(den?num/den:NaN)+' · '+fmt(num)+' / '+fmt(den));
      }
    }
    for(const draw of drawQueue)draw();heatmap();
  }
  options(node('target'),Object.keys(data.references).sort((a,b)=>a.localeCompare(b,undefined,{numeric:true})).map(t=>[t,t]),'HMF9');
  ['target','cohort','grouping','slice','mutation','weight','coordinate'].forEach(k=>node(k).addEventListener('change',resetViews));
  node('layer').onchange=chooseFocus;node('focus').onchange=chooseFocus;node('pos').onchange=()=>selectPos(+node('pos').value);
  node('prev').onclick=()=>selectPos(currentPos-1);node('next').onclick=()=>selectPos(currentPos+1);
  let resizeTimer;window.addEventListener('resize',()=>{clearTimeout(resizeTimer);resizeTimer=setTimeout(drawSelection,120);});
  currentPos=data.initial_position;
  resetViews();
})();
