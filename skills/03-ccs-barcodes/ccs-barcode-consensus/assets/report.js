"use strict";
const el=id=>document.getElementById(id);
const data=JSON.parse(el("data").textContent);
const all=data.records, grades=data.grades;
const unique=xs=>Array.from(new Set(xs));
const sum=(xs,f=x=>x)=>xs.reduce((s,x)=>s+(f(x)||0),0);
const fmt=n=>Number.isFinite(n)?n.toLocaleString("zh-CN",{maximumFractionDigits:2}):"NA";
function pct(n,d){
  if(!Number.isFinite(n)||!d)return "NA";
  const p=100*n/d;
  if(p>0&&p<0.01)return p.toPrecision(2)+"%";
  if(p>99.99&&n<d)return ">99.99%";
  return p.toFixed(2)+"%";
}
const txt=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
const metricNames={reads:"每细胞 reads",umis:"每细胞 UMI",umi_depth:"每 UMI 的 reads",clusters_per_umi:"每 UMI 的一级簇",coverage:"基础覆盖率",multi_coverage:"多 UMI 覆盖率",strong_coverage:"强支持覆盖率"};
const methods={fast:"fast · 两层投票",cluster_based:"cluster_based · 聚类",previous:"previous · 事件投票"};
function options(id,entries){
  const elem=el(id), last=elem.value;
  elem.replaceChildren(...entries.map(([val,label])=>new Option(label,val)));
  if(entries.some(([v])=>last===v))elem.value=last;
}
function optionsByTarget(){
  const rows=all.filter(r=>r.target===el("target").value);
  options("sample",[["","全部样本"],...unique(rows.map(r=>r.sample)).map(x=>[x,x])]);
}
function nc(r,k){return r.counts[k]||0}
const cards=(id,items)=>el(id).innerHTML=items.map(([a,b,c])=>'<div class="card"><span>'+txt(a)+'</span><b>'+txt(b)+'</b><span>'+txt(c)+'</span></div>').join("");
const noData='<p>当前筛选没有可评估数据。</p>';
function table(id,headers,rows){
  el(id).innerHTML=rows.length?'<div class="scroll"><table><thead><tr>'+headers.map(x=>"<th>"+txt(x)+"</th>").join("")+
    "</tr></thead><tbody>"+rows.map(row=>"<tr>"+row.map(x=>typeof x==="object"?
        '<td style="background:'+x.bg+'">'+x.html+"</td>":"<td>"+txt(x)+"</td>").join("")+"</tr>").join("")+"</tbody></table></div>":noData;
}
const shade=(n,d)=>d?"rgba(0,133,119,"+(0.45*Math.sqrt(n/d))+")":"#edf1f2";
const colored=(n,d)=>({bg:shade(n,d),html:fmt(n)});
const sampleLink=k=>({bg:"#f4f8f8",html:'<button class="samplelink" data-sample="'+txt(k)+'">'+txt(k)+'</button>'});
function bars(id,entries,total){
  el(id).innerHTML=entries.map(([label,n])=>'<div class="bar"><span>'+txt(label)+'</span><span class="track"><i style="width:'+(total?100*n/total:0)+'%"></i></span><span>'+fmt(n)+'</span><span>'+pct(n,total)+'</span></div>').join("");
}
function histogram(id,rs,gs,metric){
  const bins=data.bins[metric].map((label,i)=>[label,sum(rs,r=>sum(gs,g=>r.distribution[g][metric][i]))]);
  bars(id,bins,sum(bins,b=>b[1]));
}
function overview(rs){
  const n=k=>sum(rs,r=>nc(r,k)), total=n("cells"), pass=n("passed"), included=n("included");
  const tier=g=>sum(rs,r=>r.profile[g].cells);
  const g=el("grade").value;
  cards("summary",[
    ["白名单细胞",fmt(total),rs.length+" 个样本 · 当前靶标"],
    ["获码细胞",fmt(pass),pct(pass,total)+" 占白名单"],
    ["纳入后获码率",pct(pass,included),fmt(included)+" 个有纳入读段的细胞"],
    g?["所选等级 · "+g,fmt(tier(g)),pct(tier(g),total)+" 占白名单"]:
      ["A + B 级",fmt(tier("A")+tier("B")),pct(tier("A")+tier("B"),pass)+" 占获码细胞"]]);
  bars("funnel",[["白名单",total],["匹配 ≥1 read",n("matched")],["纳入 ≥1 read",included],["基础共识",pass],["A + B 级",tier("A")+tier("B")],["A级",tier("A")]],total);
  const reason={no_matched_reads:"没有匹配",no_eligible_reads:"读段筛选后为空",no_effective_sites:"没有有效区"};
  if(rs[0].method==="previous")Object.assign(reason,{no_coverage:"没有合格覆盖",low_coverage:"覆盖不足",ambiguous:"事件冲突"});
  else {
    if(rs[0].method==="cluster_based")reason.tied_largest="最大簇并列";
    reason.no_supported_bases="无合格碱基";
  }
  bars("reasons",Object.entries(reason).map(([k,s])=>[s,sum(rs,r=>r.status[k])]),total-pass);
  table("recovery",["样本","有效 bp","白名单","匹配","纳入","获码","回收率",...grades],rs.map(r=>[sampleLink(r.sample),fmt(r.upstream.effective_bases),
    ...["cells","matched","included","passed"].map(k=>fmt(nc(r,k))),pct(nc(r,"passed"),nc(r,"cells")),
    ...grades.map(g=>colored(r.profile[g].cells||0,nc(r,"cells")))]));
  const samples=new Set(rs.map(x=>x.sample)), libs=new Set(rs.map(x=>x.library));
  table("cross",["样本","输入靶标","并集","匹配任一","获码任一","任一占比","交集","获码全部","全部占比"],
    data.cross.filter(x=>x.method===rs[0].method&&samples.has(x.sample)).map(r=>[r.sample,r.targets,fmt(r.whitelist_union),fmt(r.matched_any),fmt(r.any),pct(r.any,r.whitelist_union),fmt(r.whitelist_intersection),fmt(r.all),pct(r.all,r.whitelist_intersection)]));
  table("flow",["文库","阶段","Reads","占前一步","占原始"],data.flow.filter(x=>libs.has(x.library)).map(x=>[x.library,x.stage,fmt(+x.reads),pct(+x.step_fraction,1),pct(+x.raw_fraction,1)]));
  const ann=data.annotations.filter(x=>x.target===rs[0].target&&x.method===rs[0].method&&samples.has(x.sample));
  el("annotated").hidden=!data.annotations.length;
  table("annotations",["样本","层级","标签","已注释","匹配","获码","回收率","SNV","定向替换"],ann.map(x=>[x.sample,x.level,x.label,x.whitelist_annotated,x.matched,x.passed,pct(+x.passed,+x.whitelist_annotated),x.snvs,x.lineage]));
}
function quality(rs,gs,profile){
  const n=k=>sum(rs,r=>profile(r,k));
  cards("qualitycards",[
    ["当前层细胞",fmt(n("cells")),"有纳入读段 "+fmt(n("included"))],
    ["纳入 reads",fmt(n("n_reads")),"补救匹配 "+pct(n("rescued_reads"),n("n_reads"))],
    ["原始 UMI",fmt(n("n_umis")),"单 UMI 细胞 "+fmt(n("single_umi_cells"))],
    ["仅补救读段支持",fmt(n("rescue_only_sites")),"按已判碱基计"]]);
  histogram("hist",rs,gs,el("metric").value);
  const previous=rs[0].method==="previous";
  const categories={S3:"S3 · 强支持",S2:"S2 · 多 UMI",S1R:"S1R · 单组深读"};
  Object.assign(categories,previous?
    {S1:"S1 · 其余弱支持",REF:"REF · 参考回填",deleted:"接受的删除",conflict:"冲突掩码",unobserved:"无覆盖"}:
    {S1C:"S1C · 多簇",unobserved:"缺少合格观测",no_unit_vote:"一级无多数",no_majority:"细胞无多数",low_support:"支持不足"});
  const support=Object.entries(categories).map(([k,v])=>[v,n(k)]);
  bars("support",support,sum(support,v=>v[1]));
  table("molecules",["样本","纳入细胞","精确 reads","补救 reads","UMI","单 UMI 细胞","极端扩增细胞","冲突位点"],
    rs.map(r=>[r.sample,...["included","exact_reads","rescued_reads","n_umis","single_umi_cells","extreme_amplification","umi_conflict_sites"].map(k=>fmt(profile(r,k)))]));
  el("clusterbox").hidden=rs[0].method!=="cluster_based";
  el("eventbox").hidden=!previous;
  if(previous){
    el("eventNote").textContent="覆盖门槛为有效区的 "+pct(data.previous.min_covered_frac,1)+"，含合格删除覆盖。下表按当前置信层统计，含因冲突或低覆盖而未交付的候选序列。插入、删除和冲突数均按事件计。REF 指没有同碱基实测 UMI 支持的参考回填。";
    table("events",["样本","接受事件","其中插入","其中删除","冲突事件","REF 位点"],
      rs.map(r=>[r.sample,...["n_accepted_variants","n_insertions","n_deletions","n_conflicting_variants","REF"].map(k=>fmt(profile(r,k)))]));
  }
  table("clusters",["样本","拆簇 UMI","UMI 内并列","一级簇","细胞簇","最大簇并列细胞","含全 N 成员","缺少完整见证","诊断门槛未过"],
    rs.map(r=>[r.sample,...["split_umis","tied_umis","n_umi_clusters","n_cell_clusters","ties","all_N_members","no_full_witness","qc_gate_failed"].map(k=>fmt(profile(r,k)))]));
}
function variants(rs,gs,profile){
  const n=k=>sum(rs,r=>profile(r,k)), pass=n("passed");
  cards("variantcards",[
    ["获码细胞",fmt(pass),"包含已判且零事件的细胞"],
    ["替换事件",fmt(n("snvs")),pct(n("snvs_cells"),pass)+" 的细胞有 SNV"],
    ["C→T 与 G→A",fmt(n("lineage")),"携带细胞 "+fmt(n("lineage_cells"))],
    ["弱支持替换",fmt(n("weak_snvs")),rs[0].method==="previous"?"S1R 或 S1":"S1R 或 S1C"]]);
  histogram("burdenChart",rs,gs,el("burden").value);
  const totals=data.labels.map((l,i)=>[0,1].map(k=>sum(rs,r=>sum(gs,g=>
    g!=="Fail"&&Number.isFinite(r.spectrum[g][i][k])?r.spectrum[g][i][k]:0))));
  const fold=el("fold").value==="6";
  bars("spectrum",data.labels.map((label,i)=>[label,totals[i][0]]).slice(fold?12:0,fold?18:12),n("snvs"));
  const metric=el("scale").value==="rates";
  const values=totals.map(([v,d])=>d?(metric?1e6*v/d:v):NaN);
  const max=Math.max(1,...values.slice(18,114).filter(Number.isFinite));
  const contexts=data.labels.slice(18,34).map(l=>l[0]+"·"+l.at(-1));
  const sbs=data.labels.slice(12,18).map((sub,j)=>[sub,...contexts.map((_,i)=>{
    const k=18+j*16+i, v=values[k], [n,d]=totals[k];
    const title=data.labels[k]+"　"+fmt(n)+" / "+fmt(d);
    return {bg:"transparent",html:'<button data-sbs="'+k+'" title="'+txt(title)+'" style="background:'+shade(v,max*(d>0))+'">'+
      (!d?"–":metric&&v>=1000?Math.round(v/1000)+"k":fmt(Math.round(v)))+'</button>'};
  })]);
  table("sbs",["5′·3′",...contexts],sbs);
  el("sbsdetail").textContent="灰色表示无机会，0 表示有机会但没有事件。未分类 "+fmt(totals[114][0])+" 个事件。";
  el("sbs").onclick=e=>{
    if(!e.target.dataset.sbs)return;
    const k=+e.target.dataset.sbs, [v,d]=totals[k];
    el("sbsdetail").textContent=data.labels[k]+"　"+fmt(v)+" 个事件 / "+fmt(d)+" 次覆盖机会　每百万机会 "+fmt(1e6*v/d);
  };
  const direction=el("direction").value;
  const hot=rs.flatMap(r=>r.hotspots[direction].map(x=>[r.sample,...x])).sort((a,b)=>b[3]-a[3]);
  table("hot",["样本","原坐标","样本参考","携带细胞","可判细胞","频率"],hot.map(([sample,pos,base,n,d])=>[sample,
    {bg:"white",html:'<button data-pos="'+pos+'" data-focus="'+txt(sample)+'">'+pos+'</button>'},base,fmt(n),fmt(d),pct(n,d)]));
  siteView(rs);
  table("sharing",["样本","可评估细胞","零事件","非空组合数","单细胞组合数","共享组合内细胞"],
    rs.map(r=>[r.sample,...["cells","zero","distinct_nonempty","singletons","cells_in_shared"].map(k=>fmt(r.combinations[el("combo").value][k]))]));
}
function compare(rs){
  const [a,b]=el("pair").value.split(",");
  const group=data.comparisons.filter(c=>c.method_a===a&&c.method_b===b&&rs.some(r=>r.target===c.target&&r.sample===c.sample));
  if(!group.length)return;
  const n=k=>sum(group,c=>c[k]);
  cards("comparecards",[
    ["两法均通过",fmt(n("both")),"分母为同靶标细胞"],
    ["仅 "+a,fmt(n("a_only")),"按细胞去重"],
    ["仅 "+b,fmt(n("b_only")),"按细胞去重"],
    ["共同碱基冲突率",pct(n("discordant_bases"),n("common_bases")),fmt(n("discordant_bases"))+" / "+fmt(n("common_bases"))]]);
  el("strongNote").textContent="在双方均为 S3 的 "+fmt(n("joint_S3_bases"))+" 个细胞位点中，有 "+
    fmt(n("joint_S3_discordant"))+" 个碱基冲突（"+pct(n("joint_S3_discordant"),n("joint_S3_bases"))+
    "）。S3 代表该方法内的支持强度。请结合逐位点证据和投票规则核对差异。";
  table("strongSites",["样本","双方 S3","碱基冲突","其中定向冲突","冲突细胞","冲突率"],
    group.slice().sort((a,b)=>(b.joint_S3_discordant||0)-(a.joint_S3_discordant||0)).map(r=>
      [sampleLink(r.sample),...["joint_S3_bases","joint_S3_discordant","joint_S3_lineage_discordant",
        "joint_S3_conflict_cells"].map(k=>fmt(r[k]||0)),pct(r.joint_S3_discordant||0,r.joint_S3_bases||0)]));
  el("transitionNote").textContent="行是 "+a+"，列是 "+b+"。底色表示行内比例。";
  table("transitions",[a+" ↓",...grades],grades.map(g=>{
    const vals=grades.map(h=>n(g+"_to_"+h));return [g,...vals.map(v=>colored(v,sum(vals)))];
  }));
  table("differences",["样本","均通过","仅 "+a,"仅 "+b,"均未过","冲突细胞","仅掩码不同","无共同位点","定向冲突位点","定向可比位点"],
    group.map(r=>[r.sample,...["both","a_only","b_only","neither","discordant_cells","mask_only_cells","no_overlap","discordant_lineage","comparable_lineage"].map(k=>fmt(r[k]||0))]));
}
function downloads(rs){
  const link=path=>'<a download href="'+txt(path)+'">'+txt(path.split("/").at(-1))+'</a>';
  el("qlinks").innerHTML=data.qc.map(name=>link("qc/"+name)).join("");
  el("links").innerHTML=rs.map(r=>'<details '+(rs.length===1?"open":"")+'><summary>'+txt([r.sample,r.target,r.method].join(" · "))+'</summary><div class="links">'+r.downloads.map(link).join("")+'</div></details>').join("");
  const p=data.params, v=data.previous, method=rs[0].method;
  const notes=["每库使用上游样本参考、有效 BED、谱系位点及质量门槛 Q≥"+unique(rs.map(r=>r.min_base_quality)).join("、")+"。纳入"+(data.grade_filter==="G1"?"细胞精确匹配":"全部匹配")+"。估计参考时排除的高深度 UMI 仍可参与共识。"];
  if(method==="previous"){
    notes.push(
      "previous 在 UMI 和细胞两层分别按事件投票。定向 C→T、G→A 的支持权重为 "+v.lineage_weight+"，加权比例至少 "+pct(v.lineage_min_frac,1)+"。其他替换及插入、删除的比例至少 "+pct(v.other_min_frac,1)+"。分母只含覆盖锚点的 reads 或 UMI。",
      "细胞层每个变异还需至少一个含 ≥"+v.strong_umi_min_reads+" 条纳入 reads 的支持 UMI，或 ≥"+v.weak_min_umis+" 个支持 UMI。覆盖 ≥"+pct(v.min_covered_frac,1)+" 且无接受事件冲突才获码。覆盖按有效区并集计算，包含合格删除跨度。",
      "覆盖但未接受替换或删除的位置保留样本参考。REF 表示缺少直接支持的参考回填，S1 为其余弱支持位点。两层投票明细包含未通过事件。主 FASTA 在删除处写 N，分子 FASTA 应用插入和删除。");
  }else{
    if(method==="cluster_based")notes.push(
      "按样本参考 C/G 定向投影，组内两状态各占至少 "+pct(p.marker_fraction,1)+" 作为判别位点。N 只用于兼容。按一级簇数选择唯一最大集合，同一 UMI 在各位点的可判簇平分一票。",
      "聚类诊断记录最大簇 reads ≥"+p.qc_min_cluster_reads+"、reads 占比 ≥"+pct(p.qc_min_read_fraction,1)+"、一级簇占比 ≥"+pct(p.qc_min_cluster_fraction,1)+" 是否同时满足。三项仅用于质控。S1C 依赖多簇支持。");
    notes.push("两层均取实测碱基票的严格多数。获胜碱基至少有 "+p.min_support_units+" 个支持"+(method==="fast"?" UMI":"一级簇")+"，或某支持单位内至少有 "+p.min_support_reads+" 条同位同碱基合格 reads。");
  }
  notes.push(
    "S3 至少 "+p.strong_umis+" 个原始 UMI 一致支持，S2 至少 "+p.multi_umis+" 个且未达 S3。S1R 未达 S2，但有单组至少 "+p.min_support_reads+" 条同位同碱基合格 reads。",
    "按有效区长度的 "+pct(p.coverage,1)+" 对获码细胞分层。A级的 S3 位点达到覆盖要求，B级为 S2 + S3 达标，C级为基础覆盖达标，D级仅部分可判。Fail 不进入替换分母。",
    "主 FASTA 保持原坐标。谱系编码 0 为样本参考，1 为 C→T 或 G→A，N 含未判和其他替换。INDEL 不进入替换统计。汇总图按当前选择池化计数，不能用于跨样本推断。");
  el("rules").innerHTML=notes.map(x=>"<p>"+txt(x)+"</p>").join("");
}
function render(){
  const method=el("method").value, target=el("target").value, sample=el("sample").value, grade=el("grade").value;
  const rs=all.filter(r=>r.method===method&&r.target===target&&(!sample||sample===r.sample));
  const gs=grade?[grade]:grades;
  const profile=(r,k)=>sum(gs,g=>r.profile[g][k]);
  const flags=rs.filter(r=>r.upstream.reference_status!=="ok");
  el("warning").innerHTML=flags.length?'<p>参考复核 · '+flags.length+' 个样本存在参考支持不足、无匹配或无有效区。'+
    txt(flags.slice(0,4).map(r=>r.sample+" ("+r.upstream.reference_status+")").join("、"))+(flags.length>4?" …":"")+'</p>':"";
  for(const panel of ["quality","variants"])el(panel).querySelector(".scope").textContent=
    target+" · "+(sample||"全部样本")+" · "+method+" · "+(grade||"全部等级")+"　"+(panel==="quality"?"覆盖率只统计获码细胞。":"仅统计获码细胞，替换相对各自样本参考。");
  options("metric",Object.entries(metricNames).filter(([key])=>method==="cluster_based"||key!=="clusters_per_umi"));
  overview(rs);quality(rs,gs,profile);variants(rs,gs,profile);compare(rs);downloads(rs);
}
options("target",unique(all.map(r=>r.target)).sort((a,b)=>a.localeCompare(b,"en",{numeric:true})).map(x=>[x,x]));
optionsByTarget();
options("method",unique(all.map(x=>x.method)).map(k=>[k,methods[k]]));
options("pair",unique(data.comparisons.map(c=>[c.method_a,c.method_b].join(","))).map(k=>[k,k.replace(","," × ")]));
options("grade",[["","全部等级"],...grades.map(g=>[g,g])]);
el("intro").textContent=unique(all.map(r=>r.sample)).length+" 个样本 · "+unique(all.map(r=>r.target)).length+" 个靶标 · "+unique(all.map(r=>r.library)).length+" 个文库 · "+(data.grade_filter==="G1"?"仅精确匹配":"精确及补救匹配");
document.querySelector('[data-panel="compare"]').hidden=!data.comparisons.length;
if(data.comparisons.length) el("discordances").href="qc/discordant_sites.tsv.gz";
if(data.run_label){el("runLabel").hidden=false;el("runLabel").textContent=data.run_label;}
document.addEventListener("change",e=>{
  if(e.target.id==="target")optionsByTarget();
  if(["target","method","sample","focus","direction"].includes(e.target.id))el("position").value="";
  render();
});
document.addEventListener("click",e=>{
  const item=e.target.dataset;
  if(item.panel){
    document.querySelectorAll("nav button").forEach(b=>b.classList.toggle("active",b===e.target));
    document.querySelectorAll("main section").forEach(s=>s.hidden=s.id!==item.panel);
  }else if(item.pos){
    el("focus").value=item.focus;el("position").value=item.pos;el("cohort").value="pass";
    render();el("position").scrollIntoView({block:"center"});
  }else if(item.sample){
    el("sample").value=item.sample;render();el("sample").focus();
  }
});
render();

// The sample's own reference provides the direction. Never pool coordinates across samples.
function siteView(rs){
  options("focus",rs.map(r=>[r.sample,r.sample]));
  const current=rs.find(r=>r.sample===el("focus").value);
  const {ref,scopes}=current.sites;
  const names={all:"全部纳入细胞",pass:"本法获码细胞",shared_pass:el("method").options.length===3?"三法均获码细胞":"两法均获码细胞"};
  options("cohort",Object.keys(scopes).map(s=>[s,names[s]]));
  const layers=scopes[el("cohort").value];
  const title={read:"Reads",umi:"原始 UMI",umi_cluster:"UMI 簇",cell:"细胞"};
  const direction=el("direction").value;
  const isDir=direction==="lineage", index=isDir?2:1;
  const coord=el("position");
  coord.max=ref.length;
  if(!coord.value||+coord.value>ref.length){
    const best=current.hotspots[direction][0];
    const first=ref.split("").findIndex((b,i)=>(!isDir||"CG".includes(b))&&layers.read[i*3]);
    coord.value=best?best[0]:Math.max(1,first+1);
  }
  const pos=Math.max(1,Math.min(Math.round(+coord.value),ref.length));
  coord.value=pos;
  const locus=pos-1;
  const traces=[], detail=[];
  let scale=0;
  for(const [key,flat] of Object.entries(layers)){
    const rates=[];
    for(let i=0;i<ref.length;i++){
      const d=flat[3*i], ok=d&&(!isDir||"CG".includes(ref[i]));
      const freq=ok?flat[3*i+index]/d:NaN;
      rates.push(freq);
      if(ok)scale=Math.max(scale,freq);
    }
    const d=flat[3*locus]||0, k=flat[3*locus+index]||0;
    detail.push([title[key],fmt(d),isDir&&!"CG".includes(ref[locus])?"NA":fmt(k),pct(rates[locus],1)]);
    traces.push([key,rates]);
  }
  const curves=el("curves");
  curves.replaceChildren();
  scale=scale||1;
  traces.forEach(([key,rates],idx)=>{
    const row=document.createElement("div"), canvas=document.createElement("canvas");
    row.className="trace";row.textContent=title[key];row.appendChild(canvas);curves.appendChild(row);
    canvas.width=Math.min(4096,Math.max(1200,ref.length*2));canvas.height=110;
    canvas.setAttribute("aria-label",title[key]+" 位置替换频率");
    const ctx=canvas.getContext("2d"), stride=canvas.width/ref.length;
    ctx.fillStyle="#e1e7e9";ctx.fillRect(0,0,canvas.width,canvas.height);
    const color=["#226f95","#388681","#9d6536","#274e55"][idx];
    rates.forEach((freq,i)=>{
      if(Number.isFinite(freq)){
        ctx.fillStyle="#f7fafb";ctx.fillRect(i*stride,0,Math.max(1,stride),110);
        const h=2+108*freq/scale;
        ctx.fillStyle=color;ctx.fillRect(i*stride,110-h,Math.max(1,stride),h);
      }
    });
    ctx.fillStyle="#c44928";ctx.fillRect((locus+.5)*stride-1.5,0,3,110);
    canvas.onclick=ev=>{
      const rect=canvas.getBoundingClientRect();
      coord.value=Math.floor((ev.clientX-rect.left)/rect.width*ref.length)+1;
      siteView(rs);
    };
  });
  el("siteReadout").textContent=current.sample+" · "+pos+" 位 · 样本参考 "+ref[locus]+
    "　横轴 1–"+ref.length+" bp　纵轴 0–"+pct(scale,1)+"　红线指示所选位置";
  table("siteTable",["单位","该位可判","替换单位","检出频率"],detail);
}
