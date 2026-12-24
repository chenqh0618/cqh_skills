#!/usr/bin/env python3
"""Evaluate comparable integration spaces and native partitions on a fixed cell set."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import shutil
import tempfile
from time import perf_counter

import numpy as np
import pandas as pd
from sklearn import set_config
from sklearn.metrics import adjusted_rand_score

from evaluation_metrics import (UNKNOWN, check_markers, check_partition, evaluate_space, evaluate_state,
                                nearest, screen_partition, seed_stability, topology, within_unit_graphs)
from strategy_decisions import summarize

def memory_use():
    try:
        import resource
    except ImportError:
        return {"peak_rss_kib":None,"rss_note":"not available on this platform"}
    divisor=1024 if sys.platform=="darwin" else 1
    return {"peak_rss_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/divisor,
            "largest_child_rss_kib":resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/divisor}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))

def write_json(path, data):
    Path(path).write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf-8")

def read_table(path, **kwargs):
    return pd.read_csv(path,sep="\t",keep_default_na=False,dtype=str,**kwargs)

def indexed(path):
    a=read_table(path)
    require("cell_id" in a and a.cell_id.ne("").all() and a.cell_id.is_unique,f"{path}: cell_id must be unique and nonempty")
    return a.set_index("cell_id")

def match_ids(source,target,name):
    require(source.is_unique and len(source)==len(target),f"{name}: duplicate IDs or length mismatch")
    pos=source.get_indexer(target)
    require((pos>=0).all(),f"{name}: cell IDs do not match metadata")
    return pos

class Input:
    def __init__(self,manifest):
        self.base=manifest.parent
        config=read_json(manifest)
        self.cfg={"k":20,"seed":1234,"panel_cap":200,"panel_limit":20000,"full_partition_limit":100,"full_space_limit":12,"asw_cap":4000,"min_cells":20,"min_units":3,
                  "unknown":["","unknown","ambiguous"],"condition":[],"states":[],"markers":{},
                  "f1_tolerance":0.01,"rho_tolerance":0.01,**config}
        cfg=self.cfg
        require(all(isinstance(cfg[k],int) and cfg[k]>0 for k in ("k","panel_cap","panel_limit","full_partition_limit","full_space_limit","asw_cap","min_cells","min_units")),"positive integer limits required")
        require(all(np.isfinite(cfg[k]) and cfg[k]>=0 for k in ("f1_tolerance","rho_tolerance")),"invalid practical tolerance")
        raw=indexed(self.base/cfg["cells"])
        self.reference=None
        if "mouse_lung_reference" in cfg:
            from reference_bridge import attach
            self.reference=attach(cfg,self.base,raw)
        self.ids=raw.index.copy()
        self.md=raw.reset_index()
        md=self.md
        for target,default in [("unit",""),("label",""),("parent","all")]:
            key=cfg.get(target)
            if key:
                require(key in raw,f"missing metadata column {key}")
                md[target]=raw[key].to_numpy()
            else:md[target]=default
        require(not cfg.get("unit") or md.unit.ne("").all(),"missing independent-unit ID")
        require(not cfg.get("label") or cfg.get("reference_kind") in ["external","independent","internal"],"declare reference_kind for label")
        md.loc[md.label.isin(cfg["unknown"]),"label"]=UNKNOWN
        known=md[md.label!=UNKNOWN]
        require(known.parent.ne("").all() and known.groupby("label").parent.nunique().le(1).all(),"a reference label requires a unique parent")
        self.parents=known.drop_duplicates("label").set_index("label").parent.to_dict()
        fields=list(cfg["condition"])+list(cfg.get("sample_strata",[]))+list(cfg["states"])+list(cfg["markers"].values())
        if cfg.get("state_type_column"):fields.append(cfg["state_type_column"])
        con=cfg.get("contrast")
        if con:
            require(con["test"]!=con["control"],"contrast arms must differ")
            fields += [con["group"],*con.get("strata",[])]
        for f in fields:require(f in md and md[f].ne("").all(),f"missing design or signal field: {f}")
        for f in [*cfg["states"],*cfg["markers"].values()]:
            md[f]=md[f].astype(np.float64)
            require(np.isfinite(md[f]).all(),f"nonfinite signal: {f}")
        if con and cfg.get("unit"):
            for f in [con["group"],*con.get("strata",[])]:
                require(md.groupby("unit")[f].nunique().max()==1,f"contrast field varies within independent unit: {f}")
        if cfg.get("panel_ids"):
            ids=read_table(self.base/cfg["panel_ids"],usecols=["cell_id"]).cell_id
            self.panel=self.ids.get_indexer(ids)
            require(len(ids)>0 and ids.is_unique and (self.panel>=0).all(),"invalid panel IDs")
        else:
            rng=np.random.default_rng(cfg["seed"])
            groups=md.groupby(["unit",*cfg.get("sample_strata",[])],sort=True).indices
            draws=[rng.choice(x,min(len(x),cfg["panel_cap"]),replace=False) for x in groups.values()]
            if sum(map(len,draws))>cfg["panel_limit"]:
                rng.shuffle(draws)
                order=np.concatenate([[a[i] for a in draws if len(a)>i] for i in range(max(map(len,draws)))])
                self.panel=np.sort(order[:cfg["panel_limit"]])
            else:self.panel=np.sort(np.concatenate(draws))
        if cfg.get("asw_panel_ids"):
            ids=read_table(self.base/cfg["asw_panel_ids"],usecols=["cell_id"]).cell_id
            index=pd.Index(md.iloc[self.panel].cell_id).get_indexer(ids)
            require(ids.is_unique and 0<len(ids)<=cfg["asw_cap"] and (index>=0).all(),"invalid ASW panel IDs or cap")
            require(md.iloc[self.panel[index]].label.ne(UNKNOWN).all(),"ASW panel includes unlabelled cells")
            cfg["_asw_panel"]=index
        self.spaces=cfg["spaces"]
        require(isinstance(self.spaces,list) and self.spaces,"no spaces supplied")
        self.parts={}
        keys=set()
        for sp in self.spaces:
            require(isinstance(sp["id"],str) and sp["id"] and sp["id"] not in keys,"duplicate or empty space ID")
            keys.add(sp["id"])
            if sp.get("status","completed")=="failed":
                require(bool(sp.get("reason")),"failed space needs reason")
                continue
            require(sp.get("status","completed")=="completed" and isinstance(sp.get("params"),dict),"completed space requires parameters")
            for p in sp.get("partitions",[]):
                require(isinstance(p["id"],str) and p["id"] and p["id"] not in self.parts and p["id"] not in keys,"duplicate or empty partition ID")
                require(np.isfinite(float(p["resolution"])),"invalid resolution")
                self.parts[p["id"]]=(sp,p)
        require(not set(self.parts)&keys,"space and partition IDs overlap")
        if cfg.get("baseline") is not None:require(cfg["baseline"] in keys,"unknown baseline space")
        known_spaces={sp["id"] for sp in self.spaces if sp.get("status","completed")=="completed"}
        require(set(cfg.get("space_detail_ids",[]))<=known_spaces,"unknown or failed deep-evaluation space")
        for key in cfg.get("detail_ids",[]):require(key in self.parts,f"unknown detail partition {key}")
        self._label_path=None
        self._label_frame=None

    def coordinates(self,sp):
        path=self.base/sp["coordinates"]
        dims=sp.get("dimensions")
        if path.suffix==".npy":
            a=np.load(path,mmap_mode="r",allow_pickle=False)
            ix=pd.Index(read_table(self.base/sp["coordinate_ids"],usecols=["cell_id"]).cell_id)
            require(a.ndim==2 and a.shape[0]==len(ix),"coordinate sidecar dimension mismatch")
            order=match_ids(ix,self.ids,path)
            require(dims is None or (isinstance(dims,int) and 0<dims<=a.shape[1]),"invalid coordinate dimension count")
            a=a[order[self.panel],:dims]
        else:
            f=indexed(path)
            order=match_ids(f.index,self.ids,path)
            require(dims is None or (isinstance(dims,list) and len(dims)==len(set(dims)) and set(dims)<=set(f.columns)),"invalid coordinate columns")
            a=f.iloc[order[self.panel]][dims or list(f)].to_numpy(dtype=float)
        require(a.ndim==2 and a.shape[1]>0 and np.isfinite(a).all(),f"invalid high-dimensional coordinates: {path}")
        return a

    def labels(self,spec):
        path=self.base/spec["path"]
        if self._label_path!=path:
            a=indexed(path);order=match_ids(a.index,self.ids,path)
            self._label_frame=a.iloc[order]
            self._label_path=path
        v=self._label_frame[spec["column"]].to_numpy()
        require((v!="").all(),f"missing partition label: {spec}")
        return v

def native_partitions(inp, p, original, out, index):
    """Replay the exact saved graph and verify the original partition before using repeats."""
    from scipy.sparse import load_npz
    from scanpy_fit import graph_leiden
    from scanpy_input import digest, id_hash
    spec = p["native_scanpy"]
    path = inp.base / spec["graph"]
    require(spec["cell_order_sha256"] == id_hash(inp.ids), "native graph cell order mismatch")
    require(spec["graph_sha256"] == digest(path), "native graph checksum mismatch")
    graph = load_npz(path)
    require(graph.shape == (len(original), len(original)), "graph and cell count differ")
    seeds = [int(p["seed"]), *map(int, spec["seeds"])]
    require(len(set(seeds)) == len(seeds) and len(seeds) >= 2, "invalid native seeds")
    labels = {str(seed): graph_leiden(graph, p["resolution"], seed, spec["n_iterations"]) for seed in seeds}
    require(adjusted_rand_score(original, labels[str(seeds[0])]) == 1,
            "native original-seed replay disagrees with saved partition")
    destination = out / "native_partitions"
    destination.mkdir(exist_ok=True)
    pd.DataFrame(labels, index=inp.ids).to_csv(destination / f"partition_{index}.tsv.gz", sep="\t", index_label="cell_id")
    return labels

def run(manifest,out,screen=False):
    set_config(working_memory=128)
    start=perf_counter(); inp=Input(manifest); cfg=inp.cfg
    md=inp.md; panel=md.iloc[inp.panel].reset_index(drop=True)
    rows=[]; summaries={}; info={}; statuses=[]
    def emitter(candidate):
        def emit(metric,value,scope="summary",reason="",**meta):
            if isinstance(meta.get("stratum"),dict):
                meta["stratum"]=json.dumps(meta["stratum"],sort_keys=True,ensure_ascii=False)
            value=float(value)
            rows.append(dict(candidate=candidate,metric=metric,scope=scope,value=value,
                             reason=reason if np.isfinite(value) else reason or "undefined on this support",**meta))
            if scope=="summary" and np.isfinite(value):summaries.setdefault(candidate,{})[metric]=value
        return emit
    baseline=next((s for s in inp.spaces if s["id"]==cfg.get("baseline") and s.get("status","completed")=="completed"),None)
    lookup = {s["id"]: s for s in inp.spaces if s.get("status", "completed") == "completed" and not s.get("graph_only")}
    graph_cache = {}
    def compare_topology(sp, x, emit):
        key = sp.get("baseline", cfg.get("baseline"))
        if not cfg["states"] or screen or key not in lookup:
            return
        if key not in graph_cache:
            graph_cache[key] = within_unit_graphs(inp.coordinates(lookup[key]), panel, cfg)
        if graph_cache[key]:
            topology(x, panel.unit.to_numpy(), graph_cache[key], cfg["k"], emit)
    large=len(inp.parts)>cfg["full_partition_limit"]
    available_spaces=list(lookup.values())
    staged=screen or len(available_spaces)>cfg["full_space_limit"] or "space_detail_ids" in cfg
    for sp in inp.spaces:
        key=sp["id"]
        if sp.get("status")=="failed":
            statuses.append(dict(candidate=key,stage="failed",reason=sp["reason"]));continue
        info[key]=dict(kind="space",record=sp.get("record"),params=sp["params"],family=sp.get("family",key))
        info[key]["baseline"] = sp.get("baseline", cfg.get("baseline"))
        if sp.get("graph_only"):
            info[key]["kind"] = "graph"
            statuses.append(dict(candidate=key, stage="graph_only", reason="No corrected Euclidean coordinates"))
        else:
            x=inp.coordinates(sp);emit=emitter(key)
            evaluate_space(x,panel,cfg,inp.parents,emit)
            evaluate_state(x,panel,dict(cfg,contrast=None) if staged else cfg,emit)
            if not staged:compare_topology(sp, x, emit)
            statuses.append(dict(candidate=key,stage="evaluated",reason=""))
        for p in sp.get("partitions",[]):
            pid=p["id"];info[pid]=dict(kind="partition",space=key,record=p.get("record",sp.get("record")),
                params={**sp["params"],**p.get("params",{}),"resolution":p["resolution"]},family=info[key]["family"])
            if large:
                def compact(metric,value,scope="summary",**meta):
                    emitter(pid)("screen_"+metric,value,scope,**meta)
                screen_partition(inp.labels(p["labels"])[inp.panel],panel,cfg,inp.parents,compact)
            else:check_partition(inp.labels(p["labels"]),md,cfg,inp.parents,emitter(pid))
    deep_spaces={s["id"] for s in available_spaces}
    if staged:
        if "space_detail_ids" in cfg:
            deep_spaces=set(cfg["space_detail_ids"])
        else:
            deep_spaces=set()
            for family in {info[s["id"]]["family"] for s in available_spaces}:
                ids=[s["id"] for s in available_spaces if info[s["id"]]["family"]==family]
                deep_spaces.add(max(ids,key=lambda i:summaries.get(i,{}).get("macro_f1",-1)))
                if cfg["states"]:
                    rho={i:[r["value"] for r in rows if r["candidate"]==i and r["metric"]=="state_rho" and r["scope"]=="module" and np.isfinite(r["value"])] for i in ids}
                    deep_spaces.add(max(ids,key=lambda i:np.mean(rho[i]) if rho[i] else -2))
        deep_spaces.update(b for b in (info[i].get("baseline") for i in list(deep_spaces)) if b in lookup)
        if baseline and baseline["id"] in lookup:deep_spaces.add(baseline["id"])
        if cfg["states"] and not screen:
            for sp in available_spaces:
                if sp["id"] not in deep_spaces:continue
                x=inp.coordinates(sp);emit=emitter(sp["id"])
                if cfg.get("contrast"):
                    def effects_only(metric,value,scope="summary",**meta):
                        if metric.startswith("effect_"):emit(metric,value,scope,**meta)
                    evaluate_state(x,panel,cfg,effects_only)
                compare_topology(sp, x, emit)
    cfg["_state_spaces"]=set() if screen else deep_spaces
    for row in statuses:
        if row["stage"]=="evaluated":
            deep=row["candidate"] in deep_spaces
            row["stage"]=("shortlisted" if screen else "detailed") if deep else "screened"
    if "detail_ids" in cfg:
        selected=set(cfg["detail_ids"])
    else:
        selected=set()
        families={a["family"] for a in info.values() if a["kind"]=="partition"}
        for family in families:
            candidates=[i for i,(s,p) in inp.parts.items() if info[i]["family"]==family]
            def priority(i):return (-summaries.get(i,{}).get("screen_macro_f1" if large else "macro_f1",-1),float(inp.parts[i][1]["resolution"]),i)
            selected.add(min(candidates,key=priority))
        if baseline and baseline.get("partitions"):
            selected.add(min((p["id"] for p in baseline["partitions"]),key=priority))
    for pid in inp.parts:
        statuses.append(dict(candidate=pid,stage=("shortlisted" if screen else "detailed") if pid in selected else "screened",reason=""))
    if not screen:
        for sp in inp.spaces:
            todo=[p for p in sp.get("partitions",[]) if p["id"] in selected]
            if not todo:continue
            known=np.flatnonzero(panel.label.to_numpy()!=UNKNOWN)
            nn=None
            if not sp.get("graph_only") and len(known)>cfg["k"]:
                x=inp.coordinates(sp)
                nn=nearest(x,known,known,cfg["k"],True)
            for p in todo:
                emit=emitter(p["id"]);c=inp.labels(p["labels"])
                if large:check_partition(c,md,cfg,inp.parents,emit)
                if nn is not None:
                    cl=c[inp.panel];y=panel.label.to_numpy()
                    diff=((cl[nn]==cl[known,None]) & (y[nn]!=y[known,None])).mean(axis=1)
                    for label in np.unique(y[known]):
                        ix=y[known]==label
                        emit("neighborhood_confusion",diff[ix].mean(),"label",label=label,cells=int(ix.sum()))
                seeds={str(p.get("seed","original")):c}
                if p.get("native_scanpy"):
                    require(not p.get("repeats"),"choose saved repeats or native Scanpy replay")
                    seeds=native_partitions(inp,p,c,out,list(inp.parts).index(p["id"]))
                for seed,spec in p.get("repeats",{}).items():
                    require(seed not in seeds,"duplicate clustering seed")
                    seeds[seed]=inp.labels(spec)
                seed_stability(seeds,emit)
                if len(seeds)>1 and md.label[md.label!=UNKNOWN].nunique()>=2 and md.unit.nunique()>=2:
                    from evaluation_metrics import classification, partition_map
                    y,u=md.label.to_numpy(),md.unit.to_numpy()
                    valid=y!=UNKNOWN
                    for seed,labels in seeds.items():
                        def seeded(metric,value,scope="summary",**extra):
                            if metric=="macro_f1" and scope=="summary":
                                emit("seed_f1",value,"seed",seed=seed,**extra)
                        pred=partition_map(labels,y,u)
                        classification(y[valid],pred[valid],u[valid],inp.parents,cfg,seeded)
                if cfg["markers"] and md.label.ne(UNKNOWN).any() and md.unit.nunique()>1:
                    from evaluation_metrics import partition_map
                    pred=partition_map(c,md.label.to_numpy(),md.unit.to_numpy())
                    check_markers(md,pred,cfg["markers"],inp.parents,emit)
    metrics=pd.DataFrame(rows,columns=list(dict.fromkeys(["candidate","metric","scope","value","reason"]+[k for row in rows for k in row])))
    metrics.to_csv(out/"metrics.tsv.gz",sep="\t",index=False,na_rep="NA",float_format="%.12g")
    pd.DataFrame(statuses).to_csv(out/"coverage.tsv",sep="\t",index=False)
    panel[["cell_id","unit","label","parent"]].to_csv(out/"evaluation_cells.tsv.gz",sep="\t",index=False)
    report=summarize(metrics,info,selected if not screen else set(),cfg,panel,len(md))
    if screen:report["notes"]=["本次仅运行初筛，入围项见覆盖表，尚未复核换种子和条件效应。",*report["notes"]]
    report["links"]=[{"label":"评价指标与逐样本数值","path":"metrics.tsv.gz"},{"label":"按用途建议","path":"recommendations.tsv"},{"label":"候选覆盖","path":"coverage.tsv"},{"label":"固定评价面板","path":"evaluation_cells.tsv.gz"}]
    if inp.reference and not screen and available_spaces:
        from reference_report import assess
        assess(inp,panel,report,info,out)
    write_json(out/"evaluation.json",report)
    rec=[]
    for task in report["tasks"]:
        if not task["rows"]:rec.append(dict(task=task["title"],status="证据不足",reason=task["note"]))
        for row in task["rows"]:
            rec.append({"task":task["title"],"reason":task["note"],**{k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in row.items()}})
    pd.DataFrame(rec).to_csv(out/"recommendations.tsv",sep="\t",index=False)
    measurement={"seconds":perf_counter()-start,**memory_use(),
                 "manifest_sha256":hashlib.sha256(manifest.read_bytes()).hexdigest(),"screen_only":screen}
    write_json(out/"resources.json",measurement)
    return measurement

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest",type=Path);p.add_argument("--out",required=True,type=Path)
    p.add_argument("--screen-only",action="store_true",help="Write inexpensive assessments and the shortlist for native re-seeding")
    a=p.parse_args();dst=a.out.absolute()
    if dst.exists():p.error(f"output already exists; choose a new run directory: {dst}")
    dst.parent.mkdir(parents=True,exist_ok=True)
    temp=Path(tempfile.mkdtemp(prefix="."+dst.name+".",dir=dst.parent))
    try:
        result=run(a.manifest.absolute(),temp,a.screen_only)
        os.rename(temp,dst)
        print(json.dumps(result))
    except (ValueError,KeyError,TypeError,OSError) as e:
        p.exit(1,f"evaluation failed: {e}\n")
    finally:
        if temp.exists():shutil.rmtree(temp)
if __name__=="__main__":main()
