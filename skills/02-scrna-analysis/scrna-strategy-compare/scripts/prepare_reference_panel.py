"""Collect fixed RNA scores, masked identities and aligned 2D coordinates for a portable viewer."""
from pathlib import Path
import argparse, hashlib, json
import pandas as pd
import numpy as np
from reference_bridge import reference,verified_mapping,digest,protect_output

def read(path,**kw):return pd.read_csv(path,sep='\t',keep_default_na=False,low_memory=False,**kw)

def emit(out,x,dtype):
    raw=np.ascontiguousarray(x,dtype=dtype).tobytes()
    key=hashlib.sha256(raw).hexdigest()+'.bin'
    target=out/key
    if not target.exists() or digest(target)!=target.stem:
        tmp=target.with_suffix('.part')
        tmp.write_bytes(raw);tmp.replace(target)
    return key

def coordinates(view_table,cells,out):
    view_table=Path(view_table)
    table=read(view_table,dtype=str)
    if not len(table) or table.duplicated(['record','embedding']).any():raise ValueError('Expected distinct record and embedding')
    coords={}
    for key,group in table.groupby('path'):
        frame=read(view_table.parent/key,dtype={'cell_id':str},float_precision='round_trip').set_index('cell_id')
        if not frame.index.is_unique or len(frame)!=len(cells) or not cells.isin(frame.index).all():
            raise ValueError('2D coordinate cells differ from query: '+key)
        frame=frame.loc[cells]
        for (x,y),rows in group.groupby(['x','y']):
            values=frame[[x,y]].to_numpy(dtype='f8').T
            if x==y or not np.isfinite(values).all() or not np.ptp(values,axis=1).max()>0:raise ValueError('Invalid coordinates '+key)
            binary=emit(out,values,'<f8')
            for r in rows.itertuples():coords.setdefault(r.record,{})[r.embedding]=binary
    return coords

def prepare(folder,pack,out,scope='',views=None,rankings=None,space_map=None):
    import anndata as ad
    protect_output(pack,out)
    qc=verified_mapping(folder,pack)
    if qc.get('scope') and scope!=qc['scope']:raise ValueError('Panel scope differs from mapping')
    out.mkdir(parents=True,exist_ok=True)
    frame=read(folder/'assignments.tsv.gz',dtype={'cell_id':str}).set_index('cell_id')
    if not frame.index.is_unique or len(frame)!=qc['cells']:raise ValueError('Invalid query row IDs')
    ids=frame.index
    reg={r['id']:r for r in json.loads((pack/'registry.json').read_text())}
    models=json.loads((pack/'models.json').read_text())
    support=read(pack/'support.tsv.gz')
    support={k:g[['arm','time','cells','blocks','unit_kind']].values.tolist() for k,g in support.groupby('id')}
    tracks=[]
    def cat(key,name,layer,seq,caption='',lookup=None,**extra):
        labels,levels=pd.factorize(seq,sort=True)
        if (labels<0).any() or len(levels)>65535:raise ValueError('Invalid category value')
        names=[(lookup or {}).get(z,z) for z in levels]
        tracks.append(dict(id=key,name=name,layer=layer,categories=names,counts=np.bincount(labels).tolist(),
            caption=caption,file=emit(out,labels,'<u2'),**extra))
    def numeric(key,name,layer,v,caption='',**extra):
        x=np.asarray(v,dtype='f4')
        if np.isinf(x).any():raise ValueError('Infinite score')
        a=x[np.isfinite(x)]
        limits=np.quantile(a,[.01,.99]).tolist() if len(a) else [0.,0.]
        if len(a) and limits[0]==limits[1]:limits=[float(a.min()),float(a.max())]
        if len(a) and limits[0]<0<limits[1]:
            radius=max(abs(t) for t in limits);limits=[-radius,radius]
        tracks.append(dict(id=key,name=name,layer=layer,limits=limits,valid=len(a),
            caption=caption,file=emit(out,x,'<f4'),**extra))
    primary=frame.reference_label if not scope else frame.reference_label.where(frame.reference_parent==scope,'unknown')
    cat('L2','稳定类型 · 主评价','L2',primary,'跨研究校准通过，且符合分析范围。灰色为拒识或不适用。')
    cat('L1','谱系 · 四大类','L1',frame.l1,'由 RNA 独立评估的谱系。')
    cat('L2_all','含单研究暂定类型','L2',frame.l2,'包含单研究校准的暂定标签及可能的跨谱系标签，仅供核查。')
    cat('tier','最相似类型的证据等级','QC',frame.tier,'证据等级不等同于细胞通过拒识阈值。')
    cat('reason','身份判定依据','QC',frame.reference_reason.where(
        frame.reference_parent.isin([scope,'unknown']) if scope else np.ones(len(frame),bool),'outside_scope'))
    for key,title in [('agreement','可比较来源一致率'),('comparable_studies','可比较的研究数'),('l1_similarity','L1 相似度'),('l1_gap','L1 前两名分差'),('l2_gap','L2 前两名分差'),('l2_calibration_ppv','L2 校准集精确率')]:
        caption={'agreement':'仅统计覆盖该类型且有可比较同类的来源。灰色表示无可比较来源。',
                 'l2_calibration_ppv':'标签层面的校准结果，不能解释为单个细胞的后验概率。',
                 'l2_gap':'同一谱系前两名之差。内皮使用逻辑回归输出，其余使用相关系数。',
                 'l1_gap':'最高分与其他谱系最高分之差。'}.get(key,'')
        numeric(key,title,'QC',pd.to_numeric(frame[key],errors='coerce'),caption)
    for name in sorted(k for k in frame if k.endswith('_top') and k.startswith('GSE')):
        cat('study:'+name,name[:-4]+' · 最近类型','Source',frame[name],'单来源原型的最高相似类型，未经拒识，仅供比较。')
    with np.load(folder/'identity_scores.npz',allow_pickle=False) as f:
        if not ids.equals(pd.Index(f['cells'])):raise ValueError('Identity cells out of order')
        scores=f['values']
        genes=f['genes']
    tax=read(pack/'taxonomy.tsv').set_index('l2').l1.to_dict()
    for i,k in enumerate(genes):
        if k in ['Similarity','L2_score','L1_margin','L2_margin']:continue
        layer='L1' if k in set(tax.values()) else 'L2'
        vals=scores[:,i]
        desc='来源平衡的原型相关性'
        if layer=='L2' and tax.get(k)=='Endothelial':
            vals=np.where(frame.l1_top=='Endothelial',vals,np.nan)
            desc='仅在预测谱系为内皮时显示细分模型分数。'
        numeric('identity:'+k,k+' · '+('谱系分数' if layer=='L1' else '类型分数'),layer,vals,desc)
    ranks={}
    space_map=space_map or {}
    if rankings is not None:
        rankings=Path(rankings)
        for table,typ,metric in [('state_by_signal.tsv.gz','score','rho'),('subtypes.tsv','call','value')]:
            if not (rankings/table).is_file():continue
            result=pd.read_csv(rankings/table,sep='\t')
            for g,items in result.groupby(['id','population'] if typ=='score' else ['comparison']):
                key=g[0] if typ=='score' else 'subtype:'+g[0]
                pop=g[1] if typ=='score' else g[0].split('|')[-1]
                by_space={t.space:[int(t.rank),round(float(getattr(t,metric)),5)] for t in items.itertuples()
                          if t.space in space_map and np.isfinite(getattr(t,metric))}
                if by_space:
                    ranks.setdefault(key,[]).append(dict(population=pop,metric='ρ' if typ=='score' else 'F1',values=by_space))
    a=ad.read_h5ad(folder/'states.h5ad',backed='r')
    try:
        if not ids.equals(a.obs_names) or a.uns['registry_sha256']!=digest(pack/'registry.json'):
            raise ValueError('RNA score order or reference changed')
        if 'manifest_sha256' in a.uns and a.uns['manifest_sha256']!=qc['manifest_sha256']:raise ValueError('Incompatible scores')
        values=a.X[:]
        for j,k in enumerate(a.var_names):
            r=reg[k]
            meta={m:r[m] for m in ['study','model','dataset','grade','parents','kind','aliases','original','positive','negative','method','limit']}
            numeric(k,r['name'],'L3',values[:,j],
                caption=('log1p RNA' if r['method']=='gene' else 'UCell 正向 − 负向')+' · '+r['source'],
                **meta,support=support.get(k,[]),ranks=ranks.get(k,[]))
    finally:a.file.close()
    calls=read(folder/'subtypes.tsv.gz',dtype=str)
    for key,group in calls.groupby('comparison'):
        m,d,g,p=key.split('|')
        if not group.cell_id.is_unique or not group.cell_id.isin(ids).all():raise ValueError('Subtype IDs do not match')
        options=group.set_index('cell_id').call.reindex(ids,fill_value='outside')
        rel=reg[group.top.iloc[0]]
        lookup={k:reg[k]['name'] for k in set(options)-{'unknown','outside'}}
        lookup['outside']='不适用'
        cat('subtype:'+key,p+' · 互斥亚型','Subtype',options,'仅显示研究内互斥的亚型。灰色表示拒识或父类型不匹配。',
            lookup=lookup,study=rel['study'],model=m,dataset=d,grade=g,parents=[p],kind='subtype',ranks=ranks.get('subtype:'+key,[]))
    data=dict(format=1,n_cells=len(frame),version=qc['version'],manifest_sha256=qc['manifest_sha256'],
              scope=scope,models=models,tracks=tracks,space_map=space_map)
    if views:
        from build_explorer import build
        data['coordinates']=coordinates(views,ids,out)
        build(pack,out/'catalogue.html')
        data['catalogue_sha256']=digest(out/'catalogue.html')
    (out/'index.json').write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':')))
    return data

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mapping',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--scope',choices=['Epithelial','Endothelial','Immune','Stromal'],default='')
    p.add_argument('--views',type=Path,required=True,help='TSV of record, embedding, path, x, y and optionally space')
    p.add_argument('--rankings',type=Path);p.add_argument('--reference');p.add_argument('--version')
    a=p.parse_args();views=read(a.views,dtype=str);spaces={}
    if 'space' in views:
        for space,z in views.groupby('space'):spaces[space]=sorted(set(z.record))
    if a.rankings and not spaces:p.error('Include the space column to connect rankings')
    d=prepare(a.mapping,reference(a.reference,a.version),a.out,a.scope,a.views,a.rankings,spaces)
    print(json.dumps({'cells':d['n_cells'],'tracks':len(d['tracks']),'version':d['version']}))
