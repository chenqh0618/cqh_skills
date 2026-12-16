"""Check package hashes, source coverage, hierarchy and matrix shapes, with no file mutations."""
import argparse,csv,gzip,json
import numpy as np
from ref_store import resolve,verify,read
from taxonomy import PARENT,EXCLUDED
def check(path):
    m=verify(path)
    registry=read(path/'registry.json');ids={r['id'] for r in registry}
    if len(ids)!=len(registry):raise ValueError('duplicate ID')
    models=read(path/'models.json')
    with (path/'studies.tsv').open(encoding='utf8') as stream:
        studies={r['study'] for r in csv.DictReader(stream,delimiter='\t')}
    if len(registry)!=m['records'] or len(models)==0:raise ValueError('catalogue dimensions')
    if len(studies)!=m['studies'] or studies!={r['study'] for r in registry}:raise ValueError('incomplete catalogue')
    coverage={}
    with gzip.open(path/'support.tsv.gz','rt') as inp:
        for r in csv.DictReader(inp,delimiter='\t'):
            if r['id'] not in ids:raise ValueError('support key')
            coverage[r['id']]=coverage.get(r['id'],0)+int(r['cells'])
    for r in registry:
        if not r['source'] or r['model'] not in models:raise ValueError('missing context')
        if any(PARENT[t]!=r['cellclass'] for t in r['parents']):raise ValueError('invalid parent '+r['id'])
        if r['cells'] is not None and coverage.get(r['id'],0)!=r['cells']:raise ValueError('cell counts '+r['id'])
        if set(r['positive'])&set(r['negative']):raise ValueError('gene direction conflict')
        if not r['rankable'] and not r['limit']:raise ValueError('unexplained exclusion')
    with np.load(path/'centroids.npz',allow_pickle=False) as c:
        if len(c['genes'])!=m['reference_genes'] or len(c['ids'])!=m['profiles']:raise ValueError('matrix dimensions')
        if set(c['ids'])!={r['id'] for r in registry if r['has_profile']}:raise ValueError('centroid IDs')
        if len(c['genes'])!=len(set(c['genes'])):raise ValueError('duplicate genes')
        if not np.allclose(np.nansum(c['standardized']**2,axis=1),1,atol=.0001):raise ValueError('unnormalized profile')
        for k in ('means','standardized','detection','variance'):
            if c[k].shape!=(len(c['ids']),len(c['genes'])):raise ValueError(k+' shape')
        with gzip.open(path/'centroids.tsv.gz','rt') as f:
            header=f.readline().strip().split('\t')
            if header[1:]!=list(c['ids']):raise ValueError('TSV/NPZ profile order')
            z=c['means'];genes=c['genes']
            for i,line in enumerate(f):
                parts=line.rstrip('\n').split('\t')
                if genes[i]!=parts[0] or len(parts)!=len(header):raise ValueError('TSV alignment')
                if i%211==0:
                    row=np.array([float(q) if q!='NA' else np.nan for q in parts[1:]])
                    if not np.allclose(row,z[:,i],rtol=1e-5,equal_nan=True):raise ValueError('TSV values')
            if i+1!=len(genes):raise ValueError('TSV row count')
    with np.load(path/'identity.npz',allow_pickle=False) as cl:
        if (set(cl['genes'])|set(cl.get('ec_genes',[])))&EXCLUDED:raise ValueError('heldout gene leakage')
        if not np.isfinite(cl['profiles']).all() or not np.allclose(np.linalg.norm(cl['profiles'],axis=1),1):raise ValueError('invalid prototypes')
    for group in read(path/'subtypes.json'):
        if set(group['ids'])-ids or len(group['ids'])!=len(group['enabled']):raise ValueError('subtype definitions')
    return {'version':m['version'],'studies':len(studies),'entries':len(ids),'files':len(m['files']),'valid':True}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference');p.add_argument('--version')
    a=p.parse_args();print(json.dumps(check(resolve(a.reference,a.version)),ensure_ascii=False))
