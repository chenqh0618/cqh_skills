"""Validate local, content-addressed Reference panel assets with the standard library."""
import json
import math
from pathlib import Path
import re
from urllib.parse import urlsplit

def require(ok,message):
    if not ok:raise ValueError(message)

def read_panel(path,records,delivery,*,verified_coordinates=None):
    path=Path(path)
    d=json.loads(path.read_text(encoding='utf-8'))
    n=d['n_cells']
    d.pop('explorer',None)
    if 'catalogue_sha256' in d:
        source=path.parent/'catalogue.html'
        import hashlib
        require(source.is_file() and hashlib.sha256(source.read_bytes()).hexdigest()==d['catalogue_sha256'],'Missing or stale reference catalogue')
        d['explorer']=delivery.url(source)
    require(type(n) is int and n>0 and d.get('format')==1,'Invalid reference panel header')
    require(isinstance(d['version'],str) and re.fullmatch('[a-f0-9]{64}',d['manifest_sha256']),'Invalid reference version')
    def asset(filename,expected):
        require(isinstance(filename,str) and re.fullmatch(r'[0-9a-f]{64}\.bin',filename),'Expected a reference data block')
        source=path.parent/filename
        require(source.is_file() and source.stat().st_size==expected,'Invalid reference length '+filename)
        return delivery.gene_script(source)
    expected={rec['id']:set(rec['views']) for rec in records if rec.get('status','completed')=='completed'}
    coords=d.get('coordinates') if verified_coordinates is None else verified_coordinates
    require(isinstance(coords,dict) and set(coords)==set(expected),'Reference panel must cover all completed records')
    d['coordinates']={}
    for record,views in coords.items():
        require(set(views)==expected[record],f'Reference embedding mismatch: {record}')
        d['coordinates'][record]=({k:asset(v,16*n) for k,v in views.items()} if verified_coordinates is None else views)
    require(isinstance(d.get('models'),dict),'Expected reference models')
    spaces=d.get('space_map',{})
    flat=[rid for ids in spaces.values() for rid in ids]
    require(len(flat)==len(set(flat)) and (not flat or set(flat)==set(expected)) and all(spaces.values()),'Invalid reference space links')
    tracks=d['tracks'];keys=set()
    for t in tracks:
        key=t['id']
        require(isinstance(key,str) and key and key not in keys,'Duplicate reference key')
        keys.add(key)
        require(isinstance(t['name'],str) and t['name'] and t['layer'] in {'L1','L2','Source','QC','L3','Subtype'},'Invalid reference layer')
        if t['layer'] in {'L3','Subtype'}:
            require(t['model'] in d['models'] and t['study'] and isinstance(t['parents'],list) and
                    t['grade'] in {'author','paper','atlas','candidate'},'Missing study or evidence')
        if 'categories' in t:
            require(len(t['counts'])==len(t['categories'])>0 and all(type(i) is int and i>=0 for i in t['counts']) and sum(t['counts'])==n,
                    'Mismatched category counts')
            size=2*n
        else:
            require(len(t['limits'])==2 and all(math.isfinite(i) for i in t['limits']) and t['limits'][0]<=t['limits'][1]
                    and 0<=t['valid']<=n,'Invalid reference scale')
            size=4*n
        for rank in t.get('ranks',[]):
            require(set(rank['values'])<=set(spaces) and all(type(v[0]) is int and v[0]>=1 and math.isfinite(v[1])
                        for v in rank['values'].values()),'Invalid reference ranking')
        t['url']=asset(t.pop('file'),size)
    require({'L1','L2'}<=keys,'Reference identities missing')
    return d

def from_manifest(source,relative,records,delivery):
    require(isinstance(relative,str) and relative and not urlsplit(relative).scheme and not relative.startswith(('/','\\')),
            'reference_panel must be a relative path')
    return read_panel(source.parent/relative,records,delivery)
