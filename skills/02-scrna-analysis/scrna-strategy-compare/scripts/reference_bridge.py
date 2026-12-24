"""Map a complete, fixed mouse lung query with the independent reference skill."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile

def skill_dir():
    hint=os.getenv('MOUSE_LUNG_REFERENCE_SKILL')
    options=([Path(hint).expanduser()] if hint else [
        Path(__file__).resolve().parents[2]/'mouse-lung-reference',
        Path.home()/'.agents/skills/mouse-lung-reference'])
    for d in options:
        if (d/'scripts/ref_store.py').is_file():
            return d.resolve()
    raise FileNotFoundError('Install mouse-lung-reference or set MOUSE_LUNG_REFERENCE_SKILL to its directory')

def reference(directory=None,version=None):
    scripts=skill_dir()/'scripts'
    if str(scripts) not in sys.path:sys.path.insert(0,str(scripts))
    import ref_store
    if Path(ref_store.__file__).resolve().parent!=scripts:raise ValueError('Conflicting reference skill imports')
    base=ref_store.resolve(directory,version)
    ref_store.verify(base)
    return base

def digest(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verified_mapping(mapping,pack):
    qc=json.loads((mapping/'mapping.json').read_text())
    if qc.get('manifest_sha256')!=digest(pack/'manifest.json'):
        raise ValueError('Query mapping and reference must use the same version and manifest')
    return qc

def attach(cfg,base,raw):
    """Called only for an explicit reference block, preserving legacy manifest behavior."""
    import pandas as pd
    opt=cfg['mouse_lung_reference']
    if not isinstance(opt,dict):raise ValueError('mouse_lung_reference must be a configuration object')
    if opt.get('mode')=='off':return None
    if opt.get('mode','on') not in ('auto','on'):raise ValueError('Expected auto, on or off for mouse_lung_reference.mode')
    if opt.get('species')!='Mus musculus' or opt.get('tissue') not in ('lung','airway','lung and airways'):
        raise ValueError('Confirm the mouse lung or airway source before enabling this reference')
    if not cfg.get('unit'):raise ValueError('Specify the independent unit for reference scoring')
    folder=base/opt['mapping']
    path=Path(opt['reference']).expanduser() if opt.get('reference') else None
    pack=reference(base/path if path else None,opt.get('version'))
    qc=verified_mapping(folder,pack)
    def aligned(name):
        frame=pd.read_csv(folder/name,sep='\t',dtype=str,keep_default_na=False,index_col='cell_id')
        if not frame.index.is_unique or len(frame)!=len(raw) or not raw.index.isin(frame.index).all():
            raise ValueError(f'{name}: IDs must exactly match the fixed query')
        return frame.loc[raw.index]
    labels=aligned('assignments.tsv.gz')
    scope=opt.get('scope')
    if scope is None:scope=''
    if scope not in ('','Endothelial','Stromal','Epithelial','Immune'):raise ValueError('Invalid reference lineage')
    if qc.get('scope') and qc['scope']!=scope:raise ValueError('Scoring scope does not match the mapping')
    y=labels.reference_label
    if scope:y=y.where(labels.reference_parent==scope,'unknown')
    for name,values in [('mlr_parent',labels.reference_parent),('mlr_label',y)]:
        if name in raw and not raw[name].equals(values):raise ValueError('Conflicting metadata column '+name)
        raw[name]=values
    cfg.update(label='mlr_label',parent='mlr_parent',reference_kind='external')
    cfg['unknown']=list(dict.fromkeys([*cfg['unknown'],'unknown','']))
    if not cfg['markers']:
        heldout=aligned('heldout.tsv.gz')
        for k in heldout:
            lab=k.removeprefix('heldout_')
            if lab not in set(y):continue
            if 'mlr_'+k in raw:raise ValueError('Reserved column mlr_'+k)
            raw['mlr_'+k]=heldout[k]
            cfg['markers'][lab]='mlr_'+k
    return dict(folder=folder,pack=pack,qc=qc,scope=scope)

def protect_output(pack,out):
    # Older standalone readers support explicit packs but have no host-level guard.
    import ref_store
    if hasattr(ref_store,'protect_outputs'):
        ref_store.protect_outputs(out)
    elif out.resolve().is_relative_to(pack.resolve()):
        raise ValueError('Choose a working directory outside the read-only reference')

def map_query(path,layer,pack,out,scope):
    from map_reference import input_matrix,run
    from score_states import score,call_subtypes
    from ref_store import dump
    protect_output(pack,out)
    if out.exists():raise FileExistsError(f'Choose a new mapping directory: {out}')
    out.parent.mkdir(parents=True,exist_ok=True)
    tmp=Path(tempfile.mkdtemp(prefix='.'+out.name+'.',dir=out.parent))
    try:
        x,g,ids=input_matrix(path,layer)
        run(x,g,ids,pack,tmp)
        qc=verified_mapping(tmp,pack)
        qc.update(scope=scope,layer=layer,input_sha256=digest(path))
        dump(tmp/'mapping.json',qc)
        values=score(x,g,ids,pack,tmp,scope)
        call_subtypes(values,pack,tmp/'assignments.tsv.gz',tmp)
        tmp.rename(out)
    finally:
        if tmp.exists():shutil.rmtree(tmp)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path,nargs='?')
    p.add_argument('--out',type=Path)
    p.add_argument('--layer',default='counts')
    p.add_argument('--scope',default='',choices=['Epithelial','Endothelial','Immune','Stromal'])
    p.add_argument('--reference');p.add_argument('--version')
    p.add_argument('--check',action='store_true',help='Only resolve and validate the reference')
    a=p.parse_args()
    pack=reference(a.reference,a.version)
    if a.check:
        print(json.dumps({'reference':str(pack),'manifest_sha256':digest(pack/'manifest.json')}))
    elif not a.input or not a.out:p.error('input and --out required')
    else:map_query(a.input,a.layer,pack,a.out,a.scope)
