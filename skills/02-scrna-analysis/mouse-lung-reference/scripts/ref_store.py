"""Version binding and checks for portable packs. Uses only the Python standard library."""
import json,hashlib,os
from pathlib import Path
DEFAULT='1.0'
BUILTIN=Path(__file__).resolve().parents[1]/'references'
def digest(f):
    with Path(f).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def resolve(reference=None,version=None):
    hint=reference or os.getenv('MOUSE_LUNG_REFERENCE_DIR')
    base=Path(hint).expanduser().resolve() if hint else BUILTIN
    if base.name=='manifest.json':base=base.parent
    if version and (not isinstance(version,str) or '/' in version or '\\' in version or '..' in version):raise ValueError('invalid version')
    if not (base/'manifest.json').is_file():base=base/('v'+(version or DEFAULT).lstrip('v'))
    if not (base/'manifest.json').is_file():
        raise FileNotFoundError(f'No reference at {base}. Specify --reference or MOUSE_LUNG_REFERENCE_DIR.')
    m=read(base/'manifest.json')
    if m.get('schema')!=1 or m.get('species')!='Mus musculus':raise ValueError('not a supported mouse lung pack')
    if version and m.get('version')!=version.lstrip('v'):raise ValueError(f'Expected {version}, found {m.get("version")}')
    return base
def read(p):
    return Path(p).read_text(encoding='utf8') if str(p).endswith('.txt') else json.loads(Path(p).read_text(encoding='utf8'))
def verify(base):
    m=read(base/'manifest.json')
    required={'registry.json','registry.tsv.gz','centroids.npz','centroids.tsv.gz','identity.npz',
              'calibration.tsv','subtypes.json','subtype_calibration.tsv','support.tsv.gz','markers.tsv.gz',
              'studies.tsv','models.json','taxonomy.tsv','transfer.tsv','sources.tsv','supplements.tsv'}
    if not required.issubset(m['files']):raise ValueError('Reference manifest missing required artifacts')
    for name,rec in m['files'].items():
        p=(base/name).resolve()
        if not p.is_relative_to(base.resolve()) or not p.is_file() or p.stat().st_size!=rec['bytes'] or digest(p)!=rec['sha256']:
            raise ValueError('Reference integrity failure '+name)
    return m
def dump(p,obj):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_suffix('.writing')
    tmp.write_text(json.dumps(obj,allow_nan=False,ensure_ascii=False,indent=2)+'\n')
    tmp.replace(p)
