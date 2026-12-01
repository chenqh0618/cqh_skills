"""Select and verify the read evidence database from each completed E02 library."""
from concurrent.futures import ProcessPoolExecutor
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from common import Profile, check, digest, read_json


def source(p, lib):
    run = p.run_dir(lib)
    receipt = read_json(p.evidence/'outputs/validation'/(lib+'.archive.json'))
    check(receipt['status']=='verified' and receipt['library']==lib and
          receipt['run_signature']==read_json(run/'run_manifest.json')['signature'], f'{lib}: archive run identity')
    manifest = p.evidence/receipt['file_manifest']
    check(digest(manifest)==receipt['manifest_sha256'], f'{lib}: archive file manifest')
    files = read_json(manifest)
    check('matched.sqlite' in files and not files.get('matched.sqlite-wal',{}).get('bytes'), f'{lib}: incomplete SQLite snapshot')
    return receipt,files['matched.sqlite']


def database(p,lib,receipt,member):
    root = Path(p.cfg.get('hotspot_scratch',p.cache/'hotspot_scratch'))
    root.mkdir(exist_ok=True,parents=True)
    result = root/(lib+'-'+member['sha256']+'.sqlite')
    if result.exists() and result.stat().st_size==member['bytes'] and digest(result)==member['sha256']:
        return result
    archive = p.evidence/receipt['archive']
    check(archive.stat().st_size==receipt['bytes'],f'{lib}: archive size mismatch')
    with tempfile.NamedTemporaryFile(dir=root, prefix=lib+'.',delete=False) as f:
        temp = Path(f.name)
    try:
        with temp.open('wb') as dest:
            subprocess.run(['tar','--zstd','--occurrence=1','-xOf',str(archive),'./matched.sqlite'],stdout=dest,check=True)
        check(temp.stat().st_size==member['bytes'] and digest(temp)==member['sha256'],f'{lib}: read evidence SHA256')
        os.replace(temp,result)
    finally:
        temp.unlink(missing_ok=True)
    return result


def prepare(job):
    p=Profile(job[0])
    lib=job[1]
    print(lib,database(p,lib,*source(p,lib)),flush=True)


if __name__=='__main__':
    p=Profile(sys.argv[1])
    with ProcessPoolExecutor(max_workers=p.cfg['workers']) as pool:
        list(pool.map(prepare,[(p.config,lib) for lib in p.libs]))
