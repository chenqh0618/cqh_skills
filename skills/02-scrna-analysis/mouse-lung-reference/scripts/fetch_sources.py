"""Fetch versioned public inputs only. Never send query data or overwrite source files."""
import argparse, csv, hashlib, subprocess, time, concurrent.futures
from pathlib import Path
from ref_store import protect_outputs

ROOT=Path(__file__).resolve().parents[1]

def digest(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def download(row,cache,dest_dir=None):
    target=(dest_dir or cache/'raw'/row['study'])/row['filename']
    protect_outputs(target, target.with_suffix(target.suffix + '.partial'))
    target.parent.mkdir(parents=True,exist_ok=True)
    size=int(row['bytes'])
    if not target.exists():
        partial=target.with_suffix(target.suffix+'.partial')
        for attempt in range(4):
            if partial.exists() and partial.stat().st_size==size: break
            args=['curl','--silent','--show-error','--fail','--location','--proto','=https',
                  '--connect-timeout','20','--speed-limit','1024','--speed-time','90',
                  '-C','-','-o',str(partial),row['url']]
            rc=subprocess.run(args).returncode
            if rc==0 and partial.stat().st_size==size: break
            if rc==33 and partial.exists(): partial.rename(str(partial)+f'.range_failed_{time.time_ns()}')
            time.sleep(2**attempt)
        if not partial.is_file() or partial.stat().st_size!=size:
            raise ValueError(f"download incomplete {target.name}")
        checksum=digest(partial)
        if row.get('sha256') and checksum!=row['sha256']: raise ValueError(f"hash mismatch {target.name}")
        partial.rename(target)
    if target.stat().st_size!=size: raise ValueError(f"size mismatch {target.name}")
    checksum=digest(target)
    if row.get('sha256') and checksum!=row['sha256']: raise ValueError(f"hash mismatch {target.name}")
    print(time.strftime('%H:%M:%S'),target.name,size,checksum,flush=True)
    return {**row,'sha256':checksum}

def fetch(cache,workers=3):
    out=cache/'provenance'/'source_files.tsv'
    protect_outputs(out, cache/'raw')
    out.parent.mkdir(parents=True,exist_ok=True)
    with (ROOT/'references/sources.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    if len(set((r['study'],r['filename']) for r in rows))!=len(rows):
        raise ValueError('duplicate sources')
    results=[]; errors=[]
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        jobs=[pool.submit(download,r,cache) for r in rows]
        for done in concurrent.futures.as_completed(jobs):
            try: results.append(done.result())
            except Exception as exc: errors.append(str(exc)); print(exc,flush=True)
    if errors: raise RuntimeError(errors)
    with out.open('w') as f:
        w=csv.DictWriter(f,fieldnames=['study','filename','bytes','url','sha256'],delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(sorted(results,key=lambda r:(r['study'],r['filename'])))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path);p.add_argument('--workers',type=int,default=3)
    a=p.parse_args();fetch(a.cache,a.workers)
