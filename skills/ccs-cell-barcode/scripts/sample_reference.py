"""Optional fixed-coordinate second pass over existing, cell-matched barcode evidence."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import lru_cache
import gzip
import hashlib
from itertools import groupby
import json
import os
from pathlib import Path
import sqlite3
import sys

from analysis_interval import project, resolve_interval
from barcode_core import build_consensus, covers, is_lineage, merge_ranges, read_fasta, vote

DNA='ACGT'
BASE_FIELDS=['library','sample','target','pos','old_ref','new_ref','covered','A','C','G','T','DEL','changed','in_analysis_interval']


def require(ok,why):
    if not ok: raise ValueError(why)


def sha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def compact(v):
    return json.dumps(v,separators=(',',':'))


def read_json(p):
    return json.loads(Path(p).read_text())


def dump(p,v):
    p=Path(p); tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(v,indent=2,ensure_ascii=False)+'\n');os.replace(tmp,p)


def rows(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)) as f:
        yield from csv.DictReader(f,delimiter='\t')


def config_job(config,entry):
    cfg=read_json(config); root=Path(config).resolve().parent
    paths={key:(root/entry[key]).resolve() for key in ('source_run','matched_database','reference_fasta','output_dir')}
    paths['reference_dir']=(root/cfg['reference_dir']).resolve()
    return {'analysis_interval':cfg.get('analysis_interval'),**entry,**paths}


def choose(ref,counts):
    depth=sum(counts.values())
    return next((a for a in DNA if a!=ref and 10*counts.get(a,0)>9*depth),ref)


def calibrated_census(db, reference, samples, cell_sample, interval):
    n=len(reference)
    # Column zero is coverage, one is deleted bases; remaining columns count non-reference SNVs.
    tallies={s:[[0]*(n+1) for _ in range(6)] for s in samples}
    @lru_cache(maxsize=65536)
    def decode(text): return json.loads(text)
    cursor=db.execute('SELECT cell_key,coverage,variants FROM evidence')
    nreads=Counter()
    while block:=cursor.fetchmany(65536):
        cov,events=Counter(),Counter()
        for key,encoded,alleles in block:
            encoded,alleles=project(encoded,alleles,*interval)
            s=cell_sample[key];cov[s,encoded]+=1
            if alleles!='[]':events[s,alleles]+=1
        for (s,encoded),w in cov.items():
            nreads[s]+=w; diff=tallies[s][0]
            for lo,hi in decode(encoded):
                require(0<=lo<hi<=n,'Invalid covered interval')
                diff[lo]+=w;diff[hi]-=w
        for (s,encoded),w in events.items():
            total=tallies[s]
            for pos,a,b,kind in decode(encoded):
                require(reference[pos-1:pos-1+len(a)]==a,'Original REF mismatch')
                if kind=='SNV':total[2+DNA.index(b)][pos-1]+=w
                elif kind=='DEL':
                    total[1][pos]+=w;total[1][pos-1+len(a)]-=w
                else:require(kind=='INS','Unsupported event')
    out={}
    for s,arr in tallies.items():
        cv=de=0;result=[]
        for j,ref in enumerate(reference):
            cv+=arr[0][j];de+=arr[1][j]
            bases={a:arr[2+k][j] for k,a in enumerate(DNA)}
            bases[ref]=cv-de-sum(bases.values());bases['DEL']=de
            require(min(bases.values())>=0 and sum(bases.values())==cv,'Base census inconsistent')
            result.append((choose(ref,bases),cv,bases))
        out[s]=result
    return out,nreads


def baseline(j):
    run=j['source_run'];manifest=read_json(run/'run_manifest.json')
    target=j['target']; ref=read_fasta(j['reference_fasta'])[target]
    require(manifest['status']=='complete' and sha(j['reference_fasta'])==manifest['reference_and_whitelist'][0]['sha256'],
            'Completed original run and exact reference required')
    source_config=manifest['config']
    require(source_config['reference']['target']==target,'Source target mismatch')
    value=j.get('analysis_interval')
    if value is None:
        value=source_config.get('analysis_interval')
    j['analysis_interval']=resolve_interval(value,target,ref)
    return ref,manifest


def prepare(j):
    ref,manifest=baseline(j);out=j['output_dir'];out.mkdir(exist_ok=True,parents=True)
    dbfile=j['matched_database']
    stats=j['source_run']/'cell_stats.tsv'
    stamp=dict(source_signature=manifest['signature'],db=j['database_sha256'],reference=sha(j['reference_fasta']),
               analysis_interval=j['analysis_interval'],projection=sha(Path(__file__).with_name('analysis_interval.py')),
               cell_stats=sha(stats),implementation=sha(Path(__file__).with_name('sample_reference.py')))
    marker=out/'reference.done.json'
    if marker.exists():
        saved=read_json(marker)
        # The first schema stored absolute artifact paths. Resolve against today's
        # destinations and trust only the identical census implementation from that schema.
        prior=dict(saved['stamp'])
        if prior.get('implementation')=='ad87087bf7a5f90756a8dd1ce476f78965a8d5ad0f8cc2b4982fbe0564dbea80':
            prior['implementation']=stamp['implementation']
        expected_samples=set(saved['sample_reads'])
        validated=set()
        if prior==stamp:
            for name,h in saved['files'].items():
                path=Path(name)
                dest=(out/'reference_counts.tsv.gz' if path.name=='reference_counts.tsv.gz'
                      else j['reference_dir']/path.parent.name/path.name)
                if not dest.is_file() or sha(dest)!=h:break
                if dest.suffix=='.fa':validated.add(dest.parent.name)
            else:
                if validated==expected_samples and expected_samples: return
    require(sha(dbfile)==j['database_sha256'],'Matched database SHA256 mismatch')
    cells={};expected=Counter()
    for r in rows(stats):
        require(r['cell_key'] not in cells,'Duplicate whitelist key')
        cells[r['cell_key']]=r['sample'];expected[r['sample']]+=int(r['n_reads'])
    with sqlite3.connect(dbfile.as_uri()+'?mode=ro&immutable=1',uri=True) as db:
        table,nreads=calibrated_census(db,ref,sorted(expected),cells,j['analysis_interval'])
    require(nreads==expected,'Read identities/depth totals disagree by sample')
    files=[];counts_file=out/'reference_counts.tsv.gz'
    with gzip.open(counts_file,'wt',compresslevel=2) as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n');writer.writerow(BASE_FIELDS)
        for s,rlist in table.items():
            d=j['reference_dir']/s;d.mkdir(exist_ok=True,parents=True)
            path=d/(j['target']+'.fa')
            seq=''.join(x[0] for x in rlist)
            path.write_text('>'+j['target']+' sample='+s+'\n'+seq+'\n');files.append(path)
            for pos,(new,cv,bases) in enumerate(rlist,1):
                writer.writerow([j['library'],s,j['target'],pos,ref[pos-1],new,cv,*[bases[x] for x in [*DNA,'DEL']],int(new!=ref[pos-1]),int(j['analysis_interval'][0]<=pos<=j['analysis_interval'][1])])
    files.append(counts_file);dump(marker,dict(stamp=stamp,files={(str(p.relative_to(j['reference_dir'])) if p.suffix=='.fa' else p.name):sha(p) for p in files},sample_reads={s:nreads[s] for s in expected}))
    print(j['library'],'reference',sum(nreads.values()),flush=True)


def job(args):
    config,entry,stage=args;j=config_job(config,entry)
    prepare(j)
    if stage=='all':
        from sample_recall import recall
        recall(j)


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--config',required=True,type=Path)
    ap.add_argument('--stage',choices=['reference','all'],default='all')
    a=ap.parse_args(argv);cfg=read_json(a.config)
    entries=cfg['libraries']
    require(len({e['library'] for e in entries})==len(entries),'Duplicate library')
    jobs=[config_job(a.config,e) for e in entries]
    import fcntl
    require(len({j['output_dir'] for j in jobs})==len(jobs),'Duplicate library output directory')
    require(jobs and len({j['reference_dir'] for j in jobs})==1,'One reference destination per batch')
    dest=jobs[0]['reference_dir'];dest.mkdir(parents=True,exist_ok=True)
    with (dest/'.batch.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run_jobs(a,cfg,entries,jobs)


def run_jobs(a,cfg,entries,jobs):
    seen=set()
    for j in jobs:
        require(j['output_dir']!=j['source_run'] and j['source_run'] not in j['output_dir'].parents,'Use an independent output directory')
        for s in {r['sample'] for r in rows(j['source_run']/'cell_stats.tsv')}:
            require((s,j['target']) not in seen,'Sample/target supplied by multiple libraries')
            seen.add((s,j['target']))
    with ProcessPoolExecutor(max_workers=cfg.get('workers',1)) as pool:
        list(pool.map(job,[(a.config,e,a.stage) for e in entries]))
    write_index(jobs)


def write_index(jobs):
    dest=jobs[0]['reference_dir'];tmp=dest/'index.tmp'
    with tmp.open('w') as f:
        wr=csv.writer(f,delimiter='\t',lineterminator='\n')
        wr.writerow(['sample','target','library','fasta','sha256','original_sha256','n_changes','analysis_start','analysis_end','analysis_length'])
        for j in jobs:
            start,end=read_json(j['output_dir']/'reference.done.json')['stamp']['analysis_interval']
            changes=Counter()
            for r in rows(j['output_dir']/'reference_counts.tsv.gz'):changes[r['sample']]+=int(r['changed'])
            for s,n in sorted(changes.items()):
                fa=dest/s/(j['target']+'.fa')
                wr.writerow([s,j['target'],j['library'],str(fa.relative_to(dest)),sha(fa),sha(j['reference_fasta']),n,start,end,end-start+1])
    os.replace(tmp,dest/'index.tsv')


if __name__=='__main__':
    main()
