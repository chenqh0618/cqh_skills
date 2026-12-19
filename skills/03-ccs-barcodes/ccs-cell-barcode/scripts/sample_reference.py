"""Optional fixed-coordinate second pass over existing, cell-matched barcode evidence."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
import csv
from functools import lru_cache
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3

from analysis_interval import project, resolve_interval
from barcode_core import read_fasta
from consensus_io import CACHE_READS, ReadGroup, check_schema
from haplotype import (Depth, Reference, call_umi, secondary_minimum,
                       validate as validate_consensus)

DNA='ACGT'
ALGORITHM = "directional_umi_haplotypes"
DEFAULTS = {"min_valid_umis": 100, "min_valid_fraction": 0.5, "alt_frequency": 0.9}
VOTE_FIELDS = ["covered_umis", "valid_umis", "valid_fraction", "valid_haplotypes",
               "ref_haplotypes", "alt_haplotypes", "alt_fraction", "multihaplotype_umis",
               "decision_reason"]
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


def reference_config(*sections):
    params = DEFAULTS.copy()
    for section in sections:
        require(isinstance(section, dict) and not set(section) - DEFAULTS.keys(),
                "Invalid or unknown sample_reference_config settings")
        params.update(section)
        require(type(params["min_valid_umis"]) is int and params["min_valid_umis"] >= 1,
                "min_valid_umis must be a positive integer")
        for name in ("min_valid_fraction", "alt_frequency"):
            value = params[name]
            require(type(value) in (int, float) and 0 <= value <= 1,
                    f"{name} must be a fraction in [0,1]")
    return params


def config_job(config,entry):
    cfg=read_json(config); root=Path(config).resolve().parent
    paths={key:(root/entry[key]).resolve() for key in ('source_run','matched_database','reference_fasta','output_dir')}
    paths['reference_dir']=(root/cfg['reference_dir']).resolve()
    params = reference_config(cfg.get("sample_reference_config", {}),
                              entry.get("sample_reference_config", {}))
    return {'analysis_interval':cfg.get('analysis_interval'),**entry,**paths,
            "sample_reference_config":params}


class VoteCensus:
    """Five bit-sliced counters per sample. Observe each original cell-UMI once."""

    def __init__(self, consensus):
        self.consensus = consensus
        self.depths = defaultdict(lambda: tuple(Depth() for _ in range(5)))
        self.umis = Counter()
        self.reads = Counter()

    def observe(self, sample, umi):
        covered, valid, votes, alt, multiple = self.depths[sample]
        self.umis[sample] += 1
        self.reads[sample] += umi.tally.n
        covered.add(umi.covered)
        minimum = secondary_minimum(umi.tally.n, self.consensus)
        seen = repeated = 0
        for cluster in umi.clusters:
            primary = umi.eligible and cluster is umi.best
            if not cluster.witness or (not primary and cluster.n < minimum):
                continue
            # Only a direct cluster consensus can vote. Never count the UMI
            # display sequence in addition to its constituent haplotypes.
            votes.add(cluster.direct)
            alt.add(cluster.alt)
            repeated |= seen & cluster.direct
            seen |= cluster.direct
        valid.add(seen)
        multiple.add(repeated)

    def snapshot(self, length):
        return {"umis": dict(self.umis), "reads": dict(self.reads),
                "counts": {s: [[d.at(i) for d in depths] for i in range(length)]
                           for s, depths in self.depths.items()}}


def replay_votes(db, reference, cell_sample, interval, consensus):
    """Independent runs must recluster on the requested original coordinates."""
    ref = Reference(reference, reference, interval)
    census = VoteCensus(consensus)
    cursor = db.execute("SELECT cell_key,umi,count(*) FROM evidence INDEXED BY by_cell_umi "
                        "GROUP BY cell_key,umi ORDER BY cell_key,umi")
    for key, umi, size in cursor:
        group = ReadGroup(db, key, umi, ref, None, None)
        call = call_umi(umi, list(group) if size <= CACHE_READS else group, ref, consensus)
        require(call.tally.n == size, f"{key}/{umi}: read count mismatch")
        census.observe(cell_sample[key], call)
    return census.snapshot(len(reference))


def choose(ref, counts, params, in_interval=True):
    covered, valid, votes, alt, multiple = counts
    require(0 <= multiple <= valid <= covered and 0 <= alt <= votes
            and votes >= valid + multiple and (votes == valid or multiple > 0),
            "Inconsistent haplotype and UMI counts")
    valid_fraction = valid / covered if covered else None
    alt_fraction = alt / votes if votes else None
    new = ref
    if not in_interval:
        reason = "outside_interval"
    elif ref not in "CG":
        reason = "not_directional_target"
    elif not covered:
        reason = "no_coverage"
    elif valid < params["min_valid_umis"]:
        reason = "low_valid_umis"
    elif valid_fraction < params["min_valid_fraction"]:
        reason = "low_valid_fraction"
    elif alt_fraction <= params["alt_frequency"]:
        reason = "low_alt_frequency"
    else:
        new = "T" if ref == "C" else "A"
        reason = "changed"
    return new, [covered, valid, valid_fraction, votes, votes - alt, alt, alt_fraction, multiple, reason]


def read_census(db, reference, samples, cell_sample, interval):
    """Raw A/C/G/T/DEL counts are retained for auditing, never for voting."""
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
            result.append((cv,bases))
        out[s]=result
    return out,nreads


def baseline(j):
    run=j['source_run'];manifest=read_json(run/'run_manifest.json')
    target=j['target']; ref=read_fasta(j['reference_fasta'])[target]
    require(manifest['status']=='complete' and sha(j['reference_fasta'])==manifest['reference_and_whitelist'][0]['sha256'],
            'Completed original run and exact reference required')
    source_config=manifest['config']
    require(source_config['reference']['target']==target,'Source target mismatch')
    source_interval = source_config.get('analysis_interval')
    require(isinstance(source_interval, list), 'Source manifest requires a resolved analysis_interval')
    source_interval = resolve_interval(source_interval, target, ref)
    override = j.get('analysis_interval')
    j['analysis_interval'] = source_interval if override is None else resolve_interval(override, target, ref)
    return ref,manifest


def prepare(j, vote_path=None):
    ref,manifest=baseline(j)
    consensus = manifest['config']['consensus']
    validate_consensus(consensus)
    params = reference_config(j.get("sample_reference_config", {}))
    if vote_path is not None:
        require(j['analysis_interval'] == manifest['config']['analysis_interval'],
                "Native reference votes require the original calling interval")
    out=j['output_dir'];out.mkdir(exist_ok=True,parents=True)
    dbfile=j['matched_database']
    stats=j['source_run']/'cell_stats.tsv'
    code = {name: sha(Path(__file__).with_name(name + ".py")) for name in
            ("sample_reference", "analysis_interval", "barcode_core", "consensus_io", "haplotype")}
    stamp=dict(source_signature=manifest['signature'],db=j['database_sha256'],reference=sha(j['reference_fasta']),
               analysis_interval=j['analysis_interval'],cell_stats=sha(stats),code=code,
               algorithm=ALGORITHM, sample_reference_config=params, consensus=consensus,
               votes_sha256=sha(vote_path) if vote_path is not None else None)
    marker=out/'reference.done.json'
    if marker.exists():
        saved=read_json(marker)
        names = {f"{sample}/{j['target']}.fa" for sample in saved['sample_reads']}
        files = {name: j['reference_dir']/name for name in names}
        files['reference_counts.tsv.gz'] = out/'reference_counts.tsv.gz'
        if (saved['stamp'] == stamp and names and saved['files'].keys() == files.keys()
                and all(path.is_file() and sha(path) == saved['files'][name] for name,path in files.items())):
            return
    require(sha(dbfile)==j['database_sha256'],'Matched database SHA256 mismatch')
    cells={};expected=Counter();expected_umis=Counter()
    for r in rows(stats):
        require(r['cell_key'] not in cells,'Duplicate whitelist key')
        cells[r['cell_key']]=r['sample'];expected[r['sample']]+=int(r['n_reads'])
        expected_umis[r['sample']] += int(r['n_umis'])
    with closing(sqlite3.connect(dbfile.as_uri()+'?mode=ro&immutable=1',uri=True)) as db:
        check_schema(db)
        table,nreads=read_census(db,ref,sorted(expected),cells,j['analysis_interval'])
        votes = (read_json(vote_path) if vote_path is not None else
                 replay_votes(db, ref, cells, j['analysis_interval'], consensus))
    require(nreads == expected == Counter(votes["reads"]), 'Read totals disagree by sample')
    require(expected_umis == Counter(votes["umis"]) and
            set(votes["counts"]) == {s for s, n in expected_umis.items() if n},
            "UMI totals disagree by sample")
    files=[];counts_file=out/'reference_counts.tsv.gz'
    with gzip.open(counts_file,'wt',compresslevel=2) as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n');writer.writerow(BASE_FIELDS + VOTE_FIELDS)
        for s,rlist in table.items():
            d=j['reference_dir']/s;d.mkdir(exist_ok=True,parents=True)
            path=d/(j['target']+'.fa')
            seq = []
            counts = votes["counts"].get(s, [(0, 0, 0, 0, 0)] * len(ref))
            for pos, ((cv, bases), depth) in enumerate(zip(rlist, counts, strict=True), 1):
                inside = j['analysis_interval'][0] <= pos <= j['analysis_interval'][1]
                old = ref[pos-1]
                new, fields = choose(old, depth, params, inside)
                require(depth[0] <= min(cv, expected_umis[s]) and depth[2] <= cv,
                        f"{s}/{pos}: vote depths exceed available evidence")
                seq.append(new)
                writer.writerow([j['library'],s,j['target'],pos,old,new,cv,*[bases[x] for x in [*DNA,'DEL']],
                                 int(new!=old),int(inside),*fields])
            path.write_text('>'+j['target']+' sample='+s+'\n'+''.join(seq)+'\n');files.append(path)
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
