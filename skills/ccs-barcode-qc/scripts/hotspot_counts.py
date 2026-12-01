"""Count covered and mutant units at each reference position without double counting a unit."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
from itertools import groupby, islice
import json
import os
from pathlib import Path
import re
import sqlite3
import sys

import numpy as np
from common import Profile, check, digest, json_out, read_json, rows
from hotspot_source import database, source

LEVELS = ('read','umi','cell')
METRICS = ('covered','all_anchor','all_affected','lineage')
COHORTS = ('stage','pass_cells')


def union(intervals):
    result = []
    for a,b in sorted(intervals):
        if result and a <= result[-1][1]:
            result[-1] = (result[-1][0],max(b,result[-1][1]))
        else:
            result.append((a,b))
    return tuple(result)


def event_intervals(variants, reference):
    anchor, affected, lineage = set(), [], set()
    for pos,ref,alt,kind in variants:
        start = pos-1
        check(start>=0 and ref and reference[start:start+len(ref)]==ref, f'Invalid reference allele {pos} {ref}')
        anchor.add((start,pos))
        if kind=='DEL':
            check(len(alt)==1 and len(ref)>1 and ref.startswith(alt),'Invalid deletion')
            affected.append((pos,start+len(ref)))
        else:
            if kind=='SNV':
                check(len(ref)==len(alt)==1 and alt in 'ACGT' and ref!=alt,'Invalid SNV')
                if (ref,alt) in (('C','T'),('G','A')):
                    lineage.add((start,pos))
            else:
                check(kind=='INS' and len(ref)==1 and len(alt)>1 and alt.startswith(ref),'Invalid insertion')
            affected.append((start,pos))
    return union(anchor),union(affected),union(lineage)


def add_ranges(delta,intervals,weight=1):
    for a,b in intervals:
        delta[a] += weight
        delta[b] -= weight


class Counts:
    """Disjoint parent-cell strata allow one pass over evidence for both requested populations."""
    def __init__(self, sample_count, reference, sample_refs=None):
        self.n = len(reference)
        self.raw = [[[0]*(self.n+1) for _ in METRICS] for _ in range(sample_count*2)]
        self.sample_count = sample_count
        self.units = [0]*(sample_count*2)
        @lru_cache(maxsize=65536)
        def coverage(encoded):
            value = json.loads(encoded)
            previous = 0
            for a,b in value:
                check(previous<=a<b<=self.n,'Invalid or overlapping coverage intervals')
                previous=b
            return value
        self.coverage = coverage

        @lru_cache(maxsize=65536)
        def events(alleles,sample_i):
            return event_intervals(alleles,sample_refs[sample_i] if sample_refs else reference)
        self.events=events

    def result(self,level):
        disjoint=np.cumsum(self.raw,axis=-1,dtype=np.int64)
        check(not disjoint[:,:,-1].any(),'Unclosed interval')
        disjoint=disjoint[:,:,:-1].reshape(self.sample_count,2,len(METRICS),self.n)
        depths=np.array(self.units).reshape(self.sample_count,2)
        if level=='cell':
            check(not disjoint[:,0].any() and not depths[:,0].any(),'Failed cells in cell census')
        result=np.stack((disjoint.sum(axis=1),disjoint[:,1]))
        totals=np.stack((depths.sum(axis=1),depths[:,1]))
        check((result>=0).all() and (result[:,:,1:]<=result[:,:,:1]).all()
              and (result[:,:,3]<=result[:,:,1]).all() and (result[:,:,3]<=result[:,:,2]).all()
              and (result[:,:,0]<=totals[:,:,None]).all(), f'{level}: invalid carrier/coverage counts')
        return result,totals


def evidence_records(path):
    if path.suffix=='.gz':
        with gzip.open(path,'rt') as fh:
            check(fh.readline().rstrip()=='read_key\tcell_key\tumi\tcoverage_0based\tvariants','Recalled read schema')
            for line in fh:
                _,cell,_,cover,variants=line.rstrip('\r\n').split('\t')
                yield cell,cover,variants
    else:
        from contextlib import closing
        with closing(sqlite3.connect(path.as_uri()+'?mode=ro&immutable=1',uri=True)) as db:
            yield from db.execute('SELECT cell_key,coverage,variants FROM evidence')


def read_census(db_path, parent, counts, reference, sample_refs=None):
    """Collapse repeated JSON patterns within a bounded block before updating position counts."""
    @lru_cache(maxsize=65536)
    def event_json(text,sample_i):
        return event_intervals(json.loads(text),sample_refs[sample_i] if sample_refs else reference)
    actual=Counter()
    cursor=evidence_records(db_path)
    for block in iter(lambda:list(islice(cursor,65536)),[]):
        covers, variants = Counter(),Counter()
        for cell,encoded,alleles in block:
            bucket=parent[cell]
            actual[cell]+=1
            covers[bucket,encoded]+=1
            if alleles!='[]':
                variants[bucket,alleles]+=1
        for (bucket,encoded),weight in covers.items():
            counts.units[bucket]+=weight
            add_ranges(counts.raw[bucket][0],counts.coverage(encoded),weight)
        for (bucket,encoded),weight in variants.items():
            for diff,ranges in zip(counts.raw[bucket][1:],event_json(encoded,bucket//2)):
                add_ranges(diff,ranges,weight)
    return actual


def accepted_events(path,level,parent):
    """UMI and cell evidence writers group rows by (cell_key, umi); skip unaccepted candidates."""
    with gzip.open(path,'rt') as fh:
        fields=fh.readline().rstrip().split('\t')
        check(fields[:6]==['cell_key','umi','pos','ref','alt','type'] and fields[-2:]==['accepted','conflict'],
              f'{path}: allele schema')
        for line in fh:
            entry=line.rstrip('\r\n').split('\t')
            if entry[-2]!='True':
                continue
            cell,umi,pos,ref,alt,kind=entry[:6]
            if level=='cell':
                if parent[cell]%2==0:
                    continue
                check(entry[-1]=='False',f'{cell}: conflict in pass cell')
            yield (cell,umi),(int(pos),ref,alt,kind)


def consensus_census(run,level,parent,counts,cell_meta):
    grouped=groupby(accepted_events(run/(level+'_variants.tsv.gz'),level,parent),key=lambda row:row[0])
    variants=next(grouped,None)
    filename='umi_stats.tsv.gz' if level=='umi' else 'cell_consensus.aligned.tsv.gz'
    actual=Counter()
    for r in rows(run/filename):
        cell=r['cell_key']
        bucket=parent[cell]
        key=(cell,r['umi'] if level=='umi' else '')
        if level=='cell' and bucket%2==0:
            continue
        alleles=()
        if variants is not None and variants[0]==key:
            alleles=tuple(item[1] for item in variants[1])
            variants=next(grouped,None)
        if level=='umi':
            check(len(alleles)==int(r['n_accepted_variants']),f'{key}: accepted UMI alleles')
            coverage=counts.coverage(r['coverage_0based'])
        else:
            check(r['status']=='pass' and len(alleles)==cell_meta[cell][2],f'{key}: accepted cell alleles')
            seq=r['aligned_sequence']
            check(len(seq)==counts.n and len(seq)-seq.count('N')==cell_meta[cell][3],f'{cell}: cell coverage')
            coverage=(hit.span() for hit in re.finditer('[ACGT-]+',seq))
        add_ranges(counts.raw[bucket][0],coverage)
        for diff,ranges in zip(counts.raw[bucket][1:],counts.events(alleles,bucket//2)):
            add_ranges(diff,ranges)
        actual[cell]+=1
        counts.units[bucket]+=1
    check(variants is None,f'{level}: orphan accepted allele')
    return actual


def count_library(args):
    cfg,lib=args
    p=Profile(cfg)
    run=p.call_dir(lib)
    source_run=read_json(p.run_dir(lib)/'run_manifest.json')
    projected=p.adapted or 'analysis_interval' in source_run['config']
    archive_hash=None
    db_hash=None
    if p.adapted:
        db_hash=read_json(run/'reference.done.json')['stamp']['db']
    elif not projected:
        receipt,member=source(p,lib)
        archive_hash=receipt['manifest_sha256']
        db_hash=member['sha256']
    reference=p.reference(lib)
    samples=p.libs[lib]['samples']
    cache=p.cache/lib
    cache.mkdir(parents=True,exist_ok=True)
    out=cache/'hotspot_counts.npz'
    done=cache/'hotspot_counts.json'
    files=['cell_stats.tsv','umi_stats.tsv.gz','umi_variants.tsv.gz','cell_variants.tsv.gz','cell_consensus.aligned.tsv.gz']
    refs=p.sample_references(lib)
    if projected: files.append('read_evidence.tsv.gz')
    if p.adapted: files.append('recall.done.json')
    stamp=dict(sample_references=refs,database_sha256=db_hash, archive_manifest_sha256=archive_hash,
               run_signature=source_run['signature'],analysis_interval=list(p.analysis_interval(lib)),reference=reference,samples=samples,
               inputs={n:digest(run/n) for n in files}, code=digest(__file__))
    if done.exists() and out.exists():
        stored=read_json(done)
        if stored['stamp']==stamp and stored['result_sha256']==digest(out):
            return
    parent,cell_meta={},{}
    for row in rows(run/'cell_stats.tsv'):
        cell=row['cell_key']
        check(cell not in parent,'Duplicated cell key')
        parent[cell]=2*samples.index(row['sample'])+int(row['status']=='pass')
        cell_meta[cell]=tuple(int(row[k]) for k in ('n_reads','n_umis','n_accepted_variants','covered_bases'))
    db_path=run/'read_evidence.tsv.gz' if projected else database(p,lib,receipt,member)
    arrays,totals=[],[]
    for index,level in enumerate(LEVELS):
        counts=Counts(len(samples),reference,[refs[s] for s in samples])
        if level=='read':
            actual=read_census(db_path,parent,counts,reference,[refs[s] for s in samples])
        else:
            actual=consensus_census(run,level,parent,counts,cell_meta)
        for cell,meta in cell_meta.items():
            expected=meta[index] if level!='cell' else parent[cell]%2
            check(actual[cell]==expected,f'{lib}/{level}: unit count for {cell}')
        positions,units=counts.result(level)
        first,last=p.analysis_interval(lib)
        check(not positions[..., :first-1].any() and not positions[..., last:].any(), f'{lib}/{level}: out-of-interval evidence')
        arrays.append(positions); totals.append(units)
        print(lib,level,int(units[0].sum()),flush=True)
    tmp=out.with_suffix('.partial.npz')
    np.savez_compressed(tmp,counts=np.stack(arrays),units=np.stack(totals))
    os.replace(tmp,out)
    json_out(done,dict(stamp=stamp,result_sha256=digest(out)))
    if not projected: db_path.unlink(missing_ok=True)


if __name__=='__main__':
    p=Profile(sys.argv[1])
    with ProcessPoolExecutor(max_workers=p.cfg['workers']) as pool:
        list(pool.map(count_library,[(p.config,lib) for lib in p.libs]))
