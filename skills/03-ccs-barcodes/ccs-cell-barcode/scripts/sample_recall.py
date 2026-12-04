"""Rebase fixed read alignments and recompute bounded-memory UMI votes and cell consensus."""
from bisect import bisect_right
from collections import Counter
from contextlib import ExitStack
import csv
from functools import lru_cache
import gzip
from itertools import groupby
import json
import os
from pathlib import Path
import sqlite3

from analysis_interval import project
from barcode_core import build_consensus, is_lineage, merge_ranges, vote
from sample_reference import baseline,compact,dump,read_fasta,read_json,require,rows,sha

DETAIL=['cell_key','umi','pos','ref','alt','type','n_cover','n_support','strong_support','weighted_fraction',
        'passes_vote','passes_confidence','accepted','conflict']
STATS=['cell_key','cell_id','sample','cell_barcode','n_reads','n_umis','n_singletons','covered_bases',
       'covered_fraction','n_accepted_variants','n_conflicting_variants','status']


@lru_cache(maxsize=65536)
def intervals(encoded):
    return tuple(map(tuple,json.loads(encoded)))


class Recoder:
    def __init__(self,old,new):
        self.old=old;self.new=new
        require(len(old)==len(new) and set(new)<=set('ACGTN') and all(a==b or b in 'ACGT' for a,b in zip(old,new)),
                'Reference must preserve coordinate length and known alleles')
        self.changed=tuple(i for i,(a,b) in enumerate(zip(old,new)) if a!=b)
        self.covered_changes=lru_cache(maxsize=16384)(self._covered_changes)
        self.translate=lru_cache(maxsize=16384)(self._translate)

    def _covered_changes(self,encoded):
        ranges=intervals(encoded)
        return tuple(j for j in self.changed if any(a<=j<b for a,b in ranges))

    def _translate(self,changed,text):
        # Only changed, covered reference bases can create a new mismatch.
        observed={j:self.old[j] for j in changed}
        result=[]
        for pos,a,b,kind in json.loads(text):
            j=pos-1
            require(self.old[j:j+len(a)]==a,'Stale source REF allele')
            r=self.new[j]
            if kind=='SNV':
                if j in observed: observed[j]=b
                elif b!=r: result.append((pos,r,b,kind))
            elif kind=='INS':
                require(b.startswith(a) and len(a)==1,'Insertion anchor')
                result.append((pos,r,r+b[1:],kind))
            elif kind=='DEL':
                require(a.startswith(b) and len(b)==1,'Deletion anchor')
                result.append((pos,self.new[j:j+len(a)],r,kind))
                for k in changed:
                    if j<k<j+len(a): observed.pop(k,None)
            else: raise ValueError(kind)
        result.extend((j+1,self.new[j],b,'SNV') for j,b in observed.items() if b!=self.new[j])
        alleles=tuple(sorted(set(result)))
        return alleles,compact(alleles)


def depth_profile(patterns):
    delta=Counter()
    for encoded,w in patterns.items():
        for lo,hi in intervals(encoded):
            delta[lo]+=w;delta[hi]-=w
    points=sorted(k for k,v in delta.items() if v)
    depth=0;levels=[];coverage=[];start=0
    for k in points:
        new=depth+delta[k]
        if not depth:start=k
        if not new:coverage.append((start,k))
        levels.append(new);depth=new
    require(depth==0,'Unclosed depth intervals')
    def at(k):
        ix=bisect_right(points,k)-1
        return levels[ix] if ix>=0 else 0
    return coverage,at


def recall(j):
    out=j['output_dir'];old,manifest=baseline(j);params=manifest['config']['consensus']
    orig=j['source_run'];target=j['target']
    interval=j['analysis_interval']
    analysis_length=interval[1]-interval[0]+1
    source_interval=manifest['config'].get('analysis_interval',[1,len(old)])
    compare_source=interval!=source_interval
    prep=read_json(out/'reference.done.json')
    require(prep['stamp']['analysis_interval']==interval,'Reference and recall intervals differ')
    stamp=dict(reference=sha(out/'reference.done.json'),code=sha(__file__),analysis_interval=interval,
               core=sha(Path(__file__).with_name('barcode_core.py')),consensus=params)
    marker=out/'recall.done.json'
    if marker.exists():
        saved=read_json(marker)
        prior=dict(saved['stamp'])
        # Prior UMI evidence recorded zero strong reads, which is exact for gates above one.
        if prior.get('code')=='c5015c78db602692f6926848304140bca8c05ae40ef4a52e5f4295ce6588044b' and params['strong_umi_min_reads']>1:
            prior['code']=stamp['code']
        if prior==stamp and all((out/n).is_file() and sha(out/n)==h for n,h in saved['files'].items()):
            return
    marker.unlink(missing_ok=True)
    require(sha(j['matched_database'])==j['database_sha256'],'Read evidence identity changed')
    samples=sorted(prep['sample_reads'])
    refs={s:Recoder(old,read_fasta(j['reference_dir']/s/(target+'.fa'))[target]) for s in samples}
    diag={s:{k:[0]*6 for k in ref.changed} for s,ref in refs.items()}
    products=[];cell_support=Counter()
    with ExitStack() as stack:
        def stream(name):
            products.append(name);tmp=out/(name+'.partial')
            return stack.enter_context(gzip.open(tmp,'wt',compresslevel=1,newline='') if name.endswith('.gz') else tmp.open('w',newline=''))
        def writer(name,header):
            wr=csv.writer(stream(name),delimiter='\t',lineterminator='\n');wr.writerow(header);return wr.writerow
        raw=stream('read_evidence.tsv.gz')
        raw.write('read_key\tcell_key\tumi\tcoverage_0based\tvariants\n')
        us=writer('umi_stats.tsv.gz',['cell_key','umi','n_reads','is_singleton','coverage_0based','n_accepted_variants'])
        uv=writer('umi_variants.tsv.gz',DETAIL);cv=writer('cell_variants.tsv.gz',DETAIL)
        cs=writer('cell_stats.tsv',STATS)
        ca=writer('cell_consensus.aligned.tsv.gz',['cell_key','cell_id','sample','target','status','aligned_sequence'])
        fa=stream('cell_consensus.fasta.gz')
        con=sqlite3.connect(j['matched_database'].as_uri()+'?mode=ro&immutable=1',uri=True)
        stack.callback(con.close)
        con.execute('PRAGMA cache_size=-262144');con.execute('PRAGMA mmap_size=4294967296')
        cursor=con.execute('SELECT cell_key,umi,read_key,coverage,variants FROM evidence INDEXED BY by_cell_umi ORDER BY cell_key,umi,read_key')
        groups=groupby(cursor,key=lambda x:x[0]);current=next(groups,None)
        read_tot=umi_tot=pass_tot=0
        for meta in rows(orig/'cell_stats.tsv'):
            key=meta['cell_key'];s=meta['sample'];ref=refs[s]; changes=diag[s]
            umis=[];nr=singles=0;covered_sites=set();support_sites=set()
            source_ranges=set()
            if current and current[0]==key:
                for umi,read_group in groupby(current[1],key=lambda x:x[1]):
                    cov=Counter();patterns=Counter();size=0
                    for _,_,read,encoded,variants in read_group:
                        if compare_source:
                            source_encoded=encoded if source_interval==[1,len(old)] else project(encoded,variants,*source_interval)[0]
                            source_ranges.update(intervals(source_encoded))
                        encoded,variants=project(encoded,variants,*interval)
                        alleles,encoded_alt=ref.translate(ref.covered_changes(encoded),variants)
                        raw.write(f'{read}\t{key}\t{umi}\t{encoded}\t{encoded_alt}\n')
                        cov[encoded]+=1;patterns[alleles]+=1;size+=1
                    coverage,at=depth_profile(cov)
                    support=Counter()
                    for alleles,w in patterns.items():
                        for v in alleles:support[v]+=w
                    accepted=[]; departures=Counter()
                    for v,count in sorted(support.items()):
                        pos,a,b,kind=v
                        depth=at(pos-1);require(0<count<=depth,'UMI numerator exceeds coverage')
                        lineage=is_lineage(v)
                        weight=params['lineage_weight'] if lineage else 1
                        ratio=weight*count/(weight*count+depth-count)
                        passed=ratio>=params['lineage_min_frac' if lineage else 'other_min_frac']
                        if passed:accepted.append(v)
                        uv([key,umi,*v,depth,count,count if params['strong_umi_min_reads']==1 else 0,ratio,passed,True,passed,False])
                        if kind=='SNV' and pos-1 in changes:departures[pos-1]+=count
                        elif kind=='DEL':
                            for k in ref.changed:
                                if pos<=k<pos-1+len(a):departures[k]+=count
                    for k,rec in changes.items():
                        depth=at(k)
                        if not depth:continue
                        n=depth-departures[k];require(0<=n<=depth,'Base reconstruction mismatch')
                        rec[0]+=depth;rec[1]+=n;rec[2]+=1
                        if n:rec[3]+=1;support_sites.add(k)
                        rec[4]=max(rec[4],n);rec[5]=max(rec[5],depth);covered_sites.add(k)
                    umis.append(dict(variants=accepted,coverage=coverage,n_reads=size))
                    nr+=size;singles+=size==1
                    us([key,umi,size,size==1,compact(coverage),len(accepted)])
                current=next(groups,None)
            for k in covered_sites:
                cell_support[s,k,0]+=1
            for k in support_sites:
                cell_support[s,k,1]+=1
            require((nr,len(umis),singles)==tuple(int(meta[k]) for k in ['n_reads','n_umis','n_singletons']),
                    f'{key}: identity/depth drift')
            if nr:
                acc,details=vote(umis,params,cell_level=True)
                coverage=merge_ranges([v for molecule in umis for v in molecule['coverage']])
                n=sum(b-a for a,b in coverage)
                aligned,sequence,conflicts,_=build_consensus(ref.new,coverage,acc)
                status=('no_coverage' if n==0 else 'ambiguous' if conflicts else
                        'low_coverage' if n/analysis_length<params['min_covered_frac'] else 'pass')
                conflicting={acc[ix] for ix in conflicts}
                for d in details:
                    v=d['variant']
                    cv([key,'',*v,*[d[k] for k in DETAIL[6:-1]],v in conflicting])
                ca([key,meta['cell_id'],s,target,status,aligned])
                if status=='pass':
                    fa.write(f">{key} cell_id={meta['cell_id']} target={target} reads={nr} umis={len(umis)}\n{sequence}\n")
            else:
                acc=[];conflicts=[];n=0;status='no_matched_reads'
            original_n=sum(b-a for a,b in merge_ranges(source_ranges)) if compare_source else n
            require(original_n==int(meta['covered_bases']),f'{key}: source coverage disagrees with matched reads')
            cs([key,meta['cell_id'],s,meta['cell_barcode'],nr,len(umis),singles,n,n/analysis_length,len(acc),len(conflicts),status])
            read_tot+=nr;umi_tot+=len(umis);pass_tot+=status=='pass'
        require(current is None,'Unmapped cell in evidence')
        evidence=writer('change_support.tsv',['sample','target','pos','old_ref','new_ref','cover_reads','support_reads',
            'cover_umis','support_umis','max_umi_support_reads','max_umi_cover_reads','cover_cells','support_cells'])
        original={(r['sample'],int(r['pos'])-1):r for r in rows(out/'reference_counts.tsv.gz') if r['changed']=='1'}
        for s,m in diag.items():
            for k,rec in m.items():
                base=refs[s].new[k];r=original[s,k]
                require(rec[:2]==[int(r['covered']),int(r[base])],'Independent calibrated read count mismatch')
                evidence([s,target,k+1,old[k],base,*rec,cell_support[s,k,0],cell_support[s,k,1]])
    for n in products:os.replace(out/(n+'.partial'),out/n)
    dump(marker,dict(stamp=stamp,reads=read_tot,umis=umi_tot,pass_cells=pass_tot,files={n:sha(out/n) for n in products}))
    print(j['library'],'recalled',read_tot,umi_tot,pass_tot,flush=True)
