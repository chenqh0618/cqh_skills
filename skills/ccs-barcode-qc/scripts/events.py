"""Stream cell calls and accepted alleles in the evidence writer's cell-key order."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import hashlib
from itertools import groupby
from operator import itemgetter
from pathlib import Path
import sys

import numpy as np

from common import Profile, check, digest, json_out, read_json, rows

DNA = 'ACGT'
COMP = str.maketrans('ACGT', 'TGCA')
SUBS = [a+'>'+b for a in DNA for b in DNA if a != b]
SIX = ['C>A','C>G','C>T','T>A','T>C','T>G']
CHANNELS = [left+'['+sub+']'+right for sub in SIX for left in DNA for right in DNA]


def fold(ref, alt):
    if ref in 'AG':
        ref, alt = ref.translate(COMP), alt.translate(COMP)
    return ref + '>' + alt


def context(reference, index, alt):
    tri = reference[max(0,index-1):index+2]
    if len(tri) != 3 or any(b not in DNA for b in tri):
        return None
    if tri[1] in 'AG':
        tri, alt = tri.translate(COMP)[::-1], alt.translate(COMP)
    return tri[0]+'['+tri[1]+'>'+alt+']'+tri[2]


def line_digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def stamp_inputs(paths):
    return {path.name:digest(path) for path in paths}


def export(path, header, records):
    with gzip.open(path, 'wt', compresslevel=2, newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(records)


def measure(args):
    cfg, lib = args
    p = Profile(cfg)
    run = p.call_dir(lib)
    refs = p.sample_references(lib)
    ref = p.reference(lib)
    n = len(ref)
    first,last = p.analysis_interval(lib)
    length = last-first+1
    target = p.libs[lib]['target'].upper()
    inputs = [run/name for name in ('cell_stats.tsv','cell_variants.tsv.gz','cell_consensus.aligned.tsv.gz',
                                    'umi_stats.tsv.gz','recall.done.json' if p.adapted else 'run_manifest.json')]
    destination = p.cache/lib
    destination.mkdir(exist_ok=True)
    receipt = destination/'receipt.json'
    stamp = dict(files=stamp_inputs(inputs), code=digest(__file__), refs={k:line_digest(v) for k,v in refs.items()}, target=target, analysis_interval=[first,last])
    products = ['cells','sites','contexts','indels','umi_depth','signatures','support']
    if receipt.exists() and read_json(receipt)['stamp'] == stamp and all(
        (destination/(prod+'.tsv.gz')).is_file() for prod in products):
        return
    receipt.unlink(missing_ok=True)
    samples = p.libs[lib]['samples']
    # Accumulate reference-position coverage plus events and the UMI support of accepted events.
    site = {s:np.zeros((n,7), dtype=np.int64) for s in samples}
    spec, indels, support = Counter(), Counter(), Counter()
    signatures = defaultdict(lambda: [0,0,0,0])
    key_sample, expected_depth = {}, Counter()
    audit = Counter()
    by_cell = groupby(rows(inputs[1]), key=itemgetter('cell_key'))
    current = next(by_cell, None)
    sequences = iter(rows(inputs[2]))
    seq = next(sequences, None)
    header = ('library target sample barcode status reads umis singletons covered_bases ref_length analysis_start analysis_end analysis_length '
              'events INS DEL signature_id').split() + SUBS
    with gzip.open(destination/'cells.tsv.gz','wt',compresslevel=2,newline='') as fh:
        writer = csv.writer(fh, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        previous = ''
        for row in rows(inputs[0]):
            key, sample, status = (row[k] for k in ('cell_key','sample','status'))
            ref = refs[sample]
            check(key > previous and sample in site, f'{lib}: unordered or unknown cell {key}')
            previous = key
            reads_, umis, singles, covered = (int(row[k]) for k in ('n_reads','n_umis','n_singletons','covered_bases'))
            check(0 <= covered <= length and np.isclose(float(row['covered_fraction']),covered/length),
                  f'{lib}/{key}: inconsistent coverage fraction')
            key_sample[key] = sample
            expected_depth[sample,'reads'] += reads_
            expected_depth[sample,'umis'] += umis
            expected_depth[sample,'singletons'] += singles
            if reads_:
                check(seq is not None and (seq['cell_key'],seq['status'],seq['target'].upper()) == (key,status,target),
                      f'{lib}: sequence join {key}')
                aligned = seq['aligned_sequence']
                check(len(aligned)==n and aligned[:first-1]=='N'*(first-1) and aligned[last:]=='N'*(n-last),
                      f'{key}: outside-interval sequence')
                if status == 'pass':
                    bases = np.frombuffer(seq['aligned_sequence'].encode(), dtype=np.uint8)
                    check(len(bases)==n and np.count_nonzero(bases != ord('N'))==covered, f'{key}: coverage')
                    # SNV opportunities have an A/C/G/T center. Deleted bases have evidence of a deletion only.
                    acgt = (bases != ord('N')) & (bases != ord('-'))
                    site[sample][:,0] += acgt
                    site[sample][:,1] += bases != ord('N')
                seq = next(sequences,None)
            tally, events = Counter(), []
            if current and current[0] == key:
                for v in current[1]:
                    if status != 'pass' or v['accepted'] != 'True':
                        continue
                    pos, a, b, kind = int(v['pos']), v['ref'], v['alt'], v['type']
                    j = pos-1
                    check(first-1 <= j and j+len(a) <= last and ref[j:j+len(a)] == a and v['conflict']=='False', f'{lib}: invalid {v}')
                    check(int(v['n_cover']) >= int(v['n_support']) >= 1, f'{key}: invalid UMI support')
                    events.append((pos,a,b,kind))
                    if kind == 'SNV':
                        check(len(a)==len(b)==1 and a!=b and b in DNA and bases[j]==ord(b), f'{key}: SNV')
                        tally[a+'>'+b] += 1
                        label = context(ref,j,b) if first <= j < last-1 else None
                        spec[sample,label or 'boundary'] += 1
                        column = 2
                    else:
                        check((kind=='INS' and len(a)==1 and b.startswith(a) and len(b)>1)
                              or (kind=='DEL' and len(b)==1 and a.startswith(b) and len(a)>1), f'{key}: indel')
                        tally[kind] += 1
                        indels[sample,kind,abs(len(a)-len(b))] += 1
                        column = 3 if kind=='INS' else 4
                    site[sample][j,column] += 1
                    site[sample][j,5] += int(v['n_support'])
                    site[sample][j,6] += int(v['n_cover'])
                    support[sample,kind,int(v['n_support'])] += 1
                current = next(by_cell,None)
            sig_id = ''
            if status == 'pass':
                check(len(set(events))==len(events)==int(row['n_accepted_variants']), f'{key}: event reconciliation')
                alleles = '|'.join(f'{pos}:{a}>{b}' for pos,a,b,k in sorted(events))
                sig_id = line_digest(target+'|'+(ref+'|' if p.adapted else '')+alleles) if events else 'zero'
                combo = signatures[sample,sig_id,alleles]
                combo[0] += 1
                combo[1] += covered == length
                combo[2] += covered
                combo[3] += umis
                audit['pass'] += 1
                audit['events'] += len(events)
            counts = [len(events),tally['INS'],tally['DEL'],sig_id]+[tally[k] for k in SUBS]
            writer.writerow([lib,target,sample,row['cell_id'],status,reads_,umis,singles,covered,n,first,last,length]+
                            (counts if status=='pass' else ['']*len(counts)))
        check(current is None and seq is None, f'{lib}: orphan event/sequence')
    h = ['sample','target']
    def output(name, header, data):
        export(destination/(name+'.tsv.gz'), h+header, data)
    output('sites',['pos','ref','in_analysis_interval','acgt_cells','covered_cells','SNV','INS','DEL','support_umis','cover_umis'],
           ((s,target,i+1,refs[s][i],int(first<=i+1<=last),*v) for s in samples for i,v in enumerate(site[s])))
    opportunities = Counter()
    for s in samples:
        ref = refs[s]
        for i in range(first,last-1):
            a = ref[i]
            for b in DNA:
                if a!=b:
                    label = context(ref,i,b)
                    if label:
                        opportunities[s,label] += int(site[s][i,0])
    output('contexts',['channel','events','opportunities'],
           ((s,target,label,spec[s,label],opportunities[s,label] if label!='boundary' else '')
            for s in samples for label in CHANNELS+['boundary']))
    output('indels',['type','length_bp','events'],((s,target,k,bp,v) for (s,k,bp),v in sorted(indels.items())))
    output('support',['type','support_umis','events'],((s,target,k,u,v) for (s,k,u),v in sorted(support.items())))
    output('signatures',['signature_id','accepted_alleles','cells','full_coverage_cells','covered_bases_sum','umis_sum'],
           ((s,target,sig_id,alleles,*v) for (s,sig_id,alleles),v in signatures.items()))
    depth, counted = Counter(), Counter()
    for row in rows(inputs[3]):
        s, size = key_sample[row['cell_key']], int(row['n_reads'])
        check(size >= 1, 'Empty UMI')
        depth[s,size] += 1
        counted[s,'umis'] += 1
        counted[s,'reads'] += size
        counted[s,'singletons'] += size == 1
    check(counted==expected_depth, f'{lib}: UMI depth reconciliation')
    output('umi_depth',['reads_per_umi','umi_groups'],((s,target,k,v) for (s,k),v in sorted(depth.items())))
    check(sum(indels.values())+sum(spec.values()) == audit['events'] == sum(support.values()), lib)
    json_out(receipt,dict(stamp=stamp,audit=audit))
    print(lib,dict(audit),flush=True)


if __name__=='__main__':
    p = Profile(sys.argv[1])
    with ProcessPoolExecutor(max_workers=p.cfg['workers']) as pool:
        list(pool.map(measure,[(str(p.config),lib) for lib in p.libs]))
