"""Recover full CCS lengths of target-mapped primary reads from the raw length census."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
from pathlib import Path
import sys

import pysam
from common import Profile, check, digest, json_out, read_json, rows


def measure(job):
    lib, meta, run, cache, expected, version = job
    bam_path = Path(meta['path'])
    stat = bam_path.stat()
    raw_file = cache / (lib + '.raw.json')
    raw = read_json(raw_file)
    identity = [str(bam_path), stat.st_size, stat.st_mtime_ns, meta['pbi_records']]
    check(raw['stamp'][1:] == identity and stat.st_size == meta['bytes'] and
          stat.st_mtime_ns == meta['mtime_ns'], f'{lib}: raw BAM differs from the QC census')
    audit = run / 'alignment_audit.tsv.gz'
    stamp = dict(raw_sha256=digest(raw_file), audit_sha256=digest(audit), code=version,
                 run_signature=read_json(run/'run_manifest.json')['signature'], expected=expected)
    output = cache / (lib + '.mapped_lengths.json')
    if output.exists() and read_json(output)['stamp'] == stamp:
        return

    unmapped = set()
    reasons = Counter()
    with gzip.open(audit, 'rb') as stream:
        check(stream.readline().rstrip()==b'input_id\tread_id\treason',f'{lib}: audit header')
        input_id = lib.encode()
        for line in stream:
            source, name, reason = line.rstrip(b'\r\n').split(b'\t')
            if source != input_id:
                raise ValueError(f'{lib}: input ID mismatch in alignment audit')
            reasons[reason] += 1
            if reason == b'unmapped':
                unmapped.add(name)
    check(sum(reasons.values()) == expected['raw'] and len(unmapped) == reasons[b'unmapped'] == expected['unmapped'],
          f'{lib}: alignment audit frequency or duplicate unmapped read ID')
    # E02 validated primary read identities at alignment. Match the smaller complement
    # against original records so the length is independent of clipping or orientation.
    rejected = Counter()
    raw_seen = 0
    with pysam.AlignmentFile(bam_path, 'rb', check_sq=False, threads=2) as bam:
        for record in bam:
            raw_seen += 1
            name = record.query_name.encode()
            if name in unmapped:
                unmapped.remove(name)
                rejected[record.query_length] += 1
    check(not unmapped and raw_seen == expected['raw'],f'{lib}: unresolved unmapped IDs or raw count')
    freq = Counter({int(bp):n for bp,n in raw['length'].items()})
    freq.subtract(rejected)
    check(all(bp > 0 and n >= 0 for bp,n in freq.items()) and sum(freq.values()) == expected['mapped'],
          f'{lib}: invalid mapped histogram')
    json_out(output, dict(stamp=stamp, mapped={bp:n for bp,n in sorted(freq.items()) if n}))
    print(f'{lib}: {raw_seen:,} raw, {expected["mapped"]:,} target-mapped',flush=True)


if __name__ == '__main__':
    p = Profile(sys.argv[1])
    flow = {r['ccs_mix']:dict(raw=int(r['input_ccs_reads']),mapped=int(r['mapped_primary_reads']),
                              unmapped=int(r['unmapped_reads']))
            for r in rows(p.evidence/'outputs/tables/ccs_mix_read_flow.tsv')}
    check(flow.keys() == p.libs.keys(),'Read flow / library mismatch')
    jobs = [(lib,m,p.run_dir(lib),p.cache,flow[lib],digest(__file__)) for lib,m in p.libs.items()]
    with ProcessPoolExecutor(max_workers=p.cfg['workers']) as workers:
        list(workers.map(measure,jobs))
