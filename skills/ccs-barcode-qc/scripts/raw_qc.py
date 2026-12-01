"""Scan the original primary CCS records once, count read and base quality separately."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import math
import sys

import pysam
from common import Profile, check, digest, json_out, read_json


def scan(job):
    lib, m, cache, version = job
    from pathlib import Path
    file = Path(m['path'])
    stat = file.stat()
    check((stat.st_size, stat.st_mtime_ns) == (m['bytes'], m['mtime_ns']), f'{lib}: BAM identity changed')
    stamp = [version, str(file), stat.st_size, stat.st_mtime_ns, m['pbi_records']]
    destination = cache / (lib + '.raw.json')
    if destination.exists() and read_json(destination)['stamp'] == stamp:
        return
    codes = bytes(3 if q > 93 else 2 if q >= 30 else 1 if q >= 20 else 0 for q in range(256))
    counts, length, passes, qv = Counter(), Counter(), Counter(), Counter()
    with pysam.AlignmentFile(file, 'rb', check_sq=False, threads=2) as bam:
        for r in bam:
            check(not (r.is_secondary or r.is_supplementary), f'{lib}: nonprimary record')
            n = r.query_length
            counts['reads'] += 1
            counts['bases'] += n
            length[n] += 1
            rq = r.get_tag('rq') if r.has_tag('rq') else -1
            if 0 <= rq <= 1:
                counts['rq_reads'] += 1
                counts['reads_q20'] += rq >= .99
                counts['reads_q30'] += rq >= .999
                qv['rq=1' if rq == 1 else str(math.floor(-10*math.log10(1-rq)))] += 1
            if r.has_tag('np') and r.get_tag('np') >= 0:
                passes[r.get_tag('np')] += 1
                counts['np_reads'] += 1
            qual = r.query_qualities
            if qual is not None:
                check(len(qual) == n, 'QUAL length differs from SEQ')
                values = qual.tobytes().translate(codes)
                q30 = values.count(2)
                counts['qual_reads'] += 1
                counts['qual_bases'] += n - values.count(3)
                counts['bases_q20'] += values.count(1) + q30
                counts['bases_q30'] += q30
    check(counts['reads'] == m['pbi_records'], f'{lib}: PBI / BAM read count mismatch')
    json_out(destination, dict(stamp=stamp, counts=counts, length=length, passes=passes, qv=qv))
    print(lib, counts['reads'], flush=True)


if __name__ == '__main__':
    p = Profile(sys.argv[1])
    version = [digest(__file__), pysam.__version__]
    with ProcessPoolExecutor(max_workers=p.cfg['workers']) as pool:
        list(pool.map(scan, [(lib,m,p.cache,version) for lib,m in p.libs.items()]))
