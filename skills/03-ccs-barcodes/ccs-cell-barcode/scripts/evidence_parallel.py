"""Deterministic BAM-offset chunks with independent evidence writers and restart markers."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from contextlib import closing
import csv
import gzip
import hashlib
import json
import multiprocessing
from pathlib import Path
import shutil
import sqlite3
import time

import pysam
from barcode_core import cigar_evidence
from run_storage import check_space, write_json

SCHEMA = '''CREATE TABLE seen (read_key TEXT PRIMARY KEY);
CREATE TABLE reads (read_key TEXT PRIMARY KEY, input_id TEXT, read_id TEXT,
sample TEXT, qstart INTEGER, qend INTEGER, ref_start INTEGER, ref_end INTEGER,
mapq INTEGER, coverage TEXT, variants TEXT, qualities BLOB NOT NULL);'''
CHUNK_FILES = ('evidence.sqlite', 'normalized.fastq.gz', 'audit.tsv.gz')


def record(path):
    p = Path(path).resolve()
    s = p.stat()
    return {'path': str(p), 'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}


def connect_writer(path):
    db = sqlite3.connect(path)
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('PRAGMA synchronous=NORMAL')
    db.execute('PRAGMA cache_size=-65536')
    db.executescript(SCHEMA)
    return db


def close_writer(db):
    db.commit()
    busy, _, _ = db.execute('PRAGMA wal_checkpoint(TRUNCATE)').fetchone()
    if busy:
        raise RuntimeError('SQLite checkpoint remained busy')
    db.close()


def reset_db(path):
    # Only re-producible files in this run's own unfinished work directory.
    for suffix in ('', '-wal', '-shm', '-journal'):
        Path(str(path)+suffix).unlink(missing_ok=True)


def chunk_signature(task, run_signature):
    return hashlib.sha256(json.dumps([task, run_signature], sort_keys=True).encode()).hexdigest()


def valid_chunk(task, run_signature):
    path = Path(task['directory'])/'done.json'
    if not path.exists():
        return None
    saved = json.loads(path.read_text())
    if saved['signature'] != chunk_signature(task, run_signature):
        raise ValueError('Chunk signature changed; use a new run directory')
    for f in saved['files']:
        p = Path(f['path'])
        if not p.is_file() or record(p) != f:
            return None
    return saved


def process_chunk(task, reference, filters, run_signature):
    existing = valid_chunk(task, run_signature)
    if existing:
        return existing
    started = time.monotonic()
    directory = Path(task['directory'])
    directory.mkdir(parents=True, exist_ok=True)
    (directory/'done.json').unlink(missing_ok=True)
    db_path = directory / 'evidence.sqlite'
    reset_db(db_path)
    db = connect_writer(db_path)
    counts = Counter()
    seen, rows = [], []
    records_read = 0
    try:
        with pysam.AlignmentFile(task['bam'], 'rb', check_sq=False) as bam, \
             gzip.open(directory/'normalized.fastq.gz', 'wt', compresslevel=2) as full, \
             gzip.open(directory/'audit.tsv.gz', 'wt', compresslevel=2) as audit:
            aw = csv.writer(audit, delimiter='\t', lineterminator='\n')
            bam.seek(task['start'])
            while bam.tell() < task['end']:
                try:
                    aln = next(bam)
                except StopIteration:
                    raise ValueError('Unexpected BAM EOF within a chunk') from None
                records_read += 1
                if aln.is_secondary or aln.is_supplementary:
                    counts['nonprimary_alignment'] += 1
                    continue
                read_id = aln.query_name
                key = task['input_id']+'::'+read_id
                seen.append((key,))
                counts['primary_reads'] += 1
                reason = 'retained'
                if aln.is_unmapped:
                    reason = 'unmapped'
                elif aln.mapping_quality < filters['min_mapq']:
                    reason = 'low_mapq'
                elif not aln.query_sequence or aln.query_qualities is None:
                    reason = 'missing_sequence_or_qualities'
                elif filters['min_read_length'] is not None and aln.query_length < filters['min_read_length']:
                    reason = 'short_read'
                elif filters['max_read_length'] is not None and aln.query_length > filters['max_read_length']:
                    reason = 'long_read'
                elif filters['min_aligned_bases'] is not None and aln.query_alignment_length < filters['min_aligned_bases']:
                    reason = 'short_alignment'
                counts[reason] += 1
                aw.writerow((task['input_id'], read_id, reason))
                if reason != 'retained':
                    continue
                seq = aln.query_sequence.upper()
                qual = aln.qual
                coverage, variants, qualities = cigar_evidence(aln, reference, filters['min_base_quality'])
                rows.append((key, task['input_id'], read_id, task['sample'], aln.query_alignment_start,
                             aln.query_alignment_end, aln.reference_start, aln.reference_end,
                             aln.mapping_quality, json.dumps(coverage), json.dumps(variants), qualities))
                full.write(f'@{key}\n{seq}\n+\n{qual}\n')
        if records_read != task['records']:
            raise ValueError(f'Chunk record count differs: {records_read} != {task["records"]}')
        try:
            db.executemany('INSERT INTO seen VALUES (?)', seen)
            db.executemany('INSERT INTO reads VALUES (?,?,?,?,?,?,?,?,?,?,?,?)', rows)
        except sqlite3.IntegrityError:
            raise ValueError('Duplicate primary read ID within chunk') from None
        close_writer(db)
        db = None
        result = {'signature': chunk_signature(task, run_signature), 'counts': dict(counts),
                  'records': records_read, 'seconds': time.monotonic()-started,
                  'files': [record(directory/f) for f in CHUNK_FILES]}
        write_json(directory/'done.json', result)
        return result
    finally:
        if db is not None:
            db.close()


def discover_chunks(inputs, work, chunk_records, run_signature):
    work = Path(work)
    manifest = work/'chunks/index.json'
    bams = [record(work/(item['id']+'.aligned.bam')) for item in inputs]
    if manifest.exists():
        saved = json.loads(manifest.read_text())
        if saved['signature'] != run_signature or saved['bams'] != bams:
            raise ValueError('BAM/config changed since chunk discovery')
        return saved['chunks']
    chunks = []
    for item, bam_info in zip(inputs, bams):
        with pysam.AlignmentFile(bam_info['path'], 'rb', check_sq=False) as bam:
            start = bam.tell()
            n = 0
            for _ in bam:
                n += 1
                if n == chunk_records:
                    end = bam.tell()
                    chunks.append({'input_id': item['id'], 'sample': item['sample'], 'bam': bam_info['path'],
                                   'start': start, 'end': end, 'records': n,
                                   'directory': str(work/'chunks'/f'{len(chunks):06d}')})
                    start = end
                    n = 0
            if n:
                chunks.append({'input_id': item['id'], 'sample': item['sample'], 'bam': bam_info['path'],
                               'start': start, 'end': bam.tell(), 'records': n,
                               'directory': str(work/'chunks'/f'{len(chunks):06d}')})
    manifest.parent.mkdir(parents=True, exist_ok=True)
    write_json(manifest, {'signature': run_signature, 'bams': bams, 'chunks': chunks})
    return chunks


def merge_chunks(tasks, work, out, run_signature, progress):
    work, out = Path(work), Path(out)
    db_path = work / 'aligned.sqlite'
    reset_db(db_path)
    db = connect_writer(db_path)
    counts = Counter()
    try:
        with (work/'normalized.fastq.gz').open('wb') as full, \
             (out/'alignment_audit.tsv.gz').open('wb') as audit:
            audit.write(gzip.compress(b'input_id\tread_id\treason\n', mtime=0))
            for i, task in enumerate(tasks):
                saved = valid_chunk(task, run_signature)
                if saved is None:
                    raise ValueError('Cannot merge an incomplete chunk')
                directory = Path(task['directory'])
                uri = (directory / "evidence.sqlite").as_uri() + "?mode=ro"
                with closing(sqlite3.connect(uri, uri=True)) as source:
                    try:
                        db.executemany('INSERT INTO seen VALUES (?)', source.execute('SELECT read_key FROM seen ORDER BY rowid'))
                        db.executemany('INSERT INTO reads VALUES (?,?,?,?,?,?,?,?,?,?,?,?)', source.execute('SELECT * FROM reads ORDER BY rowid'))
                    except sqlite3.IntegrityError:
                        raise ValueError('Duplicate primary read ID across chunks') from None
                db.commit()
                for filename, dest in [('normalized.fastq.gz', full), ('audit.tsv.gz', audit)]:
                    with (directory/filename).open('rb') as src:
                        shutil.copyfileobj(src, dest, 4*1024*1024)
                counts.update(saved['counts'])
                write_json(progress, {'phase': 'merge', 'completed_chunks': i+1, 'total_chunks': len(tasks),
                                      'primary_reads': counts['primary_reads'], 'updated_at_epoch': time.time()})
            if not tasks:
                full.write(gzip.compress(b'', mtime=0))
        n_seen = db.execute('SELECT count(*) FROM seen').fetchone()[0]
        n_reads = db.execute('SELECT count(*) FROM reads').fetchone()[0]
        if n_seen != counts['primary_reads'] or n_reads != counts['retained']:
            raise ValueError('Merged database counts disagree with chunk counters')
        close_writer(db)
        db = None
        return counts
    finally:
        if db is not None:
            db.close()


def extract(cfg, reference, run_signature):
    work, out = Path(cfg['work_dir']), Path(cfg['output_dir'])
    execution = cfg['execution']
    progress = out / 'state/extraction_progress.json'
    write_json(progress, {'phase': 'discover', 'updated_at_epoch': time.time()})
    tasks = discover_chunks(cfg['inputs'], work, execution['chunk_records'], run_signature)
    results = {}
    remaining = []
    for i, task in enumerate(tasks):
        saved = valid_chunk(task, run_signature)
        if saved:
            results[i] = saved
        else:
            remaining.append((i, task))
    def update():
        write_json(progress, {'phase': 'extract', 'completed_chunks': len(results), 'total_chunks': len(tasks),
                              'primary_reads': sum(r['counts'].get('primary_reads', 0) for r in results.values()),
                              'workers': execution['evidence_workers'], 'updated_at_epoch': time.time()})
    update()
    iterator = iter(remaining)
    with ProcessPoolExecutor(max_workers=execution['evidence_workers'], mp_context=multiprocessing.get_context('spawn')) as pool:
        pending = {}
        def submit():
            check_space(cfg)
            while len(pending) < 2 * execution['evidence_workers']:
                entry = next(iterator, None)
                if entry is None:
                    break
                i, task = entry
                pending[pool.submit(process_chunk, task, reference, cfg['filters'], run_signature)] = i
        submit()
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                results[pending.pop(future)] = future.result()
            update()
            submit()
    counts = merge_chunks(tasks, work, out, run_signature, progress)
    for input_id, expected_count in json.loads((out / "state/fastq_counts.json").read_text()).items():
        actual = sum(results[i]['counts'].get('primary_reads', 0) for i, task in enumerate(tasks)
                     if task['input_id'] == input_id)
        if actual != expected_count:
            raise ValueError(f"FASTQ primary read count mismatch for {input_id}: {actual} != {expected_count}")
    expected = execution.get('expected_primary_reads')
    if expected is not None and counts['primary_reads'] != expected:
        raise ValueError('Primary read count differs from expected input records')
    write_json(out/'state/alignment_counts.json', dict(counts))
    write_json(progress, {'phase': 'complete', 'completed_chunks': len(tasks), 'total_chunks': len(tasks),
                          'primary_reads': counts['primary_reads'], 'updated_at_epoch': time.time()})
    return ['work/aligned.sqlite', 'work/normalized.fastq.gz',
            'alignment_audit.tsv.gz', 'state/alignment_counts.json', 'work/chunks/index.json']
