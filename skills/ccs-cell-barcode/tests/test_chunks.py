"""Chunk boundaries, global duplicate rejection and incomplete-worker recovery."""
import copy
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest

try:
    import pysam
except ImportError:
    raise unittest.SkipTest("pysam unavailable")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'scripts'))
from evidence_parallel import discover_chunks, process_chunk, merge_chunks, valid_chunk
from ccs_cell_barcode import DEFAULTS


class ChunkTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='e01-chunk-test-')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.work = self.root/'work'; self.work.mkdir()
        self.out = self.root/'out'; self.out.mkdir()
        self.reference = 'ACGT'*30
        self.filters = copy.deepcopy(DEFAULTS['filters'])
        self.signature = 'fixed-test-run'

    def bam(self, names):
        header = {'HD': {'VN':'1.6'}, 'SQ': [{'SN':'T','LN':120}]}
        with pysam.AlignmentFile(str(self.work/'lib.aligned.bam'), 'wb', header=header) as b:
            for name in names:
                r = pysam.AlignedSegment(b.header)
                r.query_name = name; r.query_sequence = self.reference
                r.query_qualities = pysam.qualitystring_to_array('I'*120)
                r.flag = 0; r.reference_id = 0; r.reference_start = 0
                r.mapping_quality = 60; r.cigarstring = '120M'
                b.write(r)
        return discover_chunks([{'id':'lib','sample':None}], self.work, 2, self.signature)

    def test_order_boundary_and_completed_chunk_reuse(self):
        tasks = self.bam(['a','b','c','d','e'])
        self.assertEqual([t['records'] for t in tasks], [2,2,1])
        for task in reversed(tasks):
            process_chunk(task,self.reference,self.filters,self.signature)
        first = Path(tasks[0]['directory'])/'done.json'; mtime=first.stat().st_mtime_ns
        process_chunk(tasks[0],self.reference,self.filters,self.signature)
        self.assertEqual(mtime, first.stat().st_mtime_ns)
        counts = merge_chunks(tasks,self.work,self.out,self.signature,self.out/'progress.json')
        self.assertEqual(counts['primary_reads'],5)
        with gzip.open(self.work/'normalized.fastq.gz','rt') as h:
            headers=[line.strip() for i,line in enumerate(h) if i%4==0]
        self.assertEqual(headers,['@lib::'+x for x in ['a','b','c','d','e']])
        with gzip.open(self.out/'alignment_audit.tsv.gz','rt') as h:
            self.assertEqual(len(list(h)),6)

    def test_duplicate_across_chunks_rejected(self):
        tasks=self.bam(['a','b','a'])
        for task in tasks:process_chunk(task,self.reference,self.filters,self.signature)
        with self.assertRaisesRegex(ValueError,'across chunks'):
            merge_chunks(tasks,self.work,self.out,self.signature,self.out/'progress.json')

    def test_failed_worker_has_no_complete_marker_and_can_retry(self):
        task=self.bam(['a','b'])[0]
        bad={**task,'records':3}
        with self.assertRaisesRegex(ValueError,'record count'):
            process_chunk(bad,self.reference,self.filters,self.signature)
        self.assertFalse((Path(task['directory'])/'done.json').exists())
        result=process_chunk(task,self.reference,self.filters,self.signature)
        self.assertEqual(result['counts']['primary_reads'],2)
        self.assertIsNotNone(valid_chunk(task,self.signature))
        with self.assertRaisesRegex(ValueError,'signature'):
            valid_chunk(task,'changed-run')

    def test_missing_chunk_artifact_recomputed(self):
        task=self.bam(['a'])[0]
        process_chunk(task,self.reference,self.filters,self.signature)
        (Path(task['directory'])/'normalized.fastq.gz').unlink()
        self.assertIsNone(valid_chunk(task,self.signature))
        process_chunk(task,self.reference,self.filters,self.signature)
        self.assertIsNotNone(valid_chunk(task,self.signature))


if __name__=='__main__':unittest.main()
