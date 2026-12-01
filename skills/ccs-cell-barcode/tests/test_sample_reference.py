"""Boundary and allele semantics for fixed-coordinate sample calibration."""
from contextlib import closing
import json
import sqlite3
import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from sample_reference import choose, calibrated_census
from analysis_interval import project, resolve_interval
from sample_recall import Recoder
from barcode_core import vote


class SampleReferences(unittest.TestCase):
    def test_threshold_and_deletions(self):
        for counts,expected in [({},'G'),({'A':9,'DEL':1},'G'),({'A':10,'DEL':1},'A'),
                                ({'A':5,'C':5},'G'),({'T':1},'T')]:
            self.assertEqual(choose('G',counts),expected)

    def test_interval_bounds(self):
        self.assertEqual(resolve_interval(None,'HMF9','CGTA'),[1,4])
        self.assertEqual(resolve_interval('full','custom','CGTA'),[1,4])
        for value in ([0,4],[2,1],[1,5],[True,3],['1',4]):
            with self.subTest(value=value),self.assertRaises(ValueError):
                resolve_interval(value,'custom','CGTA')

    def test_boundary_deletion_does_not_restore_reference(self):
        # Callable region 3..8. DEL at 2 deletes 3,4. DEL at 7 deletes 8,9.
        # A separate read can still provide callable evidence at 3 and 8.
        changes=[[2,'CGT','C','DEL'],[4,'T','TA','INS'],[5,'A','T','SNV'],[7,'GTA','G','DEL']]
        coverage,events=project('[[0,10]]',json.dumps(changes),3,8)
        self.assertEqual(json.loads(coverage),[[4,7]])
        self.assertEqual(json.loads(events),[[5,'A','T','SNV']])
        self.assertEqual(json.loads(project('[[0,10]]','[]',3,8)[0]),[[2,8]])
        inside=[[3,'GT','G','DEL'],[7,'G','GC','INS'],[8,'T','C','SNV']]
        self.assertEqual(json.loads(project('[[0,10]]',json.dumps(inside),3,8)[1]),inside)

    def test_reference_census_only_sees_assay_interval(self):
        ref='ACGTAC'
        with closing(sqlite3.connect(':memory:')) as db:
            db.execute('CREATE TABLE evidence (cell_key,coverage,variants)')
            events=[[1,'A','T','SNV'],[2,'CG','C','DEL'],[4,'T','A','SNV']]
            db.execute('INSERT INTO evidence VALUES (?,?,?)',('K','[[0,6]]',json.dumps(events)))
            table,nreads=calibrated_census(db,ref,['S'],{'K':'S'},[3,6])
        self.assertEqual(nreads,{'S':1})
        self.assertEqual(''.join(r[0] for r in table['S']),'ACGAAC')
        self.assertEqual([r[1] for r in table['S']],[0,0,0,1,1,1])

    def test_reverse_substitution_and_no_call(self):
        r=Recoder('G','A')
        self.assertEqual(r.translate((0,),'[]')[0],((1,'A','G','SNV'),))
        self.assertEqual(r.translate((0,),'[[1,"G","A","SNV"]]')[0],())
        self.assertEqual(r.translate((),'[]')[0],())

    def test_same_anchor_and_deletion_span(self):
        r=Recoder('GGTC','TACC')
        found,_=r.translate((0,1,2),'[[1,"G","GA","INS"],[1,"GGT","G","DEL"]]')
        self.assertEqual(set(found),{(1,'T','G','SNV'),(1,'T','TA','INS'),(1,'TAC','T','DEL')})

    def test_unchanged(self):
        r=Recoder('ACGT','ACGT')
        self.assertEqual(r.translate((),'[[2,"C","T","SNV"]]')[0],((2,'C','T','SNV'),))


if __name__=='__main__':unittest.main()
