"""Exercise the ranking rules on integer counts, including degenerate signals."""
import unittest
from rank_signal_clusters import top_clusters


def rows(branch='A', res=0.1, sizes=(3,7), hits=(2,1), pc=10):
    return [dict(signal_type='gene', signal='X', branch=branch, normalization='LN', integration='none',
                 reduction='pca', hvg='2000', pc=str(pc), k='10', resolution=str(res), cluster=str(c),
                 top_pct='10', cutoff='1', n_cells=str(sum(sizes)), n_clusters=str(len(sizes)),
                 n_high=str(sum(hits)), size=str(n), hits=str(h))
            for c, (n,h) in enumerate(zip(sizes,hits),1)]


class RankTests(unittest.TestCase):
    def test_one_per_graph_and_cross_branch_ties(self):
        data = rows() + rows(res=0.2) + rows(res=0.3,sizes=(2,8)) + rows('B',pc=20)
        data += rows('C') + rows('D') + rows('single',sizes=(10,),hits=(3,))
        winners, _ = top_clusters(reversed(data))
        self.assertEqual([(r['branch'],r['resolution']) for r in winners],[('A','0.3'),('B','0.1'),('C','0.1')])
        self.assertEqual(winners[1]['same_f1_branches'],3)
        self.assertAlmostEqual(winners[0]['f1'],4/5)

    def test_exact_tie_then_numeric_resolution_and_label(self):
        a = rows(res=1,sizes=(5,5),hits=(1,1))
        a[0]['cluster']='10'
        a[1]['cluster']='2'
        b = [dict(r,resolution='0.2') for r in a]
        winners, notes = top_clusters(a+b)
        self.assertEqual((winners[0]['resolution'],winners[0]['cluster'],winners[0]['same_f1_in_branch']),('0.2','2',4))
        self.assertTrue(notes)

    def test_purity_breaks_f1_tie(self):
        # Both best clusters score 2/3: 2/(3+3) doubled vs 3/(6+3) doubled.
        a = rows(sizes=(6,4),hits=(3,0))
        b = rows('B',sizes=(3,7),hits=(2,1))
        self.assertEqual(top_clusters(a+b)[0][0]['branch'],'B')

    def test_streamed_and_unsorted_agree(self):
        data=[]
        for branch in ("A","B","C","D"):
            for r in range(1,12):
                for signal in ("X","Y","Z"):
                    data.extend(dict(item,signal=signal) for item in rows(branch,r,sizes=(2+r%6,8-r%6)))
        grouped=top_clusters(iter(data),grouped=True)
        reference=top_clusters(data[::2]+data[1::2])
        self.assertEqual(grouped,reference)

    def test_ineligible_signals_and_invalid_counts(self):
        for counts in (rows(hits=(0,0)), rows(hits=(3,7)), rows(sizes=(10,),hits=(1,))):
            winners, notes = top_clusters(counts)
            self.assertEqual(winners,[])
            self.assertTrue(notes)
        with self.assertRaises(ValueError):
            top_clusters(rows()[:1])


if __name__ == '__main__':
    unittest.main()
