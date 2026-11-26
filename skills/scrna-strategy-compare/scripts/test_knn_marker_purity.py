import unittest
import numpy as np
import pandas as pd
from knn_marker_purity import exact_neighbors, edge_counts, high_signal_masks, rank_purities, score_rows


class NeighborPurityTests(unittest.TestCase):
    def test_ties_self_and_prefixes(self):
        # Five coincident cells force expansion past the query boundary.
        x=np.array([[0.],[0.],[0.],[0.],[0.],[2.]])
        ids=np.array(["z","a","c","b","d","x"])
        nn=exact_neighbors(x,ids,2,block_size=2)
        np.testing.assert_array_equal(nn[0],[1,3])
        np.testing.assert_array_equal(nn[1],[3,2])
        np.testing.assert_array_equal(nn[5],[1,3])
        self.assertFalse(np.any(nn==np.arange(6)[:,None]))
        permutation=[3,5,1,0,4,2]
        again=exact_neighbors(x[permutation],ids[permutation],2)
        np.testing.assert_array_equal(ids[permutation][again],ids[nn][permutation])

    def test_hand_counts_and_three_k(self):
        x=np.array([[0.],[1.],[3.],[10.]])
        neighbors=exact_neighbors(x,list("abcd"),3)
        high=np.array([[1,0],[1,0],[0,0],[0,1]],dtype=bool)
        edges=edge_counts(neighbors,high,np.array([0,1,0,0]),2,[1,2,3],2)
        np.testing.assert_array_equal(edges[:,:,0],[[1,1],[1,1],[1,1]])
        self.assertFalse(edges[:,:,1].any())
        for i,k in enumerate([1,2,3]):
            rows=score_rows([("gene","x"),("gene","single")],4,high.sum(axis=0),[3.,2.],k,edges[i].sum(axis=0),"b")
            self.assertEqual(rows[0]["purity"],1/k)
            self.assertEqual(rows[0]["baseline"],1/3)
            self.assertEqual(rows[1]["purity"],0)

    def test_high_masks_and_flat_ranking(self):
        a=np.array([[0.,0.,np.nan],[0.,1.,np.nan],[0.,1.,np.nan],[0.,2.,np.nan]])
        high,cut=high_signal_masks(a,.5)
        np.testing.assert_array_equal(high.sum(axis=0),[0,3,0])
        self.assertTrue(np.isnan(cut[2]))
        names=[("gene",i) for i in ["zero","one","flat","all","winner"]]
        h=[0,1,2,4,2];cuts=[0,1,1,1,1];raw=[]
        for branch,k,edges in [("z",2,[0,0,2,8,2]),("a",1,[0,0,1,4,1]),("m",3,[0,0,3,12,1])]:
            raw+=score_rows(names,4,h,cuts,k,edges,branch)
        top,bad=rank_purities(pd.DataFrame(raw))
        self.assertEqual(top.branch.tolist(),["a","z","m"])
        self.assertEqual(top.same_purity_branches.tolist(),[2,2,1])
        self.assertEqual(set(bad.signal),{"zero","one","flat","all"})

    def test_invalid_input(self):
        with self.assertRaises(ValueError):exact_neighbors([[0],[1]],["a","a"],1)
        with self.assertRaises(ValueError):exact_neighbors([[0],[1]],["a","b"],2)
        with self.assertRaises(ValueError):high_signal_masks([[0],[np.nan]])


if __name__=="__main__":
    unittest.main()

