"""Exercise count checks and mixed ID inputs independently of any study data."""
import sys
import tempfile
import unittest
from pathlib import Path
import anndata as ad
import pandas as pd
import numpy as np
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from prepare_symbols import prepare
from map_reference import input_matrix


class GeneSymbols(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.src = self.folder/'rna.h5ad'
        self.table = self.folder/'genes.tsv'
        self.out = self.folder/'normalized_names'
        self.table.write_text('gene_id\tsymbol\nENSG0001\tA\nENSG0002\tA\nENSG0003\tENSG0003\nENSG0004\tB\n')
        self.a = ad.AnnData(sparse.csr_matrix([[1, 3, 2, 5], [0, 1, 1, 0]], dtype='i4'),
                            obs=pd.DataFrame(index=['c1', 'c2']),
                            var=pd.DataFrame({'name':['A', 'A', 'ENSG0003', 'B']},
                                             index=['ENSG0001.9', 'ENSG0002', 'ENSG0003', 'B']))
        self.a.layers['counts'] = self.a.X.copy()
        self.a.write_h5ad(self.src)

    def test_gene_table(self):
        with self.assertRaisesRegex(ValueError, 'prepare_symbols.py'):
            input_matrix(self.src)
        result = prepare(self.src, self.out, gene_table=self.table)
        self.assertEqual((result['source_umi'], result['omitted_umi'], result['output_umi']), (13, 3, 10))
        self.assertEqual(result['merged_rows'], 1)
        self.assertRaises(FileExistsError, prepare, self.src, self.out, gene_table=self.table)
        x = ad.read_h5ad(self.out/'query.h5ad')
        self.assertEqual(x.var_names.tolist(), ['A','B'])
        self.assertEqual(x.obs_names.tolist(), ['c1','c2'])
        np.testing.assert_array_equal(x.X.toarray(), [[4,5], [1,0]])
        self.assertEqual(len(x.obs.columns), 0)

    def test_named_layer(self):
        self.a.X = self.a.X.multiply(.5)
        self.a.write_h5ad(self.src)
        self.assertRaises(ValueError, prepare, self.src, self.out, var_column='name')
        x = prepare(self.src, self.out, var_column='name', layer='layer:counts')
        self.assertEqual(x['output_umi'], 10)
        self.assertEqual(x['omitted_umi'], 3)

    def test_invalid_source(self):
        self.table.write_text(self.table.read_text()+'ENSG0001.1\tZ\n')
        self.assertRaises(ValueError, prepare, self.src, self.out, gene_table=self.table)
        self.table.write_text('gene_id\tsymbol\nENSG0002\tA\n')
        self.assertRaises(ValueError, prepare, self.src, self.out, gene_table=self.table)
        self.a.uns['organism_ontology_term_id']='NCBITaxon:10090'
        self.a.write_h5ad(self.src)
        self.assertRaises(ValueError, prepare, self.src, self.out, var_column='name')

    def test_placeholder(self):
        self.a.var_names=['A','C','ENSG0003','B']
        self.a.write_h5ad(self.src)
        result = prepare(self.src, self.out)
        self.assertEqual(result['symbols'], 3)
        self.assertEqual(result['omitted_features'], 1)
        self.assertEqual(result['omitted_umi'], 3)


if __name__ == '__main__':
    unittest.main()
