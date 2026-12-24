"""Public read, layer validation, signature coverage, frozen identity and host binding."""
import csv, os,sys,unittest,tempfile,json,shutil,subprocess,gzip
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
S=ROOT/'scripts'
sys.path.insert(0,str(S))
from human_lung_reference import HumanLungReference
from ref_store import resolve,verify,digest,protect_outputs,config_path
from map_reference import input_matrix
from identity_model import STAGES,discriminate,filename,apply_calls
from score_states import component_set,ranked_block
from lookup import support_filter,supported
from unittest.mock import patch

class TestPack(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref=HumanLungReference(reference=os.environ.get('HLR_TEST_PACK',ROOT/'references'/'v1.0'))
        cls.pack=cls.ref.path
    def test_same_unit(self):
        ok=list(self.ref.query(study='GSE173896',smoking='former',condition='COPD',quit_min_months=24))
        self.assertTrue(ok)
        self.assertFalse(list(self.ref.query(study='GSE173896',condition='COPD',smoking='never')))
        self.assertFalse(list(self.ref.query(smoking='never',quit_min_months=0)))
        self.assertFalse(list(self.ref.query(study='GSE173896',quit_min_months=121,condition='NonTumor')))
        self.assertFalse(list(self.ref.query(study='GSE173896',quit_min_months=181)))
        self.assertRaises(ValueError,lambda:list(self.ref.query(quit_min_months=-1)))
    def test_matrices(self):
        ids=[v['id'] for v in self.ref.query(celltype='AT2',stage='adult') if v['has_profile']][:3]
        self.assertEqual(len(ids),3)
        a,b,x=self.ref.matrix(ids[::-1],['SFTPC','AGER'])
        self.assertEqual(list(a),ids[::-1]);self.assertEqual(x.shape,(3,2))
        self.assertRaises(KeyError,self.ref.matrix,ids,['not_a_symbol'])
        paper=next(self.ref.query(grade='paper'))
        self.assertRaises(KeyError,self.ref.matrix,[paper['id']])
    def test_stage_read(self):
        for stage in STAGES:
            self.assertTrue(list(self.ref.query(stage=stage)))
            with np.load(self.pack/filename(stage),allow_pickle=False) as d:
                mod=dict(d)
            fake=sparse.csr_matrix((1,len(mod['genes'])),dtype='f4')
            out,_=discriminate(fake,mod['genes'],mod)
            rules=pd.read_table(self.pack/'calibration.tsv')
            y=apply_calls(out,rules[rules.stage==stage])
            self.assertEqual(y.l1.iloc[0],'unknown')
            self.assertEqual(y.l2.iloc[0],'unknown')
            self.assertRaises(ValueError,discriminate,fake[:,:5],mod['genes'][:5],mod)
    def test_guard(self):
        self.assertRaises(ValueError,resolve,self.pack,'5.4')
        self.assertRaises(ValueError,protect_outputs,self.pack/'processed'/'other')
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);(p/'manifest.json').write_text('{"schema":1,"species":"Mus musculus","version":"1.0"}')
            self.assertRaises(ValueError,resolve,p)
            with patch.dict(os.environ,{'XDG_CONFIG_HOME':t,'HUMAN_LUNG_REFERENCE_DIR':str(self.pack)}):
                self.assertEqual(resolve(),self.pack)
                os.environ['HUMAN_LUNG_REFERENCE_DIR']=str(p/'missing')
                self.assertRaises(FileNotFoundError,resolve)
                self.assertEqual(resolve(self.pack),self.pack)
    def test_config(self):
        with tempfile.TemporaryDirectory() as td,patch.dict(os.environ,{'XDG_CONFIG_HOME':td,'HUMAN_LUNG_REFERENCE_DIR':''}):
            c=config_path();c.parent.mkdir(parents=True)
            c.write_text('{}')
            self.assertRaises(ValueError,resolve)
            self.assertEqual(resolve(self.pack),self.pack)
    def test_score(self):
        z=sparse.csr_matrix(np.array([[5,5,1,0]],dtype='f4'))
        np.testing.assert_allclose(ranked_block(z,10).toarray(),[[8.5,8.5,7,0]])
        refs=[dict(id='T',study='S',name='T',positive=['A','B','C'],negative=[]),
              dict(id='N',study='S',name='N',positive=[],negative=['A','D'])]
        _,c=component_set(pd.Index(['A','D']),refs,1500)
        self.assertEqual(c.usable.tolist(),[False,True])
    def test_layers(self):
        with tempfile.TemporaryDirectory() as p:
            x=sparse.csr_matrix(([3,1,2],([0,0,1],[0,1,3])),shape=(2,4000),dtype='f4')
            a=ad.AnnData(x,obs=pd.DataFrame(index=['one','two']),var=pd.DataFrame(index=['A','A']+['GENE'+str(i) for i in range(3998)]))
            a.layers['counts']=x.copy()
            path=Path(p)/'a.h5ad';a.write_h5ad(path)
            z,g,c=input_matrix(path,'layer:counts')
            self.assertEqual(len(g),3999);self.assertAlmostEqual(float(z[0,0]),np.log1p(10000),places=5)
            self.assertRaises(ValueError,input_matrix,path,'log1p')
            a.var_names_make_unique();a.uns['species']='Mus musculus';a.write_h5ad(path)
            self.assertRaises(ValueError,input_matrix,path)
            a.uns['species']='Homo sapiens';a.obs_names=['cell','cell'];a.write_h5ad(path)
            self.assertRaises(ValueError,input_matrix,path)
            a.obs_names=['one','two'];a.X=x.multiply(0.75).tocsr();a.write_h5ad(path)
            self.assertRaises(ValueError,input_matrix,path)
    def test_full(self):
        if not (self.pack/'matrices.tsv').is_file():self.skipTest('external full pack only')
        ids=[r['id'] for r in self.ref.query(study='GSE173896',smoking='former',celltype='AT2') if r['has_profile']]
        frame=self.ref.unit_frame(ids,['SFTPC','AGER'],quit_min_months=24,smoking='former')
        self.assertTrue((pd.to_numeric(frame.quit_months)>=24).all())
        self.assertTrue(frame.smoking.eq('former').all())
        self.assertTrue(len(frame)>0)
        self.assertTrue((frame.SFTPC>=0).all())
if __name__=='__main__':unittest.main()
