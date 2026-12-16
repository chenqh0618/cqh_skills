"""Public API, integrity, expression orientation and scoring invariants on the bundled release."""
from pathlib import Path
import csv,gzip,json,os,re,subprocess,sys,tempfile,unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
from ref_store import resolve,verify
from mouse_lung_reference import MouseLungReference
from validate_reference import check
from score_states import ranked_block
from map_reference import input_matrix
from identity_model import discriminate,apply_calls

class TestReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.path=ROOT/'references/v1.0'
        cls.ref=MouseLungReference(cls.path,'1.0')
    def command(self,name,*args):
        return subprocess.check_output([sys.executable,'-B',str(ROOT/'scripts'/name),*map(str,args),
                    '--reference',str(self.path)],text=True)
    def test_validation(self):
        report=check(self.path)
        self.assertEqual(report['studies'],14)
        self.assertEqual(report['entries'],607)
        r=self.ref
        self.assertEqual(len(r.models),11)
        self.assertEqual(sum(x['has_profile'] for x in r.entries.values()),521)
        self.assertTrue(all(q['grade'] in {'paper','atlas','author','candidate'} for q in r.entries.values()))
        self.assertEqual(len(list(r.query(grade='candidate'))),135)
        self.assertEqual(len(list(r.query(grade='paper'))),86)
    def test_public_catalogue(self):
        """The offline page must retain all candidates, with the same source notes."""
        with tempfile.TemporaryDirectory() as tmp:
            fresh=Path(tmp)/'explorer.html'
            self.command('build_explorer.py','--out',fresh)
            page=fresh.read_text(encoding='utf8')
            self.assertEqual(page,(ROOT/'assets/reference_explorer.html').read_text(encoding='utf8'))
        payload=json.loads(re.search(r'<script id="payload" type="application/json">(.*?)</script>',page,re.S)[1])
        notice=(ROOT/'references/NOTICE.md').read_text(encoding='utf8')
        self.assertEqual(payload['notices'],notice)
        self.assertIn('LMEX0000004397',notice)
        self.assertIn('U24-HL148865',notice)
        self.assertIn('Apache License',payload['upstream_license'])
        self.assertEqual(len([s for s in notice.splitlines() if s.startswith('### ')]),len(payload['studies']))
        for study in payload['studies']:
            self.assertIn(study['data_url'],notice)
            if study['doi'].startswith('10.'):
                self.assertIn(study['paper'],notice)
        expected={}
        with gzip.open(self.path/'markers.tsv.gz','rt',encoding='utf8') as stream:
            for rec in csv.DictReader(stream,delimiter='\t'):
                expected.setdefault(rec['id'],[[],[]])[int(rec['direction']=='-')].append(rec['gene'])
        self.assertEqual(payload['markers'],expected)
    def test_paths(self):
        self.assertEqual(resolve(self.path/'manifest.json','v1.0'),self.path)
        self.assertEqual(resolve(self.path.parent,'1.0'),self.path)
        with patch.dict(os.environ,{'MOUSE_LUNG_REFERENCE_DIR':'/not-an-installed-mouse-lung-reference'}):
            self.assertRaises(FileNotFoundError,resolve)
            self.assertEqual(resolve(self.path),self.path)
        self.assertRaises(ValueError,resolve,self.path,'2.0')
        self.assertRaises(ValueError,resolve,self.path,'../v1.0')
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)
            (p/'manifest.json').write_text(json.dumps({'files':{}}))
            self.assertRaises(ValueError,verify,p)
    def test_lookup(self):
        r=self.ref
        selected=list(r.query(study='GSE168299',celltype='AT2',arm='RA',time='10mo'))
        self.assertTrue(selected)
        self.assertTrue(list(r.query('DATP')))
        self.assertEqual({x['id'] for x in r.query(celltype='CAP1')},{x['id'] for x in r.query(celltype='gCap')})
        self.assertTrue(any(v['grade']=='author' for v in r.query('Krt8')))
        m=json.loads(self.command('lookup.py','study','GSE168299','--celltype','AT2','--arm','RA','--time','10mo','--support'))
        self.assertEqual(m['matches'],len(selected))
        self.assertEqual({i['arm'] for i in m['entries'][0]['support']},{'CS','RA'})
        extra=list(r.query('recruited monocytes',study='GSE141259',grade='paper'))
        self.assertEqual(len(extra),1)
        self.assertFalse(r.support(extra[0]['id']))
        self.assertRaises(KeyError,r.matrix,[extra[0]['id']])
    def test_matrix_exports(self):
        r=self.ref
        ids=[q['id'] for q in r.query(celltype='AT2',study='GSE168299') if q['has_profile']]
        keys,genes,values=r.matrix(ids,['Sftpc','Ager'])
        self.assertEqual((keys,genes),(ids,['Sftpc','Ager']))
        self.assertTrue(np.isfinite(values).all())
        with tempfile.TemporaryDirectory() as tmp:
            for fmt in ['gmt','npz','registry','json','support','markers','centroids']:
                path=Path(tmp)/fmt
                self.command('export_reference.py','study','GSE168299','--celltype','AT2','--format',fmt,'--out',path)
                self.assertGreater(path.stat().st_size,10)
            df=pd.read_csv(Path(tmp)/'centroids',sep='\t',index_col='gene')
            np.testing.assert_allclose(values,df.loc[genes,ids].to_numpy().T,rtol=1e-5)
            with np.load(Path(tmp)/'npz',allow_pickle=False) as z:self.assertEqual(set(z['ids']),set(ids))
    def test_zero_and_ties(self):
        x=csr_matrix(np.array([[2,0,2,1],[0,0,0,0]],np.float32))
        np.testing.assert_array_equal(ranked_block(x,4).toarray(),[[2.5,0,2.5,1],[0,0,0,0]])
        with np.load(self.path/'identity.npz',allow_pickle=False) as model:
            g=pd.Index(np.union1d(model['genes'],model['ec_genes']))
            d,_=discriminate(csr_matrix((1,len(g)),dtype='f4'),g,model)
            q=apply_calls(d,pd.read_csv(self.path/'calibration.tsv',sep='\t'))
            self.assertEqual(q.l2.iloc[0],'unknown')
            self.assertEqual(q.l1.iloc[0],'unknown')
            self.assertRaises(ValueError,discriminate,csr_matrix((2,1)),pd.Index(['Krt8']),model)
    def test_reject_negative(self):
        import anndata as ad
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'negative.h5ad'
            ad.AnnData(csr_matrix([[1.,-1.]]),layers={'counts':csr_matrix([[2.,3.]])}).write_h5ad(f)
            self.assertRaises(ValueError,input_matrix,f)
            x,_,_=input_matrix(f,'layer:counts')
            np.testing.assert_allclose(x.toarray(),np.log1p([[4000.,6000.]]),rtol=1e-6)
            self.assertRaises(ValueError,input_matrix,f,'layer:missing')
if __name__=='__main__':unittest.main()
