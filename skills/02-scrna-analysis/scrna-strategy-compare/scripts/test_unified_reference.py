"""Regression checks for grouped rankings, parent rejection, and local panel assets."""
import hashlib
import json
import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
import pandas as pd
from build_viewer import DeliveryFiles
from reference_assets import read_panel
from reference_metrics import compare_space,rank_signals
from reference_bridge import attach
from prepare_reference_panel import coordinates,emit

class UnifiedReferenceTests(unittest.TestCase):
    def test_joint_lineage_uses_unresolved_l2(self):
        frame=pd.DataFrame(dict(label=['','B','AT2','B','AT2','B'],unit=['a','a','b','b','c','c'],
                                parent=['Epithelial','Immune']*3))
        payload=dict(meta=frame,scope='',features=[],subgroups=[])
        cfg=dict(k=1,min_cells=2,min_units=2)
        def metric():
            d,_,_=compare_space(np.array([0,10,0,10,0,10],float)[:,None],payload,'pca',cfg,identity=False)
            return d[(d.scope=='summary')&(d.metric=='l1_macro_f1')].iloc[0]
        self.assertEqual(metric().value,1)
        self.assertEqual(metric().cells,6)
        payload['scope']='Immune'
        self.assertTrue(np.isnan(metric().value))

    def test_joint_without_independent_replicates(self):
        md=pd.DataFrame(dict(label=['B','AT2'],unit=['one','one'],parent=['Immune','Epithelial']))
        payload=dict(meta=md,scope='',features=[],subgroups=[])
        m,s,e=compare_space(np.array([[0.],[1.]]),payload,'x',dict(k=1,min_cells=1,min_units=1),identity=False)
        self.assertEqual(m.metric.tolist(),['l1_macro_f1'])
        self.assertTrue(m.value.isna().all())
        self.assertIn('cross-unit',m.reason.iloc[0])
        self.assertTrue(s.empty and e.empty)

    def test_common_support_and_grades(self):
        meta={k:dict(id=k,name=k,study='paper',model='trigger',dataset='assay',kind='state',grade=g)
              for k,g in [('x','candidate'),('y','author')]}
        r=[]
        for k in meta:
            for i in ['a','b','c','d']:
                for v in ['one','two']:
                    rho=.75 if (k=='x')==(v=='one') else .4
                    if i=='d':rho=1 if v=='one' else np.nan
                    r.append(dict(population='AT2',unit=i,space=v,id=k,rho=rho))
        eff=pd.DataFrame(columns=['population','id','stratum','space','delta'])
        single,groups=rank_signals(pd.DataFrame(r),eff,meta)
        self.assertTrue(single.units.eq(3).all())
        self.assertTrue(single.mean_abs_shift.isna().all())
        self.assertEqual(dict(groups[groups['rank']==1].set_index('grade').space),{'author':'two','candidate':'one'})
        self.assertFalse(len(rank_signals(pd.DataFrame(r),eff,meta,min_units=4)[0]))

    def test_reject_incompatible_or_unaligned_inputs(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)
            (path/'manifest.json').write_text('{}')
            (path/'mapping.json').write_text(json.dumps({'manifest_sha256':hashlib.sha256(b'{}').hexdigest()}))
            x=pd.DataFrame(dict(cell_id=['01','02'],reference_parent=['Immune','Stromal'],reference_label=['B_cell','Pericyte']))
            x.to_csv(path/'assignments.tsv.gz',sep='\t',index=False)
            settings=dict(species='Mus musculus',tissue='lung',mapping='.',scope='Immune')
            cfg=dict(mouse_lung_reference=settings,unit='mouse',unknown=['unknown'],markers={'B_cell':'held'})
            with patch('reference_bridge.reference',return_value=path):
                raw=pd.DataFrame(index=['02','01'])
                attach(cfg,path,raw)
                self.assertEqual(list(raw.mlr_label),['unknown','B_cell'])
                self.assertRaises(ValueError,attach,cfg,path,pd.DataFrame(index=['01','03']))
                settings['scope']=None  # template default for a mixed-lineage comparison
                mixed=pd.DataFrame(index=['02','01'])
                self.assertEqual(attach(cfg,path,mixed)['scope'],'')
                self.assertEqual(list(mixed.mlr_label),['Pericyte','B_cell'])
                for invalid in (False,'None','Brain'):
                    settings['scope']=invalid
                    self.assertRaisesRegex(ValueError,'Invalid reference lineage',attach,cfg,path,mixed)
                settings['scope']='Immune'
                settings['species']='Homo sapiens'
                self.assertRaises(ValueError,attach,cfg,path,raw)
                settings['mode']='off'
                self.assertIsNone(attach(cfg,path,raw))

    def test_panel_bytes(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)
            (path/'xy.tsv').write_text('cell_id\tx\ty\nB\t1\t2\nA\t3\t4\n')
            (path/'view.tsv').write_text('record\tembedding\tpath\tx\ty\nrec\tUMAP\txy.tsv\tx\ty\n')
            tab=coordinates(path/'view.tsv',pd.Index(['A','B']),path)
            coord=path/tab['rec']['UMAP']
            np.testing.assert_array_equal(np.fromfile(coord,dtype='<f8'),[3,1,4,2])
            self.assertRaises(ValueError,coordinates,path/'view.tsv',pd.Index(['X','B']),path)
            block=emit(path,np.array([1,0]),'<u2')
            tracks=[dict(id=k,name=k,layer=k,file=block,categories=['A','B'],counts=[1,1]) for k in ['L1','L2']]
            d=dict(format=1,n_cells=2,models={},version='1',manifest_sha256='a'*64,tracks=tracks,coordinates=tab)
            f=path/'index.json';f.write_text(json.dumps(d))
            rec=[dict(id='rec',views={'UMAP':{}})]
            panel=read_panel(f,rec,DeliveryFiles(path/'viewer.html'))
            self.assertTrue(panel['tracks'][0]['url'].endswith('.js'))
            (path/block).write_bytes(b'xxxx')
            self.assertRaises(ValueError,read_panel,f,rec,DeliveryFiles(path/'viewer.html'))
            self.assertRaises(ValueError,read_panel,f,[],DeliveryFiles(path/'viewer.html'))
if __name__=='__main__':unittest.main()
