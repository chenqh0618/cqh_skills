"""Run the public command line on small cell subsets. Only uses a supplied full study store."""
from pathlib import Path
import gzip, json, os, subprocess, sys, tempfile, unittest
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
home=Path(__file__).resolve().parents[1]
scripts=home/'scripts'
sys.path.insert(0,str(scripts))
from ref_store import digest
from sources import normalize
pack=Path(os.getenv('HLR_TEST_PACK',home/'references'/'v1.0'))
store=Path(os.getenv('HLR_TEST_MATRICES',pack))
def execute(name,*args,fail=False):
    cmd=[sys.executable,str(scripts/name),*map(str,args),'--reference',str(pack)]
    r=subprocess.run(cmd,capture_output=True,text=True)
    if bool(r.returncode)!=fail:raise AssertionError(' '.join(cmd)+' '+r.stdout[-300:]+' '+r.stderr[-800:])
    return r

class Workflows(unittest.TestCase):
    def test_year(self):
        z=json.loads(execute('lookup.py','study','GSE302339','--support','--quit-year',2009,'--unit-type','donor').stdout)
        records=[v for q in z['entries'] for v in q['support']]
        self.assertTrue(records)
        self.assertTrue(all(v['quit_year']=='2009' and v['quit_months']=='unknown' for v in records))
        found=execute('lookup.py','all','--quit-year',2009,'--quit-min-months',0)
        self.assertEqual(json.loads(found.stdout)['matches'],0)
        execute('lookup.py','all','--quit-min-months',6,'--quit-max-months',5,fail=True)
    def test_export(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'table.tsv.gz'
            execute('export_reference.py','study','GSE173896','--format','support','--quit-min-months',24,'--condition','COPD','--out',p)
            x=pd.read_table(p)
            if json.loads((pack/'manifest.json').read_text()).get('distribution') == 'public-aggregate':
                self.assertFalse({'donor_id','library_id','source_units','sample_id','block'} & set(x))
                self.assertTrue((x.blocks > 0).all())
                execute('lookup.py','all','--donor-id','test',fail=True)
            else:
                self.assertEqual(x.donor_id.nunique(),4)
            self.assertTrue((x.quit_months>=24).all())
            execute('export_reference.py','all','--format','support','--out',p,fail=True)
            y=p.parent/'immune.gmt'
            execute('export_reference.py','cellclass','Immune','--grade','paper','--format','gmt','--out',y)
            self.assertTrue('_positive' in y.read_text() and '_negative' in y.read_text())
            self.assertTrue(all(len(r.split('\t'))>=3 for r in y.read_text().splitlines()))
    @unittest.skipUnless((store/'processed/GSE178360.h5ad').is_file(),'use a local full store for RNA tests')
    def test_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            for stage,ds in [('adult','GSE178360'),('pediatric','Newborn'),('fetal','GSE264407')]:
                if not (store/f'processed/{ds}.h5ad').exists():
                    if os.getenv('HLR_PREVIEW')=='1':continue
                    self.fail('Missing external cells '+ds)
                a=ad.read_h5ad(store/f'processed/{ds}.h5ad',backed='r')
                self.assertEqual(a.uns['input_scale'],'counts')
                ids=np.linspace(0,a.n_obs-1,90,dtype=int)
                x=a.X[ids].tocsr()
                g=a.var_names.copy();c=a.obs_names[ids].copy();a.file.close()
                data=ad.AnnData(x,obs=pd.DataFrame(index=c),var=pd.DataFrame(index=g))
                data.uns['species']='Homo sapiens'
                path=p/(ds+'.h5ad');out=p/stage;data.write_h5ad(path)
                execute('map_reference.py',path,'--stage',stage,'--out',out)
                qc=json.loads((out/'mapping.json').read_text())
                self.assertEqual(qc['cells'],len(c));self.assertEqual(qc['input_sha256'],digest(path))
                self.assertEqual(qc['manifest_sha256'],digest(pack/'manifest.json'))
                assignments=out/'assignments.tsv.gz'
                calls=pd.read_table(assignments,index_col=0)
                self.assertTrue(calls.index.equals(c))
                self.assertTrue((calls.reference_parent!='unknown').any())
                self.assertFalse(((calls.reference_label!='unknown')&(calls.reference_parent=='unknown')).any())
                execute('score_states.py',path,'--out',out,'--assignments',assignments)
                s=ad.read_h5ad(out/'states.h5ad')
                self.assertEqual(s.n_obs,len(c));self.assertTrue(s.obs_names.equals(c))
                self.assertEqual(s.uns['stage'],stage)
                rec={r['id']:r for r in json.loads((pack/'registry.json').read_text())}
                self.assertTrue(all(rec[k]['stage']==stage for k in s.var_names))
                rank=np.array([rec[k]['method']=='rank' for k in s.var_names])
                np.testing.assert_allclose(s.X[:,rank],(s.layers['positive']-s.layers['negative'])[:,rank],equal_nan=True)
                if stage=='adult':
                    execute('review_myeloid.py',out,'--out',out/'myeloid.tsv.gz')
                    check=pd.read_table(out/'myeloid.tsv.gz',index_col=0)
                    self.assertTrue(check.index.equals(c))
                    self.assertTrue(check.reference_label.equals(calls.reference_label))
                    self.assertTrue(np.isfinite(check.difference).all())
                    self.assertTrue(np.allclose(check.difference,check.Neutrophil-check[['cMON_a','cMON_b','ncMON']].max(axis=1),atol=3e-7))
                    # No disease or cluster input may determine identity. Counts and matching log RNA agree.
                    data.obs['arbitrary_group']=['condition_'+str(k%2) for k in range(len(c))]
                    data.X=normalize(data.X)
                    path2=path.parent/'logged.h5ad';data.write_h5ad(path2)
                    execute('map_reference.py',path2,'--stage','adult','--out',p/'logged','--layer','log1p')
                    alt=pd.read_table(p/'logged/assignments.tsv.gz',index_col=0)
                    self.assertTrue(calls.reference_label.equals(alt.reference_label))
                    execute('score_states.py',path2,'--out',p/'bad','--assignments',assignments,'--layer','log1p',fail=True)
                    execute('score_states.py',path,'--stage','fetal','--out',p/'other','--assignments',assignments,fail=True)
                    execute('map_reference.py',path,'--out',out,fail=True)
if __name__=='__main__':unittest.main()
