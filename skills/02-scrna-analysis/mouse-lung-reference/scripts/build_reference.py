"""Build a fresh versioned portable pack from cached, checksummed public input matrices."""
import os,sys,argparse,shutil,subprocess,csv
from pathlib import Path
from ref_store import BUILTIN,DEFAULT,FULL_DIRS,digest,dump,read,protect_outputs
from fetch_sources import fetch,download

BASE=Path(__file__).resolve().parent
def seal(out):
    import numpy as np
    from validate_reference import check
    registry=read(out/'registry.json')
    files={f.name:dict(bytes=f.stat().st_size,sha256=digest(f)) for f in sorted(out.iterdir())
           if f.is_file() and f.name!='manifest.json'}
    m=dict(schema=1,version=DEFAULT,species='Mus musculus',tissue='Lung and airways',
           studies=len({r['study'] for r in registry}),records=len(registry),profiles=sum(bool(r['has_profile']) for r in registry),
           reference_genes=len(np.load(out/'centroids.npz',allow_pickle=False)['genes']),
           orientation='NPZ = profiles by genes. TSV.GZ = genes by profiles. Missing means unavailable.',
           expression='log1p per 10,000 for count-based resources; LungMAP Adult as supplied. Do not pool incompatible scales.',
           classification='Mean centered cosine by sample-balanced study prototypes; EC-specific model when ec_coef is present. Cross-study evidence for primary use.',
           files=files)
    dump(out/'manifest.json',m)
    print(check(out),flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--rscript',default='Rscript')
    parser.add_argument('--download',action='store_true',help='Fetch missing public inputs verified against the pinned manifest')
    parser.add_argument('--stage',choices=['all','sources','profiles','compile','seal'],default='all')
    a=parser.parse_args()
    root=a.cache.resolve();out=a.out.resolve()
    # Staged compilation may use linked read-only inputs, but writes its own calibration.
    writes = []
    if a.stage in ('all', 'sources'):
        writes.extend(['processed', 'reconstructed', 'provenance', 'provenance/literature'])
        if a.download:
            writes.append('raw')
    if a.stage in ('all', 'profiles'):
        writes.extend(['provenance', 'sample_profiles'])
    if a.stage in ('all', 'compile'):
        writes.append('calibration')
    protect_outputs(root, out, *(root / name for name in writes))
    if (out/'manifest.json').exists():raise FileExistsError('refusing to change a sealed version')
    root.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
    for part in FULL_DIRS:
        (root/part).mkdir(exist_ok=True)
    def py(script,*args):subprocess.run([sys.executable,str(BASE/script),*map(str,args)],check=True)
    def run_r(script):subprocess.run([a.rscript,str(BASE/script),str(root)],check=True)
    if a.stage in ('all','sources'):
        from prepare_sources import prepare
        from author_evidence import link
        from paper_sets import extract
        # Use checked direct downloads. Never inspect a query project to fit the shared pack.
        if a.download:fetch(root,a.workers)
        with (BUILTIN/'sources.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        for r in rows:
            p=root/'raw'/r['study']/r['filename']
            if not p.exists() or digest(p)!=r['sha256']:raise ValueError(str(p)+' missing or changed')
        lit=root/'provenance/literature';lit.mkdir(exist_ok=True)
        for r in csv.DictReader((BUILTIN/'supplements.tsv').open(),delimiter='\t'):
            fname=r['url'].rsplit('/',1)[-1];p=lit/fname
            if not p.exists() and a.download:
                download({**r,'filename':fname},root,dest_dir=lit)
            if not p.exists() or digest(p)!=r['sha256']:raise ValueError(str(p)+' missing or changed')
        run_r('gene_names.R')
        for ds in ['GSE124872','GSE168299','GSE141259','GSE103354','GSE103354_PulseSeq','GSE102580','GSE104154',
                   'GSE128944','GSE210341','GSE211335','GSE218813','GSE262927','GSE262927_Tracing','GSE303713','LungMAP_CellRef']:
            prepare(root,ds)
        link(root);extract(root)
        run_r('tsukui_mnn.R')
        from taxonomy import CANDIDATES
        for ds in CANDIDATES:py('reconstruct.py',root,ds)
    if a.stage in ('all','profiles'):py('make_profiles.py',root,'--workers',a.workers)
    if a.stage in ('all','compile'):
        py('identity_model.py',root,out)
        py('compile_reference.py',root,out)
        py('subtypes.py',root,out,'--workers',a.workers)
    if a.stage in ('all','compile','seal'):seal(out)
if __name__=='__main__':main()
