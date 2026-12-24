"""Rebuild a version-pinned reference without mutating an installed release."""
from pathlib import Path
import argparse,csv,json,os,shutil,subprocess,sys
import numpy as np
import pandas as pd
import anndata as ad
import h5py
from anndata.io import read_elem
import sources
from sources import tab
from ref_store import protect_outputs,read,dump,digest,verify,clinical_file,CLINICAL_SHA
from profiles import profile,audit_duplicates
from identity_model import STAGES,filename,train
SRC=Path(__file__).resolve().parent
REC=SRC.parent/'references'
ANCHORS=dict(adult=['Banovich','Deprez','Lafyatis','Madissoon2019','Misharin','Reyfman','VieiraBraga'],
             pediatric=['PedDev','Wang'],fetal=['GSE215895','HeFetal'])
TESTS=[('GSE136831','adult'),('GSE178360','adult'),('Newborn','pediatric'),('BPD','pediatric'),('GSE264407','fetal')]
EXPOSURE=['GSE171541','GSE173896','GSE131907']
def rows(f):
    with f.open(encoding='utf-8') as stream:return list(csv.DictReader(stream,delimiter='\t'))

def pinned(root,download=False,hlca=None):
    for n in ['sources.tsv','supplements.tsv']:
        for r in rows(REC/n):
            if r.get('storage')=='external' and hlca:
                file=Path(hlca)
                if not file.is_file():raise FileNotFoundError(file)
            else:
                file=root/r['path']
            if not file.exists() and download:
                protect_outputs(file)
                file.parent.mkdir(parents=True,exist_ok=True)
                partial=file.with_name(file.name+'.part')
                if not r['url'].startswith('https://'):raise ValueError('Untrusted scheme')
                for trial in range(8):
                    ret=subprocess.run(['curl','-fsSL','--connect-timeout','30','-C','-','--speed-limit','1024',
                                  '--speed-time','120',r['url'],'-o',str(partial)])
                    if ret.returncode==0:break
                if not partial.is_file() or digest(partial)!=r['sha256']:raise ValueError('Download checksum mismatch: '+str(file))
                partial.replace(file)
            if not file.is_file() or file.stat().st_size!=int(r['bytes']) or digest(file)!=r['sha256']:
                raise ValueError('Required pinned input unavailable or changed: '+str(file))
            if r.get('storage')=='external':hlca=file
    return hlca

def prepare(root,work,rscript,hlca):
    sources.setup(root,work)
    sources.hlca(hlca)
    sources.wang_bd()
    sources.kim()
    sources.watanabe()
    sources.sparse_geo(135893)
    sources.sparse_geo(136831)
    sources.emphysema()
    sources.signaling()
    sources.melms()
    sources.newborn()
    sources.peddev()
    sources.sweden()
    sources.fetal_he()
    sources.distal(rscript)
    sources.rustam()
    sources.barnes()
    sources.pediatric_injury()
    sources.madissoon()
    sources.lungmap()
    import extension
    extension.hu_emphysema()
    sources.fetal_quach(rscript)
    sources.ltrc()
    from ltrc_audit import verify_pools
    verify_pools(root)
    sources.meta_ltrc()
    from source_audit import cpairs
    cpairs(root)

def merge_models(work,out):
    protect_outputs(out)
    for stage in STAGES:
        shutil.copyfile(work/filename(stage),out/filename(stage))
    for suffix,name in [('calibration.tsv','calibration.tsv'),('transfer.tsv','transfer.tsv'),('training.tsv.gz','training_blocks.tsv.gz')]:
        data=pd.concat([pd.read_table(work/(stage+'.'+suffix),float_precision='round_trip') for stage in STAGES],ignore_index=True)
        data.to_csv(out/name,sep='\t',index=False,compression={'method':'gzip','mtime':0} if name.endswith('.gz') else None)
    frozen=[filename(stage) for stage in STAGES]+['calibration.tsv','training_blocks.tsv.gz']
    tab(pd.DataFrame([dict(file=n,sha256=digest(out/n)) for n in frozen]),out/'frozen_models.tsv')

def matrix_list(root):
    records=[]
    for p in sorted((root/'processed').glob('*.h5ad')):
        ds=p.stem
        for kind in ['processed','sample_profiles']:
            f=root/kind/p.name
            with h5py.File(f,'r') as a:
                m=read_elem(a['obs'])
                src=read_elem(a['uns'])
                if src['species']!='Homo sapiens':raise ValueError('human sources only')
                shape=tuple(a['X'].attrs['shape'])
                records.append(dict(dataset=ds,study=m.study.iloc[0],cohort=m.cohort.iloc[0],branch=kind,
                    path=kind+'/'+p.name,rows=shape[0],genes=shape[1],unit_type=m.unit_type.iloc[0],units=m.donor_id.nunique(),
                    assay='|'.join(sorted(m.assay.unique())),stage='|'.join(sorted(m.stage.unique())),
                    condition='|'.join(sorted(m.condition.unique())),input_layer=src['input_scale'],
                    X=src['input_scale'] if kind=='processed' else src['scale'],bytes=f.stat().st_size,
                    role='|'.join(sorted(m.role.unique()))))
    tab(pd.DataFrame(records),root/'matrices.tsv')

def core_files(root,out):
    protect_outputs(root,out)
    for n in ['sources.tsv','supplements.tsv','studies.tsv','source_labels.tsv','watanabe_lung.tsv','adams_donors.tsv','fingerprint_genes.txt','screening.tsv','python_versions.txt','R_versions.txt']:
        shutil.copyfile(clinical_file(n) if n in CLINICAL_SHA else REC/n, out/n)
    shutil.copyfile(REC/'NOTICE.md',out/'NOTICE.txt')
    # Retain the exact runtime and rebuilding sources without host paths or user data.
    snap=root/'provenance'/'builder';snap.mkdir(exist_ok=True,parents=True)
    for p in sorted(SRC.iterdir()):
        if p.is_file() and p.suffix in ['.py','.R']:shutil.copyfile(p,snap/p.name)
    shutil.copyfile(SRC.parent/'assets/explorer_template.html',snap/'explorer_template.html')
    for n in ['tests','agents']:
        (snap/n).mkdir(exist_ok=True)
        for p in sorted((SRC.parent/n).iterdir()):
            if p.is_file() and p.suffix in ('.py','.R','.yaml'):shutil.copyfile(p,snap/n/p.name)
    shutil.copyfile(SRC.parent/'SKILL.md',snap/'SKILL.md')

def compile_all(root,work):
    from compile_reference import Compiler
    from subtypes import calibrate
    from validation import validate
    out=work/'compact';out.mkdir(parents=True,exist_ok=True);protect_outputs(out,root)
    merge_models(work/'models',out)
    audit_duplicates(root);matrix_list(root)
    studies={r['study']:r for r in rows(REC/'studies.tsv')}
    c=Compiler(root,out,studies)
    for ds in sorted(p.stem for p in (root/'sample_profiles').glob('*.h5ad')):c.dataset(ds)
    c.finish()
    from inventory import ledger
    ledger(root,out)
    calibrate(root,out)
    validate(root,out,root/'calibration/validation',TESTS)
    import transfer_checks
    transfer_checks.secondary(root,out,root/'calibration/validation')
    transfer_checks.smoke_candidate(root,out,root/'calibration/validation')
    import review_myeloid
    review_myeloid.validate(root,out,root/'calibration/validation')
    for n in ['secondary_summary.tsv','secondary_labels.tsv','smoking_projected.tsv','external_summary.tsv','external_labels.tsv','smoking_transfer.tsv','heldout_markers.tsv']:
        shutil.copyfile(root/'calibration/validation'/n,out/n)
    core_files(root,out)

def compact_manifest(pack):
    protect_outputs(pack)
    files={}
    for f in sorted(pack.iterdir()):
        if f.is_dir() or f.is_symlink() or f.name.endswith(('.part','.tmp')):raise ValueError(f'Unexpected compact file: {f}')
        if f.name!='manifest.json':files[f.name]=dict(bytes=f.stat().st_size,sha256=digest(f))
    with np.load(pack/'centroids.npz') as h:
        nr,ng=h['means'].shape
    r=read(pack/'registry.json')
    info=dict(species='Homo sapiens',organism='hsa',schema=1,version='1.0',stages=STAGES,
       tissue='lung tissue only',entries=len(r),study_records=len(rows(pack/'studies.tsv')),profiles=nr,
       centroid_genes=ng,orientation='profiles x genes in NPZ; genes x profiles in TSV',gene_identifier='human gene symbols',
       files=files)
    dump(pack/'manifest.json',info)
    verify(pack)
    print('sealed compact',pack,digest(pack/'manifest.json'),flush=True)

def seal(root,work):
    from build_explorer import build
    pack=work/'compact';m=verify(pack)
    protect_outputs(root)
    for f in root.rglob('*'):
        if f.is_symlink() or f.name.endswith(('.part','.tmp')):raise ValueError(f'Unexpected unsealed file: {f}')
    (root/'explorer').mkdir(exist_ok=True)
    build(pack,root/'explorer/index.html')
    from write_overview import overview
    overview(pack,root)
    for f in sorted(pack.iterdir()):shutil.copyfile(f,root/f.name)
    if (SRC.parent/'assets/reference_guide.xlsx').exists():
        shutil.copyfile(SRC.parent/'assets/reference_guide.xlsx',root/'reference_guide.xlsx')
    if (SRC.parent/'assets/public_validation.pdf').exists():
        shutil.copyfile(SRC.parent/'assets/public_validation.pdf',root/'public_validation.pdf')
    shutil.copyfile(root/'calibration/validation/myeloid_review.tsv',root/'myeloid_review.tsv')
    for n in ['evidence.md','interface.md','rebuild.md','NOTICE.md','validation.md']:
        if (REC/n).exists():shutil.copyfile(REC/n,root/n)
    checks=[]
    for f in sorted(root.rglob('*')):
        if not f.is_file() or f.name=='SHA256SUMS':continue
        checks.append(digest(f)+'  '+f.relative_to(root).as_posix())
    (root/'SHA256SUMS').write_text('\n'.join(checks)+'\n')
    print('sealed full',root,len(checks),digest(root/'SHA256SUMS'),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True);p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--hlca',type=Path,help='Local copy of the frozen CELLxGENE HLCA asset')
    p.add_argument('--download',action='store_true');p.add_argument('--rscript',default='Rscript')
    p.add_argument('--stage',default='all',choices=['all','prepare','profiles','models','compile','seal'])
    args=p.parse_args();root=args.out.resolve();work=args.cache.resolve()
    if work.is_relative_to(root) or root.is_relative_to(work):p.error('keep release and working directories separate')
    protect_outputs(root,work)
    if args.stage in ('all', 'prepare', 'compile'):
        for name in CLINICAL_SHA:
            clinical_file(name)
    for q in [work,root,root/'sample_profiles',root/'calibration',root/'provenance/qc',work/'models']:q.mkdir(parents=True,exist_ok=True)
    if args.stage in ['prepare','all']:prepare(root,work,args.rscript,pinned(root,args.download,args.hlca))
    if args.stage in ['profiles','all']:
        from extension import PUBLIC
        for q in sorted((root/'processed').glob('*.h5ad')):
            if q.stem not in ['GSE192483',*['GSE'+str(n) for n in PUBLIC]]:profile(root,q.stem)
    if args.stage in ['models','all']:
        for stage in STAGES:train(root,work/'models',stage,ANCHORS[stage])
        sources.setup(root,work)
        sources.tb(work/'models');profile(root,'GSE192483')
        import extension
        for n in extension.PUBLIC:
            extension.annotate(n,work/'models')
            profile(root,'GSE'+str(n))
    if args.stage in ['compile','all']:
        compile_all(root,work);compact_manifest(work/'compact')
    if args.stage in ['seal','all']:seal(root,work)
