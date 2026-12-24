"""Restore the compact skill from a validated local full release, to a new directory only."""
import argparse
from pathlib import Path
import os
import shutil
from tempfile import TemporaryDirectory

from ref_store import digest, protect_outputs, read, resolve, verify
from configure_reference import full_inventory

def restore(pack, dest, sealed_digest=None):
    pack = pack.resolve()
    dest = dest.expanduser().resolve()
    protect_outputs(dest)
    if dest.exists():
        raise FileExistsError(f'Use a new directory: {dest}')
    manifest = verify(pack)
    index = pack/'SHA256SUMS'
    if sealed_digest and digest(index) != sealed_digest:
        raise ValueError('Full release checksum inventory has changed')
    full_inventory(pack, manifest)
    expected = {path: sha for sha,path in (row.split('  ',1) for row in index.read_text().splitlines())}
    builder = pack/'provenance/builder'
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent, prefix='.hlr-restore-') as tmp:
        here = Path(tmp)/'human-lung-reference'
        def copy(path, to):
            key = path.relative_to(pack).as_posix()
            if expected.get(key) != digest(path):
                raise ValueError('Damaged release asset: '+key)
            out = here/to
            out.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(path,out)
            if digest(out)!=expected[key]:
                raise ValueError('Copy failed: '+key)
        for f in builder.iterdir():
            if f.is_file() and f.suffix in ('.R','.py'):
                copy(f,'scripts/'+f.name)
        for name in ('tests','agents'):
            for f in (builder/name).iterdir():
                if f.is_file():
                    copy(f,name+'/'+f.name)
        copy(builder/'SKILL.md','SKILL.md')
        copy(builder/'explorer_template.html','assets/explorer_template.html')
        copy(pack/'explorer/index.html','assets/reference_explorer.html')
        for n in ('reference_guide.xlsx','public_validation.pdf'):
            copy(pack/n,'assets/'+n)
        for n in ('evidence.md','interface.md','NOTICE.md','rebuild.md','validation.md','myeloid_review.tsv',
                  'sources.tsv','supplements.tsv','studies.tsv','source_labels.tsv','watanabe_lung.tsv',
                  'adams_donors.tsv','fingerprint_genes.txt','screening.tsv','python_versions.txt','R_versions.txt'):
            copy(pack/n,'references/'+n)
        version = 'v'+manifest['version']
        for n in ['manifest.json',*manifest['files']]:
            copy(pack/n,'references/'+version+'/'+n)
        verify(here/'references'/version)
        if dest.exists():
            raise FileExistsError(dest)
        os.rename(here,dest)
    print('Restored',dest,manifest['version'],digest(pack/'manifest.json'))

if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--checksum-sha256',help='SHA-256 for SHA256SUMS, from the resource catalog')
    args = p.parse_args()
    restore(resolve(args.reference),args.out,args.checksum_sha256)
