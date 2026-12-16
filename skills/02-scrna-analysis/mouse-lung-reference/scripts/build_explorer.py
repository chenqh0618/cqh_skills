"""Create a portable file://-compatible catalogue with support and expression lookup."""
import argparse,base64,csv,gzip,json
from pathlib import Path
import numpy as np
from ref_store import BUILTIN,read,resolve,verify,protect_outputs

def table(path):
    with (gzip.open(path,'rt',encoding='utf8') if path.suffix=='.gz' else path.open(encoding='utf8')) as f:
        return list(csv.DictReader(f,delimiter='\t'))
def build(path,output):
    protect_outputs(output)
    manifest=verify(path)
    h=np.load(path/'centroids.npz',allow_pickle=False)
    full={}
    for r in table(path/'markers.tsv.gz'):
        full.setdefault(r['id'],[[],[]])[int(r['direction']=='-')].append(r['gene'])
    info=dict(version=manifest['version'],entries=read(path/'registry.json'),
              studies=table(path/'studies.tsv'),support=table(path/'support.tsv.gz'),cal=table(path/'calibration.tsv'),
              sub=table(path/'subtype_calibration.tsv'),taxonomy=table(path/'taxonomy.tsv'),models=read(path/'models.json'),
              genes=h['genes'].tolist(),keys=h['ids'].tolist(),markers=full,
              mu=base64.b64encode(h['means'].astype('<f4').tobytes()).decode())
    # Only attach these attributions to the release whose sources were reviewed.
    reviewed = BUILTIN/'v1.0'/'manifest.json'
    if reviewed.is_file() and manifest == read(reviewed):
        info['notices'] = (BUILTIN/'NOTICE.md').read_text(encoding='utf8')
        info['upstream_license'] = (BUILTIN/'licenses/altanalyze3-LICENSE.txt').read_text(encoding='utf8')
    page=(Path(__file__).resolve().parents[1]/'assets/explorer_template.html').read_text()
    src=json.dumps(info,ensure_ascii=False,separators=(',',':')).replace('<',r'\u003c')
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(page.replace('__REFERENCE_DATA__',src))
    print(str(output),output.stat().st_size)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference');p.add_argument('--version');p.add_argument('--out',required=True,type=Path)
    a=p.parse_args();build(resolve(a.reference,a.version),a.out)
