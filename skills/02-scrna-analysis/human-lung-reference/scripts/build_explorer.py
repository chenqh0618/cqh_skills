"""Package a self-contained file:// reference explorer. No external fonts, scripts or data calls."""
import argparse, base64,csv,gzip,json
from pathlib import Path
import numpy as np
from ref_store import read,resolve,verify,protect_outputs,digest,PUBLIC

def table(path):
    with (gzip.open(path,'rt',encoding='utf8') if path.suffix=='.gz' else path.open(encoding='utf8')) as f:
        return list(csv.DictReader(f,delimiter='\t'))
def build(path,output):
    protect_outputs(output)
    m=verify(path)
    h=np.load(path/'centroids.npz',allow_pickle=False)
    # Use a web-only float16 encoding, sentinels are decoded as unavailable, not zero.
    mu=base64.b64encode(h['means'].astype('<f2').tobytes()).decode()
    meta=table(path/'support.tsv.gz')
    fields=('id','donor_id','condition','site','smoking','quit_months','pack_years','age','age_unit','sex',
            'tumor','assay','severity','cells','sample_id','method','unit_type','enrichment','quit_year','quit_basis','cohort_arm','condition_basis','pack_years_mean','blocks')
    obj=dict(entries=read(path/'registry.json'),studies=table(path/'studies.tsv'),meta=[[v.get(k,'') for k in fields] for v in meta],
        cal=table(path/'calibration.tsv'),external=table(path/'external_summary.tsv'),externalLabels=table(path/'external_labels.tsv'),sub=table(path/'subtype_calibration.tsv'),models=read(path/'models.json'),
        genes=h['genes'].tolist(),keys=h['ids'].tolist(),mu=mu,notice=read(path/'NOTICE.txt'),
        version=m['version'],aggregate=m.get('distribution')==PUBLIC,sha=digest(path/'manifest.json'))
    h.close()
    packed=base64.b64encode(gzip.compress(json.dumps(obj,ensure_ascii=False,separators=(',',':')).encode(),compresslevel=4,mtime=0)).decode()
    page=(Path(__file__).resolve().parents[1]/'assets/explorer_template.html').read_text()
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(page.replace('__REFERENCE_DATA__',packed))
    print(output,output.stat().st_size)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference');p.add_argument('--version');p.add_argument('--out',required=True,type=Path)
    a=p.parse_args();build(resolve(a.reference,a.version),a.out)
