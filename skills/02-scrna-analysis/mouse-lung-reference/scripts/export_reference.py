"""Export selected signatures, markers, support or expression centroids. No extra packages for TSV and GMT."""
import argparse,csv,gzip,json
from pathlib import Path
from ref_store import resolve, protect_outputs
from lookup import choose,parse_args
def export(pack,a):
    protect_outputs(a.out)
    rows=choose(pack,a)
    if not rows:raise ValueError('No matching entries')
    ids={t['id'] for t in rows}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    if a.out.exists() and not a.replace:raise FileExistsError(a.out)
    if a.format=='npz':
        import numpy as np
        z=np.load(pack/'centroids.npz',allow_pickle=False)
        keep=np.isin(z['ids'],list(ids))
        if not keep.any():raise ValueError('None of these entries has a measured expression profile')
        with a.out.open('wb') as f:np.savez_compressed(f,**{k:(z[k] if k=='genes' else z[k][keep]) for k in z.files})
        return
    with (gzip.open(a.out,'wt',encoding='utf8') if a.out.suffix=='.gz' else a.out.open('w',encoding='utf8')) as f:
        if a.format=='json':json.dump(rows,f,ensure_ascii=False,indent=2);return
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        if a.format=='gmt':
            for r in rows:
                for t in ('positive','negative'):
                    if r[t]:w.writerow([r['id']+'_'+t,r['study']+' '+r['name'],*r[t]])
        else:
            with gzip.open(pack/(a.format+'.tsv.gz'),'rt') as stream:
                reader=csv.reader(stream,delimiter='\t')
                header=next(reader)
                if a.format=='centroids':
                    k=[i for i,c in enumerate(header) if c=='gene' or c in ids]
                    if len(k)<2:raise ValueError('No expression centroid in this selection')
                    w.writerow([header[j] for j in k])
                    for row in reader:w.writerow([row[j] for j in k])
                else:
                    key=header.index('id');w.writerow(header)
                    for row in reader:
                        if row[key] in ids:w.writerow(row)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);parse_args(p)
    p.add_argument('--format',choices=['gmt','npz','json','markers','registry','centroids','support'],default='registry')
    p.add_argument('--out',required=True,type=Path);p.add_argument('--replace',action='store_true')
    a=p.parse_args();export(resolve(a.reference,a.version),a)
