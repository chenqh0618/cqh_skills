"""Extract actual sample-level rows associated with matched definitions in a local full reference."""
import csv
from pathlib import Path
from lookup import support_rows,support_filter
from ref_store import matrix_paths,digest
def unit_frame(pack,ids,genes,field='means',**filters):
    import numpy as np
    import pandas as pd
    import anndata as ad
    if not (pack/'matrices.tsv').is_file():raise ValueError('Set a full reference for per-unit values')
    if not genes or len(genes)!=len(set(genes)) or isinstance(genes,str):
        raise ValueError('Supply a list of unique human gene symbols')
    if field not in ('means','detection'):raise ValueError('field must be means or detection')
    want=set(ids)
    rows=[q for q in support_rows(pack,support_filter(filters)) if q['id'] in want]
    if not rows:raise ValueError('No measured blocks for this selection')
    data=pd.DataFrame(rows)
    if set(genes)&set(data.columns):raise ValueError('Gene symbols collide with metadata columns')
    inventory=matrix_paths(pack)
    hashes={k:v for v,k in (l.split('  ',1) for l in (pack/'SHA256SUMS').read_text().splitlines())}
    output=[]
    for ds,d in data.groupby('dataset',sort=True):
        path=f'sample_profiles/{ds}.h5ad'
        if path not in inventory or digest(pack/path)!=hashes.get(path):raise ValueError('Block matrix does not match inventory')
        a=ad.read_h5ad(pack/path)
        ix=a.obs_names.get_indexer(d.block)
        if min(ix)<0:raise ValueError('Unknown sample-profile key')
        cols=a.var_names.get_indexer(genes)
        ok=cols>=0
        if ds in ('Banovich','Deprez','Reyfman','Misharin','Lafyatis','Wang','Madissoon2019',
                  'VieiraBraga','Travaglini','Delorey','Schiller2020','Schiller2021') and ok.any():
            # HLCA stores a union feature axis. A never-observed feature cannot be interpreted as zero.
            ok[ok]=np.asarray(a.X[:,cols[ok]][a.obs.kept.to_numpy()].sum(0)).ravel()>0
        if 'observed_in_source' in a.var:
            ok[ok]=a.var.observed_in_source.to_numpy()[cols[ok]]
        v=np.full((len(d),len(cols)),np.nan,'f4')
        mat=a.layers['fraction'] if field=='detection' else a.X
        if ok.any():v[:,ok]=mat[:,cols[ok]][ix].toarray()
        if field=='detection':v[d.unit_type.eq('meta_sample').to_numpy()]=np.nan
        evidence=pd.DataFrame(v,index=d.index,columns=genes)
        output.append(d.join(evidence).assign(profile_field=field))
    return pd.concat(output,ignore_index=True)
