"""Account for GEO pools, aligned barcodes, source states and matrix dimensions without materializing RNA twice."""
from pathlib import Path
import gzip,tarfile,io,sys
import pandas as pd
from sources import tab
from ref_store import protect_outputs

def verify_pools(b):
    protect_outputs(b)
    rows={};tables=[]
    with tarfile.open(b/'raw/GSE310058_COPD_snRNA-seq.tar.gz','r|gz') as tf:
        for p in tf:
            if not p.isfile():continue
            folder=Path(p.name).parts[1];name=Path(p.name).name
            if name not in ('cell_metadata.tsv','barcodes.tsv.gz','matrix.mtx.gz'):continue
            rec=rows.setdefault(folder,dict(pool=folder))
            if name=='cell_metadata.tsv':
                d=pd.read_table(io.BytesIO(tf.extractfile(p).read()),index_col=0)
                if not d.index.is_unique:raise ValueError(folder)
                rec.update(labels=len(d),cell_states=d.cell.nunique(),missing_state=int(d.cell.isna().sum()),metadata_umis=int(d.nCount_RNA.sum()))
                a=d.groupby(['cell','cell2'],dropna=False).size().reset_index(name='nuclei');a['pool']=folder;tables.append(a)
            elif name=='barcodes.tsv.gz':
                cells=gzip.decompress(tf.extractfile(p).read()).splitlines()
                if len(set(cells))!=len(cells):raise ValueError(folder)
                rec['barcodes']=len(cells)
            else:
                with gzip.GzipFile(fileobj=tf.extractfile(p)) as f:
                    for line in f:
                        if not line.startswith(b'%'):
                            genes,cols,nnz=map(int,line.split());break
                rec.update(features=genes,matrix_nuclei=cols,nnz=nnz)
    stats=pd.DataFrame(rows.values()).sort_values('pool')
    if not stats.barcodes.eq(stats.matrix_nuclei).all() or len(tables)!=len(rows):raise ValueError('LTRC barcode count')
    import re
    gsm=(b/'provenance/geo/310058.gsm').read_text().split('^SAMPLE = ')[1:]
    names={re.search(r'!Sample_title = Human lung snRNA-seq sample (\w+)',a)[1]:a.splitlines()[0] for a in gsm}
    if set(names)!=set(stats.pool) or len(gsm)!=len(stats):raise ValueError('GEO pool mismatch')
    stats['gsm']=stats.pool.map(names)
    counts=pd.concat(tables,ignore_index=True)
    tab(stats,b/'provenance/qc/LTRC_pool_totals.tsv')
    tab(counts,b/'provenance/qc/LTRC_state_counts.tsv.gz')
    print('pools',len(stats),'states',counts.cell.nunique(),'nuclei',int(stats.matrix_nuclei.sum()),'with_metadata',stats['labels'].sum(),
          'unknown_state',stats.missing_state.sum(),'nnz',stats.nnz.sum(),flush=True)
if __name__=='__main__':verify_pools(Path(sys.argv[1]))
