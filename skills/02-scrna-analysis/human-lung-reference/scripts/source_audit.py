"""Independent barcode and raw-count comparisons for replicated archive deposits."""
from pathlib import Path
import csv,gzip,tarfile,argparse
import numpy as np,pandas as pd
import anndata as ad
from sources import read10x,xlsx_rows,tab
from ref_store import protect_outputs

def cpairs(root):
    raw=root/'raw';qc=root/'provenance/qc'
    copies=[]
    for n,sets in [('GSE173896',['GSE173896']),('GSE196638',['Emphysema_structural','Emphysema_immune','Emphysema_AT2'])]:
        # Use the best barcode match among de-identified author aliases, record the runner-up.
        src={ds:ad.read_h5ad(root/'processed'/(ds+'.h5ad')) for ds in sets}
        for ds,a in src.items():
            a.obs_names=a.obs_names.str.split('|',n=1,regex=False).str[-1]
            a.obs['bc']=a.obs_names.str.replace(r'_\d+$','',regex=True)
            if a.obs[['bc','donor_id']].duplicated().any():raise ValueError('Repeated sample barcode')
        if n=='GSE173896':
            rawmeta=pd.DataFrame([r for i,r in xlsx_rows(next(raw.glob('GSE173896*lsx'))) if i>1]).set_index('A')
            overlap=rawmeta.index.intersection(a.obs_names)
            m=a.obs.loc[overlap]
            ref=rawmeta.loc[overlap]
            table=pd.DataFrame({'donor':m.donor_id.astype(str),'expected':ref.B.str.replace('JK22_','JK',regex=False),'original_alias':ref.B,'total':ref.C.astype(float),
                'deposited':np.asarray(a[overlap].X.sum(1)).ravel(),'label':m.source_label,'class':ref.M})
            table['delta']=table.deposited-table.total
            if len(overlap)!=a.n_obs or not table.donor.eq(table.expected).all():raise ValueError('XLSX donor conflict')
            link=[]
            for name,v in table.groupby('donor',observed=True):
                link.append([name,v.original_alias.iloc[0],v['class'].iloc[0],len(v),int(v.total.sum()),
                    int(v.deposited.astype('f8').sum()),v.total.corr(v.deposited),v.delta.median()])
            tab(pd.DataFrame(link,columns='donor_id source_alias source_class cells xlsx_UMIs processed_UMIs pearson median_change'.split()),
                qc/'GSE173896_UMIs.tsv')
            tab(table.groupby(['donor','expected','label','class'],observed=True,dropna=False).agg(cells=('total','size'),
                mean_delta=('delta','mean'),min_delta=('delta','min'),max_delta=('delta','max')).reset_index(),qc/'GSE173896_xlsx.tsv')
            print('GSE173896 XLSX',len(rawmeta),len(overlap),'donor mismatch',int((table.donor!=table.expected).sum()),flush=True)
        for lib,x,g,ids in read10x(raw/(n+'_RAW.tar')):
            if not ids.is_unique:raise ValueError('10x duplicate')
            for ds,a in src.items():
                z=a.obs.assign(overlap=a.obs.bc.isin(ids))
                matches=z.groupby('donor_id',observed=True).overlap.sum().sort_values(ascending=False)
                best=matches.index[0]
                select=z[z.donor_id.eq(best)&z.overlap]
                tested=len(select)
                # Compare unambiguous gene symbols in both matrices after barcode alignment.
                genes=pd.Index(g.iloc[:,1]).drop_duplicates(keep=False).intersection(a.var_names)
                col=pd.Index(g.iloc[:,1].where(~g.iloc[:,1].duplicated(keep=False),g.index.astype(str)+'-ambiguous'))
                q=a[select.index,genes].X.tocsr()
                y=x[pd.Index(ids).get_indexer(select.bc)][:,col.get_indexer(genes)].tocsr()
                delta=q-y;delta.eliminate_zeros()
                intact=int((np.diff(delta.indptr)==0).sum())
                copies.append([n,ds,lib,best,len(ids),int(z.donor_id.eq(best).sum()),tested,int(matches.iloc[1]),len(genes),intact,
                               int(delta.nnz),int(q.data.sum(dtype='f8')),int(y.data.sum(dtype='f8'))])
            print('checked',n,lib,flush=True)
    part=pd.DataFrame(copies,columns='study dataset GEO_library CX_donor GEO_cells CX_cells barcodes_match runner_up shared_unique_symbols cells_exact changed_entries CX_UMIs GEO_UMIs'.split())
    tab(part,qc/'CX_GEO_counts.tsv')
    a=ad.read_h5ad(root/'processed/GSE171524.h5ad',backed='r')
    obs=a.obs.copy()
    obs.index=obs.index.str.split('|',n=1,regex=False).str[-1]
    rows=[]
    with tarfile.open(raw/'GSE171524_RAW.tar') as tar:
        for f in tar:
            if f.isfile() and f.name.endswith('.csv.gz'):
                names=pd.Index(next(csv.reader([gzip.GzipFile(fileobj=tar.extractfile(f)).readline().decode()]))[1:])
                ids=obs.index.intersection(names)
                units=obs.loc[ids,'donor_id'].unique().tolist()
                rows.append((f.name,len(names),len(ids),','.join(map(str,units))))
    a.file.close()
    tab(pd.DataFrame(rows,columns=['library','columns','shared_cell_ids','donor_id']),qc/'GSE171524_barcodes.tsv')
    print('GSE171524 barcodes',len(obs),sum(r[2] for r in rows),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    a=p.parse_args();protect_outputs(a.root);cpairs(a.root)
