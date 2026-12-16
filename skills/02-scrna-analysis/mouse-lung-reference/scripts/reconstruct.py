"""Per-study candidate subclusters. Never treated as ground truth or fresh identities."""
import argparse, json, random
from pathlib import Path
from ref_store import protect_outputs
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits

def cluster(x,genes,seed=31415):
    import igraph as ig
    # Median-normalized dispersion within abundance strata. A fixed random PCA fit subset.
    av=x.mean(0).A1.astype(float)
    var=x.power(2).mean(0).A1-av**2
    use=(av>0.003)&(var>0)&~genes.str.match(r'(?i)^(mt-|rpl|rps|hb[ab]-|gm\d|malat1$|xist$|tomato|tdtomato)')
    ix=np.flatnonzero(use)
    dispersion=np.log(np.maximum(var[ix]/av[ix],1e-9))
    level=pd.qcut(av[ix],20,duplicates='drop',labels=False)
    for j in np.unique(level):
        mask=level==j
        dispersion[mask]=(dispersion[mask]-np.mean(dispersion[mask]))/max(1e-5,np.std(dispersion[mask]))
    selected=ix[np.argsort(-dispersion,kind='stable')[:2000]]
    v=x[:,selected].multiply((np.maximum(var[selected],.04)**-.5).astype('f4')).tocsr()
    np.minimum(v.data,10,out=v.data)
    pick=np.random.default_rng(seed).choice(v.shape[0],min(25000,v.shape[0]),replace=False)
    with threadpool_limits(limits=2):
        pca=PCA(n_components=30,svd_solver='arpack',random_state=seed).fit(v[pick])
        pcs=pca.transform(v)
    print('PCA',v.shape,flush=True)
    from pynndescent import NNDescent
    nn,ds=NNDescent(pcs,n_neighbors=21,random_state=seed,n_jobs=1,low_memory=True).neighbor_graph
    if (nn<0).any():raise ValueError('missing neighbor')
    row=np.arange(len(nn)).repeat(nn.shape[1])
    weights=np.exp(-ds/np.maximum(ds[:,-1:],1e-6))
    conn=sparse.csr_matrix((weights.ravel(),(row,nn.ravel())),shape=(len(nn),len(nn)))
    conn.setdiag(0); conn.eliminate_zeros()
    graph=sparse.triu(conn.maximum(conn.T),k=1,format='coo')
    ig.set_random_number_generator(random.Random(seed))
    g=ig.Graph(n=len(nn),edges=list(zip(graph.row.tolist(),graph.col.tolist())),directed=False)
    labels=g.community_leiden(objective_function='modularity',weights=graph.data.tolist(),
                              resolution=0.8,n_iterations=4).membership
    print('Leiden',len(set(labels)),flush=True)
    return np.array(['L%02d'%n for n in labels]),genes[selected]

def read_norm(p):
    a=ad.read_h5ad(p,backed='r')
    x=a.X[:]; obs=a.obs.copy();genes=a.var_names.copy()
    a.file.close()
    return x,genes,obs
def reconstruct(root,study):
    protect_outputs(root/'reconstructed')
    x,genes,m=read_norm(root/'processed'/f'{study}.h5ad')
    dest=root/'reconstructed';dest.mkdir(exist_ok=True)
    if study=="GSE210341":
        assigned=pd.read_csv(dest/"GSE210341.mnn.tsv.gz",sep="\t",index_col=0).loc[m.index,"local_cluster"].to_numpy()
        assert pd.notna(assigned).all() and len(assigned)==len(m)
        keep=assigned!="excluded_qc"
    elif study=='GSE211335':
        assigned=m.source_label.astype(str).to_numpy()
        keep=np.ones(len(assigned),bool)
    else:
        y=x.copy()
        np.expm1(y.data,out=y.data)
        perc=y[:,genes.str.lower().str.startswith('mt-')].sum(1).A1/100
        keep=(m.n_features.to_numpy()>=300)&(perc<=20)
        del y
        assigned=np.full(len(m),'excluded_qc',dtype=object)
        labels,hvgs=cluster(x[keep],genes)
        assigned[keep]=labels
        (dest/f'{study}.features.txt').write_text('\n'.join(hvgs)+'\n')
    m['local_cluster']=assigned
    m[['local_cluster','unit','arm','time']].to_csv(dest/f'{study}.tsv.gz',sep='\t')
    ix=np.flatnonzero(keep)
    q,cats=pd.factorize(assigned[keep],sort=True)
    n=np.bincount(q)
    weights=sparse.csr_matrix((1/n[q],(q,ix)),shape=(len(n),len(m)))
    mu=(weights@x).toarray()
    total=mu.T@n
    # Candidate marker evidence, not a test using cells as replicates.
    out=[]
    for i,group in enumerate(cats):
        other=(total-mu[i]*n[i])/(n.sum()-n[i])
        delta=mu[i]-other
        enrich=delta/np.sqrt(.02+other)
        mask=(delta>.05)&~genes.str.match(r'(?i)^(mt-|rpl|rps|hb[ab]-|gm\d|malat1$|xist$|tomato|tdtomato)')
        idx=np.argsort(-np.where(mask,enrich,-np.inf),kind='stable')[:40]
        idx=idx[mask[idx]]
        sub=m[assigned==group]
        out.append(dict(cluster=group,cells=len(sub),units=sub.unit.nunique(),
                        markers=' '.join(genes[idx]),top_delta=' '.join(genes[np.argsort(-delta)[:20]]),
                        by_arm=json.dumps(sub.arm.value_counts().to_dict()),by_unit=json.dumps(sub.unit.value_counts().to_dict())))
    pd.DataFrame(out).to_csv(dest/f'{study}.markers.tsv',sep='\t',index=False)
    print(study,len(m),sum(keep),len(out))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('study')
    a=p.parse_args();reconstruct(a.root,a.study)
