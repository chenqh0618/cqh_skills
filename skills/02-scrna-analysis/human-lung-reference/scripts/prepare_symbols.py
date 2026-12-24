"""Prepare an RNA count H5AD with traceable human gene symbols, without alias guessing."""
from pathlib import Path
import argparse
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from ref_store import digest, dump, protect_outputs

ENSEMBL = re.compile(r'^(ENSG[0-9]+)(?:\.[0-9]+)?$')
EMPTY = {'', 'NA', 'nan', 'None', 'unknown', '-'}


def gene_key(name):
    match = ENSEMBL.fullmatch(name)
    return match[1] if match else name


def table_symbols(names, path):
    table = pd.read_table(path, usecols=['gene_id', 'symbol'], dtype=str, keep_default_na=False)
    lookup = {}
    for identifier, name in table[['gene_id', 'symbol']].itertuples(index=False, name=None):
        gene = gene_key(identifier.strip())
        symbol = name.strip()
        if not gene or (gene in lookup and lookup[gene] != symbol):
            raise ValueError(f'Blank ID or conflicting annotations for {gene!r}')
        lookup[gene] = symbol
    # Accept already-resolved names only when documented by this same table.
    resolved = {v for v in lookup.values() if v not in EMPTY and not ENSEMBL.fullmatch(v)}
    result = []
    for feature in names:
        gene = gene_key(feature)
        if gene in lookup:
            result.append(lookup[gene])
        elif feature in resolved:
            result.append(feature)
        else:
            raise ValueError(f'Feature {feature!r} absent from annotation. Supply the matching gene table.')
    return pd.Index(result)


def validate_species(a):
    human = {'human', 'homo sapiens', 'hsa', '9606', 'ncbitaxon:9606'}
    for field in ('species', 'organism', 'organism_ontology_term_id'):
        if field in a.uns and str(a.uns[field]).strip().casefold() not in human:
            raise ValueError('Query must be Homo sapiens')
        if field in a.obs and not a.obs[field].astype(str).str.strip().str.casefold().isin(human).all():
            raise ValueError('Query must be Homo sapiens')
    if a.var_names.str.match(r'^ENSMUSG[0-9]+', case=False).any():
        raise ValueError('Mouse IDs in human input')
    if not a.obs_names.is_unique or not a.n_obs or any(not str(t).strip() for t in a.obs_names):
        raise ValueError('Cell IDs must be unique and nonempty')


def safe_counts(x):
    for start in range(0, x.nnz, 5000000):
        v = x.data[start:start + 5000000]
        if not np.isfinite(v).all() or v.min(initial=0) < 0 or not np.allclose(v, np.rint(v), rtol=0, atol=1e-4):
            raise ValueError('Expected finite, nonnegative integer RNA counts')


def prepare(path, out, *, gene_table=None, var_column=None, layer='counts'):
    if gene_table and var_column:
        raise ValueError('Choose one annotation source')
    if layer == 'log1p':
        raise ValueError('Use unnormalized counts for duplicate merging and feature filtering')
    protect_outputs(out)
    if out.exists() and any(out.iterdir()):
        raise FileExistsError('Please select an empty output directory')
    a = ad.read_h5ad(path, backed='r')
    try:
        validate_species(a)
        ids = a.obs_names.copy()
        features = a.var_names.str.strip()
        if var_column:
            names = pd.Index(a.var[var_column].astype('string').fillna('').str.strip(), dtype=str)
        elif gene_table:
            names = table_symbols(features, gene_table)
        else:
            names = features
        if names.str.match(r'^ENSMUSG[0-9]+', case=False).any():
            raise ValueError('Mouse ID in supplied symbol column')
        invalid = names.isin(EMPTY) | names.str.match(r'^ENSG[0-9]+')
        keep = np.flatnonzero(~invalid)
        if not len(keep):
            raise ValueError('No distinct gene symbols available')
        unique = names[keep].unique()
        collapse = sparse.csr_matrix((np.ones(len(keep), dtype='i8'),
                                      (keep, unique.get_indexer(names[keep]))),
                                     shape=(len(names), len(unique)))
        source = a.X if layer == 'counts' else a.layers[layer.removeprefix('layer:')]
        converted, qc = [], []
        for start in range(0, len(ids), 4096):
            x = sparse.csr_matrix(source[start:start+4096])
            safe_counts(x)
            x.data = np.rint(x.data).astype('i8')
            z = x @ collapse
            z.sum_duplicates()
            z.sort_indices()
            z.eliminate_zeros()
            before = np.asarray(x.sum(axis=1)).ravel()
            omitted = np.asarray(x[:, invalid].sum(axis=1)).ravel()
            after = np.asarray(z.sum(axis=1)).ravel()
            if not np.array_equal(before, after + omitted):
                raise ValueError('Input counts do not reconcile')
            if z.data.max(initial=0) > np.iinfo('i4').max:
                raise ValueError('Count exceeds signed 32-bit output range')
            converted.append(z.astype('i4'))
            qc.append(np.column_stack([before, omitted, after]))
    finally:
        a.file.close()
    out.mkdir(exist_ok=True, parents=True)
    qc = np.concatenate(qc)
    names_log = pd.DataFrame({'input_feature':features, 'annotation':names,
                              'action':np.select([invalid, names.duplicated()],
                                                 ['omitted', 'merged'], default='retained')})
    names_log.to_csv(out/'feature_map.tsv.gz', sep='\t', index=False)
    obs = pd.DataFrame(index=ids.rename('cell_id'))
    pd.DataFrame(qc, index=obs.index, columns=['source_umi', 'omitted_umi', 'output_umi']).to_csv(
        out/'umi_check.tsv.gz', sep='\t')
    data = ad.AnnData(sparse.vstack(converted, format='csr'), obs=obs,
                      var=pd.DataFrame(index=unique.rename('gene')), uns={'species':'Homo sapiens'})
    data.write_h5ad(out/'query.h5ad', compression='gzip', compression_opts=1)
    result = dict(input_sha256=digest(path), layer=layer, var_column=var_column,
                  annotation_sha256=digest(gene_table) if gene_table else None,
                  cells=len(ids), input_features=len(features), omitted_features=int(invalid.sum()),
                  merged_rows=int(len(keep) - len(unique)), symbols=len(unique),
                  source_umi=int(qc[:, 0].sum()), omitted_umi=int(qc[:, 1].sum()),
                  output_umi=int(qc[:, 2].sum()), no_retained_counts=int((qc[:, 2] == 0).sum()),
                  query_sha256=digest(out/'query.h5ad'))
    dump(out/'conversion.json', result)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', type=Path)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--layer', default='counts', help='counts for X, layer:NAME for named count layer')
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--gene-table', type=Path, help='TSV with gene_id and symbol for the same RNA annotation')
    source.add_argument('--var-column', help='Column of official symbols in var')
    source.add_argument('--from-names', action='store_true', help='var_names already annotated. Drop unresolved ENSG placeholders')
    args = p.parse_args()
    print(prepare(args.input, args.out, gene_table=args.gene_table, var_column=args.var_column, layer=args.layer))
