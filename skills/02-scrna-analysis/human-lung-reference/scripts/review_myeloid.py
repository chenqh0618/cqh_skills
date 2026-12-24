"""Inspect adult neutrophil/monocyte ambiguity without changing identity scores or calls."""
import argparse
from pathlib import Path

import anndata as ad
from anndata.io import read_elem
import h5py
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from ref_store import digest, protect_outputs, read, resolve, verify
from score_states import ranked_block, component_set
from sources import normalize
from taxonomy import parent
from identity_model import apply_calls, discriminate

MONOCYTES = ('Classical_monocyte', 'Nonclassical_monocyte')
VALIDATION = ('GSE178360', 'Rustam_T', 'Rustam_preT', 'GSE171541', 'GSE173896')


def definitions(pack):
    """Only use a published, non-surgical healthy adult subset outside the adult classifier."""
    raw = read(pack / 'registry.json')
    selected = [r for r in raw if r['dataset'] == 'PedDev' and r['stage'] == 'adult'
                and r['grade'] == 'author' and r['condition'] == 'Healthy' and r['kind'] == 'subtype']
    ordered = []
    for original in ['Neutrophil', 'cMON_a', 'cMON_b', 'ncMON']:
        hit = [r for r in selected if r['original'] == original]
        if len(hit) != 1:
            raise ValueError('The designated adult PedDev comparisons are not available in this version')
        ordered.extend(hit)
    return ordered


def evidence(values, ids):
    # This is a contrast between signatures in one source. It is not a classifier or probability.
    d = pd.DataFrame(values, index=pd.Index(ids, name='cell_id'),
                     columns=['Neutrophil', 'cMON_a', 'cMON_b', 'ncMON'])
    d['difference'] = d.Neutrophil - d.iloc[:, 1:4].max(axis=1, skipna=False)
    return d


def review(pack, directory, out):
    protect_outputs(out)
    if out.exists():
        raise FileExistsError(out)
    verify(pack)
    qc = read(directory/'mapping.json')
    sc = read(directory/'scoring.json')
    if (qc['stage'] != 'adult' or sc['stage'] not in ['all', 'adult'] or
            qc['manifest_sha256'] != sc['manifest_sha256'] or qc['manifest_sha256'] != digest(pack/'manifest.json')
            or qc['input_sha256'] != sc['input_sha256'] or qc['layer'] != sc['layer']
            or qc['assignments_sha256'] != digest(directory/'assignments.tsv.gz')):
        raise ValueError('Require consistent adult mapping, scores and reference')
    assignments = pd.read_table(directory/'assignments.tsv.gz', index_col='cell_id', keep_default_na=False,
                                dtype=str, usecols=['cell_id','reference_parent','reference_label','reference_reason'])
    with h5py.File(directory/'states.h5ad','r') as scores:
        ids = read_elem(scores['obs']).index
        signatures = read_elem(scores['var'])
        info = read_elem(scores['uns'])
        if (not assignments.index.equals(ids) or not assignments.index.is_unique or
                info['manifest_sha256'] != qc['manifest_sha256'] or
                info['registry_sha256'] != digest(pack/'registry.json') or info['max_rank'] != 1500):
            raise ValueError('Scores do not match adult mapping')
        cols = signatures.index.get_indexer([r['id'] for r in definitions(pack)])
        if (cols < 0).any() or not signatures.usable.iloc[cols].all():
            raise ValueError('Require usable adult immune scores for all four PedDev definitions')
        order = np.argsort(cols)
        d = evidence(scores['X'][:, cols[order]][:, np.argsort(order)], ids)
    out.parent.mkdir(exist_ok=True, parents=True)
    table = assignments.join(d)
    table.to_csv(out, sep='\t', float_format='%.7g')
    print('Review only. No identities changed. Check neutrophil signal among candidate monocytes.')
    print('PedDev terms', [(r['original'],r['id']) for r in definitions(pack)])
    print('Total',len(table),'called monocytes',int(table.reference_label.isin(MONOCYTES).sum()))


def auc(t):
    sel = (t.author == 'Neutrophil').to_numpy()
    n = int(sel.sum())
    if not 0 < n < len(t):
        return np.nan
    return (rankdata(t.difference)[sel].sum() - n * (n+1) / 2) / (n * (len(t)-n))


def validate(root, pack, out):
    """Report within-donor contrasts and unconditional errors outside the primary test denominator."""
    protect_outputs(out)
    out.mkdir(parents=True, exist_ok=True)
    refs = definitions(pack)
    cal = pd.read_table(pack/'calibration.tsv')
    rules = cal.loc[cal.stage.eq('adult')]
    main = set(rules.loc[rules.level.eq('l2') & rules.evidence.eq('cross_study'), 'label'])
    if 'Neutrophil' in main:
        raise ValueError('Reassess this post hoc review for the new model')
    with np.load(pack/'identity.npz', allow_pickle=False) as file:
        model = dict(file)
    checks = []
    for ds in VALIDATION:
        a = ad.read_h5ad(root/'processed'/(ds+'.h5ad'), backed='r')
        try:
            m = a.obs.astype(str)
            lab = m.source_label.map({v:parent(ds,v) for v in m.source_label.unique()})
            use = (m.stage.eq('adult') & m.annotation.eq('author') &
                   lab.isin(['Neutrophil','Monocyte',*MONOCYTES]))
            sub = m.loc[use, ['donor_id','assay','condition','tumor']].copy()
            sub['author'] = np.where(lab[use].eq('Neutrophil'), 'Neutrophil', 'Monocyte')
            if not len(sub) or a.uns['input_scale'] != 'counts':
                raise ValueError(ds)
            x = normalize(a.X[np.flatnonzero(use)])
            genes = a.var_names.copy()
        finally:
            a.file.close()
        W, audit = component_set(genes, refs, 1500)
        if not audit.usable.all():
            raise ValueError('Incomplete coverage '+ds)
        pred, signed = [], []
        for i in range(0,len(sub),500):
            block = x[i:i+500]
            pred.append(discriminate(block,genes,model)[0])
            c = (ranked_block(block,1500) @ W).toarray()
            signed.append(c[:,::2] - c[:,1::2])
        p = apply_calls(pd.concat(pred, ignore_index=True),rules)
        sub['reference_label'] = p.l2.where(p.l2.isin(main),'unknown').to_numpy()
        sub['difference'] = evidence(np.vstack(signed),sub.index).difference
        sub['dataset'] = ds
        checks.append(sub)
    data = pd.concat(checks)
    results = []
    for key, t in data.groupby(['dataset','assay','condition','tumor']):
        for donor, b in [('Overall', t), *list(t.groupby('donor_id'))]:
            n = b[b.author.eq('Neutrophil')]
            m = b[b.author.eq('Monocyte')]
            overlap = b[b.reference_label.isin(MONOCYTES)]
            results.append([*key,donor,b.donor_id.nunique(),len(n),len(m),
                            n.reference_label.isin(MONOCYTES).sum(),n.reference_label.eq('unknown').sum(),
                            m.reference_label.isin(MONOCYTES).sum(),m.reference_label.eq('unknown').sum(),
                            n.difference.median(),m.difference.median(),auc(b),auc(overlap)])
    columns = ('dataset assay condition tumor donor units neutrophils monocytes neutrophils_called_mono '
               'neutrophils_rejected monocytes_called_mono monocytes_rejected neutrophil_median '
               'monocyte_median auc_pair auc_if_called_mono').split()
    summary = pd.DataFrame(results, columns=columns)
    summary.to_csv(out/'myeloid_review.tsv',sep='\t',float_format='%.8g',index=False)
    data.to_csv(out/'myeloid_review_cells.tsv.gz',sep='\t',float_format='%.8g',index_label='cell_id')
    print(summary[summary.donor.eq('Overall')].to_string(index=False))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mapped', type=Path, help='Directory with adult assignments and immune or all-lineage scores')
    p.add_argument('--reference')
    p.add_argument('--version')
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    review(resolve(args.reference,args.version),args.mapped,args.out)
