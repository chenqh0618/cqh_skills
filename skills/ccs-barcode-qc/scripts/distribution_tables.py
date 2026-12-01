"""Tables behind the annotated cell heatmaps and full-length CCS density figures."""
import sys

import numpy as np
import pandas as pd

from common import Profile, check, digest, json_out, read_json
from summarize import get, put

# In hundredths of a percent. Integer arithmetic keeps the 100% bin exact.
COVERAGE_EDGES = [0, 7000, 9000, 9300, 9395, 9405, 9415, 9425, 9500, 10000]
CURVE = ['library','target','sample','scope']
WIDTH = 10


def cell_bins(p):
    depth = get(p.tables/'sample_cell_bins.tsv', dtype={'bin_label':str})
    id_cols = ['sample','target','metric','bin_order','bin_label','n_cells']
    depth = depth.rename(columns={'whitelist_cells':'denominator_cells'})
    depth['cohort'] = 'whitelist'
    pairs = get(p.tables/'sample_target_qc.tsv')[['sample','target','pass']].rename(columns={'pass':'denominator_cells'})
    cells = get(p.tables/'cell_target_qc.tsv.gz',usecols=['sample','target','status','covered_bases','analysis_length'])
    passed = cells[cells.status=='pass'].copy()
    check(((passed.covered_bases>=0)&(passed.covered_bases<=passed.analysis_length)&(passed.analysis_length>0)).all(),
          'Invalid reference coverage')
    covered = (passed.covered_bases*10000)//passed.analysis_length
    passed['bin_order'] = np.searchsorted(COVERAGE_EDGES,covered,side='right')-1
    counts = passed.groupby(['sample','target','bin_order']).size().rename('n_cells')
    labels = [f'{a/100:g}–<{b/100:g}%' for a,b in zip(COVERAGE_EDGES,COVERAGE_EDGES[1:])] + ['100%']
    coverage = pairs.merge(pd.DataFrame({'bin_order':range(len(labels)),'bin_label':labels}),how='cross')
    coverage = coverage.join(counts,on=['sample','target','bin_order'])
    coverage['n_cells'] = coverage.n_cells.fillna(0).astype(int)
    coverage['metric'] = 'coverage'
    coverage['cohort'] = 'pass'
    fields = [*id_cols,'cohort','denominator_cells']
    out = pd.concat([depth[fields],coverage[fields]],ignore_index=True)
    out['percent'] = out.n_cells*100/out.denominator_cells.replace(0,np.nan)
    groups = out.groupby(['sample','target','metric'])
    check((groups.n_cells.sum()==groups.denominator_cells.first()).all() and
          (groups.denominator_cells.nunique()==1).all(), 'Heatmap count/denominator mismatch')
    put(p,'heatmap_cell_bins.tsv.gz',out)


def length_tables(p):
    q = get(p.tables/'library_qc.tsv').set_index('library')
    raw_lengths = get(p.tables/'raw_histograms.tsv.gz',dtype={'bin':str})
    raw = raw_lengths[raw_lengths.metric=='length'].rename(columns={'bin':'length_bp','reads':'n_reads'}).copy()
    raw['length_bp'] = raw.length_bp.astype(int)
    raw['sample'], raw['scope'] = '', 'raw'
    mapped_rows = []
    for lib in p.libs:
        mapped = read_json(p.cache/(lib+'.mapped_lengths.json'))['mapped']
        mapped_rows.extend((lib,q.at[lib,'target'],'','mapped',int(bp),n) for bp,n in mapped.items())
    fields = [*CURVE,'length_bp','n_reads']
    mapped = pd.DataFrame(mapped_rows,columns=fields)
    source = p.units['distribution']/'outputs/tables/read_length_by_bp.tsv.gz'
    by_sample = get(source)
    assigned = by_sample[by_sample.scope=='sample_assigned']
    exact = pd.concat([raw[fields],mapped,assigned[fields]],ignore_index=True).sort_values(CURVE+['length_bp'])
    check(not exact.duplicated(CURVE+['length_bp']).any() and (exact.n_reads>0).all() and
          (exact.length_bp>0).all(),'Invalid exact read lengths')
    pairs = get(p.tables/'sample_target_qc.tsv')
    expected = {(lib,q.at[lib,'target'],'',scope):int(q.at[lib,col]) for lib in q.index
                for scope,col in [('raw','input_ccs_reads'),('mapped','mapped_primary_reads')]}
    expected.update({(r.library,r.target,r.sample,'sample_assigned'):r.sample_assigned_reads for r in pairs.itertuples()})
    observed = exact.groupby(CURVE).n_reads.sum().to_dict()
    check(observed=={k:v for k,v in expected.items() if v},'Read length census differs from library/sample flow')
    put(p,'read_length_spectra_by_bp.tsv.gz',exact)
    exact['bin'] = (exact.length_bp-1)//WIDTH
    freq = exact.groupby(CURVE+['bin']).n_reads.sum()
    # Use the same grid for every curve so absent lengths have zero density.
    frame = pd.DataFrame([(*key,v) for key,v in expected.items()],columns=[*CURVE,'total_reads'])
    frame = frame.merge(pd.DataFrame({'bin':range(int(exact.bin.max())+1)}),how='cross')
    frame = frame.join(freq,on=CURVE+['bin'])
    frame['n_reads'] = frame.n_reads.fillna(0).astype(int)
    frame['left_exclusive_bp'] = frame.pop('bin')*WIDTH
    frame['right_inclusive_bp'] = frame.left_exclusive_bp+WIDTH
    frame['density_per_bp'] = frame.n_reads/frame.total_reads.replace(0,np.nan)/WIDTH
    areas = frame[frame.total_reads>0].groupby(CURVE).density_per_bp.sum()*WIDTH
    check(np.allclose(areas,1,rtol=0,atol=1e-12),'Density normalization')
    put(p,'read_length_density_10bp.tsv.gz',frame)
    json_out(p.validation/'length_sources.json',dict(
        assigned_frequency_sha256=digest(source),
        libraries={lib:read_json(p.cache/(lib+'.mapped_lengths.json'))['stamp'] for lib in p.libs}))


def run(p):
    cell_bins(p)
    length_tables(p)


if __name__=='__main__':
    run(Profile(sys.argv[1]))
