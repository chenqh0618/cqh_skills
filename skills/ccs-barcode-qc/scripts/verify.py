"""Check delivered aggregates independently of the report and verify offline figures/links."""
import base64
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote,urlsplit

import numpy as np
import pandas as pd

from common import check, digest, json_out, read_json
from summarize import get, TARGETS, CALLS
from events import SUBS, CHANNELS, fold, context


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.hrefs = []
        self.imgs = []
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        values=dict(attrs)
        if 'id' in values: self.ids.add(values['id'])
        if tag=='a': self.hrefs.append(values.get('href',''))
        if tag=='img': self.imgs.append(values['src'])


def verify_distributions(p, cells, pairs):
    heat = get(p.tables/'heatmap_cell_bins.tsv.gz',dtype={'bin_label':str})
    den = pairs.set_index(['sample','target'])
    groups = heat.groupby(['sample','target','metric'])
    for (sample,target,metric),b in groups:
        expected = den.at[(sample,target),'pass' if metric=='coverage' else 'cells']
        check(b.bin_order.is_unique and b.n_cells.sum()==expected and (b.denominator_cells==expected).all(),
              f'{sample}/{target}: {metric} bins')
        ratio = b.n_cells*100/expected if expected else np.full(len(b),np.nan)
        check(np.allclose(b.percent,ratio,equal_nan=True), 'Heatmap percentage')
    coverage = heat[(heat.metric=='coverage')&(heat.bin_label=='100%')].set_index(['sample','target']).n_cells
    actual = cells[(cells.status=='pass')&(cells.covered_bases==cells.analysis_length)].groupby(['sample','target']).size()
    check(coverage.eq(actual.reindex(coverage.index,fill_value=0)).all(),'Full-coverage bin')
    figures = read_json(p.validation/'distribution_figures.json')
    check(sum(figures['heatmap_labels'].values())==len(heat),'Labeled heatmap grid')

    freq = get(p.tables/'read_length_spectra_by_bp.tsv.gz',keep_default_na=False)
    stages = freq.groupby(['library','length_bp','scope']).n_reads.sum().unstack(fill_value=0)
    stages = stages.reindex(columns=['raw','mapped','sample_assigned'],fill_value=0)
    check(((stages.raw>=stages.mapped)&(stages.mapped>=stages.sample_assigned)).all(),
          'Nested populations disagree at an original read length')
    curves = ['library','target','sample','scope']
    density = get(p.tables/'read_length_density_10bp.tsv.gz',keep_default_na=False,na_values=['NA'])
    check((density.right_inclusive_bp-density.left_exclusive_bp==10).all() and
          not density.duplicated(curves+['right_inclusive_bp']).any(),'Density grid')
    exact = freq.assign(right_inclusive_bp=((freq.length_bp+9)//10)*10).groupby(curves+['right_inclusive_bp']).n_reads.sum()
    plotted = density.set_index(curves+['right_inclusive_bp']).n_reads
    exact = exact.sort_index()
    check(plotted[plotted>0].sort_index().equals(exact),'10 bp frequencies differ from exact bp data')
    expected = density.n_reads/density.total_reads.replace(0,np.nan)/10
    check(np.allclose(density.density_per_bp,expected,atol=1e-14,rtol=1e-8,equal_nan=True),'Exported density')
    area = density[density.total_reads>0].groupby(curves).density_per_bp.sum()*10
    check(np.allclose(area,1,atol=1e-8,rtol=0) and len(area)==len(freq.groupby(curves)), 'Full density integral')
    return dict(heatmap_cells=len(heat),density_curves=figures['curves'],
                mapped_primary_reads=int(stages.mapped.sum()))


def run(p):
    # Defined strand pairs, anchor and coverage cases must not depend on the dataset.
    check(fold('G','A')=='C>T' and fold('A','C')=='T>G' and context('CGA',1,'A')=='T[C>T]G'
          and context('ACG',0,'T') is None,'SNV folding / context checks')
    q=get(p.tables/'library_qc.tsv')
    d=get(p.tables/'dual_detection.tsv.gz')
    t=get(p.tables/'target_strata.tsv.gz')
    s=get(p.tables/'sample_target_qc.tsv')
    full=t[(t.grouping=='all')&(t.cohort=='whitelist')].set_index('target').loc[TARGETS]
    facts=read_json(p.validation/'reconciliation.json')
    for field in ['rq','qual','np']:
        check((q[field+'_missing_reads']+q[field+'_reads']==q.reads).all(),field+' coverage')
    check((q.bases_q30<=q.bases_q20).all() and (q.bases_q20<=q.qual_bases).all() and
          (q.reads_q30<=q.reads_q20).all() and (q.reads_q20<=q.rq_reads).all(),'Quality fractions')
    check((d[CALLS].sum(axis=1)==d.cells).all() and
          (d[d.cells==0].frac_any.isna()).all(),'Zero denominator / dual partition')
    check((t.zero_events+t.mutated_cells==t['pass']).all(),'Pass partition')
    check((t[['INS','DEL','SNV']].sum(axis=1)==t.events).all(),'Event partition')
    check((t[['pass','no_coverage','ambiguous','no_matched_reads','low_coverage']].sum(axis=1)==t.cells).all(),'Status partition')
    site=get(p.tables/'sites.tsv.gz')
    check((site.SNV<=site.acgt_cells).all() and (site.acgt_cells<=site.covered_cells).all(),'Coverage or site denominator')
    grouped=site.groupby('target')[['SNV','INS','DEL']].sum().loc[TARGETS]
    check(np.array_equal(grouped,full[['SNV','INS','DEL']]),'Per-site event totals')
    ctx=get(p.tables/'sbs96.tsv.gz')
    check(set(ctx.channel)==set(CHANNELS)|{'boundary'} and (ctx[ctx.channel!='boundary'].events<=ctx[ctx.channel!='boundary'].opportunities).all(),'SBS96 channels')
    references={}
    intervals={}
    for lib,m in p.libs.items():
        intervals.update({(s,m['target'].upper()):p.analysis_interval(lib) for s in m['samples']})
        references.update({(s,m['target'].upper()):ref for s,ref in p.sample_references(lib).items()})
    for (sample,target),r in ctx.groupby(['sample','target']):
        st=site[(site['sample']==sample)&(site.target==target)]
        ref=references[sample,target]
        valid_positions=[pos for pos in range(intervals[sample,target][0]+1,intervals[sample,target][1]) if set(ref[pos-2:pos+1]) <= set('ACGT')]
        check(r.opportunities.sum()==3*st[st.pos.isin(valid_positions)].acgt_cells.sum(),f'{sample}: opportunities')
    # Independent joins back to occurrence counts and per-cell data.
    z=get(p.tables/'signature_combinations.tsv.gz')
    check(not z.duplicated(['sample','target','signature_id']).any() and
          (z.full_coverage_cells<=z.cells).all(),'Non-unique combination or impossible coverage')
    cells=get(p.tables/'cell_target_qc.tsv.gz',usecols=['sample','target','status','barcode','events','signature_id','covered_bases','analysis_length','covered_fraction',*SUBS])
    if p.adapted:
        dual=get(p.tables/'cell_hmf9_hmf10.tsv.gz').set_index(['sample','cell_id'])
        for target,g in cells.groupby('target'):
            item=g.set_index(['sample','barcode']).sort_index()
            column=dual[target.lower()+'_covered_fraction'].rename_axis(['sample','barcode']).sort_index()
            check(item.index.equals(column.index) and np.allclose(item.covered_fraction,column),
                  f'{target}: dual-target coverage disagrees with cell calls')
    passed=cells[cells.status=='pass']
    check(cells[cells.status!='pass'].events.isna().all() and passed.events.notna().all(),'Missing calls vs zero events')
    key=['sample','target','signature_id']
    actual=passed.assign(full=lambda x:x.covered_bases==x.analysis_length).groupby(key).agg(cells=('barcode','size'),full=('full','sum')).sort_index()
    expected=z.set_index(key).sort_index()
    check(actual.index.equals(expected.index) and np.array_equal(actual,expected[['cells','full_coverage_cells']]),'Signature membership')
    length=get(p.tables/'read_length_summary.tsv').set_index(['sample','target','scope']).n_reads
    bins=get(p.tables/'sample_cell_bins.tsv')
    for row in s.itertuples():
        k=(row.sample,row.target)
        check(length[k+('cell_matched',)]==row.cell_matched_reads and length[k+('sample_assigned',)]==row.sample_assigned_reads, f'{k}: E06 lengths')
    sizes=cells.groupby(['sample','target']).size()
    for (sample,target,metric),hist in bins.groupby(['sample','target','metric']):
        check(hist.n_cells.sum()==sizes[sample,target], f'{sample}: E06 bin denominator')
    current=d[(d.grouping=='all')&(d.level=='overall')&(d.cohort=='annotated')&(d.rule=='current')].iloc[0]
    facts.update(annotated_any=int(current['any']),annotated_both=int(current['both']))
    facts.update(verify_distributions(p,cells,s))
    for k,v in p.cfg.get('expected_totals',{}).items():
        check(facts[k]==v,f'{k}: current batch acceptance reference')
    for anchor in p.cfg.get('expected_samples',[]):
        row=s[(s['sample']==anchor['sample'])&(s.target==anchor['target'])].iloc[0]
        for k,v in anchor.items(): check(row[k]==v,f'Sample acceptance reference: {anchor}')
    from hotspot_checks import verify_hotspots
    facts.update(verify_hotspots(p))
    images=0
    for name in ('method','results','hotspots'):
        fp=p.unit/'reports'/(name+'.html')
        parser=Links()
        parser.feed(fp.read_text())
        for url in parser.hrefs:
            parts=urlsplit(url)
            if parts.scheme or parts.netloc: continue
            if parts.path: check((fp.parent/unquote(parts.path)).is_file(),f'Broken link: {url}')
            elif parts.fragment: check(parts.fragment in parser.ids,f'Unknown section: {url}')
        embedded=[base64.b64decode(img.partition(',')[2],validate=True) for img in parser.imgs]
        pngs=[(fp.parent/url).read_bytes() for url in parser.hrefs if url.endswith('.png')]
        check(embedded==pngs and all(x.startswith(b'\x89PNG\r\n\x1a\n') for x in embedded),'Offline figure mismatch')
        if name=='results': images=len(embedded)
    check(images>0 and (p.tables/'treatment_effects.tsv.gz').stat().st_size>0, 'Missing presentation output')
    json_out(p.validation/'delivery.json',dict(status='passed',**facts,figures=images,
             full_coverage_cell_targets=int(z.full_coverage_cells.sum()),hashes={
                 f.name:digest(f) for f in sorted(list(p.tables.iterdir())+list((p.unit/'reports').glob('*.html')))
                 if f.is_file()}))
