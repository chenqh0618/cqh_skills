"""Labeled cell-count heatmaps and empirical CCS read-length densities."""
import math
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, NullLocator
import numpy as np

from common import Profile, check, json_out
from figures import C, save, set_style
from summarize import get, TARGETS


def annotated_heatmaps(p, bins, samples):
    positive = bins.loc[bins.percent>0,'percent']
    low = min(.001, 10**math.floor(math.log10(positive.min()))) if len(positive) else .001
    scale = LogNorm(vmin=low,vmax=100)
    palette = LinearSegmentedColormap.from_list('count_percent',
        ['#f6e9b7','#c2e1b0','#7bc5ae','#389c96','#156977','#14364e'])
    no_denominator = '#c8cbd1'
    titles = {'reads':'匹配 reads 数','umis':'UMI 数','mutations':'接受突变数','coverage':'共识有效区间覆盖率'}
    labels_checked = {}
    for metric,title in titles.items():
        subset = bins[bins.metric==metric]
        order = subset.sort_values('bin_order').bin_label.unique().tolist()
        fig,axes = plt.subplots(2,1,figsize=(11.8,2.55+.50*len(order)),layout='constrained')
        for ax,target in zip(axes,TARGETS):
            source = subset[subset.target==target].set_index(['bin_label','sample'])
            counts = source.n_cells.unstack().loc[order,samples].to_numpy()
            pct = source.percent.unstack().loc[order,samples].to_numpy()
            check(not np.isnan(counts).any(),f'Incomplete heatmap grid for {target}/{metric}')
            colors = palette(scale(np.maximum(low, np.nan_to_num(pct))))
            colors[pct==0] = (1,1,1,1)
            colors[np.isnan(pct)] = plt.matplotlib.colors.to_rgba(no_denominator)
            ax.imshow(colors,aspect='auto',interpolation='nearest')
            ax.set_xticks(range(len(samples)),samples,rotation=55,ha='right',rotation_mode='anchor',fontsize=9.8)
            ax.set_yticks(range(len(order)),[str(x).replace('no_consensus','未获共识') for x in order],fontsize=10)
            ax.set_xticks(np.arange(len(samples)+1)-.5,minor=True)
            ax.set_yticks(np.arange(len(order)+1)-.5,minor=True)
            ax.grid(which='minor',color='#d8dfdc',linewidth=.4)
            ax.tick_params(which='both',length=0)
            for spine in ax.spines.values():
                spine.set_visible(False)
            for i,j in np.ndindex(counts.shape):
                rgb = colors[i,j,:3]
                linear = np.where(rgb<=.04045, rgb/12.92, ((rgb+.055)/1.055)**2.4)
                text_color = '#ffffff' if linear.dot([.2126,.7152,.0722]) < .185 else '#101a1e'
                value = 'NA' if np.isnan(pct[i,j]) else str(int(counts[i,j]))
                ax.text(j,i,value,ha='center',va='center',fontsize=9.0,fontfamily='DejaVu Sans',
                        color=text_color)
            ax.set_title(f'{target}  ·  {title}',loc='left')
            # Check the actual artist text at every cell, including row/column orientation.
            for label in ax.texts:
                j,i = label.get_position()
                row = source.loc[(order[i],samples[j])]
                expected = 'NA' if row.denominator_cells==0 else str(int(row.n_cells))
                check(label.get_text()==expected, f'{metric}/{target}/{samples[j]}: label mismatch')
            labels_checked[metric+'_'+target] = len(ax.texts)
        ticks = [10.**e for e in range(round(math.log10(low)),3)]
        bar = fig.colorbar(ScalarMappable(norm=scale,cmap=palette),ax=list(axes),orientation='horizontal',
                           shrink=.67,aspect=48,pad=.035,ticks=ticks)
        bar.ax.xaxis.set_minor_locator(NullLocator())
        bar.set_ticklabels([f'{v:g}%' for v in ticks])
        unit = '通过共识细胞' if metric=='coverage' else '白名单细胞'
        bar.set_label(f'占本样本该靶标{unit}的比例（对数色阶）')
        axes[0].legend(handles=[Patch(facecolor='white',edgecolor='#b2b7b9',label='0 个'),
                                Patch(facecolor=no_denominator,label='NA · 无分母')],
                       loc='lower right',bbox_to_anchor=(1,1.01),ncol=2,borderaxespad=0,
                       handlelength=1,frameon=False,fontsize=8.5)
        save(p,fig,'cell_'+metric)
    return labels_checked


def draw_density(p, panels, curves, name, ncols, full):
    fig,axes = plt.subplots(math.ceil(len(panels)/ncols),ncols,squeeze=False,
                           figsize=(11.6,2.45*math.ceil(len(panels)/ncols)+.55),
                           sharex=True,sharey=True,layout='constrained')
    largest = max(int(curves[key].right_inclusive_bp.max()) for _,lines in panels for _,key in lines)
    limit = largest if full else 3000
    peak = 0.0
    for ax,(title,lines) in zip(axes.flat,panels):
        ax.set_title(title,loc='left')
        for i,(label,key) in enumerate(lines):
            b = curves[key]
            n = int(b.total_reads.iloc[0])
            shown = b[b.left_exclusive_bp < limit]
            if n:
                peak = max(peak, float(shown.density_per_bp.max()))
            edges = np.r_[shown.left_exclusive_bp,shown.right_inclusive_bp.iloc[-1]]
            color = (['#596778',C[0]] if key[-1] in ('raw','mapped') else C)[i]
            ax.stairs(shown.density_per_bp,edges,baseline=None,label=f'{label}   n={n:,}',color=color,
                      linestyle=['-','--'][i],linewidth=1.45,zorder=2+i)
        ax.legend(loc='upper right',fontsize=8.3,frameon=False,handlelength=2)
        ax.grid(axis='y',color='#d9e2df',lw=.55)
        ax.set_xlim(0,limit)
        if full:
            ax.set_yscale('symlog',linthresh=1e-7,linscale=.8)
            ax.set_yticks([0,1e-6,1e-4,1e-2,.1],['0',r'$10^{-6}$',r'$10^{-4}$',r'$10^{-2}$','0.1'])
        else:
            ax.ticklabel_format(axis='y',style='plain')
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{v:,.0f}'))
    top = 10.**math.ceil(math.log10(max(peak*1.10,1e-6))) if full else max(peak*1.12,1e-6)
    axes.flat[0].set_ylim(0,top)
    for ax in list(axes.flat)[len(panels):]:
        ax.set_visible(False)
    fig.supxlabel('原始 CCS 整条 read 长度（bp）',fontsize=11)
    fig.supylabel('概率密度（每 bp）'+(' · 对称对数轴' if full else ''),fontsize=11)
    save(p,fig,name+('_full' if full else '_focus'))


def run(p):
    set_style()
    meta = get(p.project/p.cfg['sample_info'])
    bins = get(p.tables/'heatmap_cell_bins.tsv.gz',dtype={'bin_label':str})
    audited = annotated_heatmaps(p,bins,meta['sample'].tolist())
    density = get(p.tables/'read_length_density_10bp.tsv.gz',keep_default_na=False,na_values=['NA'])
    curves = {key:d.sort_values('left_exclusive_bp') for key,d in density.groupby(['library','target','sample','scope'])}
    library_panels = []
    for lib in sorted(p.libs):
        target = p.libs[lib]['target'].upper()
        lines = [(label,(lib,target,'',scope)) for label,scope in [('raw','raw'),('mapped','mapped')]]
        library_panels.append((lib+'  ·  '+target,lines))
    lookup = {(key[2],key[1]):key for key in curves if key[3]=='sample_assigned'}
    for full in (False,True):
        draw_density(p,library_panels,curves,'length_bam',2,full)
        for month,group in meta.groupby('treat_time',sort=False):
            panels = [(r.sample+'  ·  '+r.treat,[(target,lookup[r.sample,target]) for target in TARGETS])
                      for r in group.itertuples()]
            draw_density(p,panels,curves,'length_sample_'+month,3,full)
    json_out(p.validation/'distribution_figures.json',dict(heatmap_labels=audited,curves=len(curves),
              library_panels=len(library_panels),sample_panels=len(meta),bin_width_bp=10))


if __name__=='__main__':
    run(Profile(sys.argv[1]))
