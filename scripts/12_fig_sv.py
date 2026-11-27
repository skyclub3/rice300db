#!/usr/bin/env python3
"""12_fig_sv.py — structural-variant figures. Reads the 11_sv_stats.py outputs in results/sv/.

Fig_SV (main):
  a  SV records by type; FILTER=PASS vs HetExcess
  b  size distribution of PASS SVs (DEL, INS, DUP; log10 bp; INS of unresolved length excluded)
  c  1-Mb density along the genome: SNPs (published set), indels (PASS), SVs (PASS)
  d  PASS SVs carried per accession vs mean sequencing depth (groups as in Fig. 1)
  e  PCA of PASS SVs (MAF >= 0.05); correlation with the SNP PCA
  f  SD1 (Os01g0883800): read depth relative to flanks, by genotype of the 382-bp deletion
Fig_S_SV (supplementary):
  a  filter funnel by type   b  caller support   c  MAF spectrum   d  genomic context
  e  heterozygous SV calls per accession vs depth
SV types are separated by position/labels, not colour; colour is used only for the Fig. 1 groups (validated,
with markers as secondary encoding) and for the three support classes (first three slots of the validated palette).
Output: figures/Fig_SV.{pdf,png,svg}, figures/Fig_S_SV.{pdf,png,svg}
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = os.environ.get('RICE_ROOT', '')
if not BASE:
    raise SystemExit('Set RICE_ROOT to your K-Rice 300 DB data directory')
D = f'{BASE}/results/sv'
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6, 'ytick.labelsize': 6,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'axes.spines.top': False, 'axes.spines.right': False,
    'savefig.dpi': 300, 'savefig.bbox': 'tight', 'pdf.fonttype': 42, 'svg.fonttype': 'none',
})
INK, INK2, MUTED, LIGHT = '#0b0b0b', '#52514e', '#8a8984', '#c3c2b7'
GROUP_COLORS = {'Japonica_Early': '#E69F00', 'Japonica_Medium': '#56B4E9', 'Japonica_MedLate': '#009E73', 'Tongil': '#CC79A7'}
GROUP_MARKERS = {'Japonica_Early': 'o', 'Japonica_Medium': 's', 'Japonica_MedLate': '^', 'Tongil': 'D'}
GROUP_NAMES = {'Japonica_Early': 'Jap. early', 'Japonica_Medium': 'Jap. medium', 'Japonica_MedLate': 'Jap. med-late', 'Tongil': 'Tongil'}
ORDER = list(GROUP_COLORS)
SUPPORT = {'both': '#2a78d6', 'Manta only': '#eb6834', 'DELLY only': '#1baf7a'}
GT_COL = {'1/1': '#6250d6', '0/1': '#a79ce6', '0/0': INK2}
TYPES = ['DEL', 'INS', 'DUP', 'INV']

sites = pd.read_csv(f'{D}/sv_sites.tsv.gz', sep='\t')
per = pd.read_csv(f'{D}/sv_per_sample.csv')
pca = pd.read_csv(f'{D}/sv_pca_eigenvec.csv')
summ = pd.read_csv(f'{D}/sv_pca_summary.tsv', sep='\t').set_index('metric').value
dens = pd.read_csv(f'{D}/density_1mb.csv')
sd1 = pd.read_csv(f'{D}/sd1_depth.csv')
sd1g = pd.read_csv(f'{D}/sd1_genotype_by_group.csv').set_index('Ecotype')
funnel = pd.read_csv(f'{D}/sv_funnel.tsv', sep='\t')
sp = sites[sites['filter'] == 'PASS']
# Group (from 11_sv_stats.py): Tongil-type by ecotype; japonica split by maturity class.
ngrp = per.Group.value_counts()


def tag(ax, t, x=-0.16, y=1.06):
    ax.text(x, y, t, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='left')


def group_scatter(ax, df, x, y, s=9):
    for g in ORDER:
        sub = df[df.Group == g]
        ax.scatter(sub[x], sub[y], s=s, c=GROUP_COLORS[g], marker=GROUP_MARKERS[g], linewidths=0.25,
                   edgecolors='white', alpha=0.9, label=f'{GROUP_NAMES[g]} (n = {ngrp[g]})', zorder=3)


def save(fig, name):
    os.makedirs(f'{BASE}/figures', exist_ok=True)
    for ext in ('pdf', 'png', 'svg'):
        fig.savefig(f'{BASE}/figures/{name}.{ext}', facecolor='white')
    plt.close(fig)


# ======================================================================== main figure
fig = plt.figure(figsize=(7.2, 5.3))
outer = fig.add_gridspec(2, 3, width_ratios=[0.9, 1.0, 1.35], hspace=0.62, wspace=0.42)

# a — counts by type, PASS vs HetExcess
ax = fig.add_subplot(outer[0, 0])
cnt = sites.groupby(['type', 'filter']).size().unstack(fill_value=0).reindex(TYPES).fillna(0)
y = np.arange(len(TYPES))[::-1]
ax.barh(y, cnt['PASS'], color=INK2, height=0.62, label='PASS')
ax.barh(y, cnt['HetExcess'], left=cnt['PASS'], color=LIGHT, height=0.62, label='HetExcess')
for yi, t in zip(y, TYPES):
    p, h = int(cnt.loc[t, 'PASS']), int(cnt.loc[t, 'HetExcess'])
    ax.text(p + h + 250, yi, f'{p + h:,}', va='center', fontsize=6, color=INK)
ax.set_yticks(y, TYPES)
ax.set_xlabel('SV records')
ax.set_xlim(0, cnt.sum(axis=1).max() * 1.28)
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 1000:.0f}k' if v else '0'))
ax.legend(frameon=False, fontsize=6, loc='lower right', handlelength=1, handleheight=0.8)
ax.set_title(f'{len(sites):,} SVs ({len(sp):,} PASS)', fontsize=7, loc='left', color=INK)
tag(ax, 'a', x=-0.3)

# b — size distribution, small multiples
sub = outer[0, 1].subgridspec(3, 1, hspace=0.25)
edges = np.logspace(np.log10(50), 5, 41)
axes_b = []
for i, t in enumerate(['DEL', 'INS', 'DUP']):
    ax = fig.add_subplot(sub[i])
    v = sp.loc[(sp.type == t), 'size'].dropna()
    ax.hist(v, bins=edges, color=INK2 if t != 'DUP' else MUTED, linewidth=0)
    ax.set_xscale('log')
    ax.set_xlim(50, 1e5)
    extra = ''
    if t == 'INS':
        extra = f'\n+{int(sp[(sp.type == "INS") & sp["size"].isna()].shape[0]):,} unsized'
    ax.text(0.99, 0.92, f'{t} (n = {len(v):,}){extra}', transform=ax.transAxes, ha='right', va='top', fontsize=5.8,
            linespacing=1.1)
    ax.tick_params(labelsize=5.5)
    if i < 2:
        ax.set_xticklabels([])
    axes_b.append(ax)
axes_b[1].set_ylabel('PASS SVs per bin')
axes_b[-1].set_xlabel('SV length (bp)')
tag(axes_b[0], 'b', x=-0.22, y=1.12)

# c — genome density, three tracks
sub = outer[0, 2].subgridspec(3, 1, hspace=0.18)
dens['chr_i'] = dens.chrom.str[3:].astype(int)
dens = dens.sort_values(['chr_i', 'bin'])
offs, ticks, x = {}, [], 0
for c, g in dens.groupby('chr_i'):
    offs[c] = x
    ticks.append(x + (g.bin.max() + 1) / 2)
    x += g.bin.max() + 1 + 2
dens['x'] = dens.chr_i.map(offs) + dens.bin
axes_c = []
for i, (col, lab) in enumerate([('snp', 'SNPs'), ('indel', 'indels'), ('sv', 'SVs')]):
    ax = fig.add_subplot(sub[i])
    for c, g in dens.groupby('chr_i'):
        ax.fill_between(g.x, 0, g[col], step='mid', color=INK2 if c % 2 else MUTED, linewidth=0)
    ax.set_xlim(-1, x)
    ax.set_ylim(0, dens[col].quantile(0.995) * 1.15)
    ax.set_ylabel(f'{lab}\nper Mb', fontsize=6, linespacing=1.0)
    ax.tick_params(labelsize=5.5)
    ax.set_xticks(ticks, [str(i) for i in range(1, 13)] if i == 2 else [])
    axes_c.append(ax)
axes_c[-1].set_xlabel('Chromosome')
tag(axes_c[0], 'c', x=-0.2, y=1.12)

# d — SVs carried vs depth
ax = fig.add_subplot(outer[1, 0])
group_scatter(ax, per, 'Depth', 'sv_carried')
ax.set_yscale('log')
ax.set_xlabel('Mean depth (×)')
ax.set_ylabel('PASS SVs carried per accession')
jp, tg = per[per.Group != 'Tongil'], per[per.Group == 'Tongil']
rj, rt = spearmanr(jp.Depth, jp.sv_carried), spearmanr(tg.Depth, tg.sv_carried)
ax.text(0.97, 0.55, f'Spearman ρ with depth\njaponica {rj.statistic:.2f}\nTongil {rt.statistic:.2f}',
        transform=ax.transAxes, ha='right', va='top', fontsize=5.8, color=INK2)
ax.set_ylim(700, 40000)
h, l = ax.get_legend_handles_labels()
ax.legend(h, [x.replace(' (n = ', ' (').replace('Jap. ', 'Jap. ') for x in l], frameon=False, fontsize=5.3,
          loc='upper left', bbox_to_anchor=(0.03, 1.0), ncol=2, handletextpad=0.1, columnspacing=0.5,
          borderpad=0.1, labelspacing=0.25, markerscale=1.0)
tag(ax, 'd', x=-0.3)

# e — SV PCA
ax = fig.add_subplot(outer[1, 1])
group_scatter(ax, pca, 'PC1', 'PC2')
ax.set_xlabel(f'SV PC1 ({summ["sv_PC1_var_pct"]:.1f}%)')
ax.set_ylabel(f'SV PC2 ({summ["sv_PC2_var_pct"]:.1f}%)')
ax.text(0.2, 0.04, f'{int(summ["sv_sites_used"]):,} SVs, MAF ≥ 0.05\nr with SNP PC1 = {summ["pearson_PC1"]:.2f}\n'
        f'r with SNP PC2 = {summ["pearson_PC2"]:.2f}', transform=ax.transAxes, va='bottom', fontsize=5.8, color=INK2)
tag(ax, 'e', x=-0.22)

# f — SD1 locus
sub = outer[1, 2].subgridspec(2, 1, height_ratios=[0.22, 1], hspace=0.05)
axg, ax = fig.add_subplot(sub[0]), fig.add_subplot(sub[1])
ds, de = int(sd1.del_start.iloc[0]), int(sd1.del_end.iloc[0])
exons = [(38382385, 38382758), (38383141, 38383446), (38384918, 38385469)]
x0, x1 = sd1.pos.min() - 12, sd1.pos.max() + 12
axg.plot([exons[0][0], exons[-1][1]], [0, 0], color=INK2, lw=0.8)
for a, b in exons:
    axg.add_patch(Rectangle((a, -0.35), b - a, 0.7, color=INK2, lw=0))
axg.text(exons[0][0] - 60, 0.05, 'SD1 →', ha='right', va='center', fontsize=6, style='italic')
axg.text((ds + de) / 2, 0.62, '382-bp deletion', ha='center', va='bottom', fontsize=5.5, color=INK2)
axg.set_xlim(x0, x1)
axg.set_ylim(-1, 1)
axg.axis('off')
for a_ in (axg, ax):
    a_.axvspan(ds, de, color='#efeeea', lw=0, zorder=0)
for g in ['0/0', '0/1', '1/1']:
    s = sd1[sd1.genotype == g]
    ax.plot(s.pos, s.rel_depth, color=GT_COL[g], lw=1.1, label=f'{g} ({int(s.n.iloc[0])})', zorder=3)
ax.set_xlim(x0, x1)
ax.set_ylim(0, 2.0)
ax.set_xticks([38382000, 38383000, 38384000])
ax.set_ylabel('Depth relative to flanks')
ax.set_xlabel('chr01 position (kb)')
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 1000:,.0f}'))
ax.legend(frameon=False, fontsize=5.6, loc='upper right', bbox_to_anchor=(1.0, 1.02), ncol=3, handlelength=1.0,
          columnspacing=0.6, handletextpad=0.3, title='deletion genotype (n)', title_fontsize=5.6, borderpad=0.1)
n_t = int(sd1g.loc['Tongil-type', '1/1'])
n_tt = int(sd1g.loc['Tongil-type'].sum())
n_j = int(sd1g.drop('Tongil-type')['1/1'].sum())
n_jt = int(sd1g.drop('Tongil-type').values.sum())
ax.text(0.98, 0.04, f'1/1: Tongil {n_t}/{n_tt}\njaponica {n_j}/{n_jt}', transform=ax.transAxes, ha='right',
        fontsize=5.8, color=INK2)
tag(axg, 'f', x=-0.14, y=0.6)
save(fig, 'Fig_SV')

# ======================================================================== supplementary figure
fig = plt.figure(figsize=(7.2, 4.6))
gs = fig.add_gridspec(2, 3, hspace=0.6, wspace=0.55)

# a — funnel by type (grouped horizontal bars per step)
ax = fig.add_subplot(gs[0, 0])
steps = funnel[funnel.step.isin(['s0_aggregated', 's1_pass', 's2_miss', 's3_maf1', 's4_pass'])].reset_index(drop=True)
labels = ['Genotyped (AGGREGATED)', 'GraphTyper PASS', 'missing < 10%', 'MAF ≥ 0.01', 'not HetExcess']
yy = np.arange(len(steps))[::-1]
ax.barh(yy, steps.total, color=INK2, height=0.6)
for yi, v in zip(yy, steps.total):
    ax.text(v + 1200, yi, f'{v:,}', va='center', fontsize=5.8)
ax.set_yticks(yy, labels, fontsize=6)
ax.set_xlim(0, steps.total.max() * 1.35)
ax.set_xlabel('SV records')
ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 1000:.0f}k' if v else '0'))
tag(ax, 'a', x=-0.95)

# b — caller support by type (share of PASS SVs)
ax = fig.add_subplot(gs[0, 1])
cs = sp[sp.type != 'INV'].groupby(['type', 'callers']).size().unstack(fill_value=0).reindex(['DEL', 'INS', 'DUP'])
frac = cs.div(cs.sum(axis=1), axis=0)
left = np.zeros(len(frac))
yy = np.arange(len(frac))[::-1]
for k in ['both', 'Manta only', 'DELLY only']:
    ax.barh(yy, frac[k], left=left, color=SUPPORT[k], height=0.6, label=k, edgecolor='white', linewidth=0.8)
    left += frac[k].values
ax.set_yticks(yy, [f'{t} (n = {cs.loc[t].sum():,})' for t in frac.index], fontsize=6)
ax.set_xlim(0, 1)
ax.set_xlabel('Share of PASS SVs')
ax.legend(frameon=False, fontsize=5.8, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, handlelength=1,
          columnspacing=0.8, title='Discovered by', title_fontsize=5.8)
tag(ax, 'b', x=-0.55)

# c — MAF spectrum, small multiples
sub = gs[0, 2].subgridspec(3, 1, hspace=0.25)
mb = np.linspace(0, 0.5, 26)
for i, t in enumerate(['DEL', 'INS', 'DUP']):
    a_ = fig.add_subplot(sub[i])
    v = sp.loc[sp.type == t, 'maf']
    a_.hist(v, bins=mb, weights=np.ones(len(v)) / len(v), color=INK2, linewidth=0)
    a_.text(0.98, 0.9, t, transform=a_.transAxes, ha='right', va='top', fontsize=5.8)
    a_.set_xlim(0, 0.5)
    a_.tick_params(labelsize=5.5)
    if i < 2:
        a_.set_xticklabels([])
    if i == 1:
        a_.set_ylabel('Share of PASS SVs')
    if i == 0:
        tag(a_, 'c', x=-0.3, y=1.12)
a_.set_xlabel('Minor allele frequency')

# d — genomic context by type
ax = fig.add_subplot(gs[1, 0])
ctx = ['gene body', 'within 2 kb', 'intergenic']
shade = {'gene body': INK2, 'within 2 kb': MUTED, 'intergenic': LIGHT}
gc = sp[sp.type != 'INV'].groupby(['type', 'genic']).size().unstack(fill_value=0).reindex(['DEL', 'INS', 'DUP'])[ctx]
gf = gc.div(gc.sum(axis=1), axis=0)
left = np.zeros(len(gf))
yy = np.arange(len(gf))[::-1]
for k in ctx:
    ax.barh(yy, gf[k], left=left, color=shade[k], height=0.6, label=k, edgecolor='white', linewidth=0.8)
    left += gf[k].values
ax.set_yticks(yy, gf.index)
ax.set_xlim(0, 1)
ax.set_xlabel('Share of PASS SVs')
ax.legend(frameon=False, fontsize=5.8, loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3, handlelength=1, columnspacing=0.8)
tag(ax, 'd', x=-0.3)

# e — heterozygous calls vs depth
ax = fig.add_subplot(gs[1, 1])
group_scatter(ax, per, 'Depth', 'sv_het')
rj = spearmanr(per[per.Group != 'Tongil'].Depth, per[per.Group != 'Tongil'].sv_het)
rt = spearmanr(per[per.Group == 'Tongil'].Depth, per[per.Group == 'Tongil'].sv_het)
ax.set_xlabel('Mean depth (×)')
ax.set_ylabel('Heterozygous PASS-SV calls')
ax.text(1.12, 0.5, f'Spearman ρ with depth\njaponica {rj.statistic:.2f}\nTongil {rt.statistic:.2f}', transform=ax.transAxes,
        ha='left', va='top', fontsize=5.8, color=INK2)
ax.legend(frameon=False, fontsize=5.5, loc='upper center', bbox_to_anchor=(1.55, 1.0), handletextpad=0.2, labelspacing=0.3)
tag(ax, 'e', x=-0.3)
save(fig, 'Fig_S_SV')
print('written figures/Fig_SV.* and figures/Fig_S_SV.*')
