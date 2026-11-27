#!/usr/bin/env python3
"""11_sv_stats.py — tables behind the SV figures. Input: final SV set from 10_sv_filter.sh.

Writes to results/sv/:
  sv_sites.tsv.gz         one row per record: type, size, FILTER, MAF, caller support class, genic class
  sv_per_sample.csv       per accession: PASS-SV carrier counts (any / by type / homozygous), depth, batch, group
  sv_pca_eigenvec.csv     PCA on PASS SVs with MAF >= 0.05 (dosage 0/1/2, mean-imputed, standardised like PLINK)
  sv_pca_summary.tsv      variance explained; Procrustes and PC correlations against the SNP PCA (results/pca)
  density_1mb.csv         records per 1-Mb bin: SNP (published set), indel (FILTER=PASS), SV (FILTER=PASS)
  sd1_depth.csv           SD1 locus: depth relative to flanks, mean per sd1-deletion genotype, 25-bp bins
  sd1_genotype_by_group.csv
Figures use FILTER=PASS SVs (HetExcess-flagged records excluded) unless stated.

Inputs under RICE_ROOT: the SV, SNP and indel VCFs; ref/IRGSP-1.0_genome.fasta and the Ensembl Plants r63 per-chromosome
GFF3 files in ref/; results/phenotype/rice300_phenotype_metadata.csv (step 1); results/pca/rice300_pca.eigenvec (step 2);
results/qc/bam_qc_with_batch.csv (DB_ID, Depth, Batch). CRAM_DIR (default RICE_ROOT/cram) holds the step-9 CRAMs,
named <DB_ID>.cram; they are read only for the SD1 depth profile.
"""
import bisect
import gzip
import io
import os
import subprocess
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.spatial import procrustes

BASE = os.environ.get('RICE_ROOT', '')
if not BASE:
    raise SystemExit('Set RICE_ROOT to your K-Rice 300 DB data directory')
SV = f'{BASE}/rice300.IRGSP.SV.MISS10.MAF1.vcf.gz'
SNP = f'{BASE}/rice300.IRGSP.renamed.vcf.gz'
INDEL = f'{BASE}/rice300.IRGSP.INDEL.LEN50.MISS10.MAF1.renamed.vcf.gz'
REF = f'{BASE}/ref/IRGSP-1.0_genome.fasta'
CRAM = os.path.join(os.environ.get('CRAM_DIR', f'{BASE}/cram'), '{}.cram')
OUT = f'{BASE}/results/sv'
CHROMS = [f'chr{i:02d}' for i in range(1, 13)]
SD1 = dict(chrom='chr01', pos=38382761, start=38381500, end=38384500, gene=(38382385, 38385469),
           exons=[(38382385, 38382758), (38383141, 38383446), (38384918, 38385469)])


def add_group(meta):
    """Groups as in Fig. 1: Tongil-type by ecotype (n = 37); japonica (n = 263) split by maturity class."""
    mat = {'Early_maturing': 'Japonica_Early', 'Medi_maturing': 'Japonica_Medium', 'Medi-late_maturing': 'Japonica_MedLate'}
    meta = meta.copy()
    meta['Group'] = np.where(meta.Ecotype == 'Tongil-type', 'Tongil', meta.Earliness.map(mat))
    assert meta.Group.notna().all()
    return meta[['DB_ID', 'Ecotype', 'Group']]


def run(cmd):
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- metadata
meta = add_group(pd.read_csv(f'{BASE}/results/phenotype/rice300_phenotype_metadata.csv'))
qc = pd.read_csv(f'{BASE}/results/qc/bam_qc_with_batch.csv')[['DB_ID', 'Depth', 'Batch']]

# ---------------------------------------------------------------- SV records + genotypes
samples = run(['bcftools', 'query', '-l', SV]).split()
fmt = '%CHROM\t%POS\t%INFO/END\t%INFO/SVTYPE\t%INFO/SVSIZE\t%FILTER\t%INFO/MAF\t%INFO/NSUPP_MANTA\t%INFO/NSUPP_DELLY[\t%GT]\n'
txt = run(['bcftools', 'query', '-f', fmt, SV])
rows, dos = [], []
gmap = {'0/0': 0, '0|0': 0, '0/1': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
for line in txt.splitlines():
    f = line.split('\t')
    rows.append(f[:9])
    dos.append([gmap.get(g, np.nan) for g in f[9:]])
sites = pd.DataFrame(rows, columns=['chrom', 'pos', 'end', 'type', 'size', 'filter', 'maf', 'nsupp_manta', 'nsupp_delly'])
sites['pos'] = sites.pos.astype(int)
sites['end'] = pd.to_numeric(sites.end, errors='coerce').fillna(sites.pos).astype(int)
sites['size'] = pd.to_numeric(sites['size'], errors='coerce')
sites['maf'] = sites.maf.astype(float)
m = pd.to_numeric(sites.nsupp_manta, errors='coerce').fillna(0)
d = pd.to_numeric(sites.nsupp_delly, errors='coerce').fillna(0)
sites['callers'] = np.select([(m > 0) & (d > 0), m > 0], ['both', 'Manta only'], 'DELLY only')
G = np.array(dos, dtype=float)                       # records x samples
log(f'SV records {len(sites)}, samples {len(samples)}')

# genic class: gene body / within 2 kb of a gene / intergenic (IRGSP-1.0 Ensembl Plants r63 genes)
genes = defaultdict(list)
for i in range(1, 13):
    with gzip.open(f'{BASE}/ref/Oryza_sativa.IRGSP-1.0.63.chromosome.{i}.gff3.gz', 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t')
            if len(f) > 8 and f[2] == 'gene':
                genes[f'chr{i:02d}'].append((int(f[3]), int(f[4])))
gidx = {}
for c, lst in genes.items():
    lst.sort()
    starts = [s for s, _ in lst]
    maxend = np.maximum.accumulate([e for _, e in lst])
    gidx[c] = (starts, maxend)


def overlaps(c, a, b):
    """any gene interval overlapping [a, b]"""
    starts, maxend = gidx[c]
    k = bisect.bisect_right(starts, b)              # genes starting <= b
    return k > 0 and maxend[k - 1] >= a


sites['genic'] = [
    'gene body' if overlaps(c, a, b) else ('within 2 kb' if overlaps(c, a - 2000, b + 2000) else 'intergenic')
    for c, a, b in zip(sites.chrom, sites.pos, np.maximum(sites.end, sites.pos + 1))
]
sites.drop(columns=['nsupp_manta', 'nsupp_delly']).assign(nsupp_manta=m.astype(int), nsupp_delly=d.astype(int)) \
    .to_csv(f'{OUT}/sv_sites.tsv.gz', sep='\t', index=False)

passm = (sites['filter'] == 'PASS').values
Gp = G[passm]
sp = sites[passm].reset_index(drop=True)

# ---------------------------------------------------------------- per-sample carrier counts
carrier = Gp >= 1
per = pd.DataFrame({'DB_ID': samples, 'sv_carried': carrier.sum(0), 'sv_homalt': (Gp == 2).sum(0),
                    'sv_het': (Gp == 1).sum(0), 'sv_missing': np.isnan(Gp).sum(0)})
for t in ['DEL', 'INS', 'DUP']:
    per[f'{t}_carried'] = carrier[(sp.type == t).values].sum(0)
per = per.merge(qc, on='DB_ID', how='left').merge(meta, on='DB_ID', how='left')
per.to_csv(f'{OUT}/sv_per_sample.csv', index=False)
log('per-sample: depth missing for', per.Depth.isna().sum(), '; group missing for', per.Group.isna().sum())

# ---------------------------------------------------------------- SV PCA vs SNP PCA
sel = (sp.maf >= 0.05).values
X = Gp[sel]
p = np.nanmean(X, axis=1) / 2
X = np.where(np.isnan(X), (2 * p)[:, None], X)
Z = (X - 2 * p[:, None]) / np.sqrt(2 * p * (1 - p))[:, None]
U, S, Vt = np.linalg.svd(Z.T - Z.T.mean(0), full_matrices=False)
ev = S ** 2 / (S ** 2).sum()
pcs = pd.DataFrame(U[:, :5] * S[:5], columns=[f'PC{i}' for i in range(1, 6)])
pcs.insert(0, 'DB_ID', samples)
snp = pd.read_csv(f'{BASE}/results/pca/rice300_pca.eigenvec', sep='\t').rename(columns={'#IID': 'DB_ID'})
snp_val = pd.read_csv(f'{BASE}/results/pca/rice300_pca.eigenval', header=None)[0].values
both = pcs.merge(snp, on='DB_ID', suffixes=('_sv', '_snp'))
for k in (1, 2):                                      # PCA signs are arbitrary: align SV PCs to the SNP PCs
    if np.corrcoef(both[f'PC{k}_sv'], both[f'PC{k}_snp'])[0, 1] < 0:
        pcs[f'PC{k}'] *= -1
        both[f'PC{k}_sv'] *= -1
pcs.merge(meta, on='DB_ID').to_csv(f'{OUT}/sv_pca_eigenvec.csv', index=False)
_, _, disp = procrustes(both[['PC1_snp', 'PC2_snp']].values, both[['PC1_sv', 'PC2_sv']].values)
summ = pd.DataFrame([
    ('sv_sites_used', int(sel.sum()), 'PASS SVs with MAF >= 0.05'),
    ('sv_PC1_var_pct', round(ev[0] * 100, 2), ''), ('sv_PC2_var_pct', round(ev[1] * 100, 2), ''),
    ('snp_PC1_var_pct_of_top10', round(snp_val[0] / snp_val.sum() * 100, 2), 'eigenval file holds top 10 only'),
    ('procrustes_r_PC1_PC2', round(float(np.sqrt(1 - disp)), 4), 'sqrt(1 - Procrustes disparity), SNP vs SV PC1-PC2'),
    ('pearson_PC1', round(float(np.corrcoef(both.PC1_sv, both.PC1_snp)[0, 1]), 4), ''),
    ('pearson_PC2', round(float(np.corrcoef(both.PC2_sv, both.PC2_snp)[0, 1]), 4), ''),
], columns=['metric', 'value', 'note'])
summ.to_csv(f'{OUT}/sv_pca_summary.tsv', sep='\t', index=False)
log(summ.to_string(index=False))

# ---------------------------------------------------------------- 1-Mb density: SNP, indel (PASS), SV (PASS)
def bin_counts(vcf, extra):
    t = run(['bcftools', 'query', *extra, '-f', '%CHROM\t%POS\n', vcf])
    df = pd.read_csv(io.StringIO(t), sep='\t', header=None, names=['chrom', 'pos'])
    return df.assign(bin=df.pos // 1_000_000).groupby(['chrom', 'bin']).size()


log('density: SNP ...')
dens = pd.concat({'snp': bin_counts(SNP, []), 'indel': bin_counts(INDEL, ['-f', 'PASS']),
                  'sv': sp.assign(bin=sp.pos // 1_000_000).groupby(['chrom', 'bin']).size()}, axis=1).fillna(0).astype(int)
dens.reset_index().to_csv(f'{OUT}/density_1mb.csv', index=False)

# ---------------------------------------------------------------- SD1 locus: depth by sd1-deletion genotype
k = sites.index[(sites.chrom == SD1['chrom']) & (sites.pos == SD1['pos'])][0]
gt = pd.Series(G[k], index=samples)
reg = f"{SD1['chrom']}:{SD1['start']}-{SD1['end']}"
os.makedirs(f'{OUT}/work', exist_ok=True)
lst = f'{OUT}/work/sd1_crams.txt'
with open(lst, 'w') as fh:
    fh.write('\n'.join(CRAM.format(s) for s in samples) + '\n')
log('sd1 depth over 300 CRAMs ...')
t = run(['samtools', 'depth', '-a', '-Q', '20', '-r', reg, '--reference', REF, '-f', lst])
dep = pd.read_csv(io.StringIO(t), sep='\t', header=None)
pos = dep[1].values
D = dep.iloc[:, 2:].values.astype(float)
dstart, dend = SD1['pos'] + 1, SD1['pos'] + int(sites.loc[k, 'size'])
flank = (pos < SD1['exons'][0][0]) | (pos > SD1['exons'][2][0])          # outside exon1 start .. exon3 start
rel = D / np.maximum(D[flank].mean(0), 1e-9)
bins = (pos - SD1['start']) // 25
out = []
for g, lab in [(2, '1/1'), (1, '0/1'), (0, '0/0')]:
    cols = (gt.values == g)
    if cols.sum() == 0:
        continue
    r = pd.DataFrame({'bin': bins, 'rel': rel[:, cols].mean(1)}).groupby('bin').rel.mean()
    out.append(pd.DataFrame({'genotype': lab, 'n': int(cols.sum()), 'pos': SD1['start'] + r.index * 25 + 12, 'rel_depth': r.values}))
pd.concat(out).assign(del_start=dstart, del_end=dend).to_csv(f'{OUT}/sd1_depth.csv', index=False)
gg = pd.DataFrame({'DB_ID': samples, 'gt': gt.map({0: '0/0', 1: '0/1', 2: '1/1'}).fillna('./.').values}).merge(meta, on='DB_ID')
gg.groupby(['Ecotype', 'gt']).size().unstack(fill_value=0).to_csv(f'{OUT}/sd1_genotype_by_group.csv')
log(gg.groupby(['Ecotype', 'gt']).size().unstack(fill_value=0).to_string())

# ---------------------------------------------------------------- console summary
log('PASS by type:', dict(Counter(sp.type)))
log('callers (PASS):', sp.groupby(['type', 'callers']).size().to_dict())
log('genic (PASS):', sp.genic.value_counts(normalize=True).round(3).to_dict())
