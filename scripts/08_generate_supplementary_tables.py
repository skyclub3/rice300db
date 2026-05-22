#!/usr/bin/env python3
"""Generate supplementary tables for the K-Rice 300 DB Scientific Data paper.

Canonical numbering (matches the manuscript Supplementary Information list):

    S1  Sample metadata
    S2  Summary statistics
    S3  Per-sample sequencing / alignment QC (300 accessions)
    S4  Per-sample variant QC
    S5  Per-chromosome SNP distribution
    S6  PCA eigenvalues / variance explained
    S7  ADMIXTURE cross-validation errors (K = 2-5)
    S8  LD decay summary by distance bin
    S9  MAF distribution summary
    S10 Nucleotide diversity (pi) per group  [formerly S12]
    S11 Pairwise Fst (Weir-Cockerham)        [formerly S13]
    S12 Blast GWAS concordance summary (model x trait)        [NEW]
    S13 Blast GWAS Bonferroni-significant peaks, sparse models [NEW]
    S14 Cloned blast resistance gene reference panel (23 loci) [NEW]
    S15 Blast phenotype linkage table (296 accessions)        [NEW]

Heading-date tables (old S10/S11/S14) are intentionally dropped: the heading-date
validation has been ceded to a parallel collaborator manuscript, and blast disease
scores are the primary technical-validation phenotype (manuscript Fig 5).

Output: results/supplementary/Supplementary_Tables.xlsx (sheets S1-S15)
        plus one Table_S{N}_*.csv per table.
"""

import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
# RICE_ROOT: directory holding the results/ output tree.
ROOT = os.environ.get('RICE_ROOT', os.path.join(HERE, '..'))
RESULTS = os.path.join(ROOT, 'results')
OUTPUT = os.path.join(RESULTS, 'supplementary')
os.makedirs(OUTPUT, exist_ok=True)

BONFERRONI_LOG10P = 6.60  # -log10(2.5e-7); effective-independent-tests threshold
R_GENE_WINDOW_KB = 200    # +/- window for concordance with cloned R-genes

# Human-readable trait labels for the five blast phenotypes
TRAIT_LABEL = {
    'Blast_2018': '2018',
    'Blast_2019': '2019',
    'Blast_2023': '2023',
    'Blast_Average': '3-year mean',
    'Blast_BLUP': 'BLUP',
}


# ----------------------------------------------------------------------------
# S1 - Sample metadata
# ----------------------------------------------------------------------------
def table_s1_metadata():
    src = pd.read_csv(os.path.join(RESULTS, 'phenotype', 'rice300_phenotype_metadata.csv'))
    maturity = (src['Earliness'].astype(str)
                .str.replace('_', ' ', regex=False)
                .str.replace(' maturing', '-maturing', regex=False))
    df = pd.DataFrame({
        'Sample ID': src['DB_ID'],
        'Variety name': src['Name_EN'],
        'Ecotype': src['Ecotype'].replace({'Japonica': 'Temperate japonica'}),
        'Maturity class': maturity,
    })
    df = df.sort_values('Sample ID').reset_index(drop=True)
    return df


# ----------------------------------------------------------------------------
# S3 - Per-sample sequencing / alignment QC
# ----------------------------------------------------------------------------
def table_s3_sequencing_qc():
    df = pd.read_csv(os.path.join(RESULTS, 'qc', 'bam_qc_supplementary_table.csv'))
    df = df.rename(columns={
        'DB_ID': 'Sample ID',
        'Sample_ID': 'Library ID',
        'DNA_Sequenced_bp': 'Total bases (bp)',
        'Total_reads': 'Total reads',
        'Mapped_pct': 'Mapped reads (%)',
        'Alignment_Rate_pct': 'Alignment rate (%)',
        'Depth': 'Mean depth (x)',
        'Genome_coverage_pct': 'Genome coverage (%)',
    })
    return df.sort_values('Sample ID').reset_index(drop=True)


# ----------------------------------------------------------------------------
# S4 - Per-sample variant QC
# ----------------------------------------------------------------------------
def table_s4_variant_qc():
    df = pd.read_csv(os.path.join(RESULTS, 'qc', 'rice300_qc_summary.csv'))
    df = df.rename(columns={
        'INDV': 'Sample ID',
        'N_DATA': 'Total SNPs',
        'N_MISS': 'Missing genotypes',
        'F_MISS': 'Missing rate',
        'avgDP': 'Mean depth',
        'nHets': 'Heterozygous',
        'nRefHom': 'Ref homozygous',
        'nNonRefHom': 'Alt homozygous',
    })
    df['Heterozygosity'] = df['Heterozygous'] / (
        df['Heterozygous'] + df['Ref homozygous'] + df['Alt homozygous'])
    cols = ['Sample ID', 'Total SNPs', 'Missing genotypes', 'Missing rate',
            'Mean depth', 'Ref homozygous', 'Heterozygous', 'Alt homozygous',
            'Heterozygosity']
    return df[cols].sort_values('Sample ID').reset_index(drop=True)


# ----------------------------------------------------------------------------
# S5 - Per-chromosome SNP distribution
# ----------------------------------------------------------------------------
def table_s5_chr_distribution():
    rows = []
    with open(os.path.join(RESULTS, 'variant_stats', 'rice300_chr_counts.txt')) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            count, chrom = line.split()
            rows.append({'Chromosome': chrom, 'SNP count': int(count)})
    df = pd.DataFrame(rows)
    df['chr_num'] = df['Chromosome'].str.replace('chr', '', regex=False).astype(int)
    df = df.sort_values('chr_num').drop(columns='chr_num').reset_index(drop=True)
    total = df['SNP count'].sum()
    df['Proportion (%)'] = (df['SNP count'] / total * 100).round(2)
    df = pd.concat([df, pd.DataFrame([{
        'Chromosome': 'Total', 'SNP count': total, 'Proportion (%)': 100.0}])],
        ignore_index=True)
    return df


# ----------------------------------------------------------------------------
# S2 - Summary statistics
# ----------------------------------------------------------------------------
def table_s2_summary(seq_df, var_df):
    stats = [
        ('Number of accessions', 300, ''),
        ('Reference genome', 'IRGSP-1.0', ''),
        ('Total bi-allelic SNPs', '2,435,522', ''),
        ('Ts/Tv ratio', 2.50, ''),
        ('Transitions', '1,740,070', ''),
        ('Transversions', '695,452', ''),
    ]
    depth = seq_df['Mean depth (x)']
    stats.append(('Mean sequencing depth (x)', f'{depth.mean():.2f}',
                  f'{depth.min():.2f}-{depth.max():.2f}'))
    reads = seq_df['Total reads']
    stats.append(('Mean total reads per accession', f'{reads.mean():,.0f}',
                  f'{reads.min():,}-{reads.max():,}'))
    mapped = seq_df['Mapped reads (%)']
    stats.append(('Mean mapping rate (%)', f'{mapped.mean():.2f}',
                  f'{mapped.min():.2f}-{mapped.max():.2f}'))
    cov = seq_df['Genome coverage (%)']
    stats.append(('Mean genome coverage (%)', f'{cov.mean():.2f}',
                  f'{cov.min():.2f}-{cov.max():.2f}'))
    miss = var_df['Missing rate']
    stats.append(('Mean per-accession missing rate', f'{miss.mean():.6f}',
                  f'{miss.min():.6f}-{miss.max():.6f}'))
    het = var_df['Heterozygosity']
    stats.append(('Mean heterozygosity', f'{het.mean():.4f}',
                  f'{het.min():.4f}-{het.max():.4f}'))
    return pd.DataFrame(stats, columns=['Metric', 'Value', 'Range (min-max)'])


# ----------------------------------------------------------------------------
# S6 - PCA eigenvalues / variance explained
# ----------------------------------------------------------------------------
def table_s6_pca():
    with open(os.path.join(RESULTS, 'pca', 'rice300_pca.eigenval')) as f:
        eig = [float(x) for x in f if x.strip()]
    total = sum(eig)
    rows, cum = [], 0.0
    for i, ev in enumerate(eig, 1):
        pct = ev / total * 100
        cum += pct
        rows.append({'PC': f'PC{i}', 'Eigenvalue': round(ev, 4),
                     'Variance explained (%)': round(pct, 2),
                     'Cumulative variance (%)': round(cum, 2)})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# S7 - ADMIXTURE cross-validation errors
# ----------------------------------------------------------------------------
def table_s7_admixture_cv():
    rows = []
    with open(os.path.join(RESULTS, 'admixture', 'cv_errors.txt')) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            k = int(line.split('K=')[1].split(')')[0])
            cv = float(line.split(': ')[1])
            rows.append({'K': k, 'CV error': cv})
    df = pd.DataFrame(rows)
    df['Optimal'] = ''
    best_k = df.loc[df['CV error'].idxmin(), 'K']
    df.loc[df['K'] == best_k, 'Optimal'] = 'Yes (lowest CV error)'
    return df


# ----------------------------------------------------------------------------
# S8 - LD decay summary by distance bin
# ----------------------------------------------------------------------------
def table_s8_ld_decay():
    """Aggregate pairwise r^2 (PLINK2 --r2, LD-thinned set) into distance bins.

    Reads the genome-wide pairwise LD table produced by the LD step. plink2 emits
    only within-window pairs, so distances are intra-chromosomal by construction.
    """
    vcor = os.path.join(RESULTS, 'ld', 'rice300_all_ld.vcor')
    if not os.path.exists(vcor):
        raise FileNotFoundError(
            f'LD pairwise table not found: {vcor}. Run the LD step (04_ld_decay.sh) first.')
    df = pd.read_csv(vcor, sep='\t', usecols=['POS_A', 'POS_B', 'UNPHASED_R2'],
                     dtype={'POS_A': np.int64, 'POS_B': np.int64, 'UNPHASED_R2': np.float32})
    df['DIST'] = (df['POS_B'] - df['POS_A']).abs()
    bins = np.unique(np.concatenate([
        np.arange(0, 50_001, 5_000),
        np.arange(50_000, 200_001, 10_000),
        np.arange(200_000, 1_000_001, 50_000),
    ]))
    df['BIN'] = pd.cut(df['DIST'], bins=bins, include_lowest=True)
    summary = df.groupby('BIN', observed=True)['UNPHASED_R2'].agg(['mean', 'median', 'count'])
    rows = []
    for interval, row in summary.iterrows():
        rows.append({
            'Distance range (bp)': f'{int(interval.left):,}-{int(interval.right):,}',
            'Mean r2': round(float(row['mean']), 4),
            'Median r2': round(float(row['median']), 4),
            'N pairs': int(row['count']),
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# S9 - MAF distribution summary
# ----------------------------------------------------------------------------
def table_s9_maf():
    df = pd.read_csv(os.path.join(RESULTS, 'variant_stats', 'rice300.afreq'), sep='\t')
    freqs = df['ALT_FREQS'].values
    maf = np.where(freqs > 0.5, 1 - freqs, freqs)
    bins = np.arange(0.05, 0.51, 0.05)
    rows = []
    for i in range(len(bins) - 1):
        mask = (maf >= bins[i]) & (maf < bins[i + 1])
        rows.append({'MAF range': f'{bins[i]:.2f}-{bins[i+1]:.2f}',
                     'SNP count': int(mask.sum()),
                     'Proportion (%)': round(mask.sum() / len(maf) * 100, 2)})
    rows.append({'MAF range': 'Total', 'SNP count': len(maf), 'Proportion (%)': 100.0})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# S10 - Nucleotide diversity (pi) per group
# ----------------------------------------------------------------------------
def table_s10_pi():
    groups = [
        ('Japonica (Early)', 'pi_Japonica_Early.windowed.pi', 87),
        ('Japonica (Medium)', 'pi_Japonica_Medium.windowed.pi', 77),
        ('Japonica (Medium-late)', 'pi_Japonica_MedLate.windowed.pi', 99),
        ('Tongil-type', 'pi_Tongil.windowed.pi', 37),
    ]
    rows = []
    for name, fname, n in groups:
        pi = pd.read_csv(os.path.join(RESULTS, 'diversity', fname), sep='\t')['PI']
        rows.append({
            'Population': name, 'n': n,
            'Mean Pi': round(float(pi.mean()), 6),
            'Median Pi': round(float(pi.median()), 6),
            'SD Pi': round(float(pi.std()), 6),
            'Windows': int(pi.shape[0]),
        })
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# S11 - Pairwise Fst (Weir-Cockerham)
# ----------------------------------------------------------------------------
def table_s11_fst():
    rename = {
        'Japonica_Early': 'Japonica (Early)',
        'Japonica_Medium': 'Japonica (Medium)',
        'Japonica_MedLate': 'Japonica (Medium-late)',
        'Tongil': 'Tongil-type',
    }
    df = pd.read_csv(os.path.join(RESULTS, 'diversity', 'fst_4groups.fst.summary'),
                     sep='\t')
    df.columns = ['Population 1', 'Population 2', 'Fst']
    df['Population 1'] = df['Population 1'].map(rename)
    df['Population 2'] = df['Population 2'].map(rename)
    df['Fst'] = df['Fst'].round(4)
    return df.reset_index(drop=True)


# ----------------------------------------------------------------------------
# S12 - Blast GWAS concordance summary (model x trait)
# ----------------------------------------------------------------------------
def table_s12_blast_concordance():
    df = pd.read_csv(os.path.join(RESULTS, 'gwas_validation_blast_full', 'concordance_summary.csv'))
    out = pd.DataFrame({
        'Model': df['model'],
        'Trait': df['trait'].map(TRAIT_LABEL).fillna(df['trait']),
        'SNPs tested': df['n_snp_total'],
        'Bonferroni-significant SNPs': df['n_sig_bonferroni'],
        f'Within +/-{R_GENE_WINDOW_KB} kb of cloned R-gene': df['n_sig_in_R_gene_window'],
        'Top -log10P': df['top_log10P'].round(2),
        'Top SNP (chr)': df['top_chr'],
        'Top SNP position (bp)': df['top_pos'],
        'Nearest cloned locus': df['top_nearest_gene'],
        'Distance to locus (kb)': df['top_dist_kb'].round(2),
    })
    trait_order = pd.Categorical(out['Trait'],
                                 ['2018', '2019', '2023', '3-year mean', 'BLUP'], ordered=True)
    out = out.assign(_t=trait_order).sort_values('_t').drop(columns='_t')
    return out.reset_index(drop=True)


# ----------------------------------------------------------------------------
# S13 - Blast GWAS Bonferroni-significant peaks (sparse models)
# ----------------------------------------------------------------------------
def table_s13_blast_peaks():
    """Bonferroni-significant FarmCPU peaks on the full 2,435,522-SNP set (NYC variant).

    BLINK and MLM are not used: the validation GWAS is reported with the single
    multi-locus model FarmCPU (the main-figure model). See 06g for why the NYC
    GAPIT variant is the valid FarmCPU output.
    """
    df = pd.read_csv(os.path.join(RESULTS, 'gwas_validation_blast_full', 'all_significant_peaks.csv'))
    df = df[df['model'] == 'FarmCPU'].copy()
    df = df[df['log10P'] >= BONFERRONI_LOG10P]
    out = pd.DataFrame({
        'SNP': df['SNP'],
        'Chr': df['Chr'],
        'Position (bp)': df['Pos'],
        'Model': df['model'],
        'Trait': df['trait'].map(TRAIT_LABEL).fillna(df['trait']),
        '-log10P': df['log10P'].round(2),
        'P-value': df['P.value'],
        'MAF': df['MAF'].round(4),
        'Effect': df['Effect'].round(4),
        'Nearest cloned locus': df['nearest_gene'],
        'Distance to locus (kb)': (df['dist_to_gene_bp'] / 1000).round(2),
        f'Within +/-{R_GENE_WINDOW_KB} kb': df['within_window'].map({True: 'Yes', False: 'No'}),
    })
    trait_order = pd.Categorical(out['Trait'],
                                 ['2018', '2019', '2023', '3-year mean', 'BLUP'], ordered=True)
    out = (out.assign(_t=trait_order)
           .sort_values(['_t', '-log10P'], ascending=[True, False])
           .drop(columns='_t'))
    return out.reset_index(drop=True)


# ----------------------------------------------------------------------------
# S14 - Cloned blast resistance gene reference panel
# ----------------------------------------------------------------------------
def table_s14_blast_genes():
    df = pd.read_csv(os.path.join(RESULTS, 'blast_genes_irgsp.tsv'), sep='\t')
    out = pd.DataFrame({
        'Locus': df['gene'],
        'Chr': df['chr'],
        'IRGSP-1.0 position (bp)': df['pos'],
        'MSU locus': df['locus_msu'],
        'Reference': df['reference'],
        'Notes': df['notes'],
    })
    return out.sort_values(['Chr', 'IRGSP-1.0 position (bp)']).reset_index(drop=True)


# ----------------------------------------------------------------------------
# S15 - Blast phenotype linkage table
# ----------------------------------------------------------------------------
def table_s15_blast_phenotype():
    df = pd.read_csv(os.path.join(RESULTS, 'phenotype', 'blast_296.csv'))
    out = pd.DataFrame({
        'Sample ID': df['DB_ID'],
        'Variety name': df['Name'],
        'Blast 2018': df['Blast_2018'],
        'Blast 2019': df['Blast_2019'],
        'Blast 2023': df['Blast_2023'],
        'Blast 3-year mean': df['Blast_Average'].round(3),
        'Blast BLUP': df['Blast_BLUP'].round(3),
    })
    return out.sort_values('Sample ID').reset_index(drop=True)


# ----------------------------------------------------------------------------
# Assembly
# ----------------------------------------------------------------------------
TABLES = [
    ('S1', 'Sample metadata', 'Table_S1_Sample_Metadata.csv'),
    ('S2', 'Summary statistics', 'Table_S2_Summary_Statistics.csv'),
    ('S3', 'Sequencing QC', 'Table_S3_Sequencing_QC.csv'),
    ('S4', 'Variant QC', 'Table_S4_Variant_QC.csv'),
    ('S5', 'Chr distribution', 'Table_S5_Chromosome_Distribution.csv'),
    ('S6', 'PCA variance', 'Table_S6_PCA_Variance.csv'),
    ('S7', 'ADMIXTURE CV', 'Table_S7_ADMIXTURE_CV.csv'),
    ('S8', 'LD decay', 'Table_S8_LD_Decay.csv'),
    ('S9', 'MAF distribution', 'Table_S9_MAF_Distribution.csv'),
    ('S10', 'Diversity (pi)', 'Table_S10_Nucleotide_Diversity.csv'),
    ('S11', 'Pairwise Fst', 'Table_S11_Fst.csv'),
    ('S12', 'Blast concordance', 'Table_S12_Blast_Concordance.csv'),
    ('S13', 'Blast sig peaks', 'Table_S13_Blast_Significant_Peaks.csv'),
    ('S14', 'Blast R-gene panel', 'Table_S14_Blast_Rgene_Panel.csv'),
    ('S15', 'Blast phenotype', 'Table_S15_Blast_Phenotype.csv'),
]


def main():
    print('Building supplementary tables (S1-S15)...')
    seq_df = table_s3_sequencing_qc()
    var_df = table_s4_variant_qc()

    frames = {
        'S1': table_s1_metadata(),
        'S2': table_s2_summary(seq_df, var_df),
        'S3': seq_df,
        'S4': var_df,
        'S5': table_s5_chr_distribution(),
        'S6': table_s6_pca(),
        'S7': table_s7_admixture_cv(),
        'S8': table_s8_ld_decay(),
        'S9': table_s9_maf(),
        'S10': table_s10_pi(),
        'S11': table_s11_fst(),
        'S12': table_s12_blast_concordance(),
        'S13': table_s13_blast_peaks(),
        'S14': table_s14_blast_genes(),
        'S15': table_s15_blast_phenotype(),
    }

    xlsx_path = os.path.join(OUTPUT, 'Supplementary_Tables.xlsx')
    with pd.ExcelWriter(xlsx_path, engine='openpyxl') as writer:
        for num, short, _ in TABLES:
            frames[num].to_excel(writer, sheet_name=f'Table {num} - {short}', index=False)
    print(f'Saved: {xlsx_path}')

    for num, _, fname in TABLES:
        frames[num].to_csv(os.path.join(OUTPUT, fname), index=False)
    print(f'Saved {len(TABLES)} individual CSVs to {OUTPUT}')

    print('\n=== Row counts ===')
    for num, short, _ in TABLES:
        print(f'  {num:>3} {short:<24} {len(frames[num]):>5} rows')


if __name__ == '__main__':
    main()
