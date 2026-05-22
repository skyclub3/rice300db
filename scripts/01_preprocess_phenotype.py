#!/usr/bin/env python3
"""
01_preprocess_phenotype.py
Rice 300 DB phenotype data preprocessing.

Input:  rice300_meta.xlsx — 300 varieties × 12 environments (4 years × 3 locations × 2 cultivation types)
Output: results/phenotype/
  - rice300_phenotype_long.csv      : tidy long-format (3,600 rows)
  - rice300_phenotype_blup.csv      : per-variety BLUP/adjusted means for GWAS
  - rice300_phenotype_summary.csv   : per-variety summary statistics
  - rice300_phenotype_metadata.csv  : variety metadata (name, ecotype, earliness, cross, breeding year)
  - rice300_environment_summary.csv : per-environment summary
  - rice300_gwas_phenotype.txt      : GAPIT-compatible phenotype file
"""

import os
import pandas as pd
import numpy as np
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

# RICE_ROOT: directory holding rice300_meta.xlsx and the results/ output tree.
ROOT = Path(os.environ.get('RICE_ROOT', Path(__file__).resolve().parent.parent))
OUTPUT = ROOT / 'results' / 'phenotype'
OUTPUT.mkdir(parents=True, exist_ok=True)

# Mapping tables: Korean → English
ECOTYPE_MAP = {'자포니카': 'Japonica', '통일형': 'Tongil-type'}
EARLINESS_MAP = {'조생': 'Early_maturing', '중생': 'Medi_maturing', '중만생': 'Medi-late_maturing'}
LOCATION_MAP = {'수원': 'Suwon', '전주': 'Jeonju', '밀양': 'Mirayang'}
CULTTYPE_MAP = {'보통기': 'Normal-season', '조기': 'Early-season'}


def load_raw():
    """Load and clean raw phenotype data from rice300_meta.xlsx."""
    df = pd.read_excel(ROOT / 'rice300_meta.xlsx', header=1)

    # Rename columns: Korean → English
    df = df.rename(columns={
        '영문명': 'Name_KR',       # Excel header mislabeled: 영문명 contains Korean names
        '한글명': 'Name_EN',       # Excel header mislabeled: 한글명 contains English names
        '생검자원명': 'Accession',
        '교배조합': 'Cross',
        '육성년도': 'BreedingYear',
        '생태형': 'Ecotype_KR',
        '조만생': 'Earliness_KR',
        '시험년도': 'Year',
        '시험년차': 'TestDuration',
        '시험기관': 'Institute',
        '시험지역': 'Location_KR',
        '재배유형': 'CultType_KR',
        '파종일': 'SowingDate',
        '출수일수(파종-출수기)': 'DTH',
        '수장': 'PL',
        '간장': 'CL',
        '수수': 'NPP',
        '수당립수': 'NGP',
    })

    # Map Korean categories to English
    df['Ecotype'] = df['Ecotype_KR'].map(ECOTYPE_MAP)
    df['Earliness'] = df['Earliness_KR'].map(EARLINESS_MAP)
    df['Location'] = df['Location_KR'].map(LOCATION_MAP)
    df['Cultivation_type'] = df['CultType_KR'].map(CULTTYPE_MAP)

    # Strip whitespace from Name columns
    df['Name_EN'] = df['Name_EN'].astype(str).str.strip()
    df['Name_KR'] = df['Name_KR'].astype(str).str.strip()

    # Convert numeric columns (handle '-' as missing)
    for col in ['DTH', 'PL', 'CL', 'NPP', 'NGP']:
        df[col] = pd.to_numeric(df[col], errors='coerce')

    # Standardize DB ID format: DB0001 -> DB-001
    df['DB_ID'] = df['ID'].apply(lambda x: f"DB-{int(x.replace('DB', '')):03d}")

    # Create environment ID
    df['ENV'] = (df['Year'].astype(str) + '_' +
                 df['Location'] + '_' +
                 df['Cultivation_type'])

    return df


def extract_metadata(df):
    """Extract per-variety metadata (constant across environments)."""
    meta_cols = ['DB_ID', 'ID', 'Name_EN', 'Name_KR', 'Accession', 'Cross',
                 'BreedingYear', 'Ecotype', 'Earliness']
    meta = df.drop_duplicates('DB_ID')[meta_cols].copy()
    meta = meta.sort_values('DB_ID').reset_index(drop=True)

    # Use ADMIXTURE-based ecotype (more reliable than phenotype label)
    admix_fam = ROOT / 'results' / 'admixture' / 'rice300_ldpruned.fam'
    admix_q = ROOT / 'results' / 'admixture' / 'rice300_ldpruned.2.Q'
    if admix_fam.exists() and admix_q.exists():
        fam = pd.read_csv(admix_fam, sep=r'\s+', header=None, usecols=[1],
                          names=['DB_ID'])
        q = pd.read_csv(admix_q, sep=r'\s+', header=None, names=['Q1', 'Q2'])
        fam['Ecotype_ADMIXTURE'] = ['Japonica' if v > 0.5 else 'Tongil'
                                    for v in q['Q1']]
        fam['Q_japonica'] = q['Q1'].values
        meta = meta.merge(fam[['DB_ID', 'Ecotype_ADMIXTURE', 'Q_japonica']],
                          on='DB_ID', how='left')

    # Earliness mode across environments
    earliness_mode = (df.groupby('DB_ID')['Earliness']
                      .agg(lambda x: x.mode().iloc[0])
                      .reset_index()
                      .rename(columns={'Earliness': 'Earliness_mode'}))
    meta = meta.merge(earliness_mode, on='DB_ID', how='left')

    # 4-group classification: ADMIXTURE ecotype + maturity
    def assign_group4(row):
        if row.get('Ecotype_ADMIXTURE') == 'Tongil':
            return 'Tongil'
        mat = row.get('Earliness_mode', '')
        if mat == 'Early_maturing':
            return 'Japonica_Early'
        elif mat == 'Medi_maturing':
            return 'Japonica_Medium'
        else:
            return 'Japonica_MedLate'

    meta['Group4'] = meta.apply(assign_group4, axis=1)

    return meta


def calculate_blup(df):
    """
    Calculate environment-adjusted variety means (pseudo-BLUP).

    Model: DTH_ij = mu + G_i + E_j + epsilon_ij
    Adjusted mean = grand_mean + mean_of_residuals
    """
    dth = df.dropna(subset=['DTH']).copy()

    grand_mean = dth['DTH'].mean()
    env_means = dth.groupby('ENV')['DTH'].mean()

    dth['residual'] = dth.apply(lambda r: r['DTH'] - env_means[r['ENV']], axis=1)

    blup = dth.groupby('DB_ID').agg(
        DTH_raw_mean=('DTH', 'mean'),
        DTH_raw_std=('DTH', 'std'),
        DTH_raw_min=('DTH', 'min'),
        DTH_raw_max=('DTH', 'max'),
        residual_mean=('residual', 'mean'),
        n_obs=('DTH', 'count'),
    ).reset_index()

    blup['DTH_adj'] = grand_mean + blup['residual_mean']

    # Per-trait adjusted means
    for trait in ['PL', 'CL', 'NPP', 'NGP']:
        trait_data = df.dropna(subset=[trait]).copy()
        if len(trait_data) < 100:
            continue
        trait_grand = trait_data[trait].mean()
        trait_env = trait_data.groupby('ENV')[trait].mean()
        trait_data['resid'] = trait_data.apply(
            lambda r: r[trait] - trait_env.get(r['ENV'], trait_grand), axis=1)
        trait_blup = trait_data.groupby('DB_ID')['resid'].mean().reset_index()
        trait_blup.columns = ['DB_ID', f'{trait}_resid']
        trait_blup[f'{trait}_adj'] = trait_grand + trait_blup[f'{trait}_resid']
        blup = blup.merge(trait_blup[['DB_ID', f'{trait}_adj']], on='DB_ID',
                          how='left')

    blup = blup.sort_values('DB_ID').reset_index(drop=True)
    return blup


def environment_summary(df):
    """Summarize each environment."""
    dth = df.dropna(subset=['DTH'])
    env_sum = dth.groupby(['Year', 'Location', 'Cultivation_type', 'ENV']).agg(
        n_samples=('DTH', 'count'),
        DTH_mean=('DTH', 'mean'),
        DTH_std=('DTH', 'std'),
        DTH_min=('DTH', 'min'),
        DTH_max=('DTH', 'max'),
    ).reset_index()
    env_sum = env_sum.sort_values('ENV').reset_index(drop=True)
    return env_sum


def make_gwas_phenotype(blup, meta):
    """Create GAPIT-compatible phenotype file."""
    gwas = blup[['DB_ID', 'DTH_adj']].copy()
    gwas = gwas.rename(columns={'DB_ID': 'Taxa'})

    meta_sub = meta[['DB_ID', 'Earliness_mode']].copy()
    maturity_map = {'Early_maturing': 1, 'Medi_maturing': 2,
                    'Medi-late_maturing': 3}
    meta_sub['Maturity_Group'] = meta_sub['Earliness_mode'].map(maturity_map)
    gwas = gwas.merge(meta_sub[['DB_ID', 'Maturity_Group']],
                      left_on='Taxa', right_on='DB_ID', how='left')
    gwas = gwas.drop(columns='DB_ID')

    return gwas


def main():
    print('Loading raw phenotype data from rice300_meta.xlsx...')
    df = load_raw()
    print(f'  {len(df)} observations, {df["DB_ID"].nunique()} varieties, '
          f'{df["ENV"].nunique()} environments')

    # 1. Save long format
    long_cols = ['DB_ID', 'Name_EN', 'Name_KR', 'Year', 'Location',
                 'Cultivation_type', 'ENV', 'Ecotype', 'Earliness',
                 'DTH', 'PL', 'CL', 'NPP', 'NGP']
    df[long_cols].to_csv(OUTPUT / 'rice300_phenotype_long.csv', index=False)
    print('  Saved: rice300_phenotype_long.csv')

    # 2. Metadata
    meta = extract_metadata(df)
    meta.to_csv(OUTPUT / 'rice300_phenotype_metadata.csv', index=False)
    print(f'  Saved: rice300_phenotype_metadata.csv ({len(meta)} varieties)')

    # 3. BLUP / adjusted means
    blup = calculate_blup(df)
    blup.to_csv(OUTPUT / 'rice300_phenotype_blup.csv', index=False)
    print(f'  Saved: rice300_phenotype_blup.csv')
    print(f'  DTH adjusted: mean={blup["DTH_adj"].mean():.1f}, '
          f'std={blup["DTH_adj"].std():.1f}, '
          f'range={blup["DTH_adj"].min():.1f}-{blup["DTH_adj"].max():.1f}')

    # 4. Per-variety summary
    summary = meta.merge(blup, on='DB_ID', how='left')
    summary.to_csv(OUTPUT / 'rice300_phenotype_summary.csv', index=False)
    print(f'  Saved: rice300_phenotype_summary.csv')

    # 5. Environment summary
    env_sum = environment_summary(df)
    env_sum.to_csv(OUTPUT / 'rice300_environment_summary.csv', index=False)
    print(f'  Saved: rice300_environment_summary.csv')

    # 6. GWAS phenotype
    gwas = make_gwas_phenotype(blup, meta)
    gwas.to_csv(OUTPUT / 'rice300_gwas_phenotype.txt', sep='\t', index=False)
    print(f'  Saved: rice300_gwas_phenotype.txt')

    # Print summary
    merged = blup.merge(meta[['DB_ID', 'Earliness_mode', 'Ecotype_ADMIXTURE']],
                        on='DB_ID', how='left')
    print('\n=== DTH adjusted by maturity group ===')
    for g in ['Early_maturing', 'Medi_maturing', 'Medi-late_maturing']:
        sub = merged[merged['Earliness_mode'] == g]['DTH_adj']
        print(f'  {g:25s}: n={len(sub):3d}, mean={sub.mean():.1f}, '
              f'std={sub.std():.1f}, range={sub.min():.1f}-{sub.max():.1f}')

    print('\n=== DTH adjusted by ecotype ===')
    for g in ['Japonica', 'Tongil']:
        sub = merged[merged['Ecotype_ADMIXTURE'] == g]['DTH_adj']
        print(f'  {g:25s}: n={len(sub):3d}, mean={sub.mean():.1f}, '
              f'std={sub.std():.1f}, range={sub.min():.1f}-{sub.max():.1f}')

    print('\n=== Environment summary ===')
    print(env_sum[['ENV', 'n_samples', 'DTH_mean', 'DTH_std']].to_string(index=False))


if __name__ == '__main__':
    main()
