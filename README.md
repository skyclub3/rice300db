# Korean Rice 300 (KR300) panel

Analysis scripts accompanying the *Scientific Data* data descriptor for the
**Korean Rice 300 (KR300) panel**: whole-genome resequencing of 300 Korean elite rice
(*Oryza sativa*) accessions — 263 temperate *japonica* + 37 Tongil-type —
yielding **2,435,522 high-confidence bi-allelic SNPs** aligned to the Nipponbare
IRGSP-1.0 reference genome.

These scripts reproduce the data-processing and technical-validation analyses
reported in the manuscript: variant calling and filtering, population-structure
analysis (PCA / ADMIXTURE), phylogeny, LD decay, nucleotide diversity and *F*ST,
and the blast-disease GWAS concordance analysis used as biological validation.

Steps 9–12 add the **structural-variant (SV) call set** of the same 300 accessions:
22,957 SVs ≥ 50 bp (16,052 `PASS`, 6,905 flagged `HetExcess`), discovered with Manta
and DELLY and re-genotyped across the panel with GraphTyper.

## Data availability

| Resource | Accession |
| --- | --- |
| Multi-sample VCF (IRGSP-1.0) | EVA **PRJEB113265** — <https://www.ebi.ac.uk/eva/?eva-study=PRJEB113265> |
| Raw sequencing reads (FASTQ) | NCBI BioProject **PRJNA1473512** (SRA, released on publication) |
| Blast phenotype | Lee *et al.* 2024, *Front. Plant Sci.* **15**:1412614 |

## Pipeline

Scripts run **individually** (no build system); the numbering reflects the order
of analysis.

| Step | Script | Purpose | Key tool | Main output |
| --- | --- | --- | --- | --- |
| 0 | `00_variant_calling.sh` | FASTQ → filtered multi-sample VCF (documented workflow) | Parabricks, GATK, bcftools, VCFtools | `rice300.IRGSP.renamed.vcf.gz` |
| 1 | `01_preprocess_phenotype.py` | Tidy phenotype tables + environment-adjusted means | pandas | `results/phenotype/` |
| 2 | `02_pca_admixture.sh` | LD pruning → PCA (10 PCs) → ADMIXTURE (*K*=2–5) | PLINK2, ADMIXTURE | eigenvectors, `*.Q` |
| 3 | `03_phylo_tree.sh` | IBS distance → neighbor-joining tree | SNPRelate, ape | `rice300_nj.nwk` |
| 4 | `04_ld_decay.sh` | LD decay per subpopulation (50k-SNP subsample) | PLINK2, PopLDdecay | `*.stat.gz` |
| 5 | `05_diversity_fst.sh` | Nucleotide diversity (π, 100 kb) + pairwise *F*ST | VCFtools, PLINK2 | `pi_*.windowed.pi`, `fst_*.summary` |
| 6 | `06_gwas_blast_farmcpu.R` | Blast GWAS, FarmCPU, full 2.44M SNPs, 5 traits | GAPIT3 / FarmCPU | `results/gwas_validation_blast_full/` |
| 7 | `07_blast_concordance.py` | GWAS peaks ↔ cloned blast R-genes (±200 kb) | pandas | `concordance_summary.csv` |
| 8 | `08_generate_supplementary_tables.py` | Compile Supplementary Tables S1–S15 | pandas | `Supplementary_Tables.xlsx` |
| 9 | `09_sv_calling.sh` (+ `09b_svimmer_sites.py`) | FASTQ → CRAM → per-accession SV discovery → merged sites → joint genotyping (documented workflow) | Parabricks, Manta, DELLY, svimmer, GraphTyper | `rice300.IRGSP.SV.graphtyper.aggregated.vcf.gz` |
| 10 | `10_sv_filter.sh` (+ `10b_sv_annot.py`) | Site filter: GraphTyper PASS, missing < 10%, MAF ≥ 0.01; `HetExcess` soft flag; caller-support counts | bcftools | `rice300.IRGSP.SV.MISS10.MAF1.vcf.gz`, `sv_funnel.tsv` |
| 11 | `11_sv_stats.py` | Tables behind the SV figures: per-site and per-accession summaries, SV PCA vs SNP PCA, 1-Mb density, *SD1* depth profile | pandas, bcftools, samtools | `results/sv/` |
| 12 | `12_fig_sv.py` | SV figures (main and supplementary) | matplotlib | `figures/Fig_SV.*`, `figures/Fig_S_SV.*` |

`00_variant_calling.sh` documents the GPU pipeline (Methods); it is not a
turnkey script — it requires GPUs, the raw FASTQ files, and environment-specific
paths. The same holds for `09_sv_calling.sh`. Steps 10–12 run as they are once the
two step-9 outputs are in `results/sv/input/`.

## Software environment

All tools run in a single conda environment (see `environment.yml`). Versions
match the manuscript Methods:

| Tool | Version | Used in |
| --- | --- | --- |
| NVIDIA Parabricks | 4.5.1 | step 0 (fq2bam, haplotypecaller) |
| GATK | 4.6.2 | step 0 (GenomicsDBImport, GenotypeGVCFs, VariantFiltration) |
| bcftools | 1.22 | step 0 |
| VCFtools | 0.1.17 | steps 0, 5 |
| PLINK | 2.0 | steps 2, 4, 5 |
| ADMIXTURE | 1.3.0 | step 2 |
| PopLDdecay | 3.42 | step 4 |
| R | 4.5.2 | steps 3, 6 |
| R packages | GAPIT3, SNPRelate, ape, gdsfmt, data.table | steps 3, 6 |
| Python | ≥ 3.9 | steps 1, 7, 8, 10–12 (pandas, numpy; scipy and matplotlib for 11–12) |
| NVIDIA Parabricks | 4.7.1 | step 9 (fq2bam re-alignment to CRAM) |
| Manta | 1.6.0 | step 9 |
| DELLY | 2.8.1 | step 9 |
| svimmer | commit 2af9ccf | step 9 |
| GraphTyper | 2.7.7 | step 9 |
| samtools | 1.23.1 | steps 9, 11 |

```bash
conda env create -f environment.yml
conda activate krice300

# Point RICE_ROOT at the directory holding the deposited VCF, phenotype
# tables, and the results/ output tree:
export RICE_ROOT=/path/to/krice300_data

# then, e.g.:
python  scripts/01_preprocess_phenotype.py
bash    scripts/02_pca_admixture.sh
Rscript scripts/06_gwas_blast_farmcpu.R
```

## Notes for reviewers

- **`RICE_ROOT`.** All scripts read inputs and write outputs relative to the
  `RICE_ROOT` environment variable (the directory holding `rice300.IRGSP.renamed.vcf.gz`,
  `rice300_meta.xlsx`, and the `results/` tree). Set it once per shell session;
  the shell scripts abort with a clear message if it is unset.
- **Intermediate outputs** (`results/`) are produced by the scripts and are not
  redistributed; each step regenerates its own inputs from the deposited VCF and
  the published phenotype tables.
- **GWAS output choice.** GAPIT3 emits two FarmCPU result variants per trait,
  `(Kansas)` and `(NYC)`. Use **`(NYC)`** — `07_blast_concordance.py` reads it and
  the script header explains why (`(Kansas)` masks the pseudo-QTN peaks of interest).

- **SV inputs (steps 10–12).** `10_sv_filter.sh` expects the two step-9 outputs in
  `results/sv/input/`. `11_sv_stats.py` additionally reads the indel VCF, the
  reference FASTA and Ensembl Plants r63 GFF3 files in `ref/`, a per-accession
  depth table (`results/qc/bam_qc_with_batch.csv`), and the step-9 CRAMs
  (`CRAM_DIR`, default `RICE_ROOT/cram`) for the *SD1* depth profile.
- **`HetExcess` is a flag, not a removal.** SV sites with more heterozygous calls
  than expected for an inbred panel (HOBS > 0.30 × HEXP) stay in the VCF with
  `FILTER=HetExcess`; the SV figures use `FILTER=PASS` records only.

## License

This code is released under the **Creative Commons Attribution 4.0 International
(CC BY 4.0)** license. See [`LICENSE`](LICENSE). When reusing, please cite the
Korean Rice 300 (KR300) data descriptor (citation to be added on publication).
