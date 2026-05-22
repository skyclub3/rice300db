#!/bin/bash
# 00_variant_calling.sh — FASTQ → multi-sample VCF (documented workflow)
#
# This script documents the GPU-accelerated variant-calling pipeline used to
# produce the K-Rice 300 DB bi-allelic SNP set, exactly as described in the
# manuscript Methods. The production run was executed per sample / per interval
# on NVIDIA RTX A5000 GPUs; the commands below show the canonical invocation for
# a single sample and the joint-genotyping / filtering steps. Adjust paths,
# sample lists, and interval definitions to your environment before running.
# Requires NVIDIA Parabricks v4.5.1, GATK v4.6.2, bcftools v1.22, VCFtools v0.1.17.
set -euo pipefail

REF="IRGSP-1.0.fasta"                 # Nipponbare IRGSP-1.0 reference genome
KNOWN_SITES="ensembl_plants_r114.vcf.gz"   # Oryza sativa Japonica, Ensembl Plants release 114
SAMPLE="DB-001"                       # one of DB-001 .. DB-300
THREADS=12

# ── Step 1: Alignment + preprocessing (pbrun fq2bam) ────────────────────────
# BWA-MEM alignment, coordinate sort, duplicate marking, mate-info correction,
# and base-quality score recalibration (BQSR) in one GPU step.
pbrun fq2bam \
    --ref "${REF}" \
    --in-fq "${SAMPLE}_R1.fastq.gz" "${SAMPLE}_R2.fastq.gz" \
    --knownSites "${KNOWN_SITES}" \
    --out-bam "${SAMPLE}.bam" \
    --out-recal-file "${SAMPLE}.bqsr.txt"

# ── Step 2: Per-sample variant calling (pbrun haplotypecaller, GVCF) ────────
pbrun haplotypecaller \
    --ref "${REF}" \
    --in-bam "${SAMPLE}.bam" \
    --in-recal-file "${SAMPLE}.bqsr.txt" \
    --gvcf \
    --out-variants "${SAMPLE}.g.vcf.gz"

# ── Step 3: Joint genotyping over 42 non-overlapping 10 Mb intervals ────────
# GenomicsDBImport (batch size 50) + GenotypeGVCFs (GATK v4.6.2), per interval.
# `intervals.list` defines the 42 windows covering the 12 rice chromosomes;
# `gvcf.sample_map` maps each DB-XXX sample to its g.vcf.gz path.
for INTERVAL in $(cat intervals.list); do
    gatk GenomicsDBImport \
        --sample-name-map gvcf.sample_map \
        --genomicsdb-workspace-path "gdb_${INTERVAL}" \
        --batch-size 50 \
        --intervals "${INTERVAL}"

    gatk GenotypeGVCFs \
        --reference "${REF}" \
        --variant "gendb://gdb_${INTERVAL}" \
        --output "rice300.${INTERVAL}.vcf.gz"
done

# Concatenate interval-level VCFs into a single multi-sample VCF.
bcftools concat -Oz -o rice300.merged.vcf.gz rice300.*.vcf.gz   # 12,170,247 raw variants

# ── Step 4: Hard filtering (GATK VariantFiltration + SelectVariants) ────────
gatk VariantFiltration \
    --reference "${REF}" \
    --variant rice300.merged.vcf.gz \
    --filter-expression "QD < 5.0"            --filter-name "QD5" \
    --filter-expression "FS > 50.0"           --filter-name "FS50" \
    --filter-expression "SOR > 3.0"           --filter-name "SOR3" \
    --filter-expression "MQ < 50.0"           --filter-name "MQ50" \
    --filter-expression "MQRankSum < -12.5"   --filter-name "MQRankSum-12.5" \
    --filter-expression "ReadPosRankSum < -1.0 || ReadPosRankSum > 3.5" \
                                              --filter-name "ReadPosRankSum" \
    --output rice300.flagged.vcf.gz

gatk SelectVariants \
    --reference "${REF}" \
    --variant rice300.flagged.vcf.gz \
    --exclude-filtered \
    --output rice300.filtered.vcf.gz          # 5,898,227 PASS variants

# ── Step 5: Bi-allelic SNP extraction + population-level filtering ──────────
bcftools view -m2 -M2 -v snps -Oz \
    -o rice300.BISNP.vcf.gz rice300.filtered.vcf.gz   # 4,758,048 bi-allelic SNPs

vcftools \
    --gzvcf rice300.BISNP.vcf.gz \
    --max-missing 0.9 \
    --maf 0.05 \
    --recode --stdout | bgzip -c > rice300.IRGSP.renamed.vcf.gz   # 2,435,522 SNPs

echo "=== Done: rice300.IRGSP.renamed.vcf.gz (2,435,522 bi-allelic SNPs) ==="
