#!/bin/bash
# 09_sv_calling.sh — FASTQ → genotyped structural-variant sites (documented workflow)
#
# This script documents the structural-variant (SV) calling pipeline of the KR300
# panel, as described in the manuscript Methods: per-accession discovery with two
# callers, merging into one site list, and joint re-genotyping of all 300
# accessions. The production run was executed per accession / per region in
# parallel; the commands below show the canonical invocation for one accession
# and the panel-level merge and genotyping steps. Like 00_variant_calling.sh it
# is not a turnkey script: adjust paths, sample lists and parallelism first.
#
# Requires NVIDIA Parabricks v4.7.1, Manta v1.6.0 (Python 2.7), DELLY v2.8.1,
# svimmer (commit 2af9ccf), GraphTyper v2.7.7, bcftools v1.22, samtools, htslib.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REF="IRGSP-1.0.fasta"                       # Nipponbare IRGSP-1.0 (chr01..chr12), with .fai
KNOWN_SITES="ensembl_plants_r114.vcf.gz"    # same known sites as in 00_variant_calling.sh
SAMPLE="DB-001"                             # one of DB-001 .. DB-300
SAMPLES="samples.txt"                       # the 300 accession IDs, one per line
THREADS=8
MINLEN=50; MAXLEN=100000                    # SV size range kept for merging (bp)

# ── Step 1: Re-alignment to CRAM (pbrun fq2bam) ─────────────────────────────
# Same reference, known sites and options as the SNP pipeline (step 0), with
# Parabricks v4.7.1, an explicit read group per accession, and CRAM output.
pbrun fq2bam \
    --ref "${REF}" \
    --in-fq "${SAMPLE}_R1.fastq.gz" "${SAMPLE}_R2.fastq.gz" \
            "@RG\\tID:${SAMPLE}\\tLB:${SAMPLE}\\tPL:ILLUMINA\\tPU:${SAMPLE}\\tSM:${SAMPLE}" \
    --knownSites "${KNOWN_SITES}" \
    --low-memory --gpusort \
    --out-recal-file "${SAMPLE}.bqsr.txt" \
    --out-duplicate-metrics "${SAMPLE}.dupmetrics.txt" \
    --out-bam "cram/${SAMPLE}.cram"

# ── Step 2: Per-accession SV discovery ──────────────────────────────────────
# Manta: germline single-sample workflow.
configManta.py --bam "cram/${SAMPLE}.cram" --referenceFasta "${REF}" --runDir "manta_run/${SAMPLE}"
python2 "manta_run/${SAMPLE}/runWorkflow.py" -m local -j "${THREADS}"
cp "manta_run/${SAMPLE}/results/variants/diploidSV.vcf.gz" "manta/${SAMPLE}.diploidSV.vcf.gz"

# DELLY: short-read discovery of all SV types (`delly sr`; named `delly call` before v2).
# No exclusion list was used (the reference holds chr01..chr12 only).
delly sr -g "${REF}" -o "delly/${SAMPLE}.bcf" "cram/${SAMPLE}.cram"

# ── Step 3: Per-accession filtering before the merge ────────────────────────
# Manta reports inversions as breakend pairs: convert them to INV records first.
# Then, for both callers, keep FILTER=PASS records that are not breakends, are
# carried by the accession, and are 50 bp – 100 kb long. Manta insertions that
# were not assembled end-to-end have no SVLEN and are kept.
EXPR="FILTER=\"PASS\" && INFO/SVTYPE!=\"BND\" && GT=\"alt\" && (INFO/SVLEN=\".\" || (abs(INFO/SVLEN)>=${MINLEN} && abs(INFO/SVLEN)<=${MAXLEN}))"

python2 "$(dirname "$(command -v configManta.py)")/../libexec/convertInversion.py" \
    "$(command -v samtools)" "${REF}" "manta/${SAMPLE}.diploidSV.vcf.gz" \
    | bcftools view -i "${EXPR}" -Oz -o "prep/manta/${SAMPLE}.vcf.gz"
bcftools view -i "${EXPR}" "delly/${SAMPLE}.bcf" -Oz -o "prep/delly/${SAMPLE}.vcf.gz"
tabix -f -p vcf "prep/manta/${SAMPLE}.vcf.gz"
tabix -f -p vcf "prep/delly/${SAMPLE}.vcf.gz"

# ── Step 4: Merge the 600 call sets into one site list (svimmer) ────────────
# svimmer merges calls of the same type whose breakpoints lie within 200 bp and
# whose sizes differ by at most 100 bp (defaults), and keeps the full record of
# the representative call, including partially assembled insertion sequences.
while read -r S; do
    echo "prep/manta/${S}.vcf.gz"; echo "prep/delly/${S}.vcf.gz"
done < "${SAMPLES}" > merge/input_vcfs.txt

svimmer merge/input_vcfs.txt $(cut -f1 "${REF}.fai") --ids --threads 12 \
    --output merge/svimmer_raw.vcf

# Clean the header/INFO for bcftools and GraphTyper; count, per merged site, the
# Manta and DELLY calls behind it (NSUPP_MANTA, NSUPP_DELLY).
python3 "${HERE}/09b_svimmer_sites.py" merge/svimmer_raw.vcf merge/sites.vcf merge/sites_support.tsv
bcftools sort -Oz -o merge/rice300.svimmer.sites.vcf.gz merge/sites.vcf      # 79,783 merged sites
tabix -f -p vcf merge/rice300.svimmer.sites.vcf.gz

# ── Step 5: Joint re-genotyping of the 300 accessions (GraphTyper) ──────────
# Run per 5-Mb region; each region writes to its own output directory.
while read -r S; do echo "cram/${S}.cram"; done < "${SAMPLES}" > graphtyper/crams.txt
awk -v w=5000000 '{for(s=1; s<=$2; s+=w){e=s+w-1; if(e>$2) e=$2; print $1":"s"-"e}}' \
    "${REF}.fai" > graphtyper/regions.txt

while read -r REGION; do
    graphtyper genotype_sv "${REF}" merge/rice300.svimmer.sites.vcf.gz \
        --sams=graphtyper/crams.txt --region="${REGION}" --threads="${THREADS}" \
        --force_use_input_ref_for_cram_reading \
        --output="graphtyper/chunks/$(echo "${REGION}" | tr ':-' '__')"
done < graphtyper/regions.txt

# ── Step 6: Concatenate; keep the aggregated genotyping model ───────────────
# GraphTyper writes each SV under several models; SVMODEL=AGGREGATED is the one
# intended for downstream use.
while read -r REGION; do
    ls "graphtyper/chunks/$(echo "${REGION}" | tr ':-' '__')"/*/*.vcf.gz
done < graphtyper/regions.txt > graphtyper/concat_list.txt
bcftools concat -f graphtyper/concat_list.txt -Oz -o rice300.IRGSP.SV.graphtyper.all.vcf.gz
bcftools view -i 'INFO/SVMODEL="AGGREGATED"' rice300.IRGSP.SV.graphtyper.all.vcf.gz \
    -Oz -o rice300.IRGSP.SV.graphtyper.aggregated.vcf.gz                     # 78,889 records
tabix -f -p vcf rice300.IRGSP.SV.graphtyper.aggregated.vcf.gz

echo "=== Done: rice300.IRGSP.SV.graphtyper.aggregated.vcf.gz (78,889 records) ==="
echo "Copy it and merge/rice300.svimmer.sites.vcf.gz to \${RICE_ROOT}/results/sv/input/, then run 10_sv_filter.sh"
