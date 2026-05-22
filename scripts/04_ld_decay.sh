#!/bin/bash
# 04_ld_decay.sh — LD decay analysis using PopLDdecay
# Subsamples 50,000 SNPs per subpopulation, runs PopLDdecay
set -euo pipefail

# RICE_ROOT: directory holding the deposited VCF and the results/ output tree.
RICE_ROOT="${RICE_ROOT:?Set RICE_ROOT to your K-Rice 300 DB data directory}"

VCF="${RICE_ROOT}/rice300.IRGSP.renamed.vcf.gz"
LD_DIR="${RICE_ROOT}/results/ld"
DIV_DIR="${RICE_ROOT}/results/diversity"
THREADS=8

mkdir -p "${LD_DIR}"

# Subpopulation sample lists (from diversity directory)
declare -A POPS
POPS[japonica_early]="${DIV_DIR}/Japonica_Early_ids.txt"
POPS[japonica_medium]="${DIV_DIR}/Japonica_Medium_ids.txt"
POPS[japonica_medlate]="${DIV_DIR}/Japonica_MedLate_ids.txt"
POPS[tongil]="${DIV_DIR}/Tongil_ids.txt"

for POP in "${!POPS[@]}"; do
    SAMPLES="${POPS[$POP]}"
    echo "=== ${POP} ($(wc -l < ${SAMPLES}) samples) ==="

    # Step 1: Thin to 50,000 SNPs
    PREFIX="${LD_DIR}/${POP}_v2_thin"
    conda run -n krice300 plink2 \
        --vcf "${VCF}" \
        --keep <(awk '{print 0"\t"$1}' "${SAMPLES}") \
        --thin-count 50000 \
        --make-bed \
        --allow-extra-chr \
        --threads ${THREADS} \
        --out "${PREFIX}"

    # Step 2: BED → VCF for PopLDdecay
    THIN_VCF="${LD_DIR}/${POP}_v2_thin.vcf"
    conda run -n krice300 plink2 \
        --bfile "${PREFIX}" \
        --recode vcf \
        --allow-extra-chr \
        --out "${LD_DIR}/${POP}_v2_thin"

    # Step 3: PopLDdecay
    conda run -n krice300 PopLDdecay \
        -InVCF "${THIN_VCF}" \
        -OutStat "${LD_DIR}/rice300_${POP}_v2_popld" \
        -MaxDist 500 \
        -MAF 0.05 \
        -Miss 0.1

    echo "  Output: ${LD_DIR}/rice300_${POP}_v2_popld.stat.gz"
done

echo "=== Done ==="
