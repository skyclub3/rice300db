#!/bin/bash
# 05_diversity_fst.sh — Nucleotide diversity (Pi) and pairwise Fst
# Pi: VCFtools --window-pi 100000 per subpopulation
# Fst: PLINK2 --fst GROUP method=wc (Weir-Cockerham)
set -euo pipefail

# RICE_ROOT: directory holding the deposited VCF and the results/ output tree.
RICE_ROOT="${RICE_ROOT:?Set RICE_ROOT to your K-Rice 300 DB data directory}"

VCF="${RICE_ROOT}/rice300.IRGSP.renamed.vcf.gz"
DIV_DIR="${RICE_ROOT}/results/diversity"
THREADS=8

mkdir -p "${DIV_DIR}"

# ── Subpopulation sample ID files ──
# Expected: Japonica_Early_ids.txt, Japonica_Medium_ids.txt,
#           Japonica_MedLate_ids.txt, Tongil_ids.txt
# One sample ID per line (e.g., DB-001)

declare -A POPS
POPS[Japonica_Early]="${DIV_DIR}/Japonica_Early_ids.txt"
POPS[Japonica_Medium]="${DIV_DIR}/Japonica_Medium_ids.txt"
POPS[Japonica_MedLate]="${DIV_DIR}/Japonica_MedLate_ids.txt"
POPS[Tongil]="${DIV_DIR}/Tongil_ids.txt"

# ── Step 1: Nucleotide diversity (Pi) per subpopulation ──
echo "=== Step 1: Nucleotide diversity (Pi, 100kb windows) ==="
for POP in "${!POPS[@]}"; do
    SAMPLES="${POPS[$POP]}"
    echo "--- ${POP} ($(wc -l < ${SAMPLES}) samples) ---"

    # VCFtools requires FID+IID format (tab-separated)
    KEEP_FILE="${DIV_DIR}/${POP}.txt"
    awk '{print 0"\t"$1}' "${SAMPLES}" > "${KEEP_FILE}"

    conda run -n krice300 vcftools \
        --gzvcf "${VCF}" \
        --keep "${KEEP_FILE}" \
        --window-pi 100000 \
        --out "${DIV_DIR}/pi_${POP}"

    echo "  Output: ${DIV_DIR}/pi_${POP}.windowed.pi"
done

# ── Step 2: Pairwise Fst (Weir-Cockerham) ──
echo "=== Step 2: Pairwise Fst ==="

# Create group phenotype file for PLINK2
PHENO="${DIV_DIR}/group_pheno.txt"
echo -e "#FID\tIID\tGROUP" > "${PHENO}"
for POP in "${!POPS[@]}"; do
    awk -v g="${POP}" '{print 0"\t"$1"\t"g}' "${POPS[$POP]}" >> "${PHENO}"
done

conda run -n krice300 plink2 \
    --vcf "${VCF}" \
    --pheno "${PHENO}" \
    --fst GROUP method=wc \
    --allow-extra-chr \
    --threads ${THREADS} \
    --out "${DIV_DIR}/fst_4groups"

echo "Pairwise Fst:"
cat "${DIV_DIR}/fst_4groups.fst.summary"

echo "=== Done ==="
