#!/bin/bash
# 02_pca_admixture.sh — PCA and ADMIXTURE analysis
# LD pruning (50kb window) → PCA (top 10 PCs) → ADMIXTURE (K=2-5, 5-fold CV)
set -euo pipefail

# RICE_ROOT: directory holding the deposited VCF and the results/ output tree.
RICE_ROOT="${RICE_ROOT:?Set RICE_ROOT to your K-Rice 300 DB data directory}"

VCF="${RICE_ROOT}/rice300.IRGSP.renamed.vcf.gz"
PCA_DIR="${RICE_ROOT}/results/pca"
ADM_DIR="${RICE_ROOT}/results/admixture"
THREADS=12

mkdir -p "${PCA_DIR}" "${ADM_DIR}"

# Step 1: LD pruning (50kb window, step 1, r2 0.2)
echo "=== Step 1: LD pruning ==="
conda run -n krice300 plink2 \
    --vcf "${VCF}" \
    --indep-pairwise 50kb 1 0.2 \
    --set-all-var-ids @:#:\$r:\$a \
    --threads ${THREADS} \
    --out "${PCA_DIR}/rice300_ldprune"

PRUNED="${PCA_DIR}/rice300_ldprune.prune.in"
echo "Pruned SNPs: $(wc -l < ${PRUNED})"

# Step 2: PCA
echo "=== Step 2: PCA ==="
conda run -n krice300 plink2 \
    --vcf "${VCF}" \
    --extract "${PRUNED}" \
    --pca 10 \
    --set-all-var-ids @:#:\$r:\$a \
    --threads ${THREADS} \
    --out "${PCA_DIR}/rice300_pca"

# Step 3: Make BED for ADMIXTURE
echo "=== Step 3: BED for ADMIXTURE ==="
conda run -n krice300 plink2 \
    --vcf "${VCF}" \
    --extract "${PRUNED}" \
    --make-bed \
    --set-all-var-ids @:#:\$r:\$a \
    --threads ${THREADS} \
    --out "${ADM_DIR}/rice300_ldpruned"

# Step 4: ADMIXTURE K=2-5
echo "=== Step 4: ADMIXTURE ==="
cd "${ADM_DIR}"
for K in 2 3 4 5; do
    echo "--- K=${K} ---"
    conda run -n krice300 admixture --cv=5 -j${THREADS} rice300_ldpruned.bed ${K} \
        2>&1 | tee rice300_K${K}.log
done

grep -oh "CV error.*" rice300_K{2,3,4,5}.log > cv_errors.txt
cat cv_errors.txt
cd "${RICE_ROOT}"

echo "=== Done ==="
