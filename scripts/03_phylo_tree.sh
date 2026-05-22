#!/bin/bash
# 03_phylo_tree.sh — Neighbor-joining phylogenetic tree
# SNPRelate: VCF → GDS → LD pruning (50kb) → IBS distance → NJ tree
set -euo pipefail

# RICE_ROOT: directory holding the deposited VCF and the results/ output tree.
RICE_ROOT="${RICE_ROOT:?Set RICE_ROOT to your K-Rice 300 DB data directory}"

VCF="${RICE_ROOT}/rice300.IRGSP.renamed.vcf.gz"
OUTDIR="${RICE_ROOT}/results/phylo"
THREADS=12

mkdir -p "${OUTDIR}"

echo "=== Building NJ tree via SNPRelate + ape ==="
conda run -n krice300 Rscript -e "
library(gdsfmt)
library(SNPRelate)
library(ape)

vcf_file <- '${VCF}'
gds_file <- '${OUTDIR}/rice300.gds'
nwk_file <- '${OUTDIR}/rice300_nj.nwk'

# VCF -> GDS
snpgdsVCF2GDS(vcf_file, gds_file, method='biallelic.only', verbose=TRUE)
genofile <- snpgdsOpen(gds_file)

# LD pruning (50kb window, r2 < 0.2)
snpset <- snpgdsLDpruning(genofile,
    ld.threshold=0.2,
    slide.max.bp=50000L,
    method='corr',
    verbose=TRUE)
pruned_snps <- unlist(snpset, use.names=FALSE)
cat('Pruned SNPs:', length(pruned_snps), '\n')

# IBS distance matrix
ibs <- snpgdsIBS(genofile, snp.id=pruned_snps, num.thread=${THREADS}, verbose=TRUE)
dist_mat <- 1 - ibs\$ibs
sample_ids <- ibs\$sample.id
rownames(dist_mat) <- sample_ids
colnames(dist_mat) <- sample_ids

# NJ tree
tree <- nj(as.dist(dist_mat))
tree <- ladderize(tree)
write.tree(tree, nwk_file)
cat('NJ tree written:', length(tree\$tip.label), 'tips\n')

snpgdsClose(genofile)
"

echo "=== Done: ${OUTDIR}/rice300_nj.nwk ==="
