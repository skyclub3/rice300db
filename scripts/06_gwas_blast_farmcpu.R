#!/usr/bin/env Rscript
# Blast validation GWAS on the FULL 2,435,522 bi-allelic SNP set (FarmCPU only).
# Replaces the earlier 200k random-subsample run. Input built from the primary
# IRGSP-1.0 VCF via plink2 --export A-transpose (results/gwas_full_input/).
#
# Usage: RICE_ROOT=/path/to/data Rscript 06_gwas_blast_farmcpu.R [trait1 trait2 ...]
#   default traits: Blast_BLUP Blast_Average Blast_2018 Blast_2019 Blast_2023

suppressMessages(library(data.table))

ROOT   <- Sys.getenv("RICE_ROOT")
if (ROOT == "") stop("Set RICE_ROOT to your K-Rice 300 DB data directory")
TRAW   <- file.path(ROOT, "results/gwas_full_input/rice300_full.traw")
PHENO  <- file.path(ROOT, "results/phenotype/blast_296.csv")
OUTDIR <- file.path(ROOT, "results/gwas_validation_blast_full")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

args <- commandArgs(trailingOnly = TRUE)
traits <- if (length(args) > 0) args else
  c("Blast_BLUP", "Blast_Average", "Blast_2018", "Blast_2019", "Blast_2023")

cat("Reading genotype (full 2.44M SNPs) from traw ...\n")
t0 <- Sys.time()
tr <- fread(TRAW, header = TRUE, showProgress = FALSE)
cat(sprintf("  traw: %d variants x %d cols (%.1f s)\n",
            nrow(tr), ncol(tr), as.numeric(Sys.time() - t0, units = "secs")))

gm <- data.frame(SNP = tr$SNP, Chromosome = tr$CHR, Position = tr$POS)

samp <- sub("^[^_]*_", "", colnames(tr)[7:ncol(tr)])   # "0_DB-002" -> "DB-002"
geno <- as.matrix(tr[, 7:ncol(tr)])                    # variants x samples (0/1/2, NA)
rm(tr); gc()

# Mean-impute missing genotypes per SNP (row) so PCA/FarmCPU receive no NA.
# (The earlier 200k input was already imputed; raw plink dosages carry NA.)
na_idx <- which(is.na(geno))
cat(sprintf("  imputing %d missing genotypes (SNP-mean) ...\n", length(na_idx)))
if (length(na_idx) > 0) {
  rmean <- rowMeans(geno, na.rm = TRUE)
  geno[na_idx] <- rmean[((na_idx - 1L) %% nrow(geno)) + 1L]
}

gd_mat <- t(geno)                                      # samples x variants
rm(geno); gc()
colnames(gd_mat) <- gm$SNP
gd <- data.frame(Taxa = samp, gd_mat, check.names = FALSE)
rm(gd_mat); gc()
cat(sprintf("  GD: %d samples x %d SNPs ; missing genotypes: %d\n",
            nrow(gd), ncol(gd) - 1, sum(is.na(gd))))

suppressMessages(library(GAPIT))
pheno <- read.csv(PHENO, stringsAsFactors = FALSE)
pheno$Taxa <- pheno$DB_ID

setwd(OUTDIR)
for (tc in traits) {
  y <- pheno[pheno$Taxa %in% gd$Taxa & !is.na(pheno[[tc]]), c("Taxa", tc)]
  cat(sprintf("\n=== FarmCPU: %s (n=%d) ===\n", tc, nrow(y)))
  t1 <- Sys.time()
  tryCatch({
    GAPIT(Y = y, GD = gd, GM = gm, model = "FarmCPU",
          PCA.total = 3, file.output = TRUE)
    cat(sprintf("%s done (%.1f min)\n", tc,
                as.numeric(Sys.time() - t1, units = "mins")))
  }, error = function(e) cat("Error:", conditionMessage(e), "\n"))
}
cat("\nFull-set FarmCPU blast GWAS complete.\n")
