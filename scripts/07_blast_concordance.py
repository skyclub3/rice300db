#!/usr/bin/env python
"""Blast GWAS peak <-> cloned R-gene concordance, full 2.44M SNP set, FarmCPU.

Reads the FarmCPU "(NYC)" results from the GWAS run (06) and intersects
Bonferroni-significant peaks with cloned blast R-genes (+/-200 kb).

Why NYC and not Kansas: GAPIT3 emits two variants per trait. They are identical
for 99.7% of SNPs; they differ only at FarmCPU's selected pseudo-QTN markers
(the peaks). In the "(Kansas)" variant those peak markers are tested while still
in the covariate set, so their own signal cancels to ~0 (e.g. the chr6 cluster
lead reads -log10P = 0.03). The "(NYC)" variant tests them correctly (lead
-log10P = 45.79). NYC is therefore the valid FarmCPU output. (An earlier run
used Kansas, which masked exactly the peaks of interest.)
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(os.environ.get("RICE_ROOT", ""))
if not str(BASE):
    raise SystemExit("Set RICE_ROOT to your K-Rice 300 DB data directory")
GWAS_DIR = BASE / "results/gwas_validation_blast_full"
GENES_TSV = BASE / "results/blast_genes_irgsp.tsv"
OUT_DIR = GWAS_DIR

THRESHOLD_LOG10P = 6.60        # 2.5e-7, Bonferroni for K-Rice 300 DB
WINDOW_BP = 200_000            # +/-200 kb around cloned locus
TOP_N_PER_TRAIT = 20

VARIANT = "NYC"                # correct FarmCPU output (see module docstring)
MODELS = ("FarmCPU",)


def load_genes() -> pd.DataFrame:
    g = pd.read_csv(GENES_TSV, sep="\t")
    g["chr"] = g["chr"].astype(int)
    g["pos"] = g["pos"].astype(int)
    return g


def parse_filename(name: str) -> tuple[str, str, str] | None:
    m = re.match(
        r"GAPIT\.Association\.GWAS_Results\.(\w+)\.(\w+)\((Kansas|NYC)\)\.csv", name)
    return (m.group(1), m.group(2), m.group(3)) if m else None


def annotate_peaks(df: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["nearest_gene"] = ""
    df["dist_to_gene_bp"] = np.nan
    df["within_window"] = False
    for i, row in df.iterrows():
        if pd.isna(row["Chr"]) or pd.isna(row["Pos"]):
            continue
        chrom, pos = int(row["Chr"]), int(row["Pos"])
        sub = genes[genes["chr"] == chrom]
        if sub.empty:
            continue
        d = (sub["pos"] - pos).abs()
        idx = d.idxmin()
        df.at[i, "nearest_gene"] = sub.at[idx, "gene"]
        df.at[i, "dist_to_gene_bp"] = int(d.min())
        df.at[i, "within_window"] = bool(d.min() <= WINDOW_BP)
    return df


def main() -> None:
    genes = load_genes()
    print(f"Loaded {len(genes)} cloned R-gene loci")

    files = sorted(GWAS_DIR.glob("GAPIT.Association.GWAS_Results.*.csv"))
    files = [f for f in files
             if (p := parse_filename(f.name)) and p[0] in MODELS and p[2] == VARIANT]
    print(f"Processing {len(files)} {'/'.join(MODELS)} ({VARIANT}) result files")

    all_peaks: list[pd.DataFrame] = []
    summary_rows: list[dict] = []

    for fp in files:
        model, trait, _ = parse_filename(fp.name)
        df = pd.read_csv(fp).dropna(subset=["P.value"])
        df = df[df["P.value"] > 0]
        df["log10P"] = -np.log10(df["P.value"])

        sig = df[df["log10P"] >= THRESHOLD_LOG10P].copy()
        sig["model"], sig["trait"] = model, trait
        sig = annotate_peaks(sig, genes)
        all_peaks.append(sig)

        top = df.nlargest(TOP_N_PER_TRAIT, "log10P").copy()
        top["model"], top["trait"] = model, trait
        top = annotate_peaks(top, genes)
        top.to_csv(OUT_DIR / f"top{TOP_N_PER_TRAIT}_{model}_{trait}.csv", index=False)

        imax = df["log10P"].idxmax()
        summary_rows.append({
            "model": model, "trait": trait,
            "n_snp_total": len(df),
            "n_sig_bonferroni": len(sig),
            "n_sig_in_R_gene_window": int(sig["within_window"].sum()) if len(sig) else 0,
            "top_log10P": float(df.loc[imax, "log10P"]),
            "top_chr": int(df.loc[imax, "Chr"]),
            "top_pos": int(df.loc[imax, "Pos"]),
            "top_nearest_gene": top.iloc[0]["nearest_gene"] if len(top) else "",
            "top_dist_kb": (top.iloc[0]["dist_to_gene_bp"] / 1000.0) if len(top) else np.nan,
        })

    summary = pd.DataFrame(summary_rows).sort_values(["trait", "model"])
    summary.to_csv(OUT_DIR / "concordance_summary.csv", index=False)
    print("\n=== Per-trait FarmCPU summary (Bonferroni -log10P>=6.60, full 2.44M, NYC) ===")
    print(summary.to_string(index=False))

    if all_peaks:
        peaks = pd.concat(all_peaks, ignore_index=True)
        peaks.to_csv(OUT_DIR / "all_significant_peaks.csv", index=False)
        print(f"\nTotal Bonferroni-significant SNP-trait rows: {len(peaks)}")
        hits = peaks[peaks["within_window"]]
        cols = ["trait", "Chr", "Pos", "log10P", "nearest_gene", "dist_to_gene_bp"]
        print("\n=== R-gene-window hits ===")
        print(hits[cols].sort_values("log10P", ascending=False).to_string(index=False))


if __name__ == "__main__":
    main()
