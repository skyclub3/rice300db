#!/usr/bin/env python3
"""09b_svimmer_sites.py — clean the svimmer output so that bcftools and GraphTyper can read it; count caller support.

Usage: 09b_svimmer_sites.py svimmer_raw.vcf sites.vcf sites_support.tsv

Writes the site VCF used by `graphtyper genotype_sv` and a table with, per merged site, the number of per-accession
Manta and DELLY calls that svimmer merged into it (NSUPP_MANTA, NSUPP_DELLY; also added to INFO).
"""
import sys
# svimmer copies the first input's header (Manta) and the representative record's raw INFO. DELLY records then carry
# tags the header does not define (AC/AN/PE/CT/CONSENSUS...) and svimmer declares STDDEV_POS Integer but writes
# floats -> bcftools refuses to parse. Keep a whitelist of the INFO GraphTyper uses, with clean definitions.
src, out_vcf, out_tsv = sys.argv[1:4]
KEEP = {
 "IMPRECISE": 'Number=0,Type=Flag,Description="Imprecise structural variation"',
 "SVTYPE": 'Number=1,Type=String,Description="Type of structural variant"',
 "SVLEN": 'Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles"',
 "END": 'Number=1,Type=Integer,Description="End position of the variant described in this record"',
 "CIPOS": 'Number=2,Type=Integer,Description="Confidence interval around POS"',
 "CIEND": 'Number=2,Type=Integer,Description="Confidence interval around END"',
 "CIGAR": 'Number=A,Type=String,Description="CIGAR alignment for each alternate indel allele"',
 "HOMLEN": 'Number=.,Type=Integer,Description="Length of base pair identical homology at event breakpoints"',
 "HOMSEQ": 'Number=.,Type=String,Description="Sequence of base pair identical homology at event breakpoints"',
 "SVINSLEN": 'Number=.,Type=Integer,Description="Length of insertion"',
 "SVINSSEQ": 'Number=.,Type=String,Description="Sequence of insertion"',
 "LEFT_SVINSSEQ": 'Number=.,Type=String,Description="Known left side of insertion for an insertion of unknown length"',
 "RIGHT_SVINSSEQ": 'Number=.,Type=String,Description="Known right side of insertion for an insertion of unknown length"',
 "NUM_MERGED_SVS": 'Number=1,Type=Integer,Description="Number of per-sample calls merged by svimmer"',
 "STDDEV_POS": 'Number=2,Type=Float,Description="Std. dev of begin and end positions of the merged calls"',
 "NSUPP_MANTA": 'Number=1,Type=Integer,Description="Number of merged per-sample Manta calls"',
 "NSUPP_DELLY": 'Number=1,Type=Integer,Description="Number of merged per-sample DELLY calls"',
 "REPCALLER": 'Number=1,Type=String,Description="Caller of the representative record kept by svimmer (MANTA or DELLY)"',
}
with open(src) as f, open(out_vcf, "w") as fo, open(out_tsv, "w") as ft:
    ft.write("CHROM\tPOS\tSVTYPE\tEND\tNUM_MERGED_SVS\tNSUPP_MANTA\tNSUPP_DELLY\tREPCALLER\tMERGED_IDS\n")
    for line in f:
        if line.startswith("##INFO=") or line.startswith("##FORMAT="):
            continue
        if line.startswith("##"):
            fo.write(line); continue
        if line.startswith("#CHROM"):
            for k, v in KEEP.items():
                fo.write("##INFO=<ID=%s,%s>\n" % (k, v))
            fo.write("\t".join(line.rstrip("\n").split("\t")[:8]) + "\n"); continue
        c = line.rstrip("\n").split("\t")[:8]
        info = c[7].split(";")
        ids = next((x[11:] for x in info if x.startswith("MERGED_IDS=")), "").split(",")
        nm = sum(i.startswith("Manta") for i in ids); nd = len(ids) - nm
        rep = "DELLY" if any(x.startswith("SVMETHOD=EMBL.DELLY") for x in info) else "MANTA"
        info = [x for x in info if x.split("=", 1)[0] in KEEP] + ["NSUPP_MANTA=%d" % nm, "NSUPP_DELLY=%d" % nd, "REPCALLER=" + rep]
        kv = dict(x.split("=", 1) for x in info if "=" in x)
        c[7] = ";".join(info)
        fo.write("\t".join(c) + "\n")
        ft.write("\t".join([c[0], c[1], kv.get("SVTYPE", "."), kv.get("END", "."), kv.get("NUM_MERGED_SVS", "."),
                            str(nm), str(nd), rep, ",".join(ids)]) + "\n")
