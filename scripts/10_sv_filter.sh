#!/usr/bin/env bash
# 10_sv_filter.sh — site filter for the KR300 structural-variant set.
# Input (from 09_sv_calling.sh, placed in ${RICE_ROOT}/results/sv/input/):
#   rice300.IRGSP.SV.graphtyper.aggregated.vcf.gz   GraphTyper genotype_sv records, SVMODEL=AGGREGATED (78,889)
#   rice300.svimmer.sites.vcf.gz                    merged discovery sites with NSUPP_MANTA / NSUPP_DELLY
# Filters (MAF and missing-rate thresholds as for the indel set):
#   s1 GraphTyper FILTER=PASS
#   s2 per-site missing genotype rate < 10% (from GT; GraphTyper's INFO genotype counts include ./. samples)
#   s3 MAF >= 0.01
#   het: INFO/HOBS, INFO/HEXP; 3K-RG criterion HOBS > 10(1-F)*HEXP with F = 0.970 (Wang et al. 2018), i.e.
#        HOBS > 0.30*HEXP -> soft FILTER=HetExcess (records are kept)
#   support: INFO/NSUPP_MANTA, INFO/NSUPP_DELLY joined from the svimmer sites VCF (rules in 10b_sv_annot.py)
# Output: ${RICE_ROOT}/rice300.IRGSP.SV.MISS10.MAF1.vcf.gz (+ .tbi, .md5); funnel results/sv/sv_funnel.tsv
#         (22,957 records: 16,052 PASS, 6,905 HetExcess)
set -euo pipefail

BASE="${RICE_ROOT:?Set RICE_ROOT to your K-Rice 300 DB data directory}"
HERE="$(cd "$(dirname "$0")" && pwd)"
IN=$BASE/results/sv/input/rice300.IRGSP.SV.graphtyper.aggregated.vcf.gz
SUPPORT=$BASE/results/sv/input/rice300.svimmer.sites.vcf.gz
OUT=$BASE/results/sv
W=$OUT/work
FINAL=$BASE/rice300.IRGSP.SV.MISS10.MAF1.vcf.gz
HET_EXPR="INFO/HOBS > 0.30*INFO/HEXP"
mkdir -p "$W"
ts(){ date '+%F %T'; }

cat > "$W/hdr.txt" <<'EOF'
##reference=GCA_001433935.1
##INFO=<ID=HOBS,Number=1,Type=Float,Description="Observed heterozygosity: fraction of called genotypes that are heterozygous (300 samples)">
##INFO=<ID=HEXP,Number=1,Type=Float,Description="Expected heterozygosity 1-sum(p_i^2) over all alleles, from called genotypes (300 samples)">
##INFO=<ID=NSUPP_MANTA,Number=1,Type=Integer,Description="Number of per-accession Manta discovery calls merged into this site by svimmer">
##INFO=<ID=NSUPP_DELLY,Number=1,Type=Integer,Description="Number of per-accession DELLY discovery calls merged into this site by svimmer">
##FILTER=<ID=HetExcess,Description="Excess heterozygosity for an inbred panel: HOBS > 10(1-F)*HEXP with F=0.970 (3K-RG criterion, Wang et al. 2018)">
EOF

echo "[$(ts)] s1-s3"
bcftools view -f PASS "$IN" -Ou \
  | bcftools +fill-tags -Ou -- -t AN,AC,AF,MAF,F_MISSING \
  | bcftools view -Ob -o $W/s1_pass.bcf -W
bcftools view -i 'INFO/F_MISSING<0.1' $W/s1_pass.bcf -Ob -o $W/s2_miss.bcf -W
bcftools view -i 'INFO/MAF>=0.01' $W/s2_miss.bcf -Ob -o $W/s3_maf1.bcf -W

echo "[$(ts)] het + support annotation"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SVTYPE\t%INFO/SVSIZE[\t%GT]\n' $W/s3_maf1.bcf \
  | python3 "$HERE/10b_sv_annot.py" "$SUPPORT" 2> $W/annot.log \
  | bgzip > $W/annot.tsv.gz
tabix -f -s1 -b2 -e2 $W/annot.tsv.gz
cat $W/annot.log
bcftools annotate -a $W/annot.tsv.gz -c CHROM,POS,REF,ALT,INFO/HOBS,INFO/HEXP,INFO/NSUPP_MANTA,INFO/NSUPP_DELLY \
  -h $W/hdr.txt $W/s3_maf1.bcf -Ob -o $W/s4_annot.bcf -W
nmiss=$(bcftools view -H -G -i 'INFO/HOBS="."' $W/s4_annot.bcf | wc -l)
[ "$nmiss" -eq 0 ] || { echo "$nmiss records without HOBS" >&2; exit 1; }

echo "[$(ts)] final (HetExcess soft flag)"
bcftools filter -s HetExcess -e "$HET_EXPR" $W/s4_annot.bcf -Oz -o "$FINAL" --write-index=tbi
(cd "$(dirname "$FINAL")" && md5sum "$(basename "$FINAL")" > "$(basename "$FINAL").md5")

echo "[$(ts)] funnel"
count(){ bcftools query -f '%INFO/SVTYPE\n' "$@" | awk -v t="$TYPES" 'BEGIN{n=split(t,T," ")}{c[$1]++;s++}
  END{printf "%d",s; for(i=1;i<=n;i++) printf "\t%d",c[T[i]]+0}'; }
TYPES="DEL INS DUP INV"
{
  printf 'step\tdescription\ttotal\tDEL\tINS\tDUP\tINV\n'
  printf 's0_aggregated\tGraphTyper SVMODEL=AGGREGATED records\t%s\n' "$(count "$IN")"
  printf 's1_pass\tGraphTyper FILTER=PASS\t%s\n' "$(count $W/s1_pass.bcf)"
  printf 's2_miss\tper-site missing genotype rate < 10%%\t%s\n' "$(count $W/s2_miss.bcf)"
  printf 's3_maf1\tMAF >= 0.01 (final records)\t%s\n' "$(count $W/s3_maf1.bcf)"
  printf 's4_hetexcess\tof s3: FILTER=HetExcess (HOBS > 0.30*HEXP)\t%s\n' "$(count -i 'FILTER="HetExcess"' "$FINAL")"
  printf 's4_pass\tof s3: FILTER=PASS\t%s\n' "$(count -i 'FILTER="PASS"' "$FINAL")"
} > $OUT/sv_funnel.tsv
column -t -s$'\t' $OUT/sv_funnel.tsv
echo "[$(ts)] done: $FINAL records=$(bcftools index -n "$FINAL") samples=$(bcftools query -l "$FINAL" | wc -l)"
