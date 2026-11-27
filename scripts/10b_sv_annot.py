#!/usr/bin/env python3
"""10b_sv_annot.py — per-site annotation for 10_sv_filter.sh: heterozygosity (HOBS, HEXP) and caller support (NSUPP_MANTA, NSUPP_DELLY).

stdin : bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SVTYPE\t%INFO/SVSIZE[\t%GT]\n' (GraphTyper AGGREGATED records)
argv1 : svimmer sites VCF (rice300.svimmer.sites.vcf.gz from step 9; carries NSUPP_MANTA / NSUPP_DELLY per merged site)
stdout: CHROM POS REF ALT HOBS HEXP NSUPP_MANTA NSUPP_DELLY  (bgzip + tabix, then bcftools annotate)
stderr: join summary

HOBS = heterozygous fraction of called genotypes; HEXP = 1 - sum p_i^2 over called alleles.
Support join (GraphTyper keeps the svimmer site position, but its SVSIZE can differ by a few bp from svimmer's |SVLEN|):
  1 same CHROM, POS, SVTYPE and size
  2 same CHROM, POS, SVTYPE; closest size
  3 GraphTyper DUP on a svimmer INS at the same position (tandem-copy insertion re-typed as DUP)
  4 same CHROM and SVTYPE within 100 bp; closest position, then size
  otherwise '.'
"""
import gzip
import sys
from collections import defaultdict

sites = defaultdict(list)            # (chrom, svtype) -> [(pos, size, manta, delly)]
for line in gzip.open(sys.argv[1], 'rt'):
    if line.startswith('#'):
        continue
    f = line.split('\t', 8)
    info = dict(kv.split('=', 1) for kv in f[7].split(';') if '=' in kv)
    size = abs(int(info['SVLEN'].split(',')[0])) if 'SVLEN' in info else None
    sites[(f[0], info['SVTYPE'])].append((int(f[1]), size, info.get('NSUPP_MANTA', '.'), info.get('NSUPP_DELLY', '.')))
by_pos = defaultdict(list)
for (chrom, t), lst in sites.items():
    for s in lst:
        by_pos[(chrom, t, s[0])].append(s)


def sdiff(a, b):
    return abs(a - b) if (a is not None and b is not None) else 10 ** 9


tally = defaultdict(int)
out = sys.stdout
for line in sys.stdin:
    f = line.rstrip('\n').split('\t')
    chrom, pos, ref, alt, svtype, svsize = f[:6]
    pos = int(pos)
    size = int(svsize) if svsize not in ('.', '') else None
    # heterozygosity
    nc = nh = 0
    cnt = defaultdict(int)
    for g in f[6:]:
        if '.' in g:
            continue
        al = g.replace('|', '/').split('/')
        if len(al) == 1:
            al = al * 2
        nc += 1
        nh += al[0] != al[1]
        cnt[al[0]] += 1
        cnt[al[1]] += 1
    tot = 2 * nc
    hobs = nh / nc if nc else 0.0
    hexp = 1 - sum((c / tot) ** 2 for c in cnt.values()) if nc else 0.0
    # support
    hit, how = None, 'none'
    cand = by_pos.get((chrom, svtype, pos), [])
    if cand:
        best = min(cand, key=lambda s: sdiff(s[1], size))
        hit, how = best, ('exact' if best[1] == size else 'pos_type')
    elif svtype == 'DUP' and by_pos.get((chrom, 'INS', pos)):
        # GraphTyper re-types an insertion of a tandem copy as DUP (checked: all 210 unmatched DUPs sit on a svimmer INS)
        hit, how = min(by_pos[(chrom, 'INS', pos)], key=lambda s: sdiff(s[1], size)), 'ins_as_dup'
    else:
        near = [s for s in sites.get((chrom, svtype), []) if abs(s[0] - pos) <= 100]
        if near:
            hit, how = min(near, key=lambda s: (abs(s[0] - pos), sdiff(s[1], size))), 'within100'
    tally[how] += 1
    m, d = (hit[2], hit[3]) if hit else ('.', '.')
    out.write(f'{chrom}\t{pos}\t{ref}\t{alt}\t{hobs:.5f}\t{hexp:.5f}\t{m}\t{d}\n')

print('support join: ' + ', '.join(f'{k}={v}' for k, v in sorted(tally.items())), file=sys.stderr)
