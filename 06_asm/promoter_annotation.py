"""Index inclusive promoter intervals from all annotated transcript TSSs."""

from __future__ import annotations

from collections import defaultdict

def promoter_index(promoters):
 bins=defaultdict(list);regions=defaultdict(list)
 for r in promoters:
  lo,hi=r['start1'],r['end1'];regions[r['chrom']].append((lo,hi))
  for b in range(lo//50000,hi//50000+1):bins[r['chrom'],b].append(r)
 merged={}
 for chrom,rr in regions.items():
  spans=[]
  for lo,hi in sorted(rr):
   if spans and lo<=spans[-1][1]+1:spans[-1][1]=max(spans[-1][1],hi)
   else:spans.append([lo,hi])
  merged[chrom]=([x[0] for x in spans],[x[1] for x in spans])
 return bins,merged


def primary(hits):
    for feature in ["Promoter", "5UTR", "CDS", "3UTR"]:
        if feature in hits:
            return feature
    if "Exon" in hits:
        return "Other_exon"
    if "Gene" in hits:
        return "Intron"
    return "Intergenic"

def promoter_interval(tss, strand):
    """One-based inclusive interval of a transcript's promoter."""
    if strand not in {"+", "-"} or tss < 1:
        raise ValueError("Expected a positive TSS coordinate and strand")
    return (max(1, tss - 2000), tss + 500) if strand == "+" else (max(1, tss - 500), tss + 2000)
