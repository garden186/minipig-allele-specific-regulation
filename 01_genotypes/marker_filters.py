"""Primary SNP eligibility for RNA and bisulfite analyses. pos is one-based VCF POS."""

from __future__ import annotations

import math

BASES={b:i for i,b in enumerate('ACGT')}

AUTO={str(i) for i in range(1,19)}

def key(chrom,pos,ref,alt):
 if str(chrom) not in AUTO or ref not in BASES or alt not in BASES or ref==alt:return None
 return (int(chrom)<<36)|(int(pos)<<4)|(BASES[ref]<<2)|BASES[alt]

def _rna_flags(fmt,flt):
 if flt!='PASS' or fmt.get('GT','').replace('|','/') not in ('0/1','1/0'):return None
 try:dp=int(fmt['DP'])
 except (KeyError,ValueError):return None
 if dp<10:return None
 try:
  g=float(fmt['GQ']);ad=tuple(map(int,fmt['AD'].split(',')))
  if not math.isfinite(g) or len(ad)!=2 or min(ad)<0 or sum(ad)<=0:return 0
 except (KeyError,ValueError):return 0
 n=sum(ad);a=ad[1];b20=n<=5*a<=4*n;b30=3*n<=10*a<=7*n
 return int(g>=10 and b20)|int(g>=10 and b30)<<1|int(g>=20 and b20)<<2|int(g>=20 and b30)<<3

def _asm_flags(fmt,flt):
 if flt!='PASS' or fmt.get('GT','').replace('|','/') not in ('0/1','1/0'):return None
 try:dp=int(fmt['DP'])
 except (KeyError,ValueError):return None
 if dp<10:return None
 try:g=float(fmt['GQ'])
 except (KeyError,ValueError):return 0
 if not math.isfinite(g) or g<0:return 0
 b20=False
 try:
  ad=tuple(map(int,fmt['AD'].split(',')))
  if len(ad)==2 and min(ad)>=0 and sum(ad)>0:
   n=sum(ad);b20=n<=5*ad[1]<=4*n
 except (KeyError,ValueError):pass
 # NO_AB deliberately does not require a valid AD field.
 return int(g>=5)|int(g>=5 and b20)<<1|int(g>=10)<<2|int(g>=10 and b20)<<3

def primary_marker(chrom, pos, ref, alt, sample_format, filter_status, assay):
    """Return eligibility for one DNA marker. sample_format is a VCF FORMAT mapping."""
    if assay not in {"ASE", "ASAS", "ASM"}:
        raise ValueError("Expected ASE, ASAS or ASM")
    if key(chrom, pos, ref, alt) is None:
        return False
    if assay == "ASM":
        if {ref, alt} in ({"A", "G"}, {"C", "T"}):
            return False
        return bool((_asm_flags(sample_format, filter_status) or 0) & 8)
    return bool((_rna_flags(sample_format, filter_status) or 0) & 4)
