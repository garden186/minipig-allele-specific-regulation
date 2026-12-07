"""Resolve anchor genotypes from single-animal VCF records and gVCF reference blocks."""

import bisect
import math
import re


def record_end(fields):
    for item in fields[7].split(";"):
        if item.startswith("END="):
            return int(item[4:])
    return int(fields[1])+len(fields[3])-1


def match_records(lines, indexed_targets):
    hits={}
    for line in lines:
        if line.startswith("#"): continue
        f=line.rstrip("\r\n").split("\t")
        positions=indexed_targets.get(f[0])
        if not positions: continue
        start=int(f[1])
        i=bisect.bisect_left(positions,start)
        if i==len(positions): continue
        end=record_end(f)
        while i<len(positions) and positions[i]<=end:
            hits.setdefault((f[0],positions[i]),[]).append(f)
            i+=1
    return hits


def decode(key, alleles, records, source, prior_het=False):
    chrom,pos=key
    ref,alt=alleles
    r=dict(chrom=chrom,anchor_pos=pos,ref=ref,alt=alt,source=source,prior_het=int(prior_het),
           status="NO_WGS_RECORD",gt_class="",genotype="",raw_GT="",record_pos="",record_end="",
           record_ref="",record_alt="",FILTER="",FT="",GQ="",DP="",MIN_DP="",AD="",alt_fraction="")
    if not records: return r
    if len(records)!=1:
        r["status"]="AMBIGUOUS_OVERLAP"
        return r
    f=records[0]; v=dict(zip(f[8].split(":"),f[9].split(":")))
    start=int(f[1]); alts=f[4].split(","); vals=[f[3]]+alts
    gt=v.get("GT",".")
    r.update(record_pos=start,record_end=record_end(f),record_ref=f[3],record_alt=f[4],FILTER=f[6],
             raw_GT=gt,**{k:v.get(k,".") for k in ("FT","GQ","DP","MIN_DP","AD")})
    copies=re.split(r"[/|]",gt)
    if len(copies)!=2 or any(not n.isdigit() or int(n)>=len(vals) for n in copies):
        r["status"]="NO_DIPLOID_GT"
        return r
    is_block=(source=="DeepVariant_gVCF" and set(alts)<={"<*>","<NON_REF>","."}
              and copies==["0","0"] and len(f[3])==1)
    if start==pos and f[3]!=ref:
        r["status"]="REFERENCE_OR_COMPLEX_MISMATCH"
        return r
    if is_block:
        dosage=0
    elif start!=pos or f[3]!=ref or any(vals[int(c)] not in (ref,alt) for c in copies):
        r["status"]="OTHER_ALLELE_OR_COMPLEX_OVERLAP"
        return r
    else:
        dosage=sum(vals[int(c)]==alt for c in copies)
    r.update(gt_class=("RR","RA","AA")[dosage],genotype=(ref+"/"+ref,ref+"/"+alt,alt+"/"+alt)[dosage])
    allowed={".","PASS"}
    if dosage==0 and source.startswith("DeepVariant"): allowed.add("RefCall")
    depth=r["MIN_DP"] if is_block and r["MIN_DP"]!="." else r["DP"]
    if alt in alts:
        ad=r["AD"].split(","); ai=vals.index(alt)
        if len(ad)>ai and ad[0].isdigit() and ad[ai].isdigit() and int(ad[0])+int(ad[ai])>0:
            r["alt_fraction"]=int(ad[ai])/(int(ad[0])+int(ad[ai]))
    try: gq=float(r["GQ"])
    except ValueError: gq=-1
    if f[6] not in allowed or r["FT"] not in allowed: r["status"]="FILTERED"
    elif not depth.isdigit() or int(depth)==0: r["status"]="MISSING_OR_ZERO_DEPTH"
    elif not math.isfinite(gq) or gq<10: r["status"]="LOW_OR_MISSING_GQ"
    elif dosage==1 and (r["alt_fraction"]=="" or not 0.2<=r["alt_fraction"]<=0.8): r["status"]="HET_AB_OUTSIDE_OR_MISSING"
    elif prior_het and dosage!=1: r["status"]="PRIOR_PHASE_DISCORDANCE"
    else: r["status"]="PASS"
    return r
