"""Merge liver target windows and select nonoverlapping matched controls."""

from __future__ import annotations

from collections import defaultdict
import numpy as np

RADIUS = 100

MASK = (1 << 29) - 1

K = 20

def coord(chrom, pos):
    return int(chrom) << 29 | int(pos)


def liver_targets(contrasts):
    """Return selected tissue contrasts, sorted target sites and all liver-comparison hits."""
    liver = contrasts.loc[contrasts.second_tissue.eq("Liver")
                          & contrasts.first_tissue.isin(["Heart", "Kidney"])
                          & contrasts.genomewide_BH_q.le(.05)].copy()
    if liver.duplicated(["first_tissue", "chrom", "CpG"]).any():
        raise ValueError("A significant CpG has multiple entries for the same pair.")
    effects = liver[["second_median_signed_delta_pp", "first_median_signed_delta_pp"]]
    if not np.isfinite(effects).all().all():
        raise ValueError("Missing signed effect for a significant liver comparison.")
    liver["site"] = [coord(c, p) for c, p in zip(liver.chrom, liver.CpG)]
    selected = liver.loc[effects.iloc[:, 0].abs() > effects.iloc[:, 1].abs()]
    return selected, sorted(set(selected.site)), set(liver.site)

def blocks(sites):
    regions=[]
    for site in sites:
        if regions and site-regions[-1][-1]<=2*RADIUS:
            regions[-1].append(site)
        else:
            regions.append([site])
    return regions

def matched(genome, sites, sizes, depths, hit, targets):
    regions=blocks(targets)
    banned=sorted(hit)
    data={}
    pools={}
    def region(s,lo,hi,i,seq,number):
        return dict(chrom=int(s)>>29,start=int(lo)&MASK,end=int(hi)&MASK,seed_CpG=int(s)&MASK,
                    n_HL=int(sizes[i,0]),n_KL=int(sizes[i,1]),depth_HL=depths[i,0],depth_KL=depths[i,1],
                    n_tested=int(number),gc=(seq.count(b"G")+seq.count(b"C"))/len(seq),
                    n_CG=seq.count(b"CG"),sequence=seq.decode())
    for region_no,group in enumerate(regions,1):
        rid=f"R{region_no:03d}"
        lo,hi=group[0]-RADIUS,group[-1]+RADIUS
        seed=min(group,key=lambda v:abs(2*v-hi-lo))
        ch=seed>>29
        at=int(np.searchsorted(sites,seed))
        seq=genome.fetch(ch,lo&MASK,hi&MASK)
        if set(seq)-set(b"ACGT") or len(seq)!=hi-lo+1:
            raise ValueError(f"Uncallable reference in target {rid}")
        n_r=np.searchsorted(sites,hi,side="right")-np.searchsorted(sites,lo)
        target=region(seed,lo,hi,at,seq,n_r)
        data[rid]=(group,target)
        same=(sites>>29)==ch
        for j in range(2):
            n=sizes[at,j]
            if not n:
                same &= sizes[:,j]==0
            else:
                same &= (sizes[:,j]>0)&(abs(sizes[:,j]-n)<=1)
                same &= (depths[:,j]>=depths[at,j]/1.5)&(depths[:,j]<=depths[at,j]*1.5)
        ix=np.flatnonzero(same)
        lows=sites[ix]-(seed-lo); highs=sites[ix]+(hi-seed)
        ntests=np.searchsorted(sites,highs,side="right")-np.searchsorted(sites,lows)
        # A background interval cannot overlap a +/-100 bp window of a liver contrast hit.
        keep=(np.searchsorted(banned,highs+RADIUS,side="right")==np.searchsorted(banned,lows-RADIUS))
        keep &= abs(ntests-n_r)<=max(1,int(np.ceil(.2*n_r)))
        candidates=[]
        for i,l,h,nt in zip(ix[keep],lows[keep],highs[keep],ntests[keep]):
            s=int(sites[i])
            seq=genome.fetch(ch,int(l)&MASK,int(h)&MASK)
            if len(seq)!=hi-lo+1 or set(seq)-set(b"ACGT"): continue
            if seq[seed-lo:seed-lo+2]!=b"CG": raise ValueError(f"Reference/coordinate mismatch: {ch} {s&MASK}")
            ctrl=region(s,l,h,i,seq,nt)
            gc_delta=abs(ctrl["gc"]-target["gc"])
            cg_delta=abs(ctrl["n_CG"]-target["n_CG"])
            cg_tol=max(1,int(np.ceil(.2*target["n_CG"])))
            if gc_delta>.05 or cg_delta>cg_tol: continue
            dist=gc_delta/.05 + cg_delta/cg_tol + abs(nt-n_r)/max(1,np.ceil(.2*n_r))
            for j in range(2):
                if sizes[at,j]:
                    dist+=abs(int(sizes[i,j])-int(sizes[at,j]))+abs(np.log(depths[i,j]/depths[at,j]))/np.log(1.5)
            candidates.append((round(float(dist),9),s,ctrl))
        pools[rid]=sorted(candidates,key=lambda t:(t[0],t[1]))
    used=defaultdict(list); result=[]; audit=[]
    # Protect scarce strata first. No control interval can be counted twice.
    for rid in sorted(data,key=lambda r:(len(pools[r]),r)):
        group,target=data[rid]; chosen=[]; ch=target["chrom"]
        for dist,s,ctrl in pools[rid]:
            if any(lo<=ctrl["end"] and hi>=ctrl["start"] for lo,hi in used[ch]): continue
            chosen.append((dist,ctrl))
            used[ch].append((ctrl["start"],ctrl["end"]))
            if len(chosen)==K: break
        if not chosen:
            raise ValueError(f"No matched control regions available for {rid}")
        cp=",".join(str(x&MASK) for x in group)
        audit.append(dict(region=rid,member_CpGs=cp,candidate_controls=len(pools[rid]),assigned=len(chosen)))
        for i,(dist,r) in enumerate([(0,target)]+chosen):
            result.append(dict(region=rid,role="target" if i==0 else "background",rank=i,distance=dist,**r))
    return sorted(result,key=lambda r:(r["region"],r["rank"])), sorted(audit,key=lambda r:r["region"])
