"""Scan both strands and permute one case label per matched stratum."""

from __future__ import annotations

import csv, gzip, math
from collections import defaultdict
import numpy as np
DNA = "ACGT"
CODE = np.full(256,4,dtype=np.uint8)
for i,base in enumerate(DNA):
    CODE[ord(base)]=i
RC = str.maketrans("ACGT","TGCA")
SITE_ALPHA=1e-4

MODELS = {"FOXA1": "MA0148.5", "HNF4A": "MA0114.5", "ONECUT1": "MA0679.3"}

PRIMARY = ("FOXA1", "HNF4A")

def rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")

def table(path, data, fields=None):
    data = iter(data)
    first = next(data, None)
    if first is None and fields is None:
        raise ValueError(f"Empty table without schema: {path}")
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fields or list(first), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        if first is not None:
            writer.writerow(first)
        writer.writerows(data)

class Motif:
    def __init__(self, model):
        counts=np.asarray([model["counts"][b] for b in DNA],float).T
        if counts.ndim!=2 or not np.all(np.isfinite(counts) & (counts>=0)):
            raise ValueError("Invalid motif matrix")
        prob=(counts+.25)/(counts.sum(axis=1,keepdims=True)+1)
        self.weight=np.rint(1000*np.log2(prob/.25)).astype(np.int32)
        self.width=len(counts)
        # Exact zero-order uniform null for the integer PWM, in units of 0.001 bits.
        distribution=np.array([1.0]); minscore=0
        for col in self.weight:
            low,high=int(min(col)),int(max(col)); minscore+=low
            nxt=np.zeros(len(distribution)+high-low)
            for w in col: nxt[w-low:w-low+len(distribution)] += distribution*.25
            distribution=nxt
        if not math.isclose(distribution.sum(),1.0,abs_tol=1e-12): raise ValueError("PWM null lost probability")
        self.tail=np.r_[distribution[::-1].cumsum()[::-1],0.0]
        self.minimum=minscore
        self.cutoff=int(np.flatnonzero(self.tail<=SITE_ALPHA)[0])+minscore

    def score(self,seq):
        enc=CODE[np.frombuffer(seq.encode("ascii"),dtype=np.uint8)]
        windows=np.lib.stride_tricks.sliding_window_view(enc,self.width)
        valid=np.all(windows<4,axis=1)
        scores=np.full(len(windows),self.minimum-1,dtype=np.int32)
        scores[valid]=self.weight[np.arange(self.width),windows[valid]].sum(axis=1)
        return scores,valid

    def has_hit(self,seq):
        return any(np.any(self.score(s)[0]>=self.cutoff) for s in (seq,seq.translate(RC)[::-1]))

def empirical(groups,rng,draws):
    observed=sum(g[0] for g in groups)
    null=np.zeros(draws,dtype=int)
    bgnull=np.zeros(draws,dtype=int)
    for g in groups:
        a=np.asarray(g,dtype=int)
        # Randomize case identity within its matched stratum, including the observed case.
        null+=a[rng.integers(len(a),size=draws)]
        bgnull+=a[rng.integers(1,len(a),size=draws)]
    return observed,(1+np.count_nonzero(null>=observed))/(draws+1),np.quantile(bgnull,[.025,.975]).tolist()

def bh(ps):
    order=np.argsort(ps)
    vals=np.array(ps)[order]*len(ps)/np.arange(1,len(ps)+1)
    out=np.empty(len(ps)); out[order]=np.minimum.accumulate(np.minimum(vals,1)[::-1])[::-1]
    return out.tolist()

def enrichment(sequence_file, target_pair_file, stage, models, seed=20261127, draws=10000):
    """Supply both tables and an existing output directory (Path); preserve matrix and stratum order."""
    calls=[]; groups=defaultdict(lambda:defaultdict(list))
    for r in rows(sequence_file):
        seq=r.pop("sequence")
        for tf,motif in models.items():
            hit=int(motif.has_hit(seq))
            groups[tf][r["region"]].append(hit)
            calls.append(dict(**r,TF=tf,matrix=MODELS[tf],motif_present=hit))
    table(stage/"region_motif_calls.tsv.gz",calls)
    members=defaultdict(set)
    genes=defaultdict(set)
    for r in rows(target_pair_file):
        members[r["region"]].add(int(r["CpG"]))
        if r["gene"]: genes[r["region"]].add(r["gene"])
    target_rows=[]
    for r in calls:
        if r["role"]!="target" or r["TF"]!=PRIMARY[0]: continue
        region=r["region"]
        target_rows.append(dict(region=region,chrom=r["chrom"],start1=r["start"],end1=r["end"],
            member_CpGs=",".join(map(str,sorted(members[region]))),gene=",".join(sorted(genes[region])),
            matched_controls=len(groups[PRIMARY[0]][region])-1,
            **{tf:groups[tf][region][0] for tf in models}))
    table(stage/"target_motif_summary.tsv",target_rows)
    results=[]
    for i,(tf,strata) in enumerate(groups.items()):
        groups_list=list(strata.values()); n=len(groups_list)
        observed,p,interval=empirical(groups_list,np.random.default_rng(np.random.SeedSequence([seed,i])),draws)
        bgrate=float(np.mean([np.mean(g[1:]) for g in groups_list]))
        results.append(dict(TF=tf,matrix=MODELS[tf],analysis="primary" if tf in PRIMARY else "exploratory",
                            region_hits=observed,regions=n,target_fraction=observed/n,
                            background_hits=sum(sum(g[1:]) for g in groups_list),background_regions=sum(len(g)-1 for g in groups_list),
                            matched_background_fraction=bgrate,fold_enrichment=observed/n/bgrate if bgrate else "NA",
                            expected_background_hits=n*bgrate,bg_draw_count_p025=interval[0],bg_draw_count_p975=interval[1],
                            one_sided_P=p,primary_BH_q="",cutoff_bits=round(models[tf].cutoff/1000,3)))
    pri=[r for r in results if r["analysis"]=="primary"]
    for r,q in zip(pri,bh([r["one_sided_P"] for r in pri])): r["primary_BH_q"]=q
    table(stage/"enrichment.tsv",results)
    return results
