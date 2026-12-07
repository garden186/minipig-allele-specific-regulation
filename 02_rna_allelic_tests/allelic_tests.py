"""Primary ASE, non-MXE ASAS and ASM tests within one library."""

from __future__ import annotations

import math
from functools import lru_cache
import numpy as np
from scipy.special import gammaln, logsumexp
from scipy.stats import binom, fisher_exact, hypergeom

def need(ok,message):
 if not ok:raise ValueError(message)

def canonical(x):
    a,b,c,d=x
    return min((a,b,c,d),(b,a,d,c),(c,d,a,b),(d,c,b,a),
               (a,c,b,d),(c,a,d,b),(b,d,a,c),(d,b,c,a))

@lru_cache(maxsize=200000)
def _log_fisher(x):
    a,b,c,d=x;n1=a+b;n2=c+d;total=n1+n2;col=a+c
    if not col or col==total: return 0.
    if total<=200:
        observed=math.comb(col,a)*math.comb(total-col,n1-a)
        numerator=sum(w for i in range(max(0,n1-(total-col)),min(n1,col)+1)
                      if (w:=math.comb(col,i)*math.comb(total-col,n1-i))<=observed)
        return math.log(numerator/math.comb(total,n1))
    p=float(fisher_exact([[a,b],[c,d]],alternative='two-sided').pvalue)
    if p>0: return math.log(p)
    # Preserve subnormal/underflow tails instead of returning zero or a clamped P.
    lo,hi=max(0,n1-(total-col)),min(n1,col)
    need(hi-lo<=2000000,'Fisher support too large for bounded underflow recovery')
    lp=hypergeom.logpmf(np.arange(lo,hi+1),total,col,n1)
    observed=float(hypergeom.logpmf(a,total,col,n1))
    answer=float(logsumexp(lp[lp<=observed+1e-10]))
    need(math.isfinite(answer) and answer<0,'Invalid Fisher log tail')
    return answer

def log_fisher(x):
    need(len(x)==4 and all(type(v) is int and v>=0 for v in x),'Invalid integer counts')
    need(x[0]+x[1]>0 and x[2]+x[3]>0,'Unobserved haplotype')
    return _log_fisher(canonical(x))

def log_bh(p):
    p=np.asarray(p,dtype='float64')
    need(p.ndim==1 and np.all(np.isfinite(p)) and np.all(p<=0),'Invalid log-P family')
    if not len(p):return p.copy()
    order=np.argsort(p,kind='stable')
    ranked=p[order]+math.log(len(p))-np.log(np.arange(1,len(p)+1,dtype='float64'))
    answer=np.empty_like(p);answer[order]=np.minimum(0,np.minimum.accumulate(ranked[::-1])[::-1])
    # Independent distinct-value/cumulative-multiplicity reconstruction.
    u,inv,n=np.unique(p,return_inverse=True,return_counts=True)
    q=np.minimum(0,np.minimum.accumulate((u+math.log(len(p))-np.log(np.cumsum(n)))[::-1])[::-1])[inv]
    need(np.allclose(answer,q,rtol=0,atol=1e-11),'Independent full-family BH differs')
    return answer

ALPHA=math.log(.05)

@lru_cache(maxsize=200000)
def log_binomial(a,b):
    n=a+b;k=min(a,b)
    if 2*k>=n-1:return 0.
    lp=float(binom.logcdf(k,n,.5))+math.log(2)
    if not math.isfinite(lp):
        j=np.arange(k+1,dtype=np.float64)
        lp=float(logsumexp(gammaln(n+1)-gammaln(j+1)-gammaln(n-j+1)-n*math.log(2)))+math.log(2)
    need(math.isfinite(lp),'Invalid binomial log P');return min(0.,lp)

def eligible(x,r,modality):
    if modality=='ASE':return sum(x)>=15
    if min(sum(x[:2]),sum(x[2:]))<8:return False
    if modality=='ASM':return r['mask']=='0'
    return x[0]+x[2]>0 and x[1]+x[3]>0

def effect(x):return x[0]/sum(x) if len(x)==2 else x[0]/sum(x[:2])-x[2]/sum(x[2:])

def effect_pass(x,modality):
    return modality!='ASAS' or 100*abs(x[0]*x[3]-x[1]*x[2])>=sum(x[:2])*sum(x[2:])

def sig(lp,x,modality):return (lp<=ALPHA if modality=='ASM' else lp<ALPHA) and effect_pass(x,modality)


def test_library(rows, assay):
    """One library of primary-filtered counts. Return eligible rows with log P, log q, effect and call."""
    if assay not in {"ASE", "ASAS", "ASM"}:
        raise ValueError("Expected ASE, ASAS or ASM")
    units = {"ASE": ("gene_id", "part_id", "block_id"), "ASAS": ("event_key", "block_id"),
             "ASM": ("chrom", "pos1", "ps")}[assay]
    columns = ("a", "b") if assay == "ASE" else ("a", "b", "c", "d")
    seen, libraries, accepted, counts, log_p = set(), set(), [], [], []
    for row in rows:
        libraries.add(row["library"])
        if len(libraries) != 1:
            raise ValueError("Supply one library per call")
        if assay == "ASAS" and row["event_type"] == "MXE":
            continue
        if assay == "ASAS" and row["event_type"] not in {"SE", "RI", "A5SS", "A3SS"}:
            raise ValueError("Unknown splicing event type")
        key = tuple(row[name] for name in units)
        if key in seen:
            raise ValueError(f"Duplicate unit {key}")
        seen.add(key)
        x = tuple(int(str(row[name])) for name in columns)
        if min(x) < 0:
            raise ValueError("Counts must be nonnegative")
        if assay == "ASM" and str(row["mask"]) not in {"0", "1"}:
            raise ValueError("Expected a binary disrupted-CpG mask")
        record = dict(row)
        if assay == "ASM":
            record["mask"] = str(row["mask"])
        if eligible(x, record, assay):
            accepted.append(record)
            counts.append(x)
            log_p.append(log_binomial(*x) if assay == "ASE" else log_fisher(x))
    log_q = log_bh(log_p)
    return [dict(row, effect=effect(x), log_p=p, log_q=float(q), p=math.exp(p), q=math.exp(q), significant=bool(sig(q, x, assay)))
            for row, x, p, q in zip(accepted, counts, log_p, log_q)]

def main():
    """Test one complete library supplied as a tab-separated table."""
    import argparse
    import csv
    import gzip
    from pathlib import Path

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("assay", choices=("ASE", "ASAS", "ASM"))
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.input.resolve() == args.output.resolve():
        parser.error("Use a separate output file")
    def open_table(path, mode):
        opener = gzip.open if path.suffix == ".gz" else open
        return opener(path, mode, encoding="utf-8", newline="")
    with open_table(args.input, "rt") as source:
        table = csv.DictReader(source, delimiter="\t")
        if not table.fieldnames:
            parser.error("Input has no header")
        fields = dict.fromkeys([*table.fieldnames, "effect", "log_p", "log_q", "p", "q", "significant"])
        results = test_library(table, args.assay)
    with open_table(args.output, "wt") as target:
        writer = csv.DictWriter(target, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
