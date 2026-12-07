"""Conversion-aware fragment/phase-set assignment and canonical CpG calls from Bismark."""

from __future__ import annotations

import collections, dataclasses, re
from collections import defaultdict
from typing import Dict, List, Mapping, MutableMapping, Tuple

def need(ok,message):
 if not ok:raise ValueError(message)

@dataclasses.dataclass(frozen=True)
class SNPInfo:
    pos0: int
    ps: str
    h1: str
    h2: str

@dataclasses.dataclass
class Fragment:
    qname: str
    cpg_calls: Dict[int, int]
    snp_calls: Dict[int, str]
    records: int = 0
    cpg_conflicts: int = 0
    snp_conflicts: int = 0

def merge_call(target: MutableMapping, conflicts: set, key, value) -> None:
    if key in conflicts:
        return
    if key not in target:
        target[key] = value
    elif target[key] != value:
        target.pop(key, None)
        conflicts.add(key)

def infer_ps_states(
    fragment: Fragment,
    snp_by_pos0: Mapping[int, SNPInfo],
    min_link_snps: int,
) -> Tuple[Dict[str, str], Dict[str, Tuple[int, int]]]:
    votes: Dict[str, List[int]] = collections.defaultdict(lambda: [0, 0])
    for pos0, base in fragment.snp_calls.items():
        info = snp_by_pos0.get(pos0)
        if info is None:
            continue
        if base == info.h1:
            votes[info.ps][0] += 1
        elif base == info.h2:
            votes[info.ps][1] += 1
    states: Dict[str, str] = {}
    vote_summary: Dict[str, Tuple[int, int]] = {}
    for ps, (h1_votes, h2_votes) in votes.items():
        vote_summary[ps] = (h1_votes, h2_votes)
        if h1_votes >= min_link_snps and h2_votes == 0:
            states[ps] = "H1"
        elif h2_votes >= min_link_snps and h1_votes == 0:
            states[ps] = "H2"
    return states, vote_summary

def allele_support(base, h1, h2, xg):
    matches = [i for i, allele in enumerate((h1, h2))
               if base == allele or (xg == "CT" and allele == "C" and base == "T")
               or (xg == "GA" and allele == "G" and base == "A")]
    return matches[0] if len(matches) == 1 else None

def classify(reads, links, contexts, incomplete=False):
    """Reconstruct legacy conversion, mate-conflict and exact-PS rules from atoms."""
    known = {a[0] for r in reads for a in r['snps']}
    eligible = known.intersection(links)
    calls, conflicts = {}, set()
    for r in reads:
        for p,base,_bq,_q in r['snps']:
            if p not in links or base not in 'ACGT': continue
            info = links[p]
            support = allele_support(base,info.h1,info.h2,r['xg'])
            normalized = (info.h1,info.h2)[support] if support is not None else base
            merge_call(calls,conflicts,p,normalized)
    states,votes = infer_ps_states(Fragment('replay',{},calls),links,1)
    if incomplete: return 'INCOMPLETE_FETCH_CONTEXT','.','.'
    if len(votes)>1: return 'MULTIPLE_PHASE_SETS','.','.'
    if len(states)==1:
        ps,hap = next(iter(states.items()))
        return 'ASSIGNED',ps,hap
    state = ('CONFLICTING_HAPLOTYPES' if votes else 'MATE_SNP_CONFLICT' if conflicts else
             'NO_KNOWN_SNV_OVERLAP' if not known else 'NO_ELIGIBLE_PHASED_LINK' if not eligible else
             'NO_USABLE_LINK_BASE' if not calls else 'NO_ALLELE_SUPPORT')
    return state,'.','.'

def read_cpgs(read):
    """Decode methylated/unmethylated CpGs in canonical 1-based dyad coordinates."""
    seq,xm=read['sequence'],read['XM']
    if xm=='.' or read['XG'] not in ('CT','GA'):
        return {}
    need(len(xm)==len(seq),'XM/sequence length differs')
    q=0
    ref=int(read['start0'])+1-int(read['XG']=='GA')
    calls={}
    tokens=re.findall(r'(\d+)([MIDNSHP=X])',read['cigar'])
    need(''.join(n+op for n,op in tokens)==read['cigar'],'Invalid CIGAR')
    for length,op in tokens:
        n=int(length)
        if op in 'M=X':
            for off,symbol in enumerate(xm[q:q+n]):
                if symbol in 'Zz':
                    calls[ref+off]='M' if symbol=='Z' else 'U'
        if op in 'MIS=X':
            q+=n
        if op in 'MDN=X':
            ref+=n
    need(q==len(seq),'CIGAR/sequence length differs')
    return calls

def raw_calls(reads):
    obs=defaultdict(lambda: defaultdict(set))
    for r in reads:
        for p,v in read_cpgs(r).items():
            obs[p][v].add(int(r['read_index']))
    return {p:(next(iter(v)),next(iter(v.values()))) for p,v in obs.items() if len(v)==1}


def view_rows(lib,reg,fid,e,rr,mask,phase,sites):
    a,t=lib.split('_');ch=reg['chrom']
    consensus=raw_calls(rr)
    names={(r['RG'],r['qname']) for r in rr}
    need(len(names)==1 and next(iter(names))[1]==e['qname'],'Conflicting physical template identity')
    rg,name=next(iter(names))
    minq=min(int(r['MAPQ']) for r in rr)
    retained={p:v for p,v in consensus.items() if mask.get(p)==0}
    for focal in e['owned']:
        o=phase[focal]
        if not o['phase_resolved'] or e['ps']!=o['PS'] or mask.get(focal)!=0:
            continue
        need(focal in retained and retained[focal][0]==e['owned'][focal],'BAM and production focal call differ')
        group='ALT' if e['hap']==o['ALT_hap'] else 'REF'
        value,support=retained[focal]
        for neighbor,(v,ns) in sorted(retained.items()):
            if neighbor==focal:
                continue
            common=support & ns
            if not common:
                mate={int(r['read_index']):int(r['flag']) & 192 for r in rr}
                need({frozenset(mate[i] for i in s) for s in (support,ns)}=={frozenset({64}),frozenset({128})},'Split reads cannot be verified as complementary mates')
            yield dict(animal=a,tissue=t,chrom=ch,focal=focal,neighbor=neighbor,anchor=sites[ch,focal]['anchor'],
                       PS=e['ps'],allele=group,native_hap=e['hap'],pattern=value+v if focal<neighbor else v+value,
                       support='SAME_READ' if common else 'MATES_ONLY',RG=rg,qname=name,tile=reg['task_id'],fragment_id=fid,
                       supporting_SNPs=';'.join(map(str,e['supporting'])),min_MAPQ=minq)
