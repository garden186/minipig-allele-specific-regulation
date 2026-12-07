"""Assign an informative RNA fragment to a native haplotype block or event path."""

from __future__ import annotations

from collections import defaultdict

def assign(observations,source):
    sets=set();votes=set();bad=False
    for o in observations:
        m=o['marker']
        if source not in m:continue
        bases={x['base'] for x in o['calls'] if x['BQ'] is not None and x['BQ']>=o['BQ_cutoff']}
        if not bases:continue
        z=m[source];sets.add(z['block'])
        if len(bases)!=1 or not bases<={m['ref'],m['alt']}:bad=True
        else:votes.add(0 if next(iter(bases))==z['first'] else 1)
    if len(sets)>1:status='MULTIPLE_BLOCKS'
    elif bad or len(votes)>1:status='ALLELE_OR_PHASE_CONFLICT'
    elif not votes:status='NO_INFORMATIVE_MARKER'
    else:status='ASSIGNED'
    return dict(status=status,block=next(iter(sets)) if len(sets)==1 else '',
                hap_index=next(iter(votes)) if status=='ASSIGNED' else None,observed_blocks=sorted(sets))

def predict(path,observed,models,genes,event,allowed=None):
 """Original native-source engine rules, recomputed per fragment/event across all blocks."""
 grouped=defaultdict(list);gs=set()
 for o in observed:
  sid=o['snp_id'];m=models.get(sid)
  if m is None or (allowed is not None and sid not in allowed):continue
  relevant={g for g in m['genes'] if genes[g]['strand']==event['strand']}
  if o['status']=='OBSERVED':gs.update(relevant)
  if o['status']!='NO_QUALIFIED_BASE' and event['gene_id'] in relevant:grouped[m['block']].append((o,m))
 if not grouped:return {'':('PATH_CONFLICT' if not path else 'NO_PHASE_MARKER','',False)}
 result={}
 for bid,votes in grouped.items():
  hs=set();bad=False
  for o,m in votes:
   a,b=m['ab'];hap='H1' if o['base']==a else 'H2' if o['base']==b else ''
   if o['status']!='OBSERVED' or not hap:bad=True
   else:hs.add(hap)
  status='PATH_CONFLICT' if not path else 'PHASE_CONFLICT' if bad or len(hs)!=1 else 'AMBIGUOUS_ALLELE_GENE' if gs!={event['gene_id']} else 'ASSIGNED'
  hap=next(iter(hs)) if status=='ASSIGNED' else ''
  common=status=='ASSIGNED' and any(r['region_class']=='COMMON' and r['start0']<=int(o['snp_id'].rsplit('_',3)[1])-1<r['end0'] for o,m in votes for r in event['regions'])
  result[bid]=(status,hap,common)
 return result

def count_ase_parts(fragments, source):
    """Input observations already contain the primary eligible phASER markers and BQ cutoff of 10."""
    counts = defaultdict(lambda: [0, 0])
    for fragment in fragments:
        if fragment["duplicate_any"] or fragment["gene_status"] != "UNIQUE":
            continue
        assignment = assign(fragment["observations"], source)
        if assignment["status"] != "ASSIGNED":
            continue
        for part in fragment["TPM_positive_part_ids"]:
            key = fragment["gene_id"], part, assignment["block"]
            counts[key][assignment["hap_index"]] += 1
    return dict(counts)
