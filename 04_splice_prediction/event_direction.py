"""Orient candidate variants to observed RNA and summarize event-exclusive splice-site evidence."""

from __future__ import annotations

import math, statistics
from statistics import median
import numpy as np

def phase_link(alleles,key,ph,edge,min_anchors=2):
    alt=key.rsplit(':',1)[1]
    if key in alleles:return 'DIRECT_NATIVE',1 if alleles[key][0]==alt else 2
    if ph is None:return 'NO_WGS_PHASE',None
    n=edge or [0,0]
    if n[0] and n[1]:return 'MIXED_ORIENTATION',None
    if sum(n)<min_anchors:return 'INSUFFICIENT_SHARED_ANCHORS',None
    h=tuple(reversed(ph[1])) if n[1] else ph[1]
    return 'WGS_NATIVE_BRIDGE',1 if h[0]==alt else 2

EPS = 1e-6  # Existing prediction direction numerical tolerance, not a score-selection cutoff.

def sign(x, eps=1e-9): return 1 if x > eps else -1 if x < -eps else 0

def number(x): return float(x) if x not in ('', None) else None

def med(x): return median(x) if x else ''

def prediction(rows, event):
 """Classify opposing effects at path-specific sites as conflicting at each threshold."""
 by={r[0]:r for r in rows}; directional=[]; shared=[]; missing=[]
 for s in event['sites']:
  r=by.get(s['name'])
  if r is None or r[1]!='OK': missing.append(s['name']); continue
  d=r[2]; coef=s['path1_sign']
  item=(s['name'],d*coef,d,r[3],r[4],r[5])
  (directional if coef else shared).append(item)
 votes={sign(x[1],EPS) for x in directional}-{0}
 top=max(directional,key=lambda x:abs(x[1]),default=('',0.,0.,'', '', ''))
 max_shared=max((abs(x[2]) for x in shared),default=0.)
 def full(t):
  vv={sign(x[1],EPS) for x in directional if abs(x[1])>=t}-{0}
  ss=[x for x in shared if abs(x[2])>=t and sign(x[2],EPS)]
  if len(vv)>1: return 'CONFLICTING_SITES',0
  if ss: return 'SHARED_SITE_AMBIGUOUS',0
  if vv:return 'DIRECTIONAL_SUPPORT',next(iter(vv))
  if not directional:return 'DIRECTIONAL_SITES_UNAVAILABLE',0
  return 'NO_CHANGE_ABOVE_THRESHOLD',0
 state,direction=full(0.)
 out=dict(raw_directional_site_direction=next(iter(votes)) if len(votes)==1 else 0,
          directional_site_conflict=int(len(votes)>1),max_abs_directional_delta=abs(top[1]),
          largest_directional_site=top[0],largest_site_delta=top[2],largest_site_REF=top[3],largest_site_ALT=top[4],largest_site_pos1=top[5],
          max_positive_path_delta=max((x[1] for x in directional if x[1]>0),default=0.),
          max_negative_path_delta=max((-x[1] for x in directional if x[1]<0),default=0.),
          max_abs_shared_delta=max_shared,shared_site_changed=int(max_shared>EPS),
          available_directional_sites=len(directional),missing_sites=';'.join(missing),
          support_coverage='PARTIAL' if missing else 'ALL_EVENT_SITES',
          raw_full_path_state=state,raw_full_path_direction=direction)
 for t, label in [(0.01,'001'),(0.05,'005'),(0.1,'010'),(0.2,'020')]:
  st,di=full(t);out['state_at_'+label]=st;out['direction_at_'+label]=di
 return out

def aggregate(rr, clean=False):
 rows=[r for r in rr if not(clean and r['genotype_review_flag']=='DISCORDANT_RECALL_ORIGINAL_RETAINED')]
 gs={g:[r for r in rows if r['gt']==g] for g in ['RR','RA','AA','UNRESOLVED']}
 bb={g:[float(r['bulk']) for r in gs[g] if r['bulk']!=''] for g in ['RR','RA','AA']}
 mm={g:med(vals) for g,vals in bb.items()}
 het=[r for r in rows if r['het_testable']=='1' and r['ref']!='' and r['alt']!='']
 dd=[float(r['alt'])-float(r['ref']) for r in het]
 hd=mm['AA']-mm['RR'] if mm['AA']!='' and mm['RR']!='' else ''
 signs={sign(d) for d in dd}-{0}; mixed=any(r['block_mixed']=='1' for r in rows)
 state='CONCORDANT'
 if hd=='':state='MISSING_HOMOZYGOTE_GROUP'
 elif not dd:state='NO_TESTABLE_ORIENTED_HET'
 elif mixed or len(signs)>1:state='MIXED_HET_DIRECTION'
 elif not signs:state='HET_TIE'
 elif sign(hd)==0:state='HOMOZYGOTE_TIE'
 elif sign(hd)!=next(iter(signs)):state='DISCORDANT'
 pairs=[a-r for a in bb['AA'] for r in bb['RR']]
 target=next(iter(signs)) if len(signs)==1 else 0
 pair_match=sum(sign(p)==target for p in pairs) if target else 0
 fully=bool(pairs and target and pair_match==len(pairs))
 r=dict(n_RR=len(gs['RR']),n_RA=len(gs['RA']),n_AA=len(gs['AA']),n_unresolved=len(gs['UNRESOLVED']),
        **{f'n_{g}_bulk':len(bb[g]) for g in bb},**{g+'_bulk_median':mm[g] for g in bb},AA_minus_RR_bulk_pp=hd,
        n_oriented_het=sum(r['ref']!='' and r['alt']!='' for r in rows),n_testable_oriented_het=len(het),
        n_linked_significant_het=sum(r['linked_significant']=='1' for r in rows),n_mixed_blocks=sum(r['block_mixed']=='1' for r in rows),
        het_ALT_minus_REF_median_pp=med(dd),het_ALT_minus_REF_min_pp=min(dd) if dd else '',het_ALT_minus_REF_max_pp=max(dd) if dd else '',
        n_positive_testable_het=sum(sign(d)>0 for d in dd),n_negative_testable_het=sum(sign(d)<0 for d in dd),n_zero_testable_het=sum(sign(d)==0 for d in dd),
        RNA_direction_status=state,observed_path_direction=target,homo_pair_concordant=pair_match,homo_pair_total=len(pairs),
        homo_all_pairs_same_direction=int(fully),
        RR_bulk_min=min(bb['RR']) if bb['RR'] else '',RR_bulk_max=max(bb['RR']) if bb['RR'] else '',
        AA_bulk_min=min(bb['AA']) if bb['AA'] else '',AA_bulk_max=max(bb['AA']) if bb['AA'] else '',
        minimum_bulk_JC=min((int(r['i'])+int(r['s']) for r in rows if r['bulk']!='' and r['gt'] in ('RR','AA')),default=''),
        event_testable_animals=sum(r['event_testable']=='1' for r in rr),event_significant_animals=sum(r['event_significant']=='1' for r in rr),
        **{g+'_animal_ids':';'.join(r['animal'] for r in gs[g]) for g in gs},
        oriented_het_animal_ids=';'.join(r['animal'] for r in het),
        linked_significant_het_animal_ids=';'.join(r['animal'] for r in rows if r['linked_significant']=='1'))
 if all(mm[g]!='' for g in bb) and target:
  r['bulk_three_genotype_order']='MONOTONIC' if target*(mm['RA']-mm['RR'])>=-1e-9 and target*(mm['AA']-mm['RA'])>=-1e-9 else 'NON_MONOTONIC'
 else:r['bulk_three_genotype_order']='NOT_EVALUABLE'
 return r

def model_state(d,stat):
    prefix=f'PG4_{stat}_'
    delta=d[prefix+'raw_directional_site_direction'];exp=d.observed_ALT_minus_REF_sign
    full=d[prefix+'raw_full_path_state'];conf=d[prefix+'directional_site_conflict']
    return np.select([d.step1_het_direction_state.ne('ONE_DIRECTION'),delta.eq(exp)&full.eq('DIRECTIONAL_SUPPORT'),delta.eq(exp)&full.eq('SHARED_SITE_AMBIGUOUS'),delta.ne(0)&delta.eq(-exp),conf.eq(1),full.eq('DIRECTIONAL_SITES_UNAVAILABLE')],['NOT_EVALUATED_HET_NOT_UNIFORM','MATCH_FULL_PATH','MATCH_SITE_ONLY_FULL_PATH_UNDETERMINED','OPPOSITE','MODEL_SITE_DIRECTIONS_CONFLICT','NO_PATH_SPECIFIC_SITE_OUTPUT'],'ZERO_CHANGE_AT_PATH_SPECIFIC_SITES')


def median_site_delta(alt_minus_ref):
    """Four signed deltas at one site, keyed by model tissue. Missing scores remain missing."""
    tissues = ("brain", "heart", "liver", "testis")
    values = [alt_minus_ref.get(t) for t in tissues]
    if any(v is None or not math.isfinite(v) for v in values):
        return None
    return statistics.median(values)
