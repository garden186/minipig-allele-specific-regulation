"""Bulk methylation versus genotype and matched tissue direction across animals."""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from statistics import median
import pandas as pd

ANIMALS="0235 0242 0276 0309 0326 0349 0355 0377 0384 0385".split()

TISSUES=("Heart","Kidney","Liver")

POLICIES=(("any_callable",1,1),("two_animals_per_hom",1,2),("depth16_two_per_hom",16,2))

def individual_rows(sites,genotypes,bulk,het):
    rows=[]
    for site in sites:
        c,p=site["chrom"],int(site["CpG"]); ac,ap,_,_=site["anchor"].split(":")
        for a in ANIMALS:
            gt=genotypes[a,ac,int(ap)]
            for t in TISSUES:
                k=a,t,c,p
                mask,m,u,unc,conf=bulk[k]
                status="CALLABLE" if m+u else "NO_CALLABLE_FRAGMENT"
                if mask=="1": status="GENOTYPE_DISRUPTED"
                if mask=="": status="NO_RETAINED_COVERAGE"
                if k in het:
                    h=het[k]
                    hm=int(h["ALT_m"])+int(h["REF_m"])
                    hn=int(h["ALT_n"])+int(h["REF_n"])
                    if mask!="0" or hm>m or hn-hm>u:
                        raise ValueError(f"Bulk counts do not contain frozen assigned counts: {k}")
                rows.append(dict(chrom=c,CpG=p,gene=site["gene"],anchor=site["anchor"],animal=a,tissue=t,
                            gt_status=gt["status"],gt_class=gt["gt_class"],genotype=gt["genotype"],wgbs_status=status,
                            mask=mask,methylated=m,unmethylated=u,callable=m+u,uncallable=unc,mate_conflict=conf,
                            total_pct=Fraction(100*m,m+u) if status=="CALLABLE" else None))
    return rows

def numeric_sign(x):
    return int(x>0)-int(x<0)

def direction(observed,expected):
    if observed is None: return "NOT_EVALUABLE"
    if not expected: return "NO_PREDICTED_DIRECTION"
    if observed==0: return "TIE"
    return "AGREE" if numeric_sign(observed)==expected else "OPPOSITE"

def summarize(sites,rows,switches):
    by=defaultdict(list)
    for row in rows: by[row["chrom"],row["CpG"]].append(row)
    groups=[]; contrasts=[]; paired=[]; focal=[]
    for site in sites:
        c,p=site["chrom"],int(site["CpG"]); ref,alt=site["anchor"].split(":")[-2:]
        head=dict(chrom=c,CpG=p,gene=site["gene"],anchor=site["anchor"],focal=site["focal"],
                  profile_class=site["profile_class"],known_METAP1D=int(site["dosage_check_status_here"]=="previously_examined_METAP1D"))
        predictions={t:numeric_sign(float(site[f"{t}_median_d_pp"])) for t in TISSUES}
        sign=predictions[site["focal"]]
        lower=(alt+"/"+alt if sign<0 else ref+"/"+ref if sign>0 else "")
        if lower!=site["predicted_lower_homozygote_focal"]: raise ValueError(f"Prediction file inconsistency: {c}:{p}")
        for policy,depth,min_group in POLICIES:
            values=defaultdict(dict)
            for r in by[c,p]:
                if r["gt_status"]=="PASS" and r["wgbs_status"]=="CALLABLE" and r["callable"]>=depth:
                    values[r["tissue"],r["gt_class"]][r["animal"]]=r["total_pct"]
            for t in TISSUES:
                med={}; ns={}
                for g in ("RR","RA","AA"):
                    v=values[t,g]
                    ns[g]=len(v); med[g]=median(v.values()) if v else None
                    groups.append(dict(**head,policy=policy,tissue=t,gt_class=g,n=len(v),animals=",".join(sorted(v)),
                                       median_pct=med[g],min_pct=min(v.values()) if v else None,max_pct=max(v.values()) if v else None))
                eligible=min(ns["RR"],ns["AA"])>=min_group
                short=[g for g in ("RR","AA") if ns[g]<min_group]
                effect=med["AA"]-med["RR"] if eligible else None
                call=direction(effect,predictions[t])
                ordered="NOT_EVALUABLE"
                if eligible and ns["RA"] and predictions[t]:
                    expected_step=predictions[t]
                    steps=[(med["RA"]-med["RR"])*expected_step,(med["AA"]-med["RA"])*expected_step]
                    ordered="EXPECTED_STRICT_ORDER" if min(steps)>0 else ("WEAK_ORDER_WITH_TIE" if min(steps)==0 else "NOT_EXPECTED_ORDER")
                row=dict(**head,policy=policy,tissue=t,n_RR=ns["RR"],n_RA=ns["RA"],n_AA=ns["AA"],
                         het_predicted_sign_ALT_minus_REF=predictions[t],RR_median_pct=med["RR"],RA_median_pct=med["RA"],
                         AA_median_pct=med["AA"],AA_minus_RR_pp=effect,direction_result=call,
                         insufficient_homozygote_groups=",".join(short),dosage_order=ordered)
                contrasts.append(row)
                if t==site["focal"]: focal.append(row)
            # Difference of *within-animal* tissue changes between the two homozygote groups.
            for t,u in (("Heart","Kidney"),("Heart","Liver"),("Kidney","Liver")):
                diff={}; ng={}; ids={}; same={}
                for g in ("RR","AA"):
                    common=sorted(values[t,g].keys() & values[u,g].keys())
                    ids[g]=",".join(common); ng[g]=len(common)
                    diff[g]=median(values[t,g][a]-values[u,g][a] for a in common) if common else None
                    for tissue in (t,u):
                        same[tissue,g]=median(values[tissue,g][a] for a in common) if common else None
                observed=diff["AA"]-diff["RR"] if min(ng.values())>=min_group else None
                pred=float(site[f"{t}_median_d_pp"])-float(site[f"{u}_median_d_pp"])
                effect_t=same[t,"AA"]-same[t,"RR"] if observed is not None else None
                effect_u=same[u,"AA"]-same[u,"RR"] if observed is not None else None
                pair=t+"-"+u
                flagged=pair in site["switch_pairs_20pp"].split(";")
                prior=switches.get((c,p,pair))
                if flagged != (prior is not None): raise ValueError("Switch prediction inventory mismatch")
                switch_check=""
                if flagged:
                    if observed is None: switch_check="NOT_EVALUABLE"
                    else:
                        directions=[direction(e,numeric_sign(float(prior[k]))) for e,k in
                                    [(effect_t,"median_d_A_pp"),(effect_u,"median_d_B_pp")]]
                        switch_check="BOTH_DIRECTIONS_AGREE" if directions==["AGREE","AGREE"] else "+".join(directions)
                paired.append(dict(**head,policy=policy,pair=t+"-"+u,n_RR=ng["RR"],n_AA=ng["AA"],
                                   RR_animals=ids["RR"],AA_animals=ids["AA"],het_signed_median_contrast_pp=pred,
                                   RR_paired_tissue_delta_pp=diff["RR"],AA_paired_tissue_delta_pp=diff["AA"],
                                   AA_minus_RR_paired_delta_pp=observed,result=direction(observed,numeric_sign(pred)),
                                   frozen_het_switch_20pp=int(flagged),first_matched_AA_minus_RR_pp=effect_t,
                                   second_matched_AA_minus_RR_pp=effect_u,switch_check=switch_check))
    summaries=[]
    for policy,_,_ in POLICIES:
        ss=[r for r in focal if r["policy"]==policy]
        for label,members in ([("all94",ss),("excluding_known_METAP1D",[r for r in ss if not r["known_METAP1D"]])]
                              +[(cl,[r for r in ss if r["profile_class"]==cl]) for cl in sorted({r["profile_class"] for r in ss})]):
            counts=Counter(r["direction_result"] for r in members)
            n=sum(counts[g] for g in ("AGREE","OPPOSITE","TIE"))
            order=[r["dosage_order"] for r in members if r["dosage_order"]!="NOT_EVALUABLE"]
            summaries.append(dict(policy=policy,subset=label,total_CpGs=len(members),evaluable=n,
                                  agree=counts["AGREE"],opposite=counts["OPPOSITE"],tie=counts["TIE"],
                                  not_evaluable=counts["NOT_EVALUABLE"],no_prediction=counts["NO_PREDICTED_DIRECTION"],
                                  agreement_fraction_including_ties=Fraction(counts["AGREE"],n) if n else None,
                                  evaluable_three_genotypes=len(order),expected_strict_order=order.count("EXPECTED_STRICT_ORDER")))
    return groups,contrasts,paired,summaries


def figure6a_points(tissue_contrasts, dosage_contrasts):
    """Build one point per significant CpG–anchor–tissue pair using matched homozygotes."""
    tissue = pd.DataFrame(tissue_contrasts).copy()
    dosage = pd.DataFrame(dosage_contrasts).copy()
    keys = ['chrom', 'CpG', 'anchor', 'pair']
    for frame in (tissue, dosage):
        frame['chrom'] = frame.chrom.astype(str)
        frame['CpG'] = pd.to_numeric(frame.CpG, errors='raise')
    if not (tissue.pair == tissue.first_tissue + '-' + tissue.second_tissue).all():
        raise ValueError('Tissue labels must follow the order in the pair.')
    significant = tissue.significant.astype(str).str.lower().map(
        {'true': True, 'false': False, '1': True, '0': False})
    if significant.isna().any():
        raise ValueError('Invalid significance indicator.')
    matched = dosage.loc[dosage.policy == 'any_callable']
    points = tissue.loc[significant].merge(matched, on=keys, how='left',
                                             validate='one_to_one', suffixes=('', '_hom'),
                                             indicator=True)
    if (points['_merge'] != 'both').any():
        raise ValueError('Missing dosage records for significant contrasts.')
    for col in ['n_RR', 'n_AA']:
        points[col] = pd.to_numeric(points[col], errors='raise')
    points = points.loc[(points.n_RR >= 1) & (points.n_AA >= 1)].copy()
    columns = ['second_minus_first_medians_pp', 'first_matched_AA_minus_RR_pp',
               'second_matched_AA_minus_RR_pp']
    for col in columns:
        points[col] = points[col].map(float)
    if points[columns].isna().any().any():
        raise ValueError('Missing effect for an eligible tissue contrast.')
    points['x_het_second_minus_first_pp'] = points.second_minus_first_medians_pp
    points['y_hom_second_minus_first_pp'] = (
        points.second_matched_AA_minus_RR_pp - points.first_matched_AA_minus_RR_pp)
    return points.drop(columns='_merge').sort_values(['pair', 'chrom', 'CpG', 'anchor'])
