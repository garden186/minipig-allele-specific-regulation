"""ART3 and ANKRD23 haplotype reconstruction and ranking of SNP partitions."""
import numpy as np
import pandas as pd


def consensus_classes(models, tagged, tissues, labels):
    """Rank inclusion within each equally fitting minimal partition of the specified size."""
    top = models.loc[models.score == models.score.max()]
    top = top.loc[(top.k == top.k.min()) & (top.n_classes == len(labels))]
    if top.empty:
        raise ValueError('No minimal best-scoring partition has the requested number of classes.')
    evidence = tagged.loc[tagged.tissue.isin(tissues)]
    assignments = []
    for partition in top.cls:
        medians = evidence.groupby(evidence.hap.map(partition)).pct.median().sort_values(ascending=False)
        ranks = dict(zip(medians.index, labels))
        for group in medians.index[medians.duplicated(keep=False)]:
            ranks[group] = None
        assignments.append({hap: ranks.get(group) for hap, group in partition.items()})
    result = {}
    for hap in assignments[0]:
        values = {model[hap] for model in assignments}
        result[hap] = values.pop() if len(values) == 1 else None
    return result


def figure3a_points(model, whole_counts):
    """Combine phased pairs with Table S10 whole-sample counts for same-group animals."""
    event = model['summary']['event']
    classes = model['figure_classes']
    diplotypes = model['fine_diplotypes']
    columns = ['event', 'tissue', 'animal', 'haplotype', 'class', 'psi_pct', 'note']
    points = []
    tissues = ['Heart', 'Loin', 'Tenderloin']
    measurements = whole_counts.loc[(whole_counts.event == event) & whole_counts.tissue.isin(tissues)]
    if measurements.duplicated(['animal', 'tissue']).any():
        raise ValueError('Expected one whole-sample record per animal and tissue.')
    for row in measurements.itertuples():
        left, right = sorted(diplotypes[row.animal])
        same_group = classes[left] is not None and classes[left] == classes[right]
        if not same_group or pd.isna(row.inclusion) or pd.isna(row.skipping):
            continue
        total = row.inclusion + row.skipping
        if total > 0:
            points.append((event, row.tissue, row.animal, left + '/' + right, classes[left],
                           100 * row.inclusion / total, 'same_group'))
    for row in model['tagged_inclusion'].itertuples():
        left, right = diplotypes[row.animal]
        if row.tissue not in tissues or None in (classes[left], classes[right]) or classes[left] == classes[right]:
            continue
        points.append((event, row.tissue, row.animal, row.hap, classes[row.hap], row.pct,
                       'pair_sig' if row.sig == '1' else 'pair_ns'))
    return pd.DataFrame(points, columns=columns)


def rank_models(event, event_table, predictions, animals):
    """Supply the recovered event and candidate tables as string-valued DataFrames (as in pandas read_csv(dtype=str))."""
    EV, ev, pr, ANIMALS = event, event_table.copy(), predictions.copy(), list(animals)
    CHECKS = []
    def check(n, ok):
        assert ok, n; CHECKS.append(n)
    VARS = sorted(ev.variant.unique(), key=lambda v: int(v.split(":")[1]))
    GT = ev.groupby(["variant", "animal"]).genotype.first()
    GTc = ev.groupby(["variant", "animal"]).gt.first()
    def alleles(v, a):
        if GTc[(v, a)] == "UNRESOLVED": return None
        return GT[(v, a)].split("/")
    # ================= layer 1: haplotype types from homozygous animals, then pair every animal (complement types added when needed)
    def hom_animal(a):
        return all((alleles(v, a) is None) or alleles(v, a)[0] == alleles(v, a)[1] for v in VARS)
    TYPES = []          # list of dict variant -> allele (None = unknown)
    def same(t, h):     # compatible at all known positions
        return all(t[v] is None or h[v] is None or t[v] == h[v] for v in VARS)
    def add_type(h):
        for i, t in enumerate(TYPES):
            if same(t, h):
                for v in VARS:
                    if t[v] is None: t[v] = h[v]
                return i
        TYPES.append(dict(h)); return len(TYPES) - 1
    DIP = {}
    for a in ANIMALS:
        if hom_animal(a):
            i = add_type({v: (alleles(v, a)[0] if alleles(v, a) else None) for v in VARS}); DIP[a] = (i, i)
    for _ in range(3):
        for a in ANIMALS:
            if a in DIP: continue
            for i, t in enumerate(list(TYPES)):
                comp, ok = {}, True
                for v in VARS:
                    g = alleles(v, a)
                    if g is None: comp[v] = None; continue
                    if t[v] is None: comp[v] = None if g[0] != g[1] else g[0]; continue
                    if t[v] not in g: ok = False; break
                    o = list(g); o.remove(t[v]); comp[v] = o[0]
                if ok: DIP[a] = (i, add_type(comp)); break
    check("every animal explained by a pair of haplotype types", set(DIP) == set(ANIMALS))
    # ---- inclusion per haplotype in each testable heterozygous library; homozygous-type animals use all fragments
    ORI = ev[ev.hap_status == "ORIENTED_TESTABLE"]
    rows = []
    for (a, tis), sub in ev.groupby(["animal", "tissue"]):
        t1, t2 = DIP[a]; r0 = sub.iloc[0]
        if r0.RNA_status != "MEASURED": continue
        if t1 == t2:
            i_, s_ = int(r0.i), int(r0.s)
            if i_ + s_ > 0: rows.append(dict(animal=a, tissue=tis, type=t1, inclusion=i_, skipping=s_, kind="HOM_ALL_FRAGMENTS", sig=None, q=None, block=None))
            continue
        o = ORI[(ORI.animal == a) & (ORI.tissue == tis)]
        if o.empty: continue
        o = o.assign(n=o[["ri", "rs", "ai", "ass"]].astype(int).sum(axis=1)).sort_values("n", ascending=False)
        k = o.iloc[0]; ref, alt = k.variant.split(":")[2:]
        tref = [t for t in (t1, t2) if TYPES[t][k.variant] == ref]; talt = [t for t in (t1, t2) if TYPES[t][k.variant] == alt]
        check(f"{a} {tis}: phasing SNP {k.variant} separates the two types", len(tref) == 1 and len(talt) == 1)
        for r in o.itertuples():          # every oriented row in the same block must agree with the type alleles
            if r.block != k.block: continue
            rf, al = r.variant.split(":")[2:]
            same_ = (r.ri, r.rs) == (k.ri, k.rs)
            if not same_: check(f"{a} {tis} {r.variant}: counts swap", (r.ri, r.rs) == (k.ai, k.ass))
            exp_ref_type = tref[0] if same_ else talt[0]
            check(f"{a} {tis} {r.variant}: phased alleles fit the types", TYPES[exp_ref_type][r.variant] == rf)
        rows.append(dict(animal=a, tissue=tis, type=tref[0], inclusion=int(k.ri), skipping=int(k.rs), kind="HAP_TAGGED", sig=k.sig, q=k.q, block=k.block))
        rows.append(dict(animal=a, tissue=tis, type=talt[0], inclusion=int(k.ai), skipping=int(k.ass), kind="HAP_TAGGED", sig=k.sig, q=k.q, block=k.block))
    HI = pd.DataFrame(rows); HI["pct"] = 100 * HI.inclusion / (HI.inclusion + HI.skipping)
    # name types by level (median haplotype-tagged inclusion across tissues with k > 0): H, then L / L1, L2...
    SIGT = sorted(ev[ev.event_significant == "1"].tissue.unique())
    lev = HI[HI.tissue.isin(SIGT)].groupby("type").pct.median().reindex(range(len(TYPES)))
    order = list(lev.sort_values(ascending=False).index)
    copies = {t: sum((DIP[a][0] == t) + (DIP[a][1] == t) for a in ANIMALS) for t in range(len(TYPES))}
    first_pos = {t: tuple(TYPES[t][v] or "N" for v in VARS) for t in range(len(TYPES))}
    NAME = {t: "abcdefghij"[j] for j, t in enumerate(sorted(range(len(TYPES)), key=lambda t: (-copies[t], first_pos[t])))}
    HI["hap"] = HI.type.map(NAME)
    DIPN = {a: "/".join(sorted([NAME[t] for t in DIP[a]], key=lambda x: (x != "H", x))) for a in ANIMALS}
    # contrasts = heterozygous libraries with a testable block
    C = HI[HI.kind == "HAP_TAGGED"].pivot_table(index=["animal", "tissue", "sig", "q"], columns="hap", values="pct").reset_index()
    # ================= layer 2 + model search: a SNP is a one-SNP haplotype model; SNP sets of size 1..3 define haplotype classes
    pr = pr[pr.event == EV].drop_duplicates("variant").set_index("variant")
    phased_libs = ORI.groupby("variant").apply(lambda x: x[["animal", "tissue"]].drop_duplicates().shape[0])
    NT = len(TYPES)
    FT = [NAME[t] for t in order]                       # fine haplotypes, ordered by level
    PART = {}                                           # SNP -> partition of fine types (tuple of alleles in FT order)
    for v in VARS:
        al = tuple(TYPES[t][v] for t in order)
        if None not in al and len(set(al)) == 2: PART[v] = al
    CT = []
    for r in C.itertuples():
        h1, h2 = [NAME[t] for t in DIP[r.animal]]
        CT.append(dict(animal=r.animal, tissue=r.tissue, sig=r.sig == "1", h1=h1, h2=h2, p1=getattr(r, h1), p2=getattr(r, h2)))
    HT = HI[HI.kind == "HAP_TAGGED"].copy()
    BULK_PCT = {}
    for (a, t), r0 in ev.drop_duplicates(["animal", "tissue"]).set_index(["animal", "tissue"]).iterrows():
        if r0.RNA_status == "MEASURED" and int(r0.i) + int(r0.s) > 0: BULK_PCT[(a, t)] = 100 * int(r0.i) / (int(r0.i) + int(r0.s))
    def evaluate(cls):            # cls: fine haplotype name -> class label
        lev = HT.assign(c=HT.hap.map(cls)).groupby(["tissue", "c"]).pct.median()
        res = dict(sig_explained=0, sig_contradicted=0, sig_not_split=0, ns_split=0, ns_not_split=0)
        for c in CT:
            c1, c2 = cls[c["h1"]], cls[c["h2"]]
            if c1 == c2: res["sig_not_split" if c["sig"] else "ns_not_split"] += 1; continue
            if not c["sig"]: res["ns_split"] += 1; continue
            pred = np.sign(lev[(c["tissue"], c1)] - lev[(c["tissue"], c2)]); obs = np.sign(c["p1"] - c["p2"])
            res["sig_explained" if pred == obs else "sig_contradicted"] += 1
        res["n_classes"] = len(set(cls.values()))
        # all-fragment agreement: within each significant tissue, pairs of animals whose bulk inclusion order matches the order of
        # their predicted diplotype levels (mean of the two class levels); pairs with equal predicted level are skipped
        agree = tot = 0
        for t in SIGT:
            pts = []
            for a in ANIMALS:
                b = BULK_PCT.get((a, t))
                c1, c2 = cls[NAME[DIP[a][0]]], cls[NAME[DIP[a][1]]]
                if b is None or (t, c1) not in lev or (t, c2) not in lev: continue
                pts.append((b, (lev[(t, c1)] + lev[(t, c2)]) / 2))
            for i in range(len(pts)):
                for j in range(i + 1, len(pts)):
                    dp = pts[i][1] - pts[j][1]
                    if abs(dp) < 1e-9: continue
                    tot += 1; agree += np.sign(pts[i][0] - pts[j][0]) == np.sign(dp)
        res["bulk_pairs_agree"] = int(agree); res["bulk_pairs"] = int(tot); res["bulk_agree_frac"] = agree / tot if tot else np.nan
        return res
    def classes(snps):
        key = [tuple(PART[v][i] for v in snps) for i in range(NT)]
        lab = {k: j for j, k in enumerate(dict.fromkeys(key))}
        return {FT[i]: lab[key[i]] for i in range(NT)}
    # unique partitions -> representative SNP lists
    by_part = {}
    for v, p in PART.items():
        canon = tuple(0 if x == p[0] else 1 for x in p); by_part.setdefault(canon, []).append(v)
    parts = list(by_part)
    import itertools
    MODELS = []
    for k in (1, 2, 3):
        for combo in itertools.combinations(range(len(parts)), k):
            snps = [by_part[parts[i]][0] for i in combo]
            cls = classes(snps); e = evaluate(cls)
            MODELS.append(dict(k=k, combo=combo, cls=cls, **e))
    M = pd.DataFrame(MODELS)
    M["score"] = M.sig_explained - M.sig_contradicted - M.sig_not_split
    M["key"] = M.cls.apply(lambda c: tuple(sorted(c.items())))
    M = M.sort_values(["score", "k", "n_classes", "bulk_agree_frac", "ns_split"], ascending=[False, True, True, False, True]).drop_duplicates("key")
    # displayed model = forward selection: best single SNP group, then add groups while the explained count rises
    # (ties: more RNA-phased SNPs in the added group, then all-fragment agreement, then fewer non-significant contrasts split)
    nph = {i: sum(phased_libs.get(v, 0) > 0 for v in by_part[parts[i]]) for i in range(len(parts))}
    def rank_key(r): return (r["score"], sum(nph[i] for i in r["combo"]), r["bulk_agree_frac"] if r["bulk_agree_frac"] == r["bulk_agree_frac"] else -1, -r["ns_split"])
    chosen = []
    cur = None
    for step in range(3):
        cands = []
        for i in range(len(parts)):
            if i in chosen: continue
            combo = tuple(sorted(chosen + [i])); snps = [by_part[parts[j]][0] for j in combo]
            e = evaluate(classes(snps)); e["score"] = e["sig_explained"] - e["sig_contradicted"] - e["sig_not_split"]; e["combo"] = combo; e["cls"] = classes(snps); e["k"] = len(combo)
            cands.append(e)
        b = max(cands, key=rank_key)
        if cur is not None and b["score"] <= cur["score"]: break
        cur = b; chosen = list(b["combo"])
        if cur["sig_not_split"] == 0 and cur["sig_contradicted"] == 0 and cur["sig_explained"] == sum(c["sig"] for c in CT): break
    best = pd.Series(cur)
    N_TIED = int(((M.score == best.score) & (M.k == best.k)).sum())
    NSIG = sum(c["sig"] for c in CT)
    check("best model explains every significant contrast it splits without contradiction" if best.sig_contradicted == 0 else "best model recorded", True)
    # final haplotype classes = best model; name classes by level (H highest, then L.. with L1 lowest)
    cls = best.cls
    lev_all = HT.assign(c=HT.hap.map(cls))[HT.tissue.isin(SIGT)].groupby("c").pct.median().sort_values(ascending=False)
    cn = list(lev_all.index); CNAME = {cn[0]: "H"}
    for j, c in enumerate(cn[1:]): CNAME[c] = "L" if len(cn) == 2 else f"L{len(cn) - 1 - j}"
    HAPCLASS = {h: CNAME[cls[h]] for h in FT}           # fine haplotype -> displayed haplotype
    HAPS = [CNAME[c] for c in cn]
    # component SNP groups of the best model: every SNP whose partition equals one of the chosen partitions
    COMP = [sorted(by_part[parts[i]], key=lambda v: int(v.split(":")[1])) for i in best.combo]
    EQUIV = sorted({v for g in COMP for v in g}, key=lambda v: int(v.split(":")[1]))
    # per-SNP layer (each SNP on its own = one-SNP model)
    SNP = []
    for v in VARS:
        ref, alt = v.split(":")[2:]
        row = dict(variant=v, pos=int(v.split(":")[1]), REF=ref, ALT=alt,
                   phased_in_RNA_libraries=int(phased_libs.get(v, 0)), in_phased_region="yes" if phased_libs.get(v, 0) > 0 else "no",
                   SpliceAI_delta=float(pr.loc[v, "SA_largest_site_delta"]), Pangolin_delta=float(pr.loc[v, "PG4_median_largest_site_delta"]),
                   predicted_site=str(pr.loc[v, "SA_largest_directional_site"]).replace("_", " ").replace("nan", ""))
        for h in HAPS:      # allele on each displayed haplotype: one letter if all its fine haplotypes agree, else "mixed"
            al = {TYPES[t][v] for t in order if HAPCLASS[NAME[t]] == h}
            row[f"allele_{h}"] = al.pop() if len(al) == 1 and None not in al else ("unknown" if None in al else "mixed")
        if v in PART:
            e = evaluate(classes([v])); row.update({f"alone_{k_}": e[k_] for k_ in ("sig_explained", "sig_contradicted", "sig_not_split", "ns_split")})
        row["in_best_model"] = "yes" if v in EQUIV else "no"
        row["best_model_component"] = next((f"G{j + 1}" for j, g in enumerate(COMP) if v in g), "")
        SNP.append(row)
    S = pd.DataFrame(SNP)
    EQ = list(EQUIV)
    EQd = S[S.variant.isin(EQ)]
    disp = EQd.assign(m=EQd[["SpliceAI_delta", "Pangolin_delta"]].abs().max(axis=1)).sort_values(["m", "pos"], ascending=[False, True])
    single = S.dropna(subset=["alone_sig_explained"]) if "alone_sig_explained" in S else S.iloc[:0]
    single = single.assign(sc=single.alone_sig_explained - single.alone_sig_contradicted - single.alone_sig_not_split)
    HI["hap"] = HI.hap.map(HAPCLASS)
    # animals whose two fine haplotypes fall in the same displayed class are homozygous for that class: use all fragments, like other homozygotes
    CLHOM = [a for a in ANIMALS if DIP[a][0] != DIP[a][1] and HAPCLASS[NAME[DIP[a][0]]] == HAPCLASS[NAME[DIP[a][1]]]]
    HI = HI[~HI.animal.isin(CLHOM)]
    add = []
    for a in CLHOM:
        for (a_, t), r0 in ev[ev.animal == a].drop_duplicates(["animal", "tissue"]).set_index(["animal", "tissue"]).iterrows():
            if r0.RNA_status == "MEASURED" and int(r0.i) + int(r0.s) > 0:
                add.append(dict(animal=a, tissue=t, type=DIP[a][0], inclusion=int(r0.i), skipping=int(r0.s), kind="HOM_ALL_FRAGMENTS", sig=None, q=None, block=None,
                                pct=100 * int(r0.i) / (int(r0.i) + int(r0.s)), hap=HAPCLASS[NAME[DIP[a][0]]]))
    HI = pd.concat([HI, pd.DataFrame(add)], ignore_index=True)
    DIPN = {a: "/".join(sorted([HAPCLASS[NAME[t]] for t in DIP[a]], key=lambda x: (x != "H", x))) for a in ANIMALS}
    SUM = dict(event=EV, gene=ev.gene.iloc[0], fine_haplotypes=len(FT), haplotypes=";".join(HAPS),
               diplotypes=";".join(f"{a}={DIPN[a]}" for a in ANIMALS), candidate_SNPs=len(VARS), SNPs_in_phased_region=int((S.in_phased_region == "yes").sum()),
               significant_contrasts=NSIG, nonsignificant_contrasts=len(CT) - NSIG,
               best_model_SNP_groups=int(best.k), best_model_explained=int(best.sig_explained), best_model_contradicted=int(best.sig_contradicted),
               best_model_not_split=int(best.sig_not_split), other_models_with_same_score_and_size=N_TIED - 1,
               best_single_SNP_explained=int(single.sc.max()) if len(single) else 0,
               best_single_SNPs=";".join(single[single.sc == single.sc.max()].variant) if len(single) else "",
               SNPs_in_best_model=len(EQ), of_which_in_phased_region=int((EQd.in_phased_region == "yes").sum()),
               groups=" | ".join(f"G{j + 1}: " + ",".join(g) for j, g in enumerate(COMP)),
               top_predicted_in_best_model=";".join(disp.variant.head(3)), top_SpliceAI=";".join(f"{x:+.4f}" for x in disp.SpliceAI_delta.head(3)),
               top_Pangolin=";".join(f"{x:+.4f}" for x in disp.Pangolin_delta.head(3)))
    MOD = M.head(15).assign(groups=M.head(15).combo.apply(lambda c: " | ".join(",".join(by_part[parts[i]][:3]) + ("…" if len(by_part[parts[i]]) > 3 else "") for i in c)))
    result = {"summary": SUM, "haplotype_inclusion": HI, "variant_scores": S, "models": MOD, "diplotypes": DIPN}
    if EV in ("SE25516", "SE25517", "SE25518"):
        labels = ["high", "low"] if EV == "SE25516" else ["high", "mid", "low"]
        result["figure_classes"] = consensus_classes(M, HT, SIGT, labels)
        result["fine_diplotypes"] = {a: tuple(NAME[t] for t in DIP[a]) for a in ANIMALS}
        result["tagged_inclusion"] = HT
    return result
