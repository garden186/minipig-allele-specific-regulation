"""Figure 1D selection reconstructed from fixed-part counts. symbols maps gene ID to symbol."""

from __future__ import annotations

import csv, gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from statistics import median

HIGH = Fraction(3, 4)

LOW = Fraction(3, 5)

DISPLAY_FRACTION = Fraction(19, 20)

MIN_DIFFERENCE = Fraction(1, 5)

IMPRINTED_EXAMPLES = {"SGCE", "PEG10", "PLAGL1", "CDKN1C", "IGF2R"}

def tissue_group(tissue):
    return "Loin/Tenderloin" if tissue in {"Loin", "Tenderloin"} else tissue

def load_counts(path):
    genes = defaultdict(lambda: defaultdict(dict))
    parts, blocks = {}, {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["status"] != "TESTED":
                continue
            a, b, depth = int(row["a"]), int(row["b"]), int(row["N"])
            assert a + b == depth and depth >= 15
            gene, tissue, animal = row["gene_id"], row["tissue"], row["animal"]
            assert parts.setdefault(gene, row["part_id"]) == row["part_id"]
            assert blocks.setdefault((gene, animal), row["block_id"]) == row["block_id"]
            if depth < 30:
                continue
            assert animal not in genes[gene][tissue]
            significant = row["significant"] == "1"
            assert significant == (float(row["q"]) < .05)
            genes[gene][tissue][animal] = (Fraction(max(a, b), depth), significant)
    return genes

def paired_support(high, low):
    return sum(high[a][1] and high[a][0] - low[a][0] >= MIN_DIFFERENCE
               for a in high.keys() & low.keys())

@dataclass
class FigureGroups:
    medians: dict
    shared: set
    strict_shared: set
    dependent: dict
    ranked_display_candidates: list
    examples: set
    stages: Counter

    @property
    def shared_display(self):
        return self.strict_shared - self.examples

    @property
    def dependent_display(self):
        return set(self.ranked_display_candidates[:13])

    @property
    def shown(self):
        return self.shared_display | self.dependent_display | self.examples

    def label(self, gene):
        return "; ".join(name for name, members in (("Tissue-shared", self.shared),
                         ("Tissue-dependent", self.dependent), ("Reported imprinted", self.examples))
                         if gene in members)

def classify(counts, symbols):
    medians, dependent = {}, {}
    shared, strict_shared = set(), set()
    stages = Counter()
    for gene, tissues in counts.items():
        med = {t: median(f for f, _ in obs.values()) for t, obs in tissues.items() if len(obs) >= 2}
        if not med:
            continue
        medians[gene] = med
        if len(med) >= 3 and min(med.values()) >= HIGH:
            shared.add(gene)
            if len(med) >= 4 and min(med.values()) >= DISPLAY_FRACTION:
                strict_shared.add(gene)
        high = [t for t in med if med[t] >= HIGH and len(tissues[t]) >= 3
                and sum(sig for _, sig in tissues[t].values()) >= 2]
        low = [t for t in med if med[t] <= LOW]
        if len({tissue_group(t) for t in high}) != 1 or len(low) < 2:
            continue
        stages["one_high_group_and_two_low"] += 1
        supported = {h for h in high if any(paired_support(tissues[h], tissues[l]) >= 3 for l in low)}
        if supported:
            stages["any_high_supported"] += 1
        peak = min(high, key=lambda t: (-med[t], t))
        if peak in supported:
            stages["peak_supported"] += 1
            dependent[gene] = (peak, med[peak] - median(med[t] for t in low))

    # Rank the full tissue-dependent set, including genes with published imprinting evidence.
    capped, per_group = [], Counter()
    for gene in sorted(dependent, key=lambda g: (-dependent[g][1], g)):
        group = tissue_group(dependent[gene][0])
        if per_group[group] < 2:
            capped.append(gene)
            per_group[group] += 1
    examples = {g for g in counts if symbols[g] in IMPRINTED_EXAMPLES}
    return FigureGroups(medians, shared, strict_shared, dependent, capped, examples, stages)
