"""Select a fixed exonic part for each gene across tissues and animals."""

from __future__ import annotations

from collections import defaultdict
from statistics import median

def best_block(blocks):
    # Each value is the same animal/part/block observed in several tissue libraries.
    return min(blocks, key=lambda b: (-len(blocks[b]), -median(x[1] for x in blocks[b]),
                                     -sum(x[1] for x in blocks[b]), b))


def reference_parts(rows):
    """Rows of eligible local ASE tests, one row per library/gene/part/block. Counts are a,b."""
    observed = defaultdict(lambda: defaultdict(list))
    for row in rows:
        key = row["gene_id"], row["part_id"], row["animal"]
        observed[key][row["block_id"]].append((row["library"], int(row["a"]) + int(row["b"])))
    candidates = defaultdict(dict)
    for (gene, part, animal), blocks in observed.items():
        block = best_block(blocks)
        records = blocks[block]
        candidates[gene, part][animal] = (block, len(records), median(x[1] for x in records))
    ranked = defaultdict(list)
    for (gene, part), animals in candidates.items():
        vals = list(animals.values())
        score = (sum(n >= 2 for _, n, _ in vals), len(vals),
                 sum(n for _, n, _ in vals), median(depth for _, _, depth in vals))
        ranked[gene].append((tuple(-v for v in score), part))
    selected = {gene: min(parts)[1] for gene, parts in ranked.items()}
    return {(gene, animal): (part, block) for gene, part in selected.items()
            for animal, (block, _, _) in candidates[gene, part].items()}
