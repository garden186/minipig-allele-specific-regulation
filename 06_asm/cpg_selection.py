"""Distinct CpGs, genomic feature rates and tissue-specific GO gene sets."""

from collections import defaultdict
import gzip
from pathlib import Path
import re

import numpy as np
import pandas as pd

from promoter_annotation import promoter_interval

FEATURES = ("Promoter", "Exon_nonpromoter", "Intron_nonpromoter", "Intergenic")
TISSUES = ("Heart", "Kidney", "Liver")


def animal_cpgs(coordinates, tested, significant):
    """Collapse all phase sets at one CpG in one animal. Columns represent tissues."""
    if tested.shape != significant.shape or len(coordinates) != len(tested) or np.any(significant & ~tested):
        raise ValueError("Invalid tested/significant matrices.")
    sites, inverse = np.unique(coordinates, return_inverse=True)
    masks = []
    for values in (tested, significant):
        result = np.zeros((len(sites), values.shape[1]), dtype=bool)
        np.logical_or.at(result, inverse, values)
        masks.append(result)
    return sites, *masks


def cohort_cpgs(animals):
    """Combine one animal_cpgs result per animal. Count each animal once per site and tissue."""
    if not animals:
        raise ValueError("Expected at least one animal.")
    sites = np.unique(np.concatenate([a[0] for a in animals.values()]))
    nt = np.zeros((len(sites), next(iter(animals.values()))[1].shape[1]), dtype=np.int32)
    ns = np.zeros_like(nt)
    for coords, tested, sig in animals.values():
        if len(coords) > 1 and not np.all(coords[1:] > coords[:-1]):
            raise ValueError("Expected distinct, sorted coordinates for each animal.")
        i = np.searchsorted(sites, coords)
        nt[i] += tested
        ns[i] += sig
    return sites, nt, ns


def merged_intervals(intervals):
    """Merge inclusive genomic intervals, including adjacent intervals."""
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1] + 1:
            result[-1] = (result[-1][0], max(end, result[-1][1]))
        else:
            result.append((start, end))
    return result


def annotate_sites(sites, gtf):
    """Map sorted (chrom << 29) | pos1 CpGs to feature classes and unique promoter/body genes."""
    sites = np.asarray(sites, dtype=np.uint64)
    if not np.all(sites[1:] > sites[:-1]):
        raise ValueError("CpG coordinates must be sorted and unique.")
    contigs = {str(int(c)) for c in np.unique(sites >> 29)}
    feature_intervals, gene_intervals = defaultdict(list), defaultdict(list)
    opener = gzip.open if Path(gtf).suffix == ".gz" else open
    with opener(gtf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, kind, start, end, _, strand, _, attrs = line.rstrip().split("\t")
            if chrom not in contigs or kind not in {"gene", "exon", "transcript"}:
                continue
            start, end = int(start), int(end)
            if kind == "transcript":
                start, end = promoter_interval(start if strand == "+" else end, strand)
            base = int(chrom) << 29
            interval = (base + start, base + end)
            feature_intervals[kind].append(interval)
            if kind != "exon":
                gene = re.search(r'\bgene_id "([^"]+)"', attrs).group(1)
                gene_intervals[gene].append(interval)

    features = np.full(len(sites), 3, dtype=np.uint8)
    for kind, feature in [("gene", 2), ("exon", 1), ("transcript", 0)]:
        bounds = np.array([(lo, hi + 1) for lo, hi in merged_intervals(feature_intervals[kind])],
                          dtype=sites.dtype).reshape(-1, 2)
        for start, stop in np.searchsorted(sites, bounds):
            features[start:stop] = feature

    genes = np.array(sorted(gene_intervals))
    assignment = np.full(len(sites), -1, dtype=np.int32)
    for i, gene in enumerate(genes):
        bounds = np.array([(lo, hi + 1) for lo, hi in merged_intervals(gene_intervals[gene])],
                          dtype=sites.dtype)
        for start, stop in np.searchsorted(sites, bounds):
            view = assignment[start:stop]
            view[:] = np.where(view == -1, i, -2)
    return features, genes, assignment


def feature_rates(features, tested_animals, asm_animals, tissues=TISSUES):
    rows = []
    for i, tissue in enumerate(tissues):
        tested = np.bincount(features[tested_animals[:, i] > 0], minlength=len(FEATURES))
        hits = np.bincount(features[asm_animals[:, i] > 0], minlength=len(FEATURES))
        for f, name in enumerate(FEATURES):
            rate = 1000 * hits[f] / tested[f] if tested[f] else np.nan
            rows.append((tissue, name, tested[f], hits[f], rate))
    return pd.DataFrame(rows, columns=["tissue", "feature", "testable_CpGs", "unique_ASM_CpGs",
                                       "ASM_per_1000_testable"])


def go_gene_sets(genes, assignment, tested_animals, asm_animals, bp_genes, tissues=TISSUES):
    """Use CpGs assigned to a single gene and restrict both sets to genes with BP annotation."""
    result = {}
    for i, tissue in enumerate(tissues):
        unique = assignment >= 0
        background = set(genes[np.unique(assignment[unique & (tested_animals[:, i] > 0)])]) & bp_genes
        foreground = set(genes[np.unique(assignment[unique & (asm_animals[:, i] > 0)])]) & background
        result[tissue] = background, foreground
    return result


def recurrent_term_genes(term_members, genes, assignment, asm_animals, tissues=TISSUES):
    """Fig. 4C–E display filter on previously assigned enriched-term members."""
    maxima = np.zeros((len(genes), len(tissues)), dtype=asm_animals.dtype)
    unique = assignment >= 0
    np.maximum.at(maxima, assignment[unique], asm_animals[unique])
    recurrent = pd.DataFrame(maxima, index=genes, columns=tissues)
    recurrent = recurrent.rename_axis(index="gene_id", columns="tissue").stack().rename("max_animals")
    rows = term_members.merge(recurrent[recurrent >= 4].reset_index(), on=["gene_id", "tissue"],
                              validate="many_to_one")
    return rows
