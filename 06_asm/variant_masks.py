"""Animal-specific reference and CpG masks for one contig at a time."""

from bisect import bisect_left, bisect_right
from collections import defaultdict


def called_variants(records):
    """Single-animal VCF fields (pos1, REF, comma-separated ALT, FILTER, GT)."""
    for pos, ref, alt, filt, gt in records:
        if filt not in {"PASS", "."}:
            continue
        alleles = gt.replace("|", "/").split("/")
        if len(alleles) != 2 or not all(x.isdigit() for x in alleles):
            continue
        indices = {int(x) for x in alleles}
        alts = alt.split(",")
        if not any(indices) or max(indices) > len(alts):
            continue
        yield int(pos), ref, alts, indices


def masked_reference(sequence, records):
    """Replace passing biallelic heterozygous SNVs with N in a copy of the reference bytes."""
    result = bytearray(sequence)
    for pos, ref, alts, indices in called_variants(records):
        snv = len(alts) == 1 and len(ref) == 1 and len(alts[0]) == 1
        if snv and indices == {0, 1} and 1 <= pos <= len(result):
            result[pos - 1] = ord("N")
    return bytes(result)


def disrupted_cpgs(positions, records):
    """Sorted 1-based C coordinates. A variant can affect either base of the CpG dyad."""
    if any(a >= b for a, b in zip(positions, positions[1:])):
        raise ValueError("CpG positions must be sorted and unique.")
    disrupted = set()
    for pos, ref, alts, indices in called_variants(records):
        called = [alts[i - 1] for i in indices if i]
        indel = any(len(a) != len(ref) for a in called if a != "*")
        start = max(1, pos - int(indel))
        end = pos + len(ref) - 1 + int(indel)
        lo = bisect_left(positions, start - 1)
        hi = bisect_right(positions, end)
        disrupted.update(positions[lo:hi])
    return disrupted


def asm_count_rows(library, chrom, templates, disrupted):
    """Yield count rows for allelic_tests.py. Supply one (PS, haplotype, calls) per template.

    calls maps a 1-based CpG to a mate-consensus M or U. Unassigned templates and
    noncallable observations contribute no counts. Mask flags travel with the count table.
    """
    totals = defaultdict(lambda: [0, 0, 0, 0])
    for ps, haplotype, calls in templates:
        if haplotype not in {"H1", "H2"}:
            continue
        if ps is None or ps in {"", "."}:
            raise ValueError("Assigned template lacks a phase set.")
        for pos, call in calls.items():
            if call in {"M", "U"}:
                column = 2 * (haplotype == "H2") + (call == "U")
                totals[pos, ps][column] += 1
    for (pos, ps), (a, b, c, d) in totals.items():
        yield dict(library=library, chrom=chrom, pos1=pos, ps=ps, mask=int(pos in disrupted),
                   a=a, b=b, c=c, d=d)
