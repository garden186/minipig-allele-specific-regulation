"""Compare promoter ASM with exonic-part ASE in the same animal, tissue and gene."""

from __future__ import annotations

import collections

def make_pairs(asm,ase):
    ix=collections.defaultdict(list)
    for r in ase:ix[r['library'],r['gene_id']].append(r)
    for m in asm:
        for e in ix[m['library'],m['gene_id']]:
            assert e['part_id'].split(':')[0]==m['chrom']
            yield m,e

def edgekey(asm,ase):return (asm['library'].split('_')[0],asm['chrom'],asm['ps'],ase['block_id'])


def phase_bridge(direct, swapped):
    """Counts of exact shared SNVs agreeing/disagreeing in H1 orientation within a block pair."""
    if any(not isinstance(n, int) or n < 0 for n in (direct, swapped)):
        raise ValueError("Marker counts must be nonnegative integers")
    if not (direct or swapped):
        return "NO_DIRECT_SHARED_MARKER", 0
    if direct and swapped:
        return "MIXED_ORIENTATION", 0
    return ("SINGLE_ANCHOR" if direct + swapped == 1 else "MULTI_ANCHOR"), (1 if direct else -1)


def direction(asm_h1_minus_h2, orientation, rna_h1, rna_h2):
    if orientation not in (-1, 0, 1):
        raise ValueError("Expected phase orientation -1, 0 or 1")
    if not orientation:
        return "UNRESOLVED"
    value = asm_h1_minus_h2 * orientation * (rna_h1 - rna_h2)
    if value == 0:
        return "TIE"
    return "HIGH_METH_LOW_EXPRESSION" if value < 0 else "HIGH_METH_HIGH_EXPRESSION"

def compare_blocks(wgs_h1, rna_h1):
    """Mappings for one animal/block pair, keyed by identical (chrom, pos1, REF, ALT)."""
    direct = swapped = 0
    for marker in wgs_h1.keys() & rna_h1.keys():
        if any(a not in marker[2:] for a in (wgs_h1[marker], rna_h1[marker])):
            raise ValueError(f"Unexpected allele for {marker}")
        if wgs_h1[marker] == rna_h1[marker]:
            direct += 1
        else:
            swapped += 1
    state, orientation = phase_bridge(direct, swapped)
    return dict(status=state, orientation=orientation, direct=direct, swapped=swapped)
