"""Select nearest maximal-support SNV. Prefer nonrepeat, then lower coordinate at ties."""

from __future__ import annotations

import numpy as np

LOW29 = (1 << 29)-1

def choose_nearest(codes, positions, is_repeat):
    """Codes already have maximal distinct-animal support. No outcomes used."""
    cp,first=np.unique((codes>>4)&LOW29,return_index=True)
    codes=codes[first]  # Lowest REF/ALT code at each position.
    right=np.searchsorted(cp,positions)
    li=np.maximum(right-1,0); ri=np.minimum(right,len(cp)-1)
    dl=np.abs(cp[li].astype(np.int64)-positions.astype(np.int64))
    dr=np.abs(cp[ri].astype(np.int64)-positions.astype(np.int64))
    take_r=dr<dl
    equal=(dl==dr)&(li!=ri)
    if np.any(equal):
        take_r[equal]=is_repeat(cp[li[equal]]) & ~is_repeat(cp[ri[equal]])
    return codes[np.where(take_r,ri,li)]


def common_anchor(markers_by_animal, positions, is_repeat):
    """Each animal contributes a set of encoded markers, (pos1 << 4) | allele_code, on one contig."""
    markers = [np.unique(np.asarray(list(a), dtype=np.uint64)) for a in markers_by_animal]
    if not markers or not any(len(a) for a in markers):
        return None
    codes, counts = np.unique(np.concatenate(markers), return_counts=True)
    support = int(counts.max())
    if support < 2:
        return None
    return choose_nearest(codes[counts == support], np.asarray(positions, dtype=np.uint64), is_repeat), support
