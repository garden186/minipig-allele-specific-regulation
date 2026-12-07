"""Select and orient paired animals, then form count matrices for paired_edgeR.R."""

import numpy as np


def anchor_rows(coords, anchors, catalog, count_keys):
    """Locate each selected marker and the same animal's exact CpG–phase-set count row."""
    markers = catalog["marker"]  # sorted, unique encoded chrom/position/alleles
    out = np.full(len(coords), -1, dtype=np.int64)
    alt_h1 = np.full(len(coords), -1, dtype=np.int8)
    if not len(markers) or not len(count_keys):
        return out, alt_h1
    marker_ix = np.minimum(np.searchsorted(markers, anchors), len(markers) - 1)
    key = (coords.astype(np.uint64) << 29) | catalog["ps"][marker_ix].astype(np.uint64)
    row = np.minimum(np.searchsorted(count_keys, key), len(count_keys) - 1)
    found = (anchors != 0) & (markers[marker_ix] == anchors) & (count_keys[row] == key)
    out[found] = row[found]
    alt_h1[found] = catalog["alt_h1"][marker_ix[found]]
    return out, alt_h1


def orient_pair(coords, anchors, row, alt_h1, counts, first, second):
    """counts[row, tissue] holds H1-M, H1-U, H2-M, H2-U. A missing count is negative."""
    take = np.flatnonzero(row >= 0)
    a = counts[row[take], first]
    b = counts[row[take], second]
    cells = np.concatenate([a, b], axis=1).reshape(-1, 4, 2)
    if not np.issubdtype(cells.dtype, np.integer):
        raise ValueError("Expected integer methylated and unmethylated counts.")
    eligible = (cells >= 0).all(axis=(1, 2)) & (cells.sum(axis=2) >= 8).all(axis=1)
    take, cells = take[eligible], cells[eligible]
    if not np.isin(alt_h1[take], [0, 1]).all():
        raise ValueError("Invalid ALT haplotype orientation.")
    swap = alt_h1[take] == 0
    cells[swap] = cells[swap][:, [1, 0, 3, 2]]
    return dict(coord=coords[take], anchor=anchors[take], k=cells[:, :, 0], n=cells.sum(axis=2))


def count_strata(animals):
    """Yield (n_paired, coordinates, anchors, animal IDs, M/U matrix) for one tissue pair."""
    frames = []
    labels = np.array(sorted(animals))
    for i, label in enumerate(labels):
        row = animals[label]
        c, anchor, m, depth = (np.asarray(row[k]) for k in ("coord", "anchor", "k", "n"))
        if len(np.unique(c)) != len(c) or len(anchor) != len(c) or m.shape != (len(c), 4) or m.shape != depth.shape:
            raise ValueError("Expected one coordinate and four ALT/REF counts per animal and CpG.")
        if not all(np.issubdtype(x.dtype, np.integer) for x in (m, depth)):
            raise ValueError("Expected integer counts.")
        if np.any((depth < 8) | (m < 0) | (m > depth)):
            raise ValueError("Ineligible animal or invalid counts.")
        frames.append((c, anchor, m, depth, np.full(len(c), i, dtype=np.int32)))
    if not frames or not any(len(f[0]) for f in frames):
        return
    c, anchor, m, depth, animal = (np.concatenate(v) for v in zip(*frames))
    order = np.lexsort((animal, c))
    c, anchor, m, depth, animal = (x[order] for x in (c, anchor, m, depth, animal))
    starts = np.flatnonzero(np.r_[True, c[1:] != c[:-1]])
    sizes = np.diff(np.r_[starts, len(c)])
    if np.any(np.minimum.reduceat(anchor, starts) != np.maximum.reduceat(anchor, starts)):
        raise ValueError("Animals at the same CpG must share the selected anchor.")
    for n in np.unique(sizes[sizes >= 4]):
        sites = starts[sizes == n]
        ix = sites[:, None] + np.arange(n)
        methyl = m[ix]
        y = np.stack((methyl, depth[ix] - methyl), axis=-1).reshape(len(sites), 8*n)
        yield int(n), c[sites], anchor[sites], labels[animal[ix]], y
