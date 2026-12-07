"""Mantel-Haenszel concordance with PigGTEx, stratified by tissue and depth."""

from __future__ import annotations

import math
from statistics import NormalDist
import numpy as np
import pandas as pd

MAP = {'Backfat': 'Adipose', 'Blood': 'Blood', 'Brain': 'Brain', 'Heart': 'Heart',
       'Kidney': 'Kidney', 'Liver': 'Liver', 'Loin': 'Muscle', 'Tenderloin': 'Muscle',
       'Lung': 'Lung', 'Lymph': 'Lymph_node', 'Spleen': 'Spleen'}

def make_pairs(d, external):
    if d.duplicated(['gene_id', 'tissue', 'animal']).any():
        raise ValueError('Expected one gene summary per animal and tissue.')
    pairs = d.assign(ase=d.n_sig > 0).groupby(['gene_id', 'tissue']).agg(
        m=('animal', 'nunique'), k=('ase', 'sum'), depth=('depth', 'median')).reset_index()
    pairs = pairs[pairs.m >= 2].copy()
    pairs['PT'] = pairs.tissue.map(MAP)
    pairs['bin'] = pairs.groupby('tissue').depth.transform(
        lambda x: pd.qcut(np.log10(x), 10, labels=False, duplicates='drop'))
    if pairs['bin'].isna().any():
        raise ValueError('A depth stratum is undefined.')
    pairs['bin'] = pairs['bin'].astype(int)
    pairs = pairs.merge(external, on=['gene_id', 'PT'], how='left', validate='many_to_one', indicator=True)
    if not (pairs['_merge'] == 'both').all():
        raise ValueError('The compact external lookup is incomplete.')
    pairs = pairs.drop(columns='_merge')
    pairs['y_ase'] = pairs.freq >= .05
    return pairs

def mh_from_cells(cells, engine='direct'):
    """Cells are [exposed-positive, exposed-negative, control-positive, control-negative]."""
    t = np.asarray(cells, dtype=float) + .5
    if not len(t):
        raise ValueError('No contingency strata.')
    if engine == 'statsmodels':
        from statsmodels.stats.contingency_tables import StratifiedTable
        st = StratifiedTable([x.reshape(2, 2) for x in t])
        lo, hi = st.oddsratio_pooled_confint()
        return float(st.oddsratio_pooled), float(lo), float(hi)
    a, b, c, d = t.T
    n = t.sum(axis=1)
    numerator, denominator = np.sum(a*d/n), np.sum(b*c/n)
    odds = numerator / denominator
    # Algebraic form of the Robins-Breslow-Greenland variance of log(OR).
    v = (np.sum((a+d)*a*d/n**2) / numerator**2
         + np.sum(((a+d)*b*c + (b+c)*a*d)/n**2) / (numerator*denominator)
         + np.sum((b+c)*b*c/n**2) / denominator**2) / 2
    half = NormalDist().inv_cdf(.975) * math.sqrt(v)
    return float(odds), math.exp(math.log(odds)-half), math.exp(math.log(odds)+half)

def calculate(pairs, engine='direct'):
    """Compare each plotted recurrence group with k=0 using the same tissue deciles."""
    rows, strata = [], []
    for label, exposed in [('1', pairs.k == 1), ('3', pairs.k == 3), ('≥5', pairs.k >= 5)]:
        comparison = pairs.loc[exposed | (pairs.k == 0)]
        for outcome, y in [('ASE', 'y_ase'), ('eGene', 'is_eGene')]:
            q = comparison.dropna(subset=[y]).copy()
            positive = q[y].astype(str).str.lower().map({'true': True, 'false': False,
                                                         '1': True, '0': False})
            if positive.isna().any():
                raise ValueError(f'{y} must be a boolean indicator.')
            q['positive'] = positive.astype(bool)
            for tissue, g in [('All', q)] + list(q.groupby('tissue')):
                cells = []
                for (stissue, depth_bin), h in g.groupby(['tissue', 'bin']):
                    x, v = h.k > 0, h.positive
                    cell = [int((x & v).sum()), int((x & ~v).sum()),
                            int((~x & v).sum()), int((~x & ~v).sum())]
                    cells.append(cell)
                    if tissue != 'All':
                        strata.append(dict(recurrence=label, outcome=outcome, tissue=stissue,
                                           depth_bin=int(depth_bin), exposed_positive=cell[0],
                                           exposed_negative=cell[1], control_positive=cell[2],
                                           control_negative=cell[3], correction_per_cell=.5))
                if not cells:
                    continue
                o, lo, hi = mh_from_cells(cells, engine)
                x = g.k > 0
                rows.append(dict(recurrence=label, outcome=outcome, tissue=tissue, pairs=len(g),
                                 ase_pairs=int(x.sum()), ase_rate=g.loc[x, 'positive'].mean(),
                                 control_rate=g.loc[~x, 'positive'].mean(), OR=o, lo=lo, hi=hi))
    return pd.DataFrame(rows), pd.DataFrame(strata)
