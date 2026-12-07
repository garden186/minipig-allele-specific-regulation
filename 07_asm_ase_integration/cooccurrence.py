"""Promoter ASM and local ASE in the same gene and animal–tissue library (Fig. 4F)."""

import pandas as pd


def gene_sample_status(promoters, rna, wgbs_libraries, rna_libraries):
    """Primary-filtered promoter annotation rows and all tested RNA gene/library summaries."""
    paired = set(wgbs_libraries) & set(rna_libraries)
    keys = ["library", "gene_id"]
    asm = promoters.loc[promoters.library.isin(paired) & promoters.q.le(.05), keys].drop_duplicates()
    expression = rna.loc[rna.library.isin(paired), keys + ["n_parts", "n_sig"]]
    status = asm.merge(expression, on=keys, how="left", validate="one_to_one")
    status["ASE_testable"] = status.n_parts.fillna(0).gt(0)
    status["ASE_significant"] = status.n_sig.fillna(0).gt(0)
    if (status.n_sig > status.n_parts).any() or (status.ASE_significant & ~status.ASE_testable).any():
        raise ValueError("RNA significance count exceeds the number of testable units.")
    return status


def median_effects(pairs):
    """Input rows link a promoter CpG–phase set to an exonic part–block in the same gene."""
    keys = ["library", "gene_id"]
    d = pairs.loc[pairs.ASM_q.le(.05) & pairs.ASE_q.lt(.05)].copy()
    d["median_abs_ASM_gap_pp"] = 100 * d.ASM_delta.abs()
    depth = d.ASE_H1 + d.ASE_H2
    if depth.le(0).any():
        raise ValueError("A significant RNA unit must have fragment coverage.")
    d["median_abs_ASE_gap_pp"] = 100 * (d.ASE_H1 - d.ASE_H2).abs() / depth
    effects = []
    for assay, unit in [("ASM", ["chrom", "cpg_pos1", "WGS_PS"]), ("ASE", ["ASE_part", "native_block"])]:
        value = f"median_abs_{assay}_gap_pp"
        units = d[keys + unit + [value]].drop_duplicates()
        if units.duplicated(keys + unit).any():
            raise ValueError(f"Inconsistent effect for the same {assay} unit.")
        counts = units.groupby(keys)[value].agg(["size", "median"])
        effects.append(counts.set_axis([f"n_significant_{assay}_units", value], axis=1))
    return pd.concat(effects, axis=1).reset_index()
