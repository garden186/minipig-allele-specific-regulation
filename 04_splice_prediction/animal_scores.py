"""Highest direction-matched score per animal and median per event and tissue (Fig. 2C)."""

import argparse

import numpy as np
import pandas as pd


def summarize_scores(links, event_tissues):
    """links has one row per phase-linked variant, animal, event and tissue."""
    unit = ["event", "tissue", "animal"]
    groups = ["event", "tissue"]
    if links.duplicated(unit + ["variant"]).any():
        raise ValueError("Duplicate animal–candidate link.")
    summary = event_tissues[groups].drop_duplicates().set_index(groups)
    if not pd.MultiIndex.from_frame(links[groups]).isin(summary.index).all():
        raise ValueError("Event–tissue roster is missing a linked event.")
    eligible = (links.sig_blocks > 0) & links.step1_het_direction_state.eq("ONE_DIRECTION")
    pg = pd.to_numeric(links.PG4_median_match)
    if not pg.dropna().isin([0, 1]).all():
        raise ValueError("Invalid Pangolin direction-match indicator.")
    matches = {"SA": links.SA_state.str.startswith("MATCH", na=False), "PG4": pg.eq(1)}
    animals = []
    for model, matched in matches.items():
        score = model + "_score"
        selected = links.loc[eligible & matched, unit + [score]]
        if not np.isfinite(selected[score]).all() or (selected[score] < 0).any():
            raise ValueError("A direction-matched variant has an invalid score.")
        best = selected.groupby(unit)[score].max().rename("best_score")
        animals.append(best.reset_index().assign(model=model))
        per_tissue = best.groupby(groups)
        summary[model + "_animals_matched"] = per_tissue.size().reindex(summary.index, fill_value=0)
        summary[model + "_best_median"] = per_tissue.median()
    return pd.concat(animals, ignore_index=True), summary.reset_index()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("links", help="Significant animal–SNV links, TSV or TSV.gz")
    parser.add_argument("roster", help="TSV containing the event and tissue columns")
    parser.add_argument("output", help="Event–tissue medians as TSV")
    args = parser.parse_args()
    columns = ["event", "tissue", "animal", "variant", "sig_blocks", "step1_het_direction_state",
               "SA_state", "PG4_median_match", "SA_score", "PG4_score"]
    links = pd.read_csv(args.links, sep="\t", dtype={"animal": str}, usecols=columns)
    roster = pd.read_csv(args.roster, sep="\t", usecols=["event", "tissue"])
    _, estimates = summarize_scores(links, roster)
    estimates.to_csv(args.output, sep="\t", index=False)
