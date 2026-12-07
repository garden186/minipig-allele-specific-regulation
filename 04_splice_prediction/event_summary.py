"""Summarize direction-matched splice predictions by ASAS event (Fig. 2B)."""

import argparse
import pandas as pd

from event_direction import sign


S7_COLUMNS = {
    "Event": "event",
    "Tissue": "tissue",
    "SNV (chr:pos:REF:ALT)": "variant",
    "Significant phased heterozygotes (n)": "n_sig",
    "Observed allelic direction": "observed",
    "SpliceAI vs observed direction": "SpliceAI",
    "Pangolin vs observed direction": "Pangolin",
    "REF/REF with informative fragments (n)": "n_ref",
    "REF/REF median splice-path usage (%)": "ref_median",
    "ALT/ALT with informative fragments (n)": "n_alt",
    "ALT/ALT median splice-path usage (%)": "alt_median",
}


def summarize_events(candidates, events):
    """Take one row per event, SNV and tissue, plus the roster of significant events."""
    roster = pd.Index(events, name="event").unique()
    if candidates.duplicated(["event", "variant", "tissue"]).any():
        raise ValueError("Duplicate event–SNV–tissue record.")
    if not candidates.event.isin(roster).all():
        raise ValueError("Candidate event missing from the significant-event roster.")

    direction = candidates.observed.map({"ALT higher": 1, "REF higher": -1})
    eligible = (candidates.n_sig > 0) & direction.notna()
    sa = eligible & candidates.SpliceAI.eq("Same direction")
    pg = eligible & candidates.Pangolin.eq("Same direction")

    # Compare whole-sample path usage between genotypes in this candidate's tissue.
    comparable = ((candidates.n_alt > 0) & (candidates.n_ref > 0)
                  & candidates.alt_median.notna() & candidates.ref_median.notna())
    homo_direction = (candidates.alt_median - candidates.ref_median).map(sign)
    summary = pd.DataFrame(index=roster)
    for model, matched in [("SpliceAI", sa), ("Pangolin", pg), ("either model", sa | pg)]:
        subset = candidates.loc[matched]
        if model != "either model":
            # A variant matching in several tissues contributes one SNV to the event.
            counts = subset.groupby("event").variant.nunique()
            summary[model + " matched SNVs"] = counts.reindex(roster, fill_value=0)

        matched_events = subset.event.unique()
        missing = candidates.loc[matched & ~comparable, "event"].unique()
        same = candidates.loc[matched & comparable & (homo_direction == direction), "event"].unique()
        status = pd.Series("No direction-matched candidate", index=roster)
        status.loc[matched_events] = "Opposite or tied only"
        status.loc[missing] = "Insufficient homozygote data"
        status.loc[same] = "Same direction"
        summary[f"Homozygote support ({model})"] = status
    return summary.reset_index()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", help="Manuscript supplementary workbook with Tables S7 and S8")
    parser.add_argument("output", help="Output TSV with one row per significant ASAS event")
    args = parser.parse_args()
    with pd.ExcelFile(args.workbook, engine="openpyxl") as workbook:
        s7 = pd.read_excel(workbook, "Supplementary Table S7", header=1, usecols=list(S7_COLUMNS))
        s8 = pd.read_excel(workbook, "Supplementary Table S8", header=1, usecols=["Event", "Tissue"])
    candidates = s7.rename(columns=S7_COLUMNS).dropna(subset=["event", "variant", "tissue"])
    events = s8.dropna(subset=["Event", "Tissue"]).Event
    summarize_events(candidates, events).to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
