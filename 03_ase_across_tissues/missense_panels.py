"""Draw the recurrence distribution and allele-specific RNA coverage in Fig. 1F–H."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from missense_annotation import AA, CODONS, fasta, open_text
from missense_ase import rows as read_table


# Transcript, tissues, display window, focal SNVs and displayed codon range.
PANELS = {
    "SDR39U1": ("ENSSSCT00000085514", ("Loin", "Tenderloin"), (74853456, 74853900),
                ("7:74853463:G>A", "7:74853488:G>A"), (252, 262)),
    "SULT1A3": ("ENSSSCT00000026919", ("Lung", "Backfat"), (18352255, 18352380),
                ("3:18352368:A>G",), (83, 91)),
}
REF_COLOR = "#0072b2"
ALT_COLOR = "#d55e00"


def panel_libraries(rows, sites, tissues):
    """Select significant libraries in muscle and paired opposite directions in lung and backfat."""
    counts = {t: {} for t in tissues}
    changes = {}
    for site in sites:
        for tissue in tissues:
            row, = [r for r in rows if r["Variant (chr:pos:REF>ALT)"] == site and r["Tissue"] == tissue]
            changes[site] = row["Predicted amino acid change"]
            observed = {}
            for key, value in row.items():
                if key.startswith("Animal ") and value.endswith(" *"):
                    alt, ref = map(int, value[:-2].split(" / "))
                    observed[key.split()[1]] = (ref, alt)
            if site != sites[0] and observed != counts[tissue]:
                raise ValueError("Linked SDR39U1 sites have different oriented counts")
            counts[tissue] = observed
    if counts.keys() == {"Lung", "Backfat"}:
        lung, fat = counts["Lung"], counts["Backfat"]
        animals = {a for a in lung.keys() & fat.keys()
                   if min(sum(lung[a]), sum(fat[a])) >= 30
                   and lung[a][0] > lung[a][1] and fat[a][0] < fat[a][1]}
        counts = {t: {a: counts[t][a] for a in sorted(animals)} for t in tissues}
    return counts, changes


def transcript_exons(gtf, transcripts):
    exons = {tx: [] for tx in transcripts}
    with open_text(gtf) as stream:
        for line in stream:
            if "\texon\t" not in line:
                continue
            for tx in transcripts:
                if f'transcript_id "{tx}"' in line:
                    _, _, _, lo, hi, _, strand, _, _ = line.split("\t", 8)
                    if strand != "+":
                        raise ValueError(f"Unexpected orientation for {tx}")
                    exons[tx].append((int(lo), int(hi)))
    return exons


def plot_locus(fig, area, gene, rows, tracks, exons, cds):
    tx, tissues, (lo, hi), sites, (first, last) = PANELS[gene]
    counts, changes = panel_libraries(rows, sites, tissues)
    height = max(len(c) for c in counts.values())
    grid = area.subgridspec(height + 2, 2, height_ratios=[1.5] + [1] * height + [2.4])
    model = fig.add_subplot(grid[0, :])
    panel = "G" if gene == "SDR39U1" else "H"
    model.set_title(f"{panel}   {gene}   {tx}", loc="left", fontsize=9)
    model.hlines(0.5, min(a for a, b in exons), max(b for a, b in exons), color="black", lw=0.6)
    for start, end in exons:
        model.add_patch(Rectangle((start, 0.25), end - start + 1, 0.5, color="black"))
    model.axvspan(lo, hi, color=ALT_COLOR, alpha=0.35)
    model.set_ylim(0, 1)
    model.axis("off")
    for column, tissue in enumerate(tissues):
        for row, (animal, expected) in enumerate(sorted(counts[tissue].items()), 1):
            prefix = f"{animal}_{tissue}_{gene}"
            observed, = read_table(tracks / (prefix + ".counts.tsv"))
            if (int(observed["REF"]), int(observed["ALT"])) != expected:
                raise ValueError(f"Coverage and exonic-part counts disagree for {prefix}")
            data = [r for r in read_table(tracks / (prefix + ".coverage.tsv")) if lo <= int(r["pos"]) <= hi]
            positions = [int(r["pos"]) for r in data]
            if positions != list(range(lo, hi + 1)):
                raise ValueError(f"Incomplete exon coverage for {prefix}")
            ref = [int(r["REF"]) for r in data]
            alt = [-int(r["ALT"]) for r in data]
            axis = fig.add_subplot(grid[row, column])
            axis.fill_between(positions, ref, step="mid", color=REF_COLOR, linewidth=0)
            axis.fill_between(positions, alt, step="mid", color=ALT_COLOR, linewidth=0)
            for site in sites:
                axis.axvline(int(site.split(":")[1]), lw=0.5, ls=":", color="0.4")
            limit = max(max(ref), -min(alt), 1)
            axis.set(xlim=(lo, hi), ylim=(-limit, limit))
            axis.set_axis_off()
            axis.text(-0.02, 0.5, animal, transform=axis.transAxes, ha="right", va="center", fontsize=6)
            if row == 1:
                axis.set_title(tissue, fontsize=8)
    strip = fig.add_subplot(grid[-1, :])
    codons = [cds[(n - 1) * 3:n * 3] for n in range(first, last + 1)]
    strip.text(0.5, 0.8, " ".join(codons), family="monospace", ha="center", fontsize=7)
    strip.text(0.5, 0.58, " ".join(AA[CODONS[c]] for c in codons), family="monospace", ha="center", fontsize=7)
    for i, site in enumerate(sites):
        strip.text(0.5, 0.32 - 0.24 * i, f"{site}   {changes[site]}", ha="center", fontsize=7)
    strip.axis("off")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path, help="directory containing recurrence.tsv and missense_by_tissue.tsv")
    parser.add_argument("tracks", type=Path, help="coverage and counts files named animal_tissue_gene.*.tsv")
    parser.add_argument("gtf")
    parser.add_argument("cds")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    recurrence = list(read_table(args.tables / "recurrence.tsv"))
    table = list(read_table(args.tables / "missense_by_tissue.tsv"))
    txs = {p[0] for p in PANELS.values()}
    exons = transcript_exons(args.gtf, txs)
    sequences = fasta(args.cds, txs)
    fig = plt.figure(figsize=(13, 4.6), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[0.8, 1.4, 1.2])
    ax = fig.add_subplot(grid[0, 0])
    ax.set_title("F", loc="left", fontsize=9)
    animals = [int(row["animals"]) for row in recurrence]
    bars = ax.bar(animals, [int(row["variants"]) for row in recurrence], color="#557992")
    ax.bar_label(bars, fmt="{:,.0f}", fontsize=7, padding=2)
    ax.set(xlabel="Animals", ylabel="Missense variants", xticks=animals)
    ax.spines[["top", "right"]].set_visible(False)
    for column, gene in enumerate(PANELS, 1):
        tx = PANELS[gene][0]
        plot_locus(fig, grid[0, column], gene, table, args.tracks, exons[tx], sequences[tx])
    fig.suptitle("RNA fragments by haplotype: REF above, ALT below", fontsize=9)
    fig.savefig(args.output)
    plt.close(fig)


if __name__ == "__main__":
    main()
