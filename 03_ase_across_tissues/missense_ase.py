"""Summarize exonic-part ASE at phased missense SNVs (Fig. 1F and Table S4)."""

import argparse
import csv
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import median

from missense_annotation import index_cds, missense_changes, open_text


def rows(path):
    with open_text(path) as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def collect_tests(markers, tests, animal, annotate, groups):
    by_block = defaultdict(list)
    for marker in rows(markers):
        chrom, pos = marker["chrom"], int(marker["pos"])
        ref, alt, first = marker["ref"], marker["alt"], marker["first"]
        if first not in (ref, alt):
            raise ValueError(f"Unknown H1 allele at {chrom}:{pos} in {animal}")
        site = (chrom, pos, ref, alt)
        for gene, consequence in annotate(*site).items():
            by_block[gene, marker["block"]].append((site, consequence, first == alt))

    for row in rows(tests):
        gene, part = row["gene"], row["part"]
        variants = by_block.get((gene, row["block"]))
        if not variants:
            continue
        chrom, span, _ = part.split(":")
        start, end = map(int, span.split("-"))
        for site, consequence, alt_on_h1 in variants:
            # VCF positions are 1-based; exonic parts use 0-based, half-open intervals.
            if site[0] != chrom or not start < site[1] <= end:
                continue
            a, b = int(row["a"]), int(row["b"])
            if min(a, b) < 0 or a + b < 15 or row["sig"] not in {"0", "1"}:
                raise ValueError(f"Invalid ASE test for {animal} in {part}")
            counts = groups[site, gene, consequence, part, row["tissue"]]
            if animal in counts:
                raise ValueError(f"Duplicate animal for {site}, {gene}, {part}, {row['tissue']}")
            alt_count, ref_count = (a, b) if alt_on_h1 else (b, a)
            counts[animal] = (alt_count, ref_count, row["sig"] == "1")


def summarize(groups, animals, symbols):
    maximum = Counter()
    records = []
    for (site, gene, consequence, part, tissue), counts in groups.items():
        ref_up = sum(sig and ref > alt for alt, ref, sig in counts.values())
        alt_up = sum(sig and alt > ref for alt, ref, sig in counts.values())
        recurrence = max(ref_up, alt_up)
        if not recurrence:
            continue
        maximum[site] = max(maximum[site], recurrence)
        fractions = [max(ref, alt) / (ref + alt) for alt, ref, _ in counts.values()]
        cells = {animal: f"{alt} / {ref}" + (" *" if sig else "")
                 for animal, (alt, ref, sig) in counts.items()}
        chrom, pos, ref, alt = site
        transcript, change = consequence
        details = [symbols.get(gene, ""), gene, transcript, f"{chrom}:{pos}:{ref}>{alt}",
                   change, tissue, len(counts),
                   ref_up, alt_up, len(counts) - ref_up - alt_up]
        order = (-recurrence, int(chrom), pos, ref, alt, gene, part, tissue)
        records.append((site, order, details, 100 * median(fractions), cells))

    records.sort(key=lambda row: (-maximum[row[0]], row[1]))
    table = [details + [maximum[site], major] + [cells.get(animal, "") for animal in animals]
             for site, _, details, major, cells in records]
    return table, sorted(Counter(maximum.values()).items())


def write_table(path, header, data):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path, help="TSV with animal, markers and tests paths")
    parser.add_argument("gtf")
    parser.add_argument("cds")
    parser.add_argument("peptides")
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    index, symbols = index_cds(args.gtf, args.cds, args.peptides)
    # The manuscript uses the CYP2C293 symbol for this Ensembl 115 gene.
    symbols["ENSSSCG00000061845"] = "CYP2C293"

    @lru_cache(maxsize=131072)
    def annotate(chrom, pos, ref, alt):
        return missense_changes(index, chrom, pos, ref, alt)

    groups, animals = defaultdict(dict), set()
    for sample in rows(args.manifest):
        animal = sample["animal"]
        if animal in animals:
            raise ValueError(f"Duplicate animal in manifest: {animal}")
        animals.add(animal)
        collect_tests(args.manifest.parent / sample["markers"], args.manifest.parent / sample["tests"],
                      animal, annotate, groups)
    animals = sorted(animals)
    table, recurrence = summarize(groups, animals, symbols)
    header = ["Gene symbol", "Ensembl gene ID", "Ensembl transcript ID", "Variant (chr:pos:REF>ALT)",
              "Predicted amino acid change", "Tissue", "Animals tested (n)", "REF higher (n)",
              "ALT higher (n)", "Nonsignificant (n)", "Maximum recurrence per variant (n)",
              "Median major-haplotype fraction (%)", *(f"Animal {animal}" for animal in animals)]
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_table(args.outdir / "missense_by_tissue.tsv", header, table)
    write_table(args.outdir / "recurrence.tsv", ["animals", "variants"], recurrence)


if __name__ == "__main__":
    main()
