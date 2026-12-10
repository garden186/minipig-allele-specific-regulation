"""Count haplotype-assigned RNA fragments across the SDR39U1 and SULT1A3 exons."""

import argparse
import csv
import gzip
import re
import subprocess
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path


# Chromosome, gene ID, exon bounds (1-based, inclusive), and phased coding SNVs.
LOCI = {
    "SDR39U1": ("7", "ENSSSCG00000001983", 74853035, 74855117,
                [(74853463, "G", "A"), (74853488, "G", "A")]),
    "SULT1A3": ("3", "ENSSSCG00000021557", 18352255, 18352380, [(18352368, "A", "G")]),
}


def open_text(path):
    return gzip.open(path, "rt") if Path(path).suffix == ".gz" else open(path, encoding="utf-8")


def phase_markers(path, chrom, anchors):
    sites = {}
    with open_text(path) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["chrom"] != chrom:
                continue
            pos = int(row["pos"])
            ref, alt, first = row["ref"], row["alt"], row["first"]
            if (pos in sites or ref not in {"A", "C", "G", "T"} or alt not in {"A", "C", "G", "T"}
                    or first not in (ref, alt) or ref == alt or not row["block"]):
                raise ValueError(f"Invalid phased marker at {chrom}:{pos}")
            sites[pos] = (row["block"], ref, alt, first)
    phases = set()
    for pos, ref, alt in anchors:
        if pos not in sites or sites[pos][1:3] != (ref, alt):
            raise ValueError(f"Missing focal SNV {chrom}:{pos}:{ref}>{alt}")
        block, _, _, first = sites[pos]
        phases.add((block, first == alt))
    if len(phases) != 1:
        raise ValueError("Focal ALT alleles must lie on the same native haplotype")
    block, alt_on_h1 = phases.pop()
    # A quality-passing observation from any other block prevents assignment.
    markers = {}
    for pos, (marker_block, ref, alt, h1) in sites.items():
        if marker_block == block:
            h2 = alt if h1 == ref else ref
            markers[pos - 1] = (h1, h2)
        else:
            markers[pos - 1] = None
    return markers, alt_on_h1


def exonic_parts(path, chrom):
    by_strand = defaultdict(list)
    with open_text(path) as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            contig, span, strand = row["part_id"].split(":")
            if contig == chrom:
                lo, hi = map(int, span.split("-"))
                by_strand[strand].append((lo, hi, row["part_id"], row["gene_ids"].split(";")))
    index = {}
    for strand in ("+", "-"):
        parts = sorted(by_strand[strand])
        if any(a[1] > b[0] for a, b in zip(parts, parts[1:])):
            raise ValueError(f"Overlapping exonic parts on {chrom}{strand}")
        index[strand] = ([p[1] for p in parts], parts)
    return index


def sam_records(path, region):
    if path.name.endswith((".sam", ".sam.gz")):
        with open_text(path) as stream:
            yield from stream
    else:
        with subprocess.Popen(["samtools", "view", "--fetch-pairs", str(path), region],
                              stdout=subprocess.PIPE, text=True) as proc:
            yield from proc.stdout
            if proc.wait():
                raise RuntimeError(f"samtools view failed for {region}")


def read_pairs(lines, library):
    templates = defaultdict(dict)
    for line in lines:
        if line.startswith("@"):
            continue
        fields = line.rstrip("\r\n").split("\t")
        name, flag = fields[0], int(fields[1])
        tags = {k: v for k, _, v in (t.split(":", 2) for t in fields[11:])}
        if tags.get("RG") != library or flag & (4 | 8 | 256 | 512 | 2048):
            continue
        if flag & 3 != 3 or bool(flag & 64) == bool(flag & 128):
            continue
        if fields[4] != "255" or tags.get("NH") != "1" or tags.get("vW", "1") != "1":
            continue
        key = tuple(fields[:11] + sorted(fields[11:]))
        templates[name][key] = fields[:11]
    for records in templates.values():
        if len(records) != 2:
            continue
        a, b = records.values()
        fa, fb = int(a[1]), int(b[1])
        if (fa | fb) & 1024 or bool(fa & 64) == bool(fb & 64):
            continue
        if a[2] != b[2] or any(r[6] not in ("=", a[2]) for r in (a, b)):
            continue
        if (a[7], b[7]) != (b[3], a[3]):
            continue
        if bool(fa & 32) == bool(fb & 16) and bool(fb & 32) == bool(fa & 16):
            yield a, b


def aligned_spans(read):
    pos, query = int(read[3]) - 1, 0
    for length, op in re.findall(r"(\d+)([MIDNSHP=X])", read[5]):
        length = int(length)
        if op in "M=X":
            yield pos, pos + length, query
        if op in "M=XDN":
            pos += length
        if op in "M=XIS":
            query += length


def count_coverage(pairs, gene, lo, hi, markers, annotation, source_parts):
    depth = [[0, 0, 0] for _ in range(hi - lo)]
    counts = [0, 0, 0]
    for pair in pairs:
        genes, touched, covered, votes = set(), set(), set(), set()
        for read in pair:
            flag = int(read[1])
            strand = "+" if bool(flag & 64) == bool(flag & 16) else "-"
            ends, parts = annotation[strand]
            for start, end, query in aligned_spans(read):
                i = bisect_right(ends, start)
                while i < len(parts) and parts[i][0] < end:
                    touched.add(parts[i][2])
                    genes.update(parts[i][3])
                    i += 1
                covered.update(range(max(lo, start), min(hi, end)))
                for p in range(start, end):
                    if p not in markers:
                        continue
                    q = query + p - start
                    if read[10] == "*" or ord(read[10][q]) - 33 < 10:
                        continue
                    alleles = markers[p]
                    base = read[9][q].upper()
                    votes.add(alleles.index(base) if alleles and base in alleles else 2)
        if genes != {gene} or not covered:
            continue
        hap = votes.pop() if len(votes) == 1 else 2
        for p in covered:
            depth[p - lo][hap] += 1
        if touched & source_parts:
            counts[hap] += 1
    return depth, counts


def write_tracks(prefix, library, gene, start, depth, counts, alt_on_h1):
    alt = 0 if alt_on_h1 else 1
    with open(f"{prefix}.coverage.tsv", "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["pos", "REF", "ALT", "unassigned"])
        writer.writerows((pos, row[1 - alt], row[alt], row[2]) for pos, row in enumerate(depth, start))
    with open(f"{prefix}.counts.tsv", "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["library", "gene", "REF", "ALT", "unassigned"])
        writer.writerow([library, gene, counts[1 - alt], counts[alt], counts[2]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gene", choices=LOCI)
    parser.add_argument("library", help="animal_tissue library ID")
    parser.add_argument("alignment", type=Path, help="indexed BAM or locus SAM with both mates")
    parser.add_argument("markers", help="all eligible native markers on the chromosome")
    parser.add_argument("annotation", help="strand-specific exonic parts and gene IDs")
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--part", action="append", required=True, help="TPM-positive source part, repeatable")
    parser.add_argument("--read-group", help="RG tag when it differs from the library ID")
    args = parser.parse_args()
    chrom, gene, lo, hi, anchors = LOCI[args.gene]
    markers, alt_on_h1 = phase_markers(args.markers, chrom, anchors)
    annotation = exonic_parts(args.annotation, chrom)
    source_parts = set(args.part)
    available = {part for _, rows in annotation.values() for _, _, part, genes in rows if gene in genes}
    if not source_parts <= available:
        parser.error("Source parts must belong to the focal gene in the supplied annotation")
    records = sam_records(args.alignment, f"{chrom}:{lo}-{hi}")
    pairs = ((a, b) for a, b in read_pairs(records, args.read_group or args.library) if a[2] == chrom)
    depth, counts = count_coverage(pairs, gene, lo - 1, hi, markers, annotation, source_parts)
    write_tracks(args.prefix, args.library, args.gene, lo, depth, counts, alt_on_h1)


if __name__ == "__main__":
    main()
