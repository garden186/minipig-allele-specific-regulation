"""Annotate phased coding SNVs against Ensembl CDS and peptide sequences."""

import gzip
import re
from collections import defaultdict
from dataclasses import dataclass, field
from itertools import product
from pathlib import Path


CODONS = dict(zip(("".join(b) for b in product("TCAG", repeat=3)),
                  "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
COMPLEMENT = str.maketrans("ACGT", "TGCA")
AA = dict(zip("ARNDCQEGHILKMFPSTWYV",
              "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split()))
BASES = frozenset("ACGT")
AUTOSOMES = {str(i) for i in range(1, 19)}


def open_text(path):
    opener = gzip.open if Path(path).suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8", newline="")


def fasta(path, identifiers):
    sequences = {}
    with open_text(path) as stream:
        name = None
        for line in stream:
            if line.startswith(">"):
                name = line[1:].split()[0].split(".")[0]
                if name in identifiers:
                    sequences[name] = []
            elif name in sequences:
                sequences[name].append(line.strip().upper())
    return {name: "".join(lines) for name, lines in sequences.items()}


@dataclass
class Transcript:
    gene: str
    chrom: str
    strand: str
    protein: str = ""
    canonical: bool = False
    selenoprotein: bool = False
    cds: list = field(default_factory=list)


def coding_transcripts(gtf):
    transcripts, symbols = {}, {}
    with open_text(gtf) as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, feature, lo, hi, _, strand, phase, attrs = line.rstrip().split("\t")
            if chrom not in AUTOSOMES or feature not in {"CDS", "gene", "transcript", "Selenocysteine"}:
                continue
            attrs_dict = dict(re.findall(r'(\w+) "([^"]+)";', attrs))
            gene = attrs_dict["gene_id"]
            if feature == "gene":
                symbols[gene] = attrs_dict.get("gene_name", "")
                continue
            name = attrs_dict["transcript_id"]
            if name not in transcripts:
                transcripts[name] = Transcript(gene, chrom, strand)
            tx = transcripts[name]
            if feature == "CDS":
                tx.cds.append((int(lo), int(hi), int(phase)))
                tx.protein = attrs_dict.get("protein_id", "")
            elif feature == "transcript":
                tx.canonical = 'tag "Ensembl_canonical"' in attrs
            else:
                tx.selenoprotein = True
    return {name: tx for name, tx in transcripts.items() if tx.cds and tx.protein}, symbols


def coding_segments(tx, sequence, peptide):
    """Map CDS intervals to offsets after checking GTF phase and the reference translation."""
    intervals = sorted(tx.cds, reverse=tx.strand == "-")
    padding = -intervals[0][2] % 3
    offset = padding
    segments = []
    for start, end, phase in intervals:
        if phase != -offset % 3:
            return
        segments.append((start, end, offset))
        offset += end - start + 1
    if len(sequence) not in (offset, offset + 3) or sequence[:padding] != "N" * padding:
        return
    sequence = sequence[:offset - offset % 3]
    translation = "".join(CODONS.get(sequence[i:i + 3], "X") for i in range(0, len(sequence), 3))
    start_codon = sequence[:3] in {"ATG", "CTG", "TTG"} and peptide.startswith("M")
    if start_codon:
        translation = "M" + translation[1:]
    if len(peptide) not in (len(translation), len(translation) + int(bool(offset % 3))):
        return
    if any(a != b and not (tx.selenoprotein and a == "*" and b == "U")
           for a, b in zip(translation, peptide)):
        return
    return segments, sequence, start_codon


def index_cds(gtf, cds_fasta, peptide_fasta):
    transcripts, symbols = coding_transcripts(gtf)
    sequences = fasta(cds_fasta, transcripts)
    peptides = fasta(peptide_fasta, {tx.protein for tx in transcripts.values()})
    index = defaultdict(list)
    for name, tx in transcripts.items():
        if name not in sequences or tx.protein not in peptides:
            continue
        checked = coding_segments(tx, sequences[name], peptides[tx.protein])
        if checked is None:
            continue
        segments, sequence, start_codon = checked
        for lo, hi, offset in segments:
            interval = (lo, hi, offset, name, tx, sequence, start_codon)
            for bucket in range(lo // 256, hi // 256 + 1):
                index[tx.chrom, bucket].append(interval)
    return index, symbols


def missense_changes(index, chrom, pos, ref, alt):
    """Return one missense consequence per gene, preferring the canonical transcript."""
    best = {}
    if ref not in BASES or alt not in BASES or ref == alt:
        return best
    for lo, hi, offset, name, tx, sequence, start_codon in index.get((chrom, pos // 256), ()):
        if not lo <= pos <= hi:
            continue
        if tx.strand == "+":
            i, old, new = offset + pos - lo, ref, alt
        else:
            i, old, new = offset + hi - pos, ref.translate(COMPLEMENT), alt.translate(COMPLEMENT)
        if i >= len(sequence) or sequence[i] != old or (start_codon and i < 3):
            continue
        j = i % 3
        codon = sequence[i - j:i - j + 3]
        ref_aa = CODONS.get(codon)
        alt_aa = CODONS.get(codon[:j] + new + codon[j + 1:])
        if ref_aa not in AA or alt_aa not in AA or ref_aa == alt_aa:
            continue
        annotation = (not tx.canonical, name, f"p.({AA[ref_aa]}{i // 3 + 1}{AA[alt_aa]})")
        if tx.gene not in best or annotation < best[tx.gene]:
            best[tx.gene] = annotation
    return {gene: (name, change) for gene, (_, name, change) in best.items()}
