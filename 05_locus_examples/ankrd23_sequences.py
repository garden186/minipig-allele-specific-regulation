"""Construct the alternative sequences and extract site scores for the Figure 3 locus."""
import hashlib, itertools

PG_CHANNELS = tuple(t + "_probability" for t in ("heart", "liver", "brain", "testis"))

def construct_sequences(locus, ref):
    if hashlib.sha256(ref.encode()).hexdigest() != locus["sequence_sha256"] or set(ref) - set("ACGT"):
        raise ValueError("Reference window mismatch")
    if locus["strand"] != "+" or locus["chrom"] != "3":
        raise ValueError("Unexpected locus or strand")
    sequences = {"REF": ref}
    positions = {}
    variants = sorted(locus["alleles"], key=lambda v: int(v.split(":")[1]))
    for v in variants:
        chrom, pos, r, alt = v.split(":")
        i = int(pos) - 1 - locus["start0"]
        if (chrom != "3" or not 0 <= i < len(ref) or ref[i] != r or len(alt) != 1
                or alt not in "ACGT" or alt == r or i in positions.values()):
            raise ValueError(f"Invalid SNV: {v}")
        positions[v] = i
        sequences[v] = ref[:i] + alt + ref[i+1:]
    haplotypes = {}
    for h in "abcdef":
        unknown = [v for v in variants if not locus["alleles"][v][h]]
        for bases in itertools.product(*(v.split(":")[2:] for v in unknown)):
            filled = dict(zip(unknown, bases))
            sequence = list(ref)
            carried = []
            for v in variants:
                allele = filled.get(v) or locus["alleles"][v][h]
                if allele not in v.split(":")[2:]:
                    raise ValueError(f"Unexpected allele for {h}: {v}")
                sequence[positions[v]] = allele
                if allele != ref[positions[v]]:
                    carried.append(v)
            name = h if not bases else h + "_" + "".join(bases)
            sequences[name] = "".join(sequence)
            haplotypes[name] = dict(haplotype=h, alternatives=filled, carried=carried)
    if len(variants) != 41 or len(haplotypes) != 10 or len(locus["sites"]) != 4:
        raise ValueError("Figure 3 input dimensions changed")
    return locus, sequences, haplotypes

def score_sites(backend, engine, locus, sequences):
    names = list(sequences)
    values = {}
    rows = []
    for i in range(0,len(names),4):
        batch = names[i:i+4]
        pred = backend.predict([sequences[name] for name in batch])
        for site,pos in sorted(locus["sites"].items()):
            index = pos - 1 - locus["start0"] - 5000
            if not 0 <= index < len(sequences["REF"]) - 10000:
                raise ValueError("Site outside scored interval")
            channels = (site.split("_")[1],) if engine == "spliceai" else PG_CHANNELS
            for channel in channels:
                for j,name in enumerate(batch):
                    value = float(pred[channel][j,index])
                    values[name,site,channel] = value
                    rows.append(dict(sequence=name,site=site,pos1=pos,channel=channel,score=value))
    return rows
