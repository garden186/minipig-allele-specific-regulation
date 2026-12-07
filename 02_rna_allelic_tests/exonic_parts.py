"""Split expressed autosomal exons into strand-specific, non-overlapping parts using RSEM and Ensembl GTF."""

from __future__ import annotations

import bisect, csv, gzip, re
from decimal import Decimal
from collections import Counter, defaultdict

AUTO = set(str(i) for i in range(1, 19))

def need(ok, text):
    if not ok:
        raise ValueError(text)

def op(p, mode='rt'):
    return (gzip.open if str(p).endswith('.gz') else open)(p, mode, encoding='utf-8', newline='')

def annotation(gtf, selected=None):
    tx = {}
    with op(gtf) as f:
        for line in f:
            if line.startswith('#'):
                continue
            x = line.rstrip('\r\n').split('\t')
            if x[2] != 'exon':
                continue
            a = dict(re.findall(r'(\w+) "([^\"]*)"', x[8]))
            g, t = a['gene_id'], a['transcript_id']
            z = tx.setdefault(t, dict(gene=g, chrom=x[0], strand=x[6], exons=set()))
            need((z['gene'], z['chrom'], z['strand']) == (g, x[0], x[6]), 'Inconsistent transcript')
            z['exons'].add((int(x[3])-1, int(x[4])))
    reference_tx = tx
    tx = {t:z for t,z in tx.items() if z['chrom'] in AUTO and (selected is None or t in selected)}
    cuts = defaultdict(lambda: defaultdict(list))
    gene_tx = defaultdict(set)
    for t, z in tx.items():
        ex = sorted(z['exons'], reverse=z['strand']=='-')
        ascending = sorted(ex)
        need(all(a[1] <= b[0] for a, b in zip(ascending, ascending[1:])), 'Overlapping exons within transcript')
        z['tss1'] = ex[0][0]+1 if z['strand']=='+' else ex[0][1]
        gene_tx[z['gene']].add(t)
        for i, (s, e) in enumerate(ex):
            role = 'FIRST_LAST' if len(ex)==1 else 'FIRST' if i==0 else 'LAST' if i==len(ex)-1 else 'INTERNAL'
            m = (z['gene'], t, role)
            cuts[z['chrom'], z['strand']][s].append((1, m))
            cuts[z['chrom'], z['strand']][e].append((-1, m))
    parts, groups = {}, {}
    for (ch, st), ev in sorted(cuts.items()):
        active, points, ids = set(), sorted(ev), []
        for s, e in zip(points, points[1:]):
            for direction, m in ev[s]:
                if direction < 0:
                    active.remove(m)
            for direction, m in ev[s]:
                if direction > 0:
                    active.add(m)
            if not active:
                continue
            pid = '{}:{}-{}:{}'.format(ch, s, e, st)
            genes = sorted({m[0] for m in active})
            tids = sorted({m[1] for m in active})
            g = genes[0] if len(genes)==1 else ''
            parts[pid] = dict(part_id=pid, chrom=ch, start0=s, end0=e, strand=st,
                             gene_id=g, gene_ids=genes, transcript_ids=tids, members=sorted(active),
                             length=e-s, unique_gene=int(bool(g)),
                             all_gene_transcripts=int(bool(g) and set(tids)==gene_tx[g]),
                             tss_ids=sorted({ch+':'+st+':'+str(tx[t]['tss1']) for t in tids}))
            ids.append(pid)
        groups[ch, st] = ([parts[p]['start0'] for p in ids], [parts[p]['end0'] for p in ids], ids)
    return dict(parts=parts, groups=groups, transcripts=tx, gene_transcripts=gene_tx,
                reference_transcripts=reference_tx)

def select_transcripts(path, ann):
    """Use the reported TPM, never expected_count or allele-specific evidence."""
    ref = ann['reference_transcripts']; seen = set(); selected = set(); rows = []; audit = Counter()
    with op(path) as f:
        reader = csv.DictReader(f, delimiter='\t')
        need({'transcript_id','gene_id','length','effective_length','expected_count','TPM'} <= set(reader.fieldnames or []),
             'RSEM isoforms.results header mismatch')
        for r in reader:
            t = r['transcript_id']
            need(t not in seen, 'Duplicate RSEM transcript ID: '+t); seen.add(t)
            need(t in ref, 'RSEM transcript absent from exact GTF: '+t)
            z = ref[t]
            need(r['gene_id']==z['gene'], 'RSEM/GTF gene mismatch: '+t)
            need(int(r['length'])==sum(e-s for s,e in z['exons']), 'RSEM/GTF transcript length mismatch: '+t)
            tpm, ec, el = (Decimal(r[k]) for k in ('TPM','expected_count','effective_length'))
            need(all(x.is_finite() and x>=0 for x in (tpm,ec,el)), 'Invalid RSEM numeric value')
            auto = z['chrom'] in AUTO
            retained = auto and tpm>0
            if retained:
                selected.add(t)
            audit['RSEM_transcripts'] += 1
            audit['autosomal_transcripts'] += auto
            audit['autosomal_TPM_positive'] += retained
            audit['autosomal_TPM_zero'] += auto and tpm==0
            audit['autosomal_TPM_zero_expected_count_positive'] += auto and tpm==0 and ec>0
            audit['autosomal_effective_length_zero'] += auto and el==0
            rows.append(dict(transcript_id=t,gene_id=r['gene_id'],chrom=z['chrom'],TPM=r['TPM'],
                             expected_count=r['expected_count'],effective_length=r['effective_length'],
                             selected=int(retained),reason='TPM_GT_0' if retained else 'TPM_ZERO' if auto else 'OUTSIDE_AUTOSOMAL_PILOT'))
    need(set(ann['transcripts'])<=seen, 'RSEM lacks one or more autosomal GTF transcripts; missing is not zero')
    # Return the selection audit in memory.
    return selected, dict(audit), rows

def hits(ann, chrom, strand, start, end):
    starts, ends, ids = ann['groups'].get((chrom, strand), ([], [], []))
    j = bisect.bisect_right(ends, start)
    while j < len(ids) and starts[j] < end:
        yield ids[j]
        j += 1


def expressed_parts(gtf, rsem_isoforms):
    all_exons = annotation(gtf)
    selected, _, _ = select_transcripts(rsem_isoforms, all_exons)
    return annotation(gtf, selected)
