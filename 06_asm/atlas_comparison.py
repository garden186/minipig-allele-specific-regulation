"""Compare recurrent pig CpGs with published tissue-specific human ASM intervals."""
import csv, gzip, itertools
from pathlib import Path
from collections import defaultdict
from bisect import bisect_left
import openpyxl

def compare(pig_cpgs, human_transcripts, atlas_workbook, chain):
    """Return pig-to-human dyad mappings and the gene-level atlas summary."""
    source = Path(pig_cpgs)
    cells = {'Heart':'Heart-Cardio','Kidney':'Kidney-Ep','Liver':'Liver-Hep'}
    pairs = defaultdict(dict)
    with source.open(encoding='utf-8-sig') as stream:
        for r in csv.DictReader(stream, delimiter='\t'):
            if int(r['n_significant']) >= 3:
                pairs[r['tissue'],r['gene']][('chr'+r['chrom'].removeprefix('chr'),int(r['pos1']))] = (r['n_significant'],r['n_testable'])
    genes = {g for t,g in pairs}
    aliases = {'PARK2':'PRKN','WDR69':'DAW1','RGNEF':'ARHGEF28','C12orf55':'CFAP54'}
    tx = defaultdict(set)
    with gzip.open(human_transcripts,'rt') as f:
        for row in csv.reader(f, delimiter='\t'):
            chrom=row[2]
            gene=aliases.get(row[12],row[12])
            if gene in genes and chrom in {'chr'+str(i) for i in range(1,23)} and row[1].startswith(('NM_','NR_')):
                tx[chrom].add((int(row[4]),int(row[5]),gene))
    assert {g for v in tx.values() for a,b,g in v} == genes
    book=openpyxl.load_workbook(atlas_workbook,read_only=True,data_only=True)
    evidence=defaultdict(list)
    regions=defaultdict(set)
    for chrom,pos,snp,ref,alt,region,qs,labels,freq,classification in itertools.islice(book['5. SD-ASM SNPs'].values,3,None):
        if not labels:continue
        labels=[x.strip() for x in str(labels).split(',')]
        qs=[x.strip() for x in str(qs).split(',')]
        assert len(labels)==len(qs),(labels,qs)
        cc,bounds=region.split(':'); left,right=map(int,bounds.split('-'))
        for t,cell in cells.items():
            if cell not in labels:continue
            q=float(qs[labels.index(cell)])
            if q>0.05:continue
            regions[t,chrom].add((left,right,region))
            for g in {g for a,b,g in tx[chrom] if a < pos <= b}:
                if (t,g) in pairs:
                    evidence[t,g].append((snp,chrom,pos,ref,alt,region,q,classification,len(labels)))
    # Lift both adjacent bases of each recurrent pig CpG through a single ungapped
    # chain block. Retain all possible placements, then require a unique placement.
    coords=defaultdict(set)
    for values in pairs.values():
        for c,pos in values:coords[c].add(pos-1)
    coords={c:sorted(v) for c,v in coords.items()}
    mapped=defaultdict(set)
    with gzip.open(chain,'rt') as f:
        relevant=False
        for line in f:
            if line.startswith('chain'):
                _,score,c,ts,strand,start,end,qc,qsize,qs,qstart,qend,number=line.split()
                assert strand=='+'
                start,end,qstart,qsize=map(int,(start,end,qstart,qsize))
                sites=coords.get(c,[])
                i=bisect_left(sites,start)
                relevant=i<len(sites) and sites[i]+2<=end
                continue
            if not relevant or not line.strip():continue
            sizes=list(map(int,line.split()))
            n=sizes[0]
            while i<len(sites) and sites[i]<start+n:
                bp=sites[i]
                if start<=bp and bp+2<=start+n:
                    a=qstart+bp-start
                    aa=a if qs=='+' else qsize-a-2
                    mapped[c,bp+1].add((qc,aa,qs))
                i+=1
            if len(sizes)==3:
                start+=n+sizes[1]
                qstart+=n+sizes[2]
            else:relevant=False
    lift=[]
    same_interval=defaultdict(set)
    for (t,g),values in sorted(pairs.items()):
        for (c,pos),(ns,nt) in sorted(values.items()):
            dest=mapped[c,pos]
            row=[t,g,c,pos,ns,nt,len(dest)]
            if len(dest)!=1:lift.append(row+['','','','','']);continue
            qc,a,strand=next(iter(dest))
            hits=sorted(r for lo,hi,r in regions[t,qc] if lo<=a and a+2<=hi)
            inside=any(lo<=a and a+2<=hi and h==g for lo,hi,h in tx[qc])
            if hits:same_interval[t,g].add((c,pos))
            lift.append(row+[qc,a+1,strand,inside,';'.join(hits)])
    summary=[]
    for (t,g),sites in sorted(pairs.items()):
        ev=evidence[t,g]
        best=min(ev,key=lambda v:v[6]) if ev else None
        summary.append([t,g,len(sites),max(int(v[0]) for v in sites.values()),cells[t],len(set(v[5] for v in ev)),len(set(v[0] for v in ev)),best[0] if best else '',best[6] if best else '',len(same_interval[t,g])])
    book.close()
    return lift, summary
