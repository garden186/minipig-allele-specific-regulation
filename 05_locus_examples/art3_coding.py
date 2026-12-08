"""Translate edited CDSs and align the resulting ART3 protein sequences."""

from __future__ import annotations

def check(name, condition, detail=None):
    if not condition:
        raise ValueError((name, detail))

CODE=dict(zip([a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],
              'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))

def translate(dna):
    check('CDS_multiple_of_three',len(dna)%3==0,len(dna))
    return ''.join(CODE[dna[i:i+3]] for i in range(0,len(dna),3))

def difference(a,b):
    n=0
    while n<min(len(a),len(b)) and a[n]==b[n]:n+=1
    m=0
    while m<min(len(a)-n,len(b)-n) and a[-m-1]==b[-m-1]:m+=1
    return dict(prefix=n,suffix=m,a=a[n:len(a)-m or None],b=b[n:len(b)-m or None],
                a_start=n+1,a_end=len(a)-m,b_start=n+1,b_end=len(b)-m)

def align(a,b,match=3,mismatch=-2,gap_open=-8,gap_extend=-1):
    """Return one optimal global alignment with affine gap penalties and its residue mapping and score."""
    n,m=len(a),len(b);neg=-10**9
    scores=[[[neg]*(m+1) for _ in range(n+1)] for _ in range(3)]
    trace=[[[0]*(m+1) for _ in range(n+1)] for _ in range(3)]
    scores[0][0][0]=0
    for i in range(1,n+1):scores[1][i][0]=gap_open+(i-1)*gap_extend;trace[1][i][0]=1 if i>1 else 0
    for j in range(1,m+1):scores[2][0][j]=gap_open+(j-1)*gap_extend;trace[2][0][j]=2 if j>1 else 0
    for i in range(1,n+1):
        for j in range(1,m+1):
            v=[scores[k][i-1][j-1] for k in range(3)];k=max(range(3),key=lambda k:v[k])
            scores[0][i][j]=v[k]+(match if a[i-1]==b[j-1] else mismatch);trace[0][i][j]=k
            v=[scores[k][i-1][j]+(gap_extend if k==1 else gap_open) for k in range(3)];k=max(range(3),key=lambda k:v[k])
            scores[1][i][j]=v[k];trace[1][i][j]=k
            v=[scores[k][i][j-1]+(gap_extend if k==2 else gap_open) for k in range(3)];k=max(range(3),key=lambda k:v[k])
            scores[2][i][j]=v[k];trace[2][i][j]=k
    i,j=n,m;k=max(range(3),key=lambda k:scores[k][i][j]);best=scores[k][i][j];aa=[];bb=[]
    while i or j:
        prev=trace[k][i][j]
        if k==0:aa.append(a[i-1]);bb.append(b[j-1]);i-=1;j-=1
        elif k==1:aa.append(a[i-1]);bb.append('-');i-=1
        else:aa.append('-');bb.append(b[j-1]);j-=1
        k=prev
    aa=''.join(reversed(aa));bb=''.join(reversed(bb));mapping={};i=j=0
    for x,y in zip(aa,bb):
        i+=x!='-';j+=y!='-'
        if x!='-' and y!='-':mapping[i]=j
    return aa,bb,mapping,best

def exon_skip(rebuilt_cds, cds_positions, stop_codon, target=(71792853, 71792883)):
    """Remove the target exon on the ART3 coding strand; positions and target are 0-based."""
    if len(rebuilt_cds) != len(cds_positions) or stop_codon not in {"TAA", "TAG", "TGA"}:
        raise ValueError("Invalid CDS positions or terminal stop")
    skipped = "".join(b for b, p in zip(rebuilt_cds, cds_positions) if not target[0] <= p < target[1])
    inclusion = translate(rebuilt_cds + stop_codon)
    skipping = translate(skipped + stop_codon)
    if "*" in inclusion[:-1] + skipping[:-1]:
        raise ValueError("An internal stop was found")
    return inclusion[:-1], skipping[:-1], difference(inclusion[:-1], skipping[:-1])
