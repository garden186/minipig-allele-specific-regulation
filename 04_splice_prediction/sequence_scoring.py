"""Unmasked transcript-oriented inference for an SNV with SpliceAI or Pangolin."""

from __future__ import annotations

import os, warnings
from pathlib import Path

def chrom(x): x=str(x); return x[3:] if x.startswith('chr') else x

class Fasta:
    def __init__(self,path):
        self.path=Path(path);self.f=open(path,'rb');self.idx={};self.names={}
        with open(str(path)+'.fai') as f:
            for line in f:
                x=line.split();c=chrom(x[0])
                if c in self.idx:raise ValueError('Ambiguous FASTA contig alias')
                self.names[c]=x[0];self.idx[c]=tuple(map(int,x[1:5]))
    def get(self,c,a,b):
        length,offset,width,bytesline=self.idx[chrom(c)]
        if a<0 or b>length or a>=b:raise ValueError('FASTA interval outside contig')
        start=offset+a//width*bytesline+a%width
        end=offset+(b-1)//width*bytesline+(b-1)%width+1
        self.f.seek(start);s=self.f.read(end-start).replace(b'\n',b'').replace(b'\r',b'').decode().upper()
        if len(s)!=b-a:raise ValueError('FASTA index mismatch')
        return s
    def close(self):self.f.close()

def revcomp(s):return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]

def mutation_sequences(fasta,c,p,ref,alt,strand,distance):
    """Model input in transcript orientation; returned start is the genomic 0-based start of the output window."""
    c=chrom(c);p0=p-1; start=p0-distance-5000;end=p0+distance+5001
    if start<0 or end>fasta.idx[c][0]:return None
    seq=fasta.get(c,start,end);i=p0-start
    if seq[i]!=ref:raise ValueError(f'Reference mismatch at {c}:{p}')
    mut=seq[:i]+alt+seq[i+1:]
    if strand=='-':seq,mut=revcomp(seq),revcomp(mut)
    return seq,mut,p0-distance

def splice_site(exon, kind, strand, name):
    a,b=exon
    p = (b-1 if strand=='+' else a) if kind=='donor' else (a if strand=='+' else b-1)
    direction = 1 if strand=='+' else -1
    intron = [p+direction*i for i in (1,2)] if kind=='donor' else [p-direction*i for i in (1,2)]
    return dict(name=name,kind=kind,pos0=p,canonical0=intron)

PANGOLIN_TISSUES=('heart','liver','brain','testis')

def model_groups(engine, w):
    """Official layouts. Pangolin v2 (current upstream): final.{1..3}.{0,2,4,6}.3.v2, official scoring reads
    channel [1,4,7,10][tissue] only; the other channels of v2 weights are not used upstream and are not exported."""
    if engine=='spliceai':
        return 'spliceai_5_hdf5',[dict(labels={'acceptor':1,'donor':2},weights=[w/f'spliceai{x}.h5' for x in range(1,6)])]
    v2=[w/f'final.{j}.{2*t}.3.v2' for t in range(4) for j in range(1,4)]
    if not all(x.is_file() for x in v2):raise ValueError('Pangolin v2 weights (final.{1..3}.{0,2,4,6}.3.v2) not found; other layouts are not supported in v0.1.1')
    return 'pangolin_v2_3_per_tissue_official_channels',[dict(labels={name+'_probability':3*t+1},weights=[w/f'final.{j}.{2*t}.3.v2' for j in range(1,4)]) for t,name in enumerate(PANGOLIN_TISSUES)]

class Backend:
    def __init__(self,manifest,device='cpu',threads=4):
        import numpy as np
        self.np=np;self.engine=manifest['engine'];self.groups=[];self.device_name=device
        # The caller supplies installed model weights through the manifest.
        if self.engine=='pangolin':
            import torch
            from pangolin.model import Pangolin,L,W,AR
            torch.set_num_threads(threads);self.torch=torch;self.device=torch.device(device)
            for g in manifest['groups']:
                mm=[]
                for w in g['weights']:
                    model=Pangolin(L,W,AR)
                    model.load_state_dict(torch.load(w['path'],map_location='cpu',weights_only=True),strict=True)
                    mm.append(model.to(self.device).eval())
                self.groups.append((g['labels'],mm))
        else:
            if device not in ('cpu','cuda'):raise ValueError('SpliceAI device is cpu or cuda')
            os.environ['CUDA_VISIBLE_DEVICES']='-1' if device=='cpu' else os.environ.get('CUDA_VISIBLE_DEVICES','0')
            import tensorflow as tf
            tf.config.threading.set_intra_op_parallelism_threads(threads)
            tf.config.threading.set_inter_op_parallelism_threads(1)
            if device=='cuda' and not tf.config.list_physical_devices('GPU'):raise ValueError('CUDA requested, TensorFlow GPU absent')
            for gpu in tf.config.list_physical_devices('GPU'):tf.config.experimental.set_memory_growth(gpu,True)
            from tensorflow.keras.models import load_model
            for g in manifest['groups']:self.groups.append((g['labels'],[load_model(w['path'],compile=False) for w in g['weights']]))
    def predict(self,seqs):
        """seqs in transcript orientation; returns label -> array (len(seqs), n) in transcript orientation."""
        np=self.np;n=len(seqs[0])-10000
        if n<1 or any(len(s)!=len(seqs[0]) for s in seqs):raise ValueError('Invalid model input length')
        lookup=np.zeros((256,4),dtype=np.float32)
        for i,a in enumerate('ACGT'):lookup[ord(a),i]=1
        x=np.stack([lookup[np.frombuffer(s.encode(),dtype=np.uint8)] for s in seqs])
        result={}
        for labels,models in self.groups:
            outputs=[]
            for model in models:
                if self.engine=='pangolin':
                    with self.torch.inference_mode():y=model(self.torch.from_numpy(x.transpose(0,2,1)).to(self.device)).detach().cpu().numpy().transpose(0,2,1)
                    if y.shape!=(len(seqs),n,12):raise ValueError(f'Unsupported Pangolin output shape: {y.shape}')
                else:
                    y=model(x,training=False).numpy()
                    if y.shape!=(len(seqs),n,3):raise ValueError(f'Unsupported SpliceAI output shape: {y.shape}')
                if not np.isfinite(y).all() or np.min(y)<-1e-6 or np.max(y)>1.000001:raise ValueError('Nonfinite/out-of-range model prediction')
                outputs.append(y)
            y=np.mean(outputs,axis=0)
            for label,ch in labels.items():result[label]=y[:,:,ch]
        return result

def prediction_summary(ref,alt,start0,pos,strand):
    """Pure-Python summary, output coordinates returned in genomic orientation."""
    if strand=='-':ref=list(reversed(ref));alt=list(reversed(alt))
    delta=[float(a)-float(r) for a,r in zip(alt,ref)]
    gain=max(range(len(delta)),key=lambda i:delta[i]);loss=min(range(len(delta)),key=lambda i:delta[i])
    return dict(max_gain=max(0,delta[gain]),gain_pos1=start0+gain+1,max_loss=max(0,-delta[loss]),loss_pos1=start0+loss+1,max_abs_delta=max(abs(x) for x in delta)),ref,alt


def load_model(engine, weights, device="cpu", threads=4):
    """Load five SpliceAI networks or three official Pangolin networks per tissue."""
    if engine not in {"spliceai", "pangolin"}:
        raise ValueError("Unknown engine")
    _, groups = model_groups(engine, Path(weights))
    manifest = dict(engine=engine, groups=[
        dict(labels=g["labels"], weights=[{"path": str(p)} for p in g["weights"]]) for g in groups])
    return Backend(manifest, device=device, threads=threads)
