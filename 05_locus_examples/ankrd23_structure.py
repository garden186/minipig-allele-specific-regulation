"""Reference-position matched comparison of the four ANKRD23 protein ensembles."""

from __future__ import annotations

from pathlib import Path
import numpy as np

DELETED={'inclusion':None,'skip_matched':(209,274),'skip_E8_matched':(209,241),'skip_E9_matched':(242,274)}

AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))

REPEATS={'ANK1':(143,175),'ANK2':(176,208),'ANK3':(209,241),'ANK4':(242,274)}

REGIONS={'all':(1,305),'N_term_1_142':(1,142),**REPEATS,'ANK1_ANK2_core':(143,208),'tail_275_305':(275,305)}

def refs(group):
 d=DELETED[group];r=np.arange(1,306)
 return r if d is None else r[(r<d[0])|(r>d[1])]

def idx(group,a,b):
 r=refs(group);return np.flatnonzero((r>=a)&(r<=b))

def pdb_data(path,expected):
 xyz=[];b=[];seq=[];ids=[];chains=set()
 for line in Path(path).read_text(encoding='ascii').splitlines():
  if line.startswith('ATOM  ') and line[12:16].strip()=='CA' and line[16] in [' ','A']:
   assert line[26]==' ','Insertion code is not expected in AF2 monomer output'
   seq.append(AA[line[17:20]]);ids.append(int(line[22:26]));chains.add(line[21]);xyz.append([float(line[30:38]),float(line[38:46]),float(line[46:54])]);b.append(float(line[60:66]))
 assert ''.join(seq)==expected,('PDB sequence mismatch',str(path))
 assert ids==list(range(1,len(expected)+1)) and len(chains)==1,('Residue numbering/chain mismatch',str(path))
 xyz=np.asarray(xyz);b=np.asarray(b);assert np.isfinite(xyz).all() and np.isfinite(b).all()
 return xyz,b

def fit(moving,target):
 assert moving.shape==target.shape and moving.shape[1]==3 and len(moving)>=3
 x=moving-moving.mean(0);y=target-target.mean(0)
 u,s,vt=np.linalg.svd(x.T@y);fix=np.eye(3);fix[-1,-1]=np.linalg.det(u@vt);r=u@fix@vt;t=target.mean(0)-moving.mean(0)@r
 return r,t

def rmsd(a,b):return float(np.sqrt(np.mean(np.sum((a-b)**2,axis=1))))

def core(m):return idx(m['group'],143,208)

def paired(a,b):
 """Align b on a using the shared ANK1-ANK2 core (aa 143-208), then report RMSDs on shared reference positions."""
 r,t=fit(b['xyz'][core(b)],a['xyz'][core(a)]);bx=b['xyz']@r+t
 ra,rb=refs(a['group']),refs(b['group']);shared=np.intersect1d(ra,rb)
 ia=np.searchsorted(ra,shared);ib=np.searchsorted(rb,shared)
 row=dict(a=a['id'],b=b['id'],group_a=a['group'],group_b=b['group'],model_a=a['model'],seed_a=a['seed'],model_b=b['model'],seed_b=b['seed'],
          core_rmsd_A=rmsd(a['xyz'][core(a)],bx[core(b)]),shared_positions=int(len(shared)),shared_rmsd_after_core_fit_A=rmsd(a['xyz'][ia],bx[ib]))
 for nm,(x0,x1) in list(REPEATS.items())+[('tail_275_305',(275,305))]:
  s=shared[(shared>=x0)&(shared<=x1)]
  row[f'{nm}_rmsd_after_core_fit_A']=rmsd(a['xyz'][np.searchsorted(ra,s)],bx[np.searchsorted(rb,s)]) if len(s)==x1-x0+1 else None
 return row

def slot_rows(m,inc):
 """For a 272-aa product: the single remaining ANK3/ANK4 repeat (33 Ca) after core fit, compared with the inclusion
 ANK3 slot (aa 209-241, directly after ANK2) and with the inclusion position of the same repeat. Descriptive."""
 if m['group'] not in ('skip_E8_matched','skip_E9_matched'):return None
 rem=REPEATS['ANK4'] if m['group']=='skip_E8_matched' else REPEATS['ANK3']
 r,t=fit(m['xyz'][core(m)],inc['xyz'][core(inc)]);mx=m['xyz']@r+t
 x=mx[idx(m['group'],*rem)]
 return dict(id=m['id'],group=m['group'],model=m['model'],seed=m['seed'],remaining_repeat='ANK4' if rem==REPEATS['ANK4'] else 'ANK3',reference=inc['id'],
             rmsd_to_inclusion_ANK3_slot_A=rmsd(x,inc['xyz'][idx('inclusion',*REPEATS['ANK3'])]),
             rmsd_to_inclusion_same_repeat_A=rmsd(x,inc['xyz'][idx('inclusion',*rem)]))

def region_rows(m):
 rows=[]
 for reg,(a,b) in REGIONS.items():
  ids=idx(m['group'],a,b)
  if len(ids)==0:continue
  x=m['plddt'][ids];pa=m['pae'][np.ix_(ids,ids)];n=len(ids)
  rows.append(dict(id=m['id'],group=m['group'],model=m['model'],seed=m['seed'],region=reg,n=n,plddt_mean=float(x.mean()),plddt_median=float(np.median(x)),
                   fraction_plddt_ge70=float((x>=70).mean()),within_region_pae_offdiag_mean=float(pa[~np.eye(n,dtype=bool)].mean()) if n>1 else None,ptm=m['ptm']))
 return rows

def cross_pae(m,r1,r2):
 i,j=idx(m['group'],*r1),idx(m['group'],*r2)
 if not len(i) or not len(j):return None
 return float(np.r_[m['pae'][np.ix_(i,j)].ravel(),m['pae'][np.ix_(j,i)].ravel()].mean())

def medoid(ms,pp):
 means={m['id']:np.mean([p['core_rmsd_A'] for p in pp if m['id'] in (p['a'],p['b'])]) for m in ms}
 return min(ms,key=lambda m:(means[m['id']],m['model'],m['seed']))


def colabfold_command(input_path, outdir, seed, model_data, executable="colabfold_batch"):
 """Identical prediction arguments to v0.1.x (only the input A3M differs)."""
 return [str(executable),str(input_path),str(outdir),'--model-type','alphafold2_ptm','--data',str(model_data),
         '--num-models','5','--model-order','1,2,3,4,5','--random-seed',str(seed),'--num-seeds','1','--num-recycle','6',
         '--recycle-early-stop-tolerance','0','--max-msa','256:512','--num-relax','0','--rank','plddt','--stop-at-score','100','--sort-queries-by','none']

def project_sequence(seq,keep):
 # insertions are attached to the following retained column; insertions attached to deleted columns are dropped (v0.1.x rule)
 col=0;pending='';out=[]
 for c in seq:
  if c.islower() or c=='.':pending+=c;continue
  if col>=len(keep):raise ValueError('Too many aligned columns')
  if keep[col]:out.extend([pending,c])
  pending='';col+=1
 if col!=len(keep):raise ValueError('Too few aligned columns')
 if keep[-1]:out.append(pending)
 return ''.join(out)
