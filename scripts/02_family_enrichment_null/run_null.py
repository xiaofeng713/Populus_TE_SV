"""Checkpointed matched shifts. Seeds are deterministic per class/assembly/chromosome."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys,csv,json,time,zlib,gc
from pathlib import Path
import numpy as np
import pandas as pd
from prepare_family import ROOT,OUT,CACHE,QA,LOG,V3,read,write,dump,events,unitmeta,CLASSES
from null_core import aggregate
ROUNDS=10000;SEED=20261109

def sample():
 d=events();d['unit_id']=d.content_assembly.map(unitmeta().set_index('annotation_dir').unit_id)
 prior=read(V3/'data/content_sample.tsv');prior=prior[['record_id','sampling_weight','stratum_N','stratum_n']]
 chosen=d.merge(prior,on='record_id',how='inner',validate='one_to_one')
 r=d[d.candidate_class=='no_qualifying_element'].copy();r['length_bin']=np.searchsorted([1000,10000],pd.to_numeric(r.seq_len),side='right')
 ss=list(r.groupby(['sv_analysis_type','content_assembly','content_chrom','length_bin'],sort=True));n=min(5000,len(r));sizes=np.array([len(x) for k,x in ss]);caps=sizes-1;ex=(n-len(ss))*caps/caps.sum();alloc=1+np.floor(ex).astype(int)
 for j in np.argsort(-(ex-np.floor(ex)))[:n-int(alloc.sum())]:alloc[j]+=1
 rng=np.random.default_rng(SEED+4);parts=[chosen]
 for (k,x),nn in zip(ss,alloc):
  ix=rng.choice(x.index.to_numpy(),int(nn),replace=False);y=r.loc[ix].copy();y['sampling_weight']=len(x)/nn;y['stratum_N']=len(x);y['stratum_n']=nn;parts.append(y)
 s=pd.concat(parts,ignore_index=True)
 bits={}
 with open('A:/Populus_TE/09_Analysis_Results/TE_SV_DS/02_Source_Data/record_carriers.tsv') as f:
  for line in f:
   rid,b=line.strip().split('\t');bits[rid]=sum((1<<i) for i,c in enumerate(b) if c=='1')
 s['carrier_mask']=[bits[x] for x in s.record_id];write(OUT/'matched_sample.tsv',s)
 rows=[]
 for c,x in s.groupby('candidate_class'):
  N=int((d.candidate_class==c).sum());W=x.sampling_weight.sum()
  if len(x)>5000 or abs(N-W)>1e-6:raise ValueError((c,'sampling failed',len(x),N,W))
  rows.append({'class':c,'sample_n':len(x),'population_n':N,'weight_sum':W})
 dump(QA/'sample_validation.json',rows);print(rows,flush=True)

def run(rounds=ROUNDS,pilot=False):
 m=read(OUT/'model_metadata.tsv');F=len(m);selection=json.loads((OUT/'selection.json').read_text())
 reps=selection['repeatability_models'];K=len(reps)
 if len(selection['top40'])!=40 or K!=16:raise RuntimeError('Selection gate not passed')
 lookup=m.set_index('model_id').family_index.to_dict();selected=np.full(F+1,-1,dtype='i4')
 for j,x in enumerate(reps):selected[lookup[x]]=j
 s=read(OUT/'matched_sample.tsv');t0=time.time();base=CACHE/('pilot16' if pilot else 'null_counts16');base.mkdir(exist_ok=True)
 for cls in CLASSES:
  folder=base/cls;folder.mkdir(exist_ok=True)
  for unit,r in s[s.candidate_class==cls].groupby('unit_id',sort=True):
   dst=folder/(unit+'.npz')
   if dst.exists():print('RESUME NULL',cls,unit,flush=True);continue
   z=np.load(CACHE/(unit+'.npz'));meta=json.loads((CACHE/(unit+'.done.json')).read_text());lengths=meta['chrom_lengths']
   counts=np.zeros((rounds,F+1));units=np.zeros((rounds,26,K+1));obs=np.zeros((1,F+1));obsunits=np.zeros((1,26,K+1));size=0
   for ch,x in r.groupby('content_chrom',sort=True):
    st=z[ch+'_start'];en=z[ch+'_end'];fa=z[ch+'_family'];L=int(lengths[ch])
    a=x.content_start0.to_numpy(dtype='i8');b=x.content_end0.to_numpy(dtype='i8');w=x.sampling_weight.to_numpy(dtype='f8');bits=x.carrier_mask.to_numpy(dtype='i8')
    if np.any(a<0)|np.any(b>L)|np.any(b<a):raise ValueError('Invalid window')
    aggregate(st,en,fa,a[None,:],b[None,:],w,bits,selected,obs,obsunits)
    lo=np.maximum(-1000000,-a);hi=np.minimum(1000000,L-b)
    rng=np.random.default_rng(SEED+zlib.crc32((cls+'|'+unit+'|'+ch).encode()))
    for off in range(0,rounds,100):
     nr=min(100,rounds-off);delta=rng.integers(lo,hi+1,size=(nr,len(a)));aa=a+delta;bb=b+delta
     aggregate(st,en,fa,aa,bb,w,bits,selected,counts[off:off+nr],units[off:off+nr])
    size+=len(x)
   z.close()
   np.savez_compressed(dst,counts=counts,unit_counts=units,obs=obs,obs_units=obsunits,n_sample=size,rounds=rounds)
   print('NULL',cls,unit,'n',size,'rounds',rounds,'elapsed',round(time.time()-t0),flush=True)
   del counts,units,obs,obsunits;gc.collect()
   if pilot:dump(QA/'null_benchmark.json',{'rounds':rounds,'sample_n':size,'seconds':time.time()-t0,'first_stratum':cls+'|'+unit});return
 dump(QA/'null_runtime.json',{'rounds':rounds,'seconds':time.time()-t0,'status':'all_classes_done'})

if __name__=='__main__':
 if sys.argv[1]=='sample':sample()
 elif sys.argv[1]=='pilot':run(20,True)
 else:run()
