"""Assemble exact empirical null summaries and the 27-unit catalogue view."""
import csv,json,collections,gc
import numpy as np
import pandas as pd
from prepare_family import ROOT,OUT,CACHE,QA,LOG,read,write,dump,CLASSES,unitmeta
from null_core import tail_stats,consistency_direction

def bh_fixed(p):
 a=np.array([x if np.isfinite(x) else 1. for x in p]);order=np.argsort(a);q=np.empty(len(a));q[order]=np.minimum(1,np.minimum.accumulate((a[order]*len(a)/np.arange(1,len(a)+1))[::-1])[::-1]);return [float(v) if np.isfinite(x) else np.nan for x,v in zip(p,q)]

def main():
 m=read(OUT/'model_metadata.tsv');F=len(m);sel=json.loads((OUT/'selection.json').read_text());top=set(sel['top40']);eight=sel['repeatability_models'];K=len(eight);idx=m.set_index('model_id').family_index.to_dict()
 sample=read(OUT/'matched_sample.tsv');units=unitmeta();name_to_unit={u[5:]:u for u in units.unit_id if u.startswith('SP19_')}
 for u in units.unit_id:
  if u.startswith('HR9_'):
   p=u.split('_');name_to_unit[p[1]+p[2]]=u
 with open('A:/Populus_TE/04_SV/PlasH1/out/08_vcf/All.SV.vg.vcf') as f:
  for line in f:
   if line.startswith('#CHROM'):query_names=line.strip().split('\t')[9:];break
 bits={}
 with open('A:/Populus_TE/09_Analysis_Results/TE_SV_DS/02_Source_Data/record_carriers.tsv') as f:
  for line in f:
   rid,b=line.strip().split('\t');bits[rid]=sum(1<<i for i,c in enumerate(b) if c=='1')
 census=collections.Counter();percount=collections.Counter();perbp=collections.Counter()
 with open(OUT/'event_family_long.tsv',encoding='utf8') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   if r['family_status']!='resolved':continue
   key=(r['model_id'],r['structure_class']);census[(key,'n')]+=1;census[(key,'bp')]+=int(r['support_bp'])
   if r['model_id'] in eight and r['structure_class'] in CLASSES[:4]:
    mask=bits[r['record_id']]
    for i,name in enumerate(query_names):
     if mask&(1<<i):percount[key+(name,)]+=1;perbp[key+(name,)]+=int(r['support_bp'])
 del bits;gc.collect()
 rows=[];ur=[];total=np.lib.format.open_memmap(CACHE/'pooled_null.npy',mode='w+',dtype='f8',shape=(10000,F+1));total[:]=0;totalobs=np.zeros(F+1)
 for cls in CLASSES:
  count=np.lib.format.open_memmap(CACHE/(cls+'.null.npy'),mode='w+',dtype='f8',shape=(10000,F+1));count[:]=0;uc=np.zeros((10000,26,K+1));obs=np.zeros(F+1);uo=np.zeros((26,K+1))
  parts=list((CACHE/'null_counts16'/cls).glob('*.npz'));expected=set(sample[sample.candidate_class==cls].unit_id)
  if {p.stem for p in parts}!=expected:raise ValueError((cls,'unfinished null'))
  for p in parts:
   z=np.load(p);arr=z['counts'];count+=arr;uc+=z['unit_counts'];obs+=z['obs'][0];uo+=z['obs_units'][0];z.close();del arr;gc.collect()
  count.flush();total+=count;totalobs+=obs
  den=np.sum(count,axis=1);od=obs.sum()
  for start in range(0,F,128):
   stop=min(F,start+128);shares=np.asarray(count[:,start:stop])/den[:,None]
   for j in range(start,stop):
    r=m.iloc[j];stats=tail_stats(obs[j]/od if od else np.nan,shares[:,j-start]);n=census[((r.model_id,cls),'n')];bp=census[((r.model_id,cls),'bp')]
    in_test=r.model_id in top and cls in CLASSES[:4];excluded='' if in_test else 'fifth_class_not_in_test' if cls==CLASSES[4] else 'not_in_top40'
    if stats['reason']=='zero_expected':stats['p']=np.nan
    rows.append(dict(model_id=r.model_id,display_name=r.display_name,superfamily=r.superfamily,display_group=r.display_group,structure_class=cls,**stats,q=np.nan,n_records=n,support_bp=bp,excluded_reason=excluded,rounds=10000,sample_n=int((sample.candidate_class==cls).sum()),evidence_level='matched_local_position_null'))
  if cls in CLASSES[:4]:
   for j,mid in enumerate(eight):
    r=m.iloc[idx[mid]]
    for unit in units.unit_id:
     name=next((n for n,v in name_to_unit.items() if v==unit),None)
     if name not in query_names:
      ur.append(dict(model_id=mid,display_name=r.display_name,superfamily=r.superfamily,display_group=r.display_group,unit_id=unit,structure_class=cls,evaluable=0,reason='reference_has_no_self_comparison'));continue
     k=query_names.index(name);ud=uc[:,k,K]
     if uo[k,K]<=0 or np.any(ud<=0):
      ur.append(dict(model_id=mid,display_name=r.display_name,superfamily=r.superfamily,display_group=r.display_group,unit_id=unit,structure_class=cls,evaluable=0,reason='no_evaluable_sample_denominator'));continue
     stats=tail_stats(uo[k,j]/uo[k,K],uc[:,k,j]/ud)
     if stats['reason']=='zero_expected':
      ur.append(dict(model_id=mid,display_name=r.display_name,superfamily=r.superfamily,display_group=r.display_group,unit_id=unit,structure_class=cls,evaluable=0,reason='zero_expected_family_share'));continue
     ur.append(dict(model_id=mid,display_name=r.display_name,superfamily=r.superfamily,display_group=r.display_group,unit_id=unit,structure_class=cls,evaluable=1,n_records=percount[(mid,cls,name)],support_bp=perbp[(mid,cls,name)],**stats,evidence_level='GT_carrier_catalogue_stratum_not_independent_locus_replication'))
  del count,uc;gc.collect();print('SUMMARIZED',cls,flush=True)
 total.flush();a=pd.DataFrame(rows);ix=a.index[a.model_id.isin(top)&a.structure_class.isin(CLASSES[:4])]
 if len(ix)!=160:raise ValueError('BH family !=160')
 a.loc[ix,'q']=bh_fixed(a.loc[ix,'p'].to_numpy());write(OUT/'association.tsv',a)
 den=np.sum(total,axis=1);od=totalobs.sum();allrows=[]
 for j,r in enumerate(m.itertuples()):
  stats=tail_stats(totalobs[j]/od,total[:,j]/den)
  allrows.append(dict(model_id=r.model_id,display_name=r.display_name,superfamily=r.superfamily,display_group=r.display_group,**stats,rounds=10000,q=np.nan))
 alltab=pd.DataFrame(allrows);write(OUT/'association_all.tsv',alltab)
 unit=pd.DataFrame(ur);write(OUT/'per_unit_association.tsv',unit)
 consistency=[]
 for (mid,cls),x in unit.groupby(['model_id','structure_class']):
  overall=a[(a.model_id==mid)&(a.structure_class==cls)].iloc[0];direction=consistency_direction(overall);v=x[x.evaluable==1]
  same=int((v.outside==direction).sum()) if direction!='undetermined' else None
  consistency.append(dict(model_id=mid,structure_class=cls,n_eval_units=len(v),n_same_side=same,direction=direction,consistency_fraction=same/len(v) if same is not None and len(v) else np.nan,reason='overall_direction_not_resolved' if direction=='undetermined' else ''))
 write(OUT/'unit_consistency.tsv',pd.DataFrame(consistency))
 print('ASSOCIATION',len(a),'PER_UNIT',len(unit),flush=True)

if __name__=='__main__':main()
