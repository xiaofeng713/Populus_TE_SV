import numpy as np
from numba import njit

@njit(cache=True)
def aggregate(st,en,fam,starts,ends,weight,bits,selected,bg,unit):
 for r in range(starts.shape[0]):
  for j in range(starts.shape[1]):
   s=starts[r,j];e=ends[r,j];i=np.searchsorted(en,s,side='right');den=0.
   while i<len(st) and st[i]<e:
    bp=min(e,en[i])-max(s,st[i]);f=fam[i] if fam[i]>=0 else bg.shape[1]-1
    value=bp*weight[j];bg[r,f]+=value;den+=value
    z=selected[f]
    if z>=0:
     for k in range(26):
      if bits[j] & (1<<k):unit[r,k,z]+=value
    i+=1
   for k in range(26):
    if bits[j] & (1<<k):unit[r,k,unit.shape[2]-1]+=den

def tail_stats(obs,null):
 valid=np.isfinite(null);v=null[valid]
 if not np.isfinite(obs) or len(v)==0:
  return dict(obs_share=obs,exp_share=np.nan,log2_ratio=np.nan,null_ref_lo=np.nan,null_ref_hi=np.nan,null_mean=np.nan,outside='NA',p=np.nan,p_enrichment=np.nan,p_depletion=np.nan,p_at_floor=False,reason='no_evaluable_denominator')
 mean=float(v.mean());lo,hi=np.quantile(v,[.025,.975]);p_lo=(1+int((v<=obs).sum()))/(len(v)+1);p_hi=(1+int((v>=obs).sum()))/(len(v)+1)
 return dict(obs_share=obs,exp_share=mean,log2_ratio=np.log2(obs/mean) if obs>0 and mean>0 else np.nan,null_ref_lo=lo,null_ref_hi=hi,null_mean=mean,outside='below' if obs<lo else 'above' if obs>hi else 'inside',p=min(1.,2*min(p_lo,p_hi)),p_enrichment=p_hi,p_depletion=p_lo,p_at_floor=(min(p_lo,p_hi)==1/(len(v)+1)),reason='zero_expected' if mean==0 else 'zero_observed' if obs==0 else '')

def consistency_direction(stats):
 if not np.isfinite(stats['obs_share']) or not np.isfinite(stats['exp_share']) or stats['exp_share']<=0:
  return 'undetermined'
 return stats['outside'] if stats['outside'] in ('above','below') else 'undetermined'
