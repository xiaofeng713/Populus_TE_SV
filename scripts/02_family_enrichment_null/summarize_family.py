"""Census summaries and preregistered selection; no association-based selection."""
import csv,json,collections,sys,gc
import numpy as np
import pandas as pd
from prepare_family import ROOT,OUT,CACHE,QA,LOG,read,write,dump,models,events,unitmeta

def main():
 m=read(OUT/'model_metadata.tsv');u=unitmeta();F=len(m)
 stamps=[CACHE/(x+'.done.json') for x in u.unit_id]
 if not all(p.exists() for p in stamps):raise RuntimeError('Not all 27 assembly decompositions finished')
 cv=np.array([np.load(CACHE/(x+'.coverage.npz'))['covered_bp'] for x in u.unit_id]);nc=np.array([np.load(CACHE/(x+'.coverage.npz'))['n_elements'] for x in u.unit_id])
 breadth=(cv>0).sum(axis=0); bg=[]
 for i,unit in enumerate(u.unit_id):
  stamp=json.loads(stamps[i].read_text());L=sum(stamp['chrom_lengths'].values())
  z=np.load(CACHE/(unit+'.npz'));den=sum(int((z[k.replace('_start','_end')]-z[k]).sum()) for k in z.files if k.endswith('_start'));z.close()
  for f,r in enumerate(m.itertuples()):
   multi=';' in r.component_ids
   bg.append(dict(model_id=r.model_id,unit_id=unit,evaluable_bp=L,covered_bp=int(cv[i,f]),mean_bp_per_Mb=round(cv[i,f]/L*1e6,6),n_elements=None if multi else int(nc[i,f]),candidate_annotation_count=int(nc[i,f]),breadth=int(breadth[f]),expected_share=cv[i,f]/den if den else np.nan,stratum='participating_chromosomes_no_alignment_or_N_mask',reason='component_pair_copy_count_unresolved' if multi else '',expected_share_basis='whole_chromosome_TE_support_not_conditional_shift_expectation'))
 write(OUT/'family_background.tsv',pd.DataFrame(bg));del bg;gc.collect()
 count=np.zeros(F,dtype='i8');bp=np.zeros(F,dtype='i8');sumamb=sumte=groupamb=0;N=0;bad=0
 with open(OUT/'event_family_long.tsv','w',encoding='utf8',newline='') as out:
  w=None
  for unit in u.unit_id:
   with open(CACHE/(unit+'.long.tsv'),encoding='utf8') as h:
    rd=csv.DictReader(h,delimiter='\t')
    if w is None:w=csv.DictWriter(out,rd.fieldnames,delimiter='\t');w.writeheader()
    for r in rd:
     w.writerow(r);f=int(r['family_index'])
     if f>=0:count[f]+=1;bp[f]+=int(r['support_bp'])
 with open(OUT/'record_reconciliation.tsv','w',encoding='utf8',newline='') as out:
  w=None
  for unit in u.unit_id:
   with open(CACHE/(unit+'.reconcile.tsv'),encoding='utf8') as h:
    rd=csv.DictReader(h,delimiter='\t')
    if w is None:w=csv.DictWriter(out,rd.fieldnames,delimiter='\t');w.writeheader()
    for r in rd:
     w.writerow(r);N+=1;sumamb+=int(r['family_ambiguous_bp']);sumte+=int(r['te_supported_bp']);groupamb+=int(r['group_ambiguous_bp']);bad+=r['status']!='OK'
 if N!=537203 or bad or int(bp.sum())+sumamb!=sumte:raise ValueError(('reconciliation',N,bad))
 result=m.copy();result['n_records']=count;result['support_bp']=bp;result['breadth']=breadth
 result['show_in_main']=result.display_group!='Caulimovirus'
 result=result.sort_values(['support_bp','n_records','model_id'],ascending=[False,False,True]).reset_index(drop=True)
 result['rank_bp']=np.arange(1,F+1);result['share_bp']=result.support_bp/sumte;result['share_records']=result.n_records/N;result['cum_share_bp']=result.support_bp.cumsum()/sumte
 rank=result.set_index('model_id').rank_bp.to_dict(); ev=events();eid=dict(zip(ev.record_id,np.arange(len(ev)))); earliest=np.full(len(ev),F+1,dtype='i4')
 # Cumulative record UNION, not sum of family-level record counts.
 with open(OUT/'event_family_long.tsv',encoding='utf8') as h:
  for r in csv.DictReader(h,delimiter='\t'):
   if r['family_status']=='resolved':
    j=eid[r['record_id']];earliest[j]=min(earliest[j],rank[r['model_id']])
 hist=np.bincount(earliest,minlength=F+2);result['cum_share_records']=np.cumsum(hist)[1:F+1]/N
 write(OUT/'contribution.tsv',result)
 eligible=result[(result.breadth>=10)&result.show_in_main&(result.support_bp>0)];top=eligible.head(40)
 main=set(top.model_id)
 grouped=top[~top.display_group.isin(['Unclassified','Caulimovirus'])].groupby('display_group').agg(n=('model_id','size'),bp=('support_bp','sum')).reset_index()
 groups=grouped[grouped.n>=2].sort_values(['bp','display_group'],ascending=[False,True]).head(4).display_group.tolist()
 eight=[]
 for g in groups:eight.extend(top[top.display_group==g].head(2).model_id)
 filters=result[['model_id','n_records','support_bp','breadth']].copy();filters['pass_support']=filters.support_bp>0;filters['pass_breadth']=filters.breadth>=10
 filters['in_main_matrix']=filters.model_id.isin(main);filters['in_repeatability']=filters.model_id.isin(eight)
 filters['reason']=np.where(filters.in_main_matrix,'',np.where(result.display_group=='Caulimovirus','excluded_from_main_by_design',np.where(~filters.pass_breadth,'breadth_below_10','below_top40_or_zero_support')))
 write(OUT/'model_filter.tsv',filters)
 dump(OUT/'selection.json',{'top40':top.model_id.tolist(),'repeatability8':eight,'selected_groups':groups,'eligible_n':len(eligible),'group_candidates':grouped.to_dict('records'),'rule':'breadth>=10 before ranking; bp desc, n_records desc, model_id asc; 4 classified display groups with >=2 top40 members'})
 # Non-additive record unions by display superfamily, computed explicitly.
 sfsets=collections.defaultdict(set);lookup=result.set_index('model_id').display_group.to_dict()
 with open(OUT/'event_family_long.tsv',encoding='utf8') as h:
  for r in csv.DictReader(h,delimiter='\t'):
   if r['family_status']=='resolved':sfsets[lookup[r['model_id']]].add(eid[r['record_id']])
 sf=[]
 for g,x in result.groupby('display_group'):
  sf.append({'superfamily':g,'n_models':len(x),'support_bp':int(x.support_bp.sum()),'share_bp':x.support_bp.sum()/sumte,'n_records_union':len(sfsets[g])})
 write(OUT/'contribution_by_superfamily.tsv',pd.DataFrame(sf))
 summary={'records':N,'sum_family_bp':int(bp.sum()),'family_ambiguous_bp':sumamb,'group_ambiguous_bp':groupamb,'TE_supported_bp':sumte,'family_ambiguous_fraction':sumamb/sumte,'mismatches':bad,'models':F,'units':len(u),'top40_n':len(top),'repeatability8_n':len(eight),'groups':groups}
 dump(QA/'census_validation.json',summary);print(json.dumps(summary,ensure_ascii=False),flush=True)
 if sumamb/sumte>.10:raise RuntimeError('Family ambiguity exceeds 10%; stop for user review')
 if len(top)!=40 or len(eight)!=8:raise RuntimeError('Predefined selection cannot be met; do not pad or relax')

if __name__=='__main__':main()
