"""Family decomposition using fixed Fig.3 intervals and group decisions."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys,csv,json,collections,itertools,gc,hashlib,time
from pathlib import Path
import numpy as np
import pandas as pd
from family_core import partition,merged,union_overlap,rank_eligible

ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'data';CACHE=ROOT/'cache';QA=ROOT/'qa';LOG=ROOT/'logs'
for p in (OUT,CACHE,QA,LOG):p.mkdir(parents=True,exist_ok=True)
V3=Path('A:/Populus_TE/09_Analysis_Results/TE_SV_DS/Codex_v003')
BASE=Path('A:/Populus_TE/09_Analysis_Results/Part1_Candidate_Gallery/source_data')
ANN=Path('A:/Populus_TE/03_TE/Annotations')
sys.path.insert(0,str(V3/'code/vendor_v002'));import te_lib
GROUPS=te_lib.GROUPS+['ambiguous']
CLASSES=['single_element_boundary','partial_element','multi_element_segment','te_within_larger_event','no_qualifying_element']

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for x in iter(lambda:f.read(8<<20),b''):h.update(x)
 return h.hexdigest().upper()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf8')
def read(p):return pd.read_csv(p,sep='\t',keep_default_na=False,low_memory=False)
def write(p,d):d.to_csv(p,sep='\t',index=False,na_rep='NA',encoding='utf8')
def unitmeta():
 d=read(BASE/'01_tip_metadata.tsv');d=d[d.analysis_role=='INGROUP'].copy()
 d['annotation_dir']=[u if u.startswith('HR9_') else 'Palb' if u=='SP19_Palb' else 'superpangenome19__'+u[5:] for u in d.unit_id]
 return d
def models():
 f=read(BASE/'family_model_names.tsv');f=f[(f.library_namespace=='Populus')&~f.raw_classification.isin(['rRNA','tRNA','snRNA'])]
 old=read(BASE/'05_06_07_model_name_mapping.tsv').set_index('model_id').category.to_dict()
 lengths={};name=None;n=0
 with open('A:/Populus_TE/03_TE/Library/panTE_candidate_v1.fa') as h:
  for l in h:
   if l.startswith('>'):
    if name:lengths[name]=n
    name=l[1:].split()[0].split('#')[0];n=0
   else:n+=len(l.strip())
  if name:lengths[name]=n
 rows=[]
 for mid,g in f.groupby('family_model_id',sort=True):
  sfs=sorted(set(g.standard_superfamily));display=sorted(set(g.display_name))
  if len(sfs)!=1 or len(display)!=1:raise ValueError(('inconsistent model metadata',mid,sfs))
  ids=sorted(set(g.component_id));ll=[lengths.get(c) for c in ids]
  rows.append(dict(model_id=mid,display_name=display[0],superfamily=sfs[0],display_group=old.get(mid,'Caulimovirus' if sfs[0]=='Caulimovirus' else 'Unclassified'),component_ids=';'.join(ids),model_component_bp=';'.join(str(x) if x is not None else 'NA' for x in ll),model_consensus_bp=ll[0] if len(ll)==1 else None,model_length_reason='' if len(ll)==1 and ll[0] else 'multi_component_or_missing_length'))
 d=pd.DataFrame(rows);d['family_index']=np.arange(len(d));write(OUT/'model_metadata.tsv',d)
 aliases={r.component_id:r.family_model_id for r in f.itertuples()}
 for r in d.itertuples():aliases.setdefault(r.model_id,r.model_id)
 dump(CACHE/'aliases.json',aliases);write(OUT/'unit_metadata.tsv',unitmeta())
 print('MODELS',len(d),'UNITS',len(unitmeta()),flush=True)

def events():
 cols=['record_id','content_assembly','content_chrom','content_start0','content_end0','candidate_class','seq_len','n_carriers','n_determinable','sequence_side','resolution_status','sv_analysis_type','te_assigned_bp']+['bp_'+g for g in GROUPS]
 d=pd.read_csv(V3/'data/events_for_plotting.tsv',sep='\t',usecols=cols,keep_default_na=False,low_memory=False)
 return d[(d.resolution_status=='resolved')&(d.sv_analysis_type!='INV')].copy()

def decompose():
 meta=read(OUT/'model_metadata.tsv'); mids=meta.model_id.tolist();mi=dict(zip(mids,range(len(mids))))
 aliases=json.loads((CACHE/'aliases.json').read_text());ev=events();umat=unitmeta();totals=[];t0=time.time()
 for ur in umat.itertuples():
  unit=ur.unit_id;ad=ur.annotation_dir;folder=ANN/ad
  op=next(folder.glob('*.out'));mp=next(folder.glob('*sequence-map.json'))
  stamp=CACHE/(unit+'.done.json')
  if stamp.exists():print('RESUME',unit,flush=True);continue
  import re
  sm={}
  for x in json.loads(mp.read_text(encoding='utf8')):
   match=re.search('Chr[0-9]+$',x['original_id'])
   if match:sm[x['normalized_id']]=(match[0],int(x['length']))
  my=ev[ev.content_assembly==ad];groupcols={g:my.columns.get_loc('bp_'+g) for g in GROUPS};cov=np.zeros(len(meta),dtype='i8');nels=np.zeros(len(meta),dtype='i8');arrays={};sets=[];setidx={};excluded=0;unknown=collections.Counter();unreconciled=0
  lf=CACHE/(unit+'.long.tsv');rf=CACHE/(unit+'.reconcile.tsv')
  header=['record_id','unit_id','sequence_side','model_id','display_name','superfamily','component_ids','family_status','structure_class','support_bp','te_span_bp','element_bp','model_consensus_bp','candidate_copy_bp','length_reason','chrom','start0','end0','n_carriers','weight','family_index']
  rec_header=['record_id','te_supported_bp','sum_family_bp','family_ambiguous_bp','group_ambiguous_bp','within_group_family_ambiguous_bp','delta_bp','group_mismatch_bp','status','note']
  with lf.open('w',newline='',encoding='utf8') as lo,rf.open('w',newline='',encoding='utf8') as ro:
   lw=csv.writer(lo,delimiter='\t');rw=csv.writer(ro,delimiter='\t');lw.writerow(header);rw.writerow(rec_header)
   seen=set()
   for seq,iterator in itertools.groupby(te_lib.parse_out(op),key=lambda r:r['seq']):
    fr=list(iterator)
    if seq not in sm:continue
    if seq in seen:raise ValueError('Noncontiguous chromosome in .out')
    seen.add(seq);ch,L=sm[seq];selected=my[my.content_chrom==ch]
    raw=collections.defaultdict(list);keyed=collections.defaultdict(list);items=[]
    for r in fr:
     if r['group'] is None:excluded+=1;continue
     mid=aliases.get(r['model']);fid=mi.get(mid,-1)
     if fid<0:unknown[r['model']]+=1
     items.append((r['start0'],r['end0'],r['score'],r['group'],fid,r['model']))
     raw[fid].append((r['start0'],r['end0']));keyed[(seq,r['model'],r['strand'])].append(r)
    seg=partition(items);compids=[]
    for a,b,g,f,cs in seg:
     if cs not in setidx:setidx[cs]=len(sets);sets.append(cs)
     compids.append(setidx[cs])
     if f>=0:cov[f]+=b-a
    st=np.array([x[0] for x in seg],dtype='i8');en=np.array([x[1] for x in seg],dtype='i8');fi=np.array([x[3] for x in seg],dtype='i4');gi=np.array([GROUPS.index(x[2]) for x in seg],dtype='i1');ci=np.array(compids,dtype='i4')
    arrays[ch+'_start']=st;arrays[ch+'_end']=en;arrays[ch+'_family']=fi;arrays[ch+'_group']=gi
    rawidx={}
    for f,ivs in raw.items():
     z=merged(ivs);a=np.array([x[0] for x in z]);b=np.array([x[1] for x in z]);rawidx[f]=(a,b,np.r_[0,np.cumsum(b-a)])
    # Reuse the exact v002 homology-candidate reconstruction as a diagnostic,
    # not a claim that these are intact biological copies.
    els,_,=te_lib.build_from_fragments(keyed,rule='strict');cand=collections.defaultdict(list)
    for e in els:
     f=mi.get(aliases.get(e['model']),-1)
     if f>=0:nels[f]+=1;cand[f].append((e['start0'],e['end0'],e['support_bp']))
    cidx={}
    for f,z in cand.items():
     z.sort();aa=np.array([v[0] for v in z]);bb=np.array([v[1] for v in z]);cidx[f]=(aa,bb,np.maximum.accumulate(bb),np.array([v[2] for v in z]))
    for r in selected.itertuples(index=False):
     s,e=int(r.content_start0),int(r.content_end0)
     if not 0<=s<e<=L:raise ValueError((r.record_id,'invalid interval'))
     i=np.searchsorted(en,s,side='right');j=np.searchsorted(st,e,side='left')
     bpf=collections.Counter();bpg=collections.Counter();comps=collections.defaultdict(set);ambgrp=0
     for k in range(i,j):
      bp=min(int(en[k]),e)-max(int(st[k]),s);f=int(fi[k]);g=GROUPS[int(gi[k])]
      bpf[f]+=bp;bpg[g]+=bp;comps[f].update(sets[int(ci[k])])
      if g=='ambiguous':ambgrp+=bp
     mismatch=sum(abs(bpg[g]-int(r[groupcols[g]])) for g in GROUPS)
     assigned=sum(v for f,v in bpf.items() if f>=0);amb=bpf[-1];delta=assigned+amb-int(r.te_assigned_bp)
     status='OK' if delta==0 and mismatch==0 else 'MISMATCH';unreconciled+=status!='OK'
     rw.writerow([r.record_id,r.te_assigned_bp,assigned,amb,ambgrp,amb-ambgrp,delta,mismatch,status,''])
     side='ref' if r.sequence_side=='reference' else 'query'
     for f,bp in bpf.items():
      if f<0:continue
      m=meta.iloc[f];aa,bb,pm,sz=cidx[f];j1=np.searchsorted(aa,e,side='left');j0=np.searchsorted(pm,s,side='right');cc=sz[j0:j1][bb[j0:j1]>s];cb=cc[0] if len(cc)==1 else 'NA'
      reason='' if len(cc)==1 else 'multiple_or_no_candidate_copy'
      ml=m.model_consensus_bp if m.model_consensus_bp!='' else 'NA'
      lw.writerow([r.record_id,unit,side,m.model_id,m.display_name,m.superfamily,';'.join(sorted(comps[f])),'resolved',r.candidate_class,bp,union_overlap(rawidx[f],s,e),cb,ml,cb,reason,ch,s,e,r.n_carriers,1,f])
     if amb:lw.writerow([r.record_id,unit,side,'NA','NA','NA',';'.join(sorted(comps[-1])),'family_ambiguous',r.candidate_class,0,'NA','NA','NA','NA','family_identity_ambiguous',ch,s,e,r.n_carriers,1,-1])
    print('SEQ',unit,ch,'events',len(selected),'seconds',round(time.time()-t0),flush=True)
    del fr,items,keyed,els,raw,rawidx,cand,seg;gc.collect()
  evseq=set(my.content_chrom);missing=evseq-{sm[s][0] for s in seen}
  if missing or unreconciled:raise ValueError((unit,'reconciliation/missing',unreconciled,missing))
  np.savez_compressed(CACHE/(unit+'.npz'),**arrays)
  np.savez(CACHE/(unit+'.coverage.npz'),covered_bp=cov,n_elements=nels)
  dump(stamp,{'unit_id':unit,'annotation_dir':ad,'out_path':str(op),'out_sha256':sha(op),'map_sha256':sha(mp),'chrom_lengths':{v[0]:v[1] for v in sm.values()},'excluded_fragments':excluded,'unmapped_models':unknown,'records':len(my),'reconciliation_mismatches':unreconciled})
  print('UNIT DONE',unit,'records',len(my),'seconds',round(time.time()-t0),flush=True);del arrays;gc.collect()

if __name__=='__main__':
 class Tee:
  def __init__(self,a,b):self.a=a;self.b=b
  def write(self,s):self.a.write(s);self.b.write(s)
  def flush(self):self.a.flush();self.b.flush()
 with open(LOG/(sys.argv[1]+'.log'),'a',encoding='utf8') as log:
  previous=sys.stdout;sys.stdout=Tee(previous,log)
  try:globals()[sys.argv[1]]()
  finally:sys.stdout=previous
