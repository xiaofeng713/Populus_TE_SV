"""Add explicit missing-length/ambiguous-bp fields without changing statistics."""
import csv,os
from prepare_family import OUT,read

def main():
 meta=read(OUT/'model_metadata.tsv').set_index('model_id');reasons=meta.model_length_reason.to_dict()
 rec=read(OUT/'record_reconciliation.tsv');amb=dict(zip(rec.record_id,rec.family_ambiguous_bp))
 src=OUT/'event_family_long.tsv';tmp=OUT/'event_family_long.schema.tmp'
 with src.open(encoding='utf8',newline='') as f,tmp.open('w',encoding='utf8',newline='') as o:
  rd=csv.DictReader(f,delimiter='\t');fields=list(rd.fieldnames)
  for c in ['model_length_reason','family_ambiguous_bp']:
   if c not in fields:fields.append(c)
  w=csv.DictWriter(o,fields,delimiter='\t');w.writeheader()
  for r in rd:
   r['model_length_reason']=reasons.get(r['model_id'],'family_identity_ambiguous') or 'none'
   r['family_ambiguous_bp']=amb[r['record_id']] if r['family_status']=='family_ambiguous' else 0
   for c in ['element_bp','model_consensus_bp','candidate_copy_bp']:
    if r[c] not in ('NA',''):r[c]=str(int(float(r[c])))
   if not r['length_reason']:r['length_reason']='none'
   w.writerow(r)
 os.replace(tmp,src)
 for name in ['family_background.tsv','per_unit_association.tsv']:
  d=read(OUT/name)
  for c in ['evaluable_bp','covered_bp','n_elements','candidate_annotation_count','breadth','n_records','support_bp']:
   if c in d:
    import pandas as pd
    d[c]=pd.to_numeric(d[c],errors='coerce').astype('Int64')
  d.to_csv(OUT/name,sep='\t',index=False,na_rep='NA')
 print('Schema normalized; statistical values unchanged')

if __name__=='__main__':main()
