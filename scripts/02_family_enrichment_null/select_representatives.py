import json,shutil
from prepare_family import OUT,QA,read,write,dump
from family_core import representatives

GROUPS=['Copia','Gypsy','Other LTR','TIR','LINE','SINE','Helitron','Unclassified']
def main():
 p=OUT/'selection.json';old=json.loads(p.read_text());backup=OUT/'selection_original8.json'
 if not backup.exists():shutil.copy2(p,backup)
 c=read(OUT/'contribution.tsv');reps=representatives(c.to_dict('records'),GROUPS)
 old.pop('repeatability8',None);old['repeatability_models']=reps;old['selected_groups']=GROUPS
 old['repeatability_rule']='All eligible models, not restricted to Top40; eight display groups each top two by support_bp desc, n_records desc, model_id asc; breadth>=10; approved 2026-11-09'
 old['repeatability_n']=len(reps);old['expected_E_rows']=16*4*27;dump(p,old)
 f=read(OUT/'model_filter.tsv');f['in_repeatability']=f.model_id.isin(reps);write(OUT/'model_filter.tsv',f)
 write(OUT/'representative_models.tsv',c[c.model_id.isin(reps)].copy())
 print(c[c.model_id.isin(reps)][['model_id','display_name','display_group','support_bp','breadth']].to_string(index=False))
if __name__=='__main__':main()
