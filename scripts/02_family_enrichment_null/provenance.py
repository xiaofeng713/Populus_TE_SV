import csv,json,hashlib,sys
from pathlib import Path
import pandas as pd
from prepare_family import ROOT,OUT,CACHE,QA,BASE,V3,sha,write,dump

paths={BASE/'family_model_names.tsv',BASE/'05_06_07_model_name_mapping.tsv',BASE/'01_tip_metadata.tsv',BASE/'00_tree_display_order.tsv',V3/'data/events_for_plotting.tsv',V3/'data/content_sample.tsv',V3/'code/vendor_v002/te_lib.py',Path('A:/Populus_TE/03_TE/Library/panTE_candidate_v1.fa'),Path('A:/Populus_TE/09_Analysis_Results/TE_SV_DS/02_Source_Data/record_carriers.tsv'),Path('A:/Populus_TE/04_SV/PlasH1/out/08_vcf/All.SV.vg.vcf')}
for f in CACHE.glob('*.done.json'):
 d=json.loads(f.read_text());p=Path(d['out_path']);paths.add(p);paths.add(next(p.parent.glob('*sequence-map.json')))
rows=[]
for i,p in enumerate(sorted(paths)):
 rows.append({'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p),'status':'hashed'})
 if i%10==0:print('SOURCES',i,len(paths),flush=True)
write(QA/'source_manifest.tsv',pd.DataFrame(rows))
rows=[]
for folder in ['code','data','plotting_package']:
 for p in (ROOT/folder).rglob('*'):
  if p.is_file() and '__pycache__' not in p.parts:rows.append({'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)})
for p in [ROOT/'METHODS.md',ROOT/'RESULTS.md']:rows.append({'path':p.name,'bytes':p.stat().st_size,'sha256':sha(p)})
write(QA/'artifact_manifest.tsv',pd.DataFrame(rows));print('ARTIFACTS',len(rows),flush=True)
