"""Independent delivery-contract assertions, including all missing-value cases."""
import json,itertools,csv,hashlib,subprocess,sys
from pathlib import Path
import numpy as np
import pandas as pd
from prepare_family import ROOT,OUT,QA,read,dump,CLASSES

def main():
 p=ROOT/'plotting_package';s=json.loads((OUT/'selection.json').read_text());units=read(OUT/'unit_metadata.tsv').unit_id.tolist()
 required=['README_plotting.md','field_dictionary.tsv','MANIFEST.tsv','fig4A_curve.tsv','fig4A_superfamily.tsv','fig4B_scatter.tsv','fig4C_matrix.tsv','fig4D_points.tsv','fig4E_matrix.tsv','fig4E_consistency.tsv']
 checks={n+'_exists':(p/n).is_file() for n in required}
 c=read(p/'fig4C_matrix.tsv');e=read(p/'fig4E_matrix.tsv');b=read(p/'fig4B_scatter.tsv');k=read(OUT/'contribution.tsv')
 checks['C_exact_keys']=set(zip(c.model_id,c.structure_class))==set(itertools.product(s['top40'],CLASSES[:4]))
 checks['E_exact_keys']=set(zip(e.model_id,e.structure_class,e.unit_id))==set(itertools.product(s['repeatability_models'],CLASSES[:4],units))
 checks['B_exact_positive_model_set']=set(b.model_id)==set(k[k.support_bp>0].model_id)
 for field in ['n_records','support_bp','obs_share','exp_share','log2_ratio','null_ref_lo','null_ref_hi','null_mean','p','p_enrichment','p_depletion']:
  checks['E_unevaluable_NA_'+field]=bool(e.loc[e.evaluable==0,field].eq('NA').all())
 for name,d in [('C',c),('E',e),('B',b)]:
  x=pd.to_numeric(d.exp_share,errors='coerce');y=pd.to_numeric(d.obs_share,errors='coerce');z=pd.to_numeric(d.log2_ratio,errors='coerce')
  checks[name+'_zero_expected_NA_reason']=bool(z[x==0].isna().all() and d.loc[x==0,'reason'].ne('none').all())
  checks[name+'_zero_observed_NA_reason']=bool(z[y==0].isna().all() and d.loc[y==0,'reason'].ne('none').all())
  checks[name+'_finite_log_if_present']=not np.isinf(z).any()
 checks['E_self_reference_NA']=bool(e.loc[e.unit_id=='HR9_Plas_H1','evaluable'].eq(0).all())
 for r in read(p/'MANIFEST.tsv').itertuples():checks['hash_'+r.file]=hashlib.sha256((p/r.file).read_bytes()).hexdigest().upper()==r.sha256
 checks['all_filenames_ASCII']=all(x.name.isascii() for x in p.iterdir())
 proc=subprocess.run([sys.executable,'-B','-m','unittest','discover','-s',str(ROOT/'code'),'-p','test_*.py'],text=True,capture_output=True)
 (QA/'test_suite.log').write_text(proc.stdout+proc.stderr,encoding='utf8');checks['full_test_suite']=proc.returncode==0
 dump(QA/'final_contract_validation.json',{'checks':{k:bool(v) for k,v in checks.items()},'passed':int(sum(checks.values())),'failed':[k for k,v in checks.items() if not v]})
 print('FINAL CONTRACT',sum(checks.values()),'/',len(checks),'failed',[k for k,v in checks.items() if not v])
 if not all(checks.values()):raise SystemExit(1)

if __name__=='__main__':main()
