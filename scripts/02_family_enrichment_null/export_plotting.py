"""Export the approved Fig.4 contract; no plotting and no frozen submission."""
import json,hashlib,shutil,csv
from pathlib import Path
import numpy as np
import pandas as pd
from prepare_family import ROOT,OUT,QA,CACHE,read,write,dump,CLASSES,unitmeta

def export(name,d):
    d=d.copy()
    for c in ['n_records','support_bp','rank','n_models','n_eval_units','n_same_side','denominator_bp','breadth','family_index','rounds','sample_n']:
        if c in d:d[c]=pd.to_numeric(d[c],errors='coerce').astype('Int64')
    # Six significant digits retain tiny positive proportions; never round
    # a genuine nonzero expectation into zero. Raw columns remain auditable.
    for c in list(d.columns):
        if c in ('obs_share','exp_share','share_bp','share_records','cum_share_bp','cum_share_records','null_ref_lo','null_ref_hi','null_mean','consistency_fraction'):
            d[c+'_raw']=d[c]
            d[c]=pd.to_numeric(d[c],errors='coerce').map(lambda x:float(f'{x:.6g}') if np.isfinite(x) else np.nan)
        if c=='log2_ratio':d['log2_ratio_raw']=d[c];d[c]=pd.to_numeric(d[c],errors='coerce').round(4)
    if 'reason' not in d:d['reason']='none'
    d['reason']=d.reason.replace({'':'none'})
    write(PKG/name,d)

PKG=ROOT/'plotting_package'
def main():
    PKG.mkdir(exist_ok=True);c=read(OUT/'contribution.tsv');a=read(OUT/'association.tsv');alltab=read(OUT/'association_all.tsv');u=read(OUT/'per_unit_association.tsv')
    sel=json.loads((OUT/'selection.json').read_text());top=sel['top40'];rep=sel['repeatability_models'];filt=read(OUT/'model_filter.tsv')
    curve=c[['rank_bp','model_id','display_name','display_group','cum_share_bp','cum_share_records','show_in_main']].rename(columns={'rank_bp':'rank'})
    export('fig4A_curve.tsv',curve)
    t=c[c.model_id.isin(top)];sf=t.groupby('display_group',as_index=False).agg(n_models=('model_id','size'),support_bp=('support_bp','sum')).rename(columns={'display_group':'superfamily'});sf['share_bp']=sf.support_bp/sf.support_bp.sum();sf['denominator_bp']=sf.support_bp.sum();export('fig4A_superfamily.tsv',sf)
    b=alltab.merge(c[['model_id','support_bp','n_records','show_in_main']],on='model_id',validate='one_to_one');b=b[b.support_bp>0].copy();b['in_matrix']=b.model_id.isin(top).astype(int)
    b['label_top8']=0;eligible=b[b.show_in_main & pd.to_numeric(b.log2_ratio,errors='coerce').notna()].copy();ix=eligible.log2_ratio.astype(float).abs().sort_values(ascending=False).head(8).index;b.loc[ix,'label_top8']=1
    export('fig4B_scatter.tsv',b)
    core=a[a.model_id.isin(top)&a.structure_class.isin(CLASSES[:4])].copy();core['in_test_family']=1;core['test_family_size']=160;export('fig4C_matrix.tsv',core)
    points=core.copy();points['log2_ratio']=pd.to_numeric(points.log2_ratio,errors='coerce')
    med=points.groupby(['display_group','structure_class'],as_index=False).agg(median_log2_ratio=('log2_ratio','median'),n_finite=('log2_ratio','count'))
    points=points.merge(med,on=['display_group','structure_class'],validate='many_to_one');export('fig4D_points.tsv',points);export('fig4D_medians.tsv',med)
    export('fig4E_matrix.tsv',u);export('fig4E_consistency.tsv',read(OUT/'unit_consistency.tsv'))
    export('model_filter.tsv',filt);export('representative_models.tsv',c[c.model_id.isin(rep)])
    order=read('A:/Populus_TE/09_Analysis_Results/Part1_Candidate_Gallery/source_data/00_tree_display_order.tsv');export('unit_order.tsv',order)
    meta=read(OUT/'model_metadata.tsv');export('model_names.tsv',meta[['model_id','display_name','superfamily','display_group','component_ids']])
    checks={}
    checks['C_160']=len(core)==160 and not core.duplicated(['model_id','structure_class']).any()
    checks['E_1728']=len(u)==16*4*27 and not u.duplicated(['model_id','unit_id','structure_class']).any()
    checks['B_positive_models']=len(b)==int((c.support_bp>0).sum())
    checks['representatives_all_8_groups']=len(rep)==16 and c[c.model_id.isin(rep)].groupby('display_group').size().eq(2).all()
    checks['27_populus_units']=u.unit_id.nunique()==27 and not u.unit_id.str.startswith('OUT').any()
    checks['q_family']=int(pd.to_numeric(core.q,errors='coerce').notna().sum())<=160
    checks['no_inf']=all(not np.isinf(pd.to_numeric(d.log2_ratio,errors='coerce')).any() for d in (a,alltab,u))
    checks['E_reference_NA']=u[u.unit_id=='HR9_Plas_H1'].evaluable.eq(0).all()
    checks['record_reconciliation']=json.loads((QA/'census_validation.json').read_text())['mismatches']==0
    checks['cum_bp_monotone']=c.cum_share_bp.diff().dropna().ge(-1e-12).all()
    checks['cum_records_union_monotone']=c.cum_share_records.diff().dropna().ge(-1e-12).all()
    for d,n,keys in [(c,'contribution',['model_id']),(a,'association',['model_id','structure_class']),(alltab,'association_all',['model_id']),(u,'per_unit',['model_id','unit_id','structure_class'])]:checks[n+'_unique']=not d.duplicated(keys).any()
    for k,v in checks.items():checks[k]=bool(v)
    dump(QA/'delivery_checks.json',checks)
    if not all(checks.values()):raise ValueError([k for k,v in checks.items() if not v])
    fields=[]
    for p in PKG.glob('*.tsv'):
        if p.name in ('MANIFEST.tsv','field_dictionary.tsv'):continue
        d=read(p)
        for col in d:fields.append({'file':p.name,'field':col,'scale':'share_or_fraction_0_to_1' if 'share' in col or 'fraction' in col else 'log2_effect' if 'log2' in col else 'see_README'})
    write(PKG/'field_dictionary.tsv',pd.DataFrame(fields))
    manifest=[]
    for p in sorted(PKG.iterdir()):
        if not p.is_file() or p.name=='MANIFEST.tsv':continue
        if not p.name.isascii():raise ValueError('Non-ASCII filename')
        rows=len(read(p)) if p.suffix=='.tsv' else 0
        manifest.append({'file':p.name,'rows':rows,'sha256':hashlib.sha256(p.read_bytes()).hexdigest().upper(),'status':'validated'})
    write(PKG/'MANIFEST.tsv',pd.DataFrame(manifest));print('DELIVERY',len(manifest),'files',checks,flush=True)

if __name__=='__main__':main()
