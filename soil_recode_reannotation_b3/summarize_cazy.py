"""Stringent profile inventory and same-DNA candidate evidence. Counts are predictions, not activities."""
from pathlib import Path
import pandas as pd, numpy as np,gzip,json,sys
version=sys.argv[1] if len(sys.argv)>1 else "14"
suffix="" if version=="14" else "_V"+version
output=Path(".") if version=="14" else Path("V"+version+"_sensitivity")
output.mkdir(exist_ok=True)
d=pd.read_csv('predictions_all.csv.gz',keep_default_na=False)
m=pd.read_csv(f'protein_hash_crosswalk{suffix}.csv.gz',keep_default_na=False)
h=pd.read_csv(f'cazy_hmm_domain_hits{suffix}.csv.gz')
co=pd.read_csv('analysis_cohort.csv')
# retain all domains in raw data, collapse best evidence per protein-family (best domain iE then coverage)
strict=h[(h.full_E<=1e-15)&(h.domain_iE<=1e-15)&(h.profile_coverage>=.70)].copy()
best=strict.sort_values(['domain_iE','profile_coverage'],ascending=[True,False]).drop_duplicates(['protein_hash','family'])
# Flag potentially competing family annotations at highly overlapping domain positions.
by=best.groupby('protein_hash');amb=[]
for k,v in by:
 for x in v.itertuples():
  for y in v.itertuples():
   if x.family>=y.family:continue
   ov=max(0,min(x.target_to,y.target_to)-max(x.target_from,y.target_from)+1)
   if ov/min(x.target_to-x.target_from+1,y.target_to-y.target_from+1)>=.50:
    amb.append(dict(protein_hash=k,family1=x.family,family2=y.family,overlap_aa=ov,domain_iE1=x.domain_iE,domain_iE2=y.domain_iE))
pd.DataFrame(amb,columns=['protein_hash','family1','family2','overlap_aa','domain_iE1','domain_iE2']).to_csv(output/'overlapping_family_HMM_flags.csv',index=False)
ambk={(x['protein_hash'],x['family1']) for x in amb}|{(x['protein_hash'],x['family2']) for x in amb}
best['competing_overlap']=[(x.protein_hash,x.family) in ambk for x in best.itertuples()]
mm=m.merge(best,on='protein_hash')
pred=mm[mm.kind=='predicted'].rename(columns={'protein_or_gene_id':'gene_id'}).merge(d,on=['acc','gene_id'],suffixes=('','_meta')).merge(co[['acc','cohort','gff','genus','project']],on='acc')
pred['strict_complete']=pred.complete_ORF&pred.meta_single_exact_complete&pred.interior30
pred['strict_recovered_pseudo']=pred.strict_complete&pred.category.eq('exact_single_CDS')&pred.original_pseudo&pred.original_phase.astype(str).isin(['1','2'])&~pred.original_exception&pred.original_protein_id.eq('')
pred['strict_no_feature']=pred.strict_complete&pred.category.eq('no_annotated_feature_overlap')&pred.length_aa.ge(100)
pred['hypothetical_label']=pred.original_product.str.contains('hypothetical|uncharacterized|uncharacterised',case=False,regex=True)|pred.original_note.str.contains('hypothetical|uncharacterized|uncharacterised',case=False,regex=True)
dep=mm[mm.kind=='deposited'].copy()
setdep={(x.acc,x.protein_hash) for x in m[m.kind=='deposited'].itertuples()}
pred['same_protein_already_exported_elsewhere']=[(x.acc,x.protein_hash) in setdep for x in pred.itertuples()]
pred['strict_rescue_not_exported']=pred.strict_recovered_pseudo&~pred.same_protein_already_exported_elsewhere
orig=pd.read_csv('original_CDS_all.csv.gz',keep_default_na=False)
# Link exported protein to GFF locus, row counts explicitly separated from protein count.
x=orig[orig.protein_id.ne('')&~orig.multipart].copy()
link=x.rename(columns={'protein_id':'protein_or_gene_id'})
dep=dep.merge(link[['acc','protein_or_gene_id','locus','feature_id','partial','pseudo','product']],on=['acc','protein_or_gene_id'],how='left')
dep['linked_GFF']=dep.feature_id.notna()
dep.to_csv(output/'deposited_cazy_family_hits.csv.gz',index=False)
pred.to_csv(output/'predicted_cazy_family_hits.csv.gz',index=False)
pr=pred[pred.strict_complete]
res=pr[pr.strict_rescue_not_exported]
un=pr[pr.strict_no_feature]
res.to_csv(output/'strict_rescued_CAZyme_loci.csv',index=False)
un.to_csv(output/'strict_unrepresented_CAZyme_loci.csv',index=False)
# Counts unique gene (different family/domain labels are not extra genes)
def counts(p,key):return p.groupby('acc')[key].nunique()
S=co.copy()
for col,f,key in [('predicted_any_strict','pred','gene_id'),('predicted_complete_stable_strict','pr','gene_id'),('rescued_pseudo_not_exported','res','gene_id'),('no_feature_overlap','un','gene_id'),('deposited_strict_exported','dep','protein_or_gene_id')]:
 S[col]=S.acc.map(counts(globals()[f],key))
 S.loc[S[col].isna() & (S.gff | col.startswith('predicted')),col]=0
 if not col.startswith('predicted'):S.loc[~S.gff,col]=np.nan
S.to_csv(output/'CAZyme_genome_inventory.csv',index=False)
primary=pr[pr.cohort=='primary_soil']
summary=primary.groupby('family').agg(genes=('gene_id','nunique'),genomes=('acc','nunique'),competing_loci=('competing_overlap','sum')).sort_values('genes',ascending=False)
summary['rescued_loci']=res[res.cohort=='primary_soil'].groupby('family').gene_id.nunique();summary['rescued_loci']=summary['rescued_loci'].fillna(0).astype(int)
summary.to_csv(output/'primary_soil_CAZyme_family_summary.csv')
focal=pr[pr.acc=='GCA_902806095.1'];focalres=res[res.acc=='GCA_902806095.1']
focal.to_csv(output/'focal_CAZyme_all_strict.csv',index=False)
fs=focal.groupby('family').gene_id.nunique().rename('predicted_genes').to_frame()
fs['rescued']=focalres.groupby('family').gene_id.nunique();fs['rescued']=fs.rescued.fillna(0).astype(int)
fs['exported_proteins']=dep[dep.acc=='GCA_902806095.1'].groupby('family').protein_or_gene_id.nunique();fs['exported_proteins']=fs.exported_proteins.fillna(0).astype(int)
fs.to_csv(output/'focal_CAZyme_family_summary.csv')
print('ALL',len(pred),pred.gene_id.nunique(),'strict complete',len(pr),pr.gene_id.nunique(),'rescue',len(res),res.gene_id.nunique())
print('primary',len(primary),primary.gene_id.nunique(),'families',primary.family.nunique(),'rescue',res[res.cohort=='primary_soil'].gene_id.nunique(),'unrepresented',un[un.cohort=='primary_soil'].gene_id.nunique())
print(S[S.rescued_pseudo_not_exported.fillna(0)>0][['acc','cohort','predicted_any_strict','predicted_complete_stable_strict','rescued_pseudo_not_exported','deposited_strict_exported','no_feature_overlap']].to_string(index=False))
print('Focal',focal.gene_id.nunique(),'families',focal.family.nunique(),'rescue',focalres.gene_id.nunique(),'families',focalres.family.nunique())
print('Focal families',fs.sort_values('rescued',ascending=False).head(20).to_string())
print('GH151 GH106 all\n',pr[pr.family.isin(['GH151','GH106'])][['acc','family','gene_id','length_aa','profile_coverage','domain_iE','competing_overlap','category','strict_recovered_pseudo','original_locus','original_product','original_note']].to_string(index=False,max_colwidth=50))
print('Unrepresented\n',un[['acc','family','gene_id','length_aa','domain_iE','profile_coverage','competing_overlap','cohort']].to_string(index=False))
