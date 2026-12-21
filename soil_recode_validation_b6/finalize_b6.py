import pandas as pd,json,numpy as np
from pathlib import Path
H=pd.read_csv('164_historical_dbCAN_comparison.csv')
S=pd.read_csv('164_CAZyme_paired_similarity.csv')
F=pd.read_csv('SwissProt_CAZy_concordant_loci.csv')
K=F[F.cohort=='matched_164'][['acc','locus','matching_CAZy_family','accession','Protein names','EC number','CAZy','Protein existence','pident','qcov','scov']].rename(columns={'locus':'locus_v15','pident':'SwissProt_pident','qcov':'SwissProt_qcov','scov':'SwissProt_scov'})
P=H[['acc','locus_v15','shared_families','phase0_V7','archive_V7','same_family_V7','single_family_both','phase0_sha256_v15','export_sha256_v15']].merge(S[['acc','locus_v15_x','external_state','swissprot_state','phase0_external_sseqid','export_external_sseqid']].rename(columns={'locus_v15_x':'locus_v15'}) if 'locus_v15_x' in S else S[['acc','locus_v15','external_state','swissprot_state','phase0_external_sseqid','export_external_sseqid']],on=['acc','locus_v15'],validate='one_to_one').merge(K,on=['acc','locus_v15'],how='left',validate='one_to_one')
P['CAZy_xref_same_family']=P.matching_CAZy_family.notna()
P['all_support']=P.single_family_both & P.same_family_V7 & P.CAZy_xref_same_family & (P.external_state=='phase0_only') & (P.swissprot_state=='phase0_only')
P.to_csv('164_multilayer_validation.csv',index=False)
P[P.all_support].to_csv('matched_multilayer_highest_confidence.csv',index=False)
v=pd.read_csv('2034_historical_dbCAN_comparison.csv.gz');w=pd.read_csv('2034_CAZyme_external_similarity.csv.gz')
vv=v[['acc','locus','family','locus_id','protein_sha256','same_family_V7','V7_families']].merge(w[['locus_id','family','external_sseqid','swissprot_sseqid']],on=['locus_id','family'],validate='one_to_one')
kk=F[F.cohort=='pseudo_2034'][['acc','locus','matching_CAZy_family','accession','Protein names','EC number','CAZy','Protein existence','pident','qcov','scov']]
vv=vv.merge(kk,on=['acc','locus'],how='left',validate='many_to_one')
vv['CAZy_xref_same_family_row']=vv.apply(lambda r:isinstance(r.matching_CAZy_family,str) and r.family in r.matching_CAZy_family.split(';'),axis=1)
# Same family on the retained locus row, no assertion that HMM and cross-reference are independent data sources.
vv['all_support']=vv.same_family_V7 & vv.CAZy_xref_same_family_row & vv.external_sseqid.notna() & vv.swissprot_sseqid.notna()
vv.to_csv('2034_multilayer_validation.csv.gz',index=False)
vv[vv.all_support].to_csv('pseudo_multilayer_highest_confidence.csv',index=False)
r={'matched_164_highest_confidence_loci':int(P.all_support.sum()),'matched_164_highest_confidence_genomes':P[P.all_support].acc.nunique(),'pseudo_2034_highest_confidence_loci':vv[vv.all_support].locus_id.nunique(),'pseudo_2034_highest_confidence_genomes':vv[vv.all_support].acc.nunique()}
# Add exact Pyrodigal intersect counts
g=pd.read_csv('paired_all_32383_Pyrodigal_validation.csv.gz')
for col in ['external_state','RefSeq_only_state','external_high_identity_state']:
 x=g[g.exact_phase0_pyrodigal & g[col].eq('phase0_only')]
 r[col+'_plus_Pyrodigal']=len(x);r[col+'_plus_Pyrodigal_genomes']=x.acc.nunique()
Path('batch6_multilayer_summary.json').write_text(json.dumps(r,indent=2));print(r)
