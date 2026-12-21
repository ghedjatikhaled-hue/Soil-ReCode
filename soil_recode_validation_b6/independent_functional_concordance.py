import pandas as pd,json,numpy as np
from pathlib import Path
from collections import defaultdict
C=Path('../soil_recode_characterization_b5')
cols='qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'.split()
def load(p):
 x=pd.read_csv(p,sep='\t',names=cols)
 x['qcov']=(x.qend-x.qstart+1)/x.qlen*100;x['scov']=(x.send-x.sstart+1)/x.slen*100
 return x[(x.pident>=30)&(x.evalue<=1e-10)&(x.qcov>=70)&(x.scov>=70)].sort_values(['qseqid','bitscore','evalue','sseqid'],ascending=[True,False,True,True])
p=pd.read_csv('all_32383_external_paired_evidence.csv.gz',low_memory=False)
r=load('refseq_only_similarity.tsv');z=set(r.qseqid)
p['RefSeq_only_state']=np.select([p.phase0_sha256.isin(z)&p.export_sha256.isin(z),p.phase0_sha256.isin(z),p.export_sha256.isin(z)],['both','phase0_only','archive_only'],default='neither')
p['external_high_identity_state']='neither'
e=load('external_similarity.tsv');s=set(e.loc[(e.pident>=50)&(e.qcov>=80)&(e.scov>=80),'qseqid'])
p['external_high_identity_state']=np.select([p.phase0_sha256.isin(s)&p.export_sha256.isin(s),p.phase0_sha256.isin(s),p.export_sha256.isin(s)],['both','phase0_only','archive_only'],default='neither')
p[['acc','contig','start','end','strand','locus','protein_id','external_state','RefSeq_only_state','external_high_identity_state']].to_csv('paired_similarity_sensitivity.csv.gz',index=False)
h=pd.read_csv(C/'paired_high_confidence_164.csv')
h=h.merge(p[['acc','contig','start','end','strand','RefSeq_only_state','external_high_identity_state']],on=['acc','contig','start','end','strand'],validate='one_to_one')
sw=load('swissprot_similarity.tsv');sw['accession']=sw.sseqid.str.split('|',regex=False).str[1]
m=pd.read_csv('swissprot_hit_annotations.tsv',sep='\t',keep_default_na=False)
sw=sw.merge(m,left_on='accession',right_on='Entry',validate='many_to_one');sw['CAZy_families']=sw.CAZy.str.split(';')
v=pd.read_csv('rescued_CAZyme_unambiguous_loci.csv.gz')
v=v.drop_duplicates(['locus_id','family'])
q=pd.concat([h[['phase0_sha256_v15','shared_families','locus_v15','acc']].rename(columns={'phase0_sha256_v15':'sha','shared_families':'families','locus_v15':'locus'}).assign(cohort='matched_164'),
 v[['protein_sha256','family','locus','acc']].rename(columns={'protein_sha256':'sha','family':'families'}).assign(cohort='pseudo_2034')],ignore_index=True)
z=q.merge(sw,left_on='sha',right_on='qseqid',how='inner')
z['matching_CAZy_family']=z.apply(lambda r:';'.join(sorted(set(r.families.split(';'))&{x for x in r.CAZy_families if x})),axis=1)
z['family_concordant']=z.matching_CAZy_family!=''
z.to_csv('SwissProt_CAZy_crossreference_matches.csv.gz',index=False)
k=z[z.family_concordant].drop_duplicates(['cohort','acc','locus'])
k.to_csv('SwissProt_CAZy_concordant_loci.csv',index=False)
cc=k.groupby('cohort').size().to_dict();gg=k.groupby('cohort').acc.nunique().to_dict();ff=k.groupby('cohort').matching_CAZy_family.apply(lambda s:len(set(';'.join(s).split(';')))).to_dict()
out={'refseq_only_states':p.RefSeq_only_state.value_counts().to_dict(),'refseq_only_carrier_genomes':p[p.RefSeq_only_state=='phase0_only'].acc.nunique(),'strict_164_refseq_only_states':h.RefSeq_only_state.value_counts().to_dict(),'high_identity_states':p.external_high_identity_state.value_counts().to_dict(),'strict_164_high_identity_states':h.external_high_identity_state.value_counts().to_dict(),'swissprot_subject_metadata_retrieved':len(m),'swissprot_CAZy_xref_subjects':int((m.CAZy!='').sum()),'same_family_loci':cc,'same_family_genomes':gg,'same_family_labels':ff,'same_family_single_152':int(k[k.cohort=='matched_164'].locus.isin(h[h.single_family_both].locus_v15).sum())}
Path('functional_concordance_summary.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
print('same-family exceptions archive:',len(set(sw.qseqid)&set(h.export_sha256_v15)))
print('external panel projects',pd.read_csv('external_reference_metadata.csv.gz').project.nunique())
