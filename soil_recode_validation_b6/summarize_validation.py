import pandas as pd,json,numpy as np
from pathlib import Path
from collections import Counter
B=Path('../soil_recode_external_b4');C=Path('../soil_recode_characterization_b5')
cols='qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore'.split()
def load(p):
 a=pd.read_csv(p,sep='\t',names=cols)
 a['qcov']=100*(a.qend-a.qstart+1)/a.qlen;a['scov']=100*(a.send-a.sstart+1)/a.slen
 # Explicit recheck, including potential rounding of command filter.
 a=a[(a.pident>=30)&(a.evalue<=1e-10)&(a.qcov>=70)&(a.scov>=70)]
 return a.sort_values(['qseqid','bitscore','evalue','sseqid'],ascending=[True,False,True,True])
ext=load('external_similarity.tsv');sw=load('swissprot_similarity.tsv')
meta=pd.read_csv('external_reference_metadata.csv.gz').set_index('reference_id');ext['panel']=ext.sseqid.map(meta.panel);ext['source_assembly']=ext.sseqid.map(meta.assembly)
xb=ext.drop_duplicates('qseqid').set_index('qseqid');sb=sw.drop_duplicates('qseqid').set_index('qseqid')
p=pd.read_csv(C/'paired_domain_comparison.csv.gz',keep_default_na=False)
for cohort,table in [('external',xb),('swissprot',sb)]:
 for mode in ['phase0','export']:
  h=p[mode+'_sha256']
  for c in ['sseqid','pident','qcov','scov','evalue','bitscore']:p[f'{mode}_{cohort}_{c}']=h.map(table[c])
 if cohort=='external':
  p['phase0_external_panel']=p.phase0_sha256.map(table.panel);p['export_external_panel']=p.export_sha256.map(table.panel)
# SwissProt was not searched for all pairs; never count missing rows as negatives except preselected 164 cohort.
p['external_state']=np.select([p.phase0_external_sseqid.notna()&p.export_external_sseqid.notna(),p.phase0_external_sseqid.notna(),p.export_external_sseqid.notna()],['both','phase0_only','archive_only'],default='neither')
p.to_csv('all_32383_external_paired_evidence.csv.gz',index=False)
h=pd.read_csv(C/'paired_high_confidence_164.csv')
h=h.merge(p,on=['acc','contig','start','end','strand'],validate='one_to_one')
h['swissprot_state']=np.select([h.phase0_swissprot_sseqid.notna()&h.export_swissprot_sseqid.notna(),h.phase0_swissprot_sseqid.notna(),h.export_swissprot_sseqid.notna()],['both','phase0_only','archive_only'],default='neither')
h.to_csv('164_CAZyme_paired_similarity.csv',index=False)
v=pd.read_csv('rescued_CAZyme_unambiguous_loci.csv.gz').drop_duplicates(['locus_id','family']).copy()
for prefix,tab in [('external',xb),('swissprot',sb)]:
 for c in ['sseqid','pident','qcov','scov','evalue','bitscore']:v[f'{prefix}_{c}']=v.protein_sha256.map(tab[c])
v.to_csv('2034_CAZyme_external_similarity.csv.gz',index=False)
vv=v.groupby('locus_id').agg(external=('external_sseqid',lambda x:x.notna().any()),swissprot=('swissprot_sseqid',lambda x:x.notna().any()))
def counts(x):return {k:int(v) for k,v in x.value_counts().items()}
stats={'all_pairs':len(p),'all_pair_external_states':counts(p.external_state),'phase0_only_genomes':p[p.external_state=='phase0_only'].acc.nunique(),'archive_only_genomes':p[p.external_state=='archive_only'].acc.nunique(),'strict_164_external_states':counts(h.external_state),'strict_164_swissprot_states':counts(h.swissprot_state),'strict_164_both_phase0_only':int(((h.external_state=='phase0_only')&(h.swissprot_state=='phase0_only')).sum()),'strict_single_152_external_states':counts(h[h.single_family_both].external_state),'strict_single_152_swissprot_states':counts(h[h.single_family_both].swissprot_state),'pseudogene_loci':len(vv),'pseudo_external_hits':int(vv.external.sum()),'pseudo_swissprot_hits':int(vv.swissprot.sum()),'pseudo_both':int((vv.external&vv.swissprot).sum()),'pseudo_either':int((vv.external|vv.swissprot).sum()),'external_subjects':len(meta),'external_assemblies':meta.assembly.nunique(),'external_panels':{a:int(b) for a,b in meta.groupby('panel').size().items()}}
for f in ['GH172','GH151']:
 z=v[v.family==f];stats[f+'_loci']=z.locus_id.nunique();stats[f+'_external_hits']=z[z.external_sseqid.notna()].locus_id.nunique();stats[f+'_swissprot_hits']=z[z.swissprot_sseqid.notna()].locus_id.nunique();print(z[z.locus.str.startswith('AVDCRST_MAG58-')][['locus','family','external_sseqid','external_pident','swissprot_sseqid','swissprot_pident']].to_string(index=False))
print(json.dumps(stats,indent=2));Path('similarity_summary.json').write_text(json.dumps(stats,indent=2))
# Reproducible genome-level paired summaries; no locus-independence p-value.
g=p.groupby(['acc','external_state']).size().unstack(fill_value=0);g.to_csv('external_similarity_genome_summary.csv')
# Top reviewed reference headers, not biochemical activity evidence; PE denotes evidence for existence, not activity.
