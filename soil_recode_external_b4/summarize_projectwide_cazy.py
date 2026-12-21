import pandas as pd,itertools
m=pd.read_csv('projectwide_rescued_protein_mapping.csv.gz');h=pd.read_csv('projectwide_cazy_V15_hits.csv.gz')
# collapse best domain per sequence-family; retain competing overlap flags
h=h.sort_values(['domain_iE','profile_coverage'],ascending=[True,False]).drop_duplicates(['protein_sha256','family']).copy();h['competing_overlap']=False
for sha,d in h.groupby('protein_sha256'):
 if len(d)<=1:continue
 for (i,x),(j,y) in itertools.combinations(d.iterrows(),2):
  ov=max(0,min(x.target_to,y.target_to)-max(x.target_from,y.target_from)+1)
  if ov/min(x.target_to-x.target_from+1,y.target_to-y.target_from+1)>=.5:h.loc[[i,j],'competing_overlap']=True
a=m.merge(h,on='protein_sha256');a['locus_id']=a.acc+'|'+a.contig+'|'+a.start.astype(str)+'|'+a.end.astype(str)+'|'+a.strand
a.to_csv('projectwide_CAZyme_recovered_loci.csv.gz',index=False)
g=a.groupby('locus_id').agg(any_clean_family=('competing_overlap',lambda s:(~s).any()),any_competing_family=('competing_overlap','any'),acc=('acc','first'))
q=a.groupby('family').agg(loci=('locus_id','nunique'),genomes=('acc','nunique'),sequence_hashes=('protein_sha256','nunique'),noncompeting_assignments=('competing_overlap',lambda s:(~s).sum())).reset_index().sort_values('loci',ascending=False)
q.to_csv('projectwide_CAZyme_family_summary.csv',index=False)
v=g.groupby('acc').agg(loci=('any_clean_family','size'),noncompeting_loci=('any_clean_family','sum'),any_competing_loci=('any_competing_family','sum')).reset_index();v.to_csv('projectwide_CAZyme_genome_summary.csv',index=False)
print('family assignments',len(a),'unique loci',len(g),'families',a.family.nunique(),'assemblies',a.acc.nunique(),'at least one clean',g.any_clean_family.sum(),'competing any',g.any_competing_family.sum(),'unique clean no competing',(~g.any_competing_family).sum())
print(q.head(20).to_string(index=False))
print(q[q.family.isin(['GH172','GH151','CE4','GH106'])].to_string(index=False))
