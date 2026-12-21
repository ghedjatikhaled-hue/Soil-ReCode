import pyhmmer,pandas as pd,gzip,csv,re,time,json
from pathlib import Path
from Bio import SeqIO
from collections import defaultdict
A=pyhmmer.easel.Alphabet.amino()
b=pyhmmer.easel.DigitalSequenceBlock(A)
for r in SeqIO.parse('all_query_sequences.faa','fasta'):b.append(pyhmmer.easel.TextSequence(name=r.id.encode(),sequence=str(r.seq)).digitize(A))
with pyhmmer.plan7.HMMFile('dbCAN_V7_GH_CE_PL_AA.hmm') as f:ms=list(f)
D=lambda x:x.decode() if isinstance(x,bytes) else x
print('models',len(ms),'queries',len(b),flush=True)
st=time.monotonic();n=0
with gzip.open('historical_V7_HMM_hits.csv.gz','wt') as f:
 w=csv.writer(f);w.writerow(['sha256','family','model','full_E','domain_iE','coverage'])
 for i,hits in enumerate(pyhmmer.hmmer.hmmsearch(ms,b,cpus=5,E=1e-10,domE=1e-10,Z=len(b)),1):
  for hit in hits:
   for dm in hit.domains:
    al=dm.alignment;cov=(al.hmm_to-al.hmm_from+1)/hits.query.M
    if hit.evalue<=1e-15 and dm.i_evalue<=1e-15 and cov>=.7:
     m=D(hits.query.name);family=re.match(r'^(GH|CE|PL|AA)\d+',m).group()
     w.writerow([D(hit.name),family,m,hit.evalue,dm.i_evalue,cov]);n+=1
  if i%100==0:print(i,len(ms),n,round(time.monotonic()-st,1),flush=True)
p=pd.read_csv('historical_V7_HMM_hits.csv.gz')
families=p.groupby('sha256').family.agg(lambda x:';'.join(sorted(set(x))))
z=pd.read_csv('../soil_recode_characterization_b5/paired_high_confidence_164.csv')
z['phase0_V7']=z.phase0_sha256_v15.map(families).fillna('');z['archive_V7']=z.export_sha256_v15.map(families).fillna('')
z['same_family_V7']=[bool(set(a.split(';'))&set(b.split(';'))) for a,b in zip(z.shared_families,z.phase0_V7)]
z.to_csv('164_historical_dbCAN_comparison.csv',index=False)
v=pd.read_csv('rescued_CAZyme_unambiguous_loci.csv.gz');v['V7_families']=v.protein_sha256.map(families).fillna('');v['same_family_V7']=[f in a.split(';') for f,a in zip(v.family,v.V7_families)]
v.to_csv('2034_historical_dbCAN_comparison.csv.gz',index=False)
pair=pd.read_csv('../soil_recode_characterization_b5/paired_domain_comparison.csv.gz')
p0=pair.phase0_sha256.isin(families.index);arc=pair.export_sha256.isin(families.index)
res={'models':len(ms),'query_sequences':len(b),'raw_hit_domains':n,'V7_present_GH172':any(D(m.name).startswith('GH172') for m in ms),'V7_present_GH151':any(D(m.name).startswith('GH151') for m in ms),'matched_164_V7_shared_family':int(z.same_family_V7.sum()),'matched_164_archive_V7_any':int(z.archive_V7.ne('').sum()),'matched_164_same_shared_genomes':z[z.same_family_V7].acc.nunique(),'pseudo_2034_V7_same_family_loci':v[v.same_family_V7].locus_id.nunique(),'paired_all_V7_phase0_only':int((p0&~arc).sum()),'paired_all_V7_archive_only':int((~p0&arc).sum()),'paired_all_V7_both':int((p0&arc).sum())}
Path('historical_dbcan_summary.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
