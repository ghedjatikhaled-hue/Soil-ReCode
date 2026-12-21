import gzip,hashlib,csv,re,json,time
from pathlib import Path
from collections import defaultdict
import pandas as pd
from Bio import SeqIO
import pyhmmer
B=Path('../soil_recode_external_b4'); H=Path('../soil_recode_reannotation_b3/dbCAN_V14_GH_CE_PL_AA.hmm')
def parse(p): 
 with gzip.open(p,'rt') as f:return {r.id:r.seq for r in SeqIO.parse(f,'fasta')}
seqs={};rows=[]
for p in sorted((B/'exported_evidence').glob('*.csv.gz')):
 t=pd.read_csv(p); t=t[t.export_matches_declared_phase & ~t.export_matches_phase0]
 if t.empty:continue
 acc=t.iloc[0].acc; dna=parse(B/'dna'/f'{acc}.fna.gz'); prot=parse(B/'original_proteins'/f'{acc}.faa.gz')
 for r in t.itertuples():
  nt=dna[r.contig][r.start-1:r.end]
  if r.strand=='-':nt=nt.reverse_complement()
  a=str(nt.translate(table=11,cds=True)); b=str(prot[r.protein_id]).rstrip('*')
  assert hashlib.sha256(a.encode()).hexdigest()==r.phase0_sha256
  assert hashlib.sha256(b.encode()).hexdigest()==r.export_sha256
  seqs[r.phase0_sha256]=a;seqs[r.export_sha256]=b
  rows.append((acc,r.contig,r.start,r.end,r.strand,r.locus,r.protein_id,r.phase,r.phase0_sha256,r.export_sha256))
cols=['acc','contig','start','end','strand','locus','protein_id','phase','phase0_sha256','export_sha256']
pd.DataFrame(rows,columns=cols).to_csv('paired_loci_V14.csv.gz',index=False)
print('pairs',len(rows),'unique sequences',len(seqs),flush=True)
A=pyhmmer.easel.Alphabet.amino();block=pyhmmer.easel.DigitalSequenceBlock(A)
for h,s in seqs.items():
 try:block.append(pyhmmer.easel.TextSequence(name=h.encode(),sequence=s).digitize(A))
 except ValueError:raise ValueError(h)
with pyhmmer.plan7.HMMFile(str(H)) as f:models=list(f)
dec=lambda x:x.decode() if isinstance(x,bytes) else x
n=0; st=time.monotonic()
with gzip.open('paired_V14_hits.csv.gz','wt') as f:
 w=csv.writer(f);w.writerow(['sha256','model','family','full_E','domain_iE','profile_coverage','target_from','target_to'])
 for i,hits in enumerate(pyhmmer.hmmer.hmmsearch(models,block,cpus=6,E=1e-10,domE=1e-10,Z=len(block)),1):
  for hit in hits:
   for d in hit.domains:
    al=d.alignment;cov=(al.hmm_to-al.hmm_from+1)/hits.query.M
    if hit.evalue<=1e-15 and d.i_evalue<=1e-15 and cov>=.7:
     w.writerow([dec(hit.name),dec(hits.query.name),re.match(r'^(GH|CE|PL|AA)\d+',dec(hits.query.name)).group(),hit.evalue,d.i_evalue,cov,al.target_from,al.target_to]);n+=1
  if i%100==0:print(i,len(models),n,round(time.monotonic()-st,1),flush=True);f.flush()
print('hit domains',n,flush=True)
t=pd.DataFrame(rows,columns=cols);h=pd.read_csv('paired_V14_hits.csv.gz'); mp=h.groupby('sha256').family.agg(lambda x:';'.join(sorted(set(x))))
t['phase0_families']=t.phase0_sha256.map(mp).fillna('');t['export_families']=t.export_sha256.map(mp).fillna('')
t['state']=t.apply(lambda r:'both' if r.phase0_families and r.export_families else 'phase0_only' if r.phase0_families else 'archive_only' if r.export_families else 'neither',axis=1)
t.to_csv('paired_domain_comparison_V14.csv.gz',index=False)
print(t.state.value_counts(),flush=True)
summary={'pairs':len(t),'unique_sequences':len(block),'models':len(models),'states':t.state.value_counts().to_dict(),'genomes':t.acc.nunique(),'phase0_positive_genomes':t.loc[t.phase0_families!='','acc'].nunique(),'archive_positive_genomes':t.loc[t.export_families!='','acc'].nunique(),'thresholds':{'full_E':1e-15,'domain_iE':1e-15,'coverage':.7}}
Path('paired_audit_summary_V14.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
