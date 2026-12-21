"""Map strict, recovered phase0/Pyrodigal pseudo-CDS protein sequences to dbCAN V15.
Counting loci (with deduplicated sequence search), not experimentally active enzymes.
No comparison with all proteins from original deposits: presence of protein_id at same locus is retained.
"""
import pandas as pd, gzip, hashlib, csv, json,time,re
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import pyhmmer
from collections import defaultdict
D=pd.read_csv('sequence_phase_summary.csv');ids=D[D.group=='discovery'].acc
seqs={};mapping=[]
for a in ids:
 t=pd.read_csv(Path('sequence_evidence')/f'{a}.csv.gz',keep_default_na=False)
 t=t[t.phase0_orf_and_pyrodigal & t.protein_id.eq('')]
 with gzip.open(Path('dna')/f'{a}.fna.gz','rt') as f: d={r.id:r.seq for r in SeqIO.parse(f,'fasta')}
 for r in t.itertuples():
  s=d[r.contig][r.start-1:r.end]
  if r.strand=='-':s=s.reverse_complement()
  assert hashlib.sha256(str(s).encode()).hexdigest()==r.sequence_sha256
  aa=str(s.translate(table=11,cds=True));h=hashlib.sha256(aa.encode()).hexdigest()
  seqs[h]=aa
  mapping.append((a,r.contig,r.start,r.end,r.strand,r.locus,h,len(aa)))
with gzip.open('projectwide_rescued_protein_mapping.csv.gz','wt') as f:
 w=csv.writer(f);w.writerow(['acc','contig','start','end','strand','locus','protein_sha256','aa_length']);w.writerows(mapping)
A=pyhmmer.easel.Alphabet.amino();block=pyhmmer.easel.DigitalSequenceBlock(A)
for h,aa in seqs.items():block.append(pyhmmer.easel.TextSequence(name=h.encode(),sequence=aa).digitize(A))
with gzip.open('projectwide_rescued_unique_proteins.faa.gz','wt') as f:
 for h,aa in seqs.items():f.write('>'+h+'\n'+aa+'\n')
print('loci',len(mapping),'unique proteins',len(seqs),flush=True)
del seqs,mapping
p=Path('../soil_recode_reannotation_b3/dbCAN_V15_GH_CE_PL_AA.hmm')
with pyhmmer.plan7.HMMFile(str(p)) as f:models=list(f)
def dec(x):return x.decode() if isinstance(x,bytes) else x
fam=lambda x:re.match(r'^(GH|CE|PL|AA)\d+',dec(x)).group()
models.sort(key=lambda h: (0 if fam(h.name) in ['GH151','GH106','GH172','CE4'] else 1,h.name))
st=time.monotonic();n=0
with gzip.open('projectwide_cazy_V15_hits.csv.gz','wt') as f:
 w=csv.writer(f);w.writerow(['protein_sha256','model','family','full_E','domain_iE','domain_score','profile_coverage','target_from','target_to'])
 for i,hits in enumerate(pyhmmer.hmmer.hmmsearch(models,block,cpus=6,E=1e-10,domE=1e-10,Z=len(block)),1):
  for hit in hits:
   if not hit.reported:continue
   for d in hit.domains:
    if not d.reported:continue
    al=d.alignment;cov=(al.hmm_to-al.hmm_from+1)/hits.query.M
    if hit.evalue<=1e-15 and d.i_evalue<=1e-15 and cov>=.7:
     w.writerow([dec(hit.name),dec(hits.query.name),fam(hits.query.name),hit.evalue,d.i_evalue,d.score,cov,al.target_from,al.target_to]);n+=1
  if i<=4 or i%50==0:
   print(i,'/',len(models),'hits',n,'elapsed',round(time.monotonic()-st,1),flush=True);f.flush()
r={'dbCAN_version':'15','input_models':len(models),'unique_sequences':len(block),'full_E':1e-15,'domain_iE':1e-15,'profile_coverage_min':.70,'domain_hits':n,'seconds':time.monotonic()-st,'pyhmmer_version':pyhmmer.__version__}
Path('projectwide_cazy_receipt.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
