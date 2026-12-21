"""Combined HMM database scan of unique protein sequences; expand to per-locus IDs later.
All GH/CE/PL/AA V14 models; no GT, CBM, or claim of substrate specificity.
"""
from pathlib import Path
import gzip,csv,hashlib,re,json,time,sys
version=sys.argv[1] if len(sys.argv)>1 else "14"
suffix="" if version=="14" else "_V"+version
import pyhmmer
A=pyhmmer.easel.Alphabet.amino()
def parse(f):
 seq=[];h=None
 for l in f:
  if l.startswith('>'):
   if h is not None:yield h,''.join(seq).upper()
   h=l[1:].split()[0];seq=[]
  else:seq.append(l.strip())
 if h is not None:yield h,''.join(seq).upper()
seqs={};mapping=[];invalid=[]
def add(kind,acc,id,aa):
 aa=aa.rstrip('*')
 if not aa or re.search('[^ACDEFGHIKLMNPQRSTVWYBXZJUO]',aa):
  invalid.append((kind,acc,id,len(aa)));return
 s=hashlib.sha256(aa.encode()).hexdigest()
 if s not in seqs:seqs[s]=aa
 mapping.append((kind,acc,id,s,len(aa)))
with gzip.open('predictions_all.faa.gz','rt') as f:
 for gid,aa in parse(f):add('predicted',gid.split('|')[0],gid,aa)
for p in sorted(Path('deposited').glob('*.faa')):
 with p.open() as f:
  for gid,aa in parse(f):add('deposited',p.stem,gid,aa)
with gzip.open(f'protein_hash_crosswalk{suffix}.csv.gz','wt') as f:
 w=csv.writer(f);w.writerow(['kind','acc','protein_or_gene_id','protein_hash','length_aa']);w.writerows(mapping)
with open(f'invalid_proteins{suffix}.csv','w') as f:
 w=csv.writer(f);w.writerow(['kind','acc','protein_or_gene_id','length']);w.writerows(invalid)
block=pyhmmer.easel.DigitalSequenceBlock(A)
for s,aa in seqs.items():block.append(pyhmmer.easel.TextSequence(name=s.encode(),sequence=aa).digitize(A))
print('Unique sequences',len(seqs),'rows',len(mapping),'invalid',len(invalid),flush=True)
del seqs,mapping
with pyhmmer.plan7.HMMFile(f'dbCAN_V{version}_GH_CE_PL_AA.hmm') as h:models=list(h)
def dec(x):return x.decode() if isinstance(x,bytes) else x
def fam(h):return re.match(r'^(GH|CE|PL|AA)\d+',dec(h.name)).group()
models.sort(key=lambda h: (0 if fam(h) in ['GH151','GH106'] else 1 if fam(h) in ['GH29','GH95','GH13','GH42','GH78','GH43'] else 2,h.name))
start=time.monotonic();n=0
with gzip.open(f'cazy_hmm_domain_hits{suffix}.csv.gz','wt') as f:
 w=csv.writer(f);w.writerow(['protein_hash','model','family','full_E','full_score','domain_iE','domain_score','profile_len','hmm_from','hmm_to','target_from','target_to','profile_coverage'])
 for i,hits in enumerate(pyhmmer.hmmer.hmmsearch(models,block,cpus=6,E=1e-10,domE=1e-10,Z=len(block)),1):
  for hit in hits:
   if not hit.reported:continue
   for d in hit.domains:
    if not d.reported:continue
    a=d.alignment;cov=(a.hmm_to-a.hmm_from+1)/hits.query.M
    if d.i_evalue<=1e-10 and cov>=.35:
     w.writerow([dec(hit.name),dec(hits.query.name),fam(hits.query),hit.evalue,hit.score,d.i_evalue,d.score,hits.query.M,a.hmm_from,a.hmm_to,a.target_from,a.target_to,cov]);n+=1
  if i<=12 or i%25==0:print('models',i,'/',len(models),'last',dec(hits.query.name),'hits',n,'seconds',round(time.monotonic()-start,1),flush=True);f.flush()
receipt={'dbCAN_version':version,'unique_sequences':len(block),'models':len(models),'reported_domains':n,'screen_full_E':1e-10,'screen_domain_iE':1e-10,'screen_profile_cov':.35,'stringent_full_E':1e-15,'stringent_domain_iE':1e-15,'stringent_profile_cov':.70,'Z':len(block),'elapsed_seconds':time.monotonic()-start,'pyhmmer_version':pyhmmer.__version__}
Path(f'hmm_scan_receipt{suffix}.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
