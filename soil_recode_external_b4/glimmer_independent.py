"""Orthogonal caller execution: Glimmer3 ICM trained only on long, non-overlapping
six-frame ORFs from the input DNA. No annotation/Pyrodigal used in training."""
import gzip, pathlib, subprocess, pandas as pd, itertools, hashlib, concurrent.futures
from Bio.Seq import Seq
from Bio import SeqIO
D=pathlib.Path('glimmer');D.mkdir(exist_ok=True);B=pathlib.Path('glimmer_vendor/usr/lib/tigr-glimmer').resolve()
ids=['GCA_902806095.1','GCA_902806085.1','GCA_902805975.1','GCA_036519935.1']
starts={'ATG','GTG','TTG'};stop={'TAA','TAG','TGA'}
candidates=pd.read_csv('../soil_recode_reannotation_b3/prioritized_candidates.csv')
def dna(a):
 p=pathlib.Path('dna')/f'{a}.fna.gz'
 f=gzip.open(p,'rt') if p.exists() else open(pathlib.Path('../soil_recode_taxonomy_b2/genomes')/f'{a}.fna')
 with f:return {r.id:str(r.seq).upper() for r in SeqIO.parse(f,'fasta')}
def seqorfs(s):
 out=[]
 for strand,ss in [('+',s),('-',str(Seq(s).reverse_complement()))]:
  for frame in range(3):
   st=None
   for p in range(frame,len(s)-2,3):
    c=ss[p:p+3]
    if c in stop or any(i not in 'ACGT' for i in c):
     if st is not None and c in stop and p+3-st>=750 and st>30 and p+3<len(ss)-30:
      a,b=(st+1,p+3) if strand=='+' else (len(s)-p-2,len(s)-st)
      out.append((a,b,strand,ss[st:p]))
     st=None
    elif st is None and c in starts:st=p
 # longest first, exclude training overlaps
 picked=[]
 for o in sorted(out,key=lambda x:-(x[1]-x[0])):
  if all(o[1]<a or o[0]>b for a,b,*_ in picked):picked.append(o)
 return picked
def run(a):
 seq=dna(a);p=D/a;p.mkdir(exist_ok=True)
 training=[]
 with (p/'genome.fna').open('w') as f:
  for k,s in seq.items():
   f.write('>'+k+'\n'+s+'\n');training += [(k,o) for o in seqorfs(s)]
 with (p/'training.fna').open('w') as f:
  for i,(k,(lo,hi,st,s)) in enumerate(training):f.write(f'>training_{i}|{k}|{lo}|{hi}|{st}\n{s}\n')
 if len(training)<30:raise RuntimeError('insufficient independent long ORFs')
 with (p/'training.fna').open('rb') as fin,(p/'build.log').open('wb') as log:subprocess.run([str(B/'build-icm'),str(p/'model.icm')],stdin=fin,stdout=log,stderr=subprocess.STDOUT,check=True)
 with (p/'predict.log').open('wb') as log:subprocess.run([str(B/'glimmer3'),'-l','-z','11','-g','90',str(p/'genome.fna'),str(p/'model.icm'),str(p/'out')],stdout=log,stderr=subprocess.STDOUT,check=True)
 preds=[];k=None
 for l in (p/'out.predict').open():
  if l.startswith('>'):k=l[1:].split()[0];continue
  v=l.split()
  if len(v)<5:continue
  lo,hi=int(v[1]),int(v[2]);strand='+' if int(v[3])>0 else '-'
  lo,hi=min(lo,hi),max(lo,hi)
  if not 1<=lo<=hi<=len(seq[k]):continue
  raw=seq[k][lo-1:hi];raw=raw if strand=='+' else str(Seq(raw).reverse_complement())
  valid=raw[:3] in starts and raw[-3:] in stop and len(raw)%3==0 and not any(raw[j:j+3] in stop for j in range(3,len(raw)-3,3)) and set(raw)<=set('ACGT')
  preds.append(dict(acc=a,contig=k,start=lo,end=hi,strand=strand,score=float(v[4]),strict_full_ORF=valid))
 pred=pd.DataFrame(preds);pred.to_csv(p/'predictions.csv.gz',index=False);s=set(zip(pred[pred.strict_full_ORF].contig,pred[pred.strict_full_ORF].start,pred[pred.strict_full_ORF].end,pred[pred.strict_full_ORF].strand))
 q=pathlib.Path('sequence_evidence')/f'{a}.csv.gz';matches=0;phase0=0
 if q.exists():
  w=pd.read_csv(q);w['glimmer_exact']=w.apply(lambda r:(r.contig,r.start,r.end,r.strand) in s,axis=1);w['both_callers_exact']=w.phase0_orf_and_pyrodigal & w.glimmer_exact;w.to_csv(p/'pseudo_nonzero_glimmer_confirmation.csv.gz',index=False);matches=w.both_callers_exact.sum();phase0=w.phase0_full_ORF.sum()
 rows=[]
 for r in candidates[candidates.acc==a].itertuples():
  d=pred[(pred.contig==r.contig)&(pred.strand==r.strand)&(pred.end>=r.start)&(pred.start<=r.end)].copy()
  best=0
  if not d.empty:
   d['overlap']=d[['end']].min(axis=1).clip(upper=r.end)-d[['start']].max(axis=1).clip(lower=r.start)+1;best=d.overlap.max()
  rows.append(dict(gene_id=r.gene_id,family=r.family,glimmer_exact=(r.contig,r.start,r.end,r.strand) in s,best_overlap_nt=best,original_length=r.end-r.start+1))
 print(a,len(training),len(pred),sum(pred.strict_full_ORF),phase0,matches,rows,flush=True)
 return dict(acc=a,training_ORFs=len(training),glimmer_predictions=len(pred),glimmer_complete_common_start=int(sum(pred.strict_full_ORF)),strict_phase0_pseudo=phase0,both_callers_exact=matches),rows
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:r=list(ex.map(run,ids))
pd.DataFrame([x[0] for x in r]).to_csv('glimmer_summary.csv',index=False);pd.DataFrame([y for x in r for y in x[1]]).to_csv('glimmer_prioritized_candidates.csv',index=False)
