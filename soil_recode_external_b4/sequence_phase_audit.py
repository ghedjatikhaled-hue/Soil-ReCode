"""Validate deposited genomic intervals rather than assuming a phase correction works.
Strict phase0 candidates require exact single CDS, explicit genetic code 11, no exception,
>30 nt from both contig edges, unambiguous bases, complete start/stop and no internal stop.
Algorithmic recovery is computational, NOT proof of expression or enzymatic activity.
"""
import pandas as pd, gzip,csv,hashlib,json,concurrent.futures,os
from pathlib import Path
from collections import Counter
from urllib.parse import unquote
from Bio.Data import CodonTable
import pyrodigal
from Bio.Seq import Seq
T=CodonTable.unambiguous_dna_by_id[11]
starts={x.encode() for x in T.start_codons};stops={x.encode() for x in T.stop_codons}
common_starts={b'ATG',b'GTG',b'TTG'}
comp=bytes.maketrans(b'ACGT',b'TGCA')
P=Path('sequence_evidence');P.mkdir(exist_ok=True)
D=pd.read_csv('DNA_panel.csv')
co=D.drop_duplicates('acc').set_index('acc')
def fasta(p):
 result={};name=None;buf=[]
 with gzip.open(p,'rb') as f:
  for l in f:
   if l.startswith(b'>'):
    if name is not None:result[name]=b''.join(buf).upper()
    name=l[1:].split()[0].decode();buf=[]
   else:buf.append(l.strip())
  if name is not None:result[name]=b''.join(buf).upper()
 return result
def gff(acc):
 p=Path('gff')/f'{acc}.gff.gz'
 f=gzip.open(p,'rt') if p.exists() else (Path('../soil_recode_reannotation_b3/negev_gff')/f'{acc}.gff').open()
 out=[]
 with f:
  for l in f:
   if l.startswith('##FASTA'):break
   x=l.rstrip('\n').split('\t')
   if len(x)!=9 or x[2]!='CDS' or x[7] not in ('0','1','2') or x[6] not in ('+','-'):continue
   a={k:unquote(v) for k,v in (a.split('=',1) for a in x[8].split(';') if '=' in a)}
   out.append((x[0],int(x[3]),int(x[4]),x[6],int(x[7]),a))
 return out
def valid(s):
 if len(s)<6 or len(s)%3 or s[:3] not in starts or s[-3:] not in stops:return False
 return not any(s[i:i+3] in stops for i in range(3,len(s)-3,3))
def predict(d):
 gf=pyrodigal.GeneFinder(meta=True,mask=True)
 o=set()
 for k,s in d.items():
  for g in gf.find_genes(s):
   if not g.partial_begin and not g.partial_end and g.translation_table==11:o.add((k,g.begin,g.end,'+' if g.strand==1 else '-'))
 return o
def run(acc):
 p=Path('dna')/f'{acc}.fna.gz'
 if not p.exists():return dict(acc=acc,status='missing_DNA')
 d=fasta(p); rows=gff(acc); c=Counter(a.get('ID','') for *_,a in rows);parent=Counter(a.get('Parent','') for *_,a in rows)
 # Discovery and controls run same independent execution of Pyrodigal meta model.
 pred=predict(d)
 n=Counter();out=[]
 for contig,lo,hi,strand,phase,a in rows:
  n['numeric_CDS']+=1
  pseudo=a.get('pseudo')=='true'
  n['pseudo_all']+=pseudo;n['pseudo_nonzero_all']+=pseudo and phase!=0
  if not a.get('ID') or c[a['ID']]!=1 or (a.get('Parent') and parent[a['Parent']]!=1):n['excluded_multi_or_missing_identifier']+=1;continue
  if a.get('transl_table')!='11':n['excluded_other_or_missing_table']+=1;continue
  if a.get('exception') or a.get('transl_except') or a.get('ribosomal_slippage'):n['excluded_exception']+=1;continue
  seq=d.get(contig)
  if seq is None or lo<=30 or hi>len(seq)-30 or hi<lo:n['excluded_boundary_or_missing']+=1;continue
  s=seq[lo-1:hi];s=s if strand=='+' else s.translate(comp)[::-1]
  if set(s)-set(b'ACGT'):n['excluded_ambiguous']+=1;continue
  k='pseudo_nonzero' if pseudo and phase!=0 else 'pseudo_zero' if pseudo else 'nonpseudo_nonzero' if phase!=0 else 'nonpseudo_zero'
  n[k+'_eligible']+=1
  zero=valid(s);declared=valid(s[phase:]);pred_exact=(contig,lo,hi,strand) in pred
  n[k+'_phase0_full_ORF']+=zero;n[k+'_declared_full_ORF']+=declared
  n[k+'_phase0_common_start']+=zero and s[:3] in common_starts
  n[k+'_phase0_ORF_and_Pyrodigal_exact']+=zero and pred_exact
  n[k+'_phase0_ORF_common_start_and_Pyrodigal_exact']+=zero and pred_exact and s[:3] in common_starts
  if pseudo and phase!=0:
   out.append(dict(acc=acc,contig=contig,start=lo,end=hi,strand=strand,locus=a.get('locus_tag',''),feature_id=a.get('ID',''),phase=phase,nt_length=len(s),phase0_full_ORF=zero,declared_full_ORF=declared,phase0_common_start=zero and s[:3] in common_starts,pyrodigal_exact=pred_exact,phase0_orf_and_pyrodigal=zero and pred_exact,partial=a.get('partial')=='true',protein_id=a.get('protein_id',''),start0=s[:3].decode(),stop0=s[-3:].decode(),sequence_sha256=hashlib.sha256(s).hexdigest()))
 frame=pd.DataFrame(out)
 if not frame.empty:frame.to_csv(P/f'{acc}.csv.gz',index=False)
 print(acc,'rows',n['numeric_CDS'],'pseudo-nonzero',n['pseudo_nonzero_all'],'eligible',n['pseudo_nonzero_eligible'],'full0',n['pseudo_nonzero_phase0_full_ORF'],'predicted',n['pseudo_nonzero_phase0_ORF_and_Pyrodigal_exact'],flush=True)
 return dict(acc=acc,status='ok',contigs=len(d),bases=sum(map(len,d.values())),pyrodigal_complete_calls=len(pred),**dict(n))
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:r=list(ex.map(run,co.index))
f=pd.DataFrame(r).fillna(0).merge(D.drop_duplicates('acc'),on='acc')
f.to_csv('sequence_phase_summary.csv',index=False)
cols=['numeric_CDS','pseudo_all','pseudo_nonzero_all','pseudo_nonzero_eligible','pseudo_nonzero_phase0_full_ORF','pseudo_nonzero_declared_full_ORF','pseudo_nonzero_phase0_ORF_and_Pyrodigal_exact','pseudo_nonzero_phase0_ORF_common_start_and_Pyrodigal_exact','nonpseudo_zero_eligible','nonpseudo_zero_phase0_full_ORF','nonpseudo_zero_phase0_ORF_and_Pyrodigal_exact']
print(f.groupby('group')[cols].sum().to_string(),flush=True)
print('discovery genome range',f[f.group=='discovery'][['pseudo_nonzero_phase0_full_ORF','pseudo_nonzero_phase0_ORF_and_Pyrodigal_exact']].agg(['min','max']).to_string(),flush=True)
