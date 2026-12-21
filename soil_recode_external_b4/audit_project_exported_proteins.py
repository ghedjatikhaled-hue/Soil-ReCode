"""Archive protein strings for every original GenBank MAG; compare to sequence-derived
phase0 vs submitted phase. Single-segment explicit table11, interior, no exception."""
import pandas as pd,gzip,urllib.request,zipfile,io,hashlib,time,concurrent.futures
from pathlib import Path
from Bio.Seq import Seq
from Bio.Data import CodonTable
from Bio import SeqIO
from urllib.parse import unquote
from collections import Counter
D=Path('original_proteins');D.mkdir(exist_ok=True);O=Path('exported_evidence');O.mkdir(exist_ok=True)
ids=pd.read_csv('sequence_phase_summary.csv').query("group=='discovery'").acc.to_list()
def batch(group):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type=PROT_FASTA'
 for n in range(3):
  try:
   with urllib.request.urlopen(u,timeout=100) as r:b=r.read()
   z=zipfile.ZipFile(io.BytesIO(b));got=[]
   for f in z.namelist():
    if not f.endswith('protein.faa'):continue
    a=next((a for a in group if a in f.split('/')),None)
    if a:
     raw=z.read(f);(D/f'{a}.faa.gz').write_bytes(gzip.compress(raw,compresslevel=4));got.append(dict(acc=a,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw)))
   print('protein files',len(group),len(got),flush=True);return dict(url=u,retained=got,archive_sha256=hashlib.sha256(b).hexdigest())
  except Exception as e:
   if n==2:return dict(url=u,error=repr(e),retained=[])
   time.sleep(2+n)
import json
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:receipts=list(ex.map(batch,[ids[i:i+10] for i in range(0,len(ids),10)]))
Path('original_protein_receipts.json').write_text(json.dumps(receipts,indent=2))
starts=set(CodonTable.unambiguous_dna_by_id[11].start_codons);stop=set(CodonTable.unambiguous_dna_by_id[11].stop_codons)
def audit(acc):
 p=D/f'{acc}.faa.gz'
 if not p.exists():return dict(acc=acc,status='missing_protein')
 with gzip.open(p,'rt') as f:prot={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(f,'fasta')}
 with gzip.open(Path('dna')/f'{acc}.fna.gz','rt') as f:dna={r.id:r.seq for r in SeqIO.parse(f,'fasta')}
 gf=Path('../soil_recode_reannotation_b3/negev_gff')/f'{acc}.gff';features=[];nc=Counter();pc=Counter()
 for l in gf.open():
  x=l.rstrip().split('\t')
  if len(x)!=9 or x[2]!='CDS' or x[7] not in ['0','1','2']:continue
  a={k:unquote(v) for k,v in (a.split('=',1) for a in x[8].split(';') if '=' in a)}
  features.append((x[0],int(x[3]),int(x[4]),x[6],int(x[7]),a));nc[a.get('ID','')]+=1;pc[a.get('Parent','')]+=1
 n=Counter();o=[]
 for contig,lo,hi,strand,ph,a in features:
  if ph==0 or a.get('pseudo')=='true':continue
  n['nonpseudo_nonzero_CDS']+=1
  pid=a.get('protein_id','')
  if not pid or pid not in prot:continue
  n['exported_protein_found']+=1
  if not a.get('ID') or nc[a['ID']]!=1 or (a.get('Parent') and pc[a['Parent']]!=1) or a.get('transl_table')!='11' or a.get('exception') or a.get('transl_except'):continue
  s=dna.get(contig)
  if s is None or lo<=30 or hi>len(s)-30 or hi<lo:continue
  s=s[lo-1:hi];s=s if strand=='+' else s.reverse_complement()
  if set(str(s))-set('ACGT'):continue
  try:p0=str(s.translate(table=11,cds=True))
  except Exception:continue
  n['eligible_phase0_full_ORF']+=1
  t=s[ph:];t=t[:len(t)//3*3];lit=str(t.translate(table=11)).rstrip('*');litM='M'+lit[1:] if len(lit) and str(t[:3]) in starts else lit
  pp=prot[pid];m0=pp==p0;mp=pp in (lit,litM);n['export_matches_phase0']+=m0;n['export_matches_declared_phase']+=mp;n['neither_match']+=not m0 and not mp
  o.append(dict(acc=acc,contig=contig,start=lo,end=hi,strand=strand,locus=a.get('locus_tag',''),protein_id=pid,phase=ph,phase0_length_aa=len(p0),export_length_aa=len(pp),export_matches_phase0=m0,export_matches_declared_phase=mp,phase0_sha256=hashlib.sha256(p0.encode()).hexdigest(),export_sha256=hashlib.sha256(pp.encode()).hexdigest()))
 if o:pd.DataFrame(o).to_csv(O/f'{acc}.csv.gz',index=False)
 return dict(acc=acc,status='ok',**n)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:r=list(ex.map(audit,ids))
f=pd.DataFrame(r).fillna(0);f.to_csv('projectwide_exported_protein_audit.csv',index=False);print(f.select_dtypes('number').sum().to_dict(),flush=True);print(f.status.value_counts().to_dict(),flush=True)
