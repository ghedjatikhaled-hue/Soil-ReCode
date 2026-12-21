"""Independent annotation comparator: exact contig sequence matches within 6 assembly pairs."""
from pathlib import Path
from collections import defaultdict
import pandas as pd,urllib.request,zipfile,io,hashlib,json,time,concurrent.futures
from urllib.parse import unquote
from Bio.Seq import Seq
P=Path('paired_sequences');P.mkdir(exist_ok=True)
d=pd.read_csv('negev_project_phase_audit.csv')
g=d[d.database.eq('GenBank') & d.paired_accession.fillna('').str.startswith('GCF_')]
ids=list(g.acc)+list(g.paired_accession)
def batch(group):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type=GENOME_FASTA,PROT_FASTA'
 for i in range(3):
  try:
   with urllib.request.urlopen(u,timeout=100) as r:b=r.read()
   got=[]
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    for f in z.namelist():
     acc=next((a for a in group if a in f.split('/')),None)
     if not acc:continue
     typ='fna' if f.endswith('_genomic.fna') else 'faa' if f.endswith('protein.faa') else None
     if not typ:continue
     raw=z.read(f);(P/f'{acc}.{typ}').write_bytes(raw)
     got.append(dict(acc=acc,type=typ,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
   print('download',len(group),len(got),'entries',len(b),'bytes',flush=True)
   return dict(url=u,bytes=len(b),receipt=got)
  except Exception as e:
   if i==2:raise
   time.sleep(2+i)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:rs=list(ex.map(batch,[ids[i:i+4] for i in range(0,len(ids),4)]))
Path('paired_sequence_receipt.json').write_text(json.dumps(rs,indent=2))
def parse_fasta(f):
 d={}
 for r in f.read_text().split('>')[1:]:
  h,*x=r.splitlines();d[h.split()[0]]=''.join(x).upper()
 return d
def parse_gff(acc):
 f=Path('negev_gff')/f'{acc}.gff';dd=[]
 for row in f.open():
  x=row.rstrip('\n').split('\t')
  if len(x)!=9 or x[2]!='CDS':continue
  a={k:unquote(v) for k,v in (x.split('=',1) for x in x[8].split(';') if '=' in x)}
  dd.append(dict(contig=x[0],start=int(x[3]),end=int(x[4]),strand=x[6],phase=x[7],pseudo=a.get('pseudo')=='true',partial=a.get('partial')=='true',protein_id=a.get('protein_id',''),locus=a.get('locus_tag',''),feature_id=a.get('ID',''),product=a.get('product',''),note=a.get('Note',''),exception=bool(a.get('exception') or a.get('transl_except'))))
 return pd.DataFrame(dd)
def digest(x):return hashlib.sha256(x.encode()).hexdigest()
out=[];summary=[];cm=[]
for z in g.itertuples():
 ca,cf=z.acc,z.paired_accession
 da,df=parse_fasta(P/f'{ca}.fna'),parse_fasta(P/f'{cf}.fna')
 prot=parse_fasta(P/f'{cf}.faa')
 ha=defaultdict(list);hf=defaultdict(list)
 for k,v in da.items():ha[digest(v)].append(k)
 for k,v in df.items():hf[digest(v)].append(k)
 # Only same orientation, exact byte sequence, unique hash in both assemblies. Duplicates excluded.
 match={v[0]:hf[h][0] for h,v in ha.items() if len(v)==1 and len(hf[h])==1}
 for a,b in match.items():cm.append(dict(genbank=ca,refseq=cf,gca_contig=a,gcf_contig=b,nt=len(da[a]),sha256=digest(da[a])))
 A,B=parse_gff(ca),parse_gff(cf)
 A['multipart']=A.feature_id.duplicated(keep=False);B['multipart']=B.feature_id.duplicated(keep=False)
 M=B[~B.multipart].groupby(['contig','start','end','strand'])
 p=A[A.pseudo&A.phase.isin(['1','2'])&~A.multipart&~A.exception]
 p=p[p.contig.isin(match)]
 n_exact=0;n_verified=0;stats=defaultdict(int)
 for x in p.itertuples():
  s=da[x.contig];start,end=x.start,x.end
  if not(1<=start<=end<=len(s)):continue
  if start<=30 or len(s)-end<30:continue
  nt=s[start-1:end]
  if x.strand=='-':nt=str(Seq(nt).reverse_complement())
  try:aa=str(Seq(nt).translate(table=11,cds=True))
  except Exception:continue
  stats['full_ORF_phase0']+=1
  key=(match[x.contig],start,end,x.strand)
  try:rr=M.get_group(key)
  except KeyError:continue
  if len(rr)!=1:continue
  y=rr.iloc[0];n_exact+=1
  ok=(not y.pseudo and not y.partial and not y.exception and y.phase=='0' and bool(y.protein_id) and prot.get(y.protein_id,'').rstrip('*')==aa)
  n_verified+=int(ok)
  out.append(dict(genbank=ca,refseq=cf,gca_contig=x.contig,gcf_contig=key[0],start=start,end=end,strand=x.strand,gca_locus=x.locus,gca_phase=x.phase,gca_note=x.note,gcf_locus=y.locus,gcf_phase=y.phase,gcf_product=y['product'],gcf_protein_id=y.protein_id,gcf_pseudo=bool(y.pseudo),aa_len=len(aa),refseq_export_exact_protein=ok))
 summary.append(dict(genbank=ca,refseq=cf,isolate=z.isolate,gca_contigs=len(da),gcf_contigs=len(df),identical_unique_contigs=len(match),gca_nt=sum(map(len,da.values())),gcf_nt=sum(map(len,df.values())),identical_nt=sum(len(da[k]) for k in match),gca_pseudo_phase_nonzero_on_matched_contigs=len(p),interior_full_phase0_ORF=stats['full_ORF_phase0'],same_coords_in_RefSeq=n_exact,refseq_export_exact_protein=n_verified))
 print(ca,cf,summary[-1],flush=True)
pd.DataFrame(cm).to_csv('paired_exact_contig_crosswalk.csv',index=False)
pd.DataFrame(summary).to_csv('paired_refseq_recovery_summary.csv',index=False)
pd.DataFrame(out).to_csv('paired_refseq_exact_CDS_evidence.csv.gz',index=False)
