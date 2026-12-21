import pandas as pd, json,gzip,urllib.request,hashlib,zipfile,io,time,concurrent.futures
from pathlib import Path
from urllib.parse import unquote
from collections import defaultdict,Counter
from Bio.Seq import Seq
D=Path('paired_external');D.mkdir(exist_ok=True)
x=pd.read_csv('external_phase_audit.csv',keep_default_na=False)
refs=set(x[(x.database=='RefSeq')&(x.status=='eligible')].acc)
pairs=[dict(gca=r.acc,gcf=r.paired_acc,project=r.project,group='external_PGAP') for r in x[(x.database=='GenBank')&(x.status=='eligible')&x.paired_acc.isin(refs)].itertuples()]
v=pd.read_csv('vienna_control_frozen.csv',keep_default_na=False)
pairs += [dict(gca=r.GCA,gcf=r.GCF,project=r.project,group='Vienna_EMBL') for r in v.itertuples() if r.GCF]
pd.DataFrame(pairs).to_csv('external_paired_panel.csv',index=False)
# DNA panel has GCA/GCF for PGAP; fetch Vienna DNA and RefSeq proteins for all.
def download(group,types):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type='+types
 for k in range(3):
  try:
   with urllib.request.urlopen(u,timeout=120) as r:b=r.read()
   z=zipfile.ZipFile(io.BytesIO(b));items=[]
   for p in z.namelist():
    a=next((a for a in group if a in p.split('/')),None)
    t='fna' if p.endswith('_genomic.fna') else 'faa' if p.endswith('protein.faa') else None
    if a and t:
     data=z.read(p);(D/f'{a}.{t}.gz').write_bytes(gzip.compress(data,compresslevel=4));items.append({'acc':a,'type':t,'sha256':hashlib.sha256(data).hexdigest(),'bytes':len(data)})
   print('paired',types,len(group),len(items),flush=True);return dict(url=u,items=items,archive_sha256=hashlib.sha256(b).hexdigest())
  except Exception as e:
   if k==2:return dict(url=u,error=repr(e),items=[])
   time.sleep(2+k)
vi=list(dict.fromkeys([r[k] for r in pairs if r['group']=='Vienna_EMBL' for k in ('gca','gcf')]))
cf=[r['gcf'] for r in pairs]
jobs=[(vi[i:i+6],'GENOME_FASTA') for i in range(0,len(vi),6)]+[(cf[i:i+8],'PROT_FASTA') for i in range(0,len(cf),8)]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:res=list(ex.map(lambda u:download(*u),jobs))
Path('external_pair_receipts.json').write_text(json.dumps(res,indent=2))
def fasta(acc,t):
 p=D/f'{acc}.{t}.gz'
 if not p.exists():p=Path('dna')/f'{acc}.{t}.gz'
 d={}
 with gzip.open(p,'rt') as f:
  h=None;ss=[]
  for l in f:
   if l.startswith('>'):
    if h:d[h]=''.join(ss).upper()
    h=l[1:].split()[0];ss=[]
   else:ss.append(l.strip())
  if h:d[h]=''.join(ss).upper()
 return d
def annot(a):
 p=Path('gff')/f'{a}.gff.gz'
 if not p.exists():p=Path('vienna_gff')/f'{a}.gff.gz'
 out=[];c=Counter()
 with gzip.open(p,'rt') as f:
  for l in f:
   x=l.rstrip().split('\t')
   if len(x)!=9 or x[2]!='CDS' or x[7] not in ('0','1','2'):continue
   q={k:unquote(v) for k,v in (a.split('=',1) for a in x[8].split(';') if '=' in a)}
   out.append(dict(contig=x[0],start=int(x[3]),end=int(x[4]),strand=x[6],phase=int(x[7]),pseudo=q.get('pseudo')=='true',locus=q.get('locus_tag',''),pid=q.get('protein_id',''),fid=q.get('ID',''),table=q.get('transl_table',''),exception=bool(q.get('exception') or q.get('transl_except'))));c[q.get('ID','')]+=1
 for r in out:r['single']=bool(r['fid']) and c[r['fid']]==1
 return out
results=[]
for r in pairs:
 try:
  ca,cf=r['gca'],r['gcf'];a,b=fasta(ca,'fna'),fasta(cf,'fna');prot=fasta(cf,'faa');ga,gf=annot(ca),annot(cf)
  sha=lambda s:hashlib.sha256(s.encode()).hexdigest()
  x,y=defaultdict(list),defaultdict(list)
  for k,s in a.items():x[sha(s)].append(k)
  for k,s in b.items():y[sha(s)].append(k)
  cross={i[0]:y[h][0] for h,i in x.items() if len(i)==1 and len(y.get(h,[]))==1}
  keys=defaultdict(list)
  for t in gf:keys[(t['contig'],t['start'],t['end'],t['strand'])].append(t)
  n=Counter()
  for t in ga:
   if t['pseudo']:n['GCA_pseudo_rows']+=1
   if not t['pseudo'] or t['phase']==0 or t['contig'] not in cross or not t['single'] or t['table']!='11' or t['exception']:continue
   n['pseudo_nonzero_single_on_identical_contigs']+=1
   s=a[t['contig']];i,j=t['start'],t['end']
   if i<=30 or j>len(s)-30 or j<i:continue
   s=Seq(s[i-1:j]);s=s.reverse_complement() if t['strand']=='-' else s
   try:aa=str(s.translate(table=11,cds=True))
   except Exception:continue
   if set(str(s))-set('ACGT'):continue
   n['phase0_full_ORF']+=1
   l=keys[(cross[t['contig']],i,j,t['strand'])]
   if len(l)!=1:continue
   q=l[0]
   if q['phase']==0 and not q['pseudo'] and q['single'] and q['table']=='11' and not q['exception'] and q['pid'] in prot and prot[q['pid']]==aa:n['exact_RefSeq_exported_protein']+=1
  o=dict(**r,status='ok',GCA_contigs=len(a),GCF_contigs=len(b),identical_unique_contigs=len(cross),GCA_nt=sum(map(len,a.values())),GCF_nt=sum(map(len,b.values())),identical_nt=sum(len(a[k]) for k in cross),whole_sequence_set_identical=len(a)==len(b)==len(cross),GCA_CDS_rows=len(ga),GCF_CDS_rows=len(gf),GCF_pseudo_rows=sum(t['pseudo'] for t in gf),GCA_pseudo_rows=n['GCA_pseudo_rows'],pseudo_nonzero_single_on_identical_contigs=n['pseudo_nonzero_single_on_identical_contigs'],phase0_full_ORF=n['phase0_full_ORF'],exact_RefSeq_exported_protein=n['exact_RefSeq_exported_protein'])
 except Exception as e:o=dict(**r,status='error',error=repr(e))
 results.append(o);print(o,flush=True)
pd.DataFrame(results).to_csv('external_paired_recovery_summary.csv',index=False)
