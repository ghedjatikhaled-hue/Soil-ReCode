"""Study-wide diagnostic, NOT 96 independent studies: freeze all GenBank records + paired RefSeq."""
import urllib.request,io,zipfile,hashlib,json,collections,concurrent.futures,time,re,csv
from pathlib import Path
import pandas as pd
R=json.load(open('../soil_recode_batch4/negev_complete_assembly_report.json'))['reports']
P=Path('negev_gff');P.mkdir(exist_ok=True)
ids=[r['accession'] for r in R];assert sum(x.startswith('GCA_') for x in ids)==96 and sum(x.startswith('GCF_') for x in ids)==6
def batch(group):
 # NCBI Datasets multi-accession comma path
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type=GENOME_GFF'
 for k in range(3):
  try:
   with urllib.request.urlopen(u,timeout=120) as r:b=r.read()
   got=[]
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    for x in z.namelist():
     if not x.endswith('.gff'):continue
     acc=next((a for a in group if a in x.split('/')),None)
     if acc is None:continue
     data=z.read(x);(P/f'{acc}.gff').write_bytes(data);got.append(dict(acc=acc,bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
   print('batch',len(group),'retained',len(got),'compressed bytes',len(b),flush=True)
   return dict(url=u,archive_bytes=len(b),archive_sha256=hashlib.sha256(b).hexdigest(),retained=got,missing=[x for x in group if x not in {r['acc'] for r in got}])
  except Exception as e:
   if k==2: print('FAILED',group,repr(e),flush=True);return dict(url=u,retained=[],missing=group,error=repr(e))
   time.sleep(2+k)
groups=[ids[i:i+10] for i in range(0,len(ids),10)]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:receipt=list(ex.map(batch,groups))
missing=[a for r in receipt for a in r['missing']]
if missing:
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:receipt+=list(ex.map(batch,[[a] for a in missing]))
Path('negev_gff_receipts.json').write_text(json.dumps(receipt,indent=2))
o=[]
for r in R:
 acc=r['accession'];f=P/f'{acc}.gff'
 if not f.exists():o.append(dict(acc=acc,status='missing'));continue
 n=0;phase_mod=0;ps=0;nz=0;psnz=0;strand_counts=collections.Counter();strand_matches=collections.Counter();providers=collections.Counter()
 for l in f.open():
  x=l.rstrip('\n').split('\t')
  if len(x)!=9 or x[2]!='CDS' or x[7] not in ['0','1','2']:continue
  st,en,phase=int(x[3]),int(x[4]),int(x[7]);pseudo='pseudo=true' in x[8]
  n+=1;phase_mod+=phase==st%3;ps+=pseudo;nz+=phase!=0;psnz+=pseudo and phase!=0
  strand_counts[x[6]]+=1;strand_matches[x[6]]+=phase==st%3;providers[x[1]]+=1
 o.append(dict(acc=acc,isolate=r['organism'].get('infraspecific_names',{}).get('isolate',''),database='GenBank' if acc.startswith('GCA') else 'RefSeq',paired_accession=r.get('paired_accession',''),organism=r['organism']['organism_name'],status='ok',CDS_numeric_phase=n,phase_equals_start_mod3=phase_mod,phase_fraction=phase_mod/n if n else None,pseudo_CDS=ps,nonzero_phase=nz,pseudo_nonzero=psnz,plus_CDS=strand_counts['+'],plus_match=strand_matches['+'],minus_CDS=strand_counts['-'],minus_match=strand_matches['-'],sources=str(dict(providers))))
d=pd.DataFrame(o);d.to_csv('negev_project_phase_audit.csv',index=False)
print(d.groupby('database')[['CDS_numeric_phase','phase_equals_start_mod3','pseudo_CDS','nonzero_phase','pseudo_nonzero']].agg('sum').to_string(),flush=True)
print(d.groupby('database').phase_fraction.describe().to_string(),flush=True)
