from pathlib import Path
import pandas as pd,urllib.request,json,zipfile,io,hashlib,time,concurrent.futures
d=pd.read_csv('analysis_cohort.csv');ids=d.loc[d.gff,'acc'].tolist()
P=Path('deposited');P.mkdir(exist_ok=True)
def get(acc):
 u=f'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download?include_annotation_type=PROT_FASTA'
 for k in range(3):
  try:
   if acc=='GCA_902806095.1':b=Path('../soil_recode_gene_pilot/rubrobacteraceae12_protein.faa').read_bytes();narch=None
   else:
    with urllib.request.urlopen(u,timeout=90) as r:raw=r.read()
    narch=len(raw)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
     fs=[n for n in z.namelist() if n.endswith('protein.faa')]
     if len(fs)!=1:raise ValueError('Proteins unavailable: '+str(z.namelist()))
     b=z.read(fs[0])
   if not b.startswith(b'>'):raise ValueError('Invalid fasta')
   p=P/f'{acc}.faa';p.write_bytes(b)
   res=dict(acc=acc,url=u,status='ok',file_bytes=len(b),proteins=b.count(b'\n>')+1,sha256=hashlib.sha256(b).hexdigest(),archive_bytes=narch)
   print(acc,res['proteins'],flush=True);return res
  except Exception as e:
   if k==2:
    print(acc,'ERROR',repr(e),flush=True);return dict(acc=acc,url=u,status='error',error=repr(e))
   time.sleep(2+k)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:r=list(pool.map(get,ids))
Path('deposited_protein_receipts.json').write_text(json.dumps(r,indent=2))
print('download succeeded',sum(x['status']=='ok' for x in r),'of',len(r),flush=True)
