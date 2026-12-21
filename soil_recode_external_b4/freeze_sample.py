import urllib.request,urllib.parse,json,csv,hashlib,concurrent.futures,time,gzip
from pathlib import Path
import pandas as pd
D=Path('inventory');D.mkdir(exist_ok=True)
seed='soil-recode-b4-v1'
proj=pd.read_csv('project_sources.csv')
def fetch(u,timeout=60):
 for n in range(3):
  try:
   with urllib.request.urlopen(u,timeout=timeout) as r:return r.read()
  except Exception:
   if n==2:raise
   time.sleep(2+n)
def one(r):
 p=r.project;u="https://www.ebi.ac.uk/ena/portal/api/search?"+urllib.parse.urlencode({"result":"assembly","query":f'study_accession="{p}"',"fields":"assembly_accession,study_accession,scientific_name","format":"tsv","limit":0})
 rec=[];method='ENA';error='';total=None;trunc=False
 try:
  b=fetch(u)
  (D/f'{p}.tsv.gz').write_bytes(gzip.compress(b))
  d=pd.read_csv(D/f'{p}.tsv.gz',sep='\t',dtype=str)
  rec=[(a.split('.')[0],s) for a,s in zip(d.assembly_accession.fillna(''),d.scientific_name.fillna('')) if a.startswith('GCA_')]
 except Exception as e:error=repr(e)
 if not rec:
  method='NCBI_fallback';data=[];token=None
  try:
   while True:
    u2=f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/bioproject/{p}/dataset_report?"+urllib.parse.urlencode({'page_size':1000,**({'page_token':token} if token else {})})
    j=json.loads(fetch(u2));total=j.get('total_count');data+=j.get('reports',[])
    token=j.get('next_page_token')
    if not token or len(data)>=5000:break
   trunc=bool(token);(D/f'{p}.json.gz').write_bytes(gzip.compress(json.dumps(data).encode()))
   rec=[(x['accession'].split('.')[0],x['organism']['organism_name']) for x in data if x['accession'].startswith('GCA_')]
  except Exception as e:error+='; '+repr(e)
 rec=dict(rec); ranks=sorted(rec,key=lambda acc:hashlib.sha256(f'{seed}|{acc}'.encode()).hexdigest())
 selected=[dict(project=p,study_group=r.group,environment=r.environment,base_acc=a,organism_ENA=rec[a],sample_rank=i+1,sample_hash=hashlib.sha256(f'{seed}|{a}'.encode()).hexdigest(),inventory_method=method) for i,a in enumerate(ranks[:25])]
 print(p,'eligible',len(ranks),'selected',len(selected),'method',method,'error',error,flush=True)
 return dict(project=p,group=r.group,inventory_method=method,inventory_n=len(ranks),selected_n=len(selected),total_NCBI=total,truncated=trunc,error=error,source_url=u), selected
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex: rr=list(ex.map(one,proj.itertuples()))
pd.DataFrame([r[0] for r in rr]).to_csv('project_inventory_summary.csv',index=False)
pd.DataFrame([x for r in rr for x in r[1]]).to_csv('frozen_sample.csv',index=False)
