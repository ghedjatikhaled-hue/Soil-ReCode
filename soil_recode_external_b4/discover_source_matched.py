"""Secondary exploratory source-matched selection. Freeze metadata before scanning GFFs."""
import urllib.request,urllib.parse,hashlib,json,gzip,concurrent.futures,time
from pathlib import Path
import pandas as pd
D=Path('source_inventory');D.mkdir(exist_ok=True)
q='soil[All Fields] AND "has annotation"[Filter] AND "derived from metagenome"[All Fields]'
def fetch(url):
 for j in range(3):
  try:
   with urllib.request.urlopen(url,timeout=60) as r:return r.read()
  except Exception:
   if j==2:raise
   time.sleep(2+j)
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+urllib.parse.urlencode(dict(db='assembly',term=q,retmax=10000,retmode='json'))
raw=fetch(u);(D/'esearch.json').write_bytes(raw);j=json.loads(raw)['esearchresult'];ids=j['idlist'];print('hits',j['count'],'UIDs',len(ids),flush=True)
def get(group):
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode(dict(db='assembly',id=','.join(group),retmode='json'))
 b=fetch(u);(D/(group[0]+'.json.gz')).write_bytes(gzip.compress(b));j=json.loads(b)['result']
 print('esummary',len(j['uids']),flush=True);return [j[x] for x in j['uids']]
# conservative batching; max 2 concurrent
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex: lists=list(ex.map(get,[ids[i:i+80] for i in range(0,len(ids),80)]))
r=[]
for x in [v for l in lists for v in l]:
 syn=x.get('synonym',{});projects=x.get('gb_bioprojects',[])
 for p in projects[:1] or [{}]:
  r.append(dict(uid=x.get('uid'),assembly=x.get('assemblyaccession'),GCA=syn.get('genbank',''),GCF=syn.get('refseq',''),project=p.get('bioprojectaccn',''),organism=x.get('organism',''),submitter=x.get('submitterorganization',''),annotation_name=x.get('annotationname',''),annotation_date=x.get('annotationdate',''),genbank_ftp=x.get('ftppath_genbank',''),refseq_ftp=x.get('ftppath_refseq',''),bio_sample=x.get('biosampleaccn',''),seq_status=x.get('assemblystatus','')))
d=pd.DataFrame(r);d.to_csv('source_inventory_annotated_soil_terms.csv',index=False);print('rows',len(d),'projects',d.project.nunique(),flush=True)
print(d.groupby(['project','annotation_name']).size().sort_values(ascending=False).head(35).to_string(),flush=True)
print(d[d.GCA.str.startswith('GCA_9')].groupby(['project','annotation_name']).size().sort_values(ascending=False).head(45).to_string(),flush=True)
