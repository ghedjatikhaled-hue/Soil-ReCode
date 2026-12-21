import pandas as pd,urllib.request,zipfile,io,gzip,json,hashlib,concurrent.futures
from pathlib import Path
d=pd.read_csv('source_inventory_annotated_soil_terms.csv',keep_default_na=False)
a=d[d.project=='PRJEB24926'].copy();a.to_csv('vienna_control_frozen.csv',index=False)
ids=list(dict.fromkeys(a.GCA.to_list()+[x for x in a.GCF if x]))
P=Path('vienna_gff');P.mkdir(exist_ok=True)
def batch(group):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type=GENOME_GFF'
 with urllib.request.urlopen(u,timeout=120) as r:b=r.read()
 z=zipfile.ZipFile(io.BytesIO(b));got=[]
 for f in z.namelist():
  if f.endswith('.gff'):
   a=next((a for a in group if a in f.split('/')),None)
   if a:
    raw=z.read(f);(P/f'{a}.gff.gz').write_bytes(gzip.compress(raw));got.append(dict(acc=a,sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw)))
 print('Vienna',len(group),len(got),flush=True);return dict(url=u,retained=got,archive_sha256=hashlib.sha256(b).hexdigest())
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:r=list(ex.map(batch,[ids[i:i+7] for i in range(0,len(ids),7)]))
Path('vienna_receipts.json').write_text(json.dumps(r,indent=2))
