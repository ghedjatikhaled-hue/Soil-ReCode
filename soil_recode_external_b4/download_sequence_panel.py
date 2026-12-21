import pandas as pd, urllib.request,json,gzip,io,zipfile,hashlib,concurrent.futures,time
from pathlib import Path
D=Path('dna');D.mkdir(exist_ok=True)
b=pd.read_csv('../soil_recode_reannotation_b3/negev_project_phase_audit.csv')
x=pd.read_csv('external_phase_audit.csv');x=x[(x.database=='GenBank')&(x.status=='eligible')].copy()
x['rank']=x.acc.map(lambda a:hashlib.sha256(('soil-recode-b4-DNA-v1|'+a).encode()).hexdigest())
controls=x.sort_values('rank').groupby('project').head(5)
# all already available exact matched RefSeq pairs in the new cohort if both GFFs are present
pair=x[x.paired_acc.fillna('').str.startswith('GCF_') & x.paired_acc.isin(set(pd.read_csv('external_phase_audit.csv').query("database=='RefSeq' and status=='eligible'").acc))]
rows=[dict(acc=a,group='discovery',project='PRJEB36534') for a in b[b.database=='GenBank'].acc]
rows += [dict(acc=r.acc,group='external_control',project=r.project) for r in controls.itertuples()]
rows += [dict(acc=r.acc,group='external_pair_GCA',project=r.project) for r in pair.itertuples()]
rows += [dict(acc=r.paired_acc,group='external_pair_GCF',project=r.project) for r in pair.itertuples()]
pd.DataFrame(rows).to_csv('DNA_panel.csv',index=False)
ids=list(dict.fromkeys(x['acc'] for x in rows))
# reuse B3 genomes with exact validated accession if present, document input hash
got=[]
for a in ids:
 for old in [Path('../soil_recode_reannotation_b3/paired_sequences')/f'{a}.fna',Path('../soil_recode_taxonomy_b2/genomes')/f'{a}.fna']:
  if old.exists():
   b=old.read_bytes();(D/f'{a}.fna.gz').write_bytes(gzip.compress(b,compresslevel=3))
   got.append(dict(acc=a,type='fna',raw_bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),reused_from=str(old)));break
need=[a for a in ids if a not in {r['acc'] for r in got}]
print('DNA panel',len(ids),'reused',len(got),'requested',len(need),flush=True)
def batch(group):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type=GENOME_FASTA'
 for k in range(3):
  try:
   with urllib.request.urlopen(u,timeout=120) as r:b=r.read()
   z=zipfile.ZipFile(io.BytesIO(b));items=[]
   for f in z.namelist():
    if not f.endswith('_genomic.fna'):continue
    a=next((a for a in group if a in f.split('/')),None)
    if a:
     seq=z.read(f);(D/f'{a}.fna.gz').write_bytes(gzip.compress(seq,compresslevel=3));items.append(dict(acc=a,type='fna',raw_bytes=len(seq),sha256=hashlib.sha256(seq).hexdigest()))
   print('DNA batch',len(group),'retrieved',len(items),'bytes',len(b),flush=True)
   return dict(url=u,request=group,archive_sha256=hashlib.sha256(b).hexdigest(),retained=items,error='')
  except Exception as e:
   if k==2:return dict(url=u,request=group,retained=[],error=repr(e))
   time.sleep(2+k)
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:r=list(ex.map(batch,[need[i:i+8] for i in range(0,len(need),8)]))
missing=[a for a in need if not (D/f'{a}.fna.gz').exists()]
if missing:
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:r+=list(ex.map(batch,[[a] for a in missing]))
Path('DNA_receipts.json').write_text(json.dumps(dict(reused=got,downloads=r),indent=2))
print('final DNA',len(list(D.glob('*.fna.gz'))),'wanted',len(ids),flush=True)
