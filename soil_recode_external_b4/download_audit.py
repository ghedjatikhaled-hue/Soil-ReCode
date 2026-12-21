import urllib.request, urllib.parse, json, gzip, zipfile, io, hashlib, concurrent.futures, time, csv
from pathlib import Path
from collections import defaultdict,Counter
from urllib.parse import unquote
import pandas as pd
root=Path('.');M=root/'metadata';M.mkdir(exist_ok=True);G=root/'gff';G.mkdir(exist_ok=True)
s=pd.read_csv('frozen_sample.csv')
def fetch(u,timeout=90):
 for k in range(3):
  try:
   with urllib.request.urlopen(u,timeout=timeout) as r:return r.read()
  except Exception:
   if k==2:raise
   time.sleep(2+k)
def metagroup(group):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/dataset_report?page_size=100'
 try:
  raw=fetch(u);j=json.loads(raw)
  (M/(group[0]+'.json.gz')).write_bytes(gzip.compress(raw))
  return j.get('reports',[]),dict(url=u,n=len(j.get('reports',[])),sha256=hashlib.sha256(raw).hexdigest(),error='')
 except Exception as e:print('META ERROR',group,repr(e),flush=True);return [],dict(url=u,n=0,error=repr(e))
ids=s.base_acc.tolist(); groups=[ids[i:i+20] for i in range(0,len(ids),20)]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: res=list(ex.map(metagroup,groups))
reports={x['accession'].split('.')[0]:x for rr,_ in res for x in rr if x.get('accession','').startswith('GCA_')}
Path('metadata_receipts.json').write_text(json.dumps([r[1] for r in res],indent=2))
rows=[]
for r in s.itertuples(index=False):
 x=reports.get(r.base_acc,{})
 a=x.get('assembly_info',{});i=x.get('annotation_info',{});b=a.get('biosample',{});st=x.get('assembly_stats',{})
 notes=';'.join(a.get('genome_notes',[]))
 actual=a.get('bioproject_accession',''); note='matched' if actual==r.project else 'project_mismatch' if x else 'missing_metadata'
 rows.append(dict(**r._asdict(),acc=x.get('accession',''),actual_project=actual,metadata_status=note,paired_acc=x.get('paired_accession',''),organism=x.get('organism',{}).get('organism_name',''),submitter=a.get('submitter',''),release=a.get('release_date',''),bio_sample=b.get('accession',''),isolation_source=b.get('isolation_source',''),genome_notes=notes,assembly_level=a.get('assembly_level',''),genome_length=st.get('total_sequence_length',''),contig_n50=st.get('contig_n50',''),num_contigs=st.get('number_of_contigs',''),annotation_name=i.get('name',''),annotation_provider=i.get('provider',''),annotation_release=i.get('release_date','')))
s=pd.DataFrame(rows);s.to_csv('frozen_sample_metadata.csv',index=False)
print('Metadata',s.metadata_status.value_counts().to_dict(),'paired',s.paired_acc.str.startswith('GCF_').sum(),flush=True)
ids=list(dict.fromkeys(s.loc[s.metadata_status=='matched','acc'].tolist()+[x for x in s.loc[s.metadata_status=='matched','paired_acc'] if x.startswith('GCF_')]))
def gffgroup(group):
 u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'+','.join(group)+'/download?include_annotation_type=GENOME_GFF'
 try:
  raw=fetch(u,100);z=zipfile.ZipFile(io.BytesIO(raw));got=[]
  for f in z.namelist():
   if not f.endswith('.gff'):continue
   acc=next((a for a in group if a in f.split('/')),None)
   if acc:
    b=z.read(f);(G/f'{acc}.gff.gz').write_bytes(gzip.compress(b,compresslevel=5))
    got.append(dict(acc=acc,raw_bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
  print('GFF',len(group),'retrieved',len(got),'bytes',len(raw),flush=True)
  return dict(url=u,request=group,retained=got,archive_bytes=len(raw),archive_sha256=hashlib.sha256(raw).hexdigest(),error='')
 except Exception as e: print('GFF ERROR',group,repr(e),flush=True);return dict(url=u,request=group,retained=[],error=repr(e))
groups=[ids[i:i+10] for i in range(0,len(ids),10)]
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:result=list(ex.map(gffgroup,groups))
# retry whole request if transport error, not missing GFF (successful archive indicates unavailable)
failed=[a for q in result if q['error'] for a in q['request']]
if failed:
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:result+=list(ex.map(gffgroup,[[a] for a in failed]))
Path('gff_receipts.json').write_text(json.dumps(result,indent=2))
print('GFF total retained',len(list(G.glob('*.gff.gz'))),'of',len(ids),flush=True)
