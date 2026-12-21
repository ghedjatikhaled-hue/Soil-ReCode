import pandas as pd, urllib.request as u, urllib.parse as q, json,hashlib,concurrent.futures, time
from pathlib import Path
a=pd.read_csv('swissprot_similarity.tsv',sep='\t',header=None)
ids=sorted({s.split('|')[1] for s in a[1]})
D=Path('swissprot_annotations');D.mkdir(exist_ok=True)
def get(t):
 i,group=t
 query=' OR '.join(f'accession:{x}' for x in group)
 url='https://rest.uniprot.org/uniprotkb/search?'+q.urlencode({'query':query,'format':'tsv','fields':'accession,id,protein_name,ec,protein_existence,xref_cazy','size':500})
 for attempt in range(2):
  try:
   with u.urlopen(url,timeout=25) as f:b=f.read();h=dict(f.headers)
   if not b.startswith(b'Entry\t'):raise ValueError(b[:200])
   (D/f'{i:02d}.tsv').write_bytes(b)
   print(i,len(group),len(b.splitlines())-1,flush=True);return dict(index=i,url=url,n_requested=len(group),sha256=hashlib.sha256(b).hexdigest(),release=h.get('x-uniprot-release'),n_returned=len(b.splitlines())-1)
  except Exception as e:
   if attempt==1:print(i,repr(e),flush=True);return dict(index=i,url=url,n_requested=len(group),error=repr(e))
   time.sleep(2)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:receipts=list(ex.map(get,enumerate([ids[i:i+70] for i in range(0,len(ids),70)])))
Path('swissprot_annotation_receipts.json').write_text(json.dumps(receipts,indent=2))
out=pd.concat([pd.read_csv(f,sep='\t') for f in sorted(D.glob('*.tsv'))],ignore_index=True)
out.to_csv('swissprot_hit_annotations.tsv',sep='\t',index=False)
print('retrieved',len(out),'of',len(ids),out.columns.to_list(),flush=True)
