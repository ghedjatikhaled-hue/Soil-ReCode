from pathlib import Path
import urllib.request as u, urllib.parse as q, concurrent.futures, hashlib,json
def fetch(t):
 url,n=t
 try:
  with u.urlopen(url,timeout=70) as r:
   b=r.read(); headers=dict(r.headers)
  Path(n).write_bytes(b)
  print(n,len(b),flush=True);return dict(url=url,file=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),headers={k:v for k,v in headers.items() if k.lower().startswith('x-uniprot') or k.lower()=='content-type'})
 except Exception as e:print(n,repr(e),flush=True);return dict(url=url,file=n,error=repr(e))
queries=[
 ('https://deb.debian.org/debian/pool/main/d/diamond-aligner/','diamond_directory.html'),
 ('https://rest.uniprot.org/uniprotkb/stream?'+q.urlencode({'query':'(reviewed:true) AND (taxonomy_id:2) AND (ec:*)','format':'fasta','compressed':'true'}),'swissprot_bacterial_enzymes.faa.gz')
]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:r=list(ex.map(fetch,queries))
Path('reference_download_receipts.json').write_text(json.dumps(r,indent=2))
