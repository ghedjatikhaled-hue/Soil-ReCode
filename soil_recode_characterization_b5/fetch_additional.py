import urllib.request as u, concurrent.futures,json,hashlib
from pathlib import Path
def get(pair):
 url,file=pair
 try:
  b=u.urlopen(url,timeout=45).read();Path(file).write_bytes(b);print(file,len(b),flush=True);return dict(url=url,file=file,sha256=hashlib.sha256(b).hexdigest())
 except Exception as e:print(file,repr(e),flush=True);return dict(url=url,file=file,error=repr(e))
tasks=[('https://deb.debian.org/debian/pool/main/m/mafft/mafft_7.505-1_amd64.deb','mafft.deb'),('https://deb.debian.org/debian/pool/main/i/iqtree/iqtree_2.0.7+dfsg-1+b2_amd64.deb','iqtree.deb'),('https://deb.debian.org/debian/pool/main/f/fasttree/fasttree_2.1.11-2_amd64.deb','fasttree.deb'),
('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=ACJ51470.1,CCF76527.1,AIC77300.1&rettype=fasta&retmode=text','GH151_characterized.faa')]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:r=list(ex.map(get,tasks))
Path('additional_download_receipts.json').write_text(json.dumps(r,indent=2))
