from pathlib import Path
import urllib.request as u,hashlib,json,concurrent.futures
files=['16_HMM_dbCAN_array.sh','16_Emapper_array.sh','16_InterPro_array.sh','16_Diamond_vs_Uniprot.sh','17_Counting_Functions.R']
base='https://raw.githubusercontent.com/meierdv/avdat_metagenome/14e62d60a397e77c1dfcaea446c9754beb9625a2/Metagenome_processing/'
D=Path('original_published_scripts');D.mkdir(exist_ok=True)
def get(f):
 try:
  url=base+f
  b=u.urlopen(url,timeout=20).read();(D/f).write_bytes(b);print(f,len(b),flush=True);return dict(file=f,url=url,sha256=hashlib.sha256(b).hexdigest())
 except Exception as e:print(f,repr(e),flush=True);return dict(file=f,error=repr(e))
# Tree SHA may not be commit SHA. Use documented tree API exact blob as fallback if missing.
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:r=list(e.map(get,files))
Path('original_scripts_receipts.json').write_text(json.dumps(r,indent=2))
