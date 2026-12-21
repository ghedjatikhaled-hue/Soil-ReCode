import urllib.request,hashlib,json,re,sys
from pathlib import Path
version=sys.argv[1] if len(sys.argv)>1 else '14'
u=f'https://pro.unl.edu/dbCAN2/download_file.php?file=Databases/V{version}/dbCAN-HMMdb-V{version}.txt'
# freeze all carbohydrate-degradation catalytic models, not just GH151.
h=hashlib.sha256();n=0;families=[];total=0;buf=[]
out=Path(f'dbCAN_V{version}_GH_CE_PL_AA.hmm')
with urllib.request.urlopen(u,timeout=120) as r, out.open('wb') as f:
 for line in r:
  h.update(line);n+=len(line);buf.append(line)
  if line.strip()==b'//':
   total+=1;b=b''.join(buf);buf=[]
   m=re.search(rb'^NAME\s+(\S+)',b,re.M)
   if not m:continue
   name=m[1].decode()
   if re.match(r'^(GH|CE|PL|AA)\d+',name):
    f.write(b);families.append(name)
receipt=dict(version=version,url=u,bytes=n,sha256=h.hexdigest(),total_models=total,selected_models=len(families),model_names=families)
Path(f'dbCAN_V{version}_receipt.json').write_text(json.dumps(receipt,indent=2))
print('download complete',n,'models',total,'selected',len(families),'sha256',h.hexdigest(),flush=True)
assert len(families)>100
