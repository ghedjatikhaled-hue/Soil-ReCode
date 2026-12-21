import urllib.request as u, json,hashlib,re
from pathlib import Path
urls=['https://pro.unl.edu/dbCAN2/download_file.php?file=Databases/dbCAN-HMMdb-V7.txt','https://pro.unl.edu/dbCAN2/download_file.php?file=Databases/V7/dbCAN-HMMdb-V7.txt','https://pro.unl.edu/dbCAN2/download_file.php?file=Databases/V7/dbCAN-HMMdb-V7.hmm','https://bcb.unl.edu/dbCAN2/download/Databases/V7/dbCAN-HMMdb-V7.hmm','https://bcb.unl.edu/dbCAN2/download/Databases/V7/dbCAN-HMMdb-V7.txt']
r=[]
for url in urls:
 try:
  with u.urlopen(url,timeout=35) as f:b=f.read()
  names=re.findall(rb'^NAME\s+(\S+)',b,re.M)
  if len(names)<100 or not b.startswith(b'HMMER'):raise ValueError(f'not a valid HMM library: {len(b)} bytes, {len(names)} models')
  n=0;out=[]
  for part in b.split(b'\n//\n'):
   a=re.search(rb'^NAME\s+(\S+)',part,re.M)
   if a and re.match(rb'^(GH|CE|PL|AA)\d+',a[1]):out.append(part+b'\n//\n')
  Path('dbCAN_V7_GH_CE_PL_AA.hmm').write_bytes(b''.join(out));r.append(dict(url=url,sha256=hashlib.sha256(b).hexdigest(),models=len(names),selected=len(out),GH172_present=any(n.startswith(b'GH172') for n in names),GH151_present=any(n.startswith(b'GH151') for n in names)));print(r[-1],flush=True);break
 except Exception as e:r.append(dict(url=url,error=repr(e)));print(r[-1],flush=True)
Path('historical_dbcan_receipt.json').write_text(json.dumps(r,indent=2))
