import urllib.request as u, re, pathlib, concurrent.futures, hashlib,json
p=pathlib.Path('.')
def get(url,name):
 try:
  b=u.urlopen(url,timeout=25).read(); (p/name).write_bytes(b);print(name,len(b),flush=True);return {'url':url,'file':name,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
 except Exception as e:print(name,repr(e),flush=True);return {'url':url,'file':name,'error':repr(e)}
import pandas as pd
hits172=pd.read_csv('../soil_recode_reannotation_b3/GH172_focal_blast_nr_top50.csv')
hits151=pd.read_csv('../soil_recode_novelty_b1/GH151_blast_nr_top10_HMM.csv')
print(hits151.columns,flush=True)
ids=hits172.accession.tolist()+['ACJ51470.1','CCF76527.1','AIC77300.1']
tasks=[('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta&retmode=text&id='+','.join(ids[i:i+15]),f'ncbi_ref_{i//15}.faa') for i in range(0,len(ids),15)]
tasks += [('https://files.rcsb.org/download/'+i+'.cif',i+'.cif') for i in ['7V1W','7V1X','8AH3','8IC8','6TVK']]
tasks += [('https://deb.debian.org/debian/pool/main/'+i+'/',i.replace('/','_')+'.html') for i in ['m/mafft','f/fasttree','i/iqtree']]
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:r=list(ex.map(lambda x:get(*x),tasks))
p.joinpath('external_download_receipts.json').write_text(json.dumps(r,indent=2))
