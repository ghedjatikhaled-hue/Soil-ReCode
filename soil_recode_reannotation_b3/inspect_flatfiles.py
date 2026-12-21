from pathlib import Path
import urllib.request,hashlib,json,concurrent.futures
from Bio import SeqIO
import pandas as pd
acc='CADCVF010000024.1'
urls={'NCBI_genbank':f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text','ENA_embl':f'https://www.ebi.ac.uk/ena/browser/api/embl/{acc}?download=true'}
def fetch(item):
 k,u=item
 try:
  with urllib.request.urlopen(u,timeout=45) as r:b=r.read()
  fn=k+'.txt';Path(fn).write_bytes(b);return dict(source=k,url=u,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),filename=fn)
 except Exception as e:return dict(source=k,url=u,error=repr(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:r=list(ex.map(fetch,urls.items()))
Path('focal_flatfile_receipts.json').write_text(json.dumps(r,indent=2))
out=[]
for s in r:
 if 'filename' not in s:continue
 fmt='genbank' if s['source']=='NCBI_genbank' else 'embl'
 try:
  for record in SeqIO.parse(s['filename'],fmt):
   print(s['source'],record.id,len(record.seq))
   for f in record.features:
    if f.type!='CDS' or not set(f.qualifiers.get('locus_tag',[]))&{'AVDCRST_MAG58-2106','AVDCRST_MAG58-2117'}:continue
    q=f.qualifiers
    row=dict(source=s['source'],accession=record.id,locus=q['locus_tag'][0],location=str(f.location),codon_start=q.get('codon_start',['1'])[0],pseudo='pseudo' in q,protein_id=q.get('protein_id',[''])[0],product=q.get('product',[''])[0],note=';'.join(q.get('note',[])))
    out.append(row);print(row)
 except Exception as e:print('parse error',s['source'],repr(e))
pd.DataFrame(out).to_csv('focal_flatfile_candidate_qualifiers.csv',index=False)
