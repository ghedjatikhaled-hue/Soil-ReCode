from pathlib import Path
import urllib.request as u, json, hashlib, xml.etree.ElementTree as ET
url='https://www.ebi.ac.uk/europepmc/webservices/rest/MED/33504514/fullTextXML'
url='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7901476/fullTextXML'
try:
 with u.urlopen(url,timeout=35) as f:b=f.read()
 Path('source_article.xml').write_bytes(b)
 print('XML',len(b),hashlib.sha256(b).hexdigest(),flush=True)
 root=ET.fromstring(b)
 for e in root.iter():
  if e.tag.split('}')[-1] in ['supplementary-material','media']:
   res=' '.join(' '.join(e.itertext()).split())
   print(e.tag,e.attrib,res[:600],flush=True)
except Exception as ex:print(repr(ex),flush=True)
