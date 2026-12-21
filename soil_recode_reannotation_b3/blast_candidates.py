"""Submit two public-sequence NCBI BLASTP queries, sequential 11s spacing, non-aggressive polling."""
from pathlib import Path
import urllib.request,urllib.parse,re,time,json,xml.etree.ElementTree as ET,pandas as pd
U='https://blast.ncbi.nlm.nih.gov/Blast.cgi'
names=['GH172_focal','CE4_unrepresented']
rids={}
for i,name in enumerate(names):
 seq=''.join(Path(name+'.faa').read_text().splitlines()[1:])
 p={'CMD':'Put','PROGRAM':'blastp','DATABASE':'nr','QUERY':seq,'EXPECT':'1e-5','HITLIST_SIZE':'50','TOOL':'SoilReCodePublicSequenceAudit'}
 try:
  with urllib.request.urlopen(urllib.request.Request(U,urllib.parse.urlencode(p).encode()),timeout=60) as r:b=r.read()
  rid=re.search(rb'RID\s*=\s*(\S+)',b).group(1).decode();rtoe=re.search(rb'RTOE\s*=\s*(\d+)',b)
  rids[name]={'rid':rid,'length':len(seq),'rtoe':int(rtoe.group(1)) if rtoe else 60,'submitted':time.time()}
  print(name,rids[name],flush=True)
 except Exception as e:print(name,'error',repr(e),flush=True)
 if i+1<len(names):time.sleep(11)
Path('candidate_blast_submissions.json').write_text(json.dumps(rids,indent=2))
for name,meta in rids.items():
 rid=meta['rid']
 wait=max(0,60-(time.time()-meta['submitted']),meta['rtoe']-(time.time()-meta['submitted']))
 if wait:time.sleep(wait)
 for i in range(4):
  try:
   q=urllib.parse.urlencode({'CMD':'Get','RID':rid,'FORMAT_OBJECT':'SearchInfo'})
   with urllib.request.urlopen(U+'?'+q,timeout=45) as r:b=r.read()
   print(name,'poll',i,re.findall(rb'Status=\w+|ThereAreHits=\w+',b),flush=True)
   if b'Status=READY' in b and b'ThereAreHits=yes' in b:
    time.sleep(11)
    q=urllib.parse.urlencode({'CMD':'Get','RID':rid,'FORMAT_TYPE':'XML','HITLIST_SIZE':50})
    with urllib.request.urlopen(U+'?'+q,timeout=60) as r:xml=r.read()
    Path(name+'_blast_nr.xml').write_bytes(xml)
    root=ET.fromstring(xml);rows=[]
    for hit in root.findall('.//Hit'):
     hsp=max(hit.findall('.//Hsp'),key=lambda h:float(h.findtext('Hsp_bit-score')))
     al=int(hsp.findtext('Hsp_align-len'));ln=int(hit.findtext('Hit_len'));qspan=abs(int(hsp.findtext('Hsp_query-to'))-int(hsp.findtext('Hsp_query-from')))+1;sspan=abs(int(hsp.findtext('Hsp_hit-to'))-int(hsp.findtext('Hsp_hit-from')))+1
     rows.append(dict(accession=hit.findtext('Hit_accession'),description=hit.findtext('Hit_def'),identity_pct=100*int(hsp.findtext('Hsp_identity'))/al,query_coverage_pct=100*qspan/meta['length'],subject_coverage_pct=100*sspan/ln,evalue=hsp.findtext('Hsp_evalue'),bitscore=float(hsp.findtext('Hsp_bit-score'))))
    pd.DataFrame(rows).to_csv(name+'_blast_nr_top50.csv',index=False)
    print(name,'completed',rows[:3],flush=True);break
   if b'Status=FAILED' in b or b'Status=UNKNOWN' in b:break
  except Exception as e:print(name,'poll error',repr(e),flush=True)
  time.sleep(61)
 # don't send simultaneous status calls
 time.sleep(11)
