from pathlib import Path
import urllib.request,urllib.parse,pandas as pd
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
ids=['BAQ28034.1','QHN43218.1','EGK01275.1','EGK01279.1','EGK01287.1','GLC86735.1','MBT8798982.1','AFU01445.1']
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode({'db':'protein','id':','.join(ids),'rettype':'fasta','retmode':'text'})
with urllib.request.urlopen(u,timeout=45) as r:b=r.read()
Path('GH172_characterized_refs.faa').write_bytes(b)
refs=list(SeqIO.parse('GH172_characterized_refs.faa','fasta'))
q=str(next(SeqIO.parse('GH172_focal.faa','fasta')).seq)
al=Align.PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
names={'BAQ28034.1':'DFA-I synthase/hydrolase','QHN43218.1':'exo-alpha-1,5-D-arabinofuranosidase','EGK01275.1':'exo-alpha-1,5-D-arabinofuranosidase','EGK01279.1':'exo-alpha-1,5-D-arabinofuranosidase','EGK01287.1':'exo-alpha-1,5-D-arabinofuranosidase','GLC86735.1':'exo-alpha-D-arabinofuranosidase','MBT8798982.1':'DFA-I alpha-D-fructofuranosidase','AFU01445.1':'exo-alpha-1,5-D-arabinofuranosidase'}
rows=[];cat=[]
for r in refs:
 ref=str(r.seq);a=al.align(ref,q)[0];i,j=a.indices;valid=(i>=0)&(j>=0)
 ident=sum(ref[x]==q[y] for x,y in zip(i[valid],j[valid]))
 rows.append(dict(reference=r.id,characterized_activity=names.get(r.id,''),ref_len=len(ref),candidate_len=len(q),identity_pct=100*ident/a.length,ref_coverage=100*len(set(i[i>=0]))/len(ref),query_coverage=100*len(set(j[j>=0]))/len(q),alignment_columns=a.length,score=a.score))
 if r.id=='BAQ28034.1':
  for pos,role in [(270,'acid/base'),(291,'nucleophile')]:
   jj=[int(jj) for ii,jj in zip(i,j) if ii==pos-1 and jj>=0]
   cat.append(dict(reference=r.id,position=pos,ref_residue=ref[pos-1],role=role,candidate_position=(jj[0]+1 if jj else None),candidate_residue=(q[jj[0]] if jj else '-'),conserved=bool(jj and ref[pos-1]==q[jj[0]])))
  Path('GH172_BAQ28034_alignment.txt').write_text(str(a))
pd.DataFrame(rows).sort_values('score',ascending=False).to_csv('GH172_characterized_alignment_summary.csv',index=False)
pd.DataFrame(cat).to_csv('GH172_catalytic_correspondence.csv',index=False)
print(pd.DataFrame(rows).sort_values('score',ascending=False).to_string(index=False));print(pd.DataFrame(cat).to_string(index=False))
