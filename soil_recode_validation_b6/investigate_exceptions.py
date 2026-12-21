import pandas as pd,gzip
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import pyrodigal
from Bio.Data import CodonTable
B=Path('../soil_recode_external_b4');q=pd.read_csv('seven_archive_only_exceptions.csv')
start=set(CodonTable.unambiguous_dna_by_id[11].start_codons);stop=set(CodonTable.unambiguous_dna_by_id[11].stop_codons)
out=[]
for a,t in q.groupby('acc'):
 with gzip.open(B/'dna'/f'{a}.fna.gz','rt') as f:d={r.id:str(r.seq) for r in SeqIO.parse(f,'fasta')}
 gf=pyrodigal.GeneFinder(meta=True,mask=True)
 for r in t.itertuples():
  s=d[r.contig][r.start-1:r.end];s=s if r.strand=='+' else str(Seq(s).reverse_complement())
  phase=int(r.phase);shift=s[phase:];shift=shift[:len(shift)//3*3]
  genes=list(gf.find_genes(d[r.contig]));alt=[];arc=[]
  for g in genes:
   st='+' if g.strand==1 else '-'
   if st!=r.strand:continue
   o=max(0,min(r.end,g.end)-max(r.start,g.begin)+1)
   if o<.5*(r.end-r.start+1):continue
   pos=g.begin if st=='+' else g.end
   a0=r.start if st=='+' else r.end
   off=(pos-a0) % 3 if st=='+' else (a0-pos)%3
   t=(g.begin,g.end,round(o/(r.end-r.start+1),3),g.partial_begin,g.partial_end)
   if off==0:alt.append(t)
   if off==phase:arc.append(t)
  out.append(dict(acc=a,locus=r.locus,protein_id=r.protein_id,phase=phase,nt_len=len(s),phase0_start=s[:3],phase0_stop=s[-3:],archive_shift_start=shift[:3],archive_shift_stop=shift[-3:],archive_start_valid=shift[:3] in start,archive_stop_valid=shift[-3:] in stop,exact_phase0_pyrodigal=any(x[0]==r.start and x[1]==r.end and not x[3] and not x[4] for x in alt),phase0_overlapping_calls=str(alt),archive_frame_overlapping_calls=str(arc),archive_homolog=r.export_external_sseqid,subject_description=r.subject_description))
t=pd.DataFrame(out);t.to_csv('seven_exception_gene_prediction_audit.csv',index=False)
print(t.to_string(index=False),flush=True)
