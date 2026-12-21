import pandas as pd,gzip,concurrent.futures
from pathlib import Path
from Bio import SeqIO
import pyrodigal
B=Path('../soil_recode_external_b4')
p=pd.read_csv('paired_similarity_sensitivity.csv.gz')
def run(acc):
 t=p[p.acc==acc].copy();needed=set(t.contig)
 with gzip.open(B/'dna'/f'{acc}.fna.gz','rt') as f:seqs={r.id:bytes(r.seq) for r in SeqIO.parse(f,'fasta') if r.id in needed}
 gf=pyrodigal.GeneFinder(meta=True,mask=True)
 calls=set()
 for c,s in seqs.items():
  for g in gf.find_genes(s):
   if not g.partial_begin and not g.partial_end and g.translation_table==11:calls.add((c,g.begin,g.end,'+' if g.strand==1 else '-'))
 t['exact_phase0_pyrodigal']=[(r.contig,r.start,r.end,r.strand) in calls for r in t.itertuples()]
 print(acc,len(t),t.exact_phase0_pyrodigal.sum(),flush=True)
 return t
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:z=pd.concat(ex.map(run,sorted(p.acc.unique())),ignore_index=True)
z.to_csv('paired_all_32383_Pyrodigal_validation.csv.gz',index=False)
print(z.groupby('external_state').exact_phase0_pyrodigal.agg(['size','sum']).to_string(),flush=True)
print(z.groupby('RefSeq_only_state').exact_phase0_pyrodigal.agg(['size','sum']).to_string(),flush=True)
print(z.groupby('external_high_identity_state').exact_phase0_pyrodigal.agg(['size','sum']).to_string(),flush=True)
