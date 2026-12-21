from pathlib import Path
import gzip,pandas as pd,pyrodigal,concurrent.futures
from Bio import SeqIO
d=pd.read_csv('paired_domain_comparison.csv.gz');B=Path('../soil_recode_external_b4')
# Confirm only the positive pairs, selecting all 52 carrier genomes and all matched locations therein.
p=d[d.state=='phase0_only'].copy()
def run(a):
 with gzip.open(B/'dna'/f'{a}.fna.gz','rt') as f:seqs={r.id:bytes(r.seq) for r in SeqIO.parse(f,'fasta')}
 t=p[p.acc==a]; calls=set();gf=pyrodigal.GeneFinder(meta=True,mask=True)
 for c in t.contig.unique():
  calls.update((c,g.begin,g.end,'+' if g.strand==1 else '-') for g in gf.find_genes(seqs[c]) if not g.partial_begin and not g.partial_end and g.translation_table==11)
 t=t.copy();t['pyrodigal_exact']=[(r.contig,r.start,r.end,r.strand) in calls for r in t.itertuples()]
 print(a,len(t),sum(t.pyrodigal_exact),flush=True);return t
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:t=pd.concat(ex.map(run,sorted(p.acc.unique())))
t.to_csv('paired_positive_pyrodigal.csv',index=False)
print('exact',sum(t.pyrodigal_exact),'/',len(t),'genomes',t[t.pyrodigal_exact].acc.nunique(),flush=True)
print('families',len(set(';'.join(t.phase0_families).split(';'))),flush=True)
print('confirmed_families',len(set(';'.join(t[t.pyrodigal_exact].phase0_families).split(';'))),flush=True)
