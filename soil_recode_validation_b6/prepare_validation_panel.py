import pandas as pd,gzip,hashlib
from pathlib import Path
from Bio import SeqIO
B=Path('../soil_recode_external_b4');C=Path('../soil_recode_characterization_b5');R=Path('../soil_recode_reannotation_b3');T=Path('../soil_recode_taxonomy_b2')
def seqdict(p):
 with gzip.open(p,'rt') as f:return {r.id:str(r.seq) for r in SeqIO.parse(f,'fasta')}
p=pd.read_csv(C/'paired_domain_comparison.csv.gz',keep_default_na=False)
q={}
for a,t in p.groupby('acc'):
 d=seqdict(B/'dna'/f'{a}.fna.gz');pro=seqdict(B/'original_proteins'/f'{a}.faa.gz')
 for r in t.itertuples():
  from Bio.Seq import Seq
  s=Seq(d[r.contig][r.start-1:r.end]);s=s if r.strand=='+' else s.reverse_complement()
  alt=str(s.translate(table=11,cds=True));arc=pro[r.protein_id].rstrip('*')
  for h,s in [(r.phase0_sha256,alt),(r.export_sha256,arc)]:
   assert hashlib.sha256(s.encode()).hexdigest()==h;q[h]=s
print('matched pairs',len(p),'unique',len(q),flush=True)
v=pd.read_csv(B/'projectwide_CAZyme_recovered_loci.csv.gz');v=v[~v.competing_overlap].copy();v=v.drop_duplicates(['locus_id','family'])
# Enforce no competing overlap per locus across rows, not just drop flagged hit.
allv=pd.read_csv(B/'projectwide_CAZyme_recovered_loci.csv.gz');bad=set(allv.loc[allv.competing_overlap,'locus_id']);v=v[~v.locus_id.isin(bad)]
assert v.locus_id.nunique()==2034,(v.locus_id.nunique(),len(v))
v.to_csv('rescued_CAZyme_unambiguous_loci.csv.gz',index=False)
hs=set(v.protein_sha256)
with gzip.open(B/'projectwide_rescued_unique_proteins.faa.gz','rt') as f:
 for r in SeqIO.parse(f,'fasta'):
  if r.id in hs:
   s=str(r.seq);assert hashlib.sha256(s.encode()).hexdigest()==r.id;q[r.id]=s
assert hs<=set(q)
with open('all_query_sequences.faa','w') as f:
 for h,s in q.items():f.write(f'>{h}\n{s}\n')
print('all queries',len(q),'pseudogene loci',v.locus_id.nunique(),'unique',len(hs),flush=True)
# Pre-existing external controls and Rubrobacter family comparative assemblies.
refs=[]
discovery=set(p.acc)
D=pd.read_csv(B/'external_paired_panel.csv').set_index('gcf')
TAX=pd.read_csv(T/'frozen_genome_panel.csv').set_index('acc')
seen=set()
with open('external_reference_proteins.faa','w') as out:
 for fp,group in [(f,'external_RefSeq') for f in sorted((B/'paired_external').glob('*.faa.gz'))]+[(f,'Rubrobacter_comparator') for f in sorted((R/'deposited').glob('*.faa'))]:
  a=fp.name.split('.faa')[0]
  if a in discovery or a in seen:continue
  seen.add(a)
  if group=='external_RefSeq':proj=D.loc[a,'project']; assert proj!='PRJEB36534'
  else:proj=TAX.loc[a,'ncbi_project'] if a in TAX.index else 'unverified'
  assert proj!='PRJEB36534'
  if proj=='unverified':continue
  src=gzip.open(fp,'rt') if fp.suffix=='.gz' else fp.open()
  with src:
   n=0
   for r in SeqIO.parse(src,'fasta'):
    seq=str(r.seq).rstrip('*'); 
    if not seq:continue
    n+=1;rid=f'{a}|{r.id}'
    out.write(f'>{rid}\n{seq}\n')
    refs.append((rid,a,group,proj,r.description,len(seq)))
print('reference assemblies',len(set(x[1] for x in refs)),'proteins',len(refs),flush=True)
pd.DataFrame(refs,columns=['reference_id','assembly','panel','project','description','length']).to_csv('external_reference_metadata.csv.gz',index=False)
# Hash split of phenotype-specific matched queries from prior batch, frozen before searches.
a=pd.read_csv(C/'paired_high_confidence_164.csv');h=set(a.phase0_sha256_v15)|set(a.export_sha256_v15)|hs
with open('CAZyme_query_sequences.faa','w') as f:
 for x in sorted(h):f.write(f'>{x}\n{q[x]}\n')
print('CAZyme queries',len(h),flush=True)
