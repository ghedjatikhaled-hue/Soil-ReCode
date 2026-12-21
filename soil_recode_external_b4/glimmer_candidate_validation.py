import pandas as pd,gzip,pyhmmer,re
from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
c=pd.read_csv('../soil_recode_reannotation_b3/prioritized_candidates.csv')
a=pyhmmer.easel.Alphabet.amino();block=pyhmmer.easel.DigitalSequenceBlock(a);maprows=[]
for r in c.itertuples():
 d=pd.read_csv('glimmer/'+r.acc+'/predictions.csv.gz')
 z=d[(d.contig==r.contig)&(d.strand==r.strand)&(d.start<=r.end)&(d.end>=r.start)&d.strict_full_ORF].copy()
 if z.empty:continue
 z['overlap']=z.end.clip(upper=r.end)-z.start.clip(lower=r.start)+1
 q=z.sort_values('overlap',ascending=False).iloc[0]
 p=Path('dna')/f'{r.acc}.fna.gz';fo=gzip.open(p,'rt') if p.exists() else open(Path('../soil_recode_taxonomy_b2/genomes')/f'{r.acc}.fna')
 with fo:s=next(j.seq for j in SeqIO.parse(fo,'fasta') if j.id==r.contig)
 t=s[int(q.start)-1:int(q.end)];t=t.reverse_complement() if r.strand=='-' else t
 aa=str(t.translate(table=11,cds=True));tag=f'{r.family}_glimmer'
 block.append(pyhmmer.easel.TextSequence(name=tag.encode(),sequence=aa).digitize(a))
 same_stop=q.end==r.end if r.strand=='+' else q.start==r.start
 inframe=(int(q.start)-r.start)%3==0 if r.strand=='+' else (r.end-int(q.end))%3==0
 maprows.append(dict(tag=tag,gene_id=r.gene_id,family=r.family,glimmer_start=int(q.start),glimmer_end=int(q.end),length_aa=len(aa),same_stop=same_stop,same_frame=inframe,overlap_fraction=q.overlap/(r.end-r.start+1)))
 with open(tag+'.faa','w') as f:f.write(f'>{tag}\n{aa}\n')
models=[]
with pyhmmer.plan7.HMMFile('../soil_recode_reannotation_b3/dbCAN_V15_GH_CE_PL_AA.hmm') as f:
 for h in f:
  name=h.name.decode() if isinstance(h.name,bytes) else h.name
  if re.match(r'^(GH172|GH151|GH106)(_|\.|$)',name):models.append(h)
out=[]
for hits in pyhmmer.hmmer.hmmsearch(models,block,cpus=3,E=1e-5,domE=1e-5,Z=165895):
 for h in hits:
  if not h.reported:continue
  for d in h.domains:
   if not d.reported:continue
   al=d.alignment
   out.append(dict(tag=h.name.decode() if isinstance(h.name,bytes) else h.name,model=al.hmm_name.decode() if isinstance(al.hmm_name,bytes) else al.hmm_name,full_E=h.evalue,domain_iE=d.i_evalue,profile_coverage=(al.hmm_to-al.hmm_from+1)/hits.query.M))
r=pd.DataFrame(maprows).merge(pd.DataFrame(out),on='tag',how='left');r.to_csv('glimmer_boundary_variant_HMM.csv',index=False);print(r.to_string(index=False))
