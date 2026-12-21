import pandas as pd,gzip
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from pathlib import Path
R=Path('../soil_recode_reannotation_b3');B=Path('../soil_recode_external_b4')
q=str(next(SeqIO.parse(R/'GH172_focal.faa','fasta')).seq)
s=str(next(SeqIO.parse(B/'GH172_glimmer.faa','fasta')).seq)
with gzip.open(B/'dna'/'GCA_902806095.1.fna.gz','rt') as f:dna={r.id:str(r.seq) for r in SeqIO.parse(f,'fasta')}
d=dna['CADCVF010000024.1']
print('long start',d[67911:67914],'short start',d[68061:68064],'upstream long',d[67881:67911],'upstream short',d[68031:68061],flush=True)
a=Align.PairwiseAligner();a.mode='local';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-11;a.extend_gap_score=-1
panel=pd.read_csv('GH172_tree_panel.csv').set_index('id')
out=[]
for r in SeqIO.parse('GH172_full.faa','fasta'):
 h=str(r.seq); z=a.align(q,h)[0];i,j=z.indices;ok=(i>=0)&(j>=0);mp={int(x+1):int(y+1) for x,y in zip(i[ok],j[ok])}
 identity=sum(q[x-1]==h[y-1] for x,y in mp.items())/len(mp)
 near=identity>=.7 and len(mp)>=.9*len(q)
 nterm=[(x,y) for x,y in mp.items() if x<=50]
 out.append([r.id,panel.loc[r.id,'source'],len(h),len(mp),identity,near,len(nterm),sum(q[x-1]==h[y-1] for x,y in nterm),mp.get(1),mp.get(51),min(mp),min(mp.values()),len(h)-(mp.get(51,0)-1)])
t=pd.DataFrame(out,columns=['id','source','length','aligned_focal_positions','identity_aligned_pairs','near_homolog','first50_aligned','first50_identical','homolog_pos_for_focal_1','homolog_pos_for_focal_51','first_aligned_focal_position','first_aligned_homolog_position','homolog_remaining_from_focal_51'])
t.to_csv('GH172_start_homolog_alignment.csv',index=False)
u=t[t.near_homolog & t.id.ne('AVDCRST_MAG58-2117')]
print(u.groupby('source').first50_aligned.agg(['count','min','median','max']).to_string(),flush=True)
print(u[['id','source','length','first50_aligned','first50_identical','homolog_pos_for_focal_51']].to_string(index=False))
