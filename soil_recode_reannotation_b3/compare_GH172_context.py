import pandas as pd, gzip
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
p=pd.read_csv('predictions_all.csv.gz',keep_default_na=False)
h=pd.read_csv('predicted_cazy_family_hits.csv.gz',keep_default_na=False)
gh=h[(h.family=='GH172')&h.strict_complete].drop_duplicates('gene_id').copy()
neigh=[]
for r in gh.itertuples():
 d=p[(p.acc==r.acc)&(p.contig==r.contig)&(p.start<=r.end+7000)&(p.end>=r.start-7000)].sort_values('start').copy()
 d.insert(0,'anchor_GH172',r.gene_id);d.insert(1,'anchor_gene',d.gene_id==r.gene_id);d.insert(2,'anchor_strand',r.strand)
 d.insert(3,'relative_start',d.start-r.start if r.strand=='+' else r.end-d.end)
 d.insert(4,'relative_end',d.end-r.start if r.strand=='+' else r.end-d.start)
 d.insert(5,'window_truncated_at_contig_end',int(r.start)-7000<1 or int(r.end)+7000>int(r.contig_length))
 neigh.append(d)
pd.concat(neigh).to_csv('GH172_gene_neighborhoods.csv',index=False)
with gzip.open('predictions_all.faa.gz','rt') as f: seqs={r.id:str(r.seq) for r in SeqIO.parse(f,'fasta') if r.id in set(gh.gene_id)}
assert len(seqs)==len(gh)
refs={r.id:str(r.seq) for r in SeqIO.parse('GH172_characterized_refs.faa','fasta')}
refid=next(x for x in refs if 'BAQ28034' in x); ref=refs[refid]
align=Align.PairwiseAligner();align.mode='global';align.substitution_matrix=substitution_matrices.load('BLOSUM62');align.open_gap_score=-10;align.extend_gap_score=-0.5
def stats(s,t):
 al=align.align(s,t)[0];i,j=al.indices; pairs=[(x,y) for x,y in zip(i,j) if x>=0 and y>=0]; lookup={int(x)+1:int(y)+1 for x,y in pairs}
 return 100*sum(s[x]==t[y] for x,y in pairs)/len(i),100*len(pairs)/len(s),100*len(pairs)/len(t),lookup
focal=next(k for k in seqs if k.startswith('GCA_902806095.1'))
rows=[]
for gid,s in seqs.items():
 a,b,c,_=stats(seqs[focal],s);x,y,z,L=stats(ref,s);pos1=L.get(270);pos2=L.get(291)
 rows.append(dict(gene_id=gid,aa=len(s),focal_identity_pct_global_columns=a,focal_coverage_pct=b,homolog_coverage_pct=c,BAQ28034_identity_pct_global_columns=x,ref_E270_aligned_pos=pos1,ref_E270_aligned_residue=s[pos1-1] if pos1 else '',ref_E291_aligned_pos=pos2,ref_E291_aligned_residue=s[pos2-1] if pos2 else ''))
pd.DataFrame(rows).to_csv('GH172_local_homolog_alignment.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
