from pathlib import Path
import pandas as pd, numpy as np, gzip, hashlib
from Bio import SeqIO
from Bio.Seq import Seq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
W=Path('.')
a=pd.read_csv('strict_rescued_CAZyme_loci.csv'); b=pd.read_csv('V15_sensitivity/strict_rescued_CAZyme_loci.csv')
u=pd.read_csv('strict_unrepresented_CAZyme_loci.csv')
v=pd.read_csv('V15_sensitivity/strict_unrepresented_CAZyme_loci.csv')
combined=pd.concat([a,u],ignore_index=True); newer=pd.concat([b,v],ignore_index=True)
cand=combined[(combined.original_locus.isin(['AVDCRST_MAG58-2117','AVDCRST_MAG58-2106','AVDCRST_MAG58-1242','AVDCRST_MAG58-4159']))|(combined.strict_no_feature)].copy()
cand=cand.sort_values('domain_iE').drop_duplicates(['gene_id','family'])
merge=cand.merge(newer[['gene_id','family','profile_coverage','domain_iE','competing_overlap']],how='left',on=['gene_id','family'],suffixes=('_V14','_V15'))
cols=['gene_id','acc','contig','start','end','strand','family','length_aa','original_locus','original_note','category','strict_recovered_pseudo','strict_no_feature','profile_coverage_V14','domain_iE_V14','competing_overlap_V14','profile_coverage_V15','domain_iE_V15','competing_overlap_V15']
merge[cols].to_csv('prioritized_candidates.csv',index=False)
wanted=set(merge.gene_id); seqs={}
with gzip.open('predictions_all.faa.gz','rt') as f:
 for r in SeqIO.parse(f,'fasta'):
  if r.id in wanted:seqs[r.id]=str(r.seq)
assert set(seqs)==wanted
co=pd.read_csv('analysis_cohort.csv').set_index('acc')
with open('prioritized_candidates.faa','w') as fa,open('prioritized_candidates_CDS.fna','w') as fn:
 for gid,g in merge.groupby('gene_id'):
  r=g.iloc[0]; rec=next(x for x in SeqIO.parse(co.loc[r.acc,'fasta'],'fasta') if x.id==r.contig)
  s=rec.seq[int(r.start)-1:int(r.end)]
  if r.strand=='-': s=s.reverse_complement()
  assert str(s.translate(table=11,cds=True))==seqs[gid],gid
  fa.write(f'>{gid} {r.family}\n{seqs[gid]}\n')
  fn.write(f'>{gid} {r.family}\n{s}\n')
# Database sensitivity count unique genes and gene-family pairs; not identical model versions.
def k(d):return set(zip(d.gene_id,d.family))
x,y=k(a),k(b)
pd.DataFrame([dict(V14_gene_count=a.gene_id.nunique(),V15_gene_count=b.gene_id.nunique(),common_genes=len(set(a.gene_id)&set(b.gene_id)),V14_pairs=len(x),V15_pairs=len(y),common_pairs=len(x&y),V14_only_pairs=len(x-y),V15_only_pairs=len(y-x))]).to_csv('dbCAN_version_sensitivity.csv',index=False)
# Controls outside the Negev project
rows=[]
for r in co.reset_index().itertuples():
 if not r.gff:continue
 p=Path(r.fasta).with_suffix('.gff'); count=match=pseudo=0
 for line in p.open():
  if line.startswith('#'):continue
  f=line.rstrip().split('\t')
  if len(f)!=9 or f[2]!='CDS' or f[7] not in ('0','1','2'):continue
  count+=1;match+=int(f[7])==int(f[3])%3;pseudo+='pseudo=true' in f[8]
 rows.append(dict(acc=r.acc,project=r.project,cohort=r.cohort,CDS_numeric_phase=count,phase_equals_start_mod3=match,phase_fraction=match/count,pseudo_CDS=pseudo))
pd.DataFrame(rows).to_csv('phase_control_panel.csv',index=False)
# figures
p=pd.read_csv('negev_project_phase_audit.csv')
fig, ax=plt.subplots(1,2,figsize=(10,4.3),layout='constrained')
groups=[p[p.database=='GenBank'],p[p.database=='RefSeq']]
for i,d in enumerate(groups):
 ax[0].scatter(np.full(len(d),i)+np.linspace(-.12,.12,len(d)),d.phase_fraction*100,c=['#B85E3C','#287D80'][i],alpha=.85,s=18)
ax[0].set_xticks([0,1],['GenBank\n96 MAGs','RefSeq\n6 same-DNA pairs'])
ax[0].set_ylabel('CDS rows: phase = start mod 3 (%)');ax[0].set_ylim(0,105);ax[0].grid(axis='y',alpha=.2)
for _,r in groups[0].iterrows():
 other=p[(p.database=='RefSeq')&(p.paired_accession==r.acc)]
 if len(other):ax[1].plot([0,1],[r.pseudo_CDS/r.CDS_numeric_phase*100,other.iloc[0].pseudo_CDS/other.iloc[0].CDS_numeric_phase*100],'-o',c='#287D80',alpha=.75,lw=1.6)
ax[1].set_xticks([0,1],['GenBank','RefSeq']);ax[1].set_ylabel('CDS rows marked pseudo (%)');ax[1].set_ylim(0,75);ax[1].grid(axis='y',alpha=.2)
ax[0].set_title('A  Coordinate-dependent phase');ax[1].set_title('B  Annotation difference on identical DNA')
fig.savefig('Figure1_phase_audit.png',dpi=300);fig.savefig('Figure1_phase_audit.pdf');plt.close(fig)
d=pd.read_csv('CAZyme_genome_inventory.csv');d=d[(d.cohort=='primary_soil') & d.acc.isin(['GCA_902805975.1','GCA_902806085.1','GCA_902806095.1'])].sort_values('acc')
f,ax=plt.subplots(figsize=(6.5,4.2),layout='constrained'); xx=np.arange(len(d)); first=d.deposited_strict_exported.to_numpy(); rest=d.rescued_pseudo_not_exported.to_numpy()
ax.bar(xx,first,color='#527E86',label='Deposited profile-supported proteins');ax.bar(xx,rest,bottom=first,color='#CD8144',label='Additional predicted pseudo-CDS proteins')
for j,(n,m) in enumerate(zip(first,rest)):ax.text(j,n+m+.65,f'{int(n)} + {int(m)}',ha='center')
ax.set_xticks(xx,['MAG03','MAG02','MAG58 (focal)']);ax.set_ylabel('Sequence inventory (dbCAN V14)');ax.set_ylim(0,max(first+rest)+8);ax.legend(frameon=False,fontsize=8,loc='upper left');ax.spines[['top','right']].set_visible(False)
f.savefig('Figure2_CAZyme_recovery.png',dpi=300);f.savefig('Figure2_CAZyme_recovery.pdf');plt.close(f)
print(merge[cols].to_string(index=False));print(pd.read_csv('dbCAN_version_sensitivity.csv').to_string(index=False))
