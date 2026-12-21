import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','pdf.fonttype':42})
b=pd.read_csv('../soil_recode_reannotation_b3/negev_project_phase_audit.csv')
x=pd.read_csv('external_phase_audit.csv');v=pd.read_csv('vienna_phase_audit.csv')
g=x[(x.database=='GenBank')&(x.status=='eligible')]
groups=[('Negev discovery',b[b.database=='GenBank'].phase_fraction)] + [(p,g[g.project==p].phase_fraction) for p in sorted(g.project.unique())]+[('PRJEB24926 (EMBL)',v[v.database=='GenBank'].phase_fraction)]
fig,ax=plt.subplots(figsize=(9,4.8),layout='constrained');rng=np.random.default_rng(7)
for i,(label,arr) in enumerate(groups):
 ax.scatter(arr*100,i+rng.uniform(-.15,.15,len(arr)),s=20,alpha=.8,c='#B56142' if i==0 else '#467A79')
 ax.text(103,i,f'n={len(arr)}',va='center',fontsize=9)
ax.axvline(95,color='#B56142',ls='--',lw=1,label='Flag threshold (also required separately in each strand)')
ax.set_yticks(range(len(groups)),[n for n,_ in groups]);ax.invert_yaxis();ax.set_xlim(0,112);ax.set_xlabel('CDS rows with phase = low genomic coordinate mod 3 (%)')
ax.set_title('External controls do not reproduce the Negev signature');ax.grid(axis='x',alpha=.18);ax.legend(loc='lower center',bbox_to_anchor=(.53,-.28),frameon=False,fontsize=9)
fig.savefig('Figure3_external_phase_audit.pdf',bbox_inches='tight');fig.savefig('Figure3_external_phase_audit.png',dpi=300,bbox_inches='tight');plt.close(fig)
d=pd.read_csv('external_paired_recovery_summary.csv');old=pd.read_csv('../soil_recode_reannotation_b3/paired_refseq_recovery_summary.csv')
s=b[b.database=='GenBank'].set_index('acc');t=b[b.database=='RefSeq'].set_index('acc')
pairs=[]
for r in old.itertuples():pairs.append(('Negev',s.loc[r.genbank,'pseudo_CDS']/s.loc[r.genbank,'CDS_numeric_phase']*100,t.loc[r.refseq,'pseudo_CDS']/t.loc[r.refseq,'CDS_numeric_phase']*100))
for r in d[d.whole_sequence_set_identical].itertuples():pairs.append((r.group,r.GCA_pseudo_rows/r.GCA_CDS_rows*100,r.GCF_pseudo_rows/r.GCF_CDS_rows*100))
fig,axes=plt.subplots(1,3,figsize=(9.9,3.8),sharey=True,layout='constrained')
for ax,(group,title) in zip(axes,[('Negev','Discovery'),('Vienna_EMBL','EMBL soil control'),('external_PGAP','PGAP soil/enrichment')]):
 q=[(u,v) for gr,u,v in pairs if gr==group]
 for u,v in q:ax.plot([0,1],[u,v],'-o',color='#B56142' if group=='Negev' else '#467A79',lw=1.2,alpha=.7,markersize=4)
 ax.set_xticks([0,1],['GenBank','RefSeq']);ax.set_title(f'{title}\nn={len(q)} same-DNA pairs',fontsize=10);ax.set_ylim(0,75);ax.grid(axis='y',alpha=.2)
axes[0].set_ylabel('CDS rows flagged pseudo (%)')
fig.savefig('Figure4_same_DNA_pair_controls.pdf');fig.savefig('Figure4_same_DNA_pair_controls.png',dpi=300);plt.close(fig)
# Strict counts denominators and separate effect on exported proteins
fig,ax=plt.subplots(1,2,figsize=(10.5,4.8),layout='constrained')
labels=['Pseudo + nonzero phase','Eligible interior single CDS','Complete phase-zero ORF','Exact Pyrodigal support']
vals=[211445,175067,174936,143356]
yy=np.arange(len(vals));ax[0].barh(yy,vals,color=['#A6BBC1','#8AADB4','#598E91','#27746F'])
ax[0].set_yticks(yy,labels);ax[0].invert_yaxis();ax[0].set_title('A  Rescue criteria (96 MAGs)',loc='left');ax[0].set_xlim(0,245000)
for i,val in enumerate(vals):ax[0].text(val+2500,i,f'{val:,}',va='center',fontsize=9)
ax[0].set_xlabel('CDS loci')
f=pd.read_csv('projectwide_CAZyme_family_summary.csv');f=f.head(10).iloc[::-1];ax[1].barh(f.family,f.loci,color='#467A79')
for i,q in enumerate(f.loci):ax[1].text(q+3,i,str(q),va='center',fontsize=9)
ax[1].set_xlim(0,max(f.loci)*1.15);ax[1].set_xlabel('Recovered loci with stringent family hits');ax[1].set_title('B  Top CAZyme families (dbCAN V15)',loc='left')
fig.savefig('Figure5_projectwide_rescue_and_CAZymes.pdf');fig.savefig('Figure5_projectwide_rescue_and_CAZymes.png',dpi=300);plt.close(fig)
